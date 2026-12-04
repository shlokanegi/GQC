#!/usr/bin/env python3
"""Runs of homozygosity of the benchmark, as hapmer deserts: the regions where its two parental haplotypes
carry too few distinguishing k-mers for any assembly to be phased against them.

    hapmer_deserts.py --fasta <diploid benchmark FASTA> --chroms chr20_MATERNAL,chr20_PATERNAL \
        --matdb <matnotpat .ktab> --patdb <patnotmat .ktab> --out <deserts.bed> \
        [--markers-out <markers.bed>] [--gap 100000] [--min-markers 4] [--threads 4] [--tmpdir DIR]

GQC phases an assembly with the same two hapmer sets (k-mers in one parent and not the other), so where the
benchmark haplotypes themselves have none, an assembly's maternal/paternal label is set by noise or carried
over from the flanks. Here the hapmers are mapped onto the benchmark haplotypes (KmerMap -m, as GQC maps them
onto an assembly). Consecutive hits less than --gap bp apart form a block; a block of at least --min-markers
hits is informative. Everything between informative blocks that spans at least --gap bp is a desert, so a few
isolated hits inside a desert (which cannot hold an HMM state on their own) do not split it.

Output BED (benchmark coordinates, both haplotypes): chrom, start, end, name, hits inside, '.'.
GQC_scoped's --roh-bed reads it.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile


def run_kmermap(db, fasta, out_prefix, threads, tmpdir):
    cmd = ["KmerMap", "-v", "-m", f"-T{threads}", f"-P{tmpdir}", db, fasta, out_prefix]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    stub = os.path.basename(fasta)
    for suffix in (".fasta", ".fa", ".fna"):
        if stub.endswith(suffix):
            stub = stub[: -len(suffix)]
    path = f"{out_prefix}.{stub}.kmers.merge.bed"
    if not os.path.exists(path):
        sys.exit(f"KmerMap output {path} not found")
    return path


def read_hits(paths, names):
    """KmerMap writes the sequence's index in the FASTA, not its name."""
    hits = {n: [] for n in names}
    for path in paths:
        with open(path) as fh:
            for line in fh:
                f = line.split("\t")
                hits[names[int(f[0])]].append((int(f[1]), int(f[2]), f[3].strip()))
    for n in hits:
        hits[n].sort()
    return hits


def deserts(hits, length, gap, min_markers):
    blocks = []
    for s, e, _ in hits:
        if blocks and s - blocks[-1][1] < gap:
            blocks[-1][1] = max(blocks[-1][1], e)
            blocks[-1][2] += 1
        else:
            blocks.append([s, e, 1])
    informative = [(s, e) for s, e, n in blocks if n >= min_markers]
    out, prev = [], 0
    for s, e in informative:
        if s - prev >= gap:
            out.append((prev, s))
        prev = max(prev, e)
    if length - prev >= gap:
        out.append((prev, length))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--chroms", required=True, help="comma-separated benchmark sequences (both haplotypes)")
    ap.add_argument("--matdb", required=True)
    ap.add_argument("--patdb", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--markers-out", default=None, help="also write the hapmer hits (benchmark coordinates)")
    ap.add_argument("--gap", type=int, default=100000)
    ap.add_argument("--min-markers", type=int, default=4)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--tmpdir", default=os.environ.get("TMPDIR", "/tmp"))
    args = ap.parse_args()

    names = args.chroms.split(",")
    work = tempfile.mkdtemp(prefix="hapmer_deserts.", dir=args.tmpdir)
    try:
        fasta = os.path.join(work, "benchmark.fasta")
        with open(fasta, "w") as fh:
            subprocess.run(["samtools", "faidx", args.fasta] + names, check=True, stdout=fh)
        lengths = {}
        with open(args.fasta + ".fai") as fh:
            for line in fh:
                f = line.split("\t")
                if f[0] in names:
                    lengths[f[0]] = int(f[1])
        missing = [n for n in names if n not in lengths]
        if missing:
            sys.exit(f"not in {args.fasta}.fai: {', '.join(missing)}")
        kdir = os.path.join(work, "kmermap")
        os.makedirs(kdir)
        paths = [run_kmermap(db, fasta, os.path.join(work, tag), args.threads, kdir)
                 for db, tag in ((args.matdb, "KmerMap.mat"), (args.patdb, "KmerMap.pat"))]
        hits = read_hits(paths, names)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    if args.markers_out:
        with open(args.markers_out, "w") as fh:
            for n in names:
                for s, e, lab in hits[n]:
                    fh.write(f"{n}\t{s}\t{e}\t{lab}\n")
    with open(args.out, "w") as fh:
        fh.write(f"# hapmer deserts: no informative block (>= {args.min_markers} hits, gaps < {args.gap} bp) "
                 f"for >= {args.gap} bp; columns chrom start end name hits_inside\n")
        for n in names:
            starts = [s for s, _, _ in hits[n]]
            for i, (s, e) in enumerate(deserts(hits[n], lengths[n], args.gap, args.min_markers), 1):
                inside = sum(1 for p in starts if s <= p < e)
                fh.write(f"{n}\t{s}\t{e}\t{n}_roh{i}\t{inside}\t.\n")
                print(f"{n}\t{s}\t{e}\t{(e - s) / 1e3:.1f} kb\t{inside} hits inside")
    for n in names:
        print(f"{n}: {len(hits[n])} hapmer hits")


if __name__ == "__main__":
    main()
