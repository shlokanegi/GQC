#!/usr/bin/env python3
"""The extended stats table: the numbers assemblies are compared by, one row per GQC run.

bench writes it at the end of every run as <outputdir>/<assembly>.extendedstats.tsv (a header line and one row), from
the run's own output files. `gqcstats <outputdir> ...` writes it for runs made before (see main()).

Columns (NA where the run does not report a value, e.g. false duplications without --scope-to-include):
  uncovered_mat_bp, uncovered_pat_bp
        scoreable benchmark bases (includednonexcludedregions.<benchmark>.bed) that no phased alignment spans, per
        parent. The alignments are NOT cut at long indels here: a base a contig skips with a deletion >= --splitdistance
        is a long-deletion base (long_del_bp) instead. GQC's own count, with the cut, is uncovered_split_*.
  mismatches, short_indels
        consensus substitution and indel errors: the assembly's base matches neither parent (<assembly>.errortype.
        <benchmark>.bed). The indels are shorter than --splitdistance, where the alignments are cut.
  snv_phasing, indel_phasing
        phasing errors: the other parent's allele inside a phase block of one parent.
  long_indels, long_del_bp, long_ins_bp
        deletions and insertions >= --splitdistance inside the phased alignments (their CIGARs), not touching an
        excluded region, and their bases (benchmark bases deleted, assembly bases inserted). Listed in
        <assembly>.longindels.tsv.
  long_switches_outside_roh
        switches between phase blocks of different parents, outside excluded regions and runs of homozygosity, where
        the contig carries a long, clearly assigned stretch of each parent on both sides: each run (the maximal
        stretch of one parent) >= 100 kb, with >= 20 k-mers specific to its own parent, >= 90% of its parent-specific
        k-mers. Every switch outside excluded regions is listed in <assembly>.largeswitches.tsv.
  phase_block_ng50_mb      NGC50 (the alignment clusters' NG50)
  uncovered_split_mat_bp, uncovered_split_pat_bp   GQC's own uncovered count (alignments cut at --splitdistance)
  false_dup_mat_bp, false_dup_pat_bp               false duplications (--scope-to-include)
  hmm_switches, hmm_switches_outside_excluded, hmm_switches_outside_excluded_roh
        GQC's HMM phase-switch counts: all, outside excluded regions, and outside excluded regions and runs of
        homozygosity (--scope-to-include; the last with --roh-bed)
  contigs, assembled_bp    sequences and bases of the assembly as GQC was given it
  contig_ng50_mb           Contig NG50
  covered_bp, scoreable_bp scoreable benchmark bases of both parents, and those covered (as uncovered_*)
"""
import argparse
import bisect
import collections
import contextlib
import glob
import logging
import os
import re
import sys

import pysam

from GQC import output
from GQC import phasing

logger = logging.getLogger(__name__)

# large-scale switches: each run >= MIN_RUN bp, with >= MIN_KMERS of its own parent's k-mers, >= MIN_SHARE of its
# parent-specific k-mers
MIN_RUN = 100000
MIN_KMERS = 20
MIN_SHARE = 0.9
# the scoped query footprint bridges gaps up to --maxclusterdistance (10 kb), as GQC's switch count does
MAX_GAP = 10000

COLUMNS = ["assembly", "benchmark",
           "uncovered_mat_bp", "uncovered_pat_bp", "mismatches", "snv_phasing", "short_indels", "indel_phasing",
           "long_indels", "long_del_bp", "long_ins_bp", "long_switches_outside_roh", "phase_block_ng50_mb",
           "uncovered_split_mat_bp", "uncovered_split_pat_bp", "false_dup_mat_bp", "false_dup_pat_bp",
           "hmm_switches", "hmm_switches_outside_excluded", "hmm_switches_outside_excluded_roh",
           "contigs", "assembled_bp", "contig_ng50_mb", "covered_bp", "scoreable_bp"]

NUM = r"([-\d.eE+]+|NA|Inf)"
STATS = {
    "phase_block_ng50_mb": r"^NGC50:\s+" + NUM,
    "contig_ng50_mb": r"^Contig NG50:\s+" + NUM,
    "covered_mat_bp": r"^MAT \S+ covered: (\d+)/",
    "scoreable_mat_bp": r"^MAT \S+ covered: \d+/(\d+)",
    "covered_pat_bp": r"^PAT \S+ covered: (\d+)/",
    "scoreable_pat_bp": r"^PAT \S+ covered: \d+/(\d+)",
    "scoreable_bp": r"^Collapse-credited total covered: \d+/(\d+)",
    "false_dup_mat_bp": r"^False duplication MAT bases .*: (\d+)",
    "false_dup_pat_bp": r"^False duplication PAT bases .*: (\d+)",
    "hmm_switches": r"^Number of within-scaffold switches in HMM-predicted haplotype:\s+(\d+)",
    "hmm_switches_outside_excluded":
        r"^Number of within-scaffold switches in HMM-predicted haplotype outside excluded regions:\s+(\d+)",
    "hmm_switches_outside_excluded_roh":
        r"^Number of within-scaffold switches in HMM-predicted haplotype outside excluded regions and runs of homozygosity:\s+(\d+)",
}
STATS = {k: re.compile(v) for k, v in STATS.items()}


# ---- small helpers ------------------------------------------------------------------------------------------------

def read_generalstats(path):
    found = {}
    with open(path, errors="replace") as fh:
        for line in fh:
            for key, pat in STATS.items():
                m = pat.match(line)
                if m:
                    found[key] = m.group(1)
    return found


def intervals(path, merge=False):
    """chrom -> sorted [(start, end)] of a BED file ({} if it does not exist)"""
    out = collections.defaultdict(list)
    if path and os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                if line.strip() and not line.startswith(("#", "track", "browser")):
                    f = line.split("\t")
                    out[f[0]].append((int(f[1]), int(f[2])))
    return {c: (merge_intervals(v) if merge else sorted(v)) for c, v in out.items()}


def merge_intervals(ivs, gap=0):
    out = []
    for s, e in sorted(ivs):
        if out and s - out[-1][1] <= gap:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def touches(iv, chrom, s, e):
    """True if [s, e) overlaps an interval of a sorted list of chrom"""
    v = iv.get(chrom, [])
    i = bisect.bisect_right(v, (e, 10**12))
    return any(a < e and b > s for a, b in v[max(0, i - 50):i])


def inside(iv, chrom, p):
    v = iv.get(chrom, [])
    i = bisect.bisect_right(v, (p, 10**12))
    return any(a <= p <= b for a, b in v[max(0, i - 50):i])


def hap_of(name, matpattern, patpattern):
    if re.search(matpattern, name):
        return "mat"
    if re.search(patpattern, name):
        return "pat"
    return None


# ---- uncovered bases, with and without the cut at long indels ----------------------------------------------------

def covered_in(ivs, scoreable):
    """bases of merged ivs inside merged scoreable intervals"""
    tot, i, j = 0, 0, 0
    while i < len(ivs) and j < len(scoreable):
        s, e = max(ivs[i][0], scoreable[j][0]), min(ivs[i][1], scoreable[j][1])
        if s < e:
            tot += e - s
        if ivs[i][1] < scoreable[j][1]:
            i += 1
        else:
            j += 1
    return tot


def uncovered(phasedbam, scoreablebed, splitdistance, minalignlength, matpattern, patpattern):
    """{mat, pat, split_mat, split_pat}: scoreable bases no phased alignment spans, per parent. Whole: each alignment's
    reference span (>= minalignlength). Split: the pieces between indels >= splitdistance, each >= minalignlength, as
    GQC cuts them (alignparse.split_aligns_and_sort). Secondary alignments are skipped, supplementary ones kept."""
    scoreable = {c: v for c, v in intervals(scoreablebed, merge=True).items()}
    whole, split = collections.defaultdict(list), collections.defaultdict(list)
    with pysam.AlignmentFile(phasedbam, "rb") as fh:
        for a in fh.fetch(until_eof=True):
            if a.is_unmapped or a.is_secondary:
                continue
            contig, pos = a.reference_name, a.reference_start
            ops = a.cigartuples
            reflen = sum(n for op, n in ops if op in (0, 2, 3, 7, 8))
            if reflen >= minalignlength:
                whole[contig].append((pos, pos + reflen))
            p = s = pos
            for op, n in ops:
                if op in (1, 2, 3) and n >= splitdistance:
                    if p - s >= minalignlength:
                        split[contig].append((s, p))
                    if op != 1:
                        p += n
                    s = p
                elif op in (0, 2, 3, 7, 8):
                    p += n
            if p - s >= minalignlength:
                split[contig].append((s, p))
    r = {"mat": 0, "pat": 0, "split_mat": 0, "split_pat": 0}
    for contig, sc in scoreable.items():
        hap = hap_of(contig, matpattern, patpattern)
        if hap is None:
            continue
        n = sum(e - s for s, e in sc)
        r[hap] += n - covered_in(merge_intervals(whole.get(contig, [])), sc)
        r["split_" + hap] += n - covered_in(merge_intervals(split.get(contig, [])), sc)
    return r


# ---- errors by class ---------------------------------------------------------------------------------------------

def error_classes(errortypebed):
    """{snv_consensus, snv_phasing, indel_consensus, indel_phasing} from GQC's per-error BED (column 10: SNV or
    INDEL, column 11: CONSENSUS or PHASING)"""
    counts = {"snv_consensus": 0, "snv_phasing": 0, "indel_consensus": 0, "indel_phasing": 0}
    with open(errortypebed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 10:
                key = f"{f[10].lower()}_{f[9].lower()}"
                if key in counts:
                    counts[key] += 1
    return counts


# ---- long indels -------------------------------------------------------------------------------------------------

def long_indels(phasedbam, excludedbed, splitdistance):
    """Deletions and insertions >= splitdistance in the CIGARs of the phased alignments (each phase block aligned to
    its own parent, so switches are not indels here), dropped where they touch an excluded region.
    Returns (counts, events): counts {del_n, ins_n, del_bp, ins_bp}, events [chrom, start, end, type, size, contig]."""
    excluded = intervals(excludedbed)
    counts = {"del_n": 0, "ins_n": 0, "del_bp": 0, "ins_bp": 0}
    events = []
    with pysam.AlignmentFile(phasedbam, "rb") as fh:
        for a in fh.fetch(until_eof=True):
            if a.is_unmapped or a.is_secondary:
                continue
            pos = a.reference_start
            for op, n in a.cigartuples:
                if op in (2, 3) and n >= splitdistance and not touches(excluded, a.reference_name, pos, pos + n):
                    counts["del_n"] += 1
                    counts["del_bp"] += n
                    events.append([a.reference_name, pos, pos + n, "DEL", n, a.query_name])
                if op == 1 and n >= splitdistance and not touches(excluded, a.reference_name, pos - 1, pos + 1):
                    counts["ins_n"] += 1
                    counts["ins_bp"] += n
                    events.append([a.reference_name, pos, pos, "INS", n, a.query_name])
                if op in (0, 2, 3, 7, 8):
                    pos += n
    return counts, events


# ---- large-scale switches ----------------------------------------------------------------------------------------

def read_blocks(path):
    blocks = collections.defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            blocks[f[0]].append((int(f[1]), int(f[2]), f[3]))
    return {c: sorted(v) for c, v in blocks.items()}


def kmer_starts(path):
    out = collections.defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            out[f[0]].append(int(f[1]))
    return {c: sorted(v) for c, v in out.items()}


def count_in(v, s, e):
    return bisect.bisect_left(v, e) - bisect.bisect_left(v, s)


def aligned_span(aln):
    """(qlen, start, end) of the aligned query, in the contig's own orientation"""
    ops = aln.cigartuples
    lead = ops[0][1] if ops[0][0] in (4, 5) else 0
    trail = ops[-1][1] if ops[-1][0] in (4, 5) else 0
    qlen = aln.infer_read_length()
    if aln.is_reverse:
        return qlen, trail, qlen - lead
    return qlen, lead, qlen - trail


def project(aln, boundaries):
    """Reference positions of query boundaries (between-base positions in the contig's own orientation) within the
    alignment, by walking its CIGAR; an insertion or clip maps to the reference position it sits at."""
    qlen = aln.infer_read_length()
    want = sorted({(qlen - b) if aln.is_reverse else b: b for b in boundaries}.items())
    out = {}
    q, r, k = 0, aln.reference_start, 0
    for op, n in aln.cigartuples:
        if k >= len(want):
            break
        if op in (0, 7, 8):
            while k < len(want) and want[k][0] <= q + n:
                if want[k][0] >= q:
                    out[want[k][1]] = r + (want[k][0] - q)
                k += 1
            q += n
            r += n
        elif op in (1, 4, 5):
            while k < len(want) and want[k][0] <= q + n:
                if want[k][0] >= q:
                    out[want[k][1]] = r
                k += 1
            q += n
        elif op in (2, 3):
            r += n
    return out


def phase_runs(blocks, footprints):
    """The phase blocks clipped to the scoped query footprint (gaps up to MAX_GAP bridged), abutting pieces of one
    parent merged: [contig, start, end, parent] in contig order, as GQC's scoped switch count walks them."""
    foot = collections.defaultdict(list)
    for path in footprints:
        for c, v in intervals(path).items():
            foot[c].extend(v)
    foot = {c: merge_intervals(v, MAX_GAP) for c, v in foot.items()}
    pieces = []
    for c, bl in blocks.items():
        for s, e, hap in bl:
            for a, b in foot.get(c, []):
                lo, hi = max(s, a), min(e, b)
                if lo < hi:
                    pieces.append((c, lo, hi, hap))
    pieces.sort()
    runs = []
    for p in pieces:
        if runs and runs[-1][0] == p[0] and runs[-1][2] == p[1] and runs[-1][3] == p[3]:
            runs[-1][2] = p[2]
        else:
            runs.append(list(p))
    return runs


def large_switches(phaseblockbed, footprints, kmerbeds, excludedbed, rohquerybed, scopedbam, matpattern, patpattern):
    """Counts {switches, outside_excluded, outside_excluded_roh, large} and the switches outside excluded regions
    (events). A switch is placed on its new parent through the scoped phased alignments: it is outside excluded regions
    when that position is (as GQC's own count); outside runs of homozygosity when neither side is in or at the edge
    of one (<assembly>.roh.query.bed)."""
    runs = phase_runs(read_blocks(phaseblockbed), footprints)
    switches = [(x, y) for x, y in zip(runs, runs[1:]) if x[0] == y[0] and x[2] == y[1] and x[3] != y[3]]
    excluded = intervals(excludedbed)
    qroh = intervals(rohquerybed)
    km = {hap: kmer_starts(path) for hap, path in kmerbeds.items()}
    by_contig = collections.defaultdict(list)
    with pysam.AlignmentFile(scopedbam, "rb") as fh:
        for aln in fh.fetch(until_eof=True):
            if not aln.is_unmapped and not aln.is_secondary:
                by_contig[aln.query_name].append(aln)

    def place(contig, pos, hap):
        for aln in by_contig.get(contig, []):
            if hap_of(aln.reference_name, matpattern, patpattern) != hap:
                continue
            _, qs, qe = aligned_span(aln)
            if qs <= pos <= qe:
                m = project(aln, (pos,))
                if pos in m:
                    return aln.reference_name, m[pos]
        return None

    def support(run):
        c, s, e, hap = run
        other = "pat" if hap == "mat" else "mat"
        return count_in(km[hap].get(c, []), s, e), count_in(km[other].get(c, []), s, e)

    counts = {"switches": len(switches), "outside_excluded": 0, "outside_excluded_roh": 0, "large": 0}
    events = []
    for x, y in switches:
        contig = x[0]
        fr, to = place(contig, x[2], x[3]), place(contig, y[1], y[3])
        if to is not None and inside(excluded, to[0], to[1]):   # as GQC: where the new block starts
            continue
        counts["outside_excluded"] += 1
        roh = any(s <= p <= e for s, e in qroh.get(contig, []) for p in (x[2], y[1]))
        large = False
        if not roh:
            counts["outside_excluded_roh"] += 1
            (o1, t1), (o2, t2) = support(x), support(y)
            big = all(e - s >= MIN_RUN for _, s, e, _ in (x, y))
            clear = all(own >= MIN_KMERS and own >= MIN_SHARE * (own + oth) for own, oth in ((o1, t1), (o2, t2)))
            large = big and clear
            counts["large"] += large
        else:
            (o1, t1), (o2, t2) = support(x), support(y)
        where = to or fr
        events.append([contig, where[0] if where else ".", where[1] if where else ".", f"{x[3]}>{y[3]}",
                       x[2] - x[1], o1, t1, y[2] - y[1], o2, t2, "yes" if roh else "no", "yes" if large else "no"])
    return counts, events


# ---- the table ---------------------------------------------------------------------------------------------------

def kmer_beds(outputfiles):
    """The parent-specific k-mer BEDs of the HMM's phase blocks, named as phasing.find_hapmer_phase_blocks_with_hmm
    names them: <hmmphasedscaffolds>.<marker name>.bed for the maternal and the paternal marker name."""
    for key in ("phasemarkerbed", "mergedphasemarkerbed"):
        markerbed = outputfiles[key]
        if os.path.exists(markerbed) and os.path.getsize(markerbed) > 0:
            with contextlib.redirect_stdout(sys.stderr):   # it prints the names; gqcstats prints the table on stdout
                mathap, pathap = phasing.find_haplotype_names_in_hapmer_bedfile(markerbed)
            if mathap is None or pathap is None:
                return None
            hmm = outputfiles["hmmphaseblockbed"]
            return {"mat": hmm.replace(".bed", "." + mathap + ".bed"), "pat": hmm.replace(".bed", "." + pathap + ".bed")}
    return None


def compute(outputfiles, assembly, benchmark, splitdistance=10000, minalignlength=500, matpattern="MAT",
            patpattern="PAT", scoped=None):
    """The extended stats row (dict over COLUMNS) and its event lists, from a finished run's output files."""
    outdir = os.path.dirname(outputfiles["generalstatsfile"])
    trimmed = outputfiles["trimmedphasedalignprefix"] + ".merge.sort.bam"
    scopedbam = trimmed.replace(".bam", ".scoped.bam")
    if scoped is None:
        scoped = os.path.exists(scopedbam)
    phasedbam = scopedbam if scoped else trimmed
    gs = read_generalstats(outputfiles["generalstatsfile"])
    row = {k: "NA" for k in COLUMNS}
    row.update(assembly=assembly, benchmark=benchmark)
    for k in ("phase_block_ng50_mb", "contig_ng50_mb", "false_dup_mat_bp", "false_dup_pat_bp", "hmm_switches",
              "hmm_switches_outside_excluded", "hmm_switches_outside_excluded_roh"):
        row[k] = gs.get(k, "NA")

    # uncovered, with and without the cut at long indels; the cut count must equal GQC's own
    unc = uncovered(phasedbam, outputfiles["includednonexcludedbed"], splitdistance, minalignlength, matpattern,
                    patpattern)
    for hap in ("mat", "pat"):
        cov, tot = gs.get(f"covered_{hap}_bp"), gs.get(f"scoreable_{hap}_bp")
        if cov is not None and tot is not None:
            row[f"uncovered_split_{hap}_bp"] = int(tot) - int(cov)
            if row[f"uncovered_split_{hap}_bp"] != unc[f"split_{hap}"]:
                logger.warning(f"extended stats: {hap} uncovered recounted with the cut at {splitdistance} bp is "
                               f"{unc['split_' + hap]}, GQC counted {row[f'uncovered_split_{hap}_bp']}")
        row[f"uncovered_{hap}_bp"] = unc[hap]
    if "scoreable_bp" in gs:
        row["scoreable_bp"] = int(gs["scoreable_bp"])
    elif "scoreable_mat_bp" in gs and "scoreable_pat_bp" in gs:
        row["scoreable_bp"] = int(gs["scoreable_mat_bp"]) + int(gs["scoreable_pat_bp"])
    if row["scoreable_bp"] != "NA":
        row["covered_bp"] = row["scoreable_bp"] - unc["mat"] - unc["pat"]

    if os.path.exists(outputfiles["bencherrortypebed"]):
        err = error_classes(outputfiles["bencherrortypebed"])
        row.update(mismatches=err["snv_consensus"], snv_phasing=err["snv_phasing"],
                   short_indels=err["indel_consensus"], indel_phasing=err["indel_phasing"])

    li, li_events = long_indels(trimmed, outputfiles["allexcludedbed"], splitdistance)
    row.update(long_indels=li["del_n"] + li["ins_n"], long_del_bp=li["del_bp"], long_ins_bp=li["ins_bp"])

    sw_events = []
    kmers = kmer_beds(outputfiles)
    if kmers is not None and all(os.path.exists(p) for p in kmers.values()) and os.path.exists(outputfiles["phaseblockbed"]):
        sw, sw_events = large_switches(outputfiles["phaseblockbed"],
                                       (outputfiles["testmatcovered"], outputfiles["testpatcovered"]), kmers,
                                       outputfiles["allexcludedbed"], os.path.join(outdir, assembly + ".roh.query.bed"),
                                       phasedbam, matpattern, patpattern)
        row["long_switches_outside_roh"] = sw["large"]
        for gqckey, mine in (("hmm_switches", "switches"), ("hmm_switches_outside_excluded", "outside_excluded")):
            if gs.get(gqckey) is not None and int(gs[gqckey]) != sw[mine] and scoped:
                logger.warning(f"extended stats: {sw[mine]} switches replayed for {gqckey}, GQC counted {gs[gqckey]}")
        if scoped and gs.get("hmm_switches_outside_excluded_roh") is not None \
                and int(gs["hmm_switches_outside_excluded_roh"]) != sw["outside_excluded_roh"]:
            logger.warning(f"extended stats: {sw['outside_excluded_roh']} switches outside excluded regions and runs "
                           f"of homozygosity replayed, GQC counted {gs['hmm_switches_outside_excluded_roh']}")

    if os.path.exists(outputfiles["testgenomebed"]):
        n = bp = 0
        with open(outputfiles["testgenomebed"]) as fh:
            for line in fh:
                f = line.split("\t")
                if len(f) >= 3:
                    n += 1
                    bp += int(f[2]) - int(f[1])
        row.update(contigs=n, assembled_bp=bp)
    return row, li_events, sw_events


def write(outputfiles, assembly, row, li_events, sw_events):
    """<assembly>.extendedstats.tsv, <assembly>.longindels.tsv and <assembly>.largeswitches.tsv in the run's folder"""
    outdir = os.path.dirname(outputfiles["generalstatsfile"])
    path = os.path.join(outdir, assembly + ".extendedstats.tsv")
    with open(path, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n" + "\t".join(str(row[k]) for k in COLUMNS) + "\n")
    with open(os.path.join(outdir, assembly + ".longindels.tsv"), "w") as fh:
        fh.write("hap_chrom\tstart\tend\ttype\tsize\tcontig\n")
        for e in li_events:
            fh.write("\t".join(map(str, e)) + "\n")
    with open(os.path.join(outdir, assembly + ".largeswitches.tsv"), "w") as fh:
        fh.write("contig\thap_chrom\tpos\tswitch\trun_before_bp\tbefore_own_kmers\tbefore_other_kmers\trun_after_bp\t"
                 "after_own_kmers\tafter_other_kmers\tin_roh\tlarge_scale\n")
        for e in sw_events:
            fh.write("\t".join(map(str, e)) + "\n")
    return path


def write_extended_stats(outputfiles, args, benchparams):
    """bench's last step before the plots: compute and write the table for this run."""
    row, li_events, sw_events = compute(outputfiles, args.assembly, args.benchmark, args.splitdistance,
                                        args.minalignlength, benchparams.get("matpattern", "MAT"),
                                        benchparams.get("patpattern", "PAT"),
                                        scoped=bool(getattr(args, "scope_to_include", False)))
    return write(outputfiles, args.assembly, row, li_events, sw_events)


# ---- gqcstats: the table for runs made before ---------------------------------------------------------------------

def detect(outdir):
    """(assembly, benchmark) of a GQC output folder, from <assembly>.generalstats.txt and excludedregions.<b>.bed"""
    stats = glob.glob(os.path.join(outdir, "*.generalstats.txt"))
    excl = glob.glob(os.path.join(outdir, "excludedregions.*.bed"))
    if len(stats) != 1 or len(excl) != 1:
        raise ValueError(f"{outdir}: expected one *.generalstats.txt and one excludedregions.*.bed, found "
                         f"{len(stats)} and {len(excl)}")
    assembly = os.path.basename(stats[0])[: -len(".generalstats.txt")]
    benchmark = os.path.basename(excl[0])[len("excludedregions."): -len(".bed")]
    return assembly, benchmark


def main():
    ap = argparse.ArgumentParser(description="Write the extended stats table (<assembly>.extendedstats.tsv) of finished "
                                             "GQC runs from their output folders, and print the rows.")
    ap.add_argument("outputdirs", nargs="+", help="GQC output folders (each one run)")
    ap.add_argument("--splitdistance", type=int, default=10000, help="as the runs' --splitdistance (default 10000)")
    ap.add_argument("--minalignlength", type=int, default=500, help="as the runs' --minalignlength (default 500)")
    ap.add_argument("--matpattern", default="MAT", help="benchmark maternal haplotype pattern (default MAT)")
    ap.add_argument("--patpattern", default="PAT", help="benchmark paternal haplotype pattern (default PAT)")
    ap.add_argument("--no-write", dest="no_write", action="store_true", help="print the rows only")
    a = ap.parse_args()
    logging.basicConfig(level=logging.WARNING, format="%(levelname)s %(message)s")
    print("\t".join(COLUMNS))
    status = 0
    for d in a.outputdirs:
        try:
            assembly, benchmark = detect(d)
            files = output.name_output_files(argparse.Namespace(assembly=assembly, benchmark=benchmark, n_bedfile=None),
                                             d.rstrip("/"))
            row, li_events, sw_events = compute(files, assembly, benchmark, a.splitdistance, a.minalignlength,
                                                a.matpattern, a.patpattern)
            if not a.no_write:
                write(files, assembly, row, li_events, sw_events)
            print("\t".join(str(row[k]) for k in COLUMNS), flush=True)
        except Exception as e:   # noqa: BLE001 - report the folder and go on with the others
            print(f"{d}: {e}", file=sys.stderr)
            status = 1
    sys.exit(status)


if __name__ == "__main__":
    main()
