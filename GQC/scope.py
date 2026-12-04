"""Chromosome-scoped evaluation (assemblybench --scope-to-include).

Everything in this module is only reached when --scope-to-include is given, so
stock GQC output is unchanged without the flag. See GQC_CHANGES.md in the
evaluation directory for the rationale behind each metric.
"""
import os
import re
import bisect
import logging
import pysam
import pybedtools
from GQC import alignparse

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Interval helpers: {chrom: [(start, end), ...]} with zero-based, half-open,
# sorted, merged intervals.
# ---------------------------------------------------------------------------

def merge_list(intervals, maxgap=0):
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [list(intervals[0])]
    for start, end in intervals[1:]:
        if start <= merged[-1][1] + maxgap:
            if end > merged[-1][1]:
                merged[-1][1] = end
        else:
            merged.append([start, end])
    return [(s, e) for s, e in merged]


def merge_dict(d, maxgap=0):
    return {c: merge_list(v, maxgap) for c, v in d.items() if v}


def read_bed(path_or_bedtool, maxgap=0):
    d = {}
    if isinstance(path_or_bedtool, str):
        if not os.path.exists(path_or_bedtool):
            return d
        with open(path_or_bedtool) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                f = line.split("\t")
                d.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    else:
        for iv in path_or_bedtool:
            d.setdefault(iv.chrom, []).append((int(iv.start), int(iv.end)))
    return merge_dict(d, maxgap)


def total(d, chroms=None):
    return sum(e - s for c, v in d.items() if chroms is None or c in chroms for s, e in v)


def intersect_lists(a, b):
    out = []
    i = j = 0
    while i < len(a) and j < len(b):
        s = max(a[i][0], b[j][0])
        e = min(a[i][1], b[j][1])
        if s < e:
            out.append((s, e))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


def intersect_dict(a, b):
    return {c: intersect_lists(a[c], b[c]) for c in a if c in b}


def subtract_lists(a, b):
    out = []
    j = 0
    for s, e in a:
        cur = s
        while j < len(b) and b[j][1] <= cur:
            j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            if b[k][0] > cur:
                out.append((cur, b[k][0]))
            cur = max(cur, b[k][1])
            k += 1
        if cur < e:
            out.append((cur, e))
    return out


def subtract_dict(a, b):
    return {c: subtract_lists(v, b.get(c, [])) for c, v in a.items()}


def overlap_length(merged, start, end):
    """Bases of [start, end) covered by a merged, sorted interval list."""
    if not merged:
        return 0
    idx = bisect.bisect_right(merged, (start, float("inf"))) - 1
    idx = max(idx, 0)
    covered = 0
    while idx < len(merged) and merged[idx][0] < end:
        s = max(start, merged[idx][0])
        e = min(end, merged[idx][1])
        if s < e:
            covered += e - s
        idx += 1
    return covered


def contains(merged, pos):
    idx = bisect.bisect_right(merged, (pos, float("inf"))) - 1
    return idx >= 0 and merged[idx][0] <= pos < merged[idx][1]


def write_bed(d, path, name=None):
    with open(path, "w") as fh:
        for c in sorted(d):
            for s, e in d[c]:
                fh.write(c + "\t" + str(s) + "\t" + str(e) + ("\t" + name if name else "") + "\n")


def hap_patterns(benchparams):
    phap1 = re.compile(r".*" + re.escape(benchparams["matpattern"]) + ".*", re.IGNORECASE)
    phap2 = re.compile(r".*" + re.escape(benchparams["patpattern"]) + ".*", re.IGNORECASE)
    return phap1, phap2


def split_by_hap(d, phap1, phap2):
    return (sum(e - s for c, v in d.items() if phap1.match(c) for s, e in v),
            sum(e - s for c, v in d.items() if phap2.match(c) for s, e in v))


def fmt_pct(num, den):
    return str(round(100.0 * num / den, 2)) + "%" if den > 0 else "NA"


def qv(errors, bases):
    import math
    if bases <= 0:
        return "NA"
    if errors == 0:
        return "Inf"
    return str(int(-10 * math.log10(errors / bases) + 0.5))


# ---------------------------------------------------------------------------
# Scope definition
# ---------------------------------------------------------------------------

def setup_scope(bedregiondict, benchparams, outputfiles, args):
    """Return the scope description used by every scoped metric.

    continuity: benchmark bases in --includefile (denominator for NG/NGA/NGC).
    scoreable:  --includefile minus every exclusion (denominator for coverage/QV,
                identical to stock GQC's includednonexcludedregions).
    """
    if args.includefile is None:
        logger.critical("--scope-to-include requires --includefile")
        print("--scope-to-include requires --includefile")
        exit(1)
    phap1, phap2 = hap_patterns(benchparams)
    included = read_bed(bedregiondict["includedregions"])
    scoreable = read_bed(bedregiondict["allincludedregions"])
    hap1, hap2 = split_by_hap(included, phap1, phap2)
    shap1, shap2 = split_by_hap(scoreable, phap1, phap2)

    scopedgenomebed = os.path.dirname(outputfiles["benchgenomebed"]) + "/scopedgenome." + args.benchmark + ".bed"
    with open(scopedgenomebed, "w") as fh:
        for c in sorted(included):
            fh.write(c + "\t0\t" + str(total({c: included[c]})) + "\n")

    scope = {
        "chroms": set(included.keys()),
        "included": included,
        "scoreable": scoreable,
        "hap1continuitybases": hap1,
        "hap2continuitybases": hap2,
        "hap1scoreablebases": shap1,
        "hap2scoreablebases": shap2,
        "phap1": phap1,
        "phap2": phap2,
        "scopedgenomebed": scopedgenomebed,
    }
    logger.info("Scope: chromosomes " + ",".join(sorted(scope["chroms"])) + "; continuity bases MAT " + str(hap1) + " PAT " + str(hap2) + "; scoreable bases MAT " + str(shap1) + " PAT " + str(shap2))
    return scope


def write_scope_header(scope, outputfiles):
    with open(outputfiles["generalstatsfile"], "a") as gsfh:
        gsfh.write("Evaluation scope (--scope-to-include):\n\n")
        gsfh.write("Scoped benchmark chromosomes: " + ",".join(sorted(scope["chroms"])) + "\n")
        gsfh.write("Continuity denominator (NG/NGA/NGC, included bases): MAT " + str(scope["hap1continuitybases"]) + " PAT " + str(scope["hap2continuitybases"]) + " diploid " + str(scope["hap1continuitybases"] + scope["hap2continuitybases"]) + "\n")
        gsfh.write("Scoreable denominator (coverage/QV, included minus excluded bases): MAT " + str(scope["hap1scoreablebases"]) + " PAT " + str(scope["hap2scoreablebases"]) + " diploid " + str(scope["hap1scoreablebases"] + scope["hap2scoreablebases"]) + "\n\n")


def write_scoped_bam(inbam, scope, outputfiles):
    """Copy only alignments to scoped benchmark chromosomes into <inbam>.scoped.bam."""
    outbam = inbam.replace(".bam", ".scoped.bam")
    keptaligns = keptbases = droppedaligns = droppedbases = 0
    droppedbychrom = {}
    with pysam.AlignmentFile(inbam, "rb") as ib:
        with pysam.AlignmentFile(outbam, "wb", template=ib) as ob:
            for align in ib.fetch():
                if align.is_secondary or align.is_unmapped:
                    continue
                if align.reference_name in scope["chroms"]:
                    ob.write(align)
                    keptaligns += 1
                    keptbases += align.query_alignment_length
                else:
                    droppedaligns += 1
                    droppedbases += align.query_alignment_length
                    droppedbychrom[align.reference_name] = droppedbychrom.get(align.reference_name, 0) + align.query_alignment_length
    pysam.index(outbam)
    with open(outputfiles["generalstatsfile"], "a") as gsfh:
        gsfh.write("Phased alignments kept on scoped chromosomes: " + str(keptaligns) + " (" + str(keptbases) + " query bases)\n")
        gsfh.write("Phased alignments dropped (off-scope chromosomes): " + str(droppedaligns) + " (" + str(droppedbases) + " query bases)\n")
        if droppedbychrom:
            top = sorted(droppedbychrom.items(), key=lambda x: -x[1])[:10]
            gsfh.write("Largest off-scope targets (query bases): " + ", ".join(c + ":" + str(b) for c, b in top) + "\n")
        gsfh.write("\n")
    logger.info("Wrote scoped BAM " + outbam + " (" + str(keptaligns) + " kept, " + str(droppedaligns) + " dropped)")
    return outbam


# ---------------------------------------------------------------------------
# Switch rates
# ---------------------------------------------------------------------------

def write_scoped_het_stats(outputfiles, bmstats, benchparams, scope, args):
    """Het-site switch rate restricted to scoreable benchmark sequence.

    Differences from stock write_het_stats: het sites outside the scoreable
    region are ignored; sites whose assembly allele matches neither haplotype
    (phasetype OTHER) are skipped instead of counted as two switches; the
    denominator is scoreable benchmark bases covered by alignments rather than
    every base of every contig in the assembly.
    """
    phap1, phap2 = scope["phap1"], scope["phap2"]
    scoreable = scope["scoreable"]
    num_switches = num_mat = num_pat = num_other = num_outside = 0
    last_contig = last_hap = None
    with open(outputfiles["coveredhetsitealleles"]) as hfh:
        for line in hfh:
            f = line.rstrip("\n").split("\t")
            contig, chrom, chromstart, phasetype = f[0], f[5], int(f[6]), f[11]
            if chrom not in scoreable or not contains(scoreable[chrom], chromstart):
                num_outside += 1
                continue
            alignedhap = "MAT" if phap1.match(chrom) else ("PAT" if phap2.match(chrom) else "NA")
            if (phasetype == "SAMEHAP" and alignedhap == "MAT") or (phasetype == "ALTHAP" and alignedhap == "PAT"):
                hap = "MAT"
                num_mat += 1
            elif (phasetype == "SAMEHAP" and alignedhap == "PAT") or (phasetype == "ALTHAP" and alignedhap == "MAT"):
                hap = "PAT"
                num_pat += 1
            else:
                num_other += 1
                continue
            if contig == last_contig and hap != last_hap:
                num_switches += 1
            last_contig, last_hap = contig, hap

    coveredbases = bmstats.get("includedbenchtotalcovered", 0)
    rate = num_switches / coveredbases * 1000000 if coveredbases > 0 else "NA"
    bmstats["numhetswitches"] = num_switches
    bmstats["nummaternalhetalleles"] = num_mat
    bmstats["numpaternalhetalleles"] = num_pat
    bmstats["phaseswitchespermb"] = rate
    with open(outputfiles["generalstatsfile"], "a") as gsfh:
        gsfh.write("\nPhasing statistics (" + str(num_mat + num_pat) + " scoreable benchmark heterozygous sites with an aligned maternal or paternal assembly allele):\n\n")
        gsfh.write("Number of maternal alleles within alignments: " + str(num_mat) + "\n")
        gsfh.write("Number of paternal alleles within alignments: " + str(num_pat) + "\n")
        gsfh.write("Het sites with an allele matching neither haplotype (skipped): " + str(num_other) + "\n")
        gsfh.write("Het sites outside scoreable region (skipped): " + str(num_outside) + "\n")
        gsfh.write("Number of hap switches at heterozygous site alleles within alignments: " + str(num_switches) + "\n")
        gsfh.write("Het site switch rate per megabase within aligned sequence: " + str(rate) + " per Mb (denominator: " + str(coveredbases) + " scoreable benchmark bases covered)\n")
    return 0


def scoped_query_footprint(outputfiles, args):
    """Query intervals aligned to scoped chromosomes (from the scoped BAM), with
    gaps up to --maxclusterdistance bridged."""
    d = {}
    for key in ("testmatcovered", "testpatcovered"):
        for c, v in read_bed(outputfiles[key]).items():
            d.setdefault(c, []).extend(v)
    return merge_dict(d, args.maxclusterdistance)


def excluded_query_intervals(alignbam, scope):
    """Query intervals of the scoped phased alignments whose benchmark target is outside the scoreable
    region (an excluded region such as a satellite array with its flanks, or an N run), placed on the
    query by linear interpolation within each alignment, as the collapse check places its loci."""
    out = {}
    with pysam.AlignmentFile(alignbam, "rb") as ab:
        for align in ab.fetch():
            if align.is_secondary or align.is_unmapped:
                continue
            rec = align_record(align)
            for ts, te in subtract_lists([(rec["tlo"], rec["thi"])], scope["scoreable"].get(rec["target"], [])):
                qint = target_to_query(rec, ts, te)
                if qint is not None and qint[1] > qint[0]:
                    out.setdefault(rec["query"], []).append(qint)
    return merge_dict(out)


def count_hmm_switches(phaseblockbed, footprint):
    """Switches and phased bases of the HMM phase blocks clipped to a query footprint: a switch is a
    boundary between abutting clipped blocks of different haplotype."""
    pieces = []
    with open(phaseblockbed) as pfh:
        for line in pfh:
            f = line.rstrip("\n").split("\t")
            scaff, start, end, hap = f[0], int(f[1]), int(f[2]), f[3]
            for s, e in intersect_lists([(start, end)], footprint.get(scaff, [])):
                pieces.append((scaff, s, e, hap))
    pieces.sort()
    num_switches = 0
    num_bases = 0
    prev = None
    for piece in pieces:
        num_bases += piece[2] - piece[1]
        if prev is not None and prev[0] == piece[0] and prev[2] == piece[1] and prev[3] != piece[3]:
            num_switches += 1
        prev = piece
    return num_switches, num_bases


def write_scoped_hmm_phaseswitch_stats(outputfiles, bmstats, args, scope=None, alignbam=None):
    """HMM phase-block switch rate restricted to in-scope query sequence.

    Phase blocks are clipped to the query footprint of scoped alignments, and a
    switch is counted at every boundary between abutting clipped blocks of
    different haplotype. Stock write_hmm_phaseswitch_stats never updates the
    previous haplotype after a switch, so M,P,M,P counts 2 instead of 3.

    That footprint includes sequence aligned to excluded benchmark regions, which coverage, QV, the
    het-site switch rate and the ploidy statistics all leave out. Given the scope and the alignments
    the footprint came from, the count is repeated with that sequence removed from the footprint and
    written on lines of its own ("outside excluded regions"): a switch whose boundary lies in it is not
    counted, since its two blocks no longer abut.
    """
    footprint = scoped_query_footprint(outputfiles, args)
    num_switches, num_bases = count_hmm_switches(outputfiles["phaseblockbed"], footprint)
    rate = num_switches / num_bases * 1000000 if num_bases > 0 else "NA"
    bmstats["numhmmphaseswitches"] = num_switches
    bmstats["numscaffoldbases"] = num_bases
    bmstats["hmmphaseswitchespermb"] = rate
    lines = ["Number of within-scaffold switches in HMM-predicted haplotype: " + str(num_switches) + "\n",
             "HMM phase switch rate per megabase within scaffold sequences: " + str(rate) + " per Mb (denominator: " + str(num_bases) + " phased query bases within the scoped alignment footprint)\n"]
    if scope is not None and alignbam is not None:
        scored = subtract_dict(footprint, excluded_query_intervals(alignbam, scope))
        num_scored, bases_scored = count_hmm_switches(outputfiles["phaseblockbed"], scored)
        rate_scored = num_scored / bases_scored * 1000000 if bases_scored > 0 else "NA"
        bmstats["numhmmphaseswitchesscoreable"] = num_scored
        bmstats["numscaffoldbasesscoreable"] = bases_scored
        bmstats["hmmphaseswitchespermbscoreable"] = rate_scored
        lines += ["Number of within-scaffold switches in HMM-predicted haplotype outside excluded regions: " + str(num_scored) + "\n",
                  "HMM phase switch rate per megabase outside excluded regions: " + str(rate_scored) + " per Mb (denominator: " + str(bases_scored) + " phased query bases within the scoped alignment footprint, less sequence aligned to excluded benchmark regions)\n"]
    with open(outputfiles["generalstatsfile"], "a") as gsfh:
        gsfh.writelines(lines)
    return 0


# ---------------------------------------------------------------------------
# Ploidy-aware coverage: false duplications and collapsed sequence
# ---------------------------------------------------------------------------

def align_record(align):
    query, querystart, queryend, ref, refstart, refend, strand = alignparse.retrieve_align_data(align)
    return {"query": query, "qlo": querystart - 1, "qhi": queryend, "target": ref,
            "tlo": refstart - 1, "thi": refend, "strand": strand}


def query_to_target(rec, qs, qe):
    lo, hi = max(qs, rec["qlo"]), min(qe, rec["qhi"])
    if hi <= lo:
        return None
    qspan = rec["qhi"] - rec["qlo"]
    tspan = rec["thi"] - rec["tlo"]
    f1, f2 = (lo - rec["qlo"]) / qspan, (hi - rec["qlo"]) / qspan
    if rec["strand"] == "F":
        return int(rec["tlo"] + f1 * tspan), int(rec["tlo"] + f2 * tspan)
    return int(rec["thi"] - f2 * tspan), int(rec["thi"] - f1 * tspan)


def target_to_query(rec, ts, te):
    lo, hi = max(ts, rec["tlo"]), min(te, rec["thi"])
    if hi <= lo:
        return None
    qspan = rec["qhi"] - rec["qlo"]
    tspan = rec["thi"] - rec["tlo"]
    f1, f2 = (lo - rec["tlo"]) / tspan, (hi - rec["tlo"]) / tspan
    if rec["strand"] == "F":
        return int(rec["qlo"] + f1 * qspan), int(rec["qlo"] + f2 * qspan)
    return int(rec["qhi"] - f2 * qspan), int(rec["qhi"] - f1 * qspan)


def multi_covered(intervals, mindepth=2):
    """Regions covered by at least mindepth of the given (unmerged) intervals."""
    events = []
    for s, e in intervals:
        events.append((s, 1))
        events.append((e, -1))
    events.sort()
    out = []
    depth = 0
    start = None
    for pos, delta in events:
        depth += delta
        if depth >= mindepth and start is None:
            start = pos
        elif depth < mindepth and start is not None:
            if pos > start:
                out.append((start, pos))
            start = None
    return merge_list(out)


def write_ploidy_stats(scopedalignbam, rawbams, outputfiles, bmstats, scope, args):
    """Report false duplications and collapsed (represented-once) sequence.

    False duplication: scoreable benchmark bases covered by two or more phased
    alignments (before GQC's RLIS filter silently keeps only one of them), in
    runs of at least --dupminlength.

    Collapsed: a query segment phased to haplotype A that
      (1) has a phased alignment to A whose target is not falsely duplicated,
      (2) also aligns (raw minimap2 alignment to B) to a scoreable locus of
          haplotype B, and
      (3) that B locus is covered by no phased alignment at all.
    Such B loci are "collapse-credited": the assembly represents them once.
    Strict coverage (stock GQC) gives them no credit; collapse-credited
    coverage counts them for both haplotypes.
    """
    phap1, phap2 = scope["phap1"], scope["phap2"]
    scoreable = scope["scoreable"]
    outdir = os.path.dirname(outputfiles["generalstatsfile"])
    prefix = outdir + "/" + args.assembly

    # phased (strict) alignments on scoped chromosomes, before RLIS
    strictrecs = []
    with pysam.AlignmentFile(scopedalignbam, "rb") as ab:
        for align in ab.fetch():
            if align.is_secondary or align.is_unmapped or align.reference_length < args.minalignlength:
                continue
            strictrecs.append(align_record(align))
    bytarget = {}
    byquery = {}
    for rec in strictrecs:
        bytarget.setdefault(rec["target"], []).append((rec["tlo"], rec["thi"]))
        byquery.setdefault(rec["query"], []).append(rec)

    # false duplications
    dup = {}
    for target, ivs in bytarget.items():
        runs = [(s, e) for s, e in multi_covered(ivs) if e - s >= args.dupminlength]
        dup[target] = intersect_lists(runs, scoreable.get(target, []))
    dup = {c: v for c, v in dup.items() if v}
    write_bed(dup, prefix + ".falseduplications.bed", "DUP")
    dupmat, duppat = split_by_hap(dup, phap1, phap2)

    strictcovered = read_bed(outputfiles["mergedincludedtruthcovered"])
    strictmat, strictpat = split_by_hap(strictcovered, phap1, phap2)

    # collapsed sequence: phased to hap A, aligned to an otherwise-uncovered hap B locus
    credit = {}
    collapsedquery = {}
    collapsedstricttarget = {}
    rejected_dup = rejected_noself = 0
    phaseblockbed = pybedtools.BedTool(outputfiles["phaseblockbed"]).sort()
    matphaseblocks = phaseblockbed.filter(lambda x: x.name == "mat").saveas()
    patphaseblocks = phaseblockbed.filter(lambda x: x.name == "pat").saveas()
    for phaseblocks, rawbam, label in ((matphaseblocks, rawbams[1], "mat->pat"), (patphaseblocks, rawbams[0], "pat->mat")):
        if len(phaseblocks) == 0:
            continue
        [aligns, alignedints] = alignparse.index_aligns_by_boundaries(rawbam, args)
        crossaligns = alignparse.find_phaseblock_subaligns(phaseblocks, alignedints, aligns, args)
        del aligns
        logger.info("Collapse check " + label + ": " + str(len(crossaligns)) + " cross-haplotype subalignments")
        # subalignment objects carry no header, so round-trip them through a BAM to resolve reference names
        crossbam = alignparse.write_aligns_to_bamfile(prefix + ".crosshap." + label.replace("->", "_to_") + ".bam", crossaligns, headerbam=rawbam, sort=False)
        del crossaligns
        crossrecs = []
        with pysam.AlignmentFile(crossbam, "rb", check_sq=False) as cb:
            for align in cb.fetch(until_eof=True):
                if align.is_unmapped or align.reference_name not in scope["chroms"] or align.reference_length < args.minalignlength:
                    continue
                crossrecs.append(align_record(align))
        for rec in crossrecs:
            target = rec["target"]
            uncovered = subtract_lists(intersect_lists([(rec["tlo"], rec["thi"])], scoreable.get(target, [])), strictcovered.get(target, []))
            for ts, te in uncovered:
                if te - ts < args.dupminlength:
                    continue
                qint = target_to_query(rec, ts, te)
                if qint is None:
                    continue
                qs, qe = qint
                selfbases = 0
                selfdupbases = 0
                selftargets = []
                for srec in byquery.get(rec["query"], []):
                    tint = query_to_target(srec, qs, qe)
                    if tint is None:
                        continue
                    selfbases += tint[1] - tint[0]
                    selfdupbases += overlap_length(dup.get(srec["target"], []), tint[0], tint[1])
                    selftargets.append((srec["target"], tint))
                if selfbases < 0.5 * (qe - qs):
                    rejected_noself += te - ts
                    continue
                if selfdupbases > 0.5 * selfbases:
                    rejected_dup += te - ts
                    continue
                credit.setdefault(target, []).append((ts, te))
                collapsedquery.setdefault(rec["query"], []).append((qs, qe))
                for starget, tint in selftargets:
                    collapsedstricttarget.setdefault(starget, []).append(tint)

    credit = merge_dict(credit)
    collapsedquery = merge_dict(collapsedquery)
    collapsedstricttarget = intersect_dict(merge_dict(collapsedstricttarget), strictcovered)
    write_bed(credit, prefix + ".collapsecredited.bed", "COLLAPSED")
    write_bed(collapsedquery, prefix + ".collapsedquery.bed", "COLLAPSED")
    creditmat, creditpat = split_by_hap(credit, phap1, phap2)

    smat, spat = scope["hap1scoreablebases"], scope["hap2scoreablebases"]

    # QV stratified by whether the benchmark base is covered by collapsed sequence
    errcounts = {"collapsed": [0, 0], "resolved": [0, 0]}
    with open(outputfiles["bencherrortypebed"]) as efh:
        for line in efh:
            f = line.rstrip("\n").split("\t")
            chrom, start, errortype = f[0], int(f[1]), f[9]
            stratum = "collapsed" if contains(collapsedstricttarget.get(chrom, []), start) else "resolved"
            if errortype == "CONSENSUS":
                errcounts[stratum][0] += 1
            elif errortype == "PHASING":
                errcounts[stratum][1] += 1
    collapsedbases = total(collapsedstricttarget)
    resolvedbases = total(strictcovered) - collapsedbases

    # het-site switches stratified by collapsed vs resolved query sequence
    hetsw = {"collapsed": 0, "resolved": 0}
    lastcontig = lasthap = None
    with open(outputfiles["coveredhetsitealleles"]) as hfh:
        for line in hfh:
            f = line.rstrip("\n").split("\t")
            contig, qstart, chrom, chromstart, phasetype = f[0], int(f[1]), f[5], int(f[6]), f[11]
            if chrom not in scoreable or not contains(scoreable[chrom], chromstart):
                continue
            alignedhap = "MAT" if phap1.match(chrom) else "PAT"
            if phasetype == "SAMEHAP":
                hap = alignedhap
            elif phasetype == "ALTHAP":
                hap = "PAT" if alignedhap == "MAT" else "MAT"
            else:
                continue
            if contig == lastcontig and hap != lasthap:
                stratum = "collapsed" if contains(collapsedquery.get(contig, []), qstart) else "resolved"
                hetsw[stratum] += 1
            lastcontig, lasthap = contig, hap

    bmstats["collapsecreditmat"] = creditmat
    bmstats["collapsecreditpat"] = creditpat
    bmstats["falsedupmat"] = dupmat
    bmstats["falseduppat"] = duppat

    with open(outputfiles["generalstatsfile"], "a") as gsfh:
        gsfh.write("\nPloidy-aware coverage (--scope-to-include):\n\n")
        gsfh.write("Strict MAT covered (stock definition): " + str(strictmat) + "/" + str(smat) + " (" + fmt_pct(strictmat, smat) + ")\n")
        gsfh.write("Strict PAT covered (stock definition): " + str(strictpat) + "/" + str(spat) + " (" + fmt_pct(strictpat, spat) + ")\n")
        gsfh.write("Collapse-credited MAT bases (represented once, by PAT-phased sequence): " + str(creditmat) + "\n")
        gsfh.write("Collapse-credited PAT bases (represented once, by MAT-phased sequence): " + str(creditpat) + "\n")
        gsfh.write("Collapse-credited MAT covered: " + str(strictmat + creditmat) + "/" + str(smat) + " (" + fmt_pct(strictmat + creditmat, smat) + ")\n")
        gsfh.write("Collapse-credited PAT covered: " + str(strictpat + creditpat) + "/" + str(spat) + " (" + fmt_pct(strictpat + creditpat, spat) + ")\n")
        gsfh.write("Collapse-credited total covered: " + str(strictmat + strictpat + creditmat + creditpat) + "/" + str(smat + spat) + " (" + fmt_pct(strictmat + strictpat + creditmat + creditpat, smat + spat) + ")\n")
        gsfh.write("Collapsed query bases (source of collapse credit): " + str(total(collapsedquery)) + "\n")
        gsfh.write("Collapse candidates rejected, source falsely duplicated on its own haplotype: " + str(rejected_dup) + " bases\n")
        gsfh.write("Collapse candidates rejected, source not aligned to its own haplotype: " + str(rejected_noself) + " bases\n")
        gsfh.write("False duplication MAT bases (covered >=2x in runs >= " + str(args.dupminlength) + "bp): " + str(dupmat) + " (" + fmt_pct(dupmat, smat) + ")\n")
        gsfh.write("False duplication PAT bases (covered >=2x in runs >= " + str(args.dupminlength) + "bp): " + str(duppat) + " (" + fmt_pct(duppat, spat) + ")\n")
        gsfh.write("Resolved-sequence benchmark bases: " + str(resolvedbases) + "; consensus errors " + str(errcounts["resolved"][0]) + "; phasing errors " + str(errcounts["resolved"][1]) + "; QV " + qv(errcounts["resolved"][0], resolvedbases) + "; QV with phasing errors " + qv(sum(errcounts["resolved"]), resolvedbases) + "\n")
        gsfh.write("Collapsed-sequence benchmark bases: " + str(collapsedbases) + "; consensus errors " + str(errcounts["collapsed"][0]) + "; phasing errors " + str(errcounts["collapsed"][1]) + "; QV " + qv(errcounts["collapsed"][0], collapsedbases) + "; QV with phasing errors " + qv(sum(errcounts["collapsed"]), collapsedbases) + "\n")
        gsfh.write("Het site switches in resolved sequence: " + str(hetsw["resolved"]) + "\n")
        gsfh.write("Het site switches in collapsed sequence: " + str(hetsw["collapsed"]) + "\n")
    return 0
