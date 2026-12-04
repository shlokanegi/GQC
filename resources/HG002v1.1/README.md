# HG002 v1.1 inputs for chromosome-scoped runs

The small files our evaluations give GQC, besides the public HG002 v1.1 benchmark and its GQC resource bundle (see
the [main README](../../README.md#inputs)). Coordinates are on HG002 v1.1 (`chrN_MATERNAL`, `chrN_PATERNAL`); there
is one file per autosome, chr1 to chr22.

| File | Given as | What it is | How it was made |
|---|---|---|---|
| `include/chrN.include.bed` | `--includefile` | The two haplotypes of chrN, full length | From the benchmark's FASTA index |
| `roh50kb/chrN.roh50kb.bed` | `--roh-bed` | The benchmark's runs of homozygosity of at least 50 kb on chrN: stretches where the two parents have too few distinguishing k-mers for any assembly to be phased | [`../hapmer_deserts.py`](../hapmer_deserts.py) `--gap 50000 --min-markers 4`: the parent-specific 40-mers GQC phases with are mapped onto the benchmark itself; a run is at least 50 kb with no block of 4 or more hits spaced under 50 kb apart |
| `censat_flank30kb/chrN.censat.flank30kb.bed` | `--excludefile` | Centromeric satellites with 30 kb on each side | Every interval of the HG002 v1.1 cenSat v2.0 annotation widened by 30 kb on both sides, merged, cut at the chromosome ends |
| `v1.1.excluded_regions.bed` | `excluderegions:` in the config | GQC's excluded regions as our evaluations use them: 3,039 intervals, 34.2 Mb | From GQC's resource bundle as of March 2025. The bundle now ships `v1.1.excluded_regions.v4.bed` (3,172 intervals, 38.8 Mb), which gives different scoreable bases |
| `benchconfig.txt` | `-c` | A config for the resource bundle with our excluded regions | Set its two paths: `resourcedir` and `excluderegions` |

An include file is the chromosome's two haplotypes at full length, so one command makes it from the benchmark's
index:

```bash
awk -v c=chr20 'BEGIN{OFS="\t"} $1==c"_MATERNAL" || $1==c"_PATERNAL" {print $1, 0, $2}' \
    hg002v1.1.fasta.fai > chr20.include.bed
```

Every other file the config names is byte for byte the one our evaluations use (checked December 2026); we keep the
two parental FASTAs uncompressed.
