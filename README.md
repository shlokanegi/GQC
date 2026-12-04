# GQC (Genome Quality Checker), PGA version

GQC compares a genome assembly with a benchmark assembly of the same sample and reports how complete, accurate and
well phased the assembly is. This repository is [marbl/GQC](https://github.com/marbl/GQC) v1.1.2 with the changes we
evaluate our assemblies with against HG002 Q100 v1.1. They are on branch `pga-v1.1.2`:

- **One chromosome at a time** (`--scope-to-include`): every number is restricted to the chromosome you name.
- **Runs of homozygosity** (`--roh-bed`): where the benchmark's two parents are identical, the assembly's copies are
  assigned so that each parent gets one, and switches there are not counted.
- **One table per run**: `<assembly>.extendedstats.tsv` holds the numbers we compare assemblies by. Plots are drawn
  only when asked for (`--plots`).

[PGA_CHANGES.md](PGA_CHANGES.md) lists every change and why it was made.

> `pip install GQC` installs upstream GQC, without these changes. Install from this branch, as described below.

## Contents

- [Install](#install)
- [Inputs](#inputs)
- [Running an evaluation](#running-an-evaluation)
- [Output](#output)
- [All options](#all-options)
- [The table for earlier runs: gqcstats](#the-table-for-earlier-runs-gqcstats)
- [Other GQC commands](#other-gqc-commands)
- [Other output files](#other-output-files)
- [Credit](#credit)

## Install

GQC is a Python package that calls a few other programs. These steps were tested on Linux (x86-64).

### 1. The programs GQC calls

| Program | Version we run | Used for |
|---|---|---|
| [minimap2](https://github.com/lh3/minimap2) | 2.31 | aligning the assembly to the benchmark |
| [FASTK](https://github.com/thegenemyers/FASTK) (`FastK` and `KmerMap`) | 1.2 | placing the benchmark's parent-specific k-mers on the assembly |
| [samtools](https://www.htslib.org) | 1.13 or later | converting, sorting and indexing the alignments |
| [bedtools](https://bedtools.readthedocs.io) | 2.29.1 or later | comparing and merging intervals |
| Python | 3.7 or later | GQC itself; `pip` adds pysam and pybedtools |
| R (`Rscript`) with the Bioconductor packages stringr and karyoploteR | any | only for `--plots` |

All of them are on conda-forge and bioconda, so one environment holds everything except R:

```bash
conda create -n gqc-pga -c conda-forge -c bioconda \
    python=3.11 pip pysam=0.24.1 pybedtools=0.12.1 minimap2=2.31 fastk=1.2 samtools bedtools
conda activate gqc-pga
```

`mamba` and `micromamba` take the same arguments. Without conda, install the four programs yourself, make sure
`minimap2`, `samtools`, `bedtools`, `FastK` and `KmerMap` are on your `PATH`, and run step 2 in a Python virtual
environment.

### 2. This version of GQC

```bash
git clone -b pga-v1.1.2 https://github.com/shlokanegi/GQC.git
cd GQC
pip install .
```

Check that it is this version:

```bash
assemblybench --version     # assemblybench version 1.1.2+pga
gqcstats --help             # only this version has gqcstats
```

Keep the cloned folder: `resources/HG002v1.1/` in it holds input files used below.

## Inputs

| Input | Option | What it is |
|---|---|---|
| Assembly | `-q` | FASTA of the contigs to score, with its index (`samtools faidx`); see [The assembly](#the-assembly) |
| Benchmark | `-r` | HG002 v1.1, both haplotypes in one uncompressed, indexed FASTA |
| Benchmark resources | `-c` | A config file that names GQC's data files for the benchmark: k-mer databases, heterozygous sites, repeat annotations, excluded regions |
| Chromosome | `--includefile` | BED of the two haplotypes of the chromosome to score |
| Runs of homozygosity | `--roh-bed` | BED of the stretches of that chromosome where the two parents are identical |
| Extra mask (optional) | `--excludefile` | BED of regions to leave out, e.g. centromeric satellites |

### Benchmark data (once)

Download the benchmark and GQC's resource bundle for it into a folder outside the cloned repository, since the
bundle unpacks to a folder named `resources/`:

```bash
mkdir gqc_data && cd gqc_data

# the benchmark: HG002 v1.1, both haplotypes (1.8 GB)
wget https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/hg002v1.1.fasta.gz
gunzip hg002v1.1.fasta.gz && samtools faidx hg002v1.1.fasta

# GQC's resources for it (4.4 GB)
wget https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/polishing/HG002/v1.1/benchmark/resources/hg002v1.1.resources.tar.gz
tar -xzf hg002v1.1.resources.tar.gz        # unpacks to resources/
```

Then make the config file. Copy [`resources/HG002v1.1/benchconfig.txt`](resources/HG002v1.1/benchconfig.txt) from
this repository and set its two paths:

```
resourcedir: /full/path/to/gqc_data/resources
excluderegions: /full/path/to/GQC/resources/HG002v1.1/v1.1.excluded_regions.bed
```

`excluderegions` deliberately points into this repository. The bundle now ships a newer excluded-regions file
(`v1.1.excluded_regions.v4.bed`, 38.8 Mb) than the one our evaluations use (34.2 Mb), and the two give different
scoreable bases. Every other file the config names is byte for byte the one we use (we keep the two parental
FASTAs uncompressed).

### Per-chromosome files (in this repository)

These come with the clone: you do not make them. [`resources/HG002v1.1/`](resources/HG002v1.1/) has one file per
autosome (chr1 to chr22) for each of them, and its README says how they were made.

| File | Option | What it is |
|---|---|---|
| `include/chrN.include.bed` | `--includefile` | the two haplotypes of chrN, full length |
| `roh50kb/chrN.roh50kb.bed` | `--roh-bed` | the benchmark's runs of homozygosity of at least 50 kb on chrN |
| `censat_flank30kb/chrN.censat.flank30kb.bed` | `--excludefile` | centromeric satellites with 30 kb on each side |

### The assembly

- One FASTA with unique sequence names, indexed with `samtools faidx`.
- Give GQC the contigs of the chromosome being scored. Alignments to other chromosomes are dropped, but `contigs`,
  `assembled_bp` and `contig_ng50_mb` in the table describe everything in the FASTA.
- A phased assembly goes in as one FASTA with both haplotypes. GQC labels the parents itself, from the benchmark's
  parent-specific k-mers.

## Running an evaluation

Score one chromosome per run, each run in a new, empty folder. GQC writes its alignments into the current folder and
skips any step whose output is already there, so a folder with files from an earlier run gives stale results.

```bash
REPO=/full/path/to/GQC          # this repository
DATA=/full/path/to/gqc_data     # the benchmark downloads
CHR=chr20

mkdir my_assembly_$CHR && cd my_assembly_$CHR
assemblybench \
    -q /full/path/to/my_assembly.$CHR.fasta -A my_assembly_$CHR \
    -r $DATA/hg002v1.1.fasta -B HG002v1.1 -c /full/path/to/benchconfig.txt \
    --includefile $REPO/resources/HG002v1.1/include/$CHR.include.bed --scope-to-include \
    --roh-bed $REPO/resources/HG002v1.1/roh50kb/$CHR.roh50kb.bed --roh-keep-agreeing-flanks \
    --alpha 0.05 --beta 1e-6 --dupminlength 1000 \
    -a minimap2 -t 8 -p gqc
```

The result is `gqc/my_assembly_chr20.extendedstats.tsv`; the log is `gqc.log`. Use full paths for every file.

These are the settings of our evaluations:

| Setting | Why |
|---|---|
| `--includefile` with `--scope-to-include` | Scores this chromosome only: alignments to other chromosomes are dropped, and coverage, NG50s and switch rates are counted against this chromosome's bases |
| `--roh-bed` | In a run of homozygosity the two parents are the same, so parent labels there are noise. The assembly's copies in each run are assigned so that each parent gets one, and switches in or at the edge of a run are counted apart |
| `--roh-keep-agreeing-flanks` | A copy whose phase blocks on both sides of a run have the same parent keeps that parent |
| `--alpha 0.05 --beta 1e-6` | The phasing model: a stretch needs about ten more k-mer runs of the other parent than of its own to change parent. GQC's default `--beta 0.01` changes parent on about four, which makes many short false switches |
| `--dupminlength 1000` | A stretch covered twice counts as a false duplication from 1 kb |
| `-a minimap2` | The aligner (version 2.31, preset `asm5`) |

We report two regions for every assembly, as two runs in two folders:

- **Whole chromosome**: the command above.
- **Outside centromeres**: the same command plus
  `--excludefile $REPO/resources/HG002v1.1/censat_flank30kb/$CHR.censat.flank30kb.bed`, which leaves out the
  centromeric satellites with 30 kb on each side.

A run takes 7 to 25 minutes on 8 threads, chr20 to chr1; we allow each run 48 GB of memory.

## Output

Every run ends by writing `<prefix>/<assembly>.extendedstats.tsv`: a header line and one row with the numbers
assemblies are compared by.

| Column | Meaning |
|---|---|
| `uncovered_mat_bp`, `uncovered_pat_bp` | Scoreable benchmark bases that no phased alignment spans, per parent. The alignments are not cut at long indels here: a base skipped by a deletion of at least `--splitdistance` is a long-deletion base instead |
| `mismatches`, `short_indels` | Consensus errors: the assembly's base or indel matches neither parent |
| `snv_phasing`, `indel_phasing` | Phasing errors: the other parent's allele inside a phase block of one parent |
| `long_indels`, `long_del_bp`, `long_ins_bp` | Deletions and insertions of at least `--splitdistance` (10 kb) inside phased alignments, outside excluded regions, and their bases |
| `long_switches_outside_roh` | Switches between parents outside excluded regions and runs of homozygosity, with at least 100 kb of each parent on both sides, each side clearly assigned by its parent-specific k-mers |
| `phase_block_ng50_mb` | NGC50: the NG50 of GQC's alignment clusters, the stretches of the assembly aligned in order to one parent's chromosome with gaps under `--maxclusterdistance` |
| `uncovered_split_mat_bp`, `uncovered_split_pat_bp` | Uncovered bases as the general statistics file counts them, with alignments cut at `--splitdistance` |
| `false_dup_mat_bp`, `false_dup_pat_bp` | Benchmark bases covered more than once (`--scope-to-include`) |
| `hmm_switches`, `hmm_switches_outside_excluded`, `hmm_switches_outside_excluded_roh` | Every switch between phase blocks: all, outside excluded regions, and outside excluded regions and runs of homozygosity (`--roh-bed`) |
| `contigs`, `assembled_bp`, `contig_ng50_mb` | The assembly as given to GQC |
| `covered_bp`, `scoreable_bp` | Scoreable benchmark bases of both parents, and those covered |

A value the run does not report (false duplications without `--scope-to-include`, for example) is `NA`.
`<assembly>.longindels.tsv` and `<assembly>.largeswitches.tsv` list the events behind two of the columns. To put the
rows of several runs into one table:

```bash
gqcstats --no-write run1/gqc run2/gqc > all_runs.tsv
```

The folder also holds GQC's own statistics and BED files, described under
[Other output files](#other-output-files).

## All options

`assemblybench` and `GQC` are the same command.

**Required**

| Option | What it does |
|---|---|
| `-q`, `--queryfasta` FILE | The assembly: an indexed FASTA |
| `-r`, `--reffasta` FILE | The benchmark: an indexed FASTA with both haplotypes |
| `-p`, `--prefix` NAME | Output folder, made in the current folder; the log is `NAME.log` |

**Names and benchmark data**

| Option | Default | What it does |
|---|---|---|
| `-A`, `--assembly` NAME | `test` | Name of the assembly, used in every output file name |
| `-B`, `--benchmark` NAME | `truth` | Name of the benchmark, used in output file names (we use `HG002v1.1`) |
| `-c`, `--config` FILE | `benchconfig.txt` in the current folder | Config file naming the benchmark's data files |

**What is scored**

| Option | Default | What it does |
|---|---|---|
| `--includefile` BED | everything | Benchmark regions to score |
| `--scope-to-include` | off | Restrict every number to the chromosomes in `--includefile`: drop alignments to other chromosomes, use the included bases as the denominator of NG50s, scope the switch rates, and report collapsed sequence and false duplications |
| `--excludefile` BED | none | Benchmark regions to leave out, on top of runs of 10 or more Ns and the config's excluded regions |
| `--roh-bed` BED | none | With `--scope-to-include`: the benchmark's runs of homozygosity. The assembly's copies there are assigned so that each parent gets one wherever there are two or more, and switches there are reported apart |
| `--roh-keep-agreeing-flanks` | off | With `--roh-bed`: a copy whose phase blocks on both sides of a run have the same parent keeps that parent |
| `--dupminlength` N | 1000 | With `--scope-to-include`: the shortest stretch covered two or more times that counts as a false duplication, and the shortest collapse-credited stretch |
| `--structureonly` | off | Only the long-range structure of the assembly: skip the error, phasing and extended statistics |

**Phasing**

| Option | Default | What it does |
|---|---|---|
| `--alpha` P | 0.05 | Phasing model: the chance that a stretch of one parent shows the other parent's k-mers |
| `--beta` P | 0.01 | Phasing model: the chance of changing parent between neighbouring k-mer runs. Smaller values need more evidence for a switch (we use `1e-6`) |
| `--merquryblocks` | off | Find phase blocks with Merqury's rule in place of the model above |
| `--shortnum` N | 100 | With `--merquryblocks`: the most short switches allowed inside a phase block |
| `--shortlimit` N | 20000 | With `--merquryblocks`: the longest switch that counts as short |

**Alignment**

| Option | Default | What it does |
|---|---|---|
| `-a`, `--aligner` NAME | `minimap2` | Aligner: `minimap2`, `winnowmap2`, `wfmash` or `lastz` (it must be on the `PATH`) |
| `--mm2params` NAME | `none` | minimap2 settings: `none` (`-x asm5`), `asm10`, `asm20`, or `r100`, `r1000`, `r5000` (`-x asm5 -r N`) |
| `-t` N | 2 | Threads |
| `-m`, `--minalignlength` N | 500 | Shortest alignment used in statistics and error counts |
| `--nosplit` | off | Do not cut alignments at long indels |
| `--splitdistance` N | 10000 | Cut alignments at indels of this size or more; such indels are the table's long indels |
| `--maxclusterdistance` N | 10000 | Alignments of a contig closer than this on the benchmark form one cluster (the unit of NGC50) |
| `--dropwfmashextensions` | off | For wfmash alignments: drop the `_#` endings from sequence names |
| `-b`, `--bam` FILE; `--paf` FILE | none | Accepted, but this version does not read them: GQC always makes its own alignments |

**Contigs**

| Option | Default | What it does |
|---|---|---|
| `--mincontiglength` N | 500 | Shortest contig counted in the contig statistics |
| `--minns` N | 10 | A run of this many Ns splits a scaffold into contigs |
| `-n`, `--n_bedfile` BED | none | Locations of the assembly's N runs, if already known |

**Output**

| Option | Default | What it does |
|---|---|---|
| `--plots` | off | Also draw the plots (needs R). Without it a run writes its tables and BED files only |
| `--no-plots` | | Accepted for older scripts; it has no effect |
| `--vcf` | off | Also write the differences from the benchmark as VCF |
| `--variantfile` FILE | none | Use this file of the assembly's differences from the benchmark in place of finding them |
| `--debug` | off | Write detailed messages to the log |
| `-v`, `--version` | | Print the version and stop |
| `-h`, `--help` | | Print the options and stop |

## The table for earlier runs: gqcstats

`gqcstats` writes the extended stats table of finished runs from their output folders, without aligning again, and
prints the rows:

```bash
gqcstats <GQC output folder> [<GQC output folder> ...]
```

| Option | Default | What it does |
|---|---|---|
| `--no-write` | off | Print the rows only; write nothing into the folders |
| `--splitdistance` N | 10000 | The runs' `--splitdistance` |
| `--minalignlength` N | 500 | The runs' `--minalignlength` |
| `--matpattern` TEXT, `--patpattern` TEXT | `MAT`, `PAT` | Text that marks the benchmark's maternal and paternal sequence names |

## Other GQC commands

These are upstream GQC's other commands, unchanged in this version. Upstream's documentation is at
[gqc.readthedocs.io](https://gqc.readthedocs.io).

### Evaluating read sets

To report and plot statistics about discrepancies between a set of sequencing reads and a benchmark diploid genome, the program has a "readbench" command. First, the reads should be aligned to the diploid benchmark assembly with whatever aligner and parameters you feel are most accurate. The usage of the readbench command is

	readbench -b <reads_vs_benchmark.bam> -r <benchmark.fasta> -p <prefix_for_output> -B <benchmark_name> -R <readset_name>

Because it is evaluating more alignments than for an assembly evaluation, the readbench command takes longer to run than the GQC command. For this reason, it has a "--downsample" option which allows the user to pass a fraction between 0 and 1.0 that will cause read alignments to be randomly downsampled to include only that fraction of the alignments in its accuracy calculations. As with the GQC command, information about options can be obtained with "readbench --help".

### Comparing two assemblies

To compare two FASTA files for two different assemblies (a "query" assembly and a "reference" assembly) of the same genome (which need not be a benchmark genome), the program "assemblycompare" first phases the query assembly against the reference assembly using 40 basepair k-mers that are unique to one haplotype of the reference assembly. It then reports statistics for completeness of and discrepancies within alignments between query scaffolds and the appropriate haplotype of the reference assembly. The usage for "assemblycompare" is

	assemblycompare --q1fasta <queryhap1.fasta> --q2fasta <queryhap2.fasta> --r1fasta <refhap1.fasta> --r2fasta <refhap2.fasta> -p <prefix_for_output> -Q <query_assembly_name> -R <ref_assembly_name>

### Plotting GQC results for multiple assemblies together in single plots

It is possible to combine plots from multiple GQC assembly benchmarking runs into single plots using GQC's "multiplot" command. To produce plots containing the results from multiple GQC assembly benchmarking runs, create a tab-delimited input file with one line for each assembly GQC run. Each line's first four tab-delimited fields must be:

1. The path to the directory containing the assembly's "generalstats.txt" and other GQC output files. That directory should also contain the "alignclusterlengths.txt", the "singlenucerrorstats.txt", the "indelerrorstats.txt", and the "mononucstats.txt" files for that run.
2. The assembly name passed to GQC for the run (this is the string preceding ".generalstats.txt" in the general stats file name).
3. A label to be used for the assembly in legends and axis labels.
4. A shorter version of the label in the third column, for places where space is scarce. 

Optionally, you can add a fifth column to the assembly file containing a hex-formatted color (e.g., #6699CC) to be used in plots for that assembly. If you include a fifth column for one assembly, you must include five columns for all of them. If your file has only four columns, GQC's default colors will be used. The usage for "multiplot" is

	multiplot --inputfile <assembly file> --output <directory name for output plots> --config <GQC config file>

The config file option is not required if you have a GQC config file in your current working directory named "benchconfig.txt". The inputfile and output options are required, and the output directory will be created if it doesn't already exist.

## Other output files

Each command makes an output folder named by its `--prefix` (`-p`) option. Besides the extended stats table, an
`assemblybench` run writes a general statistics file and BED files there, and plots when `--plots` is given. This is
upstream's description of them.

### assemblybench outputs

#### General statistics file

A file called "<assembly_name>.generalstats.txt" will contain general statistics about the assembly. The fasta file is first split into contigs anywhere the sequence contains at least 10 consecutive Ns (this value can be modified with the option --minns), and the number of scaffolds and contigs, the total bases within them, and statistics like N50/L50, NG50/LG50, and auNG are reported.

Then, the program evaluates the alignments of the phased scaffold segments to their corresponding benchmark genome haplotype, and reports similar statistics (NGA50/LGA50/auNGA) for these alignments, as well as the total number of bases aligned to each of the two benchmark haplotypes.

For each of the benchmark heterozygote sites provided in the benchmark's heterozygote bed file, the program will determine which of the two parental benchmark alleles is present in any of the haplotype alignments that cover the site. Then, for individual contig alignments, it will tally the number of times heterozygous sites within the alignment switch from maternal to paternal or vice-versa. From these switches and the lengths of the alignments, a switch rate is calculated and reported.

In evaluating accuracy, GQC tallies the number of discrepancies within primary alignments, and determines whether each represents the alternate allele of a heterozygous site. It then reports numbers of substitution and indel discrepancies and the number of these that match or don't match the alternate haplotype. From the total number of discrepancies and the total number of aligned bases, it reports a phred-scaled quality value (QV).

For each mono-, di-, tri-, and tetra- homopolymer run in the benchmark's short tandem repeat BED files, the bench program examines the assembly alignments that intersect the STR region. If the alignment has no discrepancies, it is considered "correct". If not and the assembly has a same-base run of a different length, its length is tallied, and if it has a different sequence, it is tallied as "complex". In the general statistics file, these categories are reported as "correct", "fewer or more of the same base", or "erroneous alleles other than extensions or contractions".

#### BED files

The BED-formatted files produced by GQC include the following:

* excludedregions.<benchmark_name>.bed - regions that were excluded from analysis, either because they were in the config file's excluded regions, were not in regions specified with --includefile, and or were excluded with the --excludefile option
* nlocs.<assemblyhaplotype_name>.bed - regions with 10 or more Ns in the assembly haplotype (10 threshold can be modified with the --minns option)
* <assemblyhaplotype_name>.benchcovered.<benchmark_name>.bed - regions in the benchmark assembly covered alignments of assembly haplotype scaffolds
* testmatcovered.<assemlyhaplotype_name>.bed/testpatcovered.<assemblyhaplotype>.bed - regions in the assembly haplotype that align to maternal/paternal chromosomes in the benchmark
* <assemblyhaplotype_name>.errortype.<benchmark_name>.bed - benchmark locations of discrepancies in alignments, along with their locations in the test assembly haplotype
* <assemblyhaplotype_name>.mononucswithvariants.<benchmark_name>.bed - locations of benchmark mononucleotides covered by assembly alignments, with discrepancies

#### Plots

Plots are drawn only when the --plots option is given. Plot title names for the test assembly haplotype and the benchmark assembly are the names passed with the -A and -B options, respectively. The PDF-formatted plots currently produced by GQC are the following:

* <assemblyhaplotype_name>.benchcovered.<benchmark_name>.pdf - a karyotype plot of the benchmark diploid genome with maternal chromosomes on top and paternal chromosomes on bottom. Chromosomes are colored in wherever they are covered by an alignment of the tested assembly haplotype
* <assemblyhaplotype_name>.benchcoveredwitherrors.<benchmark_name>.pdf - same as the "benchcovered" plot, but with a wiggle plot of locations of discrepancies within alignments
* <assemblyhaplotype_name>.testcovered.<benchmark_name>.pdf - karyotype plot of test assembly scaffolds, colored to show where they align to maternal and paternal benchmark chromosomes
* <assemblyhaplotype_name>.indelsizestats.pdf - histogram of sizes of insertions and deletions within alignments of the test assembly haplotype to the benchmark genome
* <assemblyhaplotype_name>.mononuc_accuracy.<benchmark_name>.pdf - percent of mononucleotide runs accurate in the test assembly haplotype, plotted by mononucleotide length

### readbench sequencing read evaluation outputs

#### General statistics file

A file called "<readset_name>.generalstats.txt" will report the total number of aligned read bases, the total number of clipped read bases, the total number of discrepancies within alignments (with a rate of discprepancies per aligned megabase), and the breakdown of these discrepancies into substitution and indel changes.

#### Tab-delimited statistics files

* <readset_name>.singlenucerrorstats.txt - strand-specific nucleotide changes with the number observed and the rate they occur per aligned megabase. The first base in the reported change is the benchmark base (complemented if the read aligns along the reverse strand) and the second is the base reported within the read
* <readset_name>.indelerrorstats.txt - a tab-delimited file with the size of the observed insertion or deletion (negative is when bases from the benchmark are deleted in the read, positive when there are inserted bases in the read), the number observed, and the number observed per aligned megabase
* <readset_name>.readerrors.txt - a BED-formatted file with the locations of all tallied discrepancies between reads and the benchmark genome (keep in mind that when the --downsample option is used, these will not include all errors in all reads, just the ones in alignments that pass the downsampling threshold)

#### Plots

* <readset_name>.indelsizestats.pdf - a histogram of the observed rates of indel discrepancies per aligned megabase of read

## Credit

GQC was written by Nancy Fisher Hansen, a research scientist in the [Genome Informatics Section](https://genomeinformatics.github.io/), Department of Computer Science, Johns Hopkins University. Upstream's documentation is at [https://gqc.readthedocs.io](https://gqc.readthedocs.io). If you use GQC in your work, please cite: Hansen NF et al. A complete diploid human genome benchmark for personalized genomics. Cell, 189 (2026), pp. 4857-4875.e31. doi: [10.1016/j.cell.2026.06.016](https://doi.org/10.1016/j.cell.2026.06.016).

The changes of this version are ours ([PGA_CHANGES.md](PGA_CHANGES.md)). Please bring questions about them to us, not
to upstream GQC.
