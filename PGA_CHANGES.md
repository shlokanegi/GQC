# PGA changes to GQC

Branch `pga-v1.1.2` is GQC [v1.1.2](https://github.com/marbl/GQC/commit/ce20203) with the changes we evaluate the PGA
assemblies with ([PGA workflow](https://github.com/shlokanegi/pga_workflow)). We run GQC one chromosome at a time
against HG002 Q100 v1.1, with `--scope-to-include` and `--roh-bed`.

| Commit | What it changes | Why |
|---|---|---|
| `1321c7e` | `--scope-to-include`: every metric restricted to the chromosomes in `--includefile`: off-scope alignments dropped, the included bases as the NG denominators, switch counting fixed, ploidy-aware coverage (collapsed sequence, false duplications) | Scoring one chromosome of a diploid assembly at a time |
| `4c1e00e` | Under `--scope-to-include`, the last scaffold is traced from its own HMM probabilities | Stock GQC traced it from the previous scaffold's, and crashed with one scaffold |
| `2e40eaa` | A last scaffold without HMM timepoints gets no phase block | It crashed when all of that scaffold's markers carry both haplotypes |
| `ba4bf3b` | `<assembly>.alignclusters.tsv`: every alignment cluster behind NGC50, with its place on the benchmark | To see which stretches make the phase-block NG50 |
| `d8f5c30` | HMM switches also counted outside excluded regions | Coverage, QV and the other switch rate already leave those regions out |
| `9a19f1c` | `--roh-bed`: the assembly's copies in runs of homozygosity are assigned so each parent gets one; switches there are reported apart | The HMM's labels are noise where the two haplotypes are the same |
| `1afb0c0` | `--roh-keep-agreeing-flanks`: a copy whose flanks are both one parent keeps that parent | Relabeling it put a two-switch island inside one parent's stretch |
| `b2ca088` | `--no-plots` | Plots cost time and space for every assembly |
| `45208fd` | Plot legends beside the bars, wider pages, clearer labels | Legends covered bars and names |
| `7c7dfd5` | `<assembly>.extendedstats.tsv` at the end of every run, and `gqcstats` for runs made before | The numbers we compare assemblies by, written by GQC itself instead of separate scripts afterwards |
| `fe2dfe6` | Plots only with `--plots` (`--no-plots` still accepted) | Tables first; plots when asked for |
| `36d62a0` | `assemblybench --version` reports `1.1.2+pga` | To tell this version from upstream GQC and from earlier copies |
| `227a12d` | `resources/HG002v1.1/`: per autosome the include, runs-of-homozygosity and centromere BEDs, the excluded-regions file our evaluations use, and a config for the public resource bundle | With these and the two public downloads a run can be set up exactly as ours are |

The commit messages give the details; the README's "Output" section defines the table's columns. Tested: the
branch's code before `7c7dfd5` is file for file the GQC our evaluations ran, and the extended stats table equals the
table our evaluation scripts made, on all 23 runs compared.

Upstream has since fixed the last-scaffold crash its own way (`3ff7d78`) and added more commits; this branch does not
include them yet.

## Install and run

The [README](README.md) has the steps: the programs GQC calls, installing this branch, the inputs, the command we
run and every option.

## Rules for this branch

- Commits are only added, never rewritten, so every commit the workflow names stays reachable.
- Moving to a newer upstream GQC starts a new branch, `pga-<upstream version>`.
