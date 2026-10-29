# guideseq_pipeline

<!-- TODO: rewrite these bullets into prose -->

## What it is
- Counts sgRNAs with UMI deduplication from guideseq amplicon sequencing in *Cryptococcus neoformans*, then scores genes with MAGeCK MLE.
- Three scripts in `scripts/`, run in order:
  1. `guideseq_cutadapt.py`: trims paired reads with cutadapt. The settings are hardcoded:
     - `-g acaccggcagggtatactgttg`: removes the 5' adapter from R1, leaving the sgRNA at the start of the read
     - `-q 25`: trims at quality 25
     - `-e 0.2`: allows an adapter error rate of 0.2
     - `-m 20:10`: drops pairs where R1 is under 20 bp or R2 is under 10 bp
     - `-M 31:`: drops pairs where R1 is over 31 bp; no maximum for R2
     - `--max-n 0`: drops reads containing N
  2. `guideseq_align.py`: counts reads per sgRNA. The steps:
     - Takes the first 20 bp of R1 and looks it up in the guide library. Only exact matches count.
     - Takes the first 10 bp of R2 as the UMI.
     - Per sgRNA, clusters UMIs with umi_tools `UMIClusterer(cluster_method='directional')` at threshold 1. This step is skipped when an sgRNA has only one UMI.
     - Prunes low-count UMIs: a UMI is kept only if its read count is above `max(int(log2(n_reads + 1) - 2), 2)`, where `n_reads` is the number of reads for that sgRNA.
     - Files from the same sample (lanes) are combined before deduplication.
  3. `guideseq_mageck.py`: builds MAGeCK count and design tables from the `.pickle` files written by step 2, filters them, and runs `mageck mle`. The steps:
     - **Outlier filter on the initial (NT0) samples.** sgRNAs are grouped by how many UMIs they have. Within each group, the cutoff is `Q3 + (0.5 + 0.25 * num_umi) * IQR` of `log10(count + 1)`. sgRNAs at or above the cutoff have their counts set to 0.
     - **Low-count filter (default mode only).** sgRNAs with fewer than 10 counts in any NT0 replicate are dropped.
     - **Gene filter.** Genes with only one sgRNA left are dropped.
     - **MAGeCK call:** `mageck mle --norm-method total --no-permutation-by-group --threads 4`.
     - **Default mode:** compares `<sample>_NT0` against `<sample>_<condition>` for each row of the sample sheet.
     - **`--synthetic` mode:** compares the first row of the sheet (WT) against each later row (mutant), all at NT0. The low-count filter is not applied in this mode.
- Settings are hardcoded defaults in each script's `settings` class. The default guide library is anchored to the repo root, so a fresh clone runs without editing it.

## Setup
- Conda env (Linux, exact builds): `conda env create -f environment/guideseq_environment.yml`, then `conda activate guideseq`.
  - If the exact builds won't install, these are the key versions: python 3.10.8, cutadapt 4.2, umi_tools 1.1.2, mageck 0.5.9.5, numpy 1.24.1.
  - Python 3.10 or newer is required, because the scripts use `match`.
- Fastq names must follow the Illumina pattern `<sample>_S<n>_L<nnn>_R1_001.fastq[.gz]` (with a matching `_R2_`). Trailing `_S<n>` / `_L<n>` fields are stripped to get the sample name.
  - For the MAGeCK step, sample names must be `<strain>_<label>`, e.g. `25_3_NT0`, `25_3_ypd`.
- Run it:
  ```
  python scripts/guideseq_cutadapt.py -d run/reads/ -o run/trimmed/ -l run/logs/
  python scripts/guideseq_align.py    -d run/trimmed/ -o run/counts/ -p
  python scripts/guideseq_mageck.py   -d $PWD/run/counts/ -o $PWD/run/mageck/ -s data/strains_MHHM08.csv
  ```
  - The example paths are relative to the repo root. Keep the three scripts together in `scripts/`, because `guideseq_align.py` imports `guideseq_cutadapt` from there.
  - `-p` on `guideseq_align.py` is required. `guideseq_mageck.py` reads only the `.pickle` files.
  - Give `guideseq_mageck.py` absolute paths. See Known issues.
  - Use `--lib data/cn_libraryv2_AB.csv` on `guideseq_align.py` for the v2 library.
  - Other options for `guideseq_mageck.py`: `--conditions ypd,...` (default `ypd`), `--init NT0` (default), `--synthetic`.
  - Other options for `guideseq_align.py`: `--no-combine`, `--no-csv`, `--no-prune-low-counts`, `--calculate-distance`.

## Data
- `data/cn_libraryv3.csv`: guide library v3, the default. No header, CRLF line endings. Columns:
  1. target transcript (`CNAG_xxxxxT0`)
  2. guide sequence (20 bp)
  - 21,352 guides, 5,521 transcripts
- `data/cn_libraryv2_AB.csv`: guide library v2 (AB), same format. 19,958 guides, 4,979 transcripts.
- `data/strains_MHHM08.csv`: sample sheet for the MHHM08 run. One row per strain, with replicates separated by commas. No header.
  - Every row must have the same number of replicates.
  - `guideseq_mageck.py` adds `_NT0` / `_<condition>` to each entry to find the matching `.pickle` files.
  - TODO: explainer for the sample sheets, i.e. what the IDs mean, the default vs `--synthetic` layout, and why `37_1,37_2` sits among the `_3,_4` pairs.

## Output
- `guideseq_cutadapt.py`:
  - `<out>/<sample>_R1_trim.fastq` and `_R2_trim.fastq`
  - `<logpath>/<sample>_R2_<suffix>.log`, only if `-l` is given
- `guideseq_align.py`:
  - `<out>/<sample>.csv`, one per sample. It has a header and these columns:
    1. `CNAG`
    2. `sgrna`
    3. `pre_umiprune_counts`: reads
    4. `post_umiprune_counts`: reads remaining after UMI clustering and pruning
    5. `num_umi`
    6. `distro_umi_optional`: only filled with `--calculate-distance`
  - There is also one extra row, `none,unmapped,...`, for reads whose sgRNA isn't in the library.
  - `<out>/<sample>.pickle` with `-p`: the full per-sgRNA object, which is the input to step 3.
- `guideseq_mageck.py`, per comparison. `<name>` is the last sample in the comparison, e.g. `25_4_ypd`.
  - `<out>/<name>.txt`: the MAGeCK count table
  - `<out>/<name>_design.txt`: the design matrix
  - `<out>/<name>/`: MAGeCK MLE output (`<name>.gene_summary.txt`, `<name>.sgrna_summary.txt`, ...) plus `<name>.log`

## Provenance
- Copied from `~/scripts/alignv2` on sif (Oct 2026). That folder had a 5-commit git history (Aug 2025, remote `manningyh/alignv2`) and uncommitted edits. This repo starts fresh and does not carry that history.
- The scripts here are the uncommitted working copy, which is what produced the data, not the last commit on `manningyh/alignv2`. Last modified:
  - `guideseq_cutadapt.py`: 2025-08-27
  - `guideseq_mageck.py`: 2026-01-16
  - `guideseq_align.py`: 2026-03-16
- The only edits are path changes so it runs from a clone:
  - `REPO` root added to `guideseq_align.py` and `guideseq_mageck.py` (plus `import os` in `guideseq_align.py`, which didn't import it)
  - the default guide library (`settings.library` in `guideseq_align.py`, `settings.libpath` in `guideseq_mageck.py`) now points to `data/cn_libraryv3.csv` instead of `/home/manning/scripts/alignv2/cn_libraryv3.csv`. Same file, same default.
- `settings.libpath` in `guideseq_mageck.py` is never actually read (see Known issues). It was anchored anyway so no machine-specific path ships.
- `environment/guideseq_environment.yml` is the env as exported in Oct 2026, not necessarily as it was at run time.
- The env also contains packages the pipeline doesn't use (e.g. fastani, jupyter/ipykernel, matplotlib, seaborn, mpl-scatter-density, pyahocorasick). They were left in so the export stays true.

## Known issues (not fixed)
The code is kept as it ran. These are documented here rather than fixed.
- **`guideseq_mageck.py` needs absolute paths.** It runs `os.chdir` into each MAGeCK output folder before calling `mageck`. With a relative `-d`/`-o`, the count and design paths no longer resolve, and nor does the next output folder.
- **`--lib` is ignored by `guideseq_mageck.py`.** It is parsed into `settings.libpath`, which nothing reads. The guide-to-gene mapping comes from the `.pickle` files instead.
- **`--no-combine` skips deduplication.** With `--no-combine`, `guideseq_align.py` writes raw counts without UMI clustering or pruning, whatever the other flags say.
- **Unused `-t` setting.** `-t` (threads) is accepted by `guideseq_align.py` but not used. `guideseq_cutadapt.py` uses it, defaulting to 1, next to the comment "sif can't handle more than 1 thread".
- **Hardcoded filter values.** These are not exposed as options: `counts_floor = 10`, `guide_threshhold = 1`, the IQR cutoff formula, and MAGeCK `--threads 4`.
- **Multi-lane inputs leave a combined file that reruns pick up.** When a sample has several R1/R2 files, `get_fastq_and_sanitize` concatenates them into `<sample>_R1_<suffix>` / `_R2_<suffix>` in the input folder. A second run then sees that combined file as well. Clear it before rerunning.
- **Reruns can also pick up trimmed files.** If `-o` is not given, `guideseq_cutadapt.py` writes trimmed files into the input folder, where a later run will also pick them up.
- **Sample-name matching is prefix-based.** Files are grouped with the glob `<sample>_*R1_*`, so a sample name that is a prefix of another (e.g. `25` vs `25_3`) can pull in the wrong files.
- **Dead code.** `collapse()` in `guideseq_align.py` is never called, and would fail if it were (it modifies a dict while iterating over it).
- **All reads are held in memory.** `parse_fastq` loads every sequence line into memory.
- **`-h` doesn't help.** It prints "no help for you here yet, sorry!".

## TODO
- [ ] citation / paper link
- [ ] license
- [ ] author / contact
- [ ] GEO/SRA accession for the raw reads
- [ ] explainer for the sample sheets (see Data); possibly ship the other sheets (`_single`, `_synthetic`, replicates) once they're documented
- [ ] what libraries v2_AB and v3 are (design, source, which screens used which)
- [ ] add the plotting scripts used for the paper figures
- [ ] add a small demo dataset, so we and reviewers can check that a clone runs end to end and gives the expected output
