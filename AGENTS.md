# AGENTS.md

Rules for every agent (and human) working in this repository.
Read this file fully before creating, moving, renaming or deleting anything.
This is the only agent instruction file; do not create CLAUDE.md, .cursorrules or similar.
Read [MEMORY.md](MEMORY.md) before you start: it holds the facts and decisions recorded so far.

The rules follow those of the `arg-globe-soil` repository, adapted to a
pipeline in three parts: PEMA (Nextflow), stand-alone scripts, and an R
`targets` pipeline, as in the `trec-coastal-microbiome` repository.

## Layout

```
.
├── AGENTS.md        this file
├── README.md        what the project is, the parts and stages, how to run, decisions log
├── MEMORY.md        snapshot of the Claude project memory (see "Session log")
├── config.yml       parameters, thresholds, seeds, pinned versions
├── pema.yaml        PEMA's own parameters file
├── nextflow.config  settings of this project for PEMA's Nextflow run
├── _targets.R       the targets pipeline: statistics, ecology, figures
├── renv.lock        R package versions
├── renv/            activate.R and settings.json of renv. Its library is not in git.
├── .Rprofile        starts renv
├── .gitignore
├── julia/           Project.toml and Manifest.toml of the network inference (FlashWeave)
├── R/               the functions the targets call, one file per topic
├── scripts/         everything that runs outside targets, and the SLURM job files
├── data/
│   ├── raw/         immutable inputs: fastq/, ena_samples_xml/, mock_fastq/. Not in git. fastq may be a symlink.
│   ├── external/    shared spatial datasets. Not in git. A symlink; on the workstation only.
│   ├── reference/   reference databases: crest4/, faprotax/, metatraits/, rrndb/, zymo/. Not in git.
│   ├── metadata/    sample metadata as TSV. In git.
│   ├── MANIFEST.sha256   checksums of data/raw. In git.
│   └── SOURCES.tsv       origin, version, date, checksum of every external dataset and tool. In git.
├── results/         all generated output. Not in git.
│   ├── tables/      .tsv
│   ├── plots/       .png / .pdf
│   ├── objects/     .rds, .tif, .gpkg, fasta, a tool's own output folder
│   └── logs/        one log per script, the SLURM logs
├── manuscript/      final figures and tables only. In git.
└── scratch/         throwaway work, Nextflow's work folder, container images. Not in git.
```

- Nothing else goes in the root, and no other folders are created at the top
  level or inside `results/`. If something does not fit, stop and ask.
- Maximum depth is three levels: `folder/folder/file`. Exceptions: the
  contents of `data/raw/`, `data/external/` and `data/reference/` stay as
  delivered, and a tool that writes its own output directory keeps it intact
  as `results/objects/NN_toolname/`.
- The folders and files of the analysis before PEMA 3 (`ena_data/`,
  `dada2_output/`, `pema215/`, `spatial_data/`, `output/`, `figures/`, old
  files in `results/`) are kept on disk and ignored by git. Do not read them
  in new code, and do not delete them.

## The three parts

1. **Reads to ASVs: PEMA.** `scripts/03_trim_primers.sh` and
   `scripts/04_run_pema.sh`. PEMA 3 is a Nextflow pipeline; its parameters are
   in `pema.yaml`, and its output tree is kept intact in `results/objects/04_pema/`.
2. **Stand-alone scripts.** What needs a tool of its own or runs long: the
   downloads (`01*`), the cuts of the spatial layers (`02*`), the taxon tables
   (`05`), FAPROTAX 2 (`06`), metaTraits (`07`), the network inference in
   Julia (`08*`), the phylogeny (`09`) and the 16S copy numbers from rrnDB (`10`).
   The mock community check (`11*`) stands apart: it runs part 1 on public
   runs of communities of known composition and scores them. It reads nothing
   from stages 03 to 10, and no other stage or target reads its output.
3. **Statistics, ecology and figures: targets.** `_targets.R` calls the
   functions in `R/`. It reads only `config.yml`, `data/metadata/` and the
   files the scripts wrote to `results/`. It never goes online.

A new statistic or figure goes into the targets pipeline. A new script is for
a step that needs another tool, another language, or the internet.

## Scripts: one script, one prefix

- A script is named `scripts/NN_verb_object.ext`: two-digit stage number,
  lowercase snake_case, extension gives the language. Numbers follow
  dependency order; sub-steps use letters (`02a_`, `02b_`).
- Every file a script writes starts with that script's stage number and goes
  in the `results/` folder for its type: `scripts/05_build_taxon_tables.R`
  writes `results/tables/05_taxa.tsv` and `results/logs/05_build_taxon_tables.log`.
- A script writes only files with its own prefix. It reads only from `data/`,
  `config.yml`, `pema.yaml` and `results/` files with a lower stage number.
- Exceptions, the only code that goes online:
  - the download scripts (`01a_` to `01g_`) write to `data/raw/`,
    `data/external/` and `data/reference/`. There the files keep the names
    their provider gave them. A download script writes under a temporary name
    and renames the file when it is complete, never deletes or overwrites a
    file that exists, and is run by hand. Every dataset it adds gets a row in
    `data/SOURCES.tsv`.
  - `04_run_pema.sh` and `11b_run_pema_mock.sh` pull containers, the crest4
    database and query NCBI.
- Every script starts with a header comment: purpose, inputs, outputs, how to run.
- The SLURM job files (`scripts/run_*.sbatch`) only set up the environment
  and call the scripts in order, one log each. They hold no analysis.
- When a stage is added, renamed or removed, update the stage table in
  README.md in the same commit.

## Targets: one function per step

- `_targets.R` is the list of steps: read it top to bottom to see what is
  computed from what. Each target calls one function of `R/`.
- `R/` has one file per topic (`samples.R`, `community.R`, `diversity.R`, ...).
  Every function has a comment above it saying what it returns and why.
- A target that writes a table or a figure returns the path
  (`format = "file"`): tables to `results/tables/`, figures to
  `results/plots/`, both named `<topic>_<what>`, such as
  `diversity_alpha.tsv`. Manuscript figures and tables go to `manuscript/`
  as `fig_NN_slug.png`, `figS_NN_slug.png`, `tab_NN_slug.tsv`.
- Parameters come from `config.yml` (read once in `_targets.R` as `config`).
- The `_targets/` store is never committed.

## Readability first

The reader is a mid-level bioinformatician, not a software engineer. Code is
written for that person to read top to bottom. When shorter and clearer
disagree, choose clearer.

- Scripts are linear: libraries, config, read inputs, analysis steps in
  order, write outputs. Mark the steps with numbered section comments
  (`# 1. Load data ----`).
- In `R/`, a function is one step of the analysis, written linearly inside.
  No functions that return functions, no classes (R6, S4), no metaprogramming
  (`eval(parse())`, `!!`, `{{ }}`, `get()`/`assign()`). A helper is written
  only when the same block is needed three or more times.
- Name intermediate results and keep pipes short (about five steps). A `for`
  loop is fine; do not replace it with nested `map`/`apply` calls to save lines.
- Descriptive names: `taxa_counts`, not `df2`, `tmp` or `x`.
- Comments say why, in biological or analytical terms, one line before each
  block. Do not narrate what the syntax does.
- Use packages already in `renv.lock`. Do not add a dependency to save a few lines.
- No engineering boilerplate: no argument parsers, no layers of `tryCatch`,
  no input validation for cases that cannot happen. A script that fails
  should fail loudly where the problem is.
- Bash: `set -euo pipefail`, one command per step, in order. No dense
  `awk`/`sed` one-liners without a comment explaining them.
- A script or an `R/` file longer than about 300 lines is split by topic.
- Do not refactor working code for style unless asked.

## Data

- `data/raw/` is read-only. New raw data is added by a human, who then
  updates `data/MANIFEST.sha256`.
- `data/external/` is shared with other projects. Apart from a download
  script adding files, nothing there is edited, renamed, moved or deleted
  without asking.
- Anything derived from raw data is a result and belongs in `results/`.
- The sample id is the ENA run accession (`ERR...`), column `sample_id`. It
  is the join key everywhere. Never rename or reformat it.
- Everything in `results/` must be regenerable from `data/` + code +
  `config.yml`. Deleting inside `results/` is safe; deleting inside `data/`
  is forbidden.
- Tables are TSV, R objects `.rds`. No `.xlsx`, no `.RData` workspaces.

## Paths and environments

- Run everything from the repository root. All paths are relative to it.
  Never `setwd()`. No absolute paths, no `~`, no hostnames in code. Where the
  data physically lives is handled per machine by symlinks (`data/raw/fastq`,
  `data/external`).
- The conda environment is `trec-soil`, the one of the TREC repository
  (`environment.yml` there). Do not create another one. R packages are in
  `renv.lock`: after adding one, `renv::snapshot()`.
- Tools that are not in `trec-soil` (cutadapt, MAFFT, FastTree) run from the
  container images pinned in `config.yml`: Apptainer on the cluster, podman
  on the workstation. PEMA's containers are pinned by PEMA itself.
- Julia comes from the cluster module; its packages are pinned in `julia/`.

## Cluster (EMBL, SLURM)

- The clone lives on `/scratch`; jobs are submitted from its root.
- Three job files, chained with `--dependency=afterok`:
  `scripts/run_pema.sbatch` (stages 03, 04), `scripts/run_scripts.sbatch`
  (05 to 10) and `scripts/run_targets.sbatch` (`renv::restore()`, `tar_make()`).
- A fourth job file, `scripts/run_mock.sbatch` (stage 11, the mock community
  check), is submitted on its own, before the three. Its PEMA runs keep
  Nextflow's record of finished steps in `scratch/nextflow_cache_mock_*`, not
  in `.nextflow/`, so that `-resume` of the full PEMA run is not disturbed.
- Every job loads `Miniforge3`, activates `trec-soil`, sets a UTF-8 locale and
  one BLAS thread per core, as the TREC job files do.
- `data/external` does not exist on the cluster: the cuts of the spatial
  layers (`results/objects/02*`, `results/tables/02*`) are copied there.

## Git

- Commit: code, `config.yml`, `pema.yaml`, environment files, `data/metadata/`,
  the manifest and sources tables, `manuscript/`.
- Never commit: `data/raw/`, `data/external/`, `data/reference/`, `results/`,
  `scratch/`, `_targets/`, `.RData`, `.Rhistory`, credentials (the NCBI API
  key is an environment variable), or any file over 5 MB.
- Stage files by name. Do not use `git add -A` or `git add .`.
- One logical change per commit; the message says which stage or topic it
  touches, e.g. `05_build_taxon_tables: keep unresolved genera at family`.
- Commit or push only when asked.

## Conduct

- Edit files in place. No `_v2`, `_new`, `_final`, `_fixed`, `_backup`, and
  no dates in file names. Git is the history.
- Experiments, one-off checks and debugging go in `scratch/`. Do not leave
  temporary files outside it.
- Do not reorganise, renumber or rename existing stages or targets unless asked.
- Record non-obvious analytical decisions (filters, thresholds, excluded
  samples and why) as a dated line under "Decisions" in README.md.
- Never edit the three reference folders: `trec-coastal-microbiome`,
  `arg-globe-soil`, and the manuscript folder `crete_soil_ms`.

## Memory and long runs (workstation)

The workstation has 32 GB of memory, shared with other sessions and their
jobs. When it runs out, the kernel kills processes across the machine.

- Look before starting R: `free -g`, and `ps -eo rss,etime,cmd --sort=-rss | head`.
  One heavy job at a time.
- Run a heavy R job under a limit, so that it stops alone:
  `(ulimit -v 12000000; Rscript ...)`.
- `/tmp` is kept in memory on this machine. Large temporary files go in `scratch/`.
- A run of more than a few minutes is started detached from the session.
- The full PEMA run (140 samples) belongs on the cluster. On the workstation
  PEMA is run on a subsample only (README, "Testing on the workstation").

## Session log

A record of how the repository was built, one dated section per session: the
request verbatim, what was built, what was decided and why, what was checked
and what was not verified. Add a section when a stage or a topic is added or
changed, and refresh `MEMORY.md` from the Claude project memory in the same
session.

### Rewrite on PEMA 3, TREC analyses and targets (2026-12-02)

**The request, verbatim.** "Check and NOT edit these :
/mnt/data/projects/trec-coastal-microbiome,
/mnt/data/cloud/Dropbox/10_projects/crete_soil_ms. The aim is to transform
this pipeline based on the work on TREC with the aim to expand the
crete_soil_ms. The pipeline will run on EMBL cluster with the latest PEMA 3.0
version and FAPROTAX db2, metatraits, DA with Ancombc2 and Maaslin, Network
analysis like the one in trec repo. Keep provenance and Agants.md like
arg-globe-soil. also add the MEDALUS-R spatial dataset. simplicity and human
readability first like the arg0-globe-soil repository."

Answers to four questions: MEDALUS-R "add it in datasets/spatial_data/";
DADA2 ASVs in PEMA 3; a new branch on which the old scripts are replaced;
port everything of the earlier analysis. The first plan (numbered scripts and
`run_all.sh` for everything, a new conda environment) was returned with: "yes
and use auto mode. use conda env of trec-soil and renv. PEMA is running as a
nextflow. the scripts have network analysis julia, and metatraits and
faprotax-db2. and finally the R targets pipeline makes all statistics ecology
and figures".

**What was built.**

- Branch `pema3-pipeline`. The 18 tracked scripts of the earlier analysis
  were removed with git; the two metadata tables moved to `data/metadata/`;
  the 140 sample XML and five results files were taken out of git and kept on
  disk. `.gitignore` was rewritten. Nothing on disk was deleted.
- The layout of this file; `config.yml`, `pema.yaml`, `nextflow.config`;
  `renv.lock` started from TREC's, with SRS, uwot, ucie and picante added and
  castor raised to 1.8.8; `julia/` copied from TREC.
- Scripts `01a` to `09` and three SLURM job files (README, stage table).
- The targets pipeline: `_targets.R` (124 targets) and ten files in `R/`.
- `data/SOURCES.tsv` (28 rows) and `data/MANIFEST.sha256` (420 files).
- In the shared spatial folder, added: `medalus_r/` (downloaded),
  `ESDAC_CATENA_Desertification2018_RasterFiles/` and
  `g2_erosion_crete_panagos2014/` and `hwsd2_tables/` (copied by hand from
  the old project folder and the Dropbox code archive).
- The crest4 database (4 GB) is in `data/reference/crest4/` on the
  workstation, downloaded by the test run.

**Decided, and why.** The dated lines under "Decisions" in README.md. The
ones that change results: primers removed with cutadapt (the reads carry a
spacer of 0 to 6 bases); tests on sites beside tests on samples; layers read
on their own grid with the Greek Grid datum; aridity 3.1; taxa above genus
kept in the network.

**Checks.**

- Stage 03 on four samples (50,000 pairs each): 94 to 96 % of the pairs keep
  both primers; trimmed reads start in one frame.
- PEMA 3.0.0 on those four samples with podman, all steps: 3,975 ASVs, their
  lengths on a few values (404, 429, 405, 430), 66 % of the ASVs with an NCBI
  id, the recorded commit equal to the one in `config.yml`.
- Stages 05, 06, 07, 08a and 09 on that output; 08b (FlashWeave 0.19.2 in the
  `julia:1.11` container) on a synthetic table.
- `01b` rebuilds the tracked attributes table exactly (same sorted checksum).
- Stages 02a and 02b on the workstation; the sample table of the targets
  pipeline against the earlier one: 110 of 138 samples keep their 2018 ESA
  class (README, Decisions, for the other 28).
- The whole targets pipeline on a synthetic table of 140 samples (mixtures of
  the four real test samples), with 199 permutations and four variables for
  the differential abundance.

**Added in the same session: 16S copy numbers from rrnDB.** The request,
verbatim: "In addition add the rrnDB normalization step likeA high-throughput
and time-efficient Nanopore full-length 16S rRNA gene sequencing protocol for
synthetic microbial communities and Check this
https://doi.org/10.1016/j.ymeth.2025.04.003 paper on how the use the rrnDB."
With it the user pasted a note of someone else proposing ANNA16 (Miao et al.
2024, doi:10.1038/s41598-024-64658-5) "as a step instead of integrating the
rrndb".

- Built: `scripts/01f_download_rrndb.sh`, `scripts/10_join_rrndb.R`,
  `correct_copy_number()` and `community_copy_number()` in `R/community.R`,
  `phyla_copy_corrected()`, one more distance (`bray_copy_corrected`) and the
  column `mean_copy_number` in the diversity table.
- Decided: the corrected abundances stand beside the read-based results
  (README, Decisions). rrnDB as asked; ANNA16 was not added.
- Not done: the paper is closed access (ScienceDirect and Europe PMC refuse,
  Unpaywall lists no open copy, no pipeline code of the authors was found), so
  how it uses rrnDB was not read. A trial of ANNA16 in a container was
  stopped by the permission settings of the session and not repeated.

**Found on the way.**

- The rrnDB server does not send the certificate of its issuer; `01f` fetches
  and checks it instead of switching the check off.
- FAPROTAX 2.1 updates the R package castor by itself when it is older than
  1.8.8, in the library it runs from. It did so once in this session (the
  renv library of this repository; the cache entry of TREC's castor 1.8.7 was
  not touched). `06` now stops before FAPROTAX can do that.
- podman on Fedora needs two settings for PEMA (`nextflow.config`); PEMA's
  crest4 step needs the full path of the database folder (`04` fills it in).
- `picante::pd()` returns no value on a tree rooted by `castor`; Faith's PD
  is computed on the unrooted tree, which gives the same numbers.
- The citation fields of the older layers in `data/SOURCES.tsv` (CLC, HWSD2,
  HILDA+, G2, EU-DEM, GADM, geology) were written from memory and file names,
  not copied from the providers' pages.

**The run on all samples, subsampled (2026-12-02 to 03).** All 140 samples at
15,000 read pairs each, on the workstation, with the settings of `config.yml`
except the common depth (4,000 reads instead of 10,000):

- Stages 03 and 04 (PEMA with podman, 1,123 steps): 94 % of the pairs keep
  both primers; 21,224 ASVs, their lengths on 404 to 430 bases; 48 % of the
  raw pairs end as non-chimeric reads (shallow samples denoise worse; the
  earlier analysis kept 55 % at full depth).
- Stage 05: 956 taxa; 138 of 140 samples kept, the two left out
  (ERR3697689, ERR3697762) being the two the earlier analysis left out.
- Stages 06 to 10: 101 FAPROTAX functions; 53 % of the reads in taxa matched
  to metaTraits (22 % at genus); a network of 943 edges between 425 taxa; a
  tree of 7,052 ASVs; copy numbers from genus for 19 % of the reads, from
  order or above for 46 %.
- The targets pipeline, all 124 targets with 9,999 permutations and the 21
  variables of the differential abundance: 4 hours 8 minutes, no error.
  ANCOM-BC2 took 8.4 minutes per variable on 8 cores (316 taxa), MaAsLin 3
  2.7 minutes. Both methods agree on 3 taxa for elevation, 3 for mean
  temperature, 2 for the aridity index and 1 for precipitation, and on none
  for the desertification layers. These numbers are of the subsample.
- Changed after reading that run, and tested on fifty taxa only, not in a
  full rerun: p-values removed where ANCOM-BC2 fitted no model (2 to 6 taxa
  per contrast); the flag of the MaAsLin 3 prevalence model carried into the
  summary; eleven phyla and "other" in the phylum figure; map cells drawn as tiles.

**Not verified, or not done.**

- Nothing was run on the EMBL cluster: the job files, the Nextflow module
  name, Apptainer, the Julia 1.8.0 module with the 1.8 manifest, and network
  access from the compute nodes are untested. On the workstation PEMA ran
  with podman and FlashWeave with Julia 1.11 in a container.
- PEMA was not run at full depth. Read retention, the number of ASVs, the
  samples kept at 10,000 reads and every result of the statistics will
  differ from the subsample.
- `01a_download_reads.sh` was not run (the reads were already on disk); its
  manifest check was not exercised on a fresh download.
- The manuscript figures are single plots; no multi-panel figure was composed,
  and nothing was compared with the figures of the manuscript.
- The rank positions of the crest4 lineage were read off the test output and
  not checked against the NCBI ranks of the same taxa.
- FlashWeave was run with the settings of `config.yml` only; the
  heterogeneous mode was not compared.
- Nothing was committed or pushed. The branch `pema3-pipeline` holds the
  removals and the two renames staged; the new files are untracked.

### Mock community check (2026-12-02 to 2026-12-05)

**The requests, verbatim.** "make a /deep-research for the best mock
communities datasets to test a 16s amplicon study pipeline . this is a sanity
check for pema 3.0 prior to running it. It will run on the EMBL cluster.
examples: Systematic improvement of amplicon marker gene methods for increased
accuracy in microbiome studies and A high-throughput and time-efficient
Nanopore full-length 16S rRNA gene sequencing protocol for synthetic microbial
communities." Then, on the report: "implement them to the pipeline in order to
run it on the cluster later".

**What was built.**

- The research report and its five notes files, in `scratch/reports/` and
  `scratch/research_notes/` (not in git).
- `scripts/01g_download_mock_reads.sh`; stage 11 (`11a_trim_mock_primers.sh`,
  `11b_run_pema_mock.sh`, `11c_score_mock.R`); the job file
  `scripts/run_mock.sbatch`; the block `mock` in `config.yml`.
- `data/metadata/mock_runs.tsv` (the six runs, their mock set and primers),
  `filereport_read_run_mock.tsv` (ENA's file report, fetched 2026-12-05) and
  `mock_zymo_expected.tsv` (the eight bacteria, their genus in crest4 and
  theoretical 16S share).
- Twelve lines in `data/MANIFEST.sha256` and two rows in `data/SOURCES.tsv`.

**Decided, and why.** The lines of 2026-12-05 under "Decisions" in README.md.
The ones to remember: each mock set is its own PEMA run with its own Nextflow
cache folder; the expected sequences come from the genomes; the verdict
judges the settings, and what depends on the source library or the database
is a note.

**Checks, on the workstation (podman, 4 cores, in a git worktree).**

- `01g`: the twelve fastq downloaded (ENA closed several connections; the
  retries completed them); each md5 equal to ENA's; the Zymo archive equal to
  the sha256 in `config.yml`; a second run found everything in place.
- `11a`: both primers in 95 % of the Holm pairs and 99 % of the others.
- `11b`: the four PEMA runs finished in 15 minutes, the sets of one run
  included; no `.nextflow/` folder appeared in the root. Run a second time,
  every step of every set was taken from its cache (94, 15, 17 and 152 steps).
- `11c`: twelve expected sequences per primer pair, as the research had
  computed; the six verdicts and the notes as written in README.md.
- The chimera note was checked without DADA2, by the species of the two ends
  of each trimmed pair; the genus note by naming the 100 crest4 hits of the
  *S. aureus* ASV.

**Not verified, or not done.**

- Nothing was run on the cluster: `run_mock.sbatch`, Apptainer and the
  download from a login node are untested there.
- The limits in `config.yml` were not tuned on anything; they are the ones
  read from the literature.
- HC227 has no expected sequences here (its reference was not obtained); its
  run is described, not scored.
- The Zymo lot of each public run is unknown.
- crest4's settings were left as they are; the *S. aureus* finding was not
  followed into the soil data.
- `MEMORY.md` was not changed: the project memory holds nothing new.
