# Soil microbiome of Crete: Island Sampling Day 2016

The 16S rRNA (V3-V4) amplicon analysis of the soil samples of the Island
Sampling Day Crete 2016 (ISD Crete): 72 sites along ten routes across the
island, two locations per site, 140 sequenced samples (ENA project
[PRJEB21776](https://www.ebi.ac.uk/ena/browser/view/PRJEB21776)). The sampling
was organised during the 18th Genomic Standards Consortium workshop, hosted
by HCMR. The analysis feeds the manuscript "Meta-analysis of island soil
microbiome reveals soil health indicators".

The pipeline was rewritten in December 2026 (branch `pema3-pipeline`). It
follows the analysis of the `trec-coastal-microbiome` repository and the
working rules of `arg-globe-soil`. Agents and humans: read
[AGENTS.md](AGENTS.md) first.

## The pipeline in three parts

| Part | What | Where it runs |
|---|---|---|
| 1. Reads to ASVs | primer removal with cutadapt, then PEMA 3.0.0 (Nextflow): fastp, DADA2, crest4 on SILVA 138 + PR2, NCBI Taxonomy | cluster, `scripts/run_pema.sbatch` |
| 2. Stand-alone scripts | taxon tables, FAPROTAX 2.1, metaTraits, co-occurrence network (FlashWeave, Julia), phylogeny (MAFFT, FastTree), 16S copy numbers (rrnDB) | cluster, `scripts/run_scripts.sbatch` |
| 3. Statistics, ecology, figures | the R `targets` pipeline, `_targets.R` with the functions of `R/` | cluster, `scripts/run_targets.sbatch`; or the workstation |

Before the three parts, a **mock community check** (stage 11,
`scripts/run_mock.sbatch`): six public runs of communities of known
composition go through the same primer removal and PEMA with the same
parameters, and are scored against what is known of them. It tests part 1 as
it is set up, before the 140 samples go through it.

### Scripts

| Script | Purpose | Main outputs |
|---|---|---|
| `01a_download_reads.sh` | 280 fastq from ENA, checked against the manifest | `data/raw/fastq/` |
| `01b_download_sample_metadata.py` | sample XML from ENA, as one long table | `data/raw/ena_samples_xml/`, `data/metadata/ena_isd_2016_attributes.tsv` |
| `01c_download_medalus.R` | MEDALUS-R desertification maps (Zenodo) | `data/external/medalus_r/` |
| `01d_download_faprotax.R` | FAPROTAX 2.1 mapper and reference data | `data/reference/faprotax/` |
| `01e_download_metatraits.R` | metaTraits summaries per NCBI genus and family | `data/reference/metatraits/` |
| `01f_download_rrndb.sh` | rrnDB 5.10: 16S rRNA gene copies per genome, per NCBI taxon | `data/reference/rrndb/` |
| `01g_download_mock_reads.sh` | 12 fastq of six mock community runs from ENA, checked against the manifest; ZymoBIOMICS reference genomes | `data/raw/mock_fastq/`, `data/reference/zymo/` |
| `02a_crop_vector_layers.R` | Crete outline, CORINE 2018, protected areas, geology | `results/objects/02a_*.gpkg` |
| `02b_crop_raster_layers.R` | elevation, WorldClim, aridity, ESA 2018, MEDALUS-R, HWSD2, HILDA+ change, G2 erosion | `results/objects/02b_*.tif`, `results/tables/02b_*.tsv` |
| `03_trim_primers.sh` | remove the primers and the spacer before them | `results/objects/03_trimmed_reads/` |
| `04_run_pema.sh` | PEMA 3.0.0: ASVs and their taxonomy | `results/objects/04_pema/`, `results/tables/04_pema_versions.tsv` |
| `05_build_taxon_tables.R` | ASV counts, ranked taxonomy, taxa, read tracking | `results/tables/05_*.tsv`, `results/objects/05_asvs_phylogeny.fasta` |
| `06_run_faprotax.R` | functional groups of the taxa | `results/tables/06_faprotax_functions.tsv`, `results/objects/06_faprotax/` |
| `07_join_metatraits.R` | traits of the taxa, by genus then family | `results/tables/07_taxon_traits.tsv`, `07_taxon_match.tsv` |
| `08a_prepare_network.R` | the table of the network's nodes | `results/tables/08a_network_*.tsv` |
| `08b_infer_network.jl` | FlashWeave network | `results/objects/08b_network.edgelist`, `.gml` |
| `09_build_phylogeny.sh` | alignment and tree of the ASVs | `results/objects/09_asv_tree.nwk` |
| `10_join_rrndb.R` | 16S copy number of every taxon, from its genus or the next rank rrnDB knows | `results/tables/10_taxon_copy_numbers.tsv` |
| `11a_trim_mock_primers.sh` | mock check: remove the primers of the mock runs, as stage 03 does | `results/objects/11a_trimmed_<mock set>/` |
| `11b_run_pema_mock.sh` | mock check: PEMA 3.0.0 with the parameters of `pema.yaml`, one run per mock set | `results/objects/11b_pema_<mock set>/` |
| `11c_score_mock.R` | mock check: ASVs against the expected sequences, genus, composition, verdict per run | `results/tables/11c_mock_runs.tsv`, `11c_mock_asvs.tsv`, `11c_mock_composition.tsv` |

The downloads (`01*`) and the cuts (`02*`) are run by hand; the three job
files run stages 03 to 10 and the targets. Stage 11 reads nothing from
stages 03 to 10: `scripts/run_mock.sbatch` runs it, before the three jobs.

### Targets

`_targets.R` lists every step. Its topics, each a file of `R/`:

| Topic | What it makes | Outputs (`results/tables/`, `results/plots/`) |
|---|---|---|
| `samples` | the sample table with every spatial layer | `samples_annotated.tsv` |
| `community` | SRS normalisation to a common depth; reads corrected for 16S copy number | (in the targets store) |
| `taxonomy` | classification depth, phyla (reads and copy-corrected cells), generalists and specialists | `taxonomy_*` |
| `diversity` | alpha indices, Faith's PD, mean 16S copy number, distances, clusters, PCoA, NMDS, UMAP, U-CIE colours | `diversity_*` |
| `tests` | Kruskal-Wallis and PERMANOVA across the map layers, on samples and on sites | `tests_*` |
| `functions_traits` | FAPROTAX functions and community-weighted traits, tested across layers | `functions_*`, `traits_*` |
| `differential_abundance` | ANCOM-BC2 and MaAsLin 3 per variable, and their agreement | `da_*` |
| `network` | the static network, sample-specific subnetworks, edge classes | `network_*` |
| `maps` | area of every class, the data cube, maps | `maps_*` |
| `figures` | the manuscript's figures and tables | `manuscript/` |

## How to run

### Once, on the workstation

The shared spatial folder (`data/external`) exists only here.

```bash
conda activate trec-soil
Rscript -e 'renv::restore()'
mkdir -p results/tables results/plots results/objects results/logs
Rscript scripts/01c_download_medalus.R       > results/logs/01c_download_medalus.log 2>&1
Rscript scripts/02a_crop_vector_layers.R     > results/logs/02a_crop_vector_layers.log 2>&1
Rscript scripts/02b_crop_raster_layers.R     > results/logs/02b_crop_raster_layers.log 2>&1
```

Then copy the cuts to the clone on the cluster:

```bash
rsync -avR results/objects/02[ab]_* results/tables/02[ab]_* <cluster>:/scratch/<user>/isd-crete/
```

### Once, on the cluster (login node)

```bash
cd /scratch/<user>/isd-crete                 # the clone
module load Miniforge3 && source <(conda shell.bash hook) && conda activate trec-soil
mkdir -p results/tables results/plots results/objects results/logs
bash scripts/01a_download_reads.sh           > results/logs/01a_download_reads.log 2>&1   # 14 GB, checks the manifest
Rscript scripts/01d_download_faprotax.R      > results/logs/01d_download_faprotax.log 2>&1
Rscript scripts/01e_download_metatraits.R    > results/logs/01e_download_metatraits.log 2>&1
bash scripts/01f_download_rrndb.sh           > results/logs/01f_download_rrndb.log 2>&1
bash scripts/01g_download_mock_reads.sh      > results/logs/01g_download_mock_reads.log 2>&1   # 86 MB of reads, 50 MB of genomes
OPENBLAS_NUM_THREADS=1 Rscript -e 'renv::restore(prompt = FALSE)'
module load Julia/1.8.0-linux-x86_64
JULIA_DEPOT_PATH=$HOME/software/julia julia --project=julia -e 'using Pkg; Pkg.instantiate()'
```

Check before the first run:

- `sacctmgr show assoc user=$USER`: the account in the four job files (`korbel`).
- `module avail Nextflow`: PEMA needs Nextflow 25.04 or later.
- `srun apptainer --version`: the containers run with Apptainer (or Singularity).
- A compute node reaches quay.io, Docker Hub, Zenodo and NCBI. If not, run
  `bash scripts/04_run_pema.sh` once on a login node to pull the images.

### The mock community check, before the three jobs

```bash
sbatch scripts/run_mock.sbatch
```

One job of 8 cores: the primers of the six mock runs are removed (11a), each
mock set goes through PEMA with the parameters of `pema.yaml` (11b), and the
runs are scored (11c). Then read `results/tables/11c_mock_runs.tsv`:

- `verdict` is `pass`, or `investigate:` with the checks that failed. It
  judges what the settings of this pipeline control: the share of pairs with
  both primers, the share of pairs that merge, and, for the five runs of the
  ZymoBIOMICS standard, `dominant_sequences_found`, which must be 8 (one
  exact ASV per species). `main_asv_lengths` are 429 and 430 bases with the
  study's primers, 427 and 428 with 341F / 785R.
- `notes` lists what is beyond a limit of `config.yml` (`mock`, `limits`) but
  depends on the laboratory that made the library or on the reference
  database: chimeric reads, reads outside the expected sequences, a genus
  that crest4 does not reach, the composition.
- The composition (`results/tables/11c_mock_composition.tsv`) is expected to
  be within about three-fold of the theoretical shares, not equal to them:
  it carries the PCR and extraction bias of the source laboratory.
- The run of the 227-strain community (`fares2025`) has no expected
  sequences here; it shows how the same settings behave on a complex
  community (reads kept at each step, number of ASVs).

`results/tables/11c_mock_asvs.tsv` lists every ASV of every run with its
class (`exact`, `near`, `other`), the nearest species and the crest4 lineage.

The cluster should repeat what the workstation gave on 2026-12-05 (same
reads, same containers): verdict `pass` for the six runs; 8 dominant
sequences in each Zymo run; 12 ASVs, all expected, in SRR13006008; the notes
`chimeras` for the Holm and Stevens runs and `genus not reached` for every
Zymo run. "Decisions" (2026-12-05) explains these notes and what the check
cannot show.

### The three jobs

```bash
pema=$(sbatch --parsable scripts/run_pema.sbatch)
scripts=$(sbatch --parsable --dependency=afterok:${pema} scripts/run_scripts.sbatch)
sbatch --dependency=afterok:${scripts} scripts/run_targets.sbatch
```

`export NCBI_API_KEY=<key>` before `sbatch` makes PEMA's NCBI step faster; the
key is never written to a file in git. A PEMA job that stopped is submitted
again and continues where it stopped.

The targets pipeline can also be run on the workstation, after copying
`results/tables/0[5-8]*`, `results/tables/10_*`, `results/objects/08b_*` and `results/objects/09_*`
back: `Rscript -e 'targets::tar_make()'`.

### Testing on the workstation

The full PEMA run belongs on the cluster (DADA2 on 140 samples took 19 hours
on 40 cores in 2023). On the workstation the pipeline is tried on a subsample:
a copy of the layout under `scratch/`, with the first 15,000 read pairs of
every sample in its `data/raw/fastq/`, links to `scripts/`, `R/`, `renv/` and
the reference data, and `normalisation: depth` lowered in its `config.yml`.
PEMA then runs with podman (`nextflow.config` holds the two podman settings
Fedora needs).

## Data and provenance

- `data/SOURCES.tsv`: origin, version, licence, date and checksum of every
  external dataset, database and tool.
- `data/MANIFEST.sha256`: checksums of the 280 fastq, the 140 sample XML and
  the 12 fastq of the mock community runs.
- `results/tables/04_pema_versions.tsv`: PEMA commit, Nextflow version and the
  container image of every step, written by each run.
- `results/logs/`: one log per script, the SLURM logs, Nextflow's log and report.
- `renv.lock`, `julia/Manifest.toml`: R and Julia package versions. The conda
  environment `trec-soil` is defined in the TREC repository (`environment.yml`).
- `AGENTS.md`, "Session log": what was built in each session and what was not verified.

## Legacy

The analysis before PEMA 3 (stand-alone DADA2, PEMA 2.1.5 trials, FAPROTAX
1.2.7, one R script per topic) is in the git history of `main` up to commit
`5311a82`. Its data folders are kept on disk and ignored by git: `ena_data/`
(the raw reads, linked as `data/raw/fastq`), `dada2_output/`, `pema215/`,
`pema_v2.1.5.sif`, `spatial_data/`, `output/`, `figures/`, the files directly
in `results/`, and two untracked job scripts in `scripts/`.

## Decisions

- 2026-12-02. **Primers are removed with cutadapt before PEMA.** Each read
  starts with a spacer of 0 to 6 bases before its primer (the offsets are
  equally frequent). The earlier analysis cut a fixed 20 bases, which left
  the reads in seven frames and split each sequence into many ASVs. PEMA 3
  runs cutadapt for ITS only. On a test of four samples, 94 to 96 % of the
  pairs carry both primers and the ASV lengths fall on a few values.
- 2026-12-02. **The forward primer is degenerate** (`ACTCCTRCGGGAGGCWGCAG`);
  the string in the ENA record matches fewer than half of the forward reads.
- 2026-12-02. **PEMA 3.0.0 with DADA2**, reads cut to 260 and 210 bases (the
  effective lengths of the earlier analysis), `min_oligotons: 2`. The earlier
  `maxEE = 2` filter has no equivalent in fastp; fastp's own quality filter applies.
- 2026-12-02. **Ranks come from the position in the crest4 lineage**
  (`config.yml`, taxonomy). A taxon is the lineage cut at genus; ASVs
  classified to family or above stay taxa at that rank. In a four-sample test
  72 % of the reads stopped above genus, so the network and the differential
  abundance use all taxa, not genera only.
- 2026-12-02. **FAPROTAX 2.1** (released 2026-11-20) replaces 2.0, which the
  TREC analysis used and whose download link is gone. It needs castor 1.8.8.
- 2026-12-02. **metaTraits is joined by NCBI id**, genus first, then family,
  then by name. In the four-sample test about half of the reads are in taxa
  with a metaTraits match (a fifth at genus level); a trait is tested only
  when a fifth of a sample's reads have a value for it.
- 2026-12-02. **Tests are run on samples and on sites.** The two samples of a
  site share the class of every map layer; the site-level tests are the ones
  whose p-values can be trusted. Differential abundance carries the site as a
  random effect, and uses the raw reads, not the normalised ones.
- 2026-12-03. **Of MaAsLin 3 only the abundance model is used.** With two
  samples per site it warns on every prevalence (logistic) model: fewer than
  four observations per group of the random effect. Its remedy, site as a
  fixed effect, cannot estimate a variable that is the same within a site.
  The prevalence results are written with `robust` FALSE and do not enter
  the agreement with ANCOM-BC2.
- 2026-12-02. **Layers are read on their own grid**, with the nearest valued
  cell within 2 km for a sample on a cell without value. For the 2018 ESA
  classes this changes the class of 28 of 138 samples against the earlier
  table, which had resampled the 2 km grid to longitude and latitude without
  the datum shift of the Greek Grid (about 300 m).
- 2026-12-02. **Aridity is version 3.1**; version 3.0, used before, was
  withdrawn by its authors. Fewer samples are semi-arid, more are humid.
- 2026-12-02. **HILDA+ water cells have no value**: 21 coastal samples sat on
  "water" before and now take the nearest land cell.
- 2026-12-02. **MEDALUS-R** (Borrelli et al. 2026) is added beside the 2018
  ESA layer: its class in each of the three decades, the change between the
  first and the last, and the trend. Only classes are published, no index.
- 2026-12-02. **16S copy numbers from rrnDB 5.10**, asked for after the
  example of Zhou and Faust 2025 (doi:10.1016/j.ymeth.2025.04.003). The reads
  of a taxon are divided by the mean copy number of its genus in rrnDB, or of
  the next rank rrnDB knows. The corrected abundances are reported beside the
  read-based ones, not instead of them: the mean copy number of each sample
  (tested across the layers), the phyla in reads and in cells, and one more
  Bray-Curtis distance in the PERMANOVA. In the four-sample test only 18 % of
  the reads take a genus value; 50 % take that of an order or above, where
  the correction is a rough guess. Differential abundance does not change
  with it (a taxon's own copy number cancels out between samples).
  The paper could not be read (closed access, no open copy), so this is the
  usual rrnDB correction, not a check against the paper's own steps.
- 2026-12-05. **A mock community check before the full run (stage 11).**
  PEMA 3.0.0 with DADA2 and crest4 has no published validation: the PEMA
  paper tested Swarm, VSEARCH and the old CREST on V4 data. Six public runs
  were chosen because they are V3-V4 on MiSeq 2x300 with the primers still
  in the reads, so the study's truncation (260 and 210) applies: three
  ZymoBIOMICS runs of Holm et al. 2019 (the study's own primers behind a
  spacer of 0 to 6 bases), one Zymo run each of Abellan-Schneyder et al.
  2021 and Stevens et al. 2023 (341F / 785R), and the 227-strain HC227 of
  Fares et al. 2025. The mock data of Gohl et al. 2016, on which the PEMA
  paper was validated, are V4 and cannot take these settings. The research
  behind the choice is in `scratch/reports/` (not in git).
- 2026-12-05. **Each mock set is its own PEMA run**, because PEMA learns one
  DADA2 error model from all samples of a run. The runs keep Nextflow's
  record in `scratch/nextflow_cache_mock_<set>`: with the default
  `.nextflow/`, a mock run would become the last run, and `-resume` of the
  full PEMA run would start from nothing.
- 2026-12-05. **The expected Zymo sequences are cut from the genomes**
  (version 3 of Zymo's reference files), every 16S copy between the primers:
  12 distinct sequences for the 8 bacteria. Zymo's own 16S files show 10; the
  other two (one copy each in *E. coli* and *S. aureus*) would count as errors.
- 2026-12-05. **The verdict judges the settings; the rest are notes.** The
  limits are a reading of the benchmark literature, mostly on V4 data; no
  standard defines them. On the workstation every run passed: 95 % of the
  Holm pairs carry both primers (99 % in the other runs), all 8 dominant
  sequences are exact ASVs of 429 and 430 bases (427 and 428 with 341F /
  785R), 96 to 100 % of the reads are in expected sequences, and the
  composition is within 2.3-fold. SRR13006008 gives the 12 expected
  sequences and no other ASV. Three notes are properties of the public data
  and of the database, not of the pipeline:
  - *Chimeras*: 33 to 35 % of the merged reads in the Holm runs and 67 % in
    the Stevens run, against 2 % in SRR13006008. Counted in the trimmed
    reads without DADA2, 24 to 26 % and 57 % of the pairs have their two
    ends from different species (2.5 % in SRR13006008): the chimeras were
    made in the PCR of those libraries (a one-off check, kept with the
    workstation tables in `scratch/mock_check_workstation/`, not in git).
  - *Reads outside the expected sequences* in the Holm runs (2 to 3 %) are
    ASVs of other taxa (Muribaculaceae, Turicibacter, Akkermansia): reads of
    other libraries of that sequencing run.
  - *Genus not reached*: crest4 names 6 of the 8 genera. *E. coli* stops at
    Enterobacteriaceae. *S. aureus* stops at the class Bacilli: of its 100
    identical hits in `silvamod138pr2`, 99 are *Staphylococcus* and one is
    filed under *Paenibacillus*, and crest4 takes the lowest common ancestor
    of all hits within `score_drop`, with no majority rule. One misfiled
    reference is enough to lift a well-known taxon to class; part of the
    reads that stop above genus in the soil samples may have this cause.
- 2026-12-05. **What the mock check cannot show.** Eight well-known species
  that are many times in the database say little about soil: richness, taxa
  missing from the database, rare taxa under `pool: false`. The public runs
  are other laboratories' libraries: they say nothing about contamination
  or bias in the study's own sequencing run, and the Zymo lot of each is
  not recorded. The single-copy variants of *E. coli* and *S. aureus* are
  absent from the Holm and Stevens runs; this fits the older strains
  (version 2 of Zymo's files, where the copies of these two species are
  identical), not a fault of DADA2.
- 2026-12-02. **FlashWeave not in heterogeneous mode**, as in the earlier
  Crete analysis: that mode is meant for thousands of samples.
- 2026-12-02. **The phylogeny uses the ASVs found in two or more samples**,
  with FastTree. The IQ-TREE run on all ASVs of the earlier analysis never finished.
- 2026-12-02. **UMAP is computed in R** (`uwot`) on the Bray-Curtis distances
  with a seed; the earlier Python run was not repeatable.
