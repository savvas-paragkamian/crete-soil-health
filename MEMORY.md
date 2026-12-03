# MEMORY.md

Snapshot of the Claude project memory for this repository, refreshed at the
end of each session (AGENTS.md, "Session log"). It holds what a new session
needs to know and cannot read from the code. Last refreshed: 2026-12-02.

## Architecture the user chose (2026-12-02)

Three parts, in this order:

1. PEMA 3.0.0 run as Nextflow (DADA2 ASVs, crest4 silvamod138pr2, NCBI
   Taxonomy on), after a cutadapt primer-trimming stage.
2. Stand-alone numbered scripts in `scripts/`: taxon tables, FAPROTAX 2,
   metaTraits, network inference in Julia (FlashWeave), phylogeny.
3. An R `targets` pipeline (`_targets.R` + `R/`) that makes all statistics,
   ecology and figures, as in the TREC repository.

Environment: the existing conda environment `trec-soil` plus renv. Do not
create a new conda environment.

Why: the user rejected a first plan (numbered scripts with `run_all.sh` for
everything, a new conda environment) with: "use conda env of trec-soil and
renv. PEMA is running as a nextflow. the scripts have network analysis julia,
and metatraits and faprotax-db2. and finally the R targets pipeline makes all
statistics ecology and figures".

An interpretation, not stated by the user: differential abundance (ANCOM-BC2,
MaAsLin 3) counts as "statistics" and so runs inside targets.

## Read-only folders

Never edit ("Check and NOT edit", the user, 2026-12-02):

- `/mnt/data/projects/trec-coastal-microbiome`: the analysis design borrowed
  here (targets, FAPROTAX 2, ANCOM-BC2 + MaAsLin 3, FlashWeave subnetworks,
  EMBL job headers, the `trec-soil` environment, the start of `renv.lock`).
- `/mnt/data/cloud/Dropbox/10_projects/crete_soil_ms`: the manuscript
  (`ms_crete_soil.tex`, the fuller `paper.docx`).
- `/mnt/data/projects/arg-globe-soil`: the style of `AGENTS.md`, the
  provenance tables and the readability rules.

Shared spatial datasets are in `/mnt/data/datasets/spatial_data/`
(`data/external`). The user asked for MEDALUS-R to be added there. Old Crete
cuts and the G2 erosion KMZ are archived in
`/mnt/data/cloud/Dropbox/40_archives/40_code/crete-soil-health/spatial_data/`.

## Facts found on the way

- The reads carry a spacer of 0 to 6 bases before the primer; the forward
  primer is degenerate (`ACTCCTRCGGGAGGCWGCAG`). cutadapt runs before PEMA.
- PEMA 3.0.0 is a Nextflow rewrite (2026-10-11); it runs cutadapt for ITS only.
- FAPROTAX 2.1 (2026-11-20) replaced 2.0 on the download site; it updates the
  R package castor by itself if it is older than 1.8.8.
- metaTraits bulk files: `https://www.bork.embl.de/~robbani/metatraits/`.
- MEDALUS-R: Zenodo doi:10.5281/zenodo.23981364, classes only, three decades.
- rrnDB 5.10 (asked for by the user on 2026-12-02, with Zhou and Faust 2025,
  doi:10.1016/j.ymeth.2025.04.003, as the example): its server sends an
  incomplete certificate chain, which `scripts/01f` works around with a
  check. The paper is closed access and was not read. A collaborator's note
  the user pasted suggests ANNA16 (Miao et al. 2024) in place of rrnDB; it was
  not tried (running it needs the user's approval and its own Python
  environment with torch).
- With two samples per site, MaAsLin 3 warns on every prevalence model; only
  its abundance model is compared with ANCOM-BC2.
- ANCOM-BC2 needs about 8 minutes per variable on 8 cores (316 taxa, 138
  samples); the whole targets pipeline took 4 hours on the subsampled data.
- The workstation has Nextflow 26.04 and podman; no Apptainer, no Julia
  (FlashWeave was tried in the `julia:1.11` container). The EMBL cluster was
  not reachable from the sessions so far: nothing was run there.
