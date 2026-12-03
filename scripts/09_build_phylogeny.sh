#!/usr/bin/env bash
# 09_build_phylogeny.sh
#
# Purpose: a phylogeny of the ASVs, for Faith's phylogenetic diversity in the
#          targets pipeline. The ASVs are aligned with MAFFT and the tree is
#          built with FastTree (approximate maximum likelihood, GTR + gamma).
#          Only the ASVs found in two or more samples are used (config.yml,
#          phylogeny block; stage 05 selects them): an ASV of one sample adds
#          nothing to a comparison between samples, and the IQ-TREE run on all
#          239,000 ASVs of the earlier analysis never finished.
# Inputs:  config.yml (phylogeny and containers blocks)
#          results/objects/05_asvs_phylogeny.fasta
# Outputs: results/objects/09_asv_alignment.fasta
#          results/objects/09_asv_tree.nwk
#
# MAFFT and FastTree run from their containers: Apptainer (or Singularity) on
# the cluster, podman on a workstation.
#
# Run it from the repository root (scripts/run_scripts.sbatch does):
#   bash scripts/09_build_phylogeny.sh > results/logs/09_build_phylogeny.log 2>&1
set -euo pipefail

# 1. Parameters from config.yml ----
config_value() {
  Rscript --vanilla -e "cat(yaml::read_yaml('config.yml')[['$1']][['$2']])"
}
mafft_image=$(config_value containers mafft)
fasttree_image=$(config_value containers fasttree)
mafft_options=$(config_value phylogeny mafft_options)
fasttree_options=$(config_value phylogeny fasttree_options)
cores="${SLURM_CPUS_PER_TASK:-4}"

# 2. The container engine ----
if command -v apptainer > /dev/null; then
  in_container="apptainer exec docker://"
elif command -v singularity > /dev/null; then
  in_container="singularity exec docker://"
else
  in_container="podman run --rm --security-opt label=disable --volume ${PWD}:${PWD} --workdir ${PWD} --env OMP_NUM_THREADS=${cores} "
fi

sequences=results/objects/05_asvs_phylogeny.fasta
alignment=results/objects/09_asv_alignment.fasta
tree=results/objects/09_asv_tree.nwk
echo "ASVs to align: $(grep -c '>' "${sequences}")"

# 3. Align ----
# The file gets its name only when MAFFT has finished.
${in_container}${mafft_image} mafft ${mafft_options} --thread "${cores}" "${sequences}" > "${alignment}.part"
mv "${alignment}.part" "${alignment}"

# 4. Build the tree ----
# FastTreeMP uses the cores given by OMP_NUM_THREADS.
export OMP_NUM_THREADS="${cores}"
${in_container}${fasttree_image} FastTreeMP ${fasttree_options} "${alignment}" > "${tree}.part"
mv "${tree}.part" "${tree}"

echo "tree written: ${tree}"
