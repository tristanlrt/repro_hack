#!/bin/bash
cd "$(dirname "$0")"
if ! command -v conda > /dev/null; then
    export PATH=$HOME/miniforge3/bin:$PATH
fi
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate snakemake
snakemake --software-deployment-method apptainer --apptainer-prefix "$HOME/.cache/apptainer-images" --cores $(nproc) "$@"
