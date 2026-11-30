#!/bin/bash
#SBATCH --job-name=sashimi
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH --mem=7500M
#SBATCH --output=job_output_%j.out
#SBATCH --error=job_output_%j.err
# (resources as used for the thesis; add partition/account for your cluster)

# Run sashimi.sh inside the ggsashimi container. Requires the variables of config.sh; bind further
# folders with APPTAINER_BIND if $ONT_PROJECT_DIR is not mounted by default.
set -euo pipefail
script_dir=$(cd "$(dirname "$0")" && pwd)
apptainer exec "$GGSASHIMI_SIF" bash "$script_dir/sashimi.sh"
