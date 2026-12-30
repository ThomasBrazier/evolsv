#!/usr/bin/env bash
# End-to-end test: install every conda env, run the whole workflow on the simulated
# dataset in .test/e2e/dataset/, then check the outputs against its truth set.
#
# Used both to check a local install and by the EndToEnd job in .github/workflows/ci.yml.
# Uses the same snakemake env as a real run (workflow/envs/snakemake.yaml), and needs a
# `conda` binary on PATH for --use-conda (any conda or Miniforge install provides one).
# Rule truvari_grm also needs Singularity or Apptainer, and access to Docker Hub.
#     conda env create -f workflow/envs/snakemake.yaml
#     conda activate snakemake
#     bash .test/e2e/run_e2e.sh
#
# Options:
#     --cores N          cores for the run (default 4; LongQC needs at least 4)
#     --conda-prefix DIR where the per-rule envs are built (default: snakemake's own,
#                        .snakemake/conda). CI sets a fixed path so it can cache it.
#     --skip-install     do not run the separate env-creation step
#
# Results go to .test/e2e/results/ (git-ignored). The script refuses to start if that
# directory already exists, rather than deleting it: snakemake would otherwise see the
# old outputs as up to date and test nothing. Remove it yourself to rerun.
set -euo pipefail

cores=4
conda_prefix=""
skip_install=false
while [ $# -gt 0 ]; do
    case "$1" in
        --cores)
            cores="$2"
            shift 2
            ;;
        --conda-prefix)
            conda_prefix="$2"
            shift 2
            ;;
        --skip-install)
            skip_install=true
            shift
            ;;
        *)
            echo "Unknown option: $1" >&2
            exit 2
            ;;
    esac
done

# workflow/Snakefile hardcodes config/config.yaml and several rules hardcode
# workflow/scripts/..., so snakemake must run from the repo root.
cd "$(dirname "$0")/../.."

for tool in snakemake conda pytest singularity; do
    if ! command -v "$tool" > /dev/null; then
        echo "$tool not found on PATH. Activate the env from workflow/envs/snakemake.yaml" >&2
        echo "(snakemake, pytest); conda comes with any conda or Miniforge install, and" >&2
        echo "singularity with Apptainer or SingularityCE." >&2
        exit 1
    fi
done

results=.test/e2e/results
if [ -e "$results" ]; then
    echo "$results exists from a previous run. Remove it to rerun the end-to-end test." >&2
    exit 1
fi

args=(
    -s workflow/Snakefile
    --configfile .test/e2e/config.yaml
    --profile profiles/ci
    --use-conda
)
if [ -n "$conda_prefix" ]; then
    args+=(--conda-prefix "$conda_prefix")
fi

echo "=== snakemake $(snakemake --version), $(conda --version), cores=$cores"

if [ "$skip_install" = false ]; then
    echo "=== 1/3 Installing every conda env"
    start=$(date +%s)
    snakemake "${args[@]}" --cores 1 --conda-create-envs-only
    echo "Envs ready in $(($(date +%s) - start)) s"
fi

echo "=== 2/3 Running the workflow on the simulated dataset"
start=$(date +%s)
# --keep-going: one run reports every failing rule, not just the first one.
snakemake "${args[@]}" --use-singularity --cores "$cores" --keep-going --show-failed-logs --printshellcmds
echo "Workflow finished in $(($(date +%s) - start)) s"

echo "=== 3/3 Checking the outputs against the truth set"
EVOLSV_E2E_RESULTS="$results" pytest .test/test_e2e.py -v -s
