#!/usr/bin/env bash

set -euo pipefail

usage() {
    cat <<'EOF'
Usage: ./run_conceptual_examples.sh [options]

Run all models matching models/concept_* and generate publication figures.

Options:
  --figures        Generate publication figures after each model run (default)
  --no-figures     Run models only
  --inspect        Run each model's inspectModel.py when enabled in config
  --no-inspect     Skip inspectModel.py (default)
  --list           List discovered conceptual models and exit
  --dry-run        Print commands without running them
  -h, --help       Show this help message

Environment:
  PYTHON_BIN       Python interpreter to use; defaults to python3
EOF
}

RUN_FIGURES=true
NO_INSPECT=true
LIST_ONLY=false
DRY_RUN=false

while [ "$#" -gt 0 ]; do
    case "$1" in
        --figures)
            RUN_FIGURES=true
            ;;
        --no-figures)
            RUN_FIGURES=false
            ;;
        --inspect)
            NO_INSPECT=false
            ;;
        --no-inspect)
            NO_INSPECT=true
            ;;
        --list)
            LIST_ONLY=true
            ;;
        --dry-run)
            DRY_RUN=true
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            usage
            exit 1
            ;;
    esac
    shift
done

BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python3}"
if [ "${PYTHON_BIN#/}" = "$PYTHON_BIN" ] && [ "${PYTHON_BIN#*/*}" != "$PYTHON_BIN" ]; then
    PYTHON_BIN="$BASE_DIR/$PYTHON_BIN"
fi

MODELS=()
while IFS= read -r config_path; do
    model="$(basename "$(dirname "$config_path")")"
    if [[ "$model" == concept_* ]]; then
        MODELS+=("$model")
    fi
done < <(find "$BASE_DIR/models" -mindepth 2 -maxdepth 2 -type f -name 'config.yaml' | sort)

if [ "${#MODELS[@]}" -eq 0 ]; then
    echo "No conceptual models found under models/concept_*"
    exit 1
fi

if [ "$LIST_ONLY" = true ]; then
    printf '%s\n' "${MODELS[@]}"
    exit 0
fi

run_command() {
    if [ "$DRY_RUN" = true ]; then
        printf '+'
        printf ' %q' "$@"
        printf '\n'
    else
        "$@"
    fi
}

echo "Conceptual models:"
printf '  %s\n' "${MODELS[@]}"

for model in "${MODELS[@]}"; do
    echo
    echo "Running conceptual model: $model"

    runmodel_args=("$BASE_DIR/runmodel.sh" --model "$model")
    if [ "$NO_INSPECT" = true ]; then
        runmodel_args+=(--no-inspect)
    fi
    run_command "${runmodel_args[@]}"

    if [ "$RUN_FIGURES" = true ]; then
        run_command "$PYTHON_BIN" "$BASE_DIR/makePublicationFigures.py" --model "$model"
    fi
done

echo
echo "Done running conceptual examples."
