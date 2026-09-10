#!/usr/bin/env bash

set -e  # stop on error

usage() {
    echo "Usage: $0 <model_name>"
    echo "   or: $0 --model <model_name>"
    echo "Options:"
    echo "  --no-inspect    Skip inspectModel.py even if numerics.inspect is true"
    echo "  --config-file <FILE>"
    echo "                  Configuration filename relative to the model directory"
    echo "  --output-mode <final|all|interval>"
    echo "                  Override numerics.output_mode for this run"
    echo "  --output-interval <N>"
    echo "                  Save every Nth model step when output mode is interval"
    echo "  --deposition-mode <zero_deposition|cap_initial_bed|allow_aggradation>"
    echo "                  Override numerics.deposition_mode for this run"
    echo "  --output-folder <DIR>"
    echo "                  Override paths.output_folder for this run"
}

MODEL=""
NO_INSPECT=false
OUTPUT_MODE=""
OUTPUT_INTERVAL=""
DEPOSITION_MODE=""
OUTPUT_FOLDER=""
CONFIG_FILE="config.yaml"

while [ "$#" -gt 0 ]; do
    case "$1" in
        --model)
            shift
            if [ -z "$1" ]; then
                usage
                exit 1
            fi
            MODEL="$1"
            ;;
        --no-inspect)
            NO_INSPECT=true
            ;;
        --config-file)
            shift
            if [ -z "$1" ]; then
                usage
                exit 1
            fi
            CONFIG_FILE="$1"
            ;;
        --output-mode)
            shift
            if [ -z "$1" ]; then
                usage
                exit 1
            fi
            OUTPUT_MODE="$1"
            ;;
        --output-interval)
            shift
            if [ -z "$1" ]; then
                usage
                exit 1
            fi
            OUTPUT_INTERVAL="$1"
            ;;
        --deposition-mode)
            shift
            if [ -z "$1" ]; then
                usage
                exit 1
            fi
            DEPOSITION_MODE="$1"
            ;;
        --output-folder)
            shift
            if [ -z "$1" ]; then
                usage
                exit 1
            fi
            OUTPUT_FOLDER="$1"
            ;;
        --*)
            usage
            exit 1
            ;;
        *)
            if [ -n "$MODEL" ]; then
                usage
                exit 1
            fi
            MODEL="$1"
            ;;
    esac
    shift
done

if [ -z "$MODEL" ]; then
    usage
    exit 1
fi

BASE_DIR="$(pwd)"
MODEL_DIR="$BASE_DIR/models/$MODEL"
CONFIG_PATH="$MODEL_DIR/$CONFIG_FILE"
PYTHON_BIN="${PYTHON_BIN:-python3}"
MPL_OUTPUT_FOLDER="${OUTPUT_FOLDER:-output}"
mkdir -p "$MODEL_DIR/$MPL_OUTPUT_FOLDER/.matplotlib"
export MPLCONFIGDIR="${MPLCONFIGDIR:-$MODEL_DIR/$MPL_OUTPUT_FOLDER/.matplotlib}"
export TVERODER_CONFIG_FILE="$CONFIG_FILE"
if [ "${PYTHON_BIN#/}" = "$PYTHON_BIN" ] && [ "${PYTHON_BIN#*/*}" != "$PYTHON_BIN" ]; then
    PYTHON_BIN="$BASE_DIR/$PYTHON_BIN"
fi

if [ "$NO_INSPECT" = true ]; then
    INSPECT=false
else
    if [ ! -f "$CONFIG_PATH" ]; then
        echo "Error: $CONFIG_PATH not found"
        exit 1
    fi
    INSPECT=$("$PYTHON_BIN" -c 'import sys, yaml; config = yaml.safe_load(open(sys.argv[1])); print(str(bool(config.get("numerics", {}).get("inspect", False))).lower())' "$CONFIG_PATH")
fi

# Step 1: generate input grids
"$PYTHON_BIN" makeInputgrids.py --model "$MODEL" --config-file "$CONFIG_FILE"

# Step 2: check makeMeltwater.py exists
if [ ! -f "$MODEL_DIR/makeMeltwater.py" ]; then
    echo "Error: $MODEL_DIR/makeMeltwater.py not found"
    exit 1
fi

# Step 3: run makeMeltwater.py inside model dir
cd "$MODEL_DIR"
"$PYTHON_BIN" makeMeltwater.py
cd "$BASE_DIR"

# Step 4: run model
runmodel_args=(runmodel.py --model "$MODEL" --config-file "$CONFIG_FILE")
if [ -n "$OUTPUT_MODE" ]; then
    runmodel_args+=(--output-mode "$OUTPUT_MODE")
fi
if [ -n "$OUTPUT_INTERVAL" ]; then
    runmodel_args+=(--output-interval "$OUTPUT_INTERVAL")
fi
if [ -n "$DEPOSITION_MODE" ]; then
    runmodel_args+=(--deposition-mode "$DEPOSITION_MODE")
fi
if [ -n "$OUTPUT_FOLDER" ]; then
    runmodel_args+=(--output-folder "$OUTPUT_FOLDER")
fi
"$PYTHON_BIN" "${runmodel_args[@]}"

# Step 5: inspect model
if [ "$INSPECT" = true ]; then
    cd "$MODEL_DIR"
    "$PYTHON_BIN" inspectModel.py
    cd "$BASE_DIR"
else
    echo "Skipping inspectModel.py"
fi

echo "✅ Done for model: $MODEL"
