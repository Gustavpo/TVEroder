#!/usr/bin/env bash

set -e  # stop on error

usage() {
    echo "Usage: $0 <model_name>"
    echo "   or: $0 --model <model_name>"
    echo "Options:"
    echo "  --no-inspect    Skip inspectModel.py even if numerics.inspect is true"
}

MODEL=""
NO_INSPECT=false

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
PYTHON_BIN="${PYTHON_BIN:-python3}"
mkdir -p "$MODEL_DIR/output/.matplotlib"
export MPLCONFIGDIR="${MPLCONFIGDIR:-$MODEL_DIR/output/.matplotlib}"
if [ "${PYTHON_BIN#/}" = "$PYTHON_BIN" ] && [ "${PYTHON_BIN#*/*}" != "$PYTHON_BIN" ]; then
    PYTHON_BIN="$BASE_DIR/$PYTHON_BIN"
fi

if [ "$NO_INSPECT" = true ]; then
    INSPECT=false
else
    if [ ! -f "$MODEL_DIR/config.yaml" ]; then
        echo "Error: $MODEL_DIR/config.yaml not found"
        exit 1
    fi
    INSPECT=$("$PYTHON_BIN" -c 'import sys, yaml; config = yaml.safe_load(open(sys.argv[1])); print(str(bool(config.get("numerics", {}).get("inspect", False))).lower())' "$MODEL_DIR/config.yaml")
fi

# Step 1: generate input grids
"$PYTHON_BIN" makeInputgrids.py --model "$MODEL"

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
"$PYTHON_BIN" runmodel.py --model "$MODEL"

# Step 5: inspect model
if [ "$INSPECT" = true ]; then
    cd "$MODEL_DIR"
    "$PYTHON_BIN" inspectModel.py
    cd "$BASE_DIR"
else
    echo "Skipping inspectModel.py"
fi

echo "✅ Done for model: $MODEL"
