#!/usr/bin/env bash

set -e  # stop on error

usage() {
    echo "Usage: $0 <model_name>"
    echo "   or: $0 --model <model_name>"
}

if [ "$1" = "--model" ]; then
    MODEL="$2"
    if [ -n "$3" ]; then
        usage
        exit 1
    fi
elif [ "${1#--}" != "$1" ]; then
    usage
    exit 1
else
    MODEL="$1"
    if [ -n "$2" ]; then
        usage
        exit 1
    fi
fi

if [ -z "$MODEL" ]; then
    usage
    exit 1
fi

BASE_DIR="$(pwd)"
MODEL_DIR="$BASE_DIR/models/$MODEL"

# Step 1: generate input grids
python3 makeInputgrids.py --model "$MODEL"

# Step 2: check makeMeltwater.py exists
if [ ! -f "$MODEL_DIR/makeMeltwater.py" ]; then
    echo "Error: $MODEL_DIR/makeMeltwater.py not found"
    exit 1
fi

# Step 3: run makeMeltwater.py inside model dir
cd "$MODEL_DIR"
python3 makeMeltwater.py
cd "$BASE_DIR"

# Step 4: run model
python3 runmodel.py --model "$MODEL"

# Step 5: inspect model
cd "$MODEL_DIR"
python3 inspectModel.py

cd "$BASE_DIR"
echo "✅ Done for model: $MODEL"
