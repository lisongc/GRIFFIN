#!/bin/sh

set -eu

PROJECT_ROOT=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
BUILD_DIR=${1:-"$PROJECT_ROOT/build/release"}
JOBS=${JOBS:-4}

cmake -S "$PROJECT_ROOT" -B "$BUILD_DIR" \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_TESTING=ON \
  -DGRIFFIN_BUILD_EXAMPLES=ON \
  -DGRIFFIN_BUILD_LEGACY_EXAMPLES=ON \
  -DGRIFFIN_NATIVE_REGRESSION=ON \
  -DGRIFFIN_UPSTREAM_REGRESSION=ON
cmake --build "$BUILD_DIR" -j"$JOBS"
ctest --test-dir "$BUILD_DIR" --output-on-failure --parallel "$JOBS"

for example in smeft_example smeft_precision_example smeft_form_factors \
    smeft_matrix_elements smeft_contact_channels testmatel2; do
  "$BUILD_DIR/examples/$example"
done

for example in testmatel testaas testbhabha testdeltar testtools; do
  "$BUILD_DIR/examples/legacy/$example"
done
