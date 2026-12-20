#!/usr/bin/env bash
# Build itm-wasm and generate the JavaScript module in web/pkg (served as-is by GitHub Pages).
# Requirements: wasm32-unknown-unknown target, wasm-bindgen-cli at the crate version
# (cargo install --locked wasm-bindgen-cli --version 0.2.130). wasm-opt (binaryen) is optional.
set -euo pipefail
cd "$(dirname "$0")"

cargo build --release --locked --target wasm32-unknown-unknown -p itm-wasm
rm -rf web/pkg
wasm-bindgen --target web --no-typescript --out-dir web/pkg \
  "${CARGO_TARGET_DIR:-target}/wasm32-unknown-unknown/release/itm_wasm.wasm"
if command -v wasm-opt >/dev/null; then
  wasm-opt -O3 --enable-simd --enable-bulk-memory --enable-nontrapping-float-to-int \
    web/pkg/itm_wasm_bg.wasm -o web/pkg/itm_wasm_bg.wasm
fi
ls -l web/pkg
