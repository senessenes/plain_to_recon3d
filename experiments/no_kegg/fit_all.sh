#!/bin/bash
# One calibrator per trial model, all fitted in the same way. with_kegg_s42 = the model in use (only read), fitted again with today's code.
cd "$(dirname "$0")/../.." || exit 1
E=experiments/no_kegg
fit() { .venv/bin/python scripts/train/fit_calibrator.py --model-dir "$1" --out "$E/models/$2.json" > "$E/results/fit_$2.log" 2>&1; }
for m in "$@"; do
  if [ "$m" = with_kegg_s42 ]; then fit models/ce_listwise_v2 "$m"; else fit "$E/models/$m" "$m"; fi || exit 1
done
