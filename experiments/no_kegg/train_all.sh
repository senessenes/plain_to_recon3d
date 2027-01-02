#!/bin/bash
# no_kegg_s*: without KEGG. with_kegg_s*: the full data again, other seeds, to see how much chance alone changes the result.
cd "$(dirname "$0")/../.." || exit 1
E=experiments/no_kegg
for s in 42 43 44; do
  .venv/bin/python scripts/train/train_ce_listwise.py --train-file $E/data/listwise_train.jsonl --val-file $E/data/listwise_val.jsonl \
    --out-dir $E/models/no_kegg_s$s --seed $s > $E/results/train_no_kegg_s$s.log 2>&1 || exit 1
done
for s in 43 44; do
  .venv/bin/python scripts/train/train_ce_listwise.py --train-file data/ce_listwise_train_v2.jsonl --val-file data/ce_listwise_val_v2.jsonl \
    --out-dir $E/models/with_kegg_s$s --seed $s > $E/results/train_with_kegg_s$s.log 2>&1 || exit 1
done
