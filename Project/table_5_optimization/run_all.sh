#!/bin/sh
# Full reproduction: about 1 minute for 80 x 80 and about 25 minutes for 160 x 160 on one core.
set -e
cd "$(dirname "$0")"
python run_optimization.py 80  | tee outputs/log_n80.txt
python run_optimization.py 160 | tee outputs/log_n160.txt
python postprocess.py
