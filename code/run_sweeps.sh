#!/bin/sh
# Runs each experiment in its own process (checkpointed), then figures and summary.
cd "$(dirname "$0")"
for e in checks fim nodes excitation tracer duration machines logging sensor beta species discrimination profiles; do
  python run_all.py $e --no-report || echo "experiment $e failed"
done
python run_all.py --report
