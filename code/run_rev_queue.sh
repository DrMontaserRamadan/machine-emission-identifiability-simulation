#!/bin/sh
# Revision experiment queue. Start it only when no other run_all.py is running. Runs each experiment in its own
# process; finished cells are cached in results/_partial_v2/<exp>/, so re-running this script resumes.
cd "$(dirname "$0")"
export PYTHONUNBUFFERED=1
export MEI_NPROC=${MEI_NPROC:-8}
for e in rev_relgain rev_partial_mech rev_vnf rev_scale rev_discrim rev_combo rev_gainsens rev_ffsens rev_logger; do
  python run_all.py $e --no-report >> ../results/rev_queue_log.txt 2>&1 || echo "experiment $e failed" >> ../results/rev_queue_log.txt
done
echo "QUEUE_DONE" >> ../results/rev_queue_log.txt
