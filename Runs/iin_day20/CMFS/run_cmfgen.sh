#!/bin/bash
# CMFGEN run of the Ibn dense-shell reference (Tools/ibn_cds_reference.py, Tools/cmfgen_ibn_setup.py)
cd "$(dirname "$0")"
ulimit -s unlimited
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
echo "started $(date)" > batch.log
/home/user/dl/cmfgen/cur_cmf/exe/cmfgen_dev.exe >> batch.log 2>&1
echo "finished $(date) rc $?" >> batch.log
