#!/bin/bash
# One <=2-h chunk of a slsn_iin model: run_chunk.sh <model dir in this kit> <work dir> <chunk n> [niter]
# Chunk 1 starts cold (in_nltex_init = 'none'), or from the run directory PREV if set; chunk n > 1 warm-starts from the
# state, Monte Carlo estimators and damping of chunk n-1 (<work>/c<n-1>).
# Environment: ATOMS (model atoms; default /home/user/sl_runs/ibnh/atoms_co2),
# SL (the superlite binary), NP (MPI ranks, default 3), FI (t: keep the model's in_fi,
# so the chunk ends with the formal-integral spectrum; default f).
set -e
kit=$(cd "$(dirname "$0")" && pwd); m=$1; work=$2; n=$3; niter=${4:-6}
atoms=${ATOMS:-/home/user/sl_runs/ibnh/atoms_co2}; sl=${SL:-/home/user/sl_build/icn/superlite}
d=$work/c$n; mkdir -p $d
cp $kit/$m/input.str $kit/$m/input.wlgrid $kit/$m/input.fluxwl $d/
for f in Atoms Tinit.dat data.bf_verner data.ff_sutherland data.ion data.zeta; do ln -sfn $kit/../../Data/$f $d/$f; done
if [ "$n" -gt 1 ] || [ -n "$PREV" ]; then
  p=$work/c$((n-1)); [ "$n" -eq 1 ] && p=$PREV; mkdir -p $d/init
  cp $p/output.nltex_state $p/output.nltex_jmc $p/output.nltex_dmp_* $d/init/
  [ -f $p/output.lumg_hnet ] && cp $p/output.lumg_hnet $p/output.lumg_power $d/init/ 2>/dev/null || true
  init=$d/init/output.nltex_state
else
  init=none
fi
sed -e "s|@ATOMS@|$atoms|" -e "s|@INIT@|$init|" -e "s|^\( *in_niter *= *\).*|\1 $niter|" \
    -e "s|^\( *in_fi *= *\).*|\1 ${FI:-f}|" $kit/$m/input.par > $d/input.par
cd $d; OPENBLAS_NUM_THREADS=1 mpirun --allow-run-as-root -np ${NP:-3} $sl > run.log 2> run.err < /dev/null
