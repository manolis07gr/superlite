#!/bin/bash
# Set up a fresh container for the interacting-SN work (the layout the run inputs,
# Tools/obs and the analysis scripts assume):
#   /home/user/dl/atom/atomic          CMFGEN atomic data (Hillier; 1 GB download)
#   /home/user/sl_runs/ibnh/atoms_co   model atoms of the Ibn/Icn twins (Tools/atomsets/build_atoms_co.sh)
#   /home/user/sl_runs/ibnh/atoms      -> atoms_co (the IIn twin uses a subset of the same files)
#   /home/user/sl_build/mpi6/superlite SuperLite, MPI, Release
#   /home/user/dl/zenodo_8069692       published CMFGEN Ibn/Icn spectra (Dessart et al. 2022)
#   /home/user/obs/{raw,spec,wiserep}  observed spectra (Open Supernova Catalog, WISeREP)
# Generated atoms and observed data are not committed; this script rebuilds them.
#   usage: Tools/bootstrap_session.sh [atoms] [build] [refs] [obs]   (default: all)
set -e
top=$(cd "$(dirname "$0")/.." && pwd)
steps=${*:-atoms build refs obs}
has() { [[ " $steps " == *" $1 "* ]]; }

if has atoms; then
  mkdir -p /home/user/dl/atom
  if [ ! -d /home/user/dl/atom/atomic/HE ]; then
    cd /home/user/dl/atom
# (resumed after a dropped connection: the 1 GB transfer often breaks off)
    for try in 1 2 3 4 5 6 7 8; do
      curl -sS -f -m 3600 -C - -O https://sites.pitt.edu/~hillier/cmfgen_files/atomic_data_21jun23.tar.gz \
        && gzip -t atomic_data_21jun23.tar.gz 2> /dev/null && break
      echo "atomic data: download interrupted (try $try), resuming"; sleep $((try * 10))
    done
    tar xzf atomic_data_21jun23.tar.gz && rm -f atomic_data_21jun23.tar.gz
    [ -d atomic/HE ] || { echo "atomic data: expected /home/user/dl/atom/atomic/HE"; exit 1; }
  fi
  if [ ! -f /home/user/sl_runs/ibnh/atoms_co/fe2.atom ]; then
    mkdir -p /home/user/sl_runs/ibnh
    "$top/Tools/atomsets/build_atoms_co.sh" /home/user/dl/atom/atomic /home/user/sl_runs/ibnh/atoms_co > /home/user/sl_runs/ibnh/atoms_co.log 2>&1
  fi
  [ -e /home/user/sl_runs/ibnh/atoms ] || ln -s atoms_co /home/user/sl_runs/ibnh/atoms
fi

if has build; then
  # (a fresh container may have no Fortran/MPI toolchain and no plotting modules)
  if ! command -v mpif90 > /dev/null || ! command -v gfortran > /dev/null; then
    apt-get update -qq && DEBIAN_FRONTEND=noninteractive apt-get install -y -qq \
      gfortran libopenmpi-dev openmpi-bin libopenblas-dev liblapack-dev libblas-dev cmake > /dev/null
  fi
  python3 -c 'import numpy, scipy, matplotlib' 2> /dev/null || pip install -q numpy scipy matplotlib
  b=${SL_BUILD:-/home/user/sl_build/mpi6}; mkdir -p $b && cd $b
  cmake -DUSE_MPI=ON -DUSE_OPENMP=OFF -DCMAKE_BUILD_TYPE=Release "$top" > cmake.log
  make -j4 superlite > make.log 2>&1 || { tail -30 make.log; exit 1; }
fi

if has refs; then
  d=/home/user/dl/zenodo_8069692
  if [ ! -d $d/all ]; then
    mkdir -p $d/all && cd $d
    curl -sS -f -m 1800 -L -o snibn_spec.tgz https://zenodo.org/api/records/8069692/files/snibn_spec.tgz/content
    tar xzf snibn_spec.tgz -C all
  fi
fi

if has obs; then
  mkdir -p /home/user/obs/raw /home/user/obs/spec /home/user/obs/wiserep
  cd /home/user/obs/raw
  for sn in SN1998S SN2005ip SN2006gy SN2006jc SN2008es SN2010al SN2010jl SN2011hw SN2015U SN2017hcc PS1-12sk LSQ12btw; do
    [ -s $sn.json ] && continue
    for r in sne-1990-1999 sne-2005-2009 sne-2010-2014 sne-2015-2019; do
      curl -s -f -m 300 -o $sn.json https://raw.githubusercontent.com/astrocatalogs/$r/master/$sn.json && break
      rm -f $sn.json
    done
  done
  python3 "$top/Tools/obs/extract.py"
  cd /home/user/obs/wiserep
  for n in 2019hgp 2021csp 2019jc 2019kbj 2022ann 2023emq 2023xgo 2023fyq 2018bcc 2019deh 2020nxt 2017hcc 2006gy; do
    bash "$top/Tools/obs/wiserep_fetch.sh" $n
  done
fi
echo "bootstrap done: $steps"
