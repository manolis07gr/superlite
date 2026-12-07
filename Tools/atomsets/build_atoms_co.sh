#!/bin/bash
# The model-atom set "atoms_co" of the Dessart+22 Ibn/Icn twins (D22S*, D22U*):
# Runs/iin_day20/table_sn5.txt plus Co, Ti, Cr, Ni (ibn_co_extra.txt), CMFGEN's
# line cut gf >= 1e-3 (not for Co, Ti, Cr, Ni), dielectronic resonances only for Co II.
#   usage: Tools/atomsets/build_atoms_co.sh <CMFGEN atomic dir> <output dir>
set -e
here=$(cd "$(dirname "$0")" && pwd); top=$here/../..
A=${1:?CMFGEN atomic data directory}; out=${2:?output directory}
SL_TABLE=$top/Runs/iin_day20/table_sn5.txt GFCUT=1e-3 DIE=none $top/Tools/make_nlte_atoms.sh "$A" "$out"
SL_TABLE=$here/ibn_co_extra.txt DIE=none $top/Tools/make_nlte_atoms.sh "$A" "$out" ti2 ti3 cr2 cr3 co3 co4 ni2 ni3 ni4
SL_TABLE=$here/ibn_co_extra.txt $top/Tools/make_nlte_atoms.sh "$A" "$out" co2
