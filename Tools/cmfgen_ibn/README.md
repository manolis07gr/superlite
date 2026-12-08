# CMFGEN reference of the stratified Ibn twin (CMFS3 setup)

Inputs and helpers for a CMFGEN run (cur_cmf_18jun25) of the D22SCoNi shell on the CMFS grid
(1900-2250 km/s, Runs/iin_day20/CMFS). No CMFGEN code here.

- `snhydro_d22sconi.py <SuperLite state> <out>`: SN_HYDRO_DATA on the CMFS grid with D22SCoNi's
  composition (N and Ni included; Ti, Cr, Na dropped and renormalized) and the starting T of the state.
- `superlite2cmfgen_dc.py <SuperLite state> <out dir>`: XzV_IN departure-coefficient files (for
  `DC_METH = R`) from a SuperLite state: each level's share of its super-level by Boltzmann, over its
  LTE population relative to the next ion's ground super-level. From the LTE start the first
  iteration's luminosity was 1e17-1e26 L_sun and unstable; from SuperLite's populations 1.2e12.
- `renumber_f_to_s.py`: run in the model directory after the links are made. CMFGEN's
  RD_F_TO_S_IDS_V4 needs super-level labels 1..NS; FE/II/19apr23/f_to_s_SN_A labels its 209
  super-levels up to 841. The labels are renumbered in order of first appearance (same grouping).
- `VADAT_cmfs3`, `MODEL_SPEC_cmfs3`, `IN_ITS_cmfs3`, `batch_ins_cmfs3.sh`: the run (35 ions, the
  SuperLite atom set's levels and super-levels via Tools/cmfgen_ibn_setup.py). The misc links
  (CHG_EXCH_DATA, NUC_DECAY_DATA, arnaud_rothenflug.dat) are needed besides the ion files.
  DVLOC_SHOCK_POWER is 50 km/s (Dessart+22 Fig. 7, the twin), not the 98.995 of Runs/iin_day20/CMFS/VADAT.
- Build notes: system LAPACK/BLAS instead of MKL; `AR_OPTION = rUv` (with the default deterministic
  `D` archives make treats existing members as missing); flags `-fallow-argument-mismatch -std=legacy`.
  The two local changes of Runs/iin_day20/CMFS/README.md; for the second, EVAL_SHOCK_POWER itself adds
  the shock power to STEQ_T, so the whole call is skipped when non-thermal electrons are on.
