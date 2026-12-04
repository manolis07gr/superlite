# CMFGEN reference run of the stratified he4p0 Ibn model (cut at 1900 km/s)

Input files for my own CMFGEN run of the stratified Dessart+22 he4p0 model.
The SuperLite twin is D22SCr. The aim is a cell-by-cell comparison of T,
ionization, Mg II / Ca II level populations and line source functions, to find
why the SuperLite red Mg II / Ca II / O I lines are 3-10x weaker.

- `SN_HYDRO_DATA`: made by `Tools/cmfgen_snhydro_from_superlite.py`.
  - Velocity range 1900-2600 km/s.
  - 10 elements; the Fe group is split 55% Fe56 / 45% Co56.
  - The starting T comes from the D22SCr state.
- `MODEL_SPEC`: 27 ions (He, C, O, Ne, Mg, Si, S, Ca, Fe, Co), ND 80.
- `VADAT`: shock power 2e42 erg/s, radioactive decays, non-thermal electrons,
  local gamma-ray deposition, zero-flux inner boundary, FIX_T T for the first
  lambda iterations (manual recipe for a first nebular model).
- `IN_ITS`: 30 lambda iterations.
- Two local changes to my CMFGEN build. They are described here, but no CMFGEN
  code is copied.
  1. The non-thermal electron solver now uses all deposited power (decay plus
     shock). Before, it used the decay power only, while Dessart+22 put all of
     it into fast electrons.
  2. With non-thermal electrons on, the shock power was added to the energy
     equation twice. The second addition is now skipped.

- Decay energy: with the hydro age equal to SN_AGE, CMFGEN computes zero decay
  energy (time step 0). The hydro file age is 0.01 d earlier and INS_DEP = T, so the
  instantaneous 56Co power (2.68e41 erg/s) is deposited. The earlier uniform
  CMFGEN run (D22UCMF) had no decay heating for this reason.

Status: running (fixed-T lambda iterations).
