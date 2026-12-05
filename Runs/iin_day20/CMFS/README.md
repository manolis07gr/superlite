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

## First attempt (cmf_s, vmax 2600): not converged, not usable

- 16 iterations with T fixed: 10 lambda iterations, then full linearization
  (diagonal, NUM_BNDS 1). Then 5 with T free (MAX_LIN 1.3).
- The depth-49 corrections (2236 km/s) stayed at 1e12-1e14 %. They are excited
  Mg II, Mg III, S III and Si III levels in the outer wing, where the populations
  are tiny.
- CMFGEN scales the whole correction by its worst element. The scale reached
  3e-6, so the dense shell never moved. After the free-T iterations the
  temperatures below 2200 km/s still equal SuperLite's to a few K, and the
  populations stay close to their LTE start.
- The emergent L of 1.2-1.35e10 Lsun (20x the 6e8 Lsun deposited), and the
  -1.1e10 Lsun at the inner boundary, belong to that unconverged LTE start.
  They are not a CMFGEN result. The same doubt applies to the "15x" of the
  fixed-T uniform comparison (D22UCMF).
- Cause of the trouble: the starting T had an 8000 K floor above 2350 km/s,
  against SuperLite's 20-150 kK there. CMFGEN's grid packed 20 of its 80
  depths into 2341-2354 km/s around that jump.

## Second attempt (cmf_s2)

- Outer boundary at 2250 km/s (RMAX 1.1842): the wing above 3.6 sigma holds
  < 2e-4 of the shell mass.
- Smooth starting T from SuperLite (4-20 kK clip).
- From scratch: fixed-T lambda iterations, then linearization, then free T.

Outcome, about 16 iterations with T fixed at SuperLite's:

| Iterations | Method | Result |
|---|---|---|
| 1-7 | Lambda iterations | Step scale 0.04-0.9. L_out 1.0e10, 7.4e9, 6.3e9, 2.8e9, 5.8e9, 4.6e9, 1.35e10 Lsun: oscillating |
| 8-9 | Full linearization (diagonal) | Step scale 4e-6, set by He II n=10-17 and O II excited levels at depth 68-75 inside the shell: frozen |
| 10 | Lambda with MAX_LAM = 2 | Step scale 1.6e-5 (an outer trace level): frozen |
| 11-16 | Lambda with population averaging (DO_AV) | Step scale 0.3-0.9. L_out 5.9e9, 2.0e10, 8.9e9, 6.8e9, 2.0e10, 2.3e10 Lsun: a 3-iteration cycle that does not damp |

The inner-boundary L tracks L_out with the opposite sign.

## Conclusion

Not converged. CMFGEN scales the whole correction by its worst level. In this
He-dominated shell with trace metals, some nearly empty excited level either
freezes the solve (linearization) or lets the populations overshoot (lambda
iterations).

No CMFGEN T or populations are usable for a comparison. The Dessart+22 Zenodo
record (8069692) holds only spectra.

The work went back to SuperLite-side tests against the published spectra.
