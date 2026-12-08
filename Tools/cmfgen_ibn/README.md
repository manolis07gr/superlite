# CMFGEN reference of the stratified Ibn twin (CMFS3 setup)

Inputs and helpers for a CMFGEN run (cur_cmf_18jun25) of the D22SCoNi shell on the CMFS grid
(1900-2250 km/s, Runs/iin_day20/CMFS). No CMFGEN code here.

- `snhydro_d22sconi.py <SuperLite state> <out>`: SN_HYDRO_DATA on the CMFS grid with D22SCoNi's
  composition (N and Ni included; Ti, Cr, Na dropped and renormalized) and the starting T of the state.
  With `--ne-state` (third argument) also the state's n_e. CMFGEN builds DC_METH R populations with the
  n_e of SN_HYDRO_DATA, so without this option the populations are not the state's. In the core, CMFS's
  n_e is 0.53-0.79 times SuperLite's; the GENCOOL run below used it (5.84e9 against 7.95e9 at 2000 km/s).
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

## Outcome (bounded attempt, about 2 h)

- From LTE (`DC_METH LTE`): iteration-1 luminosity 1e17-1e26 L_sun, then "Mean intensity blowing up"
  (MAX_LAM 1e4) or a 1000 % J(mom)/J(ray) mismatch at the outer boundary.
- From SuperLite run C's populations (`DC_METH R`) with PURE_HUB, the relativistic and advection
  terms, NEG_OPAC_OPT SRCE_CHK, METHOD LOGMON, MAX_CF 1000, shock power as heat (TRT_NON_TE F):
  L = 1.62e9 L_sun at iteration 1 with zero flux at the inner boundary (sane; 2.7 times the deposited
  6e8 L_sun at SuperLite's fixed T), then 1.62, 1.79, 2.05, 2.17, 2.17e9 L_sun over iterations 2-6 at fixed T.
  With SCALE_OPT MAJOR the first linearization (corrections up to 1.2e5 % at the outer boundary) gave
  NaN in iteration 2; with SCALE_OPT NONE and MAX_LIN 2 the run went on, but trace levels kept asking
  for 1e7-1e15 % corrections and iteration 7 (after T was freed) gave NaN. Not converged; no
  CMFGEN T or populations for a cell-by-cell comparison.
- Linearized iterations take about 30 min (35 ions, MAX_CF 1000, 3 threads), lambda iterations 10 min.

## GENCOOL at SuperLite's state (`gencool_read.py`)

A single CMFGEN iteration (FIX_T, DC_METH R from SuperLite run C's departure coefficients) writes
GENCOOL. It does so after the transfer and the rate evaluation and before the population solve
(`cmfgen_sub.f`), so the terms are CMFGEN's rates and J for SuperLite's T and populations.
Volume-integrated: bound-free -3.9e41 (net heating), collisional +6.7e41, free-free +1.5e41, a total
cooling of 4.3e41 erg/s against 2.0e42 shock + 2.7e41 decay heating. The emergent L of that
iteration (6.2e42 erg/s) is not thermal: it comes from populations out of statistical equilibrium
in CMFGEN's field. Per depth: `gencool_read.py GENCOOL 2000 2105`.

### Keeping SuperLite's ionization in a DC_METH R start

With `DC_METH R`, CMFGEN does not take the top ion density from the XzV_IN
files: it anchors the stage above each species' highest XzV_IN file at its LTE
value, and every lower stage follows from its departure coefficients. In the
7–8 kK He shell this reset He II from 2e9 to 4e5 cm^-3. Check the `Ion Density`
row of each XzVPRRR against column 2 of the XzV_IN depth headers. If they
differ, run `dc_rescale_top.py <IN dir> <run dir> <new IN dir>` and repeat the
run. The script multiplies the highest stage's departure coefficients by the
intended density over the density CMFGEN used.
