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

CMFGEN's `REGRID_LOG_DC_V1` checks whether an XzV_IN file has a `!Format date` line. If it does
not, and the last value read is below 0.2, it treats the file as b − 1 and adds 1 to every
departure coefficient. The files written here before the fix had no such line, so every small b
(He I ground in the He shell, C II, every III stage) became about 1, i.e. LTE. In the 7–8 kK He
shell this started CMFGEN with He II at 4e5 cm^-3 against SuperLite's 2e9. The writers
(`superlite2cmfgen_dc.py`, `dc_rescale_top.py`) now put a `!Format date` line first, with 7-value
depth records.

With that, a `NUM_ITS = 0` run (it writes the start populations to the POPxxx files in about a
minute) gives stage fractions within a factor of 2 of SuperLite's. The rest comes from interpolating
in r between SuperLite cells and from CMFGEN's n_e and T at its depths.
`dc_fix_ionization.py <IN dir> <NUM_ITS=0 run dir> <SuperLite output.nltex> <out dir>` multiplies
each stage's departure coefficients by (n_j / n_j+1)_SuperLite / (n_j / n_j+1)_CMFGEN. After one
pass every stage that holds more than 0.1 % of its element is within 10 % at the depths of cells 34
and 40 (Mg IV 0.78). `dc_rescale_top.py`, the earlier attempt that rescaled only the top stage,
cannot work: CMFGEN renormalizes each species, and the chain of ratios fixes the ionization.
