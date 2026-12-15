# Analog regression record

`analogs.json` holds each analog's band ratios, L(3500-10000 A) and diagnostic-line
EW/peak, computed by `Tools/regress_analogs.py` from its reference spectrum.
Before a change to physics or numerics is merged into csm-physics, rerun the FI on
each analog's saved state (`in_fi_only`, the state named in the analog's README)
and run

    python3 Tools/regress_analogs.py check NAME output.fi_spectrum

Every analog must PASS.  Default tolerances: bands and L 3 %; line EW
15 % + 1 A.  Noise check: D16A20H runH4 vs runH5 (two runs from the same
state, 6 iterations apart) passes, with He II 4686 the closest to the
limit (8.8 vs 11.0 A).

A change that is meant to improve an analog will FAIL by design.  In that case,
record the new reference in the same commit, put the before/after in the analog's
README, and check the other analogs again.

E06t vs E06u (6 more iterations) fails in O I 7774 (EW 3.9 -> 11.3 A) and in
the red bands (3-5 %).  So the Icn analog's lines are not converged at the 15 %
level, even though its bands relative to the data are stable to 0.07.

## FI recipe per record

| record | FI-only recipe | why |
|---|---|---|
| icn_E06f, icn_D22U12S | `in_fi_only`, `in_fi_nes = 12`, `in_fi_nesdv = 60`, 10 km/s, 1000-25000 A | E06f: matches the MC in 3700-5300 A within 0.02; red bands 0.05-0.07 low (CSM_PHYSICS 4.10) |
| slsn_X30 | `in_fi_nes = 0` by design | tkill hybrid: FI/MC L 1.014, all bands within 1 sigma of the MC; 12 passes put 3700-4500 A 0.11 low (L 1.072) |
| iin_D16A20H | runH5 12-pass FI | |
| ibn_H6 | `in_fi_only` on the H6 state, H6's own FI settings (`in_fi_nes = 12`, `in_fi_nesdv = 60`, `in_fi_nestol = 1e-3`, Doppler profiles on the comoving line grid) | the in-run FI of H6 and the FI-only rerun agree within 0.1 % (bands 0.005 %, EWs 0.1 %) |

Use the same recipe for the check as for the record.

Monte Carlo records (`--mc`, no lines): `ibn_H6_mc`, the Monte Carlo of H6 beside `ibn_H6`.
Check a run directory of at least two iterations from the record's state:

    python3 Tools/regress_analogs.py check ibn_H6_mc RUNDIR

The bands and L are exact bin-overlap integrals of `output.flx_luminos` (mean of the last two
iterations, the `mcits` of the record) over the bins of `output.flx_grid`. Iteration-to-iteration
noise is ≤ 0.6 % per band in H6, well inside the 3 % tolerance.

## icn_E06f (replaces icn_E06u) and icn_D22U12S re-recorded with in_nltex_tecdest

`in_nltex_tecdest` is on by default: the thermal balance's solves of the rates use each cell's own
continuum destruction (CSM_PHYSICS, flag table).  Both Icn records are now taken with it.

icn_E06f is E06f re-converged on atoms_co2: the c2 state plus 4 + 6 iterations with the option
(`tp_e06f_on`, `tp_e06f_on2`).  The step criterion is met (max 0.25 %/it in cells 34-41); the drift is
still monotonic, with an estimated tail of +1.4 % in T_e in cells 37-39.  That tail moves the EWs by
~1-3 A, inside the tolerances.  icn_E06u's state, inputs and FI recipe are lost.  Its FI was probably
`in_fi_nes = 0`, but that is unverified, and it was not converged (E06r, the same structure with
`in_nltex_fij = 1`, gives C II ~65 A).  So icn_E06u fails against icn_E06f by design:

| | icn_E06u | icn_E06f |
|---|---|---|
| bands 3700-4500 / 4500-5300 / 6200-7000 / 7000-8000 / 8000-9000 | 1.989 1.437 0.789 0.591 0.466 | 1.593 1.321 0.626 0.475 0.279 |
| C III 4650 / 5696, C IV 5801 EW [A] | 0.5 / -13.8 / -0.1 | 14.7 / 16.7 / -12.1 |
| C II 6580, O I 7774, O I 8446 EW [A] | 1.5 / 11.3 / -1.2 | 63.7 / -3.0 / 27.0 |

The same state without the option (4 iterations, `tpfi_e06f_off`) gives 1.549 1.278 0.612 0.459 0.275,
with C II 64.7 and O I 8446 33.1 A.  icn_D22U12S (4 iterations with the option from u12s2) passes
against its old record (bands <= 0.003, EWs <= 0.6 A) and is re-recorded from that run.  slsn_X30 and
iin_D16A20H have `in_tesolve = f`, never reach the option, and keep their records.

## ibn_H6 (replaces ibn_V3)

V3 was not converged: 3 more iterations raise its UV by 4-8 % and L by 1.7 % (CSM_PHYSICS 4.9).
ibn_H6 is the converged D22SCoNi state H6 (cell 33 held at 11700 K for one chunk from W10, then
the free chunks H2-H6, ≲ 1 % per chunk; CSM_PHYSICS 4.9). The record is the FI-only rerun of
the H6 state with the build of 9459175 and H6's own FI settings. It reproduces the in-run FI of
H6 within 0.1 %: bands within 0.005 %, L identical, EWs within 0.1 %. (The rerun's coarse passes
stopped at pass 10 by `in_fi_nestol`; the in-run FI ran 12.) ibn_V3 fails against it by design:

| | ibn_V3 | ibn_H6 | |
|---|---|---|---|
| 3700-4500 / 5300-5900 | 1.775 | 1.852 | +4.3 % |
| 4500-5300 / 5300-5900 | 1.495 | 1.450 | -3.0 % |
| 6200-7000, 7000-8000, 8000-9000 | 0.673, 0.558, 0.386 | 0.677, 0.572, 0.385 | ≤ 2.5 % |
| L(3500-10000 A) | 1.537e42 | 1.641e42 | +6.8 % |
| He I 5876 / 6678 / 7065 EW | 105 / 54 / 124 A | 111 / 51 / 132 A | |
| He II 4686 EW | 19.1 A | 21.0 A | CMFGEN 12.5 A |
| CaII8500 EW | 42.0 A | 27.9 A | CMFGEN 4.2 A (same metric) |

Two caveats:

1. **The formal integral of this state carries an open excess over the Monte Carlo.** FI/MC is
   1.10 in L at 1000-25000 A (largest at 1000-4000 A; CSM_PHYSICS 4.9,
   T13-T19). From V3_4 to H6 the FI L(3500-10000 A) rises 6.8 % while the Monte Carlo's falls
   3.4 %. So this record is a regression anchor for the FI, not a validation. A later fix of the
   FI excess will fail it by design and must be checked against the Monte Carlo bands below,
   which are the primary comparison with CMFGEN for this model: a fix must not move them.

   Monte Carlo of H6 (record `ibn_H6_mc`, `--mc`: `output.flx_luminos`, the bins over each band,
   mean of the last two iterations; the two agree to ≤ 0.6 % in every band; V3_4 fails it in
   4500-5300 A, +4.4 %, and L, +3.5 %):

   | | 3700-4500 | 4500-5300 | 6200-7000 | 7000-8000 | 8000-9000 | L(3500-10000 A) |
   |---|---|---|---|---|---|---|
   | V3_4 MC | 1.747 | 1.530 | 0.675 | 0.545 | 0.398 | 1.555e42 |
   | H6 MC | 1.766 | 1.466 | 0.681 | 0.558 | 0.404 | 1.503e42 |

   (bands over the 5300-5900 A mean; L in erg/s). First recorded with a parse of
   `output.flx_grid` that took the header's last token as the first bin edge, which put every bin
   one bin (0.33 % in wavelength) too blue; with the header parsed (as csm-icn bbb157f) the
   values move by ≤ 0.2 % and every PASS/FAIL above stands.

2. **CaII8500 is a blend metric, not a Ca II measure.** The 8400-8750 A region is a blend in both
   codes, with no isolated triplet. Its EW is set by the continuum windows: from V3_4 to H6 the mean
   FI flux in the line window (8460-8700 A) changes by -1.5 % and the right window (8720-8760 A)
   by +0.1 %, while the left window (8400-8440 A) rises by 6.8 %, part of a 7-13 % rise over
   8000-8450 A from the FI excess above. CMFGEN's EW in this region is 4 to 78 A depending on the
   continuum windows (4.2 A with this metric). In absolute flux H6/CMFGEN is 0.93 in the left
   window (V3 0.87), 1.14 in the line window (1.15) and 1.23 in the right window (1.23).

## ibn_V3 (replaced by ibn_H6; replaced ibn_F4Tb2)

The Ibn analog is re-recorded with the second NLTE J band, `in_nltex_fij2`, at
1500-4000 A, 60 km/s, 2 passes and 1 ray per cell. The run is D22SCoNi V3: F4Tb2
plus 11 iterations (CSM_PHYSICS 4.9). The FI of the rates' J band was 0.65-0.70 of
CMFGEN before; that deficit is what the change removes. ibn_F4Tb2 fails against it
by design:

| | ibn_F4Tb2 | ibn_V3 | |
|---|---|---|---|
| L(3500-10000 A) | 1.319e42 | 1.537e42 | +16.5 % |
| 4500-5300 / 5300-5900 | 1.617 | 1.495 | -7.6 % |
| 7000-8000 / 5300-5900 | 0.597 | 0.558 | -6.6 % |
| Ca II 8500 EW | 81 A | 42 A | |
| He II 4686 EW | 15.3 A | 19.1 A | CMFGEN 12.5 A |

The normalized "drops" come from the normalization band rising by 18 %. In absolute
terms every band moves toward CMFGEN (FI/CMFGEN):

| Band [A] | F4Tb2 | V3 |
|---|---|---|
| 1000-1500 | 0.65 | 0.72 |
| 1500-2000 | 0.70 | 0.98 |
| 2000-2700 | 0.63 | 0.72 |
| 2900-4000 | 0.67 | 0.81 |
| 3800-4500 | 0.78 | 0.94 |
| 4000-5500 | 0.86 | 0.96 |
| 5500-8000 | 0.87 | 1.04 |
| 8000-9500 | 0.79 | 0.92 |
| total | 0.81 | 0.94 |

- Toward CMFGEN: L, and Ca II relative to the continuum.
- Away from it: He II 4686. Its line flux grows faster than the continuum because of
  radiation-driven heating of cells 34-35, where T_e rises by about 500 K.
- The 5300-7000 A bands now overshoot CMFGEN by 4-11 %, as Fe II pseudo-continuum.

The FI-only rerun of the V3 state (`in_fi_only`, 1 iteration) PASSED against the ibn_V3
record: bands and L within 0.1 %, EWs within 0.6 %.
