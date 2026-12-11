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

## ibn_V3 (replaces ibn_F4Tb2)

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

The FI-only rerun of the V3 state (`in_fi_only`, 1 iteration) PASSES against this
record: bands and L within 0.1 %, EWs within 0.6 %.
