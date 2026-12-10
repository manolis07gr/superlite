# D16A40H: model A at 40 d, hybrid fixed-T source (in_lumg_tkill = 30 kK)

This is the D16A20H construction applied to the 40 d structure of Dessart et
al. 2016 (Fig. 4, left), with L_bol = 1.2389e43 erg/s. It is the 40 d point of
the time sequence. The evolution table against SN 1998S is in
`../D16A20H/README.md`.

`input.par` differs from D16A20H only in:
- the structure;
- L_bol;
- 16 iterations from a saved state. `init/` now holds the state after 26
  iterations (e40d, 16, then a 10-iteration continuation e40c); it is the
  state for the regression FI (`in_fi_only`);
- in_fi = f. The spectrum is a separate formal-integral run (in_fi_only,
  3600-7000 Å, 20 km/s, 12 e.s. passes, in_fi_hotscale = t).

`@ATOMS@` is the old model-atom set (`atoms_co`).

## Results against SN 1998S +31 d

No 1998S spectrum exists at 40 d; +31 d is the latest one. Line columns are peak
over continuum, and colours are continuum flux ratios.

| | B/V | R/V | C III 4650 | He II 4686 | He I 5876 | Hα |
|---|---|---|---|---|---|---|
| iteration 26 (continuation) | 1.339 | 0.579 | 0.970 | 1.002 | 0.999 | 1.096 |
| iteration 16 | 1.336 | 0.613 | 1.019 | 1.036 | 0.997 | 1.098 |
| SN 1998S +31 d | 1.442 | 0.538 | 1.040 | 1.044 | 1.026 | 1.122 |

The formal integral gives L = 4.79e42 erg/s over 3600-7000 Å at iteration 26
(4.70e42 at 16).

**Not converged.** The median NLTE undamped change fell from 1.9 to 0.25 over
the first 16 iterations. Over the 10-iteration continuation it went 0.29, 0.13,
0.12, 0.15, 0.16 (per 2-iteration chunk): it has stalled at 0.12-0.16, against a
tolerance of 0.02, so more iterations alone will not converge it. Between
iterations 16 and 26, B/V moved by 0.003, but R/V fell 0.613 -> 0.579 and
C III 4650 and He II 4686 lost 0.05 and 0.03 of peak. Treat the two rows as
the spread of the unconverged model.
