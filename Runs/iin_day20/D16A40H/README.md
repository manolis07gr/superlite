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
0.12, 0.15, 0.16 (per 2-iteration chunk), 0.12-0.16 against a tolerance of 0.02.
That is not a measured stall: each 2-iteration chunk keeps the init populations in
its first iteration, and the chunks did not carry `output.nltex_dmp_*`, so the
damping restarted at 0.5 each time. The continuation was 5 NLTE updates at fixed
damping. An 8-iteration continuation with the damping history (e40c_06) is
queued; the record `iin_D16A40` is from this under-converged state, so expect it
to FAIL after that continuation (an intended re-record with before/after, not a
regression). Between
iterations 16 and 26, B/V moved by 0.003, but R/V fell 0.613 -> 0.579 and
C III 4650 and He II 4686 lost 0.05 and 0.03 of peak. Treat the two rows as
the spread of the unconverged model.

## Open item: deep J_FI/J_MC

At τ_es > 60 the formal integral's 4000-10000 Å J is 1.6-3.9 times the Monte
Carlo's (e40c_05, the 3500-10000 Å FI fw40c); it is 0.97-0.99 at τ_es 20-6 and
the systematic 1.18-1.20 outside the injection cells (63-67). Not investigated;
it does not reach the emergent spectrum at the 1 % level, since those layers are
under τ_es > 60.

