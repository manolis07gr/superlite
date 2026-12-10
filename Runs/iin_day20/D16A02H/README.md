# D16A02H: model A at 2 d, hybrid fixed-T source (in_lumg_tkill = 30 kK)

This is the D16A20H construction applied to the 2 d structure of Dessart et al.
2016 (Fig. 3, left). It is the 2 d point of the time sequence; the evolution
table against SN 1998S is in `../D16A20H/README.md`.

`input.par` differs from D16A20H in:
- the structure: 106 cells, with the 14 innermost cut, so the inner boundary is
  at τ_es = 364;
- L_bol = 2.7542e43 erg/s;
- 4 iterations from the saved state in `init/`;
- in_fi = f. The spectrum is a separate formal-integral run on the last state
  (in_fi_only, 3600-7000 Å, 20 km/s, 12 e.s. passes, in_fi_hotscale = t).

`@ATOMS@` is the old model-atom set (`atoms_co`), and `@INIT@` is
`init/output.nltex_state` (gunzipped), as for D16A20H.

## Results against SN 1998S +5 d

Line columns are peak over continuum, and colours are continuum flux ratios.

| run | change from this input | B/V | R/V | C III 4650 | He II 4686 | He I 5876 | Hα | emergent L |
|---|---|---|---|---|---|---|---|---|
| e2c | L_bol 1.88e42 | 1.490 | 0.607 | 1.078 | 1.140 | 1.336 | 5.379 | – |
| **this run** | – | 1.702 | 0.498 | 1.099 | 1.149 | 1.082 | 2.635 | 2.67e43 |
| e2A | L_bol 7.6e42 (CMFGEN's), 6 iterations | 1.558 | 0.564 | 1.334 | 1.515 | 1.160 | 4.125 | – |
| e2T | in_lumg_thermal = t, no tkill | 1.576 | 0.509 | 1.382 | 1.488 | 1.050 | 3.592 | 1.55e44 |
| e2co | e2c + atoms_co2 (7 iterations) | 1.494 | 0.603 | 1.231 | 1.322 | 1.336 | 4.881 | – |
| SN 1998S +5 d | | 1.970 | 0.382 | 1.363 | 1.408 | 1.040 | 1.915 | |
| CMFGEN (Fig. 6) | | – | – | – | – | – | 1.210 | 7.6e42 |

Hα/continuum falls as L_bol rises: 5.4 at 1.9e42, 4.1 at 7.6e42, 2.6 at 2.75e43.
The line changes little; the continuum sets the ratio. This run (L 3.5 times
CMFGEN's) is the 2 d analogue, and e2A and e2T bracket it. The steady-state
overshoot of L is a limit of the model, not a tuning parameter (CSM_PHYSICS.md).

## Photosphere

T_e comes from the input structure (in_tesolve = f). T_rad is from the Monte
Carlo J.

| τ_es | r [cm] | T_e | T_rad this run | T_rad e2A | T_rad e2T |
|---|---|---|---|---|---|
| 10 | 9.1e14 | 27.0 kK | 20.3 kK | 14.9 kK | 28.4 kK |
| 2/3 | 1.95e15 | 18.0 kK | 9.9 kK | 7.2 kK | 14.3 kK |
| 0.1 | 2.2e15 | 15.8 kK | 8.2 kK | 5.9 kK | 11.8 kK |

The continuum is too red because J stays below B(T_e), not because T_e is low.
The test of that is the lumg source with the T_e solve (in_tesolve = t,
L_bol 7.6e42), which is the next run.

None of these runs is converged: the median NLTE change at the end is 0.2-0.3.
