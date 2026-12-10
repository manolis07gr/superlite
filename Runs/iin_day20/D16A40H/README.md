# D16A40H: model A at 40 d, hybrid fixed-T source (in_lumg_tkill = 30 kK)

This is the D16A20H construction applied to the 40 d structure of Dessart et
al. 2016 (Fig. 4, left), with L_bol = 1.2389e43 erg/s. It is the 40 d point of
the time sequence. The evolution table against SN 1998S is in
`../D16A20H/README.md`.

`input.par` differs from D16A20H only in:
- the structure;
- L_bol;
- 16 iterations from the saved state in `init/`;
- in_fi = f. The spectrum is a separate formal-integral run (in_fi_only,
  3600-7000 Å, 20 km/s, 12 e.s. passes, in_fi_hotscale = t).

`@ATOMS@` is the old model-atom set (`atoms_co`).

## Results against SN 1998S +31 d

No 1998S spectrum exists at 40 d; +31 d is the latest one. Line columns are peak
over continuum, and colours are continuum flux ratios.

| | B/V | R/V | C III 4650 | He II 4686 | He I 5876 | Hα |
|---|---|---|---|---|---|---|
| this run | 1.336 | 0.613 | 1.019 | 1.036 | 0.997 | 1.098 |
| SN 1998S +31 d | 1.442 | 0.538 | 1.040 | 1.044 | 1.026 | 1.122 |

The formal integral gives L = 4.70e42 erg/s over 3600-7000 Å.

**Not converged.** The median NLTE undamped change fell from 1.9 to 0.25 over
the 16 iterations, against a tolerance of 0.02. A continuation of 10 iterations
is running, and the row will be restated from it.
