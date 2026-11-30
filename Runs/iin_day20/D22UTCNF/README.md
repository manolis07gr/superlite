# D22UCo: the uniform Ibn twin (D22UG setup) with cobalt

As D22SCo for the uniform composition: the Fe-group column split into Fe
(55%) and Co (45%), Co II-IV NLTE atoms (see ../D22SCo/README.md).

## D22UTCN: Ti, Cr and Ni added

D22UCo with the Fe-group column split as in he4p0's mass averages
(Dessart et al. 2021, Table A.7): of the Fe-group mass F, Ti 8.3e-4 F,
Cr 3.9e-3 F, Co 0.48 F (56Co and 59Co), Ni 0.128 F (58Ni), Fe the rest.
The model atoms add Ti II-III, Cr II-III and Ni II-IV (CMFGEN data, line cut
by f_to_s as for Co). The warm start is D22UCo's state with the new elements
in their ground states (`Tools/nltex_state_add_element.py`, which now inserts
an element at its place in Z). Aim: the UV blanketing of Ti, Cr and Ni that
D22UCo misses (its 1000-3500 A is 3-4 times CMFGEN's).

## D22UTCNF: Fe as in unicomp

Dessart+22 (Sect. 4.3) give unicomp's iron abundance: Fe = 0.016 throughout
the CDS. D22UTCN split the deficit-filled Fe-group column (0.0289) into Fe
0.0112, Co, Ni, Ti and Cr. D22UTCNF takes Fe 0.016, 56Co 0.0137 (half of
the 56Ni of he4p0, decayed), stable Ni 0.00375, Ti 2.4e-5 and Cr 1.1e-4
(Dessart et al. 2021, Table A.7), and takes the difference (0.0048) from Ne,
which was a filler (0.4 O) to begin with.

Results (SuperLite / CMFGEN luminosity in 1000-3000, 3000-3500, 3500-3850,
3850-4400, 4400-5000, 5000-7000, 7000-10000 A; last-iteration spectra
except D22UCo, its 12-pass final spectrum):

| model | UV | 3000-3500 | 3500-3850 | 3850-4400 | 4400-5000 | 5000-7000 | 7000-10000 |
|---|---|---|---|---|---|---|---|
| D22UCo | 3.73 | 3.01 | 1.31 | 0.96 | 0.84 | 0.72 | 0.62 |
| D22UTCN | 1.99 | 1.99 | 1.37 | 0.98 | 0.88 | 0.71 | 0.57 |
| D22UTCNF | 1.61 | 1.77 | 1.27 | 0.96 | 0.92 | 0.73 | 0.58 |

The ionization of D22UTCNF's shell (mass-weighted over its 12 densest
cells, 6.9-8.0 kK) is that which Dessart+22 report for unicomp: He 70% He I
/ 30% He II, O 97% O II, Mg half Mg II half Mg III, Ca 99.6% Ca III, Fe
34% Fe II / 66% Fe III. SuperLite emits 2.15e42 erg/s over 1000 A - 2.5 um
of the 2.30e42 injected; CMFGEN's spectrum holds 2.50e42, 0.20e42 more than
the injected power. The deficit at 5500-10000 A is 0.35e42 erg/s.
