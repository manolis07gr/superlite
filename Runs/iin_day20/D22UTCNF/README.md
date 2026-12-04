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

### The red deficit: what it is not

- Temperature: D22UT9 and D22UT10 (the shell held at 9 and 10 kK) raise the
  UV excess (1000-3000 A: 2.49, 3.17) and leave the red (0.62, 0.64) and the
  Mg II 7896/8234/9218, Ca II 8542 and He I 7065 lines as they are (only
  O II 7320 rises, 0.17 -> 0.54). The self-solved T is not the cause.
- The electron scattering of the trapped line photons in the formal
  integral (in_nltex_vturb = -1): no change (every band and line within 0.1).
- Energy: the Monte Carlo budget closes (2.296e42 injected = 2.262e42 out +
  0.035e42 adiabatic); 0.054e42 leaves beyond 2.5 um.

What it is (D22UTCNF state, cells 30-33): the upper levels of the weak red
lines are underpopulated relative to their lower levels. Departure
coefficients relative to the next ion: Mg II 3s 100, 3p 100, 4s 72, 4p 24-32,
5s 7-10, 4d 10-14 (so the 7896, 8234 and 9218 source functions are 0.3-0.4 of
B); Ca II 4s 21, 3d 23, 4p 4.8 (8542: 0.2 of B), with Ca II only 0.4% of Ca
although Ca II K has a Sobolev depth of 2e4 (Mg II k 1.5e8).

## With the CSM deposition fixed

The lum column at full precision and no decay power in the CSM (the
progenitor's wind has no 56Co): the thin CSM settles at 1.9-2.7 kK (it had
alternated between the 1000 K floor and 1.7-2.0e5 K; with the decay power in
it, 0.9-1.5e5 K throughout). Last-iteration spectrum, 12 iterations from the
earlier state (SuperLite / CMFGEN):

| | 1000-3000 | 3000-3500 | 3500-3850 | 3850-4400 | 4400-5000 | 5000-7000 | 7000-10000 |
|---|---|---|---|---|---|---|---|
| before | 1.61 | 1.77 | 1.27 | 0.96 | 0.92 | 0.73 | 0.58 |
| CSM fixed | 1.34 | 1.52 | 1.15 | 0.96 | 0.92 | 0.69 | 0.58 |

Lines: He I 5876 1.22 (was 0.54), 6678 1.11 (0.59), 7065 1.25 (0.25); O I 8446
0.99; Mg II 7896 0.32 (0.07), 9218 0.46 (0.22), 8234 0.32; Ca II 8542 0.11;
O II 7320 0.12.

## Converged 12-pass spectrum (all power as fast electrons, the deposition of the published models)

One more iteration from the saved state (to regenerate output.nltex_jmc;
the populations are unchanged), then the formal integral, 10 passes
(converged to 1e-3 after 8), L = 1.904e42 erg/s.  Against the Zenodo unicomp
spectrum of Dessart+22 (bands 1000-3000, 3000-3500, 3500-3850, 3850-4400,
4400-5000, 5000-7000, 7000-10000 Å):

    1.04 1.32 1.02 0.84 0.80 0.66 0.60
    He I 5876/6678/7065 0.99/0.91/1.01, O I 8446 0.42, Mg II 7896/8234/9218
    0.37/0.24/0.32, Ca II 8542 0.09, O II 7320 0.11

The single-pass spectra of the iterations (Monte Carlo J in the scattering)
scatter by up to a factor 2 in the lines between iterations with the same
populations; the 12-pass spectrum is the reproducible one.
