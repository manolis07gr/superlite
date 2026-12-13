# D22U12N: D22U12 with only the decay share of the power as fast electrons

D22U12 (the he12p0 shell, an Icn analogue) passes all of the deposited power
to fast electrons (in_nt_lumg = 1). Its spectrum has strong C II recombination
lines (7231/7236, 3919/3921, 1760 A, 3-7 times the local continuum) that
CMFGEN's he12p0 spectrum (Dessart+22 Fig. 8) does not show: in the inner,
power-deposition half of the shell (9-11 kK) carbon is 66-94% C III. Here
only the decay power (5.26e41 of 2.526e42 erg/s, in_nt_lumg = 0.2081) goes to
fast electrons and the shock power is heat, as in D22UN for the Ibn twin.

## Result (12 iterations from D22U12's state, last-iteration spectrum)

The C II recombination lines fall to the continuum level (peak over the local
continuum: 7199 A 6.9 -> 2.5, 4721 A 2.9 -> 1.5, 3900 A 2.4 -> 1.6, 1750 A
5.7 -> 2.5). Against Dessart+22 Fig. 8 he12p0 (fig8_compare.py, 3000 km/s,
flux scaled): rms 0.122 (D22U12: 0.184); bands 1000-3000 1.32 (2.40),
3000-4000 0.96, 4000-5000 0.88, 5000-6000 0.85, 6000-7000 1.02, 7000-8500
1.29, 8500-10000 1.15. The red features (Mg II, O I, Ca II positions) match
CMFGEN's in place, 15-30% stronger; 4500-5600 A is 10-25% low.

So for the C/O-rich shell, the shock power as heat matches CMFGEN's spectrum
better than as fast electrons, while for the He-rich he4p0 shell the fast
electrons were needed for the He I lines (D22SF against D22S). How CMFGEN
deposited the shock power in Dessart+22 is not in the paper.

## Convergence and line formation with the current code (Dec 2026)

Runs continued from D22U12N's state with the merged code (formal integral on
the comoving line grid, `in_nltex_javg = jbavg = 0.5`, `in_nltex_fijnes = 1`,
`in_nltex_tolmin = 1e-2`): U12c (12 iterations, 2^20 packets), U12e (8, 2^21),
U12nb (8 more, 2^21, `in_nltex_bbext = f`).

Median undamped change of the states above 1e-2: U12c stalls at 0.15-0.26;
with 2^21 packets it falls steadily, 0.49 -> 0.095 (U12e) and 0.31 -> 0.078
(U12nb). Cells 55-80 (the low-density outer ejecta, 2350-5800 km/s) sit at
the 1000 K floor of the thermal balance (Ne III 15.5 um fine-structure cooling
exceeds the photoionization heating at any T there); there C II drifts by
~1.6x per iteration and sets a third of the cells' residuals, but no optical
line of the comparison forms there (nltex_line_cells.py: O I 7774, C II
6580/7234 come from the dense shell, cells 25-41, 7.7-9.2 kK).

The final spectrum depends on the electron scattering: with the Monte Carlo J
(`in_fi_nes = 0`, the default) the line peaks are 10-40% higher than with the
scattering iterated in the formal integral (`in_fi_nes = 12`,
`in_fi_nesdv = 60`), which is the CMFGEN-like treatment; quote the latter.

Peak over the local continuum (8 A smoothing), CMFGEN he12p0 (Fig. 8) against
U12nb (nes = 12):
4650 1.19 / 1.58; C IV 5801 0.92 / 1.08; C II 6580 1.24 / 1.08;
C II 7234 1.54 / 1.46; O I 7774 1.02 / 1.11; O I 8446 1.57 / 1.20;
C II 9234 1.78 / 1.25.
Bands over CMFGEN's, normalized at 5500-6500 A (3500-4000 ... 8500-9500 in
500-1000 A steps): 1.05 0.82 0.94 0.88 1.00 1.04 1.11 0.90. `in_nltex_bbext = f`
moves the bands by <= 10% (red closer to CMFGEN) and the lines by <= 0.09.

The 4650 A feature is not C III: removing the C lines in 4610-4690 A
(`in_fi_mask`, formal integral 4000-5500 A with nes = 12) changes its peak by
0.0%, O, N, Ne, Mg, Si, S, Ca also by 0.0%; Fe lowers it by 14%, Co by 5%,
Ti and Cr raise it by 5% and 2% (they absorb), all elements together (253
lines) by 60% (4560-4740 A: 67%). It is a blend of the Fe-group forest (the
single-element effects do not add: the lines overlap). The mask does not touch
H and He (Sobolev resonances), so He II 4686 is untested. The excess against
CMFGEN is thus Fe-group emission in the blue, while the Ibn twin has too little
of it (D22SCoNi, D22SF4).

### U12g: 10 more iterations from U12nb (bbext=f, 2^21 packets, nes=12 final spectrum)

Median population change per iteration: 0.175, 0.088, 0.061, 0.091, 0.072, 0.064, 0.064, 0.051, 0.067.
The metric stops falling after iteration 3 and wanders between 0.05 and 0.09. That is the Monte Carlo noise
floor at 2^21 packets, not a slow drift. The spectrum confirms it: U12g and U12nb agree to within 0.09
in every line peak and 6% in every band.

| Peak / continuum | 4650 | C IV 5801 | C II 6580 | C II 7234 | O I 7774 | O I 8446 | C II 9234 |
|---|---|---|---|---|---|---|---|
| CMFGEN | 1.19 | 0.92 | 1.24 | 1.54 | 1.02 | 1.57 | 1.78 |
| U12nb | 1.58 | 1.08 | 1.08 | 1.46 | 1.11 | 1.20 | 1.25 |
| U12g | 1.61 | 1.08 | 1.09 | 1.37 | 1.08 | 1.22 | 1.25 |

U12g bands relative to CMFGEN, normalized at 5500–6500 Å (3500–4000 … 8500–9500 Å):
0.99 0.78 0.91 0.85 1.00 1.02 1.06 0.87. L(1000–2000)/L(5500–6500) = 0.009 (U12nb 0.010).

U12g is the reference state for this epoch. The remaining differences from CMFGEN are not convergence errors:
- the 4650 Fe-group blend is too strong;
- the red C II and O I 8446 lines are too weak;
- the 4000–4500 Å band is 20% low.

### U12F: all deposited power as fast electrons (in_nt_lumg = 1), 6 iterations from U12g

This tests whether the Ibn and Icn twins can use the same treatment: the Ibn twin needs all of the power as
fast electrons for its He I lines. The earlier D22U12 run (old code) put the power into fast electrons and
made strong C II recombination lines, 7231 Å at 6.9 times the continuum.

With the current code the fast electrons raise C III in the shell (cells 26–37) from about 1e-4 to about
5e-4, and lower T_e by 150–200 K. C II still makes up more than 99.8% of the carbon. The spectrum barely moves:

- line peaks: 4650 1.60, C IV 5801 1.09, C II 6580 1.12, C II 7234 1.34, O I 7774 1.08, O I 8446 1.26,
  C II 9234 1.25 (U12g: 1.61 1.08 1.09 1.37 1.08 1.22 1.25);
- bands: 0.98 0.78 0.91 0.85 1.00 1.03 1.06 0.88;
- total L 2.98e42 erg/s (U12g 3.05e42).

The convergence metric was still 0.26 after 5 iterations, but the spectrum has already settled. So the
strong recombination lines in D22U12 came from the old code, not from the fast electrons. With the current
code the Icn twin's spectrum does not depend on the split of the power, so the treatment can match the
Ibn twin's (in_nt_lumg = 1).

The weak red C II and O I 8446 lines are therefore not caused by the deposition.

### Which ions make the red features (FI-only masks on U12g, 8000–9500 Å, nes = 12)

Flux within ±40 Å, removing the lines (`in_fi_mask` mode 0, all cells):

| Feature | All elements | C | Mg | O |
|---|---|---|---|---|
| 9234 (9190–9280 Å) | −44% (peak 1.25 → 0.91) | 0.0% | −3% | −13% |
| 8446 (8410–8480 Å) | −24% (peak 1.22 → 1.20) | – | – | −10% |

In this model the "C II 9234" feature contains no carbon. It is an O I 9263 / Fe-group / Mg II blend on the
continuum. O I 8446 adds only 10% to its window. Neither recombination line forms, because the shell is at
7.7–8.4 kK with carbon more than 99.8% C II (no C III to recombine from), and because O I recombination from
O II is weak there. CMFGEN's he12p0 shows both lines (9234 at 1.78, 8446 at 1.57). So the remaining Icn
difference is the shell ionization or temperature: CMFGEN's shell must hold enough C III, which neither the
power split (U12F) nor convergence (U12g) supplies here. Dessart+22 does not publish the he12p0 ionization
structure, so it can't be checked directly. The direct test is a CMFGEN run of this twin.

### U12A: fixed atoms (atoms_co2, converter e4217dd), 8 iterations from U12g

The C III→C II recombination coefficient falls 2× (C II ⁴P recombination was 180× too fast). In the shell,
C III doubles, to 1.4–3.0e-4 in cells 29–37, and T_e falls by 40–300 K. Carbon is still more than 99.9% C II,
and the spectrum does not change:
- line peaks: 4650 1.60, C IV 5801 1.09, C II 6580 1.11, C II 7234 1.33, O I 7774 1.08, O I 8446 1.26,
  9234 1.25;
- bands: 0.97 0.77 0.90 0.84 1.00 1.01 1.05 0.88;
- L 2.96e42 erg/s.

Convergence metric: 0.34 → 0.08.

So the missing C III in the Icn shell is not the recombination bug. At 7.2–8.1 kK and n_e ~1e10 the shell
cannot hold C III with this radiation field. Whether CMFGEN's shell is hotter or more strongly irradiated is the
open question for the CMFGEN run of this twin (prepared on csm-ibn).

### CMFGEN at the SuperLite state (one fixed-T iteration, csm-ibn 8db31e3)

Setup: CMFGEN started from U12g's ionization, matched within 5% per stage in cells 29–37, T fixed at U12g's
T_e, with Na, Ti and Cr dropped. One iteration. CMFGEN depths 74/68/63/58/52 correspond to cells
29/31/33/35/37.

**EUV J.** 4π∫J dν agrees with U12g to within about 10% in every cell:

| Cell | CMFGEN 228–504 Å | U12g 228–504 Å | CMFGEN 504–912 Å | U12g 504–912 Å |
|---|---|---|---|---|
| 29 | 17 | 17.3 | 1.8e5 | 1.89e5 |
| 31 | 46 | 43.9 | 6.3e5 | 5.88e5 |
| 33 | 73 | 71.9 | 1.06e6 | 1.06e6 |
| 35 | 55 | 54.0 | 2.8e5 | 2.46e5 |
| 37 | 13 | 13.4 | 1.3e4 | 1.22e4 |

**C II ⇄ C III balance.** CMFGEN's net rate at SuperLite's populations is only 14–24% ionizing (cell 37:
34% recombining). Its α(C III→C II) is 3.7–3.9e-12 at 7.4–8.4 kK, consistent with atoms_co2. After the
iteration CMFGEN's C III is 1.15–1.5 times SuperLite's, so it does not hold several times more C III at this state.

**C II 9234.** The upper level is 5s ²S. Its departure coefficient and b(5s)/b(4p) agree within 10–15% in
cells 29–33 (cell 35: −40%).

**Oxygen.** CMFGEN recombines O II at SuperLite's state, and its O III is 0.1–0.25 of SuperLite's. O I agrees within 4%.

**Cooling.** At SuperLite's T and Fe-group II populations, CMFGEN cools 3–6 times faster than the heating
(Co II, Fe II, Ni II collisional cooling). With variable T it would cool the shell further.

At the same state, the EUV transport, the carbon ionization rates and the 9234 upper level agree with CMFGEN.
Remaining Icn differences against Dessart+22's he12p0 spectrum therefore come from the converged state
(T, n_e, structure), not from rate physics at this state. O II ionization is the exception: SuperLite's is
5–8× higher, which is still open. A variable-T CMFGEN continuation is running to find CMFGEN's own shell state.

### CMFGEN continuation (lambda iterations, T fixed) and emergent line ratios

The 5 further CMFGEN iterations were lambda iterations (DO_LAM_IT), so T stayed fixed. Their trace-ion
populations still changed by 1e3–1e9 % per iteration and are not used. CMFGEN's own shell T_e needs full
linearization: with this model's 5,405 levels the BA matrix needs about 19 GB, more than the 16 GB available.
So CMFGEN's converged shell state is not determined here.

Emergent peak over the local continuum (peak within ±60 Å over the median at 80–200 Å, unsmoothed):

| Line | CMFGEN, first iteration at the SuperLite state | U12g | U12A |
|---|---|---|---|
| C II 7234 | 2.49 | 1.92 | 1.80 |
| O I 8446 | 1.53 | 1.28 | 1.35 |
| C II 9234 | 1.34 | 1.25 | 1.26 |

CMFGEN's model spans only 1900–2250 km/s with a diffusion inner boundary, so its continuum lies lower and its
peak ratios higher. The ratios have the same sign and order, and C II 9234 tracks C III, as a recombination line should.

### Early-epoch analog E06: radii × 0.6, L = 6.31e42 erg/s (× 2.5), atoms_co2

Same mass and velocities as U12A, densities × 4.6. Run as E06 (10 iterations), then E06b and E06c (continuations
after a container restart and a full disk). In the line-forming region (cells 29–37, the 9 cells with 90% of
the emission) the convergence metric reaches 0.030.

The outer CSM (cells 52–80, ρ ~ 1e-19 g/cm³) runs away thermally to 13–110 kK. Every element there sits in
the top stage of the atom set: He III, C V, O VI, Ne V, Fe VII. With no bound electrons left to collide with, the
gas has no line cooling, so T rises without limit and the CSM turns transparent. 3.2e42 of the 6.27e42 erg/s
then escapes below 912 Å, against 0 in U12A. The final spectrum (1000–25000 Å) carries only 2.42e42.

The shell itself barely changes: T_e is within 40 K of U12A's in cells 29–37. The optical lines weaken against the
brighter continuum (4650 1.26, C II 7234 1.06, O I 8446 1.06, 9234 1.24) and B/R(4000–5000/6000–7000)
falls from 1.63 to 1.34.

The runaway is a limit of the atom set, not physics. E06x repeats the epoch from a cold start with
C V, N V, O VI, Ne V–VI, Mg V, Si V, S V and Fe VII–VIII added.

**Correction: the runaway was a setup error, not the atom set.** In lumg mode `sourceenergy.f90` injects
`in_L_bol − lum(outer cell)` into the outermost cell; it does not rescale the lum column. E06 raised `in_L_bol`
to 6.314e42 but kept U12A's lum column (outer value 2.526e42), so 3.79e42 erg/s, 60% of L, went into cell 80
(`output.src_luminos`). That cell's heating drove the 0.1–2 MK outer CSM and the X-rays. Diagnosis on the way:
E06x (extended ions) still ran away; E06h (T held at 10 kK in cells 52–80) still sent 11.6% of L out below 100 Å,
and so did E06k (the same, cold start: 11.5%), while the gas's own 10–100 Å emissivity was zero (SL_OPACDUMP,
E06m). `sourceenergy.f90` now warns when more than 1% of `in_L_bol` lands in the outermost cell.

E06p: the lum column × 2.5 (outer value = `in_L_bol`), no T hold, cold start, 14 iterations. Nothing escapes
below 912 Å, MC L 6.16e42 (final spectrum 5.65e42), T 8–15 kK in the shell and ~6 kK in the outer CSM.
Against the early spectra (obs/model, normalized at 5300–5900 Å; bands 3700–4500, 4500–5300, 6200–7000,
7000–8000, 8000–9000 Å):

| | E06p | CMFGEN he12p0 | U12g |
|---|---|---|---|
| SN 2019hgp +4 d | 1.44 1.15 0.78 0.62 0.53 | 1.65 1.02 1.02 0.63 0.48 | 1.97 1.11 0.80 0.65 0.45 |
| SN 2019hgp +9 d | 1.26 1.06 0.87 0.85 0.72 | 1.42 0.93 1.13 0.86 0.51 | 1.73 1.05 0.91 0.85 0.57 |
| SN 2021csp +5 d | 1.36 1.06 0.68 0.56 0.54 | 1.61 0.96 0.85 0.58 0.50 | 1.84 1.07 0.72 0.57 0.49 |
| SN 2021csp +14 d | 1.13 1.10 0.97 0.96 1.06 | 1.32 0.96 1.26 0.95 1.00 | 1.55 1.10 1.03 0.98 0.98 |

E06p is the closest of the three at +4 to +14 d. It is still too red at +4–5 d (blue band ×1.4 short, near-IR ×1.8 bright).

### E06q: E06p with the lum column and in_L_bol ×1.6 (1.01e43 erg/s)

obs/model, normalized at 5300–5900 Å (bands 3700–4500 / 4500–5300 / 6200–7000 / 7000–8000 / 8000–9000 Å):

| epoch | E06q | E06p | CMFGEN he12p0 |
|---|---|---|---|
| 2019hgp +4 d | 1.20 / 1.02 / 0.76 / 0.64 / 0.55 | 1.44 / 1.15 / 0.78 / 0.62 / 0.53 | 1.65 / 1.02 / 1.02 / 0.63 / 0.48 |
| 2021csp +5 d | 1.17 / 0.99 / 0.66 / 0.58 / 0.55 | 1.36 / 1.06 / 0.68 / 0.56 / 0.54 | 1.61 / 0.96 / 0.85 / 0.58 / 0.50 |
| 2019hgp +9 d | 1.04 / 0.96 / 0.83 / 0.89 / 0.73 | 1.26 / 1.06 / 0.87 / 0.85 / 0.72 | 1.42 / 0.93 / 1.13 / 0.86 / 0.51 |
| 2021csp +14 d | 0.94 / 1.01 / 0.93 / 0.99 / 1.08 | 1.13 / 1.10 / 0.97 / 0.96 / 1.06 | 1.32 / 0.96 / 1.26 / 0.95 / 1.00 |

E06q is the +9 to +14 d analog: every band is within 27% of both SN 2019hgp and SN 2021csp, closer than CMFGEN's he12p0.
At +4–5 d the model is still too red: it is about 1.8× too bright at 8000–9000 Å.
NLTE is not converged to tolerance: the median undamped change is still 0.19–0.26 after 14 iterations.
E06r (E06q with radii ×0.8) is the candidate for +4 d.

### U12T: the shell's temperature was pinned (te_balance fix, csm-icn de518d2)

CMFGEN at the U12g state (cur_cmf_18jun25, CMFS3 grid with D22U12N's composition, density and n_e,
departure coefficients from U12g matched to SuperLite's ionization within ~3 % per stage by four
`dc_fix_ionization.py` passes, one fixed-T lambda iteration, GENCOOL) and SuperLite's `te_terms` at
the same populations agree on the collisional cooling. Net bound-bound cooling, erg/s/cm³, SuperLite /
CMFGEN:

| cell (depth) | T_e | Fe | Co | Ni | total | heating (SuperLite) |
|---|---|---|---|---|---|---|
| 29 (74) | 7.4 kK | 6.8e-5 / 5.8e-5 | 6.9e-5 / 6.3e-5 | 7.0e-6 / 6.1e-6 | 1.5e-4 / 1.3e-4 | 2.0e-5 |
| 33 (63) | 8.4 kK | 3.0e-4 / 2.6e-4 | 3.3e-4 / 3.2e-4 | 5.7e-5 / 5.1e-5 | 7.1e-4 / 6.7e-4 | 1.4e-4 |
| 35 (58) | 7.9 kK | 2.1e-4 / 2.1e-4 | 2.2e-4 / 2.5e-4 | 3.1e-5 / 3.2e-5 | 4.9e-4 / 5.1e-4 | 1.1e-4 |

(cell 33 also O 5.0e-6 / 6.5e-6, Mg 8.2e-6 / 8.0e-6, Si 6.2e-6 / 9.7e-6, S 2.2e-6 / 2.1e-6, Ca 2.8e-6 /
2.6e-6, C 2.5e-6 / 8.0e-6.) Both codes therefore cool the U12g shell about five times faster than it
is heated: U12g was not in thermal balance. (CMFGEN: SCRTEMP, POINT1 and POINT2 of an earlier run make
it restart from them; delete them before each NUM_ITS = 0 pass, or the passes compound silently.)

The cause was the root search of the thermal balance. After its first evaluation `te_balance`
re-solved only the elements whose terms were at least 1 % of the cell's, counting each element's NET
collisional term. Sulfur, in collisional balance at the old T (net small, gross large), was held at
its old populations (`SL_TESCAN`: "16 F"); off the old T those populations gave a collisional term of
−1.3e-2 erg/s/cm³ at 6.2 kK, 100 times everything else, and in cell 33 the net collisional term went
from +7.1e-4 at T_old to −1.2e-4 at 1.5 % lower T. The root stayed within ~1 % of the old temperature
whatever the heating (U12g's last T change factor: 0.996–1.012). Now an element is held only if its
terms, with its gross collisional exchange, are below 1 % of the non-collisional terms (LTE opacity,
photoionization, recombination, Compton, external heating).

U12T: 6 iterations from U12g with the fix (2^21 packets, atoms_co, J rebuilt by 2 iterations of the old
code first). f(T) is smooth and monotonic; cell 33's root is 7.16 kK at the first T update and
7.07–7.11 kK after, T approaching it by half the gap per iteration. Shell T_e (cells 29/31/33/35/37):
6428/6797/7059/6840/6348 K against 7393/8009/8369/7844/6583 K. Cell 33: Fe III 0.59 → 0.23, Co III
0.43 → 0.11, Mg III 0.80 → 0.28, O I 0.009 → 0.029; C stays > 99.9 % C II (C III −15 %), O III −15 %.
Emission-region convergence median 0.18.

Final spectra (nes = 12, `Tools/icn_lines.py`: R = 300, peak within ±40 Å over the 10 % quantile within
±250 Å, the same measure for all):

| | 4650 | C III 5696 | C IV 5801 | C II 6580 | C II 7234 | O I 7774 | O I 8446 | 9234 |
|---|---|---|---|---|---|---|---|---|
| CMFGEN he12p0 | 1.25 | 1.32 | 1.13 | 2.22 | 2.98 | 2.00 | 1.80 | 2.68 |
| U12g (T pinned) | 1.97 | 1.18 | 1.19 | 1.69 | 1.72 | 1.48 | 1.36 | 1.27 |
| U12T | 1.69 | 1.18 | 1.24 | 1.72 | 1.57 | 1.64 | 1.40 | 1.46 |

Bands over 5500–6500 Å relative to CMFGEN (3500–4000 … 8500–9500 Å): U12g 0.86 0.69 0.82 0.80 1.00 1.06
1.10 0.92; U12T 0.95 0.79 0.86 0.85 1.00 1.01 1.10 0.97: every band closer or unchanged. The Monte Carlo
L is unchanged (2.50e42 erg/s; 3400–9800 Å −2 %, 9800–25000 Å +9 %); the formal integral's excess
over the Monte Carlo at 3400–9800 Å falls from +31 % to +17 %. The too-hot shell over-ionized the Fe
group (the 4650 blend) and suppressed O I. C II 7234 (weaker now) and the O II → O III ionization
(below) remain.

### O II → O III: the fast electrons, not the radiation field

The earlier finding "SuperLite ionizes O II 5–8 times faster than CMFGEN" compared different physics.
SuperLite's rates at the U12g state (`SL_RATEDUMP`, cell 33, per oxygen particle): O II → O III by photons
below 504 Å 1.52e-6 /s, by fast electrons (`in_nt_lumg` = 0.2081, the decay share) 4.84e-6 /s, other
processes < 1e-11; recombination 5.34e-6 /s. Cells 29 and 35: fast electrons 82 % and 80 % of the
ionization. Per volume in cell 33 (n_O = 7.55e9 cm⁻³) against CMFGEN at the same state (O2PRRR,
depth 63), which ran without non-thermal electrons (`TRT_NON_TE = F`): photoionization 1.15e4 /
7.5e3 cm⁻³ s⁻¹, recombination 4.0e4 / 4.9e4 cm⁻³ s⁻¹. The radiation field agrees: weighted with the
O II cross-section shapes, SuperLite's group J and CMFGEN's J at cell 33 give the same photoionization
from 4S (0.98), 2D (0.94) and 2P (0.89). SuperLite's J is 4–115 times CMFGEN's only in narrow windows
(231, 244–250 and 250.5–262.5 Å) where CMFGEN has strong absorption that SuperLite's groups lack; they
carry < 1 % of the O II photoionization. The fast electrons take about 6 % of the ionizations their
power can make (0.21 of the deposition, W ≈ 40 eV), a plausible share for the dominant O II. The O III
excess is therefore the non-thermal ionization, which Dessart+22's he12p0 also has from the decays; a
CMFGEN run at the state with `TRT_NON_TE = T` would test the rate itself.

### U12T14: 8 more iterations (14 with the fix), the Icn reference state

Emission-region convergence median 0.089 (U12T: 0.18). Shell T_e (cells 29/31/33/35/37):
6305/6644/6896/6736/6305 K. Cell 33: C II 0.999, C III 1.2e-4; O I 0.078, O II 0.92, O III 1.6e-4;
Fe II 0.91, Fe III 0.09. L_out/L_bol 0.990.

| peak / continuum (R = 300) | 4650 | C III 5696 | C IV 5801 | C II 6580 | C II 7234 | O I 7774 | O I 8446 | 9234 |
|---|---|---|---|---|---|---|---|---|
| CMFGEN he12p0 | 1.25 | 1.32 | 1.13 | 2.22 | 2.98 | 2.00 | 1.80 | 2.68 |
| U12g | 1.97 | 1.18 | 1.19 | 1.69 | 1.72 | 1.48 | 1.36 | 1.27 |
| U12T14 | 1.67 | 1.19 | 1.25 | 1.78 | 1.57 | 1.68 | 1.50 | 1.64 |

Bands over 5500–6500 Å relative to CMFGEN (3500–4000 … 8500–9500 Å): 0.96 0.81 0.87 0.87 1.00 1.00 1.07
0.98 (U12g 0.86 0.69 0.82 0.80 1.00 1.06 1.10 0.92). Against the spectra of `Tools/obs/icn_obs.py`
(obs/model at 5300–5900 Å; 3700–4500 / 4500–5300 / 6200–7000 / 7000–8000 / 8000–9000 Å), U12T14 (U12g):
SN 2019hgp +22 d 1.08 / 0.88 / 1.21 / 1.28 / 1.41 (1.29 / 1.00 / 1.05 / 1.32 / 1.45); SN 2021csp +14 d
1.44 / 1.02 / 1.09 / 0.95 / 0.93 (1.73 / 1.16 / 0.94 / 0.96 / 0.90); +4–9 d still 1.6–1.8 too faint in
the blue (the early-epoch series). The remaining Icn gaps: C II 7234 and 6580, the 9234 feature, and the
4650 Fe-group blend still 1.34 times CMFGEN's.

### C II 7234/6580 and the 9234 feature at the U12T14 state (CMFGEN at the state, csm-icn)

CMFGEN at U12T14 (the same procedure as for U12g: four ionization-matching passes, every stage within
1 %; one fixed-T lambda iteration):
- C II level populations: CMFGEN's departure coefficients after its iteration are a uniform ~2 times
  SuperLite's for every C II level (ground, 3s, 3p, 3d, 4p) in the line-forming cells: CMFGEN
  recombines C III further at this state. The ratios that set the line source functions agree: 3d/3p
  (7234) 1.71 / 1.67, 3p/3s (6580) 0.28 / 0.31. So the C II atom, rates and source functions are not
  the 7234 gap.
- Thermal balance: at SuperLite's T CMFGEN's heating exceeds its cooling by 9–32 % (depths 58–75;
  collisional cooling 0.72–1.0 of SuperLite's), so CMFGEN's root would lie a few hundred K higher. With
  U12g it cooled five times faster than the heating: the te_balance fix brought the two codes together.
- Where 7234 forms (`Tools/nltex_line_cells.py`): optically thin (Sobolev τ ≈ 0.02), cells 29–38, the
  3d population fed by C III recombination and collisions; the cooler shell lowered its escaping
  emission from 8.7e38 (U12g) to 3.7e38 erg/s. Dessart+22's C II lines are all stronger (7234 2.98,
  6580 2.22 against 1.57, 1.78), and CMFGEN at this state would make them weaker still (less C III).
  Their he12p0 must hold more C III in the shell: a different converged state (EUV field, deposition),
  not C II physics. The deposition profile of the twin against Dessart+22's is the next thing to check.
- 9234: in U12T14 the feature is O I 9261–9263 and 9203 Å (1.4e41 erg/s) with Mg II 9213–9244 Å
  (2.3e40); C II 9234 carries 4e36. Its gap (1.64 vs 2.68) goes with the other O I lines (7774 1.68 vs
  2.00, 8446 1.50 vs 1.80).
- The +22 d near-IR excess of the observations (8000–9000 Å obs/model 1.41 for U12T14, 1.54 for
  CMFGEN he12p0): both models miss it alike, so it is the late-epoch model, not the physics.

### The 4650 blend, and all deposited power as fast electrons (U12T14 + `in_nt_lumg = 1`)

- 4650 at U12T14 (`Tools/nltex_line_cells.py`): Co II (1.3e41 erg/s) and Fe II (9.7e40 erg/s) carry
  the blend; C III 4647–4651 contributes nothing at this state. CMFGEN at the same state offsets the
  departure coefficients uniformly (Co II −0.21 dex, Fe II −0.31 dex, spread across levels ~0.05 dex),
  so the line source functions agree and the stronger SuperLite blend is not a level-population error.
  Like the C II lines, it points to a less ionized shell than Dessart+22's (more Fe III, Co III and
  C III would weaken the Fe II/Co II blend and strengthen C II).
- Test of the deposition split: U12T14 continued for 6 iterations with all the deposited shock power as
  fast electrons (`in_nt_lumg = 1`), FI at 3400–9800 Å. In the shell (cells 25–41) C III rises about
  five-fold (0.6–1.2e-4 → 2.7–5.7e-4 of carbon, which stays > 99 % C II), C IV from ~1e-9 to
  ~3e-8, O I +0–40 % (O is 10–60 % O I, the rest O II), Fe III (1–10 %) and Co III (0.2–4 %) unchanged
  within ±50 %, T_e 55–80 K lower. The spectrum hardly moves (peak/continuum, R = 300):

  |            | 4650 | C III 5696 | C IV 5801 | C II 6580 | C II 7234 | O I 7774 | O I 8446 | 9234 |
  |------------|------|------------|-----------|-----------|-----------|----------|----------|------|
  | CMFGEN     | 1.25 | 1.32 | 1.13 | 2.22 | 2.98 | 2.00 | 1.80 | 2.68 |
  | U12T14     | 1.67 | 1.19 | 1.25 | 1.78 | 1.57 | 1.68 | 1.50 | 1.64 |
  | all fast e | 1.64 | 1.16 | 1.22 | 1.82 | 1.50 | 1.69 | 1.55 | 1.72 |

  Bands relative to CMFGEN change by ≤0.02. So the heat/fast-electron split of the deposited power is
  not the lever: fast electrons in this dense shell cannot lift C III to the level the C II
  recombination lines need, nor ionize Fe II/Co II. The remaining candidates are the deposition
  profile (where and how much power reaches the shell in the twin against Dessart+22) and the shell
  density.

### What feeds C II 7234, and a refuted temperature argument (U12T14 state)

- Flows into C II 3d (upper level of 7231/7236; `SL_LINEDUMP=33,6,38,40`, which with dc8b2b6 also writes
  the flow per source state) in cell 33 (T_e 6.89 kK, n_e 1.07e10), per C atom: 74 % from the C II
  ground state, 12 % cascades (4f, 4p, 5f), 8 % absorption in 7234 itself, 6 % recombination from C III;
  electron collisions < 0.1 %. 92 % of the outflow is 7234. The dump of the ground → 3d lines
  (`SL_LINEDUMP=33,6,32,40`) splits the 74 %: 88 % of it is non-thermal excitation by the fast electrons
  of the decay share (the Spencer-Fano rate of the ground → 3d transition, 17 % of all non-thermal
  rates out of the C II ground state); the 687 Å radiative term is a small net absorption. With all
  power as fast electrons the 7234 emission rises 4.1× (3.65e38 → 1.5e39 erg/s). (The Spencer-Fano
  solution, `in_nt_sf`, spreads the excitation over all transitions by their cross-sections, as
  CMFGEN; only the older non-SF branch for H I and He I puts it into one state, and no run here uses
  that branch with fast-electron power.)
- J at 687 Å in the shell happens to have T_rad = T_e within 1–3 % (cells 27–45). Read as 687 Å pumping, that suggested a
  Boltzmann-like dependence of 3d on T_e (E/k = 2.09e5 K, a factor 2 per 160 K). **The test refutes
  it.** With T_e held 300 K higher in every cell (`SL_TEHOLD=1,80,0`, a310616; 4 iterations from U12T14):
  - ion fractions of C, O, Fe and Co are unchanged within ~10 % (the ionization is set by the radiation);
  - J(687 Å) rises by only 26 % (a recombination continuum of O I/C I, not B(T_e));
  - the escaping 7234 emission changes by +1 % (3.65e38 → 3.69e38 erg/s).

  Peaks (CMFGEN / U12T14 / +300 K): 4650 1.25/1.67/1.73, C III 5696 1.32/1.19/1.18, C IV 5801
  1.13/1.25/1.24, C II 6580 2.22/1.78/1.77, C II 7234 2.98/1.57/1.67, O I 7774 2.00/1.68/1.62, O I 8446
  1.80/1.50/1.54, 9234 2.68/1.64/1.51; bands 0.95 0.79 0.87 0.84 1.00 0.99 1.04 0.92.
  So at fixed ionization the C II and O I lines are not T-sensitive. A few hundred K in the shell is not
  the lever, even though CMFGEN at the U12T14 state would put the root a few hundred K higher.
- Dessart+22 (arXiv:2111.13360, Sect. 4.1/4.3): the same Gaussian shell (2000 km/s, σ = 70 km/s,
  5.32 M⊙ at 3e15 cm, 2e42 erg/s); no clumping; no CSM; the power profile width and the heat/fast-electron
  split are not given; the composition is the stratified he12p0 ejecta mixed by a 0.06 M_ej boxcar (four
  passes), where the twin is uniform; the CDS is "hot (∼10000 K)" where the power is deposited.
- Masked formal integrals of U12T14 (6300–7600 Å, nes = 12, `in_fi_mask`). The 7234 and 6580 columns of
  the tables above are **not** C II in SuperLite's spectrum:
  - 7234: removing the C lines in 7150–7300 Å leaves the peak at 1.57 (C II adds ≤ 2 % at 7190–7210 Å);
    removing all lines there (130 Fe, 34 Co, 31 Cr, 18 Ti, ...) raises it to 1.84 (they absorb). The
    peak in the ±40 Å window of `icn_lines.py` is the rising flank of the 7287 Å feature.
  - 6580: removing the C lines in 6520–6640 Å changes the peak 1.78 → 1.77; removing all lines (107 Fe,
    26 Cr, 22 Ti, 19 Co, 15 Ni, ...) lowers it to 1.29. So the feature is an Fe-group blend.

  C II 6580/7234 are thus about two orders of magnitude weaker in the twin than in CMFGEN's he12p0, where
  they dominate. CMFGEN at the U12T14 state gives C II populations only 2× higher. So the gap is the
  state, i.e. the model structure, not the C II physics.
- `Tools/icn_lines.py` now measures each line within its own velocity extent (components ± 2150 km/s)
  and also gives the equivalent width there; `--mask` gives a species' own EW from a masked spectrum.
  Corrected table (EW [Å], emission > 0; CMFGEN / U12T14 / all fast e / +300 K):
  4650 7.9/35.3/34.2/38.4, C III 5696 14.9/7.9/5.0/9.0, C IV 5801 3.9/9.7/7.8/8.7, "C II 6580"
  82/52/55/51, "C II 7234" 166/32/29/35, O I 7774 86/62/63/60, O I 8446 87/43/46/43, 9234
  195/61/68/49. Own EW of C II in U12T14 (C lines masked): 0.8 Å at 6580 and 0.8 Å at 7234. The
  peaks within the own extent (CMFGEN / U12T14): 1.25/1.67, 1.33/1.20, 1.13/1.25, 2.25/1.81,
  3.03/1.72, 2.46/1.68, 1.82/1.53, 2.71/1.64; the 7234 extent (7180–7288 Å) still reaches the
  7287 Å feature, so its peak stays blended.

## E06t: the early-epoch analog with the te_balance fix

E06q (lum x1.6, L 1.01e43) rerun on the fixed binary (8c0a8f3), 8
iterations warm-started from E06q's state; emission-weighted NLTE change
0.40 at the end (the shell T moved, still settling).  obs/model, normalized
at 5300-5900 A (3700-4500 / 4500-5300 / 6200-7000 / 7000-8000 / 8000-9000):

| epoch | E06q (pinned T) | E06t (fixed) | CMFGEN he12p0 |
|---|---|---|---|
| 2019hgp +4 d  | 1.20 1.02 0.76 0.64 0.55 | 1.15 1.01 0.78 0.65 0.54 | 1.65 1.02 1.02 0.63 0.48 |
| 2021csp +5 d  | 1.17 0.99 0.66 0.58 0.55 | 1.16 0.97 0.67 0.59 0.54 | 1.61 0.96 0.85 0.58 0.50 |
| 2019hgp +9 d  | 1.04 0.96 0.83 0.89 0.73 | 1.01 0.96 0.86 0.88 0.71 | 1.42 0.93 1.13 0.86 0.51 |
| 2021csp +14 d | 0.94 1.01 0.93 0.99 1.08 | 0.90 1.00 0.96 0.98 1.06 | 1.32 0.96 1.26 0.95 1.00 |

The fix changes the early epoch by at most 0.05 in any band, toward the
data except 3700-4500 at +14 d.  E06t is the +9/+14 d analog, within 15 %
of 2021csp +14 d in every band.  At +4-5 d the model is too bright beyond
7000 A by a factor 1.7-1.9; CMFGEN's he12p0 misses there alike (0.48-0.63),
so the earliest spectra need a hotter or denser configuration than either
code's models, not other physics.

E06u continues E06t for 6 iterations: every band moves by at most 0.07
(2021csp +14 d: 0.95 1.03 0.97 0.97 1.03; 2019hgp +9 d: 1.06 0.99 0.86 0.87
0.69), so the spectrum is converged at band level, while the emission-weighted
NLTE change stays at 0.49 (trace ions).  E07 puts the early epoch on the stratified structure (D22U12S with
r x 0.6 and L 1.01e43, atoms_co2, cold start, 12 iterations):

| epoch | E06u | E07 |
|---|---|---|
| 2019hgp +4 d  | 1.22 1.06 0.78 0.64 0.53 | 1.17 1.07 0.71 0.65 0.63 |
| 2021csp +5 d  | 1.20 1.00 0.68 0.58 0.52 | 1.16 1.01 0.62 0.57 0.61 |
| 2019hgp +9 d  | 1.06 0.99 0.86 0.87 0.69 | 1.02 1.00 0.78 0.85 0.81 |
| 2021csp +14 d | 0.95 1.03 0.97 0.97 1.03 | 0.94 1.02 0.87 0.92 1.22 |

Stratification fixes 8000-9000 at +4-9 d (O I 8446 and the Ca II
triplet come out stronger, 0.52-0.69 -> 0.61-0.81) but brightens
6200-7000 by about 0.07, so the stratified model does not beat the
uniform one overall: 3700-5300 and 7000-8000 change by at most 0.05.  Its
NLTE change is still 0.60 (median) after 12 iterations.

E07b continues E07 for 6 iterations (NLTE median 0.39):
2019hgp +4 d 1.18 1.02 0.69 0.61 0.55; 2021csp +5 d 1.16 0.97 0.60 0.54
0.55; 2019hgp +9 d 1.02 0.96 0.76 0.80 0.68; 2021csp +14 d 0.93 0.99 0.86
0.86 1.08.  The 8000-9000 gain was transient (back to E06u's 0.52-0.69
within 0.03) and 6200-7000 stays 0.08-0.11 brighter than E06u, so the
stratified structure is closed as a no-gain result at the early epoch.
E06u remains the +9/+14 d analog; neither structure reaches the +4-5 d red
continuum.

E08 is E06u with L doubled (lum column and in_L_bol 2.02e43, T ~1.19x),
warm from E06u, 6 iterations.  Provisional: the NLTE change is 0.90 (median).

| epoch | E06u | E08 (L x2) | CMFGEN he12p0 |
|---|---|---|---|
| 2019hgp +4 d  | 1.22 1.06 0.78 0.64 0.53 | 1.12 1.04 0.86 0.75 0.63 | 1.65 1.02 1.02 0.63 0.48 |
| 2021csp +5 d  | 1.20 1.00 0.68 0.58 0.52 | 1.10 1.00 0.74 0.66 0.62 | 1.61 0.96 0.85 0.58 0.50 |
| 2019hgp +9 d  | 1.06 0.99 0.86 0.87 0.69 | 0.98 0.98 0.92 1.01 0.81 | 1.42 0.93 1.13 0.86 0.51 |
| 2021csp +14 d | 0.95 1.03 0.97 0.97 1.03 | 0.86 1.01 1.08 1.08 1.25 | 1.32 0.96 1.26 0.95 1.00 |

Doubling L moves every early-epoch band toward the data.  At +9 d E08 is within
0.02 in four of five bands and 0.81 at 8000-9000 Å.  At +14 d it is worse than
E06u.  So the Icn sequence reads as a declining luminosity: E08 for +4-9 d and
E06u for +14 d, as expected for fading interaction power.  E08b (6 more
iterations) tests whether this holds once converged.

## E06f: the Icn regression record (in_nltex_tecdest)

E06f has E06u's structure (radii x0.6, lum column x4, in_L_bol 1.01024e43), `in_nltex_fij = 0`,
atoms_co2, warm from E06r.  With `in_nltex_tecdest` (now the default) it was iterated 10 more times from its c2
state, until the T_e step was <= 0.25 % per iteration in cells 34-41; the shell is 5-11 % hotter than
without the option.  Its FI-only spectrum (12 scattering passes) replaces E06u as the record
`icn_E06f` (Tools/regress/README.md).  Against the data it is no closer than before: 3700-4500 Å is 1.59
(2019hgp +9 d 2.02, 2021csp +14 d 1.80) and C II 6580 is 64 Å (observed 1.0 and 6.5).  E06u's
C II 1.5 Å belonged to a non-converged state with an unverified FI recipe.

