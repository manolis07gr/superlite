# D22SCoNi: the stratified Ibn twin with Ni, Ti and Cr

D22SCo (Fe group split 55 % Fe / 45 % Co) with the metals the twin had left
out: Ni at 11.2 % of the Fe group above the outer-shell value (the 56Ni-rich
Fe/He shell, the ratio of the uniform twin's published composition) and 5.7 %
(solar Ni/Fe) of the outer-shell value, taken from Fe; Ti 2.4e-5 and Cr 1.1e-4
everywhere (as the uniform twin), taken from He. Ti II-III, Cr II-III and
Ni II-IV NLTE atoms.

Run here from the converged no-Ni state (output.nltex_state of SCo2 with the
new elements added by Tools/nltex_state_add_element.py), 10 iterations, 2^18
packets. Formal solution (single shot) over CMFGEN's pwr2e42_he4p0_CDS_3e15:

| band (A)     | no Ni | with Ni |
|--------------|-------|---------|
| 1000-1500    | 6.07  | 3.86    |
| 1500-2000    | 2.60  | 2.30    |
| 2000-2700    | 1.63  | 1.46    |
| 2700-2900    | 1.71  | 1.33    |
| 2900-4000    | 0.89  | 0.92    |
| 4000-5500    | 0.84  | 0.87    |
| 5500-7000    | 1.00  | 1.01    |
| 7000-8000    | 0.96  | 0.99    |
| 8000-9500    | 0.80  | 0.82    |
| 9500-12000   | 1.10  | 1.07    |
| 12000-25000  | 1.07  | 1.04    |
| total        | 1.01  | 1.00    |

A test with the Co confined to the Fe/He shell and the outer shell all Fe (no Ni)
made the UV brighter (Monte Carlo 1500 A: 2.1 -> 2.4 of CMFGEN): the Co II/III
lines of the outer shell absorb more in the UV than Fe III there.

## Shell physics and convergence study (branch csm-ibn)

All runs from this directory's warm start, 80 cells; spectra are Monte Carlo (last iteration),
SuperLite / CMFGEN (`Tools/ibn/bands_vs_cmfgen.py`); the MC UV bands track the formal solution
(iteration 6: 1000-1500 4.09, 1500-2000 2.07, 2000-2700 1.48, 2700-2900 1.32 against the formal
solution's 3.86, 2.30, 1.46, 1.33).

**Deposition.** The vector paths of Dessart et al. (2022) Fig. 7 give CMFGEN's deposition per unit
volume as exp(-((v - 2000)/50)^2) down to -7 dex at 2200 km/s: the twin's Gaussian (DVLOC 50 km/s).
The twin's extra 2.96e41 erg/s of 56Co decay goes to the Fe-rich inner cells 17-31 (2.7e41) and only
6e39 to the He-rich layer. The deposition is not the difference.

**Where Fe is ionized.** The warm start has the He-rich layer (cells 38-46) at 6.9-8.5 kK, not 10-12 kK,
yet with Fe 94-96 % Fe III and Ca 100 % Ca III. The per-process rates (`SL_RATEDUMP`): Fe II (and Co II,
Ni II) is photoionized by 504-912 A photons, 96 % in the core (cell 34, 12.2 kK), 91-92 % in the He layer
(cells 40, 44), 72 % in the O-rich inner cell 27; fast electrons and electron impact are negligible.
(The dump gives flows per particle of the element, population times rate: in equilibrium they equal the
recombination flow, so they show the shares of the channels, not the size of J.)
That band's J is the O I recombination continuum at 860-910 A (He I 584 is 4 % of it in cell 40).
In the core J(860-910)/B(T) = 0.07 at 12.2 kK (the bound-free depth per cell is about 2.5 at 905 A and 1
at 1000 A: C I, O I, Si II, Mg II; `Tools/ibn/bf_budget.py`). O, about 500
times Fe by number there, recombines into O I a few 1e-3 times per s per O atom; a small share of those
photons keeps Fe, Co and Ni doubly ionized. Fe III -> Fe II recombination of the model atom (Milne over
CMFGEN's OP cross-sections, `Tools/ibn/atom_alpha_total.py`) is 1.1e-12 cm^3/s at 5-20 kK, the
radiative-rate literature value; charge exchange with O I cannot compete (O I < 1e-3 of O in the core).

**Tests (ruled out):**

| test | result |
|---|---|
| B: Fe, Co, Ni in cells 32-50 forced to II (3 % seed), T as is | iteration-1 spectrum with those populations: 1000-1500 4.09 -> 1.55, 1500-2000 2.07 -> 1.26, 2000-2700 1.48 -> 0.93, 4000-5500 0.81 -> 0.91 (the Fe-group ionization is the UV lever); one solve returns Fe to 93-99 % Fe III in the core, 78-94 % in the He layer |
| B2: as B and the core (cells 32-37) at 9000 K, T free | the thermal balance of cell 34 has its root at 10.6 kK, set by the collisional coupling of the gas to the trapped line radiation (collisional term ~10 times the deposited heat on either side of the root); Fe 99 % Fe III at 9.5-9.9 kK. No cool Fe II branch |
| E: rate J at 504-912 A x 0.1 (`SL_JSCALE`), one damped solve | core Fe 99 % Fe III; He layer Fe II 4 -> 4-26 % |
| E2: rate J at 504-1700 A x 0.25, one damped solve | core Fe 99.5 % Fe III; He layer Fe II 3-18 % |
| T1: rate J at 504-1700 A x 0.01, one damped solve (2^15 packets) | core 87-99 % Fe III; He layer 42-94 % Fe III: Fe II is then ionized through < 504 A and > 1600 A (its 3-6 eV levels) |

Saha at the cells' T_e and n_e gives Fe III/Fe II ~ 1e5 at 12 kK, ~ 3e3 at 10 kK and ~ 3 at 7 kK
(n_e 2e9): the Fe III of the core and of the He layer is about what their temperatures allow, and Fe II
needs T_e below ~ 6.5 kK, as in the inner O-rich cells (50-90 % Fe II). Fe III in the core follows from
its T_e (about 12 kK); the Fe-group ionization is the UV lever, but the blue deficit may lie in where and
how the Fe II forest emits rather than in the ionization. Within SuperLite's physics the core temperature (thermostat of the
collisional coupling to trapped line radiation) would have to be lower, or the O I/O II balance
different, for the Fe II emission Dessart et al. find. Without CMFGEN's T and populations for this
model the two codes cannot yet be compared cell by cell (CMFS did not converge).

**Convergence.** `SL_RESIDDUMP` shows that the logged median "undamped change" is set by trace states at
1e-4 to 1e-3 of their element (Cr II/III, Ti, Ni high super-levels, Ca II in the He layer, the 1000 K
floor cells of the CSM). Over 6 iterations from the warm start (2^18 packets): logged 0.75, 0.47, 0.46,
0.48, 0.74; T_e changes 0.1-0.2 %, ion fractions above 1e-2 by a median 4-7 % (15-17 % in the last two
steps: a coherent slow drift to higher ionization, the MC 1000-1500 A ratio 2.5 -> 3.5 -> 4.1 at iterations
1/3/6). Four more iterations with 2^19 packets, `in_nltex_javg = 0.5`, `in_nltex_jbavg = 0.5` and
`in_nltex_fijnes = 1`: logged 0.42, 0.30, 0.43, 0.31; ion fractions 7-8 % per step; the spectrum is
stable: optical bands within 1 % and 1000-1500 A at 4.2-4.4 over the four iterations. `in_nltex_fijnes = 1`
saves two of the three EUV formal-solution passes (about 3.6 min per iteration; passes 2 and 3 changed J
by 5e-3 and 9e-5). The 2 % tolerance on states above 1e-4 is not reachable with Monte Carlo estimators of
this size; the spectra are converged to a few per cent.

**Ten more iterations (run L, from the state above).** 2^20 packets, `in_nltex_javg = in_nltex_jbavg = 0.7`,
`in_nltex_fijnes = 1`, `in_nltex_tolmin = 1d-2` (new: the state threshold of the convergence test;
default 1e-4 as before); about 9 minutes per iteration. The logged median undamped change over the states
above 1e-2 of their element: 0.106, 0.043, 0.042, 0.069, 0.075, 0.047, 0.035, 0.038, ... (2 % is not reached).
Ion fractions above 1e-2 move by a median 2-5 % per iteration with no sign alternation (2 of 2399
ions alternate): a slow, coherent relaxation (He-layer Si II 0.387 -> 0.344 over three iterations), not
Monte Carlo noise; the J averaging (weight 0.7: a memory of about three iterations) damps the noise but
also slows that relaxation. The damping weights are 0.7-0.9. Spectrum (Monte Carlo, SuperLite / CMFGEN):
the optical bands stay within 1 % over the eight iterations (4000-5500 A 0.804 -> 0.801, 5500-8000
0.953 -> 0.947); 1000-1500 A still rises about 1 % per iteration (4.27 -> 4.57), 1500-2000 A 2.03 -> 2.09.

**Fe II ionization audit** (`Tools/ibn/fe2_ionization_audit.py`, run C's J and populations). He layer
(cell 40, 7.5 kK): 75 % of the Fe II photoionization is from the a6D ground and a4F terms (edges
766-785 A); the ground is ionized by He I 584 A photons (58 % in its group, ~25 % more from them
redshifted into 586-594 A): the trapped He I resonance photons are destroyed by photoionizing the trace
metals. Core (cell 34, 12.2 kK): a broad 735-850 A field at about 3 % of B(T), peaking in the groups of
Ne I 736/744 A, ionizes a4F, a4P and a2G.

**Where the 1000-1500 A excess comes from.** SuperLite is 4-6 times CMFGEN over all of 1000-2000 A as a
pseudo-continuum (1000-1100 6.1, 1100-1200 6.4, 1200-1250 6.6, 1250-1300 4.0, 1300-1350 6.2, 1350-1400
3.8, 1400-1500 3.6; C II 1335 and Si III] 1892 on top; the absorption features line up with CMFGEN's).
The escaping light by last emitter (`output.emitchan`, run R): 912-1500 A (1.9e40 erg/s) Fe lines
29 %, Co 23 %, Cr 10 %, Si 8 %, C 8 %, Ni 8 %, Ti 6 %; 2000-3000 A Fe 1.1e41, Co 5.9e40, Cr 4.9e40,
Ni 1.9e40 erg/s: Fe-group line emission of the hot, doubly ionized core.

**Ti and Cr (test, not adopted).** Ti 2.4e-5 and Cr 1.1e-4 are the uniform twin's mass averages in
every cell, about 13 times the uniform twin's own Cr/Fe-group ratio in the solar-Fe He layer and core.
With Ti = 7.2e-4 and Cr = 3.4e-3 times the Fe group per cell (as D22STCN; the difference to He), five
iterations from R (`Runs` not changed): 1000-1500 A 4.77 -> 5.68, 2700-2900 1.33 -> 1.56, 4000-5500
0.801 -> 0.785; against SN 2011hw (3800-4500 A) 1.34 -> 1.33. The Cr of the hot layers blankets more UV
than it emits: less metal-line opacity means more UV. The UV excess is a deficit of line opacity in the
UV against CMFGEN, consistent with the doubly ionized Fe group of SuperLite's core.

**Ng acceleration (`in_nltex_ng`, experimental, off).** Paired runs from L's state (same random numbers):
without Ng the median change over the states above 1e-2 was 0.180, 0.053, 0.031, 0.039, 0.035, 0.048,
0.058; with the plain extrapolation after the fourth solve 0.631, 0.304, 0.325 instead of 0.035-0.058.

**CMFGEN's cooling at SuperLite's state.** One CMFGEN iteration with T fixed, starting from run C's
departure coefficients, writes GENCOOL (`Tools/cmfgen_ibn/gencool_read.py`). It gives CMFGEN's rates and
J for SuperLite's T and populations. Total cooling is 4.3e41 erg/s against 2.27e42 of heating, so CMFGEN
cools less than SuperLite, not more. Its emergent 6.2e42 erg/s is not thermal (the populations are out of
statistical equilibrium in its field), so the "3x L" was an artefact. Core (2000 km/s) and He layer
(2105 km/s) terms, SuperLite (run R) / CMFGEN, erg/s/cm^3:

| | core | He layer |
|---|---|---|
| heating | 1.15e-4 / 1.35e-4 | 8.7e-7 / 1.73e-6 |
| collisional net | 9.6e-5 / 4.9e-5 | 6.2e-7 / 2.9e-7 |
| bound-free net | +2.8e-6 / -2.7e-5 | -4.4e-7 / -2.2e-8 |
| LTE opacity / free-free | 1.7e-5 / 1.1e-5 | 5.9e-7 / 9.6e-9 |

In CMFGEN, C II carries 65 % of the core's collisional cooling. The Fe III, Co III and Ni III lines (core)
and the Fe II, Co II and Ni II lines (He layer) are net collisional heating, and He I and C II
photoionization heat the core. The successor model is `../D22SF4` (the Fe group of Fig. 4).
