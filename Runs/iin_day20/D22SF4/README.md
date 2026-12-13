# D22SF4: the stratified Ibn twin with the Fe group of Dessart+22 Fig. 4

D22SCoNi had a twin-fidelity error in the Fe group. Its profile
(`../D22S/he4p0_strat.prof`) put everything Fig. 4 does not plot into
"the rest as Fe". It then split that Fe group uniformly, 55 % Fe and 45 % Co. In the He-rich outer
layers (2010-2200 km/s) this gave Co 1.1e-3, about 250 times solar, from a
layer with no 56Ni. The 56Fe from the decayed 56Ni was missing too: the Fe group
averaged 0.029, against 0.050 for Fig. 4's stable Fe (0.0176) plus 0.0445 Msun of
56Ni (0.0275) plus Ni.

Here (`../../../Tools/ibn/d22_fig4_profile.py`):

- He, C, N, O, Mg, Si, Ca and Fe come from the curves of Fig. 4. The figure's vector paths were
  read again (`fig4_curves.txt`: mass coordinate, velocity, mass fractions).
  Their mass averages match Dessart et al. (2021) for he4p0. Fig. 4's Fe is the stable
  iron: average 0.0176, against Dessart et al.'s 0.016.
- 56Ni is 0.0445 Msun, placed like Fig. 4's Fe excess above its outer (solar) value, i.e. in the
  Fe/He shell, where the paper puts it (Sect. 4.4). At the time of the model it is 50 % 56Co and 50 % 56Fe (Sect. 4.1).
  The decay power, 2.96e41 erg/s, follows the 56Co (`--decay-col co56`).
- Stable Co is the solar Co/Fe ratio (3.3e-3 by mass) times the stable Fe. Ni is 11.2 % of the Fe
  group above its outer value, plus the solar Ni/Fe ratio of the outer value.
- Ti and Cr are the constants of D22SCoNi.
- Ne = 0.4 O, S = 0.5 Si and Na = 1e-3 O are fillers. They are scaled down where the sum
  exceeds 1: in the innermost layer they keep 13 % of their value. Any remainder goes to He and O.

| | D22SCoNi | D22SF4 |
|---|---|---|
| Fe, Co, Ni at 2105 km/s (He layer) | 1.2e-3, 1.1e-3, 1.4e-4 | 1.37e-3, 4.7e-6, 7.8e-5 |
| Fe, Co, Ni at 2000 km/s (core) | 1.2e-3, 1.1e-3, 1.4e-4 | 3.5e-3, 9.8e-4, 4.2e-4 |
| Fe, Co, Ni below 1900 km/s | 0.054, 0.055, 0.014 | 0.200, 0.092, 0.033 |

Made with

    Tools/ibn/d22_fig4_profile.py D22SF4/fig4_curves.txt D22SF4/he4p0_fig4.prof
    Tools/ibn_cds_reference.py D22SF4 --t 173.611111 --mcds 1.62 --mej 1e-4 --mdot 1e-5 \
      --power 2e42 --decay 2.9607e41 --dvpow 50 --comp-profile D22SF4/he4p0_fig4.prof \
      --comp-csm --decay-col co56

`input.par` is D22SCoNi's with the converged NLTE settings (J averaging
0.7, tolerance threshold 1e-2) and the final formal integral with 12
electron-scattering passes. Warm-started from D22SCoNi run R's state.

## Result (run F4, 10 iterations from run R's state, final formal integral with 12 e.s. passes)

Bands, SuperLite / CMFGEN (CMFGEN is the paper's he4p0 model at the same epoch):

| band (Å) | D22SCoNi (run R) | D22SF4 (F4) |
|---|---|---|
| 1000–1500 | 5.02 | 6.36 |
| 1500–2000 | 2.11 | 2.67 |
| 2000–2700 | 1.42 | 1.61 |
| 2700–2900 | 1.34 | 1.41 |
| 2900–4000 | 0.87 | 0.81 |
| 3800–4500 | 0.90 | 0.86 |
| 4000–5500 | 0.86 | 0.85 |
| 5500–8000 | 1.02 | 1.05 |
| 8000–9500 | 0.83 | 0.89 |
| total | 0.98 | 1.00 |

Observed / model (3800–4500, 4500–5200, 6300–6900, 7000–8000 Å):

| | CMFGEN | D22SCoNi (R) | D22SF4 (F4) |
|---|---|---|---|
| SN 2006jc +3 d | 1.31 / 1.08 / 1.06 / 0.68 | 1.77 / 1.41 / 1.08 / 0.84 | 1.95 / 1.44 / 1.10 / 0.86 |
| SN 2006jc +17 d | 1.93 / 1.57 / 1.09 / 0.81 | 2.62 / 2.00 / 1.16 / 1.01 | 2.88 / 2.08 / 1.22 / 0.98 |
| SN 2011hw +13 d | 0.96 / 0.94 / 1.04 / 0.88 | 1.32 / 1.23 / 1.16 / 1.11 | 1.47 / 1.31 / 1.18 / 1.14 |

The corrected composition does not close the gap. The UV excess grows by about 25 % and the
blue moves 1–5 % further from CMFGEN. Fe and Co stay 96–99 % doubly ionized from the core
(2000 km/s, 12 kK) through the He layer, as in run R. In cell 30 (6.8 kK) Fe II rises from 0.53
to 0.62. The populations are not converged: the median undamped change is 0.15–0.19 per
iteration against a tolerance of 0.02, the same as for D22SCoNi. The difference from CMFGEN
therefore does not come from the twin's composition.

## Without extension lines (run F4NB, `in_nltex_bbext = f`, 8 iterations from F4's state)

| band (Å), SuperLite / CMFGEN | F4 | F4NB |
|---|---|---|
| 1000–1500 | 6.36 | 6.67 |
| 1500–2000 | 2.67 | 2.66 |
| 2000–2700 | 1.61 | 1.62 |
| 2900–4000 | 0.81 | 0.82 |
| 3800–4500 | 0.86 | 0.85 |
| 4000–5500 | 0.85 | 0.85 |
| 5500–8000 | 1.05 | 1.04 |
| total | 1.00 | 1.00 |

Observed / model with F4NB: SN 2006jc +3 d 1.95 / 1.42 / 1.09 / 0.85, +17 d 2.88 / 2.05 / 1.22 / 0.98,
SN 2011hw +13 d 1.46 / 1.28 / 1.18 / 1.12.

Removing the extension lines changes no band by more than 5 %, and the ionization and core
temperature are unchanged (12.03 kK against 12.06 kK in cell 34). On this twin the
extension lines are not the cause of the UV excess or the faint blue. The median change per
iteration falls from 0.15–0.19 to 0.10–0.14, still above the tolerance of 0.02.

## Per-cell continuum destruction in the T_e solve (`in_nltex_tecdest`, default on since the csm-physics merge)

Paired runs of the V3 model (`ibn_V3` analog), 4 iterations from V3_4's state, same random numbers, the
csm-physics build (MPI, 3 ranks). The first iteration with `in_nltex_tecdest = f` reproduces the
csm-ibn build's temperatures (grd_temp, grd_radtemp) byte for byte in all 80 cells.

| FI band (A) | on / off - 1 |
|---|---|
| 1000-1500 | -2.9 % |
| 1500-2000 | -1.7 % |
| 2000-2700 | -0.3 % |
| 3700-9000 | -0.4 to -0.9 % |
| 1000-25000 | -0.4 % |

T_e (last iteration, on / off - 1) changes only in the LDB and shell zone: cells 33-36 -0.9 to -3.2 %,
37-41 +0.3 to +1.6 %, 48-53 -2.8 to -17.7 % (c50 -11 %, c52 -18 %); cells 54-80 are unchanged. The
four extra iterations move the UV more than the option does (on / V3_4 - 1: +5 to +10 % at 1000-2000 A
with and without it). Both runs pass `regress_analogs.py check ibn_V3` (bands within 1.6 %, L +2.1 %
with the option, +2.5 % without; Ca II 8500 EW 42.0 -> 37.8 A with it, 39.7 without), so the analog
was not re-recorded.
