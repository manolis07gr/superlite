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
