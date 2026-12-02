# D22SCo: the Ibn twin (D22SG setup) with cobalt

D22SG with the Fe-group column split into Fe (55%) and Co (45%): the
twins' "fe" held all of the Fe group (their Fe 0.016 plus the 56Co of the
decayed 56Ni, ~0.013; Dessart et al. 2022 Sect. 4.1: 56Ni fully decayed to
50% 56Co and 50% 56Fe), so SuperLite had 1.8 times the Fe and no Co lines.
Co II-IV model atoms from the CMFGEN data (Tools/make_nlte_atoms.sh with
co2 500:f_to_s_252, co3 300:f_to_s_124, co4 60 levels).

Why: SuperLite matches the published He I-only and Fe II-only CMFGEN spectra
of the model but is 40-45% short at 3500-4400 A, where Co II lines crowd.

## With the CSM deposition fixed

The lum column at full precision and no decay power in the CSM (12 iterations
from the earlier state, last-iteration spectrum; the CSM settles at 1-4.8 kK).
SuperLite / CMFGEN (Zenodo spectrum):

| | 1000-3000 | 3000-3500 | 3500-3850 | 3850-4400 | 4400-5000 | 5000-7000 | 7000-10000 |
|---|---|---|---|---|---|---|---|
| before (12-pass final) | 0.98 | 1.03 | 0.86 | 0.95 | 0.97 | 0.96 | 0.86 |
| CSM fixed | 0.97 | 0.85 | 0.76 | 0.89 | 0.96 | 0.91 | 0.84 |

Lines: He I 5876 0.86, 6678 0.77, 7065 0.77; O I 8446 0.50 (0.33); Mg II 9218
0.41 (0.20), 7896 0.25, 8234 0.20; Ca II 8542 0.11; O II 7320 2.25.
Against Dessart+22 Fig. 8 (Tools/dessart/fig8_compare.py, 3000 km/s, flux
scaled): bands 0.97-1.10 over 1000-8500 A, 0.84 at 8500-10000 A, rms 0.074.
