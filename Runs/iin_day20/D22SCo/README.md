# D22SCo: the Ibn twin (D22SG setup) with cobalt

D22SG with the Fe-group column split into Fe (55%) and Co (45%): the
twins' "fe" held all of the Fe group (their Fe 0.016 plus the 56Co of the
decayed 56Ni, ~0.013; Dessart et al. 2022 Sect. 4.1: 56Ni fully decayed to
50% 56Co and 50% 56Fe), so SuperLite had 1.8 times the Fe and no Co lines.
Co II-IV model atoms from the CMFGEN data (Tools/make_nlte_atoms.sh with
co2 500:f_to_s_252, co3 300:f_to_s_124, co4 60 levels).

Why: SuperLite matches the published He I-only and Fe II-only CMFGEN spectra
of the model but is 40-45% short at 3500-4400 A, where Co II lines crowd.
