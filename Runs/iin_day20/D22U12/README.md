# D22U12: the he12p0 dense shell of Dessart+22, uniform composition (an Icn analogue)

The setup of D22UTCNF (all of a helium-star explosion model in a dense shell
at 3e15 cm, 2000 km/s, homologous at 173.6 d; 2e42 erg/s shock power as fast
electrons, Gaussian dv = 50 km/s; the decay power of half-decayed 56Ni in the
shell and the ejecta only; a 1e-5 Msun/yr CSM of the same composition), for
model he12p0 of Ertl et al. (2020), which Dessart, Hillier & Kuncarayakti
(2022) show in their Fig. 8 (normalised spectra) with the CDS mass equal to
the ejecta mass.

Composition (`he12p0_uni.comp`): the yields of Dessart et al. (2021,
arXiv:2109.12350, Table 1) over the ejecta mass; Ne the deficit, S = 0.5 Si,
Na = 1e-3 O; the Fe-group as in D22UTCNF: 56Ni half decayed (56Co = 56Fe),
stable Fe 0.00225, stable Ni 0.136 of 56Ni, Ti 2.4e-5, Cr 1.1e-4. Dessart+22
do not give the stratification of this model; the twin is uniform.
he12p0 has 4% He, 19% C and 57% O by mass: a C/O-rich shell with almost no
helium, the composition the paper suggests would make a Type Icn SN.

Made with

    Tools/ibn_cds_reference.py <dir> --t 173.611111 --mcds 5.32 --mej 1e-4 --mdot 1e-5 \
      --power 2e42 --decay 5.2563e41 --comp he12p0_uni.comp --comp-csm --dvpow 50

and the Fe-group column split into Ti, Cr, Fe, Co, Ni as above.
