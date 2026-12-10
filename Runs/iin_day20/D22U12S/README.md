# D22U12S: the he12p0 dense shell with a stratified composition (approximate)

D22U12N with the uniform composition replaced by the stratified he12p0 ejecta. The seven main
shells of Dessart et al. (2021, arXiv:2109.12350, Table A.13: Fe/He, Si/S, O/Si, O/Ne/Mg, O/C,
O/C/He, C/He/O; 0.114 ... 0.143 Msun) are laid out in Lagrangian mass and mixed with a boxcar of
0.06 M_ej four times, as Dessart+22 (arXiv:2111.13360, Sect. 4.1) do. The profile is then mapped
into the Gaussian shell. Each element mass is scaled to the uniform twin's, so only the
stratification changes; the factors are C 1.006, O 1.004, Fe 1.005, Co 0.894, Ni 1.242, Na 0.129
(the uniform twin set Na = 1e-3 O). The decay power follows the 56Co. Approximate: the Ertl+20
profiles themselves are not public, so the shells are uniform before the mixing.

Made with

    Tools/dessart/he12p0_strat_profile.py he12p0_strat.prof --match ../D22U12N/input.str
    Tools/ibn_cds_reference.py <dir> --t 173.611111 --mcds 5.32 --mej 1e-4 --mdot 1e-5 \
      --power 2e42 --decay 5.2563e41 --comp ../D22U12N/he12p0_uni.comp --comp-csm --dvpow 50 \
      --comp-profile he12p0_strat.prof --decay-col co56

Where the power is deposited (1930–2020 km/s) the shell is O/Ne/Mg (O 0.65, Ne 0.26, C 0.06,
Fe 7.7e-4, Co 1.6e-4: ~15 times less Fe group than the uniform twin); outside 2030 km/s it is
C-rich (C 0.38–0.47, O 0.28–0.51, He 0.03–0.14); the Fe group sits below 1880 km/s.
Run: warm start from the U12T14 state of D22U12N, input.par as U12T14's.
