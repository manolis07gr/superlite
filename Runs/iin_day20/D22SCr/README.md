# D22SCr: D22SCo with CMFGEN's inner boundary at 1900 km/s

## Why: the red Mg II, Ca II and O I lines

D22SCo's red recombination lines are weak against the published CMFGEN
spectrum: Mg II 7896 0.25, 8234 0.20, 9218 0.41; Ca II 8542 0.11; O I
8446 0.50. Ruled out:

- **Atomic data.** SuperLite's Mg II atom is CMFGEN's (19apr23: same 80
  levels, f_to_s_42, OP cross-sections incl. the hydrogenic z/w states,
  same 4p-4d/5s and 4f-5g lines). CMFGEN has no separate dielectronic data
  for Mg II, and Mg III is Ne-like, so dielectronic recombination into Mg II
  is negligible at 6-10 kK.
- **Ionization.** The uniform twin has He 0.72 I / 0.28 II, O 0.97 II,
  Mg 0.63 II / 0.37 III, Ca 0.996 III and Fe 0.36 II / 0.64 III. That is
  the balance Dessart+22 Sect. 4.2 give: He partly ionized, O once ionized,
  Mg a mix of Mg+/Mg2+, Ca mostly Ca2+, Fe mostly Fe2+.
- **Collisions.** Missing collision strengths follow CMFGEN's OMEGA_GEN_V3.

What differs is the geometry. In Dessart+22 Fig. 4 the mass coordinate
starts at V = 1900 km/s, and the Fig. 7 formation map starts there too.
The Gaussian shell (2000 km/s, sigma 70 km/s) is cut at 1900 km/s, where
CMFGEN's inner boundary sits (IB_METH = ZERO_FLUX: reflecting, no core
luminosity). The twins instead started at 1200 km/s, with 0.094 Msun of
the shell's lower wing below 1900 km/s and an empty, transparent interior.

With the boundary at 1900 km/s the observer sees almost nothing of the far
half of the shell (R_in/R_shell = 0.95): rays through the core carry the
boundary's reflected intensity. Hence CMFGEN's blue-peaked red lines (7896
at ~7860, 9244 at ~9210 A, Fig. 5), against SuperLite's flat-topped
profiles. The radiation crossing the cavity is also no longer Doppler-shifted
by up to 2 x 1900 km/s, so line photons are trapped differently.

## Made with

    Tools/ibn_cds_reference.py <dir> --t 173.611111 --mcds 1.62 --mej 1e-4 \
      --mdot 1e-5 --power 2e42 --decay 2.9607e41 --comp-profile $P/he4p0_strat.prof \
      --comp-csm --vmin 1900

then the Fe-group column split 55% Fe / 45% Co (as D22SCo). The Gaussian is
renormalized to 1.62 Msun inside 1900-6000 km/s ("we rescale the density to
match the ejecta mass"). The 80 cells hold 60 across 1900-2350 km/s.
Warm start from the converged D22SCo state (mapped in exterior mass), 8
iterations on 2 ranks, then the 12-pass formal integral.
