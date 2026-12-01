# D22UCMF: the SuperLite side of a fixed-T comparison with CMFGEN

The uniform Ibn shell of D22UTCNF, set up identically in both codes, to compare
level populations (Mg II, Ca II and the red lines) code against code:

- T fixed in both (in_tesolve = f; CMFGEN FIX_T): D22UTCNF's converged T per
  cell, with the thin CSM (cells 53-80, where SuperLite's T swings between
  1e3 K and 2e5 K) at 8000 K. CMFGEN's SN_HYDRO_DATA takes it in velocity.
- No non-thermal terms (in_nt_lumg = 0; CMFGEN without decay energy or
  shock power): at fixed T, the populations follow from radiative and
  collisional rates only.
- Emission as CMFGEN's at fixed T (in_lumg_thermal = t): each cell emits its
  thermal emissivity; true absorption is not re-emitted.
- The same elements (He, C, O, Ne, Mg, Si, Ca, Fe, Co; D22UTCNF's mass
  fractions without N, Na, S, Ti, Cr, Ni, renormalized) and the same ions and
  levels (He I-II, C I-IV, O I-IV, Ne I-III, Mg I-III, Si I-IV, Ca I-IV,
  Fe I-IV, Co II-III; CMFGEN MODEL_SPEC from Tools/cmfgen_ibn_setup.py with
  the SuperLite atom table).

The CMFGEN model is in sl_runs/d22/cmf_u (not in the repository).
