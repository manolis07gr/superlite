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

## Outcome (CMFGEN at fixed T did not give a usable reference)

- CMFGEN (cur_cmf, the settings in sl_runs/d22/cmf_u/VADAT) ran 23-31 lambda
  iterations from an LTE start. Full linearization failed: the non-relativistic
  variation (UP_TX_TVX_V2) raised SIGFPE, the relativistic moments diverged
  ("RJ blowing up" at the highest frequency; then "Mean intensity blowing
  up" even in lambda iterations), and with them the BA steps were scaled to
  1e-13 by trace levels (O III, Ne III-IV, He III, C IV, Fe IV-V, Si V).
- At SuperLite's temperatures CMFGEN's gas radiates 1.4-2.1e43 erg/s (outer
  boundary), 15 times SuperLite's 1.15e42 for the same setup and 8 times the
  power the real model deposits; the shell is stripped (Mg II 0.1-0.2 % of Mg
  after 23 iterations, < 0.05 % after 31, departure coefficients of Mg II 3s
  falling from 0.2-1 to 1e-5 relative to Mg III), while Dessart+22 report Mg
  as a mix of Mg+ and Mg2+ in their converged model. The fixed-T CMFGEN state
  runs away and says nothing about the red lines.
- What it shows: at the same T, the two codes' emission from this dense,
  metal-rich shell differs by an order of magnitude (8 times in the earlier
  IBNH attempt). A one-cell emissivity benchmark is the next test of that.
