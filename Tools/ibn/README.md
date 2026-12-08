# Ibn shell diagnostics (D22SCoNi)

- `nltex_ions_conv.py table <state> [Z,Z..]`: T_e, n_e and ion fractions per cell of an `output.nltex_state`.
  `nltex_ions_conv.py conv <state1> <state2> ...`: per-iteration changes of T_e, of the ion fractions
  above 1e-2, of the states above 1e-2 and above 1e-4 (the last is what `in_nltex_tol` tests), and the
  ion that moves most in each cell. The atom directory and the atom list (`ATOMS`, `PAR`) are set at the top.
- `nltex_state_setion.py <in> <out> <cells a-b> <Z,..> <stage> [T]`: moves the populations of the
  ions above `stage` into `stage` (env `SEED`: the share left in them; never leave 0, the geometric
  damping between iterations brings a state at 0 back only by halving its log each iteration), and caps T_e.
- `atom_alpha_total.py <atom>`: total recombination coefficient into an ion (Milne, from the atom's cross-sections).
- `bands_vs_cmfgen.py <spectrum> ...`: band ratios against the CMFGEN he4p0 stratified spectrum.
- `obs_bands.py <spectrum> ...`: obs/model band ratios against SN 2006jc and SN 2011hw (as `Tools/obs/ibn_obs.py`).
- `bf_budget.py <state> <cell>`: bound-free opacity by ion at sample wavelengths (levels share their super-level by Boltzmann).
