# SLSN-IIn visual check: model spectra of the SN 2010jl analog X30

Model spectra of the SuperLite twin of Dessart, Audit & Hillier (2015) model X at 29.9 d after the
interaction onset (Runs/slsn_iin/X30), for a by-eye comparison with the closest-phase SN 2010jl
spectra (analogs, not fits; the observed spectra are not in the repository). Each file starts with `#`
header lines (run, build, spectrum type, L_bol, the structure, the recipe, the lineage and NLTE/T_e
solve count, the convergence status, the FI/MC energy check and the closest observed spectrum), then
lambda [A] and L_lambda [erg/s/A], rest frame, mean over 5 A bins, 4 significant figures.

- `slsn_X30_u1ro_xTC0.txt`: U1, 14 solves (after 3 older-recipe solves), FI nes 0, 1000-25000 A;
  provisional (median undamped NLTE change 0.24, tol 0.02). FI is 1.14x MC over its range (1.41x at 1000-1150 A,
  0.99x at 3000-10000 A): use the UV with care.
