# IIn visual check: model spectra at 2, 20 and 40 d

Model spectra of the SuperLite twin of Dessart et al. (2016) model A, for a by-eye comparison with
the closest-phase SN 1998S spectra (analogs, not fits). Each file starts with `#` header lines
(run, build, spectrum type, L_bol, the structure's parameters, the recipe, the convergence
status and the closest observed spectrum), then lambda [A] and L_lambda [erg/s/A], rest frame,
mean over 5 A bins, 4 significant figures.

- `iin_day02_fuD2.txt`: 2 d, U1 baseline, FI nes 0, 1150-10000 A; provisional (3 iterations).
- `iin_day02_fuD2b.txt`: the same after 3 more iterations (u1d2_6); provisional (NLTE change 0.50).
- `iin_day02_fuD2c.txt`: the same after 3 more iterations (u1d2_9, + in_shock_hfrac 0.3); provisional (NLTE change 0.25).
- `iin_day02_fuD2d.txt`: the same after 3 more iterations (u1d2_12); still provisional (NLTE change 0.34, not decreasing).
- `iin_day02_fuD2e.txt`: the same after 3 more iterations at 2x packets (u1d2_15, n2s 19); still provisional (NLTE change 0.22; blue bands still drifting).
- `iin_day02_fuD2f.txt`: the same after 3 more iterations at 2x packets (u1d2_18); still provisional (lines still moving). Both D2e and D2f fail the FI/MC energy check (FI UV ~+38%): use their optical only.
- `iin_day02_fuD2g.txt`: the same after 5 more NLTE solves (u1d2_21, 2 solves; u1d2_24, 3 solves; 13 solves since u1d2_6). Converging fastest yet (median change 0.305 -> 0.099 over the last 3 solves) but still provisional. Fails the FI/MC energy check (FI 1150-1e4 A +32%, UV +41%): use its optical only (+3.1%).
- `iin_day02_fuD2h.txt`: the same after 3 more solves (u1d2_s20, 20 U1 solves). The emitting cells converge (median change 0.050) but the rest do not yet (0.178); still provisional. Fails the FI/MC energy check (FI 1150-1e4 A +33%, UV +42%): use its optical only (+3.7%).
- `iin_day02_fuD2i.txt`: the same after 6 more solves in one chunk (u1d2_s26, 26 U1 solves). The emitting cells sit at the noise floor (median change 0.019), the rest at 0.067; Ha and the blue continuum have stopped moving. Still fails the FI/MC energy check (FI 1150-1e4 A +35%, UV +44%): use its optical only (+3.8%).
- `iin_day02_fuD2m.txt`: the u1d2_s26 state (as D2i) on a fresh Monte Carlo J (one pass at 4x packets, not averaged with the stored J); the A/B baseline at 2 d. Header gives the stored-vs-fresh EW differences (+-0.4 to +-2.9 A). Fails the FI/MC energy check in the UV (+44%, the same with the stored J): use its optical only (+3.8%).
- `iin_day20_fuU1L.txt`: 20 d, U1 baseline u1L_6, FI nes 0, 1150-10000 A; provisional.
- `iin_day20_fu20m.txt`: 20 d after 6 more solves (u1d20_s7, 7 U1 solves, + in_shock_hfrac 0.3), FI on a fresh Monte Carlo J (one pass at 4x packets, not averaged with the stored J; header gives the stored-vs-fresh EW differences, +-0.7 to +-4.9 A). Provisional: the inner layer c10-18 still cools ~0.6 kK per solve. Fails the FI/MC energy check in the UV (+24%, the same with the stored J): use its optical only (+1.6%).
- `iin_day20_fuj0.txt`: 20 d, interim (superseded by `iin_day20_fup15.txt`), after 4 more solves with J averaging off (u1d20_j0, 11 U1 solves; javg 0 is numerics only and reaches the same fixed point as javg 0.7). FI on a fresh Monte Carlo J. The header gives the geometric T_e extrapolation of the still-cooling inner layer (c12-17 to ~17 kK, 1.1-3.4 kK still to go in c10-18). Optical only: the UV fails the FI/MC energy check (+21%). It will be replaced by the plain-U1 15-solve record.
- `iin_day20_fup15.txt`: 20 d, current record, provisional. Plain U1 continued from u1d20_j0 (14 full solves plus one populations-only update left by a container restart). FI on a fresh Monte Carlo J, with its own EW uncertainty from a stored-J FI on the same state (Ha +-2.0, Hb +-4.3, He I +-1.3, He II +-1.9, C III +-1.0 A). The inner layer still cools toward ~17 kK (1.0-2.5 kK to go); CDS c57-58 still warming. The 3800-3960 hump (2.5e42 erg/s) does not shrink with convergence. Optical only: the UV fails the FI/MC energy check (+21%).
- `iin_day20_fwp19.txt`: 20 d, the record lineage 4 solves on from p15 (u1d20_p19, 18 full U1 solves plus one populations-only update), FI nes 0 on a fresh Monte Carlo J (mp19), 3500-10000 A. Provisional; the committed record stays `iin_day20_fup15.txt` until reviewed. Ha EW 13.5 A (straight continuum) / 14.7 A (curved).
- `iin_day20_fwj4f.txt`, `iin_day20_fwj4t.txt`: 20 d diagnostics, not in the record lineage: u1d20_p19 + 4 solves with in_nltex_ldbjs off / on (LDB line groups take J = S + J_ext), both with in_nltex_jseed f, on a scratch build (f11772e + the ldbjs patch, not committed). FI on a fresh Monte Carlo J, 3500-10000 A. jseed f leaves a restart jump in cells 86-89 (CSM_PHYSICS 4.19). Ha EW 4.9 / 0.5 A (straight), 13.1 / 6.4 A (curved).
- `iin_day20_fwj4t2.txt`: the ldbjs-on diagnostic after 2 more solves (lj4t2, 6 ldbjs solves); same build, same vischeck procedure. Ha EW -10.0 A (straight) / -3.0 A (curved); Ha is still falling per solve.
- `iin_day20_fwj4c.txt`, `iin_day20_fwj4j.txt`: 20 d diagnostics, the clean ldbjs pair: u1d20_p19 + 4 solves with in_nltex_ldbjs off / on, both with the default in_nltex_jseed t (no restart jump), same scratch build, par and seeds (CSM_PHYSICS 4.19). FI on a fresh Monte Carlo J, 3500-10000 A. Ha EW 10.1 / 4.9 A (straight), 13.5 / 11.1 A (curved).
  For these six the stored-vs-fresh J EW spread was not measured (no stored-J FI); on p15 it was Ha +-2.0 A. All six pass the optical FI/MC energy check (+1.5 to +1.9%) and fail it in the UV (+18 to +19%).
- `iin_day40_fw40c_preU1.txt`: 40 d, pre-U1 record (T held fixed), FI 3500-10000 A.
- `iin_day40_fw40U.txt`: 40 d, U1 (+ in_shock_hfrac 0.3), FI nes 0, 3500-10000 A; provisional (3 iterations, outer-CSM T_e still rising).
- `iin_day40_fu40U.txt`: the same state, 1150-10000 A.
