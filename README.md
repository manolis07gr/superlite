# model-states

SuperLite NLTE model states (output.nltex_state, gzipped) that recorded results depend on,
so runs can be warm-started or re-checked after a container loss.  SuperLite's own output only:
no atomic data, observed spectra or CMFGEN files.

| path | model | from | notes |
|---|---|---|---|
| icn/E08r/state_c10.gz (+ dmp_000*.gz) | Icn E08r (D22U12N geometry x0.6, L 2.02e43) | 10 chunks x 7 it from D22U12N/init (chunks 1-8 lost jmc on restart) | NLTE median 0.12; jmc (260 MB) not stored; placeholders in input.par are container paths |
| iin/D16A40/state.gz | IIn D16A40 (Dessart+16 model A at 40 d; regression record iin_D16A40) | e40c_05: iteration 26 (csm-iin, Runs/iin_day20/D16A40H) | stalled, not converged (NLTE median 0.12-0.16 per chunk); same state as csm-iin Runs/iin_day20/D16A40H/init; input.str is that run's; in_niter and paths in input.par are container values |
| iin/D16A20H/state.gz | IIn D16A20H (model A at 20 d), OLD state | csm-iin Runs/iin_day20/D16A20H/init (bootstrap 11f7013, Dec 7) | predates in_nltex_jtrap and in_fi_hotscale (34ca948): not the state of the converged results; kept for provenance. Use iin/D16A20H_jt |
| iin/D16A20H_jt/state.gz | IIn D16A20H, jtrap converged (README 'jtrap + hotscale, converged' row) | run jt6: 8 iterations from jt5 (4 from the 20-iteration state), Dec 8 | NLTE median per iteration 0.104 to 0.042, as in the D16A20H README; input.par = committed csm-iin input.par except in_fi = f and no in_fi_hotscale (FI-only switches) and container paths; input.str = csm-iin's |
| iin/D16A20H_jt/nltex_jmc.gz, lumg_hnet, nltex_dmp_000{0,1,2}.gz | jt6's MC J (output.nltex_jmc), lumg h_net and per-rank NLTE dumps | run jt6 | gunzip to output.nltex_jmc / output.nltex_dmp_000N next to the state; needed for in_fi_only (the FI of the converged state) and for a warm restart that does not reset J to B(T_R) |
| iin/D16A02D/state.gz, nltex_jmc.gz | IIn D16A02D (2 d analog of SN 1998S), corrected run e2E | e2E_08: 16 corrected iterations from the erroneous run's iteration 20, Dec 11 | not converged (NLTE median 0.20); = csm-iin Runs/iin_day20/D16A02D/init (5e38ba4); input.par of e2E_08 (container paths); input.str = csm-iin's; regress record iin_D16A02D is its 3500-10000 A FI |
| ibn/F4Tb2/state.gz | Ibn twin D22SCoNi F4Tb2 (he4p0, shock 2e42, shell 3e15 cm; dopes/cdest on, in_nltex_fij 5-912 A) | branch csm-ibn, Runs/iin_day20/D22SCoNi | former reference state (record ibn_F4Tb2, replaced by ibn_V3) (NLTE median 0.030). dmp_000k.gz: the damping history per rank, for warm starts (copy to init/output.nltex_dmp_000k). An FI-only rerun also needs output.nltex_jmc (260 MB, not stored); a 1-iteration warm start writes it |
| ibn/V3/state.gz | Ibn F4Tb2 + 11 iterations (2+3+3+3) with the second NLTE J band (in_nltex_fij2 1500-4000 A, 60 km/s, 2 passes, 1 ray per cell) | F4Tb2, branch csm-ibn 95626c3+ | reference state of regression record ibn_V3. FI/MC 0.984, FI/injected 0.941, NLTE median 0.056; reproduces test (A) (FJ4) to 1.4 % per band, CSM_PHYSICS 4.9. dmp_000k.gz as for F4Tb2 |
| slsn/X30/state_c6.gz | SN 2010jl twin X30 (DAH15 model X at 29.9 d, T held fixed) | 6 chunks | placeholders in input.par are container paths |
| icn/D22U12S/state.gz | D22U12S (DHK22 pwr2e42_he4p0_CDS_3e15_unicomp twin, atoms_co2 set) | rerun on atoms_co2, 10 it | placeholders in input.par are container paths |
