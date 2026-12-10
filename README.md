# model-states

SuperLite NLTE model states (output.nltex_state, gzipped) that recorded results depend on,
so runs can be warm-started or re-checked after a container loss.  SuperLite's own output only:
no atomic data, observed spectra or CMFGEN files.

| path | model | from | notes |
|---|---|---|---|
| icn/E08r/state_c4.gz | Icn E08r (D22U12N geometry x0.6, L 2.02e43) | 4 chunks x 7 it from D22U12N/init | not converged (NLTE median 0.37); placeholders in input.par are container paths |
| iin/D16A40/state.gz | IIn D16A40 (Dessart+16 model A at 40 d; regression record iin_D16A40) | e40c_05: iteration 26 (csm-iin, Runs/iin_day20/D16A40H) | stalled, not converged (NLTE median 0.12-0.16 per chunk); same state as csm-iin Runs/iin_day20/D16A40H/init; input.str is that run's; in_niter and paths in input.par are container values |
| iin/D16A20H/state.gz | IIn D16A20H (model A at 20 d; regression record iin_D16A20H) | csm-iin Runs/iin_day20/D16A20H/init | copy of the committed state; input.str in that run directory; placeholders in input.par |
