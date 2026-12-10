# model-states

SuperLite NLTE model states (output.nltex_state, gzipped) that recorded results depend on,
so runs can be warm-started or re-checked after a container loss.  SuperLite's own output only:
no atomic data, observed spectra or CMFGEN files.

| path | model | from | notes |
|---|---|---|---|
| icn/E08r/state_c4.gz | Icn E08r (D22U12N geometry x0.6, L 2.02e43) | 4 chunks x 7 it from D22U12N/init | not converged (NLTE median 0.37); placeholders in input.par are container paths |
