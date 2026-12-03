# D22SCoN: the stratified Ibn twin with CMFGEN's deposition

D22SCo (with the CSM deposition fixed) passes all of the deposited power to
fast electrons. CMFGEN (cur_cmf of 18-Jun-2025) drives its non-thermal
ionization and excitation with the radioactive decay power only; the shock
power enters as heat (Runs/iin_day20/IBNH/cmfgen/README.md). Here the decay
share of the power (2.96e41 of 2.296e42 erg/s, in_nt_lumg = 0.1289) goes to
fast electrons and the rest is heat, as in D22U12N, where it removed the
spurious C II lines of the Icn analogue. The question: do the He I lines of
the He-rich layers survive (they were weak with the power as heat in the
early D22S, before the Co, CSM and other fixes)?

## Result (12 iterations from D22SCo's CSM-fixed state, last-iteration spectrum)

SuperLite / CMFGEN (Zenodo), against D22SCo with all power as fast electrons
(same stage):

| | 1000-3000 | 3000-3500 | 3500-3850 | 3850-4400 | 4400-5000 | 5000-7000 | 7000-10000 |
|---|---|---|---|---|---|---|---|
| all fast (D22SCo) | 0.97 | 0.85 | 0.76 | 0.89 | 0.96 | 0.91 | 0.84 |
| CMFGEN's (D22SCoN) | 1.02 | 0.91 | 0.76 | 0.88 | 0.94 | 0.88 | 0.78 |

He I 5876 0.75 (0.86), 6678 0.60 (0.77), 7065 0.65 (0.77); O II 7320 3.77
(2.25); Mg II 7896 0.29, 9218 0.45; O I 8446 0.54; Ca II 8542 0.12. Against
Fig. 8 he4p0: rms 0.079 (0.074), bands 0.94-1.17, 0.79 at 8500-10000 A.

The He I lines survive the CMFGEN deposition, 10-20% weaker; O II 7320 is
stronger. With it the Icn analogue loses its spurious C II lines (D22U12N:
rms 0.122 against 0.184), so one deposition, CMFGEN's own, serves both the Ibn
and the Icn shells at a small cost to the Ibn He I lines.
