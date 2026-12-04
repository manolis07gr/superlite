# Which deposition do the Dessart+22 twins need?

Dessart, Hillier & Kuncarayakti (2022, A&A 658, A130) inject the shock power
as a Gaussian profile "to mimic the contributions from the interaction and
radioactive decay".  In the CMFGEN source, the separate shock-power path
(`INC_SHOCK_POWER`: `GET_EDEP_SHOCK_POWER`, the shock terms of
`SE_BA_NON_THERM_V3`) is dated 14-Aug-2022, after the paper.  In it the shock
power heats the gas (`STEQ_T`, `STEQ_T_EHB`) but the non-thermal excitation
and ionization rates use the decay power alone (`WRK_EDEP_eV` from
`RADIOACTIVE_DECAY_ENERGY`).  Before it, the only way to inject power was the
decay-energy deposition, all of it as fast electrons.

So the twins of the published models deposit all the power as fast electrons
(`in_nt_lumg = 1`: D22UTCNF, D22SCo, D22U12).  The variants with the decay
share only (`in_nt_lumg` = 0.1289 for he4p0, 0.2081 for he12p0: D22UTCNFN,
D22SCoN, D22U12N) follow the post-2022 code.  The spectra agree: against
Fig. 8, He I 5876/6678/7065 of the uniform twin are 1.22/1.11/1.25 with all
the power as fast electrons and 0.30/0.41/0.56 with the decay share only
(single-pass spectra); in the stratified twin 0.86/0.77/0.77 and
0.75/0.60/0.65.
