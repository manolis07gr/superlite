# D22U12N: D22U12 with only the decay share of the power as fast electrons

D22U12 (the he12p0 shell, an Icn analogue) passes all of the deposited power
to fast electrons (in_nt_lumg = 1). Its spectrum has strong C II recombination
lines (7231/7236, 3919/3921, 1760 A, 3-7 times the local continuum) that
CMFGEN's he12p0 spectrum (Dessart+22 Fig. 8) does not show: in the inner,
power-deposition half of the shell (9-11 kK) carbon is 66-94% C III. Here
only the decay power (5.26e41 of 2.526e42 erg/s, in_nt_lumg = 0.2081) goes to
fast electrons and the shock power is heat, as in D22UN for the Ibn twin.

## Result (12 iterations from D22U12's state, last-iteration spectrum)

The C II recombination lines fall to the continuum level (peak over the local
continuum: 7199 A 6.9 -> 2.5, 4721 A 2.9 -> 1.5, 3900 A 2.4 -> 1.6, 1750 A
5.7 -> 2.5). Against Dessart+22 Fig. 8 he12p0 (fig8_compare.py, 3000 km/s,
flux scaled): rms 0.122 (D22U12: 0.184); bands 1000-3000 1.32 (2.40),
3000-4000 0.96, 4000-5000 0.88, 5000-6000 0.85, 6000-7000 1.02, 7000-8500
1.29, 8500-10000 1.15. The red features (Mg II, O I, Ca II positions) match
CMFGEN's in place, 15-30% stronger; 4500-5600 A is 10-25% low.

So for the C/O-rich shell, the shock power as heat matches CMFGEN's spectrum
better than as fast electrons, while for the He-rich he4p0 shell the fast
electrons were needed for the He I lines (D22SF against D22S). How CMFGEN
deposited the shock power in Dessart+22 is not in the paper.
