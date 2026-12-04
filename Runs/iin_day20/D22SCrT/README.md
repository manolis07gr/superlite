# D22SCrT: D22SCr with the Mg-rich layer held at 8.5 kK (test)

A sensitivity test for the weak red Mg II / Ca II lines of the stratified
Ibn twin (D22SCr/README.md). T_e is held fixed (in_tesolve = f), taken from
the temp column of input.str: D22SCr's converged T_e everywhere except cells
1-11 (1900-1990 km/s, the Mg/O/Si-rich layer, 6.3-7.0 kK in D22SCr), which are
set to 8500 K. Warm start from D22SCr's state; 4 iterations, no formal
integral (the Monte Carlo spectrum is compared).

After one iteration the red Mg II lines (7896, 8234, 9244) and Ca II 8912 are
unchanged, at about 0.5 of CMFGEN's height. The layer's temperature is not
what keeps them weak.

D22SCr itself: moving the inner boundary to 1900 km/s (reflecting, as
CMFGEN's ZERO_FLUX) leaves the red spectrum as in D22SCo; its line peaks
were already blueshifted as CMFGEN's. D22SCr was stopped in its last
iteration's single-pass spectrum (the state of iteration 7 kept).

What stands out instead is the UV (D22SCo 12-pass / CMFGEN): 1300-1350 A
7.0 (C II 1335), 1200-1300 2.0, 1500-2700 0.54-0.67 (CMFGEN's Fe/Co
pseudo-continuum), 2700-2900 1.22 (Mg II 2800), 2900-3600 0.75; plus a
Si III]/C III] 1892/1909 peak that CMFGEN lacks. SuperLite cools through
strong lines that escape, where CMFGEN's photons in them seem to be
absorbed by the overlapping metal-line forest and re-emitted as the UV
pseudo-continuum and the optical/red recombination lines. Next: the
destruction probability of the trapped photons of C II 1335 and Mg II 2800
(nx_pcont counts the group's absorption opacity and the overlap pairs
within in_nltex_overlap), against the line forest within their Doppler
cores.
