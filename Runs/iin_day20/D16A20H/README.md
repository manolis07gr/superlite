# D16A20H: model A at 20 d, hybrid fixed-T source (in_lumg_tkill = 30 kK)

D16A20 with `in_lumg_tkill = 3d4`: cells at least 30 kK hot and not
thermalized (the 50 and 34.5 kK cells outside the CDS) emit their thermal
emissivity and lose their thermal absorption, as with T held fixed in
CMFGEN; all other cells keep the energy-conserving lumg source, with each
cell's injection capped at its thermal emissivity and the excess moved to the
nearest cells inward (the CDS).

Why: in lumg mode the hot thin layers outside the CDS re-emit the flux that
crosses them at 35-50 kK (energy conservation at fixed T), and cells 61-62
inject 30-70 times their thermal emissivity: the EUV that doubly ionizes He in
the CSM, unlike CMFGEN (He II). The full CMFGEN-equivalent mode
(in_lumg_thermal) fixes the CSM but is noisy and its luminosity drifts.
