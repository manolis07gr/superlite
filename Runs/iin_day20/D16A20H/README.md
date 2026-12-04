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

## Corrected energy rule (sourceenergy.f90)

The first version let the hot cells emit their full thermal emissivity and
gave the others the rest of L_bol. In model A the two hot cells (50 and 34.5
kK) have 3.6-4.1e43 erg/s of emissivity, 1.5 L_bol: they emitted
everything, 2.93e43 erg/s escaped (L_bol 2.38e43), twice CMFGEN's 1000-2000 A
and 9-15% too little in the optical. Now the hot cells inject their own lumg
share (1.0-1.2e43) in their thermal spectrum and still lose their absorption,
and the absorption they lose (4.7e42) is injected by the other cells.

Result (runH4: 6 iterations from the old state, then the 12-pass spectrum;
SuperLite / our CMFGEN's continuum on the same structure):

| | M_V | 3500-4000 | 4000-5000 | 5000-6000 | 6000-7000 | 7000-8000 | 8000-10000 |
|---|---|---|---|---|---|---|---|
| CMFGEN | -18.84 | | | | | | |
| old rule | -18.70 | 0.71 | 0.85 | 0.87 | 0.91 | 0.89 | 0.88 |
| new rule | -18.93 | 1.00 | 1.05 | 1.08 | 1.09 | 1.07 | 1.00 |

The escaping luminosity settles at 2.27e43 erg/s (Monte Carlo, all
wavelengths), 1000-2000 A 5.8e42 against CMFGEN's 6.3e42 (was 12.8e42).
He II 4686 EW 9.7 A (16.7 with the old rule).

Reproducibility: a second run (runH5, 6 more iterations from runH4's state,
then the 12-pass spectrum) gives M_V -18.932 (runH4: -18.926); its spectrum
agrees with runH4's to a median 0.5% (5-95%: -1.8% to +2.1%, Monte Carlo
noise) over 3600-9900 A; the escaping luminosity per iteration follows
runH4's to within 0.01e43 erg/s at every iteration.

## Energy check: full-range 12-pass spectrum (900 Å–2.5 µm)

`in_fi_wl1 = 900d-8`, `in_fi_wl2 = 25000d-8`, `in_fi_dv = 100d0` (the totals
of 30 and 100 km/s agree within 0.01 % pass by pass), warm start from the
corrected-hybrid state.  Passes converge to 2.5845e43 erg/s (pass 11 → 12:
−0.01 %).

| band | formal integral [erg/s] |
|---|---|
| 900–3500 Å | 1.63e43 (Lyα, C IV, Si IV, C III, O VI lines of the hot layers) |
| 3500–10000 Å | 8.27e42 (the optical-only run: 8.29e42) |
| 1–2.5 µm | 1.24e42 |
| outside, from the Monte Carlo | 3.0e42 (2.85e42 below 912 Å) |
| **total** | **2.88e43** |

CMFGEN (Dessart+16): 2.47e43; the input luminosity: 2.377e43.  The optical
agrees with CMFGEN (0–9 %); the total is 17 % above CMFGEN, the excess in the
UV lines of the hot post-shock cells, whose fixed-T emissivity (4.07e43 erg/s,
of which the hybrid injects 1.00e43 into the Monte Carlo) the formal integral
emits in full.  CMFGEN's UV of model A is not published, so the UV is not
checked.

### Where the excess builds up

`in_fi_hotscale = t` (the hot cells of the hybrid emit the share of their
fixed-T emissivity that the Monte Carlo injects) lowers pass 1 by 2% with
in_lumg_tkill = 3e4 K (2 cells, 50 and 35 kK) and by 4% with 1.9e4 K (5 cells,
58-62, whose fixed-T emissivity is 1.45e45 erg/s against 1.86e43 injected).
Pass 1 agrees with the Monte Carlo (2.0e43 against 1.97e43 in 900 Å-2.5 µm);
the excess builds up over the electron-scattering passes (2.0 -> 2.58e43),
and output.fi_jes shows where: J of the passes / Monte Carlo J is 0.84-0.89
in the dense shell and 1.3-1.7 from the shock front outward (the 18 kK CSM).
So the 17% is the coupling of the scattering passes to the fixed-T CSM, not
the hot cells' emission.  Open.
