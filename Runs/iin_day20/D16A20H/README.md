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

## Spurious He I 3889, C III 4647-51, He II 4686: trapped radiation (`in_nltex_jtrap`)

Where the lines form (`Tools/nltex_line_cells.py`, `Tools/nltex_ion_lte.py`
on the state of 20 iterations): C III 4650 comes ~70% from ejecta cells 9-22,
the rest from cells 58-59; He II 4686 ~35% from the ejecta and ~55% from the
hot cells 59-60 (He II n = 4 in cell 59 is 26 times its Case-B value,
collisional pumping at 25.7 kK); He I 3889 + H8 from the dense shell (57-59);
the CSM gives < 2%. In the ejecta the Monte Carlo J is 0.02-0.3 B(T_e) in
every band, so C III is 20 times and He I 60 times its LTE fraction and He III
0.25 against an LTE 0.83. These cells have τ_es v/c > 1 (τ_es ≈ 1200 at the
centre): the radiation is trapped, and with T held fixed (as in CMFGEN) the
diffusion limit is J = B(T_e). A steady-state Monte Carlo cannot hold that
radiation (its packets escape in one flight time), so its J there is the
leak, not the field.

`in_nltex_jtrap = x0` uses in the statistical equilibrium
J = (1 - w) J_MC + w B(T_e), w = 1 - exp(-(x/x0)²), x = τ_es v/c from the
outer edge (bound-bound and bound-free; the ALI is off where w > 10⁻³).
x0 = 1: w > 0.5 in cells 1-24, > 0.1 in cells 1-32.
A hard switch at x = 1 (first version) left a jump at the threshold (C IV
4.5e-2 in cell 23, 1.9e-4 in cell 24); with the smooth weight the ion
fractions run 4.6e-2, 9.5e-3, 1.8e-3, 8.6e-4 through cells 23-26. The weight
1 - exp(-x/x0) (second version) leaked w ≈ 0.1 into the dense shell and the
hot cells and raised He II 4686 back to 1.19: the squared form has no tail.

`in_fi_hotscale = t`: the hot cells of the hybrid emit in the formal
integral the share of their fixed-T emissivity that the Monte Carlo
injects. Their absorption is killed, so the injection is all the power they
have: this is energy conservation per hot cell, not a free scale (pass 1
of the full-range check above agrees with the Monte Carlo: 2.0e43 against
1.97e43 erg/s).

Peak / continuum, all spectra smoothed to 8 Å FWHM (`Tools/obs/iin_lines.py`;
narrow Hα: minimum and peak within ±600 km/s over the continuum at
1500-2500 km/s); L: formal integral 3600-7000 Å [erg/s]:

| spectrum | He I 3889+H8 | C III 4650 | He II 4686 | He I 5876 | Hα | narrow Hα min / peak | L |
|---|---|---|---|---|---|---|---|
| CMFGEN Fig. 5 | 1.016 | 0.997 | 1.003 | 1.022 | 1.051 | (not resolved) | |
| SN 1998S +20 d | | 1.043 | 1.041 | 1.038 | 1.097 | 0.888 / 1.257 | |
| SN 1998S +29 d | 1.023 | 1.057 | 1.063 | 1.018 | 1.053 | 0.876 / 1.107 | |
| before (20 it.) | 1.116 | 1.273 | 1.258 | 1.005 | 1.359 | 1.138 / 1.571 | 6.31e42 |
| jtrap, hard switch | 1.084 | 1.246 | 1.228 | | 1.286 | | 6.51e42 |
| jtrap hard + hotscale | 1.085 | 1.108 | 1.080 | 1.007 | 1.254 | 1.087 / 1.603 | 6.41e42 |
| jtrap (smooth) + hotscale, 4 it. | 1.128 | 1.126 | 1.099 | 1.007 | 1.269 | 1.085 / 1.606 | 6.54e42 |
| **jtrap + hotscale, converged** | 1.164 | 1.096 | 1.090 | 1.009 | 1.298 | 1.109 / 1.636 | 6.62e42 |
| jtrap 1-exp(-x) + escale | 1.110 | 1.172 | 1.192 | | 1.341 | | 6.07e42 |
| jtrap (smooth) + escale | 1.143 | 1.078 | 1.096 | 1.015 | 1.354 | 1.143 / 1.795 | 5.74e42 |
| tkill 2.5e4 + hotscale | 1.155 | 0.962 | 1.047 | | 1.637 | | 3.74e42 |

The excess of C III / He II over the continuum falls from 27 / 26% to
10 / 9% in the converged state (CMFGEN: 0%, SN 1998S: 4%), the continuum
within 5% (the input file now sets both switches). He I 3889 + H8 (dense
shell) and Hα are about 15 and 25% above CMFGEN still. "Converged": 4 + 8
iterations with the ALI fix below (comoving line grid); over the last 8 the
median largest change per cell falls 0.10, 0.088, 0.076, 0.062, 0.066,
0.046, 0.042, the maximum 2.8 to 0.54. Against the 4-iteration state C III
and He II fall a further 3 / 1%, while He I 3889 + H8 and Hα rise by 3%:
the early numbers were not converged, and the converged ones are the ones
to quote.

Negative results:
- `in_fi_escale` (every non-thermalized cell emits in the formal integral at
  most its Monte Carlo power, injection plus thermal absorption,
  `output.lumg_power`): the continuum falls by 10% (5.74e42) and Hα rises
  (1.354, the narrow peak 1.80): it is not energy-neutral on the continuum,
  so it stays off.
- `in_lumg_tkill = 2.5e4` (a sensitivity test, not a fix: no physical
  reason for the value): C III and He II go to 0.96 / 1.05 but the optical
  continuum collapses to 3.7e42 and Hα to 1.64.
- NLTE convergence with jtrap from the 20-iteration state: the median
  largest change per cell grew, 0.42, 0.98, 1.92 over iterations 2-4 (the
  hard switch: 13, 4.3, 0.92), carried by the cells of partial weight
  (24-33: changes of 2-20; the cells with w ≈ 1 moved by < 0.3). The ALI was
  off there, a plain lambda iteration on the Monte Carlo share of J. With
  the ALI kept and Λ* scaled by 1 - w (J = (1-w)(J_MC + Λ*ΔS) + w B) the
  median falls: 0.86, 0.44, 0.16 (cells 24-33: 0.6-1.1).

Narrow Hα: a structural limit of model A, not of the line physics. What
decides an absorption is the line source function against the intensity
behind the gas, not S/J: with I_c ≈ B(13.5 kK) at Hα, the CSM next to the
dense shell (cells 62-71, 18 kK, τ(Hα) 70-90) has S/I_c = 0.73-0.82, the
outer CSM (cells 75-87, τ 1-70) 0.2-0.5, so the outer CSM can absorb. At
the native 20 km/s spacing the narrow component is a blue-shifted emission
peak (1.63 at -100 to -140 km/s, the red side flat at 1.2: the receding CSM
hidden by the dense shell) with no trough: the CSM lies just outside the
shell (1.6-2.4e15 cm against 1.59e15), and its emission beyond the disc
fills the absorption of the small column in front of it. The narrow
absorption of SN 1998S (8 Å smoothing) has its minimum at -370 to -480 km/s,
depth 0.88; model A's CSM moves at 110-230 km/s and has no gas at those
velocities in front of the shell. A cooler CSM only raises its emission (the
sensitivity test below). A 1998S-like variant would need a more extended
CSM at about 400 km/s: a structural option for later, not built.

Sensitivity test (not a fix): the unshocked CSM (cells 62-120) at its
radiation temperature (12.3 kK at cell 62 to 4.2 kK at the edge, against
18.6-7.6 kK of the hydro model), 3 iterations from the jtrap state, then the
formal integral with hotscale. The narrow Hα gets worse, not better: minimum
1.147, peak 1.834 (1.085 / 1.606 with the hydro T), Hα 1.430 (1.269), the
lines and the continuum otherwise unchanged (6.55e42). A cooler CSM recombines
more and emits more Hα; the narrow absorption of SN 1998S is not a matter of
the CSM temperature in this model. The hydro T stays.

After the merge of csm-physics: the line table of the jtrap + hotscale state
with the comoving line grid (`in_fi_lgrid = t`, the default; 10 min) and
with each line's profile (`f`; 26 min): He I 3889 1.133 / 1.128, C III 1.129 /
1.126, He II 1.102 / 1.099, He I 5876 1.008 / 1.007, Hα 1.266 / 1.270,
L(3600-7000 Å) 6.509e42 / 6.535e42; the exact path reproduces the pre-merge
run to 1e-5.

## Where Hα and He I 3889 + H8 form: the formal integral by region

`in_fi_mask` (formal integral of the converged state with the lines of a
wavelength range taken out of a cell range; 5800-7200 and 3700-4100 Å, the
same range and rank count for each pair). Ejecta: cells 1-56; dense shell
and hot cells: 57-61; CSM: 62-120. Peak over continuum at 8 Å:

| lines taken out | Hα (6550-6580 Å) | He I 3889 + H8 (3885-3895 Å) |
|---|---|---|
| none | 1.305 | 1.088 |
| ejecta | 1.305 (spectrum within 0.17 %) | 1.087 |
| inner ejecta (1-32) | 1.305 | |
| shell + hot cells | 1.352 | 1.062 |
| shell, He only / H only | | 1.087 / 1.077 |
| CSM | 0.930 | 1.110 |
| all lines at 3600-4200 Å, all cells | | 1.019 |

(He I 3889 + H8 with the continuum windows of `Tools/obs/iin_lines.py`
since 92cbd3b, 3850-3870 and 3905-3920 Å; the first windows put H9 and
Ca II K into the continuum and read 1.040 on the spectrum without lines.
The CSM rows of a first version of this table, 0.890 and 1.198, came from
a diagnostic build that wrote the mask past the last cell, corrupting the
line tables; `in_fi_mask` clips the cell range.)

The ejecta are hidden behind the dense shell (optically thick) and add
nothing; the shell absorbs Hα (its broad P-Cygni trough, 0.90 at
-2000 km/s, matches SN 1998S's 0.90); the CSM makes all of Hα's emission
(without it Hα is an absorption, net -3.4e39 erg/s against +8.9e39).
Profile over the continuum at 8 Å, v = -2000 / -1000 / -300 / 0 / +300 /
+1000 km/s: CMFGEN 0.985 / 1.007 / 1.040 / 1.050 / 1.038 / 1.011, SN 1998S
+20 d 0.895 / 0.891 / 0.938 / 1.092 / 1.067 / 1.015, the model 0.900 /
0.959 / 1.182 / 1.290 / 1.128 / 1.045: the excess is the core (|v| < 600
km/s, FWHM 260 km/s, 1.67 at the native 20 km/s), not the broad line.
Against CMFGEN's vector Hα of model A at 20 d (their Fig. 6,
`../D16A20/modelA_halpha_cmfgen.npz`, its scale calibrated on Fig. 5 at
|v| = 800-5000 km/s, rms 0.004): CMFGEN's core is 1.14 native (1.11-1.20
for ±30 % in the scale) and 1.06 at 8 Å; at 40 Å the model is still 1.105
against 1.026. The core's line flux is 4-5 times CMFGEN's; not a matter
of resolution. The CSM is the paper's (their Fig. 3 at 20 d: dense to a
sharp edge at 2.4e15 cm, then an r^-2 wind; 233-150 km/s; their hydro T,
which CMFGEN also held fixed), so the difference is in the line physics
of the CSM, not open yet:
- In the CSM b2 = 3-7, b3 = 1.6-3, τ(Hα) = 70-90, S(Hα) ≈ 0.45 B(T_e);
  its net Hα (+1.2e40 erg/s) is a tenth of Case B for the same gas: thick
  line emission of the CSM outside the shell's disc, not over-recombination.
- Not the slow-cell line treatment: H and He with Sobolev resonances in the
  slow cells (`in_nltex_dopz = 3`, the code default; 4 iterations from the
  converged state) raise b2 and b3 of the CSM 1.4-1.9 times and Hα to 1.457
  (narrow peak 1.82), continuum and other lines unchanged (L 6.617e42):
  `dopz = 1` stays.
- Not the Lyα escape: line-centre τ(Lyα) to the edge of the dense CSM is
  0.8-1.9e3 (static escape ≈ 1e-4) against the Sobolev escape of the run
  ≈ 1e-3; a static treatment would trap Lyα more, as `dopz = 3` does.
- Not a weak Balmer continuum: the Monte Carlo J of the CSM at 3400-6000 Å
  is 1.6-2.8 times the diluted emergent continuum (τ_es of the CSM).
- Not the ejecta's H I: b3 = 0.92-0.95 in cells 40-56, Lyβ thick with
  S ≈ J ≈ 0.2 B, x(O I) ≤ 2e-6 (no Bowen overlap); and hidden anyway.

He I 3889 + H8 (1.088 against CMFGEN's 1.007 and SN 1998S's 1.013 with
the new windows; 1.070 before jtrap): 0.019 of it is the continuum under
the measure, the shell's He I contributes nothing, H8 0.011, the shell's
other lines 0.015, and the CSM absorbs 0.022.

Caveats of the narrow-range runs: their 12 electron-scattering passes do
not converge (L +33 % over the passes at 5800-7200 Å, -24 % at 3700-4100 Å;
the full range of the final formal integral changes by 0.2-0.3 % per pass
at the end); the peak/continuum agrees with the full range (Hα 1.305
against 1.298, He I 3889 1.166 against 1.164), so the pairs are relative
tests. The formal integral does not depend on the number of MPI ranks (the same
masked run on 1 and 3 ranks is bit-identical).


## Time evolution: 2 d, 20 d, 40 d against SN 1998S

The 20 d and 40 d rows are model A with old atoms and the hybrid lumg source. The 2 d analog is D16A02D: model A's 2 d structure with the slow-CSM density ×0.1 (between Chugai 2001 and Shivvers et al. 2015), L_bol 5e43 (Fassia et al. 2000), the T_e solve and `atoms_co2`; see its README. The earlier 2 d run on model A's own CSM (D16A02H) is kept for comparison. The values come from `Tools/obs/iin_evol.py`. Line columns are peak over continuum, and the colours are continuum flux ratios.

| epoch | B/V | R/V | C III 4650 | He II 4686 | He I 5876 | Hα |
|---|---|---|---|---|---|---|
| **model 2 d analog (D16A02D)** | 1.662 | 0.558* | 1.505 | 1.209 | 0.987 | 1.464 |
| model 2 d, model A's CSM (D16A02H, L_bol 2.75e43) | 1.702 | 0.498 | 1.099 | 1.149 | 1.082 | 2.635 |
| SN 1998S +5 d | 1.970 | 0.382 | 1.363 | 1.408 | 1.040 | 1.915 |
| CMFGEN 2 d | – | – | – | – | – | 1.210 |
| model 20 d (this run) | 1.534 | 0.499 | 1.096 | 1.090 | 1.009 | 1.298 |
| SN 1998S +20 d | 1.854 | 0.377 | 1.043 | 1.041 | 1.038 | 1.097 |
| CMFGEN 20 d | – | – | 0.997 | 1.003 | 1.022 | 1.051 |
| model 40 d (L_bol 1.24e43) | 1.336 | 0.613 | 1.019 | 1.036 | 0.997 | 1.098 |
| SN 1998S +31 d (latest) | 1.442 | 0.538 | 1.040 | 1.044 | 1.026 | 1.122 |

The model gets the direction of every trend right:
- the continuum reddens (B/V falls and R/V rises), mostly between 20 and 40 d;
- C III 4650 and He II 4686 fade to 1.02–1.04;
- Hα weakens monotonically.

At 40 d every line is within about 0.03 of 1998S +31 d. The continuum there is 7% too red in B/V and 14% high in R/V.

At 2 d, model A's own CSM puts the photosphere at 1.95e15 cm, and Hα is too strong (2.6–4.8 depending on L). With the slow CSM at 0.1 of model A's density (D16A02D), the photosphere moves to 1.13e15 cm. Hα drops to 1.46 against 1.92. C III and He II reach 1998S strength, within 0.2. The continuum is still too red: B/V is 1.66 against 1.97.

\* R/V at 2 d is not a continuum colour: the 6800–6900 Å window is in the electron-scattering wing of Hα, in the model and in 1998S alike.

**Caveats.**
- The 40 d model is not converged. After 16 iterations the median NLTE undamped change is 0.25, against a tolerance of 0.02. A continuation run is planned, and this row will be restated once it finishes.
- No 1998S spectrum exists at 40 d. The nearest is +31 d.
- The 2 d analog is not converged. After 16 iterations from a cold start the median NLTE change is 1.55, and B/V moved from 1.79 at iteration 8 to 1.66 at iteration 16.
- D16A02H's emergent L is 3.5 times CMFGEN's 7.6e42. That run is steady-state, so it cannot follow the declining shock luminosity.

## Lines against our local CMFGEN on the same structure

Our CMFGEN run on model A's structure (FIX_T, blanketed CMF lines,
`GLOBAL_LINE = BLANK`) against runH5's 12-pass spectrum.  EW and peak are
measured within ±60 Å of the line, against a linear continuum from ±80-120 Å;
a negative EW is net absorption:

| line | CMFGEN (local) | SuperLite D16A20H |
|---|---|---|
| Hα | EW 8.9 Å, peak 1.70 | EW 10.2 Å, peak 1.58 |
| Hβ | 2.4, 1.29 | -1.5, 1.26 |
| He I 5876 | 1.1, 1.11 | -4.0, 1.00 |
| He II 4686 | 1.5, 1.05 | 17.1, 1.27 |

With matched CMFGEN settings, Hα agrees: EW within 15 %, peak within 0.12.  The
"Hα core 4-5x CMFGEN" above came from the published Fig. 6 (peak 1.05).  Our
CMFGEN on the same structure gives a much stronger Hα than the published
model, so that gap is mostly a difference between the published CMFGEN setup
and ours, not SuperLite's H physics.  The real discrepancies are in helium:
He II 4686 is 11x CMFGEN's and He I 5876 is in absorption.

## Hα/Hβ/He I shell trough: physical bf balance

**Caveat: stale record.** The line table above (runH5) and the `iin_D16A20H` regression record both predate `in_nltex_jtrap` + `in_fi_hotscale` (34ca948). The committed `init/` (11f7013) is pre-jtrap too.

**Run used here.** 6 iterations from the converged jt6 state (model-states `iin/D16A20H_jt`), with the committed input.par, then the 12-pass FI.
- jt6's `output.nltex_jmc` was not yet on model-states (it is from 7b89e05 on). So the first iteration restarted from J = B(T_R), and the run did not converge: NLTE median 0.21-0.36.
- The numbers below are therefore indicative. They are to be rechecked on the jt6 FI that will replace the record.

**Lines.** Measured with the method of the table above (±60 Å, continuum ±80-120 Å):

| line | EW (Å), peak | local CMFGEN |
|---|---|---|
| Hα | 2.6, 1.55 | 8.9, 1.70 |
| Hβ | -5.7, 1.20 | 2.4, 1.29 |
| He I 5876 | -3.2, 1.01 | 1.1, 1.11 |

**Hα/Hβ broad trough.** Hα's peak is close to CMFGEN's, but a broad blue trough removes EW.
- Hα minimum 0.891 at -1560 to -1810 km/s; Hβ minimum 0.858 at -2097 km/s.
- EW over -5000 to -300 km/s: -5.0 Å (Hα) and -6.9 Å (Hβ).

**He I 5876.** It has two absorptions:
- a shallow broad trough, minimum 0.943 at -2150 km/s, EW about -3.3 Å;
- a narrow P-Cygni absorption, minimum 0.50 at -146 km/s, EW -0.8 Å against a ±300-450 km/s baseline.

The narrow component forms in the unshocked CSM: cells 62-75, 230-180 km/s, τ(5876) 0.7-17. Hα and Hβ have no narrow component (Hβ 0.95 at -164 km/s, EW -0.01 Å).

### Where the trough forms

`Tools/nltex_line_cells.py`: Sobolev τ per cell. Velocity edges are in km/s (the shell's velocity falls outward).

| cell | v edges | T_e (kK) | τ Hα | τ Hβ | τ 5876 | τ_es to the outer edge |
|---|---|---|---|---|---|---|
| 57 | 5028-4083 | 13.8 | 180 | 27 | 13 | 7.6 |
| 58 | 4083-3139 | 19.9 | 480 | 72 | 37 | 5.2 |
| 59 | 3139-2097 | 25.7 | 93 | 14 | 8.4 | 3.1 |
| 60 | 2097-700 | 50.6 | 0.73 | 0.11 | 0.006 | 2.3 |

The Hβ minimum sits on the 59/60 edge, at -2097 km/s. The Hα minimum sits just inside cell 60.

So the absorber is cell 59, plus the inner part of cell 60 in Hα only. The ejecta cells are in LTE (b = 1.00) and buried under τ_es > 500.

### Departure coefficients

`Tools/nltex_departure.py`; b is relative to the next ion's ground state.

| cell | b(H n=1) | b(n=2) | b(n=3) | Hα S/B(T_e) | b(He I 2³P) | b(3³D) |
|---|---|---|---|---|---|---|
| 57 | 2.9 | 1.10 | 0.87 | 0.75 | 0.99 | 0.93 |
| 58 | 6.9 | 4.3 | 1.69 | 0.30 | 4.2 | 1.9 |
| 59 | 16.7 | 10.2 | 3.18 | 0.21 | 11.8 | 3.6 |
| 60 | 991 | 22.8 | 5.9 | 0.11 | 49 | 5.9 |

The lower levels are overpopulated relative to the upper ones. So these hot cells have S_line ≪ B(T_e): the Hα T_S is 11-12 kK, against T_e of 20-50 kK. They sit in front of the continuum at τ_es 2-3 and absorb.

### What sets b3/b2: rates by channel

**Method (repeatable, no transport run).**
1. Run `Tools/cell_jtest` on the run directory: cells `59,60`, mode `fuv` with wl_max 1 (a dummy two-point `cmfj_<cell>.dat`, so that both solutions use the run's own J), then `dump <element> <state>`.
2. Set `SL_MAXIT=1 SL_DUMPIN=t`, so the flows are those at the saved populations.
3. To split the flows by channel, add a diagnostic to `nx_el_step` (nltexmod.f90) in the `nx_dump_st` branch. It should repeat the terms of `nx_el_matrix` for the dumped state, per partner state: gross in and out for collisional bb (n_e q), line radiative (with the β and incident J of the rates), radiative bf (Γ; n_e(α + α_st)), and collisional bf. This patch is not in the repository.

Rates in cell 59 (T_e 25.7 kK, n_e 3.0e11), per H particle [1/s]; shares are of the gross in / out:

| level | bf radiative | lines | collisions bb | main terms |
|---|---|---|---|---|
| H n=2 | 82 / 62 % | 16 / 34 % | 1 / 4 % | in: recombination 1.23e-2. Out: photoionization 9.2e-3; Lyα 1.7e-3 (Lyα absorption in only 2.7e-4, so Lyα is a net drain) |
| H n=3 | 67 / 51 % | 17 / 26 % | 15 / 21 % | Lyβ out 4.1e-4 (3.6 %). Γ_3 = 3.6e6 /s per atom; C_32 n_e = 9.7e4 against A_32 β_32 = 1.9e5 /s |
| He I 2³P | 41 / 32 % | 56 / 65 % | 3 / 3 % | in: recombination 9.0e-3. Out: photoionization 7.4e-3. 5876 net upward: 3.7e-3 up vs 2.7e-3 down |
| He I 3³D | 18 / 19 % | 57 / 54 % | 25 / 26 % | |

**The MC J against B(T_e) in cell 59.**
- Balmer edge: J/B 0.070, T_rad 9.9 kK.
- Paschen edge: J/B 0.245, T_rad 10.9 kK.
- He I edges: 2³P at 3425 Å, 3³D at about 8200 Å, so they sample the same two ratios.

If each level sits in its own photoionization balance, b_n ≈ B(T_e)/J at its edge. That gives b2 ≈ 14, b3 ≈ 4, b3/b2 ≈ 0.29 against the actual 0.31. For He I it gives b(2³P)/b(3³D) ≈ 3.5 against the actual 3.3.

**Cell 60 is line-dominated instead.**
- 80-94 % of the n=2 and n=3 budgets are line rates.
- Lyα (β 0.028, J 0.16 S) is 64 % of n=2's outflow, and Lyβ is 25 % of n=3's.
- But cell 60 is thin in Hβ and He I.

### Alternatives ruled out

- **Lyα trapping feeding n=2:** no. Lyα is a net drain of n=2.
- **Lyβ escape (Sobolev β in a thin cell):** no. β_Lyβ/β_Lyα is 6.5 (cell 59) and 5.9 (cell 60), against the fλ ratio of 6.2. Lyβ is 3.6 % of n=3's outflow in cell 59.
- **2-3 collisions too weak:** only partly. They are half the radiative 3→2 rate, but both are 1/20 of Γ_3.
- **jtrap:** no. w = 1 − exp(−(τ_es v/c)²) is 7e-4 (cell 59) and 1.2e-4 (cell 60), below the 1e-3 switch, and cell_jtest (which has no jtrap) reproduces b3/b2.

### Result

The trough is the bound-free balance of the excited levels in hot shock cells (T_e 26-50 kK, held at those values with injected power) under a continuum of T_rad 10-11 kK. Given that T_e and J, it is physical.

Its strength therefore depends on how thin and how hot cells 59-60 are. CMFGEN on the same structure (FIX_T) should behave the same unless:
- its J at the shell is closer to B(T_e), or
- its grid does not resolve these 6.7e12 cm cells. Smoothing T_e towards 14-20 kK would give b3/b2 of 0.4-0.8.

CMFGEN's populations of that run are lost, so it cannot be checked here. Whether observed spectra show the trough is a question for the 1998S comparison.
