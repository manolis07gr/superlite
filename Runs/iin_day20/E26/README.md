# E26: the third Icn epoch (SN 2019hgp +26 d)

The stratified he12p0 dense shell of D22U12S, taken forward in time. Graded D (agreement with the
observed spectra of SN 2019hgp at +22, +23 and +26 d) and E (time evolution of the Icn analog). There is
no CMFGEN epoch for it: Dessart et al. (2022) published one he12p0 spectrum (Fig. 8, D22U12S's), so
this epoch has no C grade.

## Structure, power and run

- **Epoch.** The Icn epochs follow r ∝ t_obs with no offset. E06 (r × 0.6) is the +9/+14 d analog and
  D22U12S (r × 1) is closest to +14/+22 d, so +26 d is r × 1.3.
- **Structure.** D22U12S's structure rebuilt at t × 1.3 rather than rescaled. With D22U12S's README
  arguments the builder reproduces its input.str byte for byte, so only these arguments change:

      Tools/ibn_cds_reference.py <dir> --t 225.694444 --mcds 5.32 --mej 1e-4 --mdot 1e-5 \
        --power 0.75e42 --decay 5.072e41 --comp ../D22U12N/he12p0_uni.comp --comp-csm --dvpow 50 \
        --comp-profile ../D22U12S/he12p0_strat.prof --decay-col co56

- **Density.** The shell and the ejecta keep their mass and velocities, so their density falls as
  t⁻³ (× 0.455 in cells 1–52). The CSM is the wind density Mdot/(4π r² v_w) at the new radii (× 0.592,
  ρ ∝ r⁻²): the shell has moved into a stationary wind. The composition is unchanged.
- **Consistency.**
  - The wind swept up between 3.0 and 3.9e15 cm is ~5e-6 Msun against the shell's 5.32 Msun, so the
    shell coasts at the same speed and mass.
  - The deposited power is not that wind's shock power: ½ (Mdot/v_w) v³ = 4e37 erg/s. As in Dessart+22
    it is an input, set here from the observed decline.
- **Power.** There is no 2019hgp photometry locally. The median F_λ of the spectra at 5300–5900 Å
  (rest; slit losses not calibrated) is 3.2e-17 at +22 d (Keck LRIS), 2.9e-17 at +23 d (P200 DBSP) and
  1.6e-17 at +26 d (Keck LRIS), so +26/+22 ≈ 0.50. The drop from +9 to +22 d (× 0.40) roughly matches E06
  → D22U12S (L 1.01e43 → 2.53e42). So:
  - L_bol = 0.5 × 2.5256e42 = 1.2572e42 erg/s;
  - shock power 0.75e42 plus ⁵⁶Co decay 5.072e41 (D22U12S's × exp(−4/111.3));
  - the lum column is cumulative, with outer value = `in_L_bol`, and the run logs no outer-cell warning;
  - uncertainty about ±30 % (slit losses).
- **Run.** Warm start from D22U12S's `re2_u12s_b` state by exterior mass (1.061e34 g in both), with
  its input.par (esrates recipe) and `in_L_bol` = 1.2572e42.
  - `e26_u12s`: 7 Monte Carlo iterations. The 8th was lost to a container restart.
  - `e26_u12s_b`: 4 more iterations from that state.
  - Then the FI-only record (esrates t, `in_fi_nes = 0`, no re-solve, 1000–25000 Å).
- **Convergence.** The MC bands move ≤ 0.6 % over iterations 9–11 and the median undamped change is
  0.15–0.16. FI/MC L is 1.059, and the FI bands are within 1 % of the MC's. Records: `icn_E26`,
  `icn_E26_mc` (`Tools/regress/README.md`).

## Against SN 2019hgp

Obs/model band medians, normalised over 5300–5900 Å, R = 300 (bands 3700–4500 / 4500–5300 /
6200–7000 / 7000–8000 / 8000–9000 Å):

| spectrum | E26 | D22U12S |
|---|---|---|
| +22 d Keck LRIS | 1.10 1.00 1.69 1.33 1.66 | 0.93 0.94 1.18 1.16 1.38 |
| +23 d P200 DBSP | 0.91 0.88 1.65 1.34 1.42 | 0.77 0.83 1.17 1.18 1.09 |
| +26 d Keck LRIS | 1.14 1.09 1.62 1.35 1.66 | 0.97 1.02 1.11 1.20 1.44 |

In the three red bands obs/model is 1.33–1.69 for E26, against 1.09–1.44 for D22U12S. These ratios mix
continuum and lines, and the normalisation band carries much of E26's line emission. Split by a running
10 % quantile continuum (±250 Å, R = 300), 5300–5900 Å is 34 % line flux in E26 (He I 5876, C III 5696),
22 % in D22U12S and 19–22 % in the data. The red bands hold 30–40 % line flux in E26, 18–23 % in D22U12S
and 9–29 % in the data. Continuum against continuum, E26 is only slightly bluer than D22U12S
(6200–7000 / 5300–5900: 0.79 against 0.84). Most of its bluer band ratios come from the line flux in the
normalisation band. `Tools/obs/icn_obs.py` prints these continuum-only ratios next to the bands.

The spectra are not flux-calibrated to the photometry. Reference: the LT griz photometry of Gal-Yam et
al. (2022, Nature 601, 201, Supplementary Table 1), MJD 58663.90–58670.91, interpolated in time. It is
not in the repository. `icn_obs.py` reads a local copy (`/home/user/obs/2019hgp_LT_griz.txt`) and SDSS
filter curves, if present. Synthetic SDSS colours of the dereddened spectra differ from it as follows:
the +22 d Keck and +23 d P200 spectra are 0.1–0.3 mag too red (r − z at +22 d, g − r at +23 d), and the
+26 d Keck spectrum agrees to within 0.1 mag. So the band table overstates the misfit at +22–23 d.

Synthetic colours of the models (AB, observed frame, z = 0.0641):

| model | g − r | r − i | r − z |
|---|---|---|---|
| E26 | 0.22 | −0.09 | 0.27 |
| E26s | 0.30 | −0.09 | 0.29 |
| D22U12S | 0.24 | −0.04 | 0.24 |
| CMFGEN he12p0 (Dessart et al. 2022, Fig. 8) | 0.20 | −0.23 | 0.05 |

Against the photometry, the SuperLite models match g − r to ±0.1 mag but are 0.15–0.22 mag too blue in
r − i at both epochs. In r − z they are 0.05–0.10 mag too blue at +22 d and 0.3 mag at +26 d. The
photometry reddens from +22 to +26 d in g − r (+0.17) and r − z (+0.27), and only weakly in r − i. The
two Keck spectra alone do not show this, because the +22 d spectrum is itself too red.

The red deficit is shared with CMFGEN. he12p0 is bluer still: r − i 0.19 mag bluer than D22U12S, and its
continuum-only obs/model in the red bands at +22 d is 1.52–1.99, against 1.24–1.57 for E26. So the
deficit is a limitation of the D22-type structure and setup, not a gap in SuperLite's physics.

Host dust does not explain the r − i deficit. Gal-Yam et al. assume no host extinction and allow up to
E(B − V) ≈ 0.15. With CCM89 and R_V = 3.1, E(B − V) = 0.1 reddens g − r by 0.12 mag and r − i by
0.06 mag. Removing 0.2 mag in r − i would take E(B − V) ≈ 0.3 and redden g − r by 0.35 mag, which the
data rule out.

## Lines and ionization

`Tools/icn_lines.py`'s definition: R = 300, continuum C = 10 % quantile within ±250 Å, window = the
components ± 2150 km/s.

| line | E26 ∫F [erg/s] | E26 ∫(F − C) | E26 EW [Å] | D22U12S ∫F | D22U12S ∫(F − C) | D22U12S EW [Å] |
|---|---|---|---|---|---|---|
| C II 6580 | 1.11e40 | 4.2e39 | 60.6 | 2.42e40 | 7.4e39 | 43.4 |
| C II 7234 window | 1.19e40 | 4.6e39 | 68.1 | 2.22e40 | 5.0e39 | 31.4 |
| O I 7774 | 2.39e40 | 1.57e40 | 216.4 | 3.12e40 | 1.32e40 | 83.3 |
| O I 8446 | 1.78e40 | 7.7e39 | 90.7 | 2.76e40 | 8.2e39 | 51.2 |
| 9234 window | 2.26e40 | 1.31e40 | 219.3 | 3.51e40 | 1.58e40 | 131.1 |
| He I 5876 | 9.5e39 | 2.8e39 | 34.3 | 1.95e40 | 2.8e39 | 13.7 |
| He I 6678 | 8.2e39 | 1.7e39 | 25.0 | 1.81e40 | 1.9e39 | 10.9 |
| He I 7065 | 6.9e39 | 2e38 | 3.0 | 1.60e40 | −7e37 | −0.4 |

With L halved, the line fluxes ∫(F − C) fall less than the continuum. O I 7774 even rises. So the EWs
grow by ×1.4–2.6 (C II 6580 43 → 61 Å, O I 7774 83 → 216 Å). The regression windows
(`regress_analogs`, ±60 Å, linear continuum) give other values (C II 6580 −21 Å). Use the table above
for line strengths.

Ionization in the shell (cells 25–41, the same velocities in both):
- n_e falls to × 0.40–0.48 and T_e by 40–600 K (cell 33: 7934 → 7324 K).
- Carbon stays C II. C III/C II changes by × 0.8–0.95 in cells 29–41 (cell 33: 2.8e-4 → 2.3e-4); only
  the inner edge, cell 25, rises (× 1.9).
- C I grows at the outer edge (cell 41: C II 0.979 → 0.934).
- He stays He I (He II/He 3e-3 at cell 33).
- So the lower n_e does not shift carbon to C III: the cooler gas compensates.

## Brackets: decelerated shell (E26s) and lower power (E26L)

Two experiments, not records, to separate the two levers of E26 (larger radius, lower L). Each ran
8 MC iterations from E26's final state, then the FI-only spectrum (1000–25000 Å).

- **E26s.** All velocities × 0.8846 at E26's epoch: radii × 1.15 instead of × 1.3, shell at 1769 km/s,
  shell density × 0.658 of D22U12S's, the same mass and composition, the same L 1.2572e42. A
  decelerated shell needs swept-up mass or pressure that the D22-type setup does not model. E26s is
  a phenomenological bracket, not a consistent structure.
- **E26L.** E26's structure with L_bol 0.9e42: power 3.928e41 plus decay 5.072e41. The input differs
  from E26's only in the luminosity column.

Obs/model band medians at +22 d Keck (bands as above), synthetic colours, and the 5300–5900 Å line share:

| model | bands | g − r | r − i | r − z | line share 5300–5900 |
|---|---|---|---|---|---|
| D22U12S | 0.93 0.94 1.18 1.16 1.38 | 0.24 | −0.04 | 0.24 | 22 % |
| E26s | 1.15 1.01 1.57 1.25 1.51 | 0.30 | −0.09 | 0.29 | 31 % |
| E26 | 1.10 1.00 1.69 1.33 1.66 | 0.22 | −0.09 | 0.27 | 34 % |
| E26L | 1.24 1.04 1.69 1.36 1.87 | 0.31 | −0.13 | 0.25 | 35 % |

- **E26s** moves the red bands about 15–25 % of the way back toward D22U12S, and its r − i is unchanged.
- **E26L** is 260–540 K cooler than E26 in cells 29–45 (cell 33: 7324 → 6787 K). Its red bands, r − i and
  O I 8446 (EW 156 against 91 Å) go further from the data, and g − r reddens by 0.09 mag.
- Neither lever closes the r − i deficit. Lower power widens it, and so does the lower density of
  E26 (D22U12S is the reddest of the four). The deficit is shared with CMFGEN he12p0 (see above).
