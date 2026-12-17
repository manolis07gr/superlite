# D22U12S: the he12p0 dense shell with a stratified composition (approximate)

D22U12N with the uniform composition replaced by the stratified he12p0 ejecta. The seven main
shells of Dessart et al. (2021, arXiv:2109.12350, Table A.13: Fe/He, Si/S, O/Si, O/Ne/Mg, O/C,
O/C/He, C/He/O; 0.114 ... 0.143 Msun) are laid out in Lagrangian mass and mixed with a boxcar of
0.06 M_ej four times, as Dessart+22 (arXiv:2111.13360, Sect. 4.1) do. The profile is then mapped
into the Gaussian shell. Each element mass is scaled to the uniform twin's, so only the
stratification changes; the factors are C 1.006, O 1.004, Fe 1.005, Co 0.894, Ni 1.242, Na 0.129
(the uniform twin set Na = 1e-3 O). The decay power follows the 56Co. Approximate: the Ertl+20
profiles themselves are not public, so the shells are uniform before the mixing.

Made with

    Tools/dessart/he12p0_strat_profile.py he12p0_strat.prof --match ../D22U12N/input.str
    Tools/ibn_cds_reference.py <dir> --t 173.611111 --mcds 5.32 --mej 1e-4 --mdot 1e-5 \
      --power 2e42 --decay 5.2563e41 --comp ../D22U12N/he12p0_uni.comp --comp-csm --dvpow 50 \
      --comp-profile he12p0_strat.prof --decay-col co56

Where the power is deposited (1930–2020 km/s) the shell is O/Ne/Mg (O 0.65, Ne 0.26, C 0.06,
Fe 7.7e-4, Co 1.6e-4: ~15 times less Fe group than the uniform twin); outside 2030 km/s it is
C-rich (C 0.38–0.47, O 0.28–0.51, He 0.03–0.14); the Fe group sits below 1880 km/s.
Run: warm start from the U12T14 state of D22U12N, input.par as U12T14's.
12 iterations; formal integral as U12T14's (3400–9800 Å).

## Results

Measured with `Tools/icn_lines.py`: peak and EW within each line's own extent (±2150 km/s, R = 300).

| | 4650 | C III 5696 | C IV 5801 | "C II 6580" | "C II 7234" | O I 7774 | O I 8446 | 9234 |
|---|---|---|---|---|---|---|---|---|
| peak CMFGEN | 1.25 | 1.33 | 1.13 | 2.25 | 3.03 | 2.46 | 1.82 | 2.71 |
| peak U12T14 (uniform) | 1.67 | 1.20 | 1.25 | 1.81 | 1.72 | 1.68 | 1.53 | 1.64 |
| peak D22U12S (atoms_co2, reference) | 1.61 | 1.21 | 1.17 | 1.73 | 2.29 | 1.89 | 1.48 | 2.09 |
| peak D22U12S (old atoms_co) | 1.61 | 1.21 | 1.17 | 1.74 | 2.27 | 1.89 | 1.47 | 2.12 |
| EW [Å] CMFGEN | 7.9 | 14.9 | 3.9 | 82 | 166 | 86 | 87 | 195 |
| EW U12T14 | 35.3 | 7.9 | 9.7 | 52 | 32 | 62 | 43 | 61 |
| EW D22U12S (atoms_co2, reference) | 32.7 | 6.3 | 7.4 | 44 | 36 | 77 | 49 | 121 |
| EW D22U12S (old atoms_co) | 32.5 | 6.4 | 7.4 | 45 | 36 | 77 | 48 | 123 |

Bands (5500–6500 Å = 1), relative to CMFGEN, 3500–4000 ... 8500–9500 Å:
U12T14 0.96 0.81 0.87 0.87 1.00 1.00 1.07 0.98; D22U12S 1.19 0.91 0.83 0.85 1.00 1.09 1.13 1.03 (atoms_co: 1.12 1.02 in the last two).

The heated zone is about 1000 K hotter: T_e at cell 33 is 7960 K against 6900 K in U12T14. It holds
~15× less Fe group, which made ~80 % of the collisional cooling excess over CMFGEN found in D22U12N.
Fe III/Fe rises from 0.10 to 0.22. C III/C stays at ~1.4e-4.

C II is still almost absent. With the carbon lines masked in the formal integral (6520–6640 and
7150–7300 Å), C II's own EW is 1.2 Å at 6580 and 0.7 Å at 7234 (U12T14: 0.8 and 0.8). The escaping
Sobolev emission in 7231/7236/7237 falls from 3.7e38 to 2.6e38 erg/s, because C is only 6 % by mass
where the power goes in. Its emission moves outwards to cells 35–36 (C-rich, 2030–2045 km/s).

The features grow from other lines:
- "7234": O I 7254 (τ ≈ 7 in cell 33) and Ti II 7217 dominate the range.
- 9234: Mg II 9218/9244 (τ 7300/3700 in cell 33, up from 2000/1000) and O I 9263–9266 in the
  O/Ne/Mg zone; the EW doubles.
- O I 7774 rises by a quarter.

So the stratification brings T and the oxygen and magnesium lines closer to CMFGEN, but it does not
make the C II lines. Whatever makes CMFGEN's 6580/7234 does not come from the composition layout.

Obs/model band medians (`Tools/obs/icn_obs.py`, normalised over 5300–5900 Å), CMFGEN / U12T14 / D22U12S:

| spectrum | 3700–4500 | 4500–5300 | 6200–7000 | 7000–8000 | 8000–9000 |
|---|---|---|---|---|---|
| 2019hgp +4 d | 1.65/1.83/1.68 | 1.02/1.05/1.15 | 1.02/0.85/0.91 | 0.63/0.65/0.61 | 0.48/0.41/0.44 |
| 2019hgp +9 d | 1.42/1.63/1.47 | 0.93/0.97/1.05 | 1.13/0.97/1.01 | 0.86/0.84/0.80 | 0.51/0.49/0.52 |
| 2019hgp +22 d | 0.97/1.08/0.99 | 0.84/0.88/0.96 | 1.49/1.21/1.30 | 1.24/1.28/1.22 | 1.54/1.41/1.47 |
| 2021csp +5 d | 1.61/1.72/1.61 | 0.96/0.99/1.11 | 0.85/0.75/0.74 | 0.58/0.55/0.54 | 0.50/0.44/0.47 |
| 2021csp +14 d | 1.32/1.44/1.31 | 0.96/1.02/1.12 | 1.26/1.09/1.09 | 0.95/0.95/0.91 | 1.00/0.93/0.97 |

Against the observations, D22U12S is about as close as CMFGEN in the blue. It is still 10–20 % short
of the red band (6200–7000 Å), the C II 6580 region.

**Atom set.** D22U12S is the Icn reference twin and runs on `atoms_co2` (fixed converter, e4217dd).
It was first run on `atoms_co`, made before the fix. That set fills the spin-forbidden gap of C II
2s2p² ⁴P and gives α(C III→C II) = 2.3e-11 at 7 kK, 4× too high (atoms_co2: 5.3e-12). The rerun
(10 iterations on atoms_co2 from the atoms_co state, then the StratA formal integral) changes little:
- C III/C doubles (cell 33: 1.4e-4 → 2.8e-4), as the lower α predicts. C stays > 99 % C II through
  the line-forming cells 25–41, so the C II lines cannot change: 6580 EW 45 → 44 Å, 7234 36 → 36 Å.
  The C-masked own-EW runs were not repeated for that reason.
- T_e at cell 33 7962 → 8000 K; Fe III/Fe 0.22 → 0.27; O I/O 0.042 → 0.031.
- Line peaks change by ≤ 0.03 and EWs by ≤ 2 Å (9234: 123 → 121 Å).
- Obs/model band medians change by ≤ 0.04 (most by 0.01–0.02). The table above is from the atoms_co
  run; with atoms_co2 the 6200–7000 Å column is 0.90 / 0.99 / 1.28 / 0.73 / 1.07.

## Low-T dielectronic recombination (C III→C II, O II→O I)

SuperLite has no explicit DR. Recombination is the Milne sum over the model atom's levels, so DR enters only
through resonances in the OP cross-sections. The local CMFGEN comparison runs had `[DIE_*] = F` to match.
Milne totals of atoms_co2 (`milne.py`-style integration; H I gives 4.10e-13 at 10⁴ K, Case A 4.18e-13),
against the Badnell fits (Strathclyde tables, 2023; M = 1):

| | T [K] | SuperLite atom | Badnell RR | Badnell DR | Badnell total |
|---|---|---|---|---|---|
| C III→C II | 7000 | 5.3e-12 | 3.1e-12 | 5.2e-12 | 8.3e-12 |
| | 8000 | 4.7e-12 | 2.9e-12 | 4.8e-12 | 7.7e-12 |
| | 10000 | 3.9e-12 | 2.5e-12 | 4.3e-12 | 6.8e-12 |
| O II→O I | 7000 | 4.2e-13 | 3.5e-13 | 0.8e-13 | 4.3e-13 |
| | 10000 | 3.9e-13 | 2.7e-13 | 0.8e-13 | 3.5e-13 |

- **Carbon: a gap.** The atom gives 60–65 % of the Badnell total at 7–10 kK, about 3e-12 short, i.e.
  ~60 % of the low-T DR is missing. The 2s2p(³P°)nl resonances that carry it lie above the C III limit
  (CMFGEN's `auto_data`, 14 autoionizing terms). The C II 3s/3p/3d cross-sections in the atom have no
  near-threshold resonances; their recombination is pure RR.
- **Oxygen: no gap.** O I matches the Badnell total within 2–10 %. DR is 20 % of the total and is covered
  by the OP cross-sections.

**Expected effect on 6580/7234: small.**
- In ionization equilibrium the total recombination flux equals the ionization rate, whatever α is. A 1.6×
  larger α lowers C III/C II by 1.6× but does not raise the recombination input into C II.
- DR only changes which C II levels that input reaches. Recombination supplies 6 % of C II 3d's
  population flow (cell 33; 74 % is non-thermal excitation from the ground).
- So adding DR redistributes a few per cent of the 3d feeding and cannot close the ~100× gap in C II's own
  EW. It is still a real physics gap, worth adding for C II (DR through the autoionizing levels'
  stabilizing transitions, or a level-resolved DR source term scaled to Badnell's total).

## Iterated electron scattering in the formal integral (`in_fi_nes = 12`): a negative result

CMFGEN's `cmf_u12s` has a deeper Ca II IR absorption than D22U12S, and CMFGEN's observer spectrum
scatters incoherently. So the FI-only spectrum of `re2_u12s_b` was rerun with `in_fi_nes = 12`
(`in_fi_nesdv = 60`), otherwise the record FI (3400–9800 Å, dv 10 km/s). The iterated J ends within
2–7 % of the input J.

Ca II IR, 20 Å bin means of L_λ [1e38 erg/s/Å]:

| Å | 8520 | 8540 | 8560 | 8580 | 8600 | 8620 |
|---|---|---|---|---|---|---|
| record (nes 0) | 1.99 | 1.76 | 1.53 | 1.49 | 1.61 | 1.74 |
| nes 12 | 1.98 | 1.76 | 1.51 | 1.47 | 1.59 | 1.74 |
| CMFGEN | 1.70 | 1.24 | 0.84 | 0.66 | 1.10 | 1.82 |

The trough changes by ≤ 1.5 % and its blue edge does not move. CMFGEN's floor stays 2.2 times lower,
so the incoherent scattering of the formal solution does not make CMFGEN's trough.

Continuum-only obs/model ratios (`Tools/obs/icn_obs.py`), record → nes 12:

| spectrum | 3700–4500 | 4500–5300 | 6200–7000 | 7000–8000 | 8000–9000 |
|---|---|---|---|---|---|
| 2019hgp +4 d | 1.33 → 1.43 | 1.02 → 1.03 | 0.73 → 0.76 | 0.55 → 0.57 | 0.45 → 0.46 |
| 2019hgp +9 d | 1.20 → 1.28 | 0.96 → 0.97 | 0.77 → 0.80 | 0.70 → 0.73 | 0.39 → 0.40 |
| 2019hgp +22 d | 0.95 → 1.02 | 1.01 → 1.02 | 1.18 → 1.23 | 1.21 → 1.26 | 1.52 → 1.58 |
| 2021csp +5 d | 1.43 → 1.53 | 1.04 → 1.05 | 0.66 → 0.69 | 0.52 → 0.54 | 0.36 → 0.37 |
| 2021csp +14 d | 1.13 → 1.22 | 1.02 → 1.03 | 0.88 → 0.92 | 0.83 → 0.86 | 0.74 → 0.77 |

Relative to 5300–5900 Å, nes 12 makes the model about 7 % fainter at 3700–4500 Å and 3–4 % fainter
in the red.

Synthetic g − r, r − i, r − z (AB, observed frame): record 0.24, −0.04, 0.24; nes 12 0.27, −0.07,
0.19; CMFGEN 0.20, −0.23, 0.05. Against the LT photometry of SN 2019hgp (Gal-Yam et al. 2022), the
differences LT − model:
- +22 d: −0.13, +0.15, +0.09 (record) against −0.16, +0.18, +0.14 (nes 12).
- +26 d: +0.04, +0.17, +0.36 against +0.01, +0.21, +0.41.

nes 12 moves r − i and r − z by 0.03–0.05 mag towards CMFGEN, which is away from the data.

So the Icn record keeps `in_fi_nes = 0`.

## CMFGEN populations and an opaque core in the formal integral: two more negative results

Both runs are FI-only, with the record's FI inputs (`re2_u12s_fi`, nes 0). The bins are normalised
to 8250–8300 Å.

**CMFGEN populations.** Cells 28–47 (shell centres 2.856–3.354e15 cm) take the level populations
and n_e of `cmf_u12s`. CMFGEN's elements and ions are mapped onto SuperLite's states; T_e, masses
and J_MC are the record's. CMFGEN's populations are already close to SuperLite's, because that run
has SuperLite's ionization imposed: the median |log| per level is ≤ 0.16 dex for He, ≤ 0.15 for Ca
and ≤ 0.03 for C, O and Fe, and n_e is within 2.5 %. The spectrum equals the record to ≤ 0.6 % in
every bin.

**Opaque core.** In scratch copies of `input.str`, the state and the J file, the cavity cells 1–27
(to 1895 km/s, CMFGEN's RSTAR 1900 km/s), or 1–19 (to 1650 km/s), take mass × max(1, 10¹¹/n_e).
That gives τ_es ≈ 3.5 per cell, while each cell keeps the record's populations, T_e and J_MC; the
masses and exterior masses are rewritten consistently, so the warm start maps them exactly. The core
then scatters the cavity's J isotropically and occults the far side of the shell, which the record
sees through the near-empty cavity (n_e 2.5e5–9e5 cm⁻³ in cells 1–15, τ_es ≈ 0.2 in total).
Cells 25–27 are cool (6.4–6.6 kK), so in the 1–27 case their line opacity grows too.

| bin (Å) | 8340–8380 | 8540–8600 | 8570–8590 | 8720–8760 | 8820–8860 | 8950–9000 |
|---|---|---|---|---|---|---|
| record | 0.889 | 0.823 | 0.774 | 0.717 | 0.556 | 0.559 |
| CMFGEN populations | 0.886 | 0.818 | 0.770 | 0.714 | 0.553 | 0.556 |
| core to 1650 km/s | 0.894 | 0.828 | 0.777 | 0.727 | 0.568 | 0.577 |
| core to 1895 km/s | 0.889 | 0.817 | 0.767 | 0.715 | 0.556 | 0.567 |
| CMFGEN (flux-only pass) | 0.538 | 0.492 | 0.397 | 0.615 | 0.342 | 0.339 |

The core runs are 2–6 % brighter in absolute flux. The red sides of the isolated lines do not move
toward CMFGEN either. Line excess f/c − 1 over +400..+2200 km/s, as the core run's over the record's:
O I 7774 0.91–1.05 (CMFGEN 2.3–3.0), C II 6580 0.6–0.9 (CMFGEN 1.75–3.0); O I 9264, whose red excess
is near zero in the record, 0.74–1.08.

CMFGEN cannot run the converse test: `IB_METH HOLLOW` diverges on this grid. MOM_J_REL_V9 exceeds
its iteration count and comp_j_blank stops ("mean intensity blowing up") with N_TYPE N_ON_J, G_ONLY
and MIXED alike. The remedy CMFGEN suggests, a finer outer grid, would mean converging the model
again, which was not done.

So the inner boundary is not confirmed as the cause of CMFGEN's deeper red-side and Ca II
absorption. The populations agree, and so do the spectra on CMFGEN's populations, which leaves the
radiation field the two formal solutions use.

The 8820–8860 and 8950–9000 Å bins are not continuum. They hold the blueshifted absorption of Ca II
8914.5/8929.8 (4d–4f; Sobolev τ_max 11.6/16.6 in CMFGEN, 8.3/12.4 in SuperLite) and of the C I
9061–9078 multiplet (τ_max 478/373/277 in CMFGEN, up to 813 in SuperLite). Both codes have the
same depths there, but CMFGEN absorbs more deeply, as in Ca II 8542. In line-free windows CMFGEN's
flux is 0.86–0.89 of SuperLite's throughout 7300–9700 Å (7300–7500, 8000–8300, 9050–9300,
9500–9700 Å), so the continuum slopes agree. CMFGEN's OBSFLUX matches its own comoving-frame
16π²r²H at the outer depth to within 0–13 %.

### Continuum opacity, line lists and trapped-photon scattering: more negative results

- **Continuum opacity at 8000–9300 Å.** CMFGEN's level populations were combined with SuperLite's
  photoionization tables, which the converter evaluates from the same CMFGEN data, including the
  Opacity-Project resonances. Bound-free opacity is ≤ 1.6 % of electron scattering (O I, inner
  shell) and smooth across the window, free-free ~5 × 10⁻⁴. The shell's τ_es is 1.63 in SuperLite
  and 1.66 in CMFGEN, so the continuum is ≥ 98 % electron scattering in both. All of CMFGEN's
  `DIE_XzV` flags are off in `cmf_u12s`.
- **Line lists at 8000–9300 Å.** CMFGEN's shell has 847 lines with τ > 10⁻³. The largest
  Σ(1 − e^(−τ)) at 1900 km/s come from Fe II (41), O I (12), Co II (8), Ca II (7), C I (6) and
  Mg II (4). Every one of these lines is in SuperLite's atoms, with the same f, except 177 Fe II
  lines with gf < 10⁻³ from levels above 9. CMFGEN's own `GF_CUT`/`GF_LEV_CUT` drops those as well.
  The formal integral keeps every active line (τ > 10⁻⁴ somewhere) that is not negligible against
  the continuum in both opacity and emission (`in_fi_lcut`).
- **Trapped-photon electron scattering.** The formal integral adds the photons scattered out of thick
  lines by thermal electrons, as CMFGEN's `cmf_flux` does; CMFGEN's main-program OBSFLUX, the
  reference here, does not. In the record FI that term is 5.98e42 erg/s, summed over all
  wavelengths. An FI-only run with it off (`in_thm_thermal = f`, `u12s_notrap`) keeps the same
  line-cell pairs, Doppler widths and microturbulence. The trough bins change by ≤ 0.007 of the
  8250–8300 Å level, and 9050–9300 Å drops from 1.034 to 0.978 of it (CMFGEN 1.008). The red sides
  of O I 7774 and C II 6580 become shallower (×0.79 and ×0.86–0.91), away from CMFGEN. g − r,
  r − i and r − z move by +0.02, +0.01 and −0.01 mag.
- **Source function and line overlap.** CMFGEN's own run is self-consistent in these lines: the S
  from its populations equals its comoving J at line centre to within 0.1 % wherever τ ≳ 20 (Ca II
  8542 and 8662, τ 10²–10³; C I 9064/9065, τ 20–370). Its S/B(T_e) matches SuperLite's at the same
  velocities (C I 0.14–0.33 against 0.13–0.33; Ca II as T_ex above). Note: C I is listed in air in
  both codes' line lists (9061.4 Å) and Ca II in vacuum (8544.4 Å); the wavelengths derived from the
  level energies are vacuum, and both codes use those. Ca II dominates the line opacity around 8498,
  8542 and 8662 Å by 10³–10⁴. CMFGEN's median τ is 59, 524 and 299; the strongest Fe II and Co II
  lines within ±2000 km/s reach τ 0.3–0.9 (Co II 8693 Å 6.1 at one depth). SuperLite's formal
  integral sums all lines' Doppler profiles on one comoving grid per cell (`in_fi_lgrid`, 2.1 km/s)
  and integrates the total along the rays, so overlap is resolved in both codes.

Open: the line formation of the formal solution. The populations, τ, S, the continuum and the line
lists are verified to be the same in both codes, and still CMFGEN's thick-line absorption troughs
(Ca II IR, C I 9061, O I 7774 and C II 6580 on their red sides) are about twice as deep.

## Regression analog

`icn_D22U12S` in `Tools/regress/analogs.json` (`--lines icn`), with its Monte Carlo bands in
`icn_D22U12S_mc` (primary for the bands). Reference state: `tp_u12s2_on` (the atoms_co2 rerun with
`in_nltex_tecdest`) plus 8 iterations with `in_nltex_esrates = t` (`re2_u12s_b`: its
`output.nltex_state`, `output.nltex_jmc` and `output.nltex_jef`), `in_nltex_dir` = atoms_co2. To
check a change, rerun the fi-only spectrum from that state with `in_nltex_esrates = t`,
`in_fi_nes = 0` and no re-solve, and run `Tools/regress_analogs.py check icn_D22U12S
output.fi_spectrum`; for the Monte Carlo, run a chunk from the same state and check `icn_D22U12S_mc`
with `--mc`. The re-record's before/after is in `Tools/regress/README.md`.
