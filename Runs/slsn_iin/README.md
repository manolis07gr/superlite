# Superluminous SN IIn analog: SN 2010jl (plan)

## Structure: model X of Dessart, Audit & Hillier (2015)

Dessart, Audit & Hillier (2015, MNRAS 449, 4304; arXiv:1503.05463), Table 1, model X: the reference
interaction model they set up for SN 2010jl and compare with its spectra (their Fig. 12; Zhang et al. 2012).
- Ejecta: 9.8 Msun, 1e51 erg (V_max 9608 km/s). Density flat inside ~3000 km/s, ρ ∝ v⁻⁸ outside.
  The ejecta are 11.6 d old when the interaction starts.
- CSM: a 100 km/s wind of 0.1 Msun/yr inside 1e16 cm and 1e-3 Msun/yr out to 2e16 cm, 2.89 Msun in all.
- Composition (HERACLES): H 0.633, He 0.36564, Fe 0.00136.
- HERACLES (multi-group radiation hydro): L_bol peaks at 3.02e43 erg/s at 19.4 d after interaction
  onset; ∫L dt = 3.2e50 erg.

The radial structure comes from their **Fig. 5, 29.9 d after the onset of interaction** (41.5 d after
explosion). Fig. 5 shows T, V, ρ, the luminosity of the 8 groups, the opacities and the optical depth
against radius, as vector curves in the PDF, with the same layout as Fig. 3 of Dessart+16 that
D16A20 was built from. The text at this epoch gives R_phot ≈ 7e15 cm, an electron-scattering optical
depth of the CSM of ~15, and a diffusion time from the shock of ~35 d. The CDS is at ~2e15 cm (V ≈ 5000 km/s).
Their CMFGEN spectra of model X post-process these snapshots with T held at the HERACLES values.

Note on L: the brief asked for "~1e44". Model X, the 2010jl model, peaks at 3e43 erg/s, which matches 2010jl
(peak ~3e43 in the literature). The 1e44-class models of the paper (Xe3, Xe3m6, Xe10) are faster and more
massive interactions, not 2010jl. The twin takes model X's own L(r) at 29.9 d, ~1–2e43 erg/s.

## Setup: the conventions of the IIn twin D16A20 (Runs/iin_day20/D16A20)

- `Tools/dessart/` extraction of the vector curves (pdftocairo -svg; `pdf_vector_paths.py`), with a new
  calibration for this figure. Checks: total mass (9.8 + ~2.9 Msun, minus the CSM beyond the grid) and
  L(r) at the outer edge.
- `build_modelA.py`-style input.str: ~120 cells refined where ρ and V change fast. temp = HERACLES T,
  held (`in_tesolve = f`). lum = L(r), the sum of the groups (`in_srctype = 'lumg'`, `in_nt_lumg = 0`,
  as heat). Shock cells off (`in_shock_dvmin = 1e12`).
  The digitised groups sum to 2.72e43 erg/s because the brightest are clipped at the plot's 1e43
  axis limit; `in_L_bol` = 2.98e43 is the Fig. 3 light curve at 29.9 d. The lum column is scaled by
  1.096 to match it, so the injection keeps the digitised L(r) shape (chunk 1, run unscaled, put the
  missing 8.8 % into the outermost cell).
- Composition: uniform H 0.633, He 0.36564, with solar metals (Asplund et al. 2009) scaled into the rest,
  as D16A20. CMFGEN's model X had fewer metals; SuperLite keeps C–Fe, which lets the 2010jl metal lines
  be compared.
- input.par: D16A20H's, the converged form of the D16A20 setup (NLTE atoms H, He, C–Fe, Sobolev lines,
  `in_trn_tauddmc = 30`, `in_lumg_tkill = 3d4`, `in_nltex_jtrap = 1`, `in_fi_hotscale = t`). Atoms:
  atoms_co2 (converter e4217dd). X30 has the two cases those switches were made for: hot thin cells
  outside the CDS (cells 49–50, 38.7 kK) and trapped radiation in the ejecta (τ_es ≈ 870). Chunks 1–2
  (12 iterations) ran with plain D16A20 settings and stalled at a median population change of ~0.6 per
  iteration; chunk 3 on starts from their state with the D16A20H switches.
- Then a variable-T run (`in_tesolve = t`) from the converged fixed-T state, to see how the thermal
  balance differs from HERACLES's T.

## Observed spectrum

SN 2010jl in UGC 5189A, z = 0.0107, Milky Way E(B−V) = 0.027 (to check against NED and the reddening map).
Epoch: Dessart+15 count time from the onset of the interaction (the ejecta are 11.6 d old then), and
place 41.7 d at about Nov 18.2 UT (MJD 55518, the Patat et al. 2011 spectropolarimetry, "within a few
days"). The onset is then ~MJD 55476.5, near the first detection, and the 29.9 d snapshot is
~MJD 55506 (an earlier draft of this plan put it at 41.5 d after the onset, MJD 55516–55520). Public
WISeREP spectra nearby (local copies, not committed; all labelled "Uncalibrated"):
- LRIS, MJD 55505.7 (3300–7634 Å, t = 29.2 d): the main comparison in the blue and at Hα.
- DEIMOS, MJD 55507.7 (4428–9626 Å, t = 31.2 d): the red, and Hα at higher resolution.
- Kast 55515.6 (3436–10700 Å, t = 39.1 d) and 55530.5 (t = 54.0 d): the evolution.

`Tools/obs/sn2010jl_obs.py label=output.fi_spectrum ...` prints the band ratios (normalised over
5100–5400 Å; indicative, as the spectra are uncalibrated), peak, EW, FWHM and peak velocity of Hα, Hβ,
He I 5876 and Ca II 8542 against a local linear continuum, and Hα/Hβ, and plots the spectra and the Hα
profile. Observed at t = 29–31 d: Hα peak 4.0–5.6, EW 155–185 Å, FWHM 500–1050 km/s; Hβ EW ~30 Å;
He I 5876 EW ~9 Å; Hα/Hβ 3.6–4.0.

Measures: continuum shape (bands), EW, FWHM and the electron-scattering wings of Hα, Hα/Hβ, He I,
Ca II and Fe II. Also against their CMFGEN spectrum of model X near this epoch (their Fig. 11/12, 41.7 d)
if it can be digitized.

## Runs (2-h chunks)

1. X30 fixed T: ~10 iterations from scratch (D16A20 took ~20) in 2-h chunks, warm-started from the last
   state, then the formal integral at 3500–10000 Å.
2. X30T: variable T from X30 (`in_tesolve = t`; chunk 1 warm-starts from X30's last state with
   `PREV=<x30 dir>/c6 run_chunk.sh X30T <work> 1`). `in_lumg_tkill` and `in_fi_hotscale` cannot be used
   with the T solve and are off; `in_nltex_jtrap` stays, and since the T balance uses the same blended J,
   the trapped ejecta (J ≈ B(T_e)) keep close to their held T while the CSM finds its own.
   `in_te_zsolve = 2` (H and He re-solved at each trial T, the metals held): with all 12 elements
   re-solved (99), iteration 2's thermal balance ran for over 2 h (37 cells with unconverged trial
   populations) against 5 min for a fixed-T iteration, and the chunk was stopped.
   The lum column of X30T puts all the injection in the shock (cells 1–53, scaled by 1.227 to keep
   L_bol) and none in the CSM beyond it. In X30 the L(r) increments of cells 54–119 (5.5e42 erg/s,
   19 %: HERACLES's time-dependent release from the CSM plus digitisation steps) are re-emitted at the
   held T. With the T solve they became heat in thin cells, and the first X30T chunk (6 iterations)
   ran isolated cells to 50–67 kK among 10 kK neighbours (cells 90, 110–118); it was discarded.

## X30 results (fixed T, 29.9 d)

Convergence: chunks 1–2 (12 iterations, D16A20 settings) stalled at a median population change of ~0.6
per iteration; with the D16A20H switches (chunks 3–5, 22 iterations) the emitting cells (5–48, 90 % of
the emission) fell from 31 to 0.04–0.07, the Monte Carlo floor (D16A20H converged: 0.042). Chunk 6:
one iteration and the formal integral (3500–10000 Å). 15–21 cells per chunk hit the statistical
equilibrium iteration limit (mostly cells 13–36, in the ejecta).

Energy: 2.89e43 erg/s escapes (in_L_bol 2.98e43): 912–2000 Å 43 %, 2000–3500 Å 26 %, 3500–10000 Å
24 %, beyond 1 µm 6 %. M_B −18.63, M_V −18.75 against CMFGEN's −18.71 / −18.81, interpolated in
time from Dessart+15 Table 2, which gives B−V −0.12 against −0.10. T_bb from the 4800/8000 Å ratio,
the paper's method: 11.4 kK against CMFGEN's 10.8 kK at 20.8 d and 10.3 kK at 41.7 d.

Against CMFGEN's model X spectra: Fig. 11 digitised with `Tools/dessart/d15_fig11_extract.py`; each
curve is F/F(Hα peak), and the 29.9 d spectrum is interpolated from 20.8 and 41.7 d. The CMFGEN model
has only H, He and Fe atoms (paper §3.1). Continuum, X30/CMFGEN normalised over 5100–5400 Å:

| 3600–4000 | 4000–4500 | 4500–5000 | 5500–6300 | 6900–7500 | 7500–7900 Å |
|---|---|---|---|---|---|
| 0.95 | 0.95 | 0.98 | 0.99 | 1.04 | 0.94 |

Lines (`Tools/obs/sn2010jl_obs.py`, R = 1000, local linear continuum):

| | Hα peak / EW / FWHM | Hβ peak / EW | He I 5876 peak / EW | Hα/Hβ flux |
|---|---|---|---|---|
| X30 | 5.7 / 200 Å / 1270 km/s | 2.6 / 55 Å | 1.17 / 5.9 Å | 1.8 |
| CMFGEN 29.9 d (20.8–41.7) | 4.0 / 115 / 900 | 1.7 / 22 | 1.39 / 14 | 2.6 (2.6–3.1) |
| SN 2010jl LRIS 55505.7, DEIMOS 55507.7 | 4.0–5.6 / 155–185 / 520–1050 | 1.8–1.9 / 29–31 | 1.19–1.24 / 9–10 | 3.6–4.0 |

- The continuum agrees with CMFGEN to 1–6 %. Both are too blue for SN 2010jl: T_bb from the
  uncalibrated spectra is 6.8–7.4 kK, and obs/model is 1.5 at 6900–7500 Å for both codes. This is
  model X's temperature structure, not the transfer.
- The H lines are too strong against CMFGEN (Hα EW 1.7×, Hβ 2.5×), and the Balmer decrement is too
  flat (1.8 against 2.6; SN 2010jl 3.6–4.0). He I 5876 is too weak (0.4×). The Hα EW is close to
  SN 2010jl's, but the line is too broad (1270 km/s).
- Metal lines that CMFGEN's model cannot make (H, He and Fe atoms only): a broad feature at
  4600–4700 Å peaking at 4658 Å, the O II 4639–4676 multiplet from the dense shell (Sobolev τ 1–5 in
  cell 46, 18 kK) with a little C III 4647–51; Fe II / Ca II structure at 5000–5500 and 7300 Å.
  SN 2010jl shows no 4650 feature at this epoch. (A first reading called it C III; the C-free arm
  below shows that carbon adds almost nothing to it.)

Diagnosis (`Tools/nltex_departure.py` on the X30 state; the paper gives no CMFGEN populations):
- He⁺/He = 0.95–1.00 through the CSM (cells 52–120); He²⁺ only next to the CDS (21 % in cell 48,
  5 % in 52, 1 % in 56). H⁰/H 1e-7–2e-6. A weaker He I 5876 cannot come from too little He⁺.
- He I triplets are overpopulated, not depleted: b(2³S) = 20–700, b(2³P°) = 10–50 in the CSM.
- n = 2 of H: b₂ = 6–10 near the CDS, 40–200 at cells 76–92 (11–13 kK), b₂/b₁ ≈ 4–5 (J(Lyα) several
  B(T_e)). τ(Lyα) in the CSM 1e2–5e3. The local Lyα source is the 26 kK shock cell (45 %).
- Hα, Hβ and He I 5876 form mostly in cells 46–49 (dense shell and hot cells, 1800–4800 km/s); there
  the local Hβ emission exceeds Hα's.
- `in_nltex_jtrap` cannot cause this: its weight is 0.05 / 0.035 / 0.013 / 0.002 in cells 46–49.
- Caveat on the reference: a local CMFGEN line run on the D16A20 structure (coordinator's machine)
  matches SuperLite D16A20H in Hα (EW 8.9 vs 10.2 Å), while the published D16 figure has a weaker Hα.
  The published model X spectra may likewise understate Hα; the He lines are the firmer test (there
  He II 4686 was 11× too strong and He I 5876 in absorption in SuperLite).

FI-only side arms on the X30 state (`in_fi_only`; the base arm reproduces chunk 6's L to 5 digits),
checked with `Tools/regress_analogs.py` against `slsn_X30`:
- C at 1e-8 by mass: PASS, every measure within 0.3 % (C II 7234 −1.3 %, the largest change 5 % at
  7234.5 Å). Carbon is not behind any of the line differences with CMFGEN.
- `in_fi_hotscale = f`: PASS, unchanged to 0.1 %. The hot-cell scaling of the formal integral does
  nothing here, so it cannot cause the H and He line differences either.

## X30T results (variable T, 29.9 d)

Three chunks of 6 iterations from X30's state (the second X30T start, with injection in cells 1–53 only).
Not fully converged: the median population change fell from ~0.3 (chunks 1–2) to 0.17 at the end of
chunk 3 (X30 reached 0.04–0.07). T still moves by under 0.5 % per iteration, and ~30 cells end each
iteration at the statistical-equilibrium iteration limit. The numbers below are trends, not final values.

T (kK, end of chunk 3, with X30's held value in brackets):
- Inner ejecta: cells 20–25 at 21–22 (16–18).
- Dense shell: cells 47–49 at 17.8 / 24.1 / 33.4 (18.0 / 26.0 / 38.7).
- Shock cell 50: 59.6 (32.0). It carries 45 % of L_bol in 1.5e31 g, and without the 30 kK
  thermal-emission cap it can only cool by free-free emission and lines. It levelled off after ~12
  iterations.
- Cells 51–52, just outside the shock: 29.0 / 26.0 (19.0 / 18.9), still rising 0.3–0.4 kK per iteration.
- Outer CSM: 10.4 (8.2–9.8).

Lines (`Tools/obs/sn2010jl_obs.py`), X30 → X30T (observed LRIS/DEIMOS):

| Line | X30 → X30T | Observed |
|---|---|---|
| Hα EW (Å) | 200 → 231 | 154–185 |
| Hα FWHM (km/s) | 1270 → 1500 | 520–1050 |
| Hβ EW (Å) | 55 → 66 | 29–31 |
| He I 5876 EW (Å) | 5.9 → 14.4 | 9–10; CMFGEN model X 14.4 |
| Ca II 8542 EW (Å) | −1 → 15 | 1.5 |
| **Hα/Hβ flux** | **1.79 → 1.82** | **3.6–4.1**; CMFGEN 2.6 |

- **Variable T does not move the Balmer decrement.** The near-case-B ratio does not come from the
  held T.
- **He II 4686 more than doubles** (EW 4.3 → 11.0 Å in the regression measure). The hot shock cell
  ionises its neighbours: He²⁺/He in cells 51–53 is 0.77 / 0.60 / 0.23 against 0.09 / 0.05 / 0.04 in
  X30. This moves away from CMFGEN, as in D16A20, where SuperLite's 4686 is already 11× the local
  CMFGEN EW.

`regress_analogs.py check slsn_X30` on X30T fails, as expected for this experiment:
- bands +3 to +6 % and −3 to −5 %;
- L +14 %;
- Hβ EW +24 %;
- He II 4686 EW ×2.5.

The T solve with a shock cell that keeps its power is therefore not a candidate default for IIn.

## Regression analog

`slsn_X30` in `Tools/regress/analogs.json` (`--lines iin`): the fi-only spectrum from the X30 state
`x30/c6/output.nltex_state` (with its `output.nltex_jmc`, `output.lumg_power`), inputs of X30/ with
`in_fi_only = t`; atoms_co2.
