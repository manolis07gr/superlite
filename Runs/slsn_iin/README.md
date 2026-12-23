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

## X30 lines: Balmer decrement and He I trough

**Data:** the X30 c6 state with its `output.nltex_jmc`, and the base FI-only spectrum. No new runs.
**Tools:** `Tools/nltex_line_cells.py`, `Tools/nltex_departure.py`, and the MC J of the jmc against B(T_e).
**Same mechanism as D16A20H.** It is the one behind the D16A20H shell trough (`Runs/iin_day20/D16A20H/README.md`, "Hα/Hβ/He I shell trough"). The excited levels of H and He I are set by their bound-free balance with a continuum of T_rad ≈ 10–11 kK, in gas at T_e 16–39 kK.

### Balmer decrement (1.80 by the obs-tool windows; SN 2010jl 3.6–4.0, CMFGEN 2.6)

**Where Hα and Hβ form.** Escaping Sobolev emission by region:

| region | Hα | Hβ | ratio |
|---|---|---|---|
| ejecta, cells ≤ 45 (buried) | 5.5e41 | 1.01e42 | 0.54 |
| shell, cells 46–49 | 8.0e41 | 1.00e42 | 0.80 |
| CSM, cells ≥ 50 | 4.5e41 | 3.1e41 | 1.47 |

**Optical depths per cell.** Hα is thick everywhere it forms; Hβ is thick in cells 47–48.

| cell | v (km/s) | T_e (kK) | τ Hα / Hβ | τ_es to the outer edge | b2 / b3 / b4 | T_S Hα / Hβ (kK) |
|---|---|---|---|---|---|---|
| 46 | 5042–4644 | 16.6 | 14 / 2.1 | 13.7 | 2.1 / 1.31 / 1.11 | 12.2 / 12.2 |
| 47 | 4644–3803 | 18.0 | 110 / 16.5 | 12.2 | 3.1 / 1.47 / 1.17 | 11.2 / 11.4 |
| 48 | 3803–2477 | 26.0 | 210 / 31 | 9.1 | 10.0 / 2.93 / 1.63 | 10.6 / 10.0 |
| 49 | 2477–1048 | 38.7 | 6.7 / 1.0 | 6.6 | 22 / 5.8 / 3.7 | 11.5 / 11.5 |
| 52 | 225 | 18.9 | 5.9 / 0.89 | 6.0 | 5.9 / 2.5 / 1.64 | 11.0 / 10.4 |
| 65 | 165 | 17.1 | 49 / — | ~4 | 10.5 / 4.0 / 2.35 | 9.8 / 9.2 |
| 75 / 85 / 95 | 112 / 104 / 104 | 13.6 / 11.4 / 10.4 | Hα 44 / 17 / 0.14 | ≤ 1 | | 7.5 / 5.5 / 3.8 (Hα) |

**Why the decrement is flat.**
- Hα and Hβ have nearly the same source temperature, about 10–12 kK, out to cell 65. With S ≈ B(T_S) in thick lines, the local energy ratio is (S_ν ν)_Hα/(S_ν ν)_Hβ = 0.57–0.79 in cells 44–55.
- The populations follow the MC continuum. J/B(T_e) at the Balmer and Paschen edges, and the b3/b2 predicted from them:

| cell | J/B Balmer | J/B Paschen | b3/b2 predicted | b3/b2 actual |
|---|---|---|---|---|
| 46 | 0.38 | 0.80 | 0.48 | 0.62 |
| 47 | 0.33 | 0.67 | 0.49 | 0.48 |
| 48 | 0.078 | 0.29 | 0.27 | 0.29 |
| 52 | 0.073 | 0.19 | 0.38 | 0.43 |

**Electron scattering is not the cause.**
- The flux beyond every matter velocity (|v| > 5100 km/s, a pure e.s. wing) is 7 % of Hα.
- The decrement is the same at every velocity: 1.87 at |v| < 1000 km/s, 1.69 at 1000–2500, 1.60 at 2500–5100. These bins carry 39/39/15 % of Hα and 37/40/16 % of Hβ.
- The same ±6000 km/s window for both lines gives 1.72.

### Can a cooler outer CSM reach 3.6–4 in this structure?

**The Sobolev estimate is not reliable.**
- At the X30 density, cells ≥ 75 already emit a local Sobolev Hα of 2.4e41 erg/s (ratio 2.0), more than the whole emergent Hα line of 1.64e41.
- That CSM is nearly static (100–200 km/s) and Hα-thick (τ 17–61). Its line photons are absorbed again in neighbouring cells. So its local Sobolev emission is not what escapes.
- Net of the continuum J, (1 − J/S), with S set to B(T_S) for every cell ≥ 75:

| T_S (kK) | net Hα (erg/s) | net Hβ (erg/s) | ratio |
|---|---|---|---|
| 6 | 2.7e41 | 1.6e41 | 1.6 |
| 5 | 1.1e41 | 4.2e40 | 2.6 |
| 4 | 1.6e40 | ≤ 0 | — |

**A bound from the emergent profile.**
- The outer CSM can only add to the narrow and intermediate core, |v| < 1000 km/s. That bin holds 39 % of Hα and 37 % of Hβ.
- The rest, from the shell and inner CSM, is Hα 1.0e41 and Hβ 5.7e40, a ratio of 1.75.
- Keep that part and add an outer component of ratio R_o. A total of 3.8 then needs an outer Hα of 1.17e41/(1 − 3.8/R_o). That is 4.9e41 for R_o = 5 (case-C-like), three times the present emergent Hα, which would put the Hα EW near 600 Å (SN 2010jl: 155–185 Å).
- Even the most favourable estimate above (5 kK: +1.1e41 / +4.2e40) gives a total of about 2.1.

**So the decrement cannot reach the observed value by cooling the outer CSM alone.** The shell and inner CSM (cells 46–55) carry most of the H line flux with a ratio of about 1.75, set by T_S ≈ 11 kK in thick lines. The decrement can only move if those cells change: their T_e, or the J they see, or a different shell structure.

### He I 5876 (EW 5.9 Å; SN 2010jl 9–10, CMFGEN 14)

**Ionisation is not the cause.** He I/He is about 1e-4 in cells 44–47. Cell 48 is 79 % He⁺ and 21 % He²⁺. The CSM is 91–100 % He⁺.

**The profile has three parts:**
- a broad blue absorption trough, minimum 0.91 at −3000 to −3400 km/s;
- a red emission plateau at 1.15;
- a narrow P-Cyg absorption at −90 km/s (0.72), from the slow CSM (τ5876 2.4–12 in cells 55–80).

EW by velocity bin:

| bin (km/s) | −5000 to −1800 | −1800 to −300 | ±300 | +300 to +1800 | +1800 to +5000 |
|---|---|---|---|---|---|
| EW (Å) | −3.06 | +0.78 | +1.32 | +4.37 | +1.49 |

Mirroring the red side onto the blue would give about 10.5 Å.

**The trough comes from the shell.** Cells 46–48 cover 2500–5000 km/s, with τ5876 of 1.1 / 8.5 / 14.5.
- b(3³D)/b(2³P) = 0.73 / 0.57 / 0.30, so T_S(5876) = 13.7 / 12.7 / 11.3 kK. That is below the continuum they cover, which forms at τ_es 9–14.
- J/B at the 2³P edge (3425 Å) against the 3³D edge (8150 Å) predicts b(3³D)/b(2³P) = 0.44 / 0.26 / 0.35 in cells 47 / 48 / 52. The actual values are 0.57 / 0.30 / 0.24.

**Why Hα shows no trough.** Its shell τ is 110–210, and the CSM adds 4.5e41 of Hα against 7e40 of He I. The Hα blue wing stays above 1.04 of the continuum.

### Inner-shell J: the stored Monte Carlo J against the J of the rates

`output.nltex_jmc` stores the raw transport J (`nxt_jg`). The rates use the trapped-radiation blend
J = (1 − w) J_MC + w B(T_e) (`in_nltex_jtrap`, `nltextrmod.f90:993–1012`), for the group J and for each
line's incident J, with w = 1 − exp(−(τ_es v/c / jtrap)²). In X30, w > 0.5 in 19 cells and > 0.1 in 32.
DDMC and local detailed balance change nothing at ≥ 1000 Å: `nxt_jg` equals the pre-lump copy
`nxt_jgc` in all bands there. Test: one MC iteration from `re2_x30` (fij off), and an FI-only run with
Doppler profiles, `in_fi_nes` 3, `SL_FIJCELL`. Band J over the FI's (1000–1500 / 1500–2000 / 2000–3000 /
3000–5000 / 5000–10000 Å):

| cell | τ_es | w | J of the rates / FI | J_MC / FI |
|---|---|---|---|---|
| 1 | 709 | 0.32 | 1.38 1.29 3.41 2.66 2.17 | 0.96 0.65 0.31 0.39 0.31 |
| 5 | 524 | 0.97 | 1.73 1.47 6.78 5.58 5.10 | 0.74 0.40 0.24 0.31 0.20 |
| 13 | 224 | 0.98 | 1.51 1.36 5.00 4.55 4.44 | 0.87 0.57 0.25 0.38 0.24 |
| 15 | 167 | 0.93 | 2.43 1.45 2.78 2.49 2.19 | 0.26 0.14 0.53 0.70 0.69 |
| 19 | 96 | 0.67 | 1.60 1.32 1.81 1.64 1.44 | 0.41 0.18 0.57 0.79 0.83 |
| 21 | 68 | 0.47 | 1.26 1.15 1.47 1.24 1.24 | 0.48 0.20 0.60 0.92 0.88 |
| 25 | 38 | 0.22 | 1.09 0.93 1.17 1.09 1.03 | 0.81 0.38 0.77 1.00 1.02 |
| 29 | 28 | 0.14 | 1.05 0.85 1.06 1.05 1.01 | 0.88 0.45 0.83 1.03 1.04 |
| 31 | 24 | 0.11 | 1.05 0.86 1.06 1.05 1.02 | 0.93 0.53 0.88 1.04 1.04 |

The raw J at 0.2–0.45 of the FI's in cells 1–19 is not what the rates see. Their J is B(T_e)-dominated
in cells 2–20 (1.3–6.8 times the FI's) and within 0.85–1.47 of the FI's in cells 21–31. Caveat: the FI
reference is not converged at τ_es 200–700. Three electron-scattering passes started from the Monte Carlo
J cannot relax it, and its J/B(T_e) is 0.10–0.22 at 2000–10000 Å in cells 1–13 (Monte Carlo 0.03–0.05).

In the static cells (51–120, the CSM at 233–101 km/s) the static-profile Monte Carlo is not low in the UV
against the Doppler FI, unlike the Ibn shell (§4.9 of `csm-ibn`'s CSM_PHYSICS): 1.00–1.15, 0.67–1.04,
0.92–1.09, 0.87–1.04, 0.87–1.02 in the five bands. It is at or above the Sobolev Monte Carlo (× 1.00–1.25 in
the UV).

### Sensitivity to `in_nltex_jtrap` (0.5, 1, 2)

Three runs warm-started from the `re2_x30` state, differing only in `in_nltex_jtrap`, each run for
2 × 4 Monte Carlo iterations, followed by an FI-only spectrum (3000–10000 Å, `in_fi_nes` 0). Iteration
noise, from four further 4-iteration chunks of the jtrap 1 run (b–e; see the convergence test below): σ = 0.010,
0.009, 0.009 and 0.033 mag in U−B, B−V, V−r and r−i, and 16 % in Hα EW.

MC L_bol per iteration (10⁴³ erg/s):

| jtrap | iterations 1–4 | 5–8 |
|---|---|---|
| 1 | 2.856 2.844 2.863 2.871 | 2.868 2.874 2.891 2.897 |
| 0.5 | 2.856 2.930 3.043 3.116 | 3.117 3.112 3.071 3.019 |
| 2 | 2.856 2.853 2.804 2.783 | 2.779 2.797 2.828 2.837 |

After 8 iterations, relative to jtrap 1 (synthetic AB colours from the FI; Hα EW in %, + = more
emission; MC luminosity below/above 3000 Å, last iteration):

| jtrap | U−B | B−V | V−r | r−i | Hα | L_bol | L(< 3000) | L(> 3000) |
|---|---|---|---|---|---|---|---|---|
| 0.5 | −0.106 | −0.102 | +0.054 | −0.018 | −6 % | +4.2 % | +9.5 % | −5.4 % |
| 2 | +0.056 | −0.001 | −0.006 | 0.000 | −32 % | −2.1 % | −4.6 % | +2.6 % |

A smaller jtrap puts more B(T_e) into the rates of the shell, raises the ionization in cells 16–46
(jtrap 0.5 at iteration 4: Si IV +0.27 dex, S IV +0.24, Ne III +0.22; Si III −0.26, N II −0.21, O II −0.16,
Fe III −0.14), and with less Fe III blanketing more flux leaves below 3000 Å. jtrap 2 moves the other way
(Si III up to +0.48 dex). In cells 1–31, H and He stay fully ionized and n_e is unchanged to 10⁻⁴.

The systematic: ~0.1 mag in U−B and B−V for a factor 2 below jtrap 1, ≤ 0.06 mag for a factor 2 above,
and ~5 % in L(> 3000 Å). The Hα and r−i differences are within the iteration noise (σ 16 % and 0.033 mag)
and do not count as part of it. He I 5876 moves 20–50 % between chunks and cannot be judged. None of the
runs is converged: jtrap 0.5 reversed after iteration 5 and still drifts by 1.3–1.7 % per iteration.

### Convergence of the jtrap 1 run

The jtrap 1 run was continued in four chunks of 4 Monte Carlo iterations plus FI (b–e; stop rule: two
successive chunks within 0.01 mag in the colours, 3 % in Hα EW and 1 % in L_bol; cap 3 chunks after b).
L_bol settles: 2.893–2.900 × 10⁴³ erg/s in every iteration of c–e (≤ 0.1 % between chunks), and L_FI is
within ±1 %. The FI metrics scatter without a trend:

| chunk | U−B | B−V | V−r | r−i | Hα EW (Å) |
|---|---|---|---|---|---|
| jtrap 1 (its 1–4) | 0.338 | −0.034 | 0.107 | −0.364 | −244 |
| b | 0.325 | −0.003 | 0.077 | −0.330 | −283 |
| c | 0.342 | 0.003 | 0.078 | −0.375 | −209 |
| d | 0.340 | 0.007 | 0.063 | −0.355 | −205 |
| e | 0.347 | −0.013 | 0.085 | −0.407 | −264 |
| mean ± σ of b–e | 0.339 ± 0.010 | −0.002 ± 0.009 | 0.076 ± 0.009 | −0.367 ± 0.033 | −240 ± 39 |

The one real step is the first: B−V and V−r each move by 0.03 mag (3σ), then stay flat. Hα and r−i are
not correlated (r = −0.13). The stop rule cannot be met at this packet count, because the iteration noise
in r−i and Hα is 3–5 times the tolerance. More packets would beat it: ×4 for half the noise (not run).

### Next

The next test is a bracket that holds the shell and inner CSM (cells 46–48 and 51–55) at T_R instead of the hydro T. It will be run only if the same bracket removes the trough in D16A20H with the bands within tolerance. Targets: He I EW toward 9–10 Å, and the decrement up from 1.8.

### CSM energy released as radiation (`in_lumg_rad = 1`): parked

Input-only test of the variable-T recipe (T solved, `in_nt_lumg = 1`, run `u1ro_xL0` on the original
structure). Same run with `in_nt_lumg = 0`, `in_lumg_rad = 1` (`u1ro_xR`, 2 iterations warm): the non-shock
`lumg` energy is emitted as a Planck at the cell's T_R instead of being deposited as fast electrons.

- Line production is unchanged: Sobolev Hα 8.65e41 erg/s (8.45e41), He I 5876 1.24e42 (1.22e42), same cell
  shares (95 % in cells 1–50). T_e in cells 50–80 moves by ≤ 1 kK; the He I 2³S median of cells 52–62 is 4.1e-11 (4.8e-11).
- The added outer continuum dilutes every line. FI against `slsn_X30`: L +31 % (+13 %), Hα EW 75 Å (115),
  Hβ 4.9 (21), He I 5876 −2.0 (5.4). Monte Carlo UV/red 1.83 (3.00) at the same L.
- The FI and the Monte Carlo disagree more with it: FI/MC 1.29 at 1000–4000 Å and 0.84 at 4000–25 000 Å
  (1.18 and 1.05 without). That gap is not yet explained, so part of the EW drop may be the FI's treatment
  of this emission rather than physics.

Not an improvement for X30 against CMFGEN's model X or SN 2010jl; `u1ro_xL0` stays the best variable-T state.

CMFGEN's model X held the HERACLES temperature: "time dependence is implicitly taken into account since
we fix the temperature" (Dessart et al. 2015, §3.2; §3.1: CMFGEN uses HERACLES's density, temperature and velocity). Like for like with CMFGEN is therefore the
fixed-T run (`in_tesolve = f`). The solved T_e of cells 51–70 (13–15 kK, against HERACLES's 17–19) is a
physics difference, radiative equilibrium against the RHD gas T, to be judged against observations.

## Regression analog

`slsn_X30` in `Tools/regress/analogs.json` (`--lines iin`): the mean of the four fi-only spectra on the
final states of the convergence chunks b–e above (`x30_jt1b_fi`–`e_fi`: `re2_x30` continued with
`in_nltex_jtrap = 1`, `in_nltex_esrates = t`; inputs of X30/ with `in_fi_only = t`; atoms_co2).  A code
change is checked on the mean of the same four FI-only passes; a single chunk's FI fails 7000–8000 Å by
up to 6 %.  Before (one FI on `re2_x30`): bands 3700–4500 to 8000–9000 Å −3.3, −2.6, −2.8, −4.3, −1.5 %,
L +2.4 %, Hα EW 195 → 183 Å.  `slsn_X30_mc` (Monte Carlo bands of `re2_x30`, its 5–6) is unchanged.
Open: against SN 2010jl the red continuum is too faint relative to 5100–5400 Å, and the mean makes it
slightly fainter (obs/model at 6900–7500 Å 1.57 → 1.66 LRIS, 1.51 → 1.60 DEIMOS; CMFGEN's model X is
at 1.5 as well).  Before/after, floors, the warm-start offset and the open static-cell J question:
Tools/regress/README.md.
