# D16A02D: 2 d analog of SN 1998S (model A, slow CSM density ×0.1, L_bol 5e43)

> **History.** The first run (20 iterations, Dec 10) had a setup error: `input.str` kept the lum
> column of model A at 2 d (outer L 2.754e43) while in_L_bol = 5e43, so the lumg source put the
> difference, 45% of L, into the near-empty outermost cell (T_e 192-432 kK there). Its results are
> withdrawn. `input.str` now has the lum column scaled by 5e43/2.7542e43 = 1.8154 (the source
> distribution is unchanged), and csm-physics 1f3e119 (merged in csm-iin 5cf97d7) stops the run when
> in_L_bol exceeds the outer L of the column by more than 1%. Everything below is from the corrected
> run (e2E), warm-started from the erroneous iteration-20 state.

This is the 2 d point of the IIn time sequence. It replaces D16A02H as the 2 d analog; the evolution table
against SN 1998S is in `../D16A20H/README.md`.

## Definition of the analog

The analog parameters come from the literature, not from a fit to the spectrum.

- **Structure.** Model A of Dessart et al. 2016 at 2 d (the D16A02H structure, with the 14 innermost cells
  cut). The density of the slow CSM, the 61 cells with v < 200 km/s outside the shock, is multiplied by 0.1.
  The shock zone, the dense shell and the ejecta are unchanged.
  - Model A's slow CSM has w = 4πr²ρ = 6.3e17 g/cm (Mdot 0.10 Msun/yr at 100 km/s, 0.33 Msun out to
    2.4e15 cm) and carries τ_es = 7.1.
  - Here: w = 6.3e16 g/cm, Mdot 0.010 Msun/yr at 100 km/s, 0.033 Msun, τ_es = 0.7.
  - For SN 1998S, Chugai 2001 (astro-ph/0106234) finds τ_T ≈ 0.2–0.3 outside about 1e15 cm and w ~ 1e16 g/cm.
    Shivvers et al. 2015 (arXiv:1408.1404) find Mdot ≈ 6e-3 Msun/yr over the last about 15 yr. The scaled CSM
    lies between the two; model A's lies about 60 times above Chugai's.
  - The factor is set by the photosphere. 1998S has r_phot ≲ 1e15 cm in the first week: about 5e14 cm on
    Mar 6 (Chugai 2001), and 9.6e14 cm at day 11 in the blackbody fits of Fassia et al. 2000. With model A's CSM,
    τ_es = 2/3 sits at 1.95e15 cm. With ×0.1 it sits at 1.13e15 cm. This is a pure density scaling at the
    limit we allowed, ×10; no truncation.
- **L_bol = 5e43 erg/s.** This is the low end of the blackbody luminosities of Fassia et al. 2000
  (astro-ph/0006080; 5–7e43 in the first two weeks, at 17 Mpc).
- **Physics.**
  - lumg source with the T_e solve: in_tesolve = t, in_lumg_tkill = 0, with the te_balance fix (b36d25d).
  - Model atoms `atoms_co2` (`@ATOMS@`).
  - The corrected run is 16 iterations in chunks of 2, each warm-started from the previous one, from
    the state of the erroneous run (20 iterations from a cold start).
  - `init/output.nltex_state.gz` is the state after corrected iteration 16, for continuing it and for
    the regression FI (`iin_D16A02D` in `Tools/regress/analogs.json`, `--lines iin`).
  - The spectra are separate formal-integral runs on that state (in_fi_only, 20 km/s, 12 e.s. passes,
    in_fi_hotscale = t): 3600–7000 Å for the table, 3500–10000 Å for the regression record.
  - **Not converged.** The median NLTE undamped change per chunk (2 iterations) is 0.83, 0.76, 0.58,
    0.54, 0.43, 0.37, 0.26, 0.20 (tolerance 0.02). Each chunk keeps the init populations in its first
    iteration and restarts the damping at 0.5 (the chunks did not carry `output.nltex_dmp_*`), so the
    16 iterations are 8 NLTE updates at fixed damping. The change still falls by 20–30% per update; a
    continuation in longer chunks with the damping history should converge faster. The record `iin_D16A02D` is
    from this under-converged state: expect it to FAIL after the queued 8-iteration continuation
    (e2E_09), an intended re-record with before/after, not a regression. Between iterations 8 and 16 the record bands moved by 7–15% (3500–10000 Å
    spectrum of iteration 8 against the record: 3700–4500 +10%, 4500–5300 +15%, 6200–7000 +8%; L −1.4%),
    while the 3600–7000 Å line peaks and colours moved by less than 0.06 (table). A continuation will
    fail the record's band tolerance until it converges; re-record then.

## Results against SN 1998S +5 d

Line columns are peak over continuum, and colours are continuum flux ratios (`Tools/obs/iin_evol.py`).

| run | B/V | R/V | C III 4650 | He II 4686 | He I 5876 | Hα |
|---|---|---|---|---|---|---|
| **this run, corrected iteration 16** | 1.420 | 0.486 | 1.227 | 1.119 | 0.928 | 1.176 |
| this run, corrected iteration 8 | 1.414 | 0.444 | 1.277 | 1.143 | 0.966 | 1.186 |
| e2S: model A's CSM, L 7.6e42, same physics, it 8 | 1.470 | 0.571 | 1.539 | 1.791 | 1.135 | 4.796 |
| D16A02H: model A's CSM, L 2.75e43, T_e fixed | 1.702 | 0.498 | 1.099 | 1.149 | 1.082 | 2.635 |
| SN 1998S +5 d | 1.970 | 0.382 | 1.363 | 1.408 | 1.040 | 1.915 |
| CMFGEN 2 d (Fig. 6) | – | – | – | – | – | 1.210 |

- **Hα** is too weak: 1.18 against 1998S's 1.92 (CMFGEN 1.21). The profile is wrong as well as weak
  (`Tools/obs/iin_trough.py`, linear continuum at ±13000–16000 km/s): the model's emission is a broad
  hump peaking at −3000 km/s (1.40), with the red side at 0.80–0.86 from +1500 to +6000 km/s. 1998S has
  a narrow symmetric peak (1.93) on electron-scattering wings (1.46 / 1.50 at ±750 km/s). The blue hump
  and red deficit suggest emission from the dense shell just above an optically thick photosphere that
  occults the receding side; not investigated.
- **He I 5876** is in absorption (0.93) against 1.04. C III 4650 and He II 4686 are 0.14 and 0.29 weak.
- **B/V** is 1.42 against 1.97: the continuum is too red, as in every 2 d variant.
- **Monte Carlo and formal integral.** With the setup corrected they agree to the systematic 1.15–1.19
  seen in all IIn models (3500–10000 Å FI/MC 1.155 at iteration 16, 1.189 at 8). J_FI/J_MC is 1.01–1.03
  below the injection cells (τ_es > 2.2) and rises to 1.17 at cells 43–46, the dense shell where most of
  the lumg energy is injected; this is under investigation (CSM_PHYSICS.md). The earlier factor-3
  disagreement was the setup error.

## Photosphere (corrected iteration 16)

| τ_es | r [cm] | T_e | T_rad |
|---|---|---|---|
| 10 | 7.6e14 | 21.6 kK | 19.8 kK |
| 2/3 | 1.13e15 | 28.3 kK | 16.5 kK |
| 0.1 | 1.87e15 | 25.4 kK | 11.5 kK |

- **Energy.** Emergent L per iteration is 4.75e43 erg/s, plus 2.5e42 to the velocity term, against the
  5.0e43 injected.
- **What limits B/V.** At τ_es = 2/3, T_rad/T_e is 0.58. Matching 1998S's continuum of about 22–24 kK
  would need r_phot nearer the 5e14 cm of Chugai 2001, or a higher L.
