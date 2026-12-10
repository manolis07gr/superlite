# D16A02D: 2 d analog of SN 1998S (model A, slow CSM density ×0.1, L_bol 5e43)

> **Setup error: the results below are invalid (found 2026-12-10).** The first version of
> `input.str` kept the lum column of model A at 2 d (outer L 2.754e43), while `input.par` sets
> in_L_bol = 5e43. The lumg source injects in_L_bol minus the outer L of the column in the outermost
> cell (sourceenergy.f90), so 45% of the luminosity (2.25e43 erg/s) went into the near-empty
> outermost cell (n_H ~ 1e3 cm^-3), where T_e reached 192-432 kK. This was found by tagging escaping
> packets by origin and cell: at iteration 20, 22.3e42 erg/s of thermal emission escaped
> directly from that cell. The Monte Carlo emits that energy, but the formal integral cannot (the
> cell's thermal emissivity at its T_e is tiny), so the formal integral totals 1.7e43 over
> 900 A-2.5 um, against the Monte Carlo's 4.87e43. The binary used predates the warning in
> sourceenergy.f90 (commit 15f6474) that reports this case. `input.str` now has the lum column
> scaled by 5e43/2.7542e43 = 1.8154 (the source distribution is unchanged). The rerun (warm
> start from the iteration-20 state) is in progress; this README will be restated from it.
> `init/` still holds the state of the erroneous run.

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
  - The run was 16 iterations from a cold start (in_nltex_init = 'none'), in chunks of 2 iterations each
    warm-started from the previous one, then 4 more (2 chunks) to iteration 20.
  - `init/output.nltex_state.gz` is the state after iteration 20, for continuing it and for the
    regression FI.
  - The spectrum is a separate formal-integral run on that state (in_fi_only, 3600–7000 Å, 20 km/s,
    12 e.s. passes, in_fi_hotscale = t).

## Results against SN 1998S +5 d

Line columns are peak over continuum, and colours are continuum flux ratios (`Tools/obs/iin_evol.py`).

| run | B/V | R/V | C III 4650 | He II 4686 | He I 5876 | Hα |
|---|---|---|---|---|---|---|
| **this run, iteration 20** | 1.675 | 0.561 | 1.449 | 1.179 | 1.014 | 1.397 |
| this run, iteration 16 | 1.662 | 0.558 | 1.505 | 1.209 | 0.987 | 1.464 |
| this run, iteration 8 | 1.792 | 0.530 | 1.535 | 1.254 | 0.974 | 1.496 |
| e2S: model A's CSM, L 7.6e42, same physics, it 8 | 1.470 | 0.571 | 1.539 | 1.791 | 1.135 | 4.796 |
| D16A02H: model A's CSM, L 2.75e43, T_e fixed | 1.702 | 0.498 | 1.099 | 1.149 | 1.082 | 2.635 |
| SN 1998S +5 d | 1.970 | 0.382 | 1.363 | 1.408 | 1.040 | 1.915 |
| CMFGEN 2 d (Fig. 6) | – | – | – | – | – | 1.210 |

- **Hα.** The lower slow-CSM density removes the Hα excess: 4.8 falls to 1.46, against 1998S's 1.9. That
  excess came from the dense slow CSM.
- **Other lines.** C III 4650, He II 4686 and He I 5876 are within 0.2 of 1998S. C III is 0.14 high and
  He II 0.20 low.
- **B/V.** The continuum is bluer than with model A's CSM at either luminosity, but not blue enough: 1.66
  against 1.97. B/V fell from 1.79 at iteration 8 to 1.66 at iteration 16. The red continuum rose by
  5–11% from 5200 to 6800 Å while the blue stayed flat. So the iteration-8 value was not converged, and
  this one is not either: the median NLTE undamped change is 1.55 after 16 iterations and 0.82 after 20,
  against a tolerance of 0.02. From iteration 16 to 20, B/V went back up to 1.68 and T_e at τ_es = 10
  stayed at 19.6–19.7 kK, so the reddening between 8 and 16 did not continue.
- **Monte Carlo and formal integral disagree at iteration 20.** The escaping Monte Carlo L in
  3600–5000 / 5000–7000 Å was 1.34e42 / 1.08e42 at iteration 16 and 3.05e42 / 3.66e42 at iteration 20.
  The formal integral on the same states gives 1.57e42 / 1.01e42 and 1.70e42 / 1.13e42. In the Monte Carlo
  run about 5e42 erg/s moved from 2.5–10 µm (9.6e42 → 4.3e42) into the optical and near-IR. The
  escaped "thermal" channel (last emission thermal, which includes the lumg source's own emission)
  grew from 9.1e42 to 2.4e43, while line emission fell from 3.7e43 to 2.2e43, mostly below 912 Å.
  `output.emitchan` cannot split the lumg source from k-packet thermal emission. The table uses the
  formal integral.
- **R/V is not a continuum colour.** From 6000 to 6950 Å the flux lies above the 16 kK blackbody that
  fits 4200 Å, and still falls at 6950 Å. The 6800–6900 Å window sits in the electron-scattering wing of
  Hα (+11,000 to +15,000 km/s). The same window on 1998S measures the same mixture, so the comparison is
  like for like, but R/V should not be read as a temperature.

## Photosphere (iteration 16)

| τ_es | r [cm] | T_e | T_rad |
|---|---|---|---|
| 10 | 7.6e14 | 19.7 kK | 17.7 kK |
| 2/3 | 1.13e15 | 30.1 kK | 15.3 kK |
| 0.1 | 1.87e15 | 23.8 kK | 10.8 kK |

- **Energy.** Emergent L per iteration is 4.87e43 erg/s, plus 1.3e42 to the velocity term, against the
  5.0e43 injected.
- **T_rad.** T_rad at τ_es = 2/3 is 15.3 kK, against 9.6 kK with model A's CSM at 7.6e42 (e2S). The
  scaling T ∝ L^¼ r^−½ predicts about 16 kK.
- **What limits B/V.** The photosphere has J well below B(T_e): T_rad/T_e is 0.5. Matching 1998S's
  continuum of about 22–24 kK would need r_phot nearer the 5e14 cm of Chugai 2001, or a higher L.
