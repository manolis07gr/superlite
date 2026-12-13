# D16A20HS: shock power deposited in the dense shell (negative result)

D16A20H with the lumg injection of the tenuous shock cells 60–62 moved by mass into the dense shell, cells 57–59. Those cells carried 53 % of L_bol; their temperatures stay at the HERACLES values. Only the lum column of input.str differs from D16A20H, so no code changed.

**The aim:** to remove the hot (35–50 kK) shock cells' thermal injection. That injection doubly ionises He in the CSM just outside the shock (He²⁺/He 0.26 → 0.06 over cells 62–66), and it looked like the cause of He II 4686 being 11× our local CMFGEN model A. CMFGEN held the same temperatures (FIX_T) but deposits no power. The 11× came from the pre-jtrap runH5 spectrum. With the committed `in_nltex_jtrap` and `in_fi_hotscale`, He II 4686 is already near CMFGEN (EW −0.3 Å, peak 1.04, against 1.5 Å and 1.05).

**Result:** baseline and HS, each 6 iterations from the same pre-jtrap initial state (`a20h_it1`, atoms_co), then the 12-pass formal integral.
- Moving the power into the shell made the continuum brighter and bluer:
  - L(3500–10000 Å) 8.21e42 → 1.08e43 erg/s (+32 %);
  - 3700–4500 Å band +7 %, 8000–9000 Å band −4 % (normalised over 5300–5900 Å).
- Every line weakened or went into absorption (EW in Å, positive = emission):

| Line | Baseline | HS | Local CMFGEN |
|---|---|---|---|
| Hα | 0.4 | −9.0 | 8.9 |
| Hβ | −4.2 | −7.7 | 2.4 |
| He II 4686 | −0.3 | −5.1 | 1.5 |
| He I 5876 | −1.45 | −2.6 | 1.1 |
| C III 4650 | −0.2 | −4.0 | — |

Every change moves away from CMFGEN, and He I 5876 does not come into emission. The runs are short and start from a non-converged state, so the numbers are indicative, but the direction is clear. Closed. The converged rerun from the jt6 state was dropped.
