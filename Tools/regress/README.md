# Analog regression record

`analogs.json` holds each analog's band ratios, L(3500-10000 A) and diagnostic-line
EW/peak, computed by `Tools/regress_analogs.py` from its reference spectrum.
Before a change to physics or numerics is merged into csm-physics, rerun the FI on
each analog's saved state (`in_fi_only`, the state named in the analog's README)
and run

    python3 Tools/regress_analogs.py check NAME output.fi_spectrum

Every analog must PASS.  Default tolerances: bands and L 3 %; line EW
15 % + 1 A, or a record's measured per-line floor (`ewfloor`) where that is larger.  Noise check: D16A20H runH4 vs runH5 (two runs from the same
state, 6 iterations apart) passes, with He II 4686 the closest to the
limit (8.8 vs 11.0 A).

A change that is meant to improve an analog will FAIL by design.  In that case,
record the new reference in the same commit, put the before/after in the analog's
README, and check the other analogs again.

E06t vs E06u (6 more iterations) fails in O I 7774 (EW 3.9 -> 11.3 A) and in
the red bands (3-5 %).  So the Icn analog's lines are not converged at the 15 %
level, even though its bands relative to the data are stable to 0.07.

## FI recipe per record

| record | FI-only recipe | why |
|---|---|---|
| icn_E06f, icn_D22U12S | `in_fi_only`, `in_nltex_esrates = t` with the state's `output.nltex_jef`, `in_fi_nes = 0`, no re-solve, 10 km/s, 1000-25000 A | the paired recipe (CSM_PHYSICS 4.10): FI/MC L 1.107 (E06f), 1.022 (D22U12S); line EWs inside or near the MC's own. Bands: the `_mc` records are primary |
| icn_E06f_mc, icn_D22U12S_mc | Monte Carlo, `--mc --mcits 2` on the run directory | check a new MC chunk from the same state |
| icn_E26 | as icn_D22U12S (state of `e26_u12s_b`) | the third Icn epoch (SN 2019hgp +26 d): FI/MC L 1.059, bands within 1 % of the MC; EW floors from MC its 4-5, 6-7 (`e26_u12s`) and 1-2, 3-4 (`e26_u12s_b`). Graded D (observations) and E (time evolution); there is no CMFGEN epoch for it. Known colour limitation: 0.15-0.22 mag too blue in r - i against the photometry, shared with CMFGEN he12p0 (structural; `Runs/iin_day20/E26/README.md`). D22U12S stays the Icn analog |
| icn_E26_mc | Monte Carlo, `--mc --mcits 2` on `e26_u12s_b` (iterations 10-11) | |
| slsn_X30 | the mean of four FI-only spectra (`in_fi_only`, `in_nltex_esrates = t`, `in_fi_nes = 0` by design), one on each of the final states of `x30_jt1b`-`e`; check the mean of the same four | a single state's FI is not converged in 7000-8000 A (below). Earlier: one FI on `re2_x30`, FI/MC L 1.005; tkill hybrid with 12 passes put 3700-4500 A 0.11 low (L 1.072) |
| slsn_X30_mc | Monte Carlo, `--mc --mcits 2`; a new chunk drops its first iteration | the first-iteration offset of X30 was a bug, fixed (below) |
| iin_D16A20H | runH5 12-pass FI | |
| ibn_H6 | `in_fi_only` on the H6 state, H6's own FI settings (`in_fi_nes = 12`, `in_fi_nesdv = 60`, `in_fi_nestol = 1e-3`, Doppler profiles on the comoving line grid) | the in-run FI of H6 and the FI-only rerun agree within 0.1 % (bands 0.005 %, EWs 0.1 %) |

Use the same recipe for the check as for the record.

## slsn_X30 re-recorded from the converged mean of four chunks

The record was one FI-only spectrum on one state (`re2_x30`, 6 iterations from x30/c6). `re2_x30`
was then continued with the same inputs (`in_nltex_jtrap = 1`, `in_nltex_esrates = t`) in a run of
4 iterations (`x30_jt1`) and four more chunks of 4 (`x30_jt1b`-`e`), each followed by an FI-only pass
on its final state (`x30_jt1b_fi`-`e_fi`; the record's FI inputs with `in_fi_wl1 = 3000d-8`).  L_bol
settles from chunk c on (<= 0.1 % between chunks); the FI bands and lines scatter without a trend
(`Runs/slsn_iin/README.md`, "Convergence of the jtrap 1 run").  slsn_X30 is now the mean of the four
FI spectra, bin by bin (per-bin sample sd 5.1 % median).

| | old slsn_X30 (`re2_x30_fi`) | new: mean of b-e | change |
|---|---|---|---|
| 3700-4500 | 1.826 | 1.766 | -3.3 % |
| 4500-5300 | 1.467 | 1.430 | -2.6 % |
| 6200-7000 | 0.800 | 0.778 | -2.8 % |
| 7000-8000 | 0.460 | 0.440 | -4.3 % |
| 8000-9000 | 0.286 | 0.281 | -1.5 % |
| L(3500-10000) | 6.767e42 | 6.931e42 | +2.4 % |
| EW Ha / Hb [A] | 195.1 / 48.4 | 182.8 / 48.2 | |
| EW He I 5876 / He II 4686 / 4650 [A] | 12.4 / 10.7 / 15.9 | 11.4 / 10.6 / 12.8 | |

The EW floors come from the four FIs (`floor slsn_X30 x30_jt1b_fi ... x30_jt1e_fi`, twice the sample
sd): 4650 7.40, Ha 17.45, Hb 6.32, He I 5876 7.46, He II 4686 8.73 A (two samples before: 13.79,
23.56, 0.62, 8.06, 4.77).  `slsn_X30_mc` is not re-recorded.

**Check recipe.**  A single chunk's FI against the new record passes in c and d and fails 7000-8000 A
in b (+5.1 %) and e (-6.1 %): the state noise of that band is larger than the 3 % tolerance.  A code
change is therefore checked on the mean of the four FI-only passes on the saved states
(`x30_jt1b_fi`-`e_fi`, their `init/` and `input.par`), which is deterministic and keeps 3 %.

**Open: the red continuum.**  Against SN 2010jl the mean is slightly fainter in the red than the old
record: obs/model at 6900-7500 A over 5100-5400 A goes 1.57 -> 1.66 (LRIS) and 1.51 -> 1.60 (DEIMOS),
about 2.4 sigma of the chunk scatter.  The model is too faint in the red relative to 5100-5400 A in
both, and CMFGEN's model X shares the deficit (obs/model 1.5): model X's temperature structure, not
the transfer (`Runs/slsn_iin/README.md`).  Not addressed by this record.

## slsn_X30 and slsn_X30_mc re-recorded with in_nltex_esrates

The state is x30/c6 (the old record's) plus 6 Monte Carlo iterations with `in_nltex_esrates = t`
(`re2_x30`); slsn_X30 is the FI-only spectrum on its final state (`re2_x30_fi`, `in_fi_nes = 0`),
slsn_X30_mc the mean of its iterations 5-6.

| | old slsn_X30 (c6) | new FI | new MC (its 5-6) | new FI/MC |
|---|---|---|---|---|
| 3700-4500 | 1.800 | 1.826 | 1.800 | 1.015 |
| 4500-5300 | 1.444 | 1.467 | 1.461 | 1.005 |
| 6200-7000 | 0.790 | 0.800 | 0.812 | 0.985 |
| 7000-8000 | 0.466 | 0.460 | 0.453 | 1.014 |
| 8000-9000 | 0.304 | 0.286 | 0.288 | 0.991 |
| L(3500-10000) | 7.075e42 | 6.767e42 | 6.732e42 | 1.005 |
| Ha / Hb EW [A] | 158.5 / 48.5 | 195.1 / 48.4 | | |
| He I 5876 / He II 4686 / 4650 EW [A] | 9.5 / 4.3 / 10.9 | 12.4 / 10.7 / 15.9 | | |

The new FI fails the old record (8000-9000 -6.1 %, L -4.4 %, Ha, He I, He II, 4650).

**Warm-start offset.**  The first Monte Carlo iteration after every restart of X30 is off, with
or without the option: without it (restarts c4, c5, c6, `ctl_x30f`) 6200-7000 A comes out
0.763-0.773 against 0.83-0.85 in later iterations; with it (`re2_x30`, `ext_x30t`) 3700-4500 A is
9-20 % high as well (2.18 and 1.96 against 1.78-1.81).  From the second or third iteration on the
bands scatter by about 2 % per iteration.  The old record's state c6 was a single post-restart
iteration and so carried the offset.  Cause, fixed: the first tables call of every run built
the static H and He lines of the slow cells without their trapped-photon electron scattering
(`nxt_lstat` made with the default `nxt_dopz`; CSM_PHYSICS 4.10).  With the fix a new chunk of 3
iterations from `re2_x30` (scratch `fbm_x30`) has 3700-4500 / 6200-7000 A 1.846 / 0.792 in its first
iteration (1.789-1.838 / 0.800-0.801 in its others) and passes slsn_X30_mc at the default 3 % on
its iterations 2-3 (+0.8, +0.5, -1.4, -2.4, +2.0 %, L +0.7 %).  A warm start also restored the
lines' group J (nxt_jgc) as nxt_jg (the dense inner ejecta's k-packet emissivity +6 % in the first
iteration); fixed, states now carry output.nltex_jgc.  The records' saved states predate the file
and fall back to the old behaviour, so their checks are unchanged.

**Lines.**  X30's per-iteration Monte Carlo line EWs are noise (Ha 142-255 A over the old chain),
so only the FI judges the lines.  FIs on consecutive states move by tens of percent: without the
option, 2 iterations from c6 (`ctl_x30f_fi`) give Ha 177.7, Hb 67.5, He II 9.0 A (c6: 158.5,
48.5, 4.3); with it, `re2_x30_fi` and `ext_x30t_fi` (one more iteration, post-restart) give Ha
195.1 / 195.3, Hb 48.4 / 45.1, He II 10.7 / 7.2 A.  So the option's effect on the lines is not
separated from the state noise; Ha may rise by ~20-35 A with it.

**Noise and floors.**  Three more iterations with the option from `re2_x30` (`ext3_x30t`: its 1-3
3700-4500 A 1.956, 1.851, 1.859, again the first-iteration offset) give a clean second state.
Its MC (its 2-3) against slsn_X30_mc: bands +3.1, +0.7, +1.7, +2.1, +4.5 %, L +0.9 %; so a new X30
chunk needed `--btol 0.05` before the first-iteration fix (it passes with that).  Its FI (`ext3_x30t_fi`) against slsn_X30: bands
+2.0, -0.3, 0.0, -0.9, +5.3 %, L -0.1 %; Ha 178.5, Hb 48.8, He I 6.7, He II 7.3, 4650 6.2 A.  The
line floors come from these two FIs (`floor slsn_X30 re2_x30_fi ext3_x30t_fi`; the MC EWs are too
noisy to use): 4650 13.79, Ha 23.56, Hb 0.62, He I 5876 8.06, He II 4686 4.77 A.  Two samples
make a rough floor.  With it, ext3_x30t_fi still fails 8000-9000 A by 5.3 %: X30's state noise is
larger than the 3 % band tolerance.  The intended check (a code change, FI-only on the saved
`re2_x30` state) is deterministic and keeps 3 %.

**Open: static-cell J.**  The MC-vs-FI J of static cells is an open question (Ibn: in static cells
the MC UV J is 0.2-0.6 of the FI's at the same chi/eta, with no leak; the cause is not yet
separated, q87 running).  X30 had 70 static cells (`in_nltex_dopmc = 2`, H and He static with
`in_nltex_dopz = 1`); with the radius criterion (below) it has none.  A split of
FI/MC into static- and Sobolev-cell contributions needs an instrumented FI (emergent flux by
emitting cell); the committed code has none.

## icn_E06f and icn_D22U12S re-recorded with in_nltex_esrates (paired recipe)

Both Icn records now use `in_nltex_esrates = t`. Each state is the previous record's state plus
4 + 4 Monte Carlo iterations with the option (`re2_e06f_a/b`, `re2_u12s_a/b`), on the build that
saves the far-side core absorption tally (`output.nltex_jef`) for the warm start. The FI-only runs on
the final states use the esrates tally, `in_fi_nes = 0` and no re-solve. The bands are taken from the
Monte Carlo, `icn_E06f_mc` and `icn_D22U12S_mc` (mean of the last 2 iterations). The old records fail
against the new ones by design.

Bands, old FI record -> new FI, old MC -> new MC (3700-4500 / 4500-5300 / 6200-7000 / 7000-8000 / 8000-9000), L:

| | old FI | new FI | old MC | new MC | FI/MC old -> new (L) |
|---|---|---|---|---|---|
| E06f | 1.594 1.321 0.626 0.476 0.279, 6.42e42 | 1.517 1.192 0.639 0.525 0.354, 5.34e42 | 1.564 1.283 0.665 0.516 0.342, 4.44e42 | 1.410 1.148 0.659 0.537 0.371, 4.82e42 | 1.447 -> 1.107 |
| D22U12S | 1.429 1.316 0.795 0.642 0.516, 1.72e42 | 1.495 1.335 0.845 0.688 0.546, 1.73e42 | 1.488 1.342 0.830 0.672 0.525, 1.68e42 | 1.475 1.324 0.854 0.701 0.553, 1.69e42 | 1.023 -> 1.022 |

Line EWs [A], measured with the record's windows on the FI and on the Monte Carlo spectrum (1.5-2.8 A
bins, mean of 2 iterations; two pairs give the MC's spread):

| line | E06f old FI | old MC | new FI | new MC | D22U12S old FI | old MC | new FI | new MC |
|---|---|---|---|---|---|---|---|---|
| C III 4650 | 14.7 | 10.1 / 20.2 | 3.3 | -2.5 / 3.6 | 41.2 | 41.8 / 39.2 | 42.4 | 43.0 / 41.8 |
| C III 5696 | 16.7 | 11.6 / 8.9 | 13.1 | 18.7 / 12.5 | -20.4 | -20.3 / -21.9 | -20.1 | -18.9 / -19.2 |
| C IV 5801 | -12.1 | -2.5 / -5.8 | -14.8 | -10.9 / -14.4 | -8.7 | -8.5 / -7.9 | -6.7 | -6.2 / -6.2 |
| C II 6580 | 63.7 | 33.4 / 34.4 | 18.0 | 21.2 / 16.4 | -9.5 | -8.5 / -8.2 | -6.9 | -7.1 / -4.7 |
| O I 7774 | -3.0 | -4.2 / 0.9 | -7.4 | -14.5 / -7.8 | 11.9 | 16.8 / 16.5 | 19.2 | 25.8 / 23.7 |
| O I 8446 | 27.0 | 23.9 / 16.0 | 7.8 | 6.9 / 3.4 | 37.3 | 23.8 / 24.2 | 36.2 | 30.3 / 31.9 |

- The lines move with the state: the Monte Carlo's own E06f C II 6580 falls x1.6-2, O I 8446 x3-5, and
  C III 4650 to ~0. The new FI tracks its own Monte Carlo; the old one did not. **The old icn_E06f's
  C II 6580 (63.7 A) was twice its own Monte Carlo's (34 A).** The D22U12S O I offsets (FI 7774 ~5 A
  low, 8446 4-6 A high) are the same as or smaller than the old recipe's (5 A low, 13 A high).
- Attribution: on the new states, the old pass count (`in_fi_nes = 12`) gives E06f L/MC 1.61, C II 6580
  25.8, C III 4650 -9.1, O I 8446 8.2 A; D22U12S L/MC 1.048, O I 7774 10.6, O I 8446 29.0 A. Twelve
  passes do not restore the old lines, so the EW change is the state's. Without a re-solve the FI does
  not read the esrates flag: esrates f and t with 12 passes on the same state are byte-identical.
- Convergence: D22U12S is flat (the two 4-iteration chunks agree within 0.8 %, PASS). E06f's second
  chunk changes <= 1.6 % per iteration, its last two iterations agree within 2.3 % (3700-4500) and
  <= 1.6 % elsewhere, but the first chunk's last two iterations fail its red bands by 3.4-4.3 %. E06f
  was still relaxing in the red between the chunks, and its red bands may move again at the ~3 % level.
  A third chunk (`re2_e06f_c`, 4 more iterations) settles this: its last two iterations pass
  `icn_E06f_mc` within 1.1 % in every band (L +0.5 %), so the records stand. Its FI passes the bands
  (<= 2.0 %) but fails C III 4650 (3.3 -> -1.7 A), O I 7774 (-7.4 -> -10.1) and O I 8446 (7.8 -> 13.6).
  The Monte Carlo's own EWs scatter as much between iteration pairs (O I 8446 6.9, 3.4, 3.6, 9.7 A over
  its 5-6 ... 11-12), so E06f's weak lines are noise-limited at +-3-6 A, above the 15 % + 1 A tolerance.

### Measured EW floors of the Icn records (`regress_analogs.py floor`)

A line fails only if |dEW| > max(15 % |EW| + 1 A, ewfloor). The floor is twice the larger of two
sample standard deviations: that of the Monte Carlo spectrum's EW (record windows, 1.5-2.8 A bins)
over consecutive iteration pairs of the converged runs, and that of the FI-only EW (the record's
recipe) on consecutive saved states. The samples are in the record's `ewfloor_from`. With 3-4
samples each standard deviation is itself uncertain by ~40 %.

| line | icn_E06f MC EW, its 5-6 / 7-8 / 9-10 / 11-12 | std | floor | icn_D22U12S MC EW, its 3-4 / 5-6 / 7-8 | std | floor |
|---|---|---|---|---|---|---|
| C III 4650 | 3.5 / -2.5 / -6.5 / -6.3 | 4.72 | 9.43 | 37.4 / 43.0 / 41.8 | 2.94 | 5.88 |
| C III 5696 | 18.7 / 12.5 / 13.4 / 15.9 | 2.78 | 5.56 | -18.8 / -18.9 / -19.2 | 0.25 | 0.49 |
| C IV 5801 | -10.9 / -14.4 / -15.5 / -16.4 | 2.41 | 4.82 | -7.1 / -6.2 / -6.2 | 0.50 | 1.00 |
| C II 6580 | 21.2 / 16.4 / 16.5 / 23.3 | 3.44 | 6.87 | -6.4 / -7.1 / -4.7 | 1.27 | 2.55 |
| O I 7774 | -14.5 / -7.8 / -8.2 / -11.8 | 3.15 | 6.30 | 22.4 / 25.8 / 23.7 | 1.73 | 3.46 |
| O I 8446 | 6.9 / 3.4 / 3.6 / 9.7 | 3.00 | 6.00 | 28.4 / 30.3 / 31.9 | 1.73 | 3.47 |

FI-only EWs (nes 0, esrates t, no re-solve) on consecutive states. E06f: the ends of `re2_e06f_a`, `_b`,
`_c` (its 4, 8, 12; `_a` was still relaxing in the red). D22U12S: the ends of `re2_u12s_a`, `_b` and
`tescan2_u12s` (its 4, 8, 10):

| line | E06f FI EW | 2 std | D22U12S FI EW | 2 std |
|---|---|---|---|---|
| C III 4650 | 5.89 / 3.30 / -1.66 | 7.67 | 41.18 / 42.36 / 42.20 | 1.28 |
| C III 5696 | 13.30 / 13.09 / 12.87 | 0.43 | -19.35 / -20.05 / -18.77 | 1.28 |
| C IV 5801 | -11.20 / -14.77 / -13.63 | 3.65 | -7.16 / -6.66 / -7.43 | 0.78 |
| C II 6580 | 22.48 / 18.02 / 21.36 | 4.64 | -6.85 / -6.86 / -6.77 | 0.10 |
| O I 7774 | -11.83 / -7.38 / -10.12 | 4.49 | 18.05 / 19.23 / 19.16 | 1.32 |
| O I 8446 | 6.62 / 7.83 / 13.59 | 7.45 | 36.31 / 36.24 / 36.92 | 0.75 |

The FI scatter sets the floor only for E06f O I 8446 (6.00 -> 7.45) and D22U12S C III 5696
(0.49 -> 1.28); elsewhere the Monte Carlo's is larger. D22U12S's FI O I 7774 is steady (18.1-19.2 A),
so its 19.2 -> 24.4 A in the deposition-width experiment (`dvp100_u12s`, a different structure, not a
sample) is a real response, not FI noise.

E06f pairs: `re2_e06f_b` and `re2_e06f_c`; D22U12S: `re2_u12s_a` its 3-4 and `re2_u12s_b`. **E06f's
C III 4650 may still be drifting** (3.5 -> -6.3 A, monotonic over the first three pairs), so part of
its floor may be drift rather than noise. With the floors, the chunk-c FI passes icn_E06f; the old
(nes 12) FIs still fail both records.
- Against 2019hgp/2021csp (obs/model bands): E06f moves away from the data at +4/+5 d (red 0.97 0.78
  0.68 against 1.11 0.94 0.92 before) and towards it at +22/+14 d (2019hgp +22 d red 1.41 1.51 2.11
  against 1.59 1.87 2.76). D22U12S moves by 0.02-0.08.

Monte Carlo records (`--mc`, no lines): `ibn_H6_mc`, the Monte Carlo of H6 beside `ibn_H6`.
Check a run directory of at least two iterations from the record's state:

    python3 Tools/regress_analogs.py check ibn_H6_mc RUNDIR

The bands and L are exact bin-overlap integrals of `output.flx_luminos` (mean of the last two
iterations, the `mcits` of the record) over the bins of `output.flx_grid`. Iteration-to-iteration
noise is ≤ 0.6 % per band in H6, well inside the 3 % tolerance.

## icn_E06f (replaces icn_E06u) and icn_D22U12S re-recorded with in_nltex_tecdest

`in_nltex_tecdest` is on by default: the thermal balance's solves of the rates use each cell's own
continuum destruction (CSM_PHYSICS, flag table).  Both Icn records are now taken with it.

icn_E06f is E06f re-converged on atoms_co2: the c2 state plus 4 + 6 iterations with the option
(`tp_e06f_on`, `tp_e06f_on2`).  The step criterion is met (max 0.25 %/it in cells 34-41); the drift is
still monotonic, with an estimated tail of +1.4 % in T_e in cells 37-39.  That tail moves the EWs by
~1-3 A, inside the tolerances.  icn_E06u's state, inputs and FI recipe are lost.  Its FI was probably
`in_fi_nes = 0`, but that is unverified, and it was not converged (E06r, the same structure with
`in_nltex_fij = 1`, gives C II ~65 A).  So icn_E06u fails against icn_E06f by design:

| | icn_E06u | icn_E06f |
|---|---|---|
| bands 3700-4500 / 4500-5300 / 6200-7000 / 7000-8000 / 8000-9000 | 1.989 1.437 0.789 0.591 0.466 | 1.593 1.321 0.626 0.475 0.279 |
| C III 4650 / 5696, C IV 5801 EW [A] | 0.5 / -13.8 / -0.1 | 14.7 / 16.7 / -12.1 |
| C II 6580, O I 7774, O I 8446 EW [A] | 1.5 / 11.3 / -1.2 | 63.7 / -3.0 / 27.0 |

The same state without the option (4 iterations, `tpfi_e06f_off`) gives 1.549 1.278 0.612 0.459 0.275,
with C II 64.7 and O I 8446 33.1 A.  icn_D22U12S (4 iterations with the option from u12s2) passes
against its old record (bands <= 0.003, EWs <= 0.6 A) and is re-recorded from that run.  slsn_X30 and
iin_D16A20H have `in_tesolve = f`, never reach the option, and keep their records.

## ibn_H6 (replaces ibn_V3)

V3 was not converged: 3 more iterations raise its UV by 4-8 % and L by 1.7 % (CSM_PHYSICS 4.9).
ibn_H6 is the converged D22SCoNi state H6 (cell 33 held at 11700 K for one chunk from W10, then
the free chunks H2-H6, ≲ 1 % per chunk; CSM_PHYSICS 4.9). The record is the FI-only rerun of
the H6 state with the build of 9459175 and H6's own FI settings. It reproduces the in-run FI of
H6 within 0.1 %: bands within 0.005 %, L identical, EWs within 0.1 %. (The rerun's coarse passes
stopped at pass 10 by `in_fi_nestol`; the in-run FI ran 12.) ibn_V3 fails against it by design:

| | ibn_V3 | ibn_H6 | |
|---|---|---|---|
| 3700-4500 / 5300-5900 | 1.775 | 1.852 | +4.3 % |
| 4500-5300 / 5300-5900 | 1.495 | 1.450 | -3.0 % |
| 6200-7000, 7000-8000, 8000-9000 | 0.673, 0.558, 0.386 | 0.677, 0.572, 0.385 | ≤ 2.5 % |
| L(3500-10000 A) | 1.537e42 | 1.641e42 | +6.8 % |
| He I 5876 / 6678 / 7065 EW | 105 / 54 / 124 A | 111 / 51 / 132 A | |
| He II 4686 EW | 19.1 A | 21.0 A | CMFGEN 12.5 A |
| CaII8500 EW | 42.0 A | 27.9 A | CMFGEN 4.2 A (same metric) |

Two caveats:

1. **The formal integral of this state carries an open excess over the Monte Carlo.** FI/MC is
   1.10 in L at 1000-25000 A (largest at 1000-4000 A; CSM_PHYSICS 4.9,
   T13-T19). From V3_4 to H6 the FI L(3500-10000 A) rises 6.8 % while the Monte Carlo's falls
   3.4 %. So this record is a regression anchor for the FI, not a validation. A later fix of the
   FI excess will fail it by design and must be checked against the Monte Carlo bands below,
   which are the primary comparison with CMFGEN for this model: a fix must not move them.

   Monte Carlo of H6 (record `ibn_H6_mc`, `--mc`: `output.flx_luminos`, the bins over each band,
   mean of the last two iterations; the two agree to ≤ 0.6 % in every band; V3_4 fails it in
   4500-5300 A, +4.4 %, and L, +3.5 %):

   | | 3700-4500 | 4500-5300 | 6200-7000 | 7000-8000 | 8000-9000 | L(3500-10000 A) |
   |---|---|---|---|---|---|---|
   | V3_4 MC | 1.747 | 1.530 | 0.675 | 0.545 | 0.398 | 1.555e42 |
   | H6 MC | 1.766 | 1.466 | 0.681 | 0.558 | 0.404 | 1.503e42 |

   (bands over the 5300-5900 A mean; L in erg/s). First recorded with a parse of
   `output.flx_grid` that took the header's last token as the first bin edge, which put every bin
   one bin (0.33 % in wavelength) too blue; with the header parsed (as csm-icn bbb157f) the
   values move by ≤ 0.2 % and every PASS/FAIL above stands.

2. **CaII8500 is a blend metric, not a Ca II measure.** The 8400-8750 A region is a blend in both
   codes, with no isolated triplet. Its EW is set by the continuum windows: from V3_4 to H6 the mean
   FI flux in the line window (8460-8700 A) changes by -1.5 % and the right window (8720-8760 A)
   by +0.1 %, while the left window (8400-8440 A) rises by 6.8 %, part of a 7-13 % rise over
   8000-8450 A from the FI excess above. CMFGEN's EW in this region is 4 to 78 A depending on the
   continuum windows (4.2 A with this metric). In absolute flux H6/CMFGEN is 0.93 in the left
   window (V3 0.87), 1.14 in the line window (1.15) and 1.23 in the right window (1.23).

## ibn_V3 (replaced by ibn_H6; replaced ibn_F4Tb2)

The Ibn analog is re-recorded with the second NLTE J band, `in_nltex_fij2`, at
1500-4000 A, 60 km/s, 2 passes and 1 ray per cell. The run is D22SCoNi V3: F4Tb2
plus 11 iterations (CSM_PHYSICS 4.9). The FI of the rates' J band was 0.65-0.70 of
CMFGEN before; that deficit is what the change removes. ibn_F4Tb2 fails against it
by design:

| | ibn_F4Tb2 | ibn_V3 | |
|---|---|---|---|
| L(3500-10000 A) | 1.319e42 | 1.537e42 | +16.5 % |
| 4500-5300 / 5300-5900 | 1.617 | 1.495 | -7.6 % |
| 7000-8000 / 5300-5900 | 0.597 | 0.558 | -6.6 % |
| Ca II 8500 EW | 81 A | 42 A | |
| He II 4686 EW | 15.3 A | 19.1 A | CMFGEN 12.5 A |

The normalized "drops" come from the normalization band rising by 18 %. In absolute
terms every band moves toward CMFGEN (FI/CMFGEN):

| Band [A] | F4Tb2 | V3 |
|---|---|---|
| 1000-1500 | 0.65 | 0.72 |
| 1500-2000 | 0.70 | 0.98 |
| 2000-2700 | 0.63 | 0.72 |
| 2900-4000 | 0.67 | 0.81 |
| 3800-4500 | 0.78 | 0.94 |
| 4000-5500 | 0.86 | 0.96 |
| 5500-8000 | 0.87 | 1.04 |
| 8000-9500 | 0.79 | 0.92 |
| total | 0.81 | 0.94 |

- Toward CMFGEN: L, and Ca II relative to the continuum.
- Away from it: He II 4686. Its line flux grows faster than the continuum because of
  radiation-driven heating of cells 34-35, where T_e rises by about 500 K.
- The 5300-7000 A bands now overshoot CMFGEN by 4-11 %, as Fe II pseudo-continuum.

The FI-only rerun of the V3 state (`in_fi_only`, 1 iteration) PASSED against the ibn_V3
record: bands and L within 0.1 %, EWs within 0.6 %.


## slsn_X30_mc re-recorded with the static-profile criterion over the radius

The slow-cell test of `in_nltex_dopmc` now compares max(|dv/dr|, |v/r|)·r, not the velocity span
across a cell, with the Doppler widths (CSM_PHYSICS, `in_nltex_dopmc`).  X30's 70 static cells
were an artefact of its fine zoning; it now has none.  Other records: E06f had no static
cells before or after (Monte Carlo byte-identical); slsn_X30 passes at +0.0 % (FI-only on a saved
state; FI 2.8e-7 from the old build, so ibn_V3 is unaffected).  slsn_X30_mc fails against the new
code by design and is re-recorded from `rA_x30mc` (3 iterations from `re2_x30`'s state,
`--mc --mcits 2`, its 2-3):

| | old slsn_X30_mc | new | change |
|---|---|---|---|
| 3700-4500 | 1.7997 | 2.1813 | +21.2 % |
| 4500-5300 | 1.4605 | 1.7624 | +20.7 % |
| 6200-7000 | 0.8117 | 0.7107 | -12.4 % |
| 7000-8000 | 0.4532 | 0.4405 | -2.8 % |
| 8000-9000 | 0.2882 | 0.2911 | +1.0 % |
| L(3500-10000 A) | 6.732e42 | 5.822e42 | -13.5 % |
