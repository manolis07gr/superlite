# Design note: two-phase shock cells

Status: proposal for the user's approval. No Fortran has been changed.

## 1. The problem, as measured

In shock cells the hydro gives one average temperature for gas that is really two phases: hot post-shock gas at about 1e7 K, and a cold dense shell (CDS) at about 1e4 K. Real gas spends almost no time at 30–60 kK. A cell that absorbs the shock X-rays and re-emits them as a 30–60 kK thermal emitter therefore produces an EUV / He-ionising field that the real shock does not.

Evidence from X30 (radiation-field analysis of the T-held run against the same run with in_lumg_tkill = 3e4):
- c49 and c50 are the source of the He-ionising field. From c47 to c49 the He0 photoionisation rate rises 25× and the He+ rate about 5000×.
- Switching off their thermal absorption (lumg_tkill) lowers the H, He0 and He+ rates outside to 0.25–0.4×, 0.4× and 0.6–0.7×. 2³S then rises 2–4×, but 25 % of L_bol is lost.

With T solved (recipe U1) it is worse: c50 sits at 66 kK, and c51–53 at 32 / 26 / 23 kK.

## 2. Same T axis, all classes

Hydro T column (input.str). Shock cells are found with the code's own test (SOURCE/shock_temperatures.f90). The "share" is each cell's fraction of the lumg injection (as in SOURCE/sourceenergy.f90). (Computed with a scratch script that is not in the repo.)

| model | shock cells | their lumg share | shock cells at 25–100 kK (share) | hottest shock cells |
|---|---|---|---|---|
| SLSN X30 (2010jl twin) | c46–50 | 0.73 | 3 (0.63) | c49 38.7 kK (0.36), c50 32.0 kK (0.12) |
| IIn day 2 (D16A02H) | c42–45 | 0.35 | 3 (0.35) | c43 65.2 kK (0.00), c44 59.7 kK (0.30) |
| IIn day 20 (D16A20H) | c56–61 | 0.86 | 3 (0.53) | c60 50.6 kK (0.34), c61 34.5 kK (0.09) |
| IIn day 40 (D16A40H) | c59–67 | 0.80 | 2 (0.18) | c66 51.4 kK (0.12), c65 35.0 kK (0.06) |
| Icn D22U12S | none | 0 | 0 | all cells ≈ 8 kK; no velocity drop |

- Day 2 also has 38 non-shock cells at 25–38 kK: the inner ejecta (c1–5) and the radiatively heated pre-shock CSM (c22–41, c46–58). These are single-phase gas, so the treatment below does not touch them.
- Every IIn epoch has 2–3 shock cells at 30–65 kK that carry 18–53 % of the shock power. The SLSN case is the same physics, not a special case. Icn D22U12S has no shock cells under the code's criterion.

## 3. What the code already has

1. **Hot phase: already in place.** Shock cells (src_tsh > 0, from shock_temperatures; dv ≥ in_shock_dvmin) emit their lumg injection as an isobaric cooling flow. T is drawn uniformly between the cell T and min(T_sh, in_shock_tmax). The spectrum is bremsstrahlung, or CIE with in_shock_cie (SOURCE/interior_source.f90:144–158, shockciemod.f90).
   - This injection is not thermal heating of the cell: te_update.f90:93 and :111 and nltex_gas_update.f90:49 skip src_tsh > 0 cells. The non-thermal (nt_lumg) branch is skipped for them as well.
   - So the shock power already leaves as a hot-phase spectrum.
2. **Wrong cold phase: this is the defect.** The cell's absorbing and re-emitting gas has the hydro mean density, at the hydro T (T held) or at the solved T (U1). That gas absorbs the cooling-flow X-rays and EUV and re-emits them as a 30–66 kK thermal emitter.
3. **Machinery for a dense phase: already in place.** Microclumping uses the volume filling factor gas_fcl, read from an optional 'fcl' column of input.str (inputstrmod.f:157, gas_setup.f:44). It is already used consistently in:
   - the clump volume (gas_update.f:43);
   - the Sobolev gradients over f (physical_opacity_nlte.f:170);
   - the NLTE rates and thermal balance per unit clump volume (te_update.f90:85–95, nltex_gas_update.f90:40–55);
   - the source (grd_fcl in sourceenergy.f90);
   - the formal integral (formalmod.f90).

   For a thin, complete shell, microclumping is exact for the radial column. A CDS covers all angles, so porosity (macroclumping) is not needed. The n² processes (recombination, collisional cooling) then see the true CDS density.

## 4. Option (a): two-phase shock cells — recommended

Physics. In a radiative shock cell the hot phase holds almost no mass (its cooling time is short compared with the flow time). The cold phase holds the cell's mass at the post-shock pressure:
- P_sh = 3/4 ρ_up dv² (strong-shock jump condition, consistent with the existing T_sh = 3/16 μ m_u dv²/k). ρ_up is the density of the pre-shock gas just outside the shock group.
- ρ_cds = P_sh μ m_u / (k T_e), where T_e is the cell's solved T and μ = ρ / ((n_atom + n_e) m_u) comes from the cell's own composition and ionisation.
- fcl = min(f_input, ρ_cell / ρ_cds).

Cells the hydro already resolves at CDS density get fcl = 1, so the formula limits itself and has no free parameter. Scale for X30 (T_cds = 1e4 K, μ = 0.62): fcl is 1e-5 to 4e-4 in c46–50. IIn day 2/20/40 give 2e-6 to 3e-3.

Code changes (small, all in existing paths):

| # | where | change |
|---|---|---|
| 1 | inputparmod.f | new flag in_shock_cds (logical, default f). It requires in_srctype = 'lumg' and in_tesolve = t: with T held, the T would be the two-phase average, which is meaningless. It excludes in_lumg_tkill and in_lumg_thermal. |
| 2 | SOURCE/shock_temperatures.f90 + sourcemod.f | store src_psh(i) = 3/4 ρ_up dv² per shock cell next to src_tsh. shock_temperatures runs at superlite.f90:149, after inputstr_dealloc (l.143), so ρ_up comes from an allreduced cell-density array, built like mcell at l.132–137. |
| 3 | GAS/gas_update.f (before l.43) | each iteration, for src_tsh > 0 cells: gas_fcl = min(str value, ρ k T_e/(μ m_u P_sh)), damped as the geometric mean with the previous value (this guards against T↔fcl oscillation). |
| 4 | superlite.f90 (after the gas update) | allreduce of the updated gas_fcl into grd_fcl, as superlite.f90:132–137 already does at setup, so that transport and the source see the same f on all ranks. |
| 5 | none | opacity, NLTE, thermal balance, transport and FI all take gas_fcl / grd_fcl already. |

Energy. The accounting does not change:
- the shock injection leaves as cooling-flow packets, as now;
- the cold phase is in radiative equilibrium through the existing k-packet/macro-atom thermal pool with T solved;
- MC conserves energy exactly, with no pkill and no lost absorption. Check: tot_energy and the escaping L against L_bol, which must agree to MC noise (they do now in the T-solved and T-held U1 runs).

One physics for all classes. The flag acts only on cells that shock_temperatures already flags. f comes only from jump conditions and the cell's own solved state: no per-class or per-model knob, and no T_cds input.
- Models without shock cells (D22U12S, the Icn and Ibn records without a velocity drop) are byte-identical with the flag on.
- Flag off: byte-identical everywhere.
- Turning it on by default changes every record with shock cells (IIn, X30). That is a default change for the user, with regress_analogs check / re-record.

Known limits:
1. Full isobaric compression is the upper limit. In real CDSs, magnetic pressure and thin-shell instabilities limit the compression; with f this small that is a physics uncertainty, not a numerics one. It should be shown as such, for example by giving the result with the compression of the first iteration.
2. At n_e of 1e13–1e15 the NLTE solve moves towards LTE. The solver handles this, but iteration counts may rise.
3. The hot phase is bremsstrahlung by default. CIE is better for the 1e5–1e6 K part (about 2 % of the shock energy under the isobaric uniform-T law), but the CHIANTI table is not distributable, so the default stays bremsstrahlung.

## 5. Option (b): resolved-shock regrid — not recommended as the fix

- The cooling length down to 1e4 K is far smaller than a cell. A regrid would have to build the sub-cell structure from the same jump conditions as (a): the same physics, plus new grid machinery.
- New cells mean re-interpolating mass and the lum column. That conflicts with the provenance rule (keep the radiation-hydro values).
- Resolved hot-phase cells at 1e7 K would enter the NLTE/thermal solve, which is not built for that regime. They would still need the cooling-flow source.
- The cost is many more cells (Sobolev, DDMC, NLTE).

The pending "Icn resolved-shock rebuild" is a separate input question: D22U12S has no shock cells under the current criterion, so (a) does not touch it.

## 6. Proposed steps (each needs approval)

1. Input-only probe (no Fortran; queued). The U1 T-solved X30 run plus an 'fcl' column in input.str: f from §4 for c46–50 with T_e = 1e4 K, 1 elsewhere. MC niter 2 + FI nes 0. This tests the sign and size (c49–50 T, He-ionising rates, 2³S, 5876, L) before any code. The fixed T_cds is an experiment device only, not a default.
2. If the probe moves the model the right way while conserving L: the Fortran in §4. This needs the user's approval, then off-byte-identical tests and regress_analogs, then a default proposal to the user.
