# SuperLite CSM-physics branch (`csm-physics`)

Goal: spectra of interacting supernovae — from no CSM to dense winds and shells of
any mass — that can be compared with observations, with physically correct NLTE line
formation, non-monotonic velocity fields and radiation transport through shocks.

This file records (1) what the released code gets wrong for that goal, (2) what
stages 1 and 2 of this branch change and how they are validated, (3) the roadmap
and (4) results.

## 1. Assessment of the released code (HEAD 176d0a9)

| # | Where | What | Consequence for interacting SNe |
|---|---|---|---|
| 1 | `SOURCE/sourceenergy.f90`, `SOURCE/interior_source.f90` | Every cell emits a blackbody *surface* at its radiation temperature: energy ∝ r² T_rad⁴, normalized to `in_L_bol`, Planck spectrum, directions outward only (μ = √r). | Optically thin CSM cells emit continuum they cannot emit; the energy goes where r is large, not where it is generated (shock, inner boundary). Line emission only appears after absorption. |
| 2 | `GAS/physical_opacity_nlte.f` | The "NLTE" H rate equations use J_ν = B_ν(T_gas) for every line, so bound-bound rates are in detailed balance at T_gas (excitation ≈ LTE). The photoionization fit gives ~10⁻²² s⁻¹ (negligible); the recombination term is evaluated at T_rad and lacks n_e. Ionization comes from LTE Saha (`GAS/eos_update.f`). | Balmer source functions near LTE at the local gas temperature → P-Cygni/absorption profiles, flat decrements; no photoionization–recombination physics. |
| 3 | `GAS/physical_opacity*.f` | Line opacity is the line strength smeared over the group width (no Sobolev saturation) and treated as true absorption with thermal re-emission over the whole spectrum (ε = 1). | An optically thick Balmer line is a thermalization sink: absorbed Hα energy is re-emitted mostly at other wavelengths. |
| 4 | `TRANSPORT1/transport11.f90` | At a Doppler (group-crossing) event the lab wavelength is reset with the Doppler factor *before* the move (`elabfactold`), so it jumps redward at every crossing; free-streaming photons drift redward by about the comoving velocity range they cross. The crossing distance uses ∇·v/3 (exact only for v ∝ r); blueshifts are decided from dv/dr alone. | Line profiles shifted and distorted (A4 day 20: Hα absorption trough at −1000 instead of −4000 km/s); non-monotonic flows (ejecta → shock → slow wind) treated approximately. |
| 5 | `transport11.f90` | Thomson scattering is coherent in the comoving frame. | No electron-scattering wings (the hallmark of SN IIn line profiles). |
| 6 | whole code | No shock physics: the gas temperature comes from the hydro code (single temperature, shocks smeared over zones, ~10⁴ K at day 20 in A4), no EUV/X-ray emission from shocks. | The unshocked CSM cannot be photoionized → no narrow recombination lines. |
| 7 | `mpimod_mpi.f` `reduce_gridtally` | The energy tally is reduced to rank 0 only, but every rank updates T_rad from it (`nlte_rad_est`). | With `in_niter > 1` and several MPI ranks, T_rad and the source distribution differ between ranks. |
| 8 | build/inputs | LAPACK never linked (CMake variable typo); gfortran ≥ 10 needs `-fallow-argument-mismatch`; `read_fluxgrid` never sets the number of bins (file flux grids never worked); Testsuite A4 10/20/30 d: `in_ndim` ≠ cells in `input.str`, unknown `ni56` column, day-5 `in_L_bol`. | — |
| 9 | atomic data | H lines at vacuum wavelengths (recomputed from level energies), metal lines at air wavelengths. | 83 km/s offset of the H lines relative to metals and to observed (air) spectra. |
| 10 | design | Time-independent snapshot; no non-thermal (γ-ray, X-ray) excitation/ionization; NLTE only for H; no light-travel time. | SNe II lose Hα too early without time-dependent ionization and non-thermal excitation; He lines LTE. |
| 11 | `GAS/physical_opacity*.f` | Free-free opacity counts every atom as a fully ionized ion of nuclear charge Z (`iz**2*gas_natomfr`, times n_atom n_e). | Neutral gas (e.g. CSM beyond the ionization front) gets free-free opacity and emission as if fully ionized; metals are weighted by Z² (Fe: 676). |
| 12 | `nltemod.f` | `nlte_dealloc` loops over NLTE data that is never allocated when the bb opacity is off. | Segmentation fault at exit of continuum-only runs (after the output is written). |
| 13 | `ionsmod.f` `ions_solve_eos` | Partition functions are computed only while they are all zero, i.e. once, at the temperature of the first cell of each rank, and reused for every cell and iteration. | LTE ionization balance and level populations of all elements use partition functions at the wrong temperature, different on each MPI rank. |
| 14 | `ionsmod.f` `ions_nebular` (`in_nebular`, experimental) | ζ and the ionization energy in δ are taken from the next ion up (data.zeta is indexed by the charge of the recombining ion: ζ = 0 for H); the Saha factor is evaluated at the gas temperature instead of T_R; W is geometric from one photospheric radius. | Not used by this branch; `in_tion = 'nebu'` is a corrected implementation with Monte Carlo W and T_R. |

## 2. Stage 1 (this branch)

All new physics is switchable; with the switches off the code reproduces the released
behaviour except for the bug fixes in rows 4 (exact Doppler, switch back with
`in_trn_doplegacy = t`), 7 and 8.

| Switch | Physics | Code |
|---|---|---|
| (default) `in_trn_doplegacy = f` | Exact distance to the next comoving group boundary (or H line) for the cell's linear v(r) of any slope; up to two stationary points of μv along a path, so blueshifts and repeated crossings in decelerating and non-monotonic flows are exact. Lab wavelength conserved in free flight. | `TRANSPORT1/dopplermod.f90` |
| `in_thm_thermal = t` | Thomson scattering off Maxwellian electrons: electron-rest-frame boost, isotropic or dipole, Compton recoil. Broadening √(2(1−cosθ)kT/m_ec²) per scattering, Kompaneets mean shift. | `TRANSPORT1/comptonmod.f90` |
| `in_nlteh = t` (+ `in_nlte = t`) | NLTE hydrogen, n-resolved atom (`in_nlteh_nlev` = 30): Johnson (1972) f-values and Gaunt factors, Milne-relation recombination, collision rates from `Atoms/data.nlte.h1`, Seaton ionization, three-body recombination, 2s–1s two-photon decay. Photoionization by the Monte Carlo J_ν; line rates in the Sobolev approximation with the **direction-dependent** gradient Q(μ) = μ²dv/dr + (1−μ²)v/r and the resonance estimator of the incident intensity. | `nltehmod.f90`, `GAS/nlteh_gas_update.f90` |
| (with `in_nlteh`) | H lines are Sobolev resonance events in the transport (found with the exact crossing, so a line can be met several times in a non-monotonic flow), interaction probability 1−e^{−τ(μ)}. Lucy's macro-atom with k-packets for the energy flow through H (recombination cascades, fluorescence, collisional excitation of hot gas), solved per cell as an absorbing Markov chain. H bound-free opacity from all levels (Balmer, Paschen continua). | `nltehtrmod.f90`, `transport11.f90` |
| `in_srctype = 'lumg'` | Energy injected where the hydro L(r) grows outward (`lum` column), plus L at the inner boundary; emitted isotropically with the local emissivity (k-packets). The inner-boundary packets have a Planck spectrum at the input radiation temperature of the innermost cell (or `in_srcmax`), held fixed: following the Monte Carlo radiation temperature of that cell fed back on itself (harder injection → more trapping near the boundary → higher T_rad), +18 % in four iterations in the CMFGEN benchmark. | `SOURCE/sourceenergy.f90`, `interior_source.f90`, `boundary_source.f90` |
| `in_innerbc` (`refl`, `thrm`, `absb`) | The inner boundary of a grid with a hollow core (r_in > 0) is a surface of the innermost cell: a packet that reaches it is reflected with a Lambertian direction (`refl`, default), re-emitted with a Lambertian direction and the Planck spectrum at `in_srcmax` or the input T_rad of the innermost cell (`thrm`, comoving energy conserved), or absorbed (`absb`). Before (released code), the inward rays of the innermost cell crossed the core as part of the cell, with its opacity and their path in its J, and the reflection had a uniform μ: the J of the thin innermost cell of the CMFGEN benchmark (1.3×10¹¹ cm) was 2.1–2.8 times CMFGEN's; it now follows its neighbour, and no other cell or the spectrum changes by more than 2 %. Homologous flows hardly saw it: an inward photon met a group boundary inside the core. | `TRANSPORT1/transport11.f90` |
| `in_srcdiff` | The luminosity of the inner boundary (`lumg`) injected with the flux spectrum of the diffusion approximation, H_ν ∝ (∂B_ν/∂T)/χ_ν with the extinction of the innermost cell (Rosseland weighting; T = `in_srcmax` or the input T_rad of the innermost cell), as CMFGEN's inner boundary, instead of the Planck spectrum. For a grey opacity the Planck spectrum has (x/4)eˣ/(eˣ − 1) times the diffusion flux (x = hν/kT): at 17 000 K 2.1 times less at 1000 Å and 2.1 times more at 6000 Å. In the H/He benchmark it raises J at 925–1020 Å by at most 4 % in any cell (one iteration on the same populations, `bcG_d` against `bcG_ref`), a thermalizing boundary (`in_innerbc = 'thrm'`, `bcG_t`) by 2–10 %: the innermost cells reprocess the injected spectrum, and neither accounts for SuperLite's far-UV J being 0.7–0.9 times CMFGEN's (§4.4). | `SOURCE/boundary_source.f90` |
| `in_shock_dvmin`, `in_shock_tmax` | Shock cells (velocity drop > 50 km/s and 2 % per cell, ≥ `in_shock_dvmin` per shock) emit their injected energy as a radiatively cooling flow: T uniform between T_gas and min(T_postshock, `in_shock_tmax`) (isobaric cooling releases the same energy per unit T), bremsstrahlung shape. Its EUV/X-rays photoionize the CSM and the dense shell. | `SOURCE/shock_temperatures.f90` |
| `in_shock_rs1`, `in_shock_rs2`, `in_shock_rstsh` | Prescribed shock cells (default 0: none): cells `in_shock_rs1`..`in_shock_rs2` are shock cells whatever their velocity, post-shock T `in_shock_rstsh` (≤ 0: `in_shock_tmax`; the cooling flow is capped at `in_shock_tmax` in every shock cell, so a higher `in_shock_rstsh` needs a higher `in_shock_tmax`). Their injected energy leaves as the cooling flow above (CIE spectra with `in_shock_cie`) and does not heat their gas, whose T_e and NLTE populations see only the radiation field. For a reverse shock that the structure does not resolve, where the velocity rises through the shocked ejecta and the finder takes the dense shell instead (D16A02D, §4.11). Off: byte-identical (the three IIn analogs). | `SOURCE/shock_temperatures.f90`, `inputparmod.f` |
| `in_shock_cie` | At each T of the cooling flow the photons follow the spectrum of gas in collisional ionization equilibrium of the cell's composition (lines, free-free, free-bound, two-photon; 10^4.5–10^8 K) instead of bremsstrahlung: at 10⁵–10⁷ K line cooling exceeds bremsstrahlung 10–100 times and comes out in the EUV/soft X-rays and the UV/optical coronal lines. Per-element tables from CHIANTI 11 (Dere et al. 1997; Del Zanna et al. 2021) made with `Tools/chianti_cie_spectra.py` (ChiantiPy; the table is not distributed). The shock cells' emission per group (`shc_group_frac`: the cooling flow over T, CIE or bremsstrahlung, as the source draws it) is part of the emissivity of their source functions, so the photoionizations in their thick groups (local detailed balance) take the shock's EUV photons, as with the X-ray source (`in_xray_*`). | `shockciemod.f90`, `SOURCE/interior_source.f90`, `superlite.f90` (`shock_emnbf`) |
| tools | `Tools/stella2superlite_csm.py`: STELLA profile → `input.str` with `lum`, whole CSM, shock-preserving zone merging, recommended `input.par`. `Tools/make_wlgrid.py`: 100 km/s groups and flux bins in the optical, coarse elsewhere, with group boundaries at the main bound-free edges (H, He, abundant metals; `--from` adds them to an existing grid): in a group across an edge the cross-section is the group average, so the photons of the lines that converge on the edge from the red photoionize. In the H/He benchmark the n = 4 edge (14 588 Å) inside a 1000 km/s group lowered b₅ by up to 40 % below CMFGEN's in the inner wind (Pβ forms there); with the edge as a boundary b₅ agrees within 5 % (§4.4). Use edge-aligned grids for line work. | `Tools/` |

### Validation

Unit tests (`Tests/unit/`, build with gfortran + LAPACK):

| Test | Checks | Result |
|---|---|---|
| `test_doppler` | 20 000 random cells (accelerating, decelerating, non-monotonic): crossing distance and direction against a brute-force scan | distance to 5×10⁻⁶ of the path (scan resolution), boundary hit to 10⁻¹¹ |
| `test_compton` | ⟨Δν/ν⟩ = (4kT − hν)/m_ec², ⟨(Δν/ν)²⟩ = 2kT/m_ec², exact recoil averages (1 Å), isotropy | 0.3 % (variance), within 1σ (mean) |
| `test_nlteh` | hydrogenic data; α_B against Hui & Gnedin (1997); J = B(T) ⇒ Saha–Boltzmann at 10⁶–10¹⁴ cm⁻³; Case B decrement | LTE to < 0.3 %; Case B Hα/Hβ = 2.74 (l-bundled atom at 10⁴ cm⁻³; Storey & Hummer 2.86 for l-resolved) |
| `test_macroatom` | macro-atom Hα/Hβ energy per recombination against the statistical-equilibrium emissivities | 2.720 ± 0.020 vs 2.737 |

Integration tests and the comparison with observed SNe IIn: see §4.

### Stage 2

| Switch | Physics | Code |
|---|---|---|
| (with `in_nlteh`) | A line photon leaves its Sobolev resonance in direction μ with probability ∝ β(μ) = (1−e^{−τ(μ)})/τ(μ), after resonance absorption and after macro-atom emission. Isotropic in homologous flows; in a constant-velocity wind photons cannot escape radially (τ → ∞). | `transport11.f90` (`line_mu`) |
| `in_bbsobolev = t` | Lines of the LTE elements: Sobolev expansion opacity with the local gradient, averaged over directions, (1/(λΔν))⟨\|Q\|(1−e^{−K/\|Q\|})⟩, instead of the line strength smeared over the group (which overestimates a thick line by its τ, up to 10⁶ in a slow CSM). | `bbsobmod.f90`, `GAS/physical_opacity*.f` |
| `in_bbeps = -1` | A line interaction thermalizes the photon with probability ε = X/(X+β), X = C_ul/A_ul = 20.6 λ³ n_e P(ΔE/kT)/√T (van Regemorter 1962), β the Sobolev escape probability; otherwise coherent scattering in the comoving frame (new IMC event; part of the extinction in the DDMC thresholds and leakage). `in_bbeps` ∈ [0,1] sets a constant ε; 1 is the released code. | `bbsobmod.f90`, `transport11.f90`, `diffusion11.f90`, `leakage_opacity11.f90` |
| `in_tesolve = t` | Electron temperature from the thermal balance with the radiation field of the previous iteration: LTE opacities 4π Σ κ(B(T)−J); H photoionization heating, recombination and collisional cooling with the H populations re-solved at every trial T; Compton heating/cooling with induced scattering; energy injected outside shocks. Damped (`in_te_damp`) between iterations. | `tebalmod.f90`, `GAS/te_update.f90` |
| `in_tion` | Ionization/excitation of the LTE elements: Saha–Boltzmann at the hydro temperature (`'hydr'`, default) or at T_e (`'elec'`), or the modified nebular approximation (Mazzali & Lucy 1993) with the radiation temperature (mean frequency) and dilution W of the Monte Carlo field of each cell and T_e (`'nebu'`; reduces to Saha for W = 1, T_e = T_R). Saha at T_e over-ionizes metals in a dilute field; at the hydro temperature they stay too neutral where the gas is photoionized and hot. | `GAS/eos_update.f`, `GAS/te_update.f90` (`nebular_wtr`), `ionsmod.f` (`ions_nebular_mc`) |
| `in_nt_emin = 100` | Photons above 100 eV make fast photoelectrons whose energy heats the gas, ionizes and excites H in the shares of Shull & van Steenberg (1985): in the transport (absorbed X-ray packets go to the k-pool, the H continuum or H n = 2), in the H rate equations (non-thermal ionization and 1→2 rates from the absorbed X-ray power) and in the thermal balance (only the heat share heats). | `nltehtrmod.f90`, `nltehmod.f90`, `tebalmod.f90` |
| (default) `in_fflegacy = f` | Free-free opacity from the ion charges of the EOS (NLTE H II fraction for H) instead of nuclear charges for all atoms (row 11). | `GAS/physical_opacity*.f`, `GAS/eos_update.f` |

Fixes: the H bound-free opacity of stage 1 stopped at the Lyman edge (the level loop
exited at n = 1 instead of skipping levels with thresholds above the frequency), so
the Balmer, Paschen, ... continua were missing from the transport (the rate equations
were right); OpenMP clauses; rows 11, 12 and 13.  NaN in the absorption or emission
opacity now stops the run (the released code printed a warning per cell and group and
went on).

Validation:

| Test | Checks | Result |
|---|---|---|
| `Tests/benchmarks/wind` | pure-scattering Sobolev line in constant-velocity, β-law and homologous winds against the formal solution with direction-dependent escape (`sobolev.py`); non-monotonic flows (a IIn-like shell: homologous ejecta to 2000 km/s, a fall to a 200 km/s CSM; an accelerating then decelerating wind) against the generalized Sobolev solution of Rybicki & Hummer (1978) with the coupling of all the resonances of a ray (`sobolev_nl.py`); the resonance estimator of the incident intensity per cell against ⟨I_inc⟩ and, β-weighted (`in_nltex_jbbeta`), against S (`compare_s.py`) | χ²/dof = 1.17, 1.34 (v = const, τ₀ = 3, 30), 0.98, 0.99 (β law), 1.20 (homologous); isotropic re-emission (stage 1): 5.15 (8σ in the trough). Shell 1.14 (40 km/s bins at the CSM's narrow absorption: 0.93), accelerating–decelerating 1.20, where the profile of the local Sobolev S (no coupling, off by up to 1300 %) has 27.8 (19.6σ); Rybicki & Hummer's decelerating wind v ∝ r^(−1/2) out to 100 R_c (τ₀ = 100) 1.65 against 15.2 for their disconnected approximation, line-centre flux 1.34 times the disconnected one (theirs: 1.35). The reference itself reproduces their Table 2 (S within 5 %, `rh78_table2.py`). Incident intensity: β-weighted against S 0.83, 1.47, 1.09, 1.00 (constant velocity, shell, accelerating–decelerating, Rybicki & Hummer; cells with ≥ 100 events), where ⟨I_inc⟩/S reaches 129, 30, 10 and 2.6 |
| `test_bbsob` | angle-averaged expansion opacity against a brute-force angle integral for random accelerating, decelerating and compressing gradients; thin and thick limits; homologous (1−e^{−Kt})/t; van Regemorter table | 0.26 % (worst case), exact limits |
| `test_tebal` | Planck field J = B(T₀) with LTE opacities and NLTE H must return T₀; pure-H nebula around a 4×10⁴ K star | T₀ to 0.2 % at n_H = 10⁸ and 10¹³ cm⁻³ from both sides; 21 500 K |
| `test_nebular` | modified nebular approximation: W = 1, T_e = T_R reproduces the LTE Saha solution (all elements, 6000–20 000 K, 10⁹ and 10¹³ cm⁻³); ionization falls with dilution | fractions to 10⁻⁸; monotonic |
| all unit tests | `SL_BUILD=<build> Tests/unit/run_tests.sh` | pass |
| regression | stage-2 switches off and `in_fflegacy = t`: LTE runs bit-identical to stage 1 before the partition-function fix (row 13), which changes every LTE run | identical |

### Stage 3: NLTE for all abundant elements

Stage 3 replaces the H-only machinery by one framework for any set of ions (the
built-in H atom of stage 1 is one of them; `nltehtrmod.f90` is gone, its transport and
macro-atom are `nltextrmod.f90`; `GAS/nlteh_gas_update.f90` is
`GAS/nltex_gas_update.f90`; `test_macroatom` is part of `test_nltex`).

| Switch | Physics | Code |
|---|---|---|
| `in_nltex_atoms`, `in_nltex_dir` | Model atoms converted from the CMFGEN atomic data (Hillier & Miller 1998; `Tools/cmfgen2superlite_atom.py`, `Tools/make_nlte_atoms.sh`; the data carry no license statement, so the converted files are not distributed): levels, f-values, collision strengths Ω(T) (missing pairs as in CMFGEN: van Regemorter with the Auer & Mihalas or ion Gaunt factors, Ω_set; Seaton ionization), photoionization cross-sections of every CMFGEN type; further routes to excited terms of the next ion are added to the route to the ground state (exact for a final term in Boltzmann equilibrium with the ground state). Default set: He I–II, C I–IV, N I–V, O I–VI (the high ions of flash-ionized CSM: N V 4604/4620, O V, O VI 3811/3834), Ne I–III, Na I–II, Mg I–III, Si I–IV, S I–IV, Ca I–III, Fe I–IV, Co II–IV, Ni II–IV (≈ 2000 states, 14 000 lines). | `nlteatommod.f90` |
| (with the atoms) | Statistical equilibrium of each element over all its ions and the next ion (top state): Sobolev bound-bound rates with the Q(μ) escape probabilities and resonance estimators of the incident J (a line with fewer than 30 crossings in a cell takes the J of its group without the photons of the group's lines that have kept their frequency history since their emission: in an expanding flow those only redshift away from their line, so the incident intensity is the continuum's, as in CMFGEN's Sobolev option; §4.4); photoionization and stimulated recombination by the Monte Carlo J of the groups; spontaneous recombination from the Milne relation, integrated accurately (the stage-1 H tables overestimated α of high n at high T by up to 70 %); collisional excitation, ionization and three-body recombination; two-photon decays; non-thermal ionization and excitation of H and He (Shull & van Steenberg 1985, He shares scaled with n_He/n_H). Populations, escape probabilities and n_e iterated together per cell. | `nltexmod.f90` |
| (with the atoms) | Every model-atom line is a Sobolev resonance in the transport; one macro-atom per element (Lucy 2002, 2003) with a shared k-packet pool, its internal transitions solved per cell as an absorbing Markov chain; bound-free absorption from every level with stimulated recombination. The absorbing level is chosen exactly with n_l σ_l(ν) and without a walk over all levels (13 000 in the ζ Pup set): per cell and each of 256 blocks of groups, the 256 levels of largest n_l max σ_l form a list, and a uniform number on [0, s + R) picks from the list below its weight s at the group. Above s, the other levels (bound R) are walked, and a number beyond their weight is drawn again. The walk happens with probability R/(s + R), 8×10⁻⁴ on average for the 44 ions at 25 000 K. | `nltextrmod.f90`, `TRANSPORT1/transport11.f90` |
| super-levels (the `--ftos` column of the model atoms) | CMFGEN's super-levels (F_TO_S assignments of the atomic data): the levels of a super-level share its departure coefficient, Boltzmann at T_e within it. The statistical equilibrium, the macro-atom (state energies: the Boltzmann mean of the levels; emitted energies those of the level pairs) and the thermal balance run over the super-levels; lines, bound-free opacity and emission channels keep the full levels. Collision rates between super-levels are summed without a loop over all level pairs (Ω_set pairs by running counts, own-Ω pairs as corrections). Lines within a super-level are thermal (absorbed into and emitted by the k-packet, cooling n_u A β hν). The atoms can then reach their ionization limits: Fe II 827 levels in 209 super-levels instead of 100 levels. | `nlteatommod.f90`, `nltexmod.f90`, `nltextrmod.f90`, `tebalmod.f90` |
| `in_nltex_chgexch` (default `chgexch.dat` in `in_nltex_dir`) | Charge exchange among the NLTE elements (CMFGEN's reactions: C, N, O, Fe, Co, Ni ions with H; C, N ions with He; Kingdon & Ferland 1996 fits; `Tools/cmfgen2superlite_chgexch.py`): forward rates into the product term with Boltzmann level shares, reverse rates by detailed balance with the model's own levels and ionization energies, the released energy heats the gas. In partially ionized H it sets O I/O II and Fe II/Fe III (Fe III + H⁰: ≈ 10⁻⁹ cm³ s⁻¹, orders of magnitude above radiative recombination). | `nlteatommod.f90`, `nltexmod.f90` |
| `DIE` of `Tools/make_nlte_atoms.sh` (`--die` of the converter) | Low-temperature dielectronic recombination as in CMFGEN (`[DIE_XzV]`, `RD_PHOT_DIE_V1`). Each transition of CMFGEN's `die_data` (C III, N IV, O V, Co II, Sc I–II; `DIE_FILE=htdr_data` for the larger C III and S V sets) runs from an autoionizing level, in LTE with the next ion, to a model level. It becomes a resonance of strength πe²f/mc in that level's cross-section, at the frequency of the stabilizing transition (Gaussian, 1000 km/s, `VSM_DIE`). Three things follow: the Milne recombination through it is the LTE population of the autoionizing level times A; photoionization through it counts as bound-free opacity; and its recombination photons fall at the stabilizing line. The default `wi` adds only the transitions from levels that cannot autoionize in LS coupling, since the others are already resonances of the Opacity-Project cross-sections. At 10⁴ K, C IV→C III recombination rises from 7.8×10⁻¹² to 1.6×10⁻¹¹ cm³ s⁻¹ and N V→N IV from 6.7×10⁻¹² to 1.1×10⁻¹¹. | `Tools/cmfgen2superlite_atom.py` |
| (with the atoms) | Lines of the line list of NLTE ions whose upper level lies above the model atom, and lines of the top ion, stay in the Sobolev expansion opacity, the lower level populated from the NLTE population of the highest model level at or below it with Boltzmann excitation at T_e: the truncated Fe-group atoms (35–50 % of the ionization energy) keep their UV blanketing. `in_nltex_bbext = f` leaves them out: only the lines of the model atoms, as a CMFGEN model with the same atoms (for benchmarks: with them SuperLite's J at 912–4000 Å in the full-metal wind was 1.2–1.7 times CMFGEN's on CMFGEN's own populations, without them 1.0–1.2, §4.4). | `GAS/physical_opacity_nlte.f` |
| `in_nltex_dis` | Level dissolution by the plasma microfield (Hummer & Mihalas 1988), as CMFGEN's `DO_DIS`, with the occupation-probability fit of Hubeny, Hummer & Lanz (1994) that CMFGEN's `OCCUPATION_PROB` uses: per cell b = (8.589×10¹⁴ N_ion^{1/3}/n_e)^{1.5}, a = 0.0009 n_e^{1/6}/√T, x = (1+a)^{3.15} (N_ion: all ions); per level of effective quantum number n (Z the charge seen by the outer electron) K = 16n/(3(n+1)²) (1 for n ≤ 3), β = (K Z³/n⁴)^{1.5} b, f = 1.091 (x + 4(Z−1)a) β²/(7.782 + xβ), w = f/(1+f), and w = 1 for n ≤ 2Z. The LTE population of a level carries w: the Saha–Boltzmann populations, the recombination and three-body rates into the level, its share in a super-level, and the electron-impact de-excitations (by the ratio of the states' mean w, for detailed balance). Every bound-free continuum goes on below its edge into the dissolved upper levels with the threshold cross-section times 1 − w(n*), n* = √(R Z²/(ν₀ − ν)), down to 0.8 ν₀ and where 1 − w > 10⁻⁴ (CMFGEN's `QUAD_MULTI` and `PHOT_DIS_PARAMETER`): in the photoionization and recombination rates, the opacity and emissivity, the macro-atom (the absorbing level of a bound-free absorption; recombination photons below the edge with their share of the level's recombinations) and the thermal balance (a dissolved photoionization takes h(ν₀ − ν) from the gas, a dissolved recombination gives it back). The lines are not changed, as in CMFGEN. At the densities of a IIn wind (n_e = 10⁹–10¹¹ cm⁻³) only levels above n ≈ 35–60 dissolve and the Balmer continuum moves 5–12 Å to the red; in a dense shell (n_e = 10¹³, A7's has 3–5×10¹²) the levels above n ≈ 20 dissolve and it reaches ≈ 3700 Å. In the H/He benchmark (four iterations from `cmf_hhe_e4`, formal integral with 12 scattering passes) it changes b₂–b₈ by < 2 % where the Balmer lines form, the flux at 3640–3660 Å by −1 to −2.4 % and the continuum elsewhere by < 1 %, and Hα, Hβ, Pβ by +1.6, +1.3, +0.7 % (108.0, 23.0, 54.2 Å against 106.3, 22.7, 53.8 Å without it; CMFGEN `ies` 100.9, 21.1, 55.2 Å); the transport of the iterations took 10–25 % longer. In A7 (four iterations from `s10_A7p` with 2¹⁶ packets, `s10_A7d` against `s10_A7nd`) the differences stay within the scatter of the unconverged CSM (±5–10 % in the bands of the formal integral, EW5(Hα) 248 against 257 Å), and an iteration took 20–25 % longer (the statistical equilibrium 25–40 %, the transport 10–15 %). Off by default (CMFGEN's IIn benchmark models have it on). | `nltedismod.f90`, `nltexmod.f90` (`nx_lte`, `nx_el_rates`), `nltextrmod.f90` (`nxt_tables`, `bfsig`, `nxt_bffreq`), `GAS/physical_opacity_nlte.f`, `tebalmod.f90` |
| `in_nltex_jbwin` (km/s, experimental; 0: off) | Incident intensity of the Sobolev lines from the flights in a window next to each line on the side its photons drift in from (to the blue of the line for a flight whose comoving wavelength grows), `in_nltex_jbwin` wide or up to the next line with a Sobolev depth ≥ 0.1: the path-length estimator of J_ν there, where it has at least 30 effective samples (the square of the sum of the contributions over the sum of their squares), before the resonance estimator. A drift across the window adds e c/(ν\|Q\|), as a resonance crossing; where electrons scatter a photon many times while it drifts through the window (a slow, electron-scattering CSM) every flight in the window adds to the estimate, and unlike the group J without the line's own photons it counts the photons of the line that drift back into it (scattered by electrons to the incident side, or emitted in a flow whose projected velocity gradient changes sign along their path). Aimed at the decelerating CSM of A7, where the resonance estimator of Hα is starved and the line falls back to the J of its group: on the held populations of `s10_A7p` with 2¹⁸ packets (one iteration, `s10_A7z300`, window 300 km/s) the resonance estimator has a median of 6 crossings per CSM cell (at most 14), the window 15–84 effective samples (median 42), at least 30 in 43 of the 53 CSM cells, where it gives J/B of Hα 0.15–0.60 (median 0.41) against the group J's 0.06–0.59 (median 0.31). (With 2¹⁶ packets, as the A7 runs from `s10_A7c` on had through `in_niter_early`, it had 2–19 samples and was never used.) | `nltextrmod.f90` (`nxt_window_tally`, `nxt_tally_finish`), `particle_advance.f90` |
| (with the atoms) | Core-shell X-ray absorption of the NLTE ions (Verner & Yakovlev 1995; the model atoms describe the valence shell), absorbed into fast photoelectrons. | `bfxsmod.f`, `GAS/physical_opacity_nlte.f` |
| `in_rayleigh` (with `in_bbsobolev`) | Rayleigh scattering by H I in the ground state, in the scattering opacity, as CMFGEN's `INC_RAY`. `'lyman'`: the Kramers–Heisenberg amplitude A(x) = Σ_n f_n x²/(x_n² − x²) + ∫ (df/dx′) x²/(x′² − x²) dx′ (x = ν/ν₁) over the Lyman resonances (hydrogenic f_n, n = 2–200) and the 1s continuum (the exact hydrogenic cross-section), σ = σ_T A² (Nussbaumer, Schmid & Vogel 1989; Lee & Kim 2004). Next to a resonance (n ≤ 4) it is capped at 10⁴ f_n² σ_T, as CMFGEN's `RAYLEIGH_SCAT`: 1732 σ_T within ≈ 1500 km/s of Lyα, where the lines carry their cores. Above the Lyman limit it is σ_T (1 + 1.66/√x) (Gavrila 1967), and far from the resonances Rayleigh's 1.265 σ_T x⁴. Group means over the sub-groups; coherent in the comoving frame. `'kurucz'` (default): Kurucz's (1970) fit, capped at Lyα, without the Lorentz wings of the Lyman lines (the earlier treatment). `'lymes'` (benchmark; needs `in_thm_thermal`): as `'lyman'`, but redistributed by the thermal electrons, as CMFGEN's incoherent scattering (`COH_ES = F`) treats it. `'none'`: off. In the IIn wind the Lyα wing gives the H I scattering a depth of 25–40 near Lyα above the photosphere (12 at 6×10¹⁵ cm), against 0.1–3.5 for the electrons. On CMFGEN's own populations it takes SuperLite's J at 1210–1220 Å from 7.0, 5.0, 2.4 and 1.5 times CMFGEN's to 1.6, 1.2, 1.05 and 0.86 times at 1.10, 1.13, 1.65 and 3.6×10¹⁵ cm (§4.4). `test_rayleigh`. | `rayleighmod.f90`, `GAS/physical_opacity_nlte.f`, `TRANSPORT1/transport11.f90` |
| `in_tesolve` | Thermal balance with all NLTE elements: photoionization heating, recombination and collisional cooling from the model atoms, charge exchange, the LTE opacities of the remaining elements, Compton, deposition; every element re-solved at the first trial T, then those whose terms, with their gross collisional exchange, are at least 1 % of the non-collisional terms (a held population gives the wrong T dependence of radiatively pumped levels, and an element held in collisional balance pins the root at the old T: §4.10). | `tebalmod.f90`, `GAS/te_update.f90` |
| `in_te_damped` (default f; with `in_tesolve`) | The thermal balance at each trial T uses the populations of that T damped toward the stored state with the weight of the next statistical equilibrium (`nxt_popweight`: `in_nltex_damp`, or the per-cell weight of the damping section), x_old^(1−w) x_T^w per state, renormalized per element, with n_e from them; the escape probabilities stay those of the solve. The stored state follows the solution only by w per iteration, so without the option the balance is that of a state the gas does not reach: where the solve overshoots (a Λ iteration of the Lyman continuum in a group with Λ* = 0, §4.16) the heating of the undamped H I ground was 3.3 times that of the stored state. `output.teconv_NNNN` (one per rank, rewritten every iteration; whatever the option) lists per cell the undamped change of the last statistical equilibrium, whether a trial solve hit its iteration limit, |T_root/T_e − 1|, the weight and the error flag. Off it is byte-identical to the code before it: the u0e20_4 state, 2 Monte Carlo iterations, all 31 outputs compared; the FI-only reruns of E8, JT6 and 40c give identical `fi_spectrum`, `fi_jes` and `fi_jcheck`, and `regress_analogs.py` passes for iin_D16A02D, iin_D16A20H and iin_D16A40. On the 20 d U0 state it changes little (u0d_5 against u0e20_5, both 2 iterations from u0e20_4): the weights are 0.56–0.98 (0.79 at the reverse shock, cells 60–61; 0.94 in cells 94–108), T_e changes by a median of 1.0 % and at most 4.3 % (cell 20), the roots of cells 6–22 fall by 1–8 % (cell 14 24.3 → 22.4 kK), cell 61 goes 71.8 → 70.2 kK (root 75.7 → 72.4), and the outer CSM is unchanged (cells 94–105 at 41–46 kK with roots 48–59 kK, no root in cells 108–119); MC FUV share 0.319 in both. So the populations' lag is not what heats the outer CSM, and the runaway there stays with the top-state shells (§4.16). The `nltex_resid` column of `output.teconv` is 0 in this run (the array is not filled with these settings). Not a default. | `tebalmod.f90` (`te_damp_pop`), `GAS/te_update.f90`, `nltextrmod.f90` (`nxt_popweight`), `inputparmod.f`, `superlite.f90` |
| `in_niter_early`, `in_src_n2s_early` | Fewer source packets in the first iterations, while the gas state converges. | `superlite.f90` |
| `in_xray_table`, `in_xray_ff1/2`, `in_xray_t1/2`, `in_xray_v1/2`, `in_xray_smooth` | X-ray emission of shocks embedded in a wind as CMFGEN's `INC_XRAYS`, for winds and CMFGEN benchmarks. Up to two components, with filling factor f_k, shock temperature T_k and onset velocity V_k, emit η_ν = Σ_k e^{−V_k/v} f_k² Λ_ν(T_k) n_e,X N_atom. Λ_ν comes from CMFGEN's plasma table (`RS_XRAY_FLUXES` format; APEC spectra in `atomic/misc/gal_xray_hr.dat`, linear in log T). n_e,X counts H and He as fully ionized and 6 electrons per heavier atom; the densities are those of the smooth wind (`X_SM_WIND`). The power is mechanical, added to the injected energy and not to the thermal pool. The emission per group (`xs_group_emis`) is part of the emissivity of the source functions (`grd_emnbf`): the source function of the groups in local detailed balance and of the DDMC spectra, and the emissivity of the formal integral, as CMFGEN's source function holds its X-ray emissivity. In a group thick enough for local detailed balance the X-ray photons are absorbed near where they are emitted, so the photoionizations there take them only through S: without it the rates had J = S of the gas alone, and the X-ray-irradiated H/He wind kept the He ionization of the wind without X-rays (§4.4). | `xraysrcmod.f90`, `SOURCE/sourceenergy.f90`, `SOURCE/interior_source.f90`, `superlite.f90` (`xray_emnbf`) |
| `fcl` column of `input.str` | Microclumping as in CMFGEN (Hillier & Miller 1999): the gas sits in clumps filling a fraction f of each cell's volume, with empty space between them. The gas state (EOS, NLTE populations, n_e, thermal balance, opacities and emissivities per unit volume) is that of the clump density ρ/f. The transport takes the volume means, f times these. Sobolev depths are computed with the volume-mean opacity, f K/Q, both in the statistical equilibrium and in the expansion opacity of the LTE lines, so saturated lines are not diluted. Processes ∝ ρ² (recombination, free-free, collisional cooling) are therefore enhanced by 1/f at fixed mean density, and electron scattering is not. Clumped CMFGEN models convert with `Tools/cmfgen_model.py` (RVTJ holds the clump density); clumpy CSM. | `inputstrmod.f`, `GAS/`, `nltextrmod.f90`, `superlite.f90` (`clump_scale`) |
| `in_nltex_ali` | Accelerated lambda iteration of the NLTE bound-free transitions (Rybicki & Hummer 1991, local operator), as CMFGEN converges them. In an optically thick continuum the Monte Carlo J of a cell is mostly the cell's own emission, so iterating the statistical equilibrium against it moves an ionization front by about one optical depth per iteration. For each bound-free pair, the part of J that the cell's own recombination into the level makes, Λ* η/κ, is taken out of the photoionization. The recombinations that the level re-absorbs (share n_l σ/κ) are taken out of its recombination. Λ* = 1 − (1 − e^{−τ})/τ, from the volume-mean absorption depth across the cell. The corrections are equal at the populations with which J was made, so the solution does not change. The on-the-spot cycle drops out, and the populations follow the radiation from elsewhere at once. | `nltexmod.f90` (`nx_el_rates`), `nltextrmod.f90` (`nxt_ali_cell`) |
| `in_nltex_ldb` | Local detailed balance in the groups whose volume-mean absorption depth across a cell is at least this (0: off; default 30 when those groups are DDMC groups, Λ* = 1: not `in_puretran` and `in_trn_tauddmc` ≤ 30; else off, since with pure IMC it over-ionized the H/He wind). The Monte Carlo J of such a group is the cell's own emission, sampled by the few packets emitted in it. Where the group carries a small share of the cell's emission (the Lyman continuum of a cool wind) the estimate is mostly zero, and the on-the-spot cycle (recombination to the ground state, re-absorbed in place) becomes net recombination: case A in place of case B. There the rates use J = Λ* S + J_ext. S = (κ_th B + η)/κ is the source function of the populations with which the packets ran. Λ* = 1 − (1 − 2E₃(τ))/(2τ) is the share of its own emission that a slab of depth τ keeps. J_ext is the radiation from elsewhere: the packets on IMC steps outside the cell of their last thermal or bound-free emission (DDMC packets in a lump are local). The same Λ* takes the cell's own cycle out of the rates, as in the ALI, so the iteration has the fixed point of the exact J and needs no Monte Carlo samples of the local emission. With DDMC (`in_puretran = f`, `in_trn_tauddmc` ≤ `in_nltex_ldb`) these groups are DDMC groups, whose radiation is the diffusion limit: there Λ* = 1 and J = S (to second order in 1/τ), as no external radiation is tallied in them. With DDMC, S holds the net emission of the NLTE lines inside the group: S = (κS_c + η_l)/(κ + κ_l), with η_l = Σ βn_uA hν/(4πΔν) and κ_l = Σ β(n_l B_lu − n_u B_ul) hν/(4πΔν) over the group's lines. A line packet emitted into a thick group of a DDMC cell joins the cell's lump, which J = S would otherwise leave out. Without DDMC, the line packets count in J_ext. These are the Fe III 3d⁶ ⁵D–3d⁵4p lines at 808–866 Å, C II 858 Å and O II 832 Å inside the Lyman continuum of the full-metal IIn wind, and He I 584 Å in an H/He wind. Their photons ionize H there, and before this term the rates never saw them (§4.4). The lines themselves see the continuum alone, Λ*S_c + J_ext (`nxt_jgc`): in their incident intensity where the resonance estimator has no packets, and in the continuum term of their escape (`in_nltex_cdest`). The photons the continuum takes from a line are that line's escape. With the group's S, which holds the line's own emission, C II 904 pumped itself: in the outer wind its upper level 2s2p² ²P rose to 150 times CMFGEN's, and its photons ionized H 20 times too much. DDMC packets in a cell's lump of thick groups are shared among them as the source spectrum (S Δν), not given to the group the packet carries. `output.nltex_ldb` lists per cell the parts Λ*S and J_ext and the Monte Carlo estimate at 228–504 and 504–912 Å. | `nltextrmod.f90` (`nxt_ldb`, `nxt_lsldb`, `nxt_ali_cell`), `particle_advance.f90` |
| `in_nltex_cdest` (default t) | Continuum destruction of the trapped photons of the NLTE lines (Hummer & Rybicki 1985). A photon emitted in a thick line scatters in its core many times before it escapes the resonance zone (β). If an absorption continuum is present, the continuum takes it first with probability P(r) per emission: P(r) = (1/√π)∫ r e^(−x²)/(r + e^(−x²)) dx = −r Li₁/₂(−1/r), where r = κ_c√π v_D/K is the continuum's absorption opacity over the line's opacity at its centre (tabulated as ln(P/(1−P)) to 7×10⁻⁴; small r: (2/√π) r √ln(1/r); large r: 1 − 1/(√2 r)). The rates and the macro-atom take the escape β + (1 − β)P. Their incident intensity takes P times the continuum's J in the line's group (without the lines' own emission, `in_nltex_ldb`), so in LTE the term cancels: P S_c = P S_line. κ_c is the absorption opacity of the line's group from the previous iteration, with the populations' volume, as K. v_D includes the microturbulence. The source function of the groups in local detailed balance holds the lines' net emission with β + P (`in_nltex_ldb`). Inside the Lyman continuum of the full-metal IIn wind the Fe III 3d⁶ ⁵D–3d⁵4p lines (808–866 Å) have r ≈ 5 and C II 858 has r ≈ 0.3, while their escape from the resonance zone is ~10⁻⁶. In CMFGEN's comoving-frame transfer, H I absorbs their photons and ionizes, about 1×10⁻⁶ s⁻¹ per H particle at 1.6×10¹⁵ cm (§4.4); with β alone SuperLite kept them trapped. Lyman lines are untouched (r ~ 10⁻¹⁵ even behind the O I ¹D continuum). He I 584 Å inside the H Lyman continuum has P ≫ β (r ~ 10⁻⁶–10⁻⁴; its β ~ 10⁻⁷), the classic He I 584 → H ionization of nebulae. | `nltexmod.f90` (`nx_pcont`, `nx_el_step`, `nx_solve_cell`), `nltextrmod.f90` (`nxt_tables`, `nxt_gas_solve`, `nxt_ldb`, `nxt_pc`) |
| `in_nltex_cdestf` (default f; with `in_nltex_cdest`) | Line-overlap correction of the continuum destruction. Hummer & Rybicki's P is the result for an isolated line: per line the pump n_l B_lu P J_c of the rates is (P/r) times the continuum's absorption inside that line's core, P/r ≈ (2/√π)√ln(1/r) > 1, and in a line forest whose cores tile a group every line claims the same continuum photons (in truth the continuum's emission inside the overlapping cores). Per group and cell the tables sum Σ n_l B_lu (1 − g_l n_u/g_u n_l) P hν over the group's lines and compare it with the continuum's absorption 4π κ_c Δν (per J_c); where the sum is larger, every P of the group is scaled by the ratio, in the escape (β + P) and in the pump (P J_c) alike, so the term still cancels in LTE. The macro-atom takes the scaled P with the tables, the rates of the next solve the factors of the last tables (`nx_pcsg`; the solve goes element by element, the factor sums all elements' lines of a group). Found in the Icn model E06f (c2): Σ P-pump / continuum absorption is 1.5–2.3 (median) and up to 7.5 in the groups at 504–2000 Å of every cell, also outside the injection zone (cell 24: 287 groups above 1); the macro-atom cannot deliver a pump larger than the continuum's absorption, and Lucy's equilibrium property failed where J_c is large: the line emission n_u A (β + P) hν V of the tables' populations over the Monte Carlo's line de-activations of the same iteration (scratch tally) was 1.88 in the injection cells 30–36, flat over iterations (1.97 at cell 34; 1.02 at cells 24 and 46), while the line absorption the rates assume matched the packets' to 1.00–1.03 in the optical but not at < 1000 Å (8100 against 780 ×10⁴¹ erg/s). The formal integral integrates those populations, and its optical emission was 1.41 times the Monte Carlo's. With `in_nltex_cdestf` (4 iterations) the ratio is 1.65 (1.71 at cell 34); the cap acts in half the groups below 912 Å and in 90 % of those at 912–2000 Å in cells 30–36. Without continuum destruction it is 1.22. What remains is the pump below the cap, which the Monte Carlo never delivers as a line activation (a continuum absorption goes to the bound-free and thermal channels). Experimental, off by default; off it is byte-identical (E06f, icn_D22U12S, slsn_X30, iin_D16A20H: state, flx_luminos and tot_energy of one iteration). | `nltextrmod.f90` (`nxt_tables`, `nxt_pcs`, `nxt_gas_solve`), `nltexmod.f90` (`nx_el_step`, `nx_pcsg`) |
| `in_nltex_cdestmc` (default f; with `in_nltex_cdestf`) | The pump P J_c of the continuum destruction delivered by the Monte Carlo. With `in_nltex_cdestf` alone the pump stays an upward rate of the statistical equilibrium that no packet delivers: a continuum absorption goes to the bound-free and thermal channels, never to a line's upper level, so Lucy's equilibrium property fails by the pump (E06f: the rates assume 8100 ×10⁴¹ erg/s of line absorption below 1000 Å in cells 30–36, the packets give 780). With this option a continuum absorption in group g of cell c (transport and DDMC, at the comoving group) activates the upper level of one of the group's lines with probability f = Σ n_l B_lu (1 − stim) P hν / (4π κ_c Δν), f ≤ 1 by the line-overlap factors (violations are counted in the log), the line drawn by its share of the pump; the packet keeps its comoving energy. The same P (scaled) is in the escape, the rates and the tables. The lists (lines above 10⁻⁶ of their group's pump) are rebuilt with the tables; the rates and the heating take the factors of the last tables per cell. A line de-activation of the macro-atom escapes with β (+ the trapped-photon electron scattering) and is destroyed by the continuum with P: with this option the share P/(β + P) of a line outcome enters the continuum channels of the line's group at once (bound-free by the group's NLTE bound-free share, else the thermal pool) instead of leaving as a line photon, so a destroyed photon is not absorbed and diverted again; at most 100 diversions per packet (the count of packets at the cap is in the log). Experimental, off by default; off it is byte-identical (E06f, icn_D22U12S, slsn_X30, iin_D16A20H: state, flx_luminos and tot_energy of one iteration); E06f from the c2 state, 6 iterations with `in_nltex_cdestf`: the emission-weighted change of the populations falls 0.77, 0.48, 0.31, 0.26, 0.27, and the line emission of the tables over the Monte Carlo's line de-activations in cells 30–36 is 1.49, 1.34, 1.32, 1.29, 1.28, 1.26 (optical 1.61 to 1.41; 1.88 without the option), with the line absorption below 1000 Å at 2.9 times the packets' (10.4 without), no group with f > 1, and about 4600 packets per iteration at the diversion cap (rank 0). The CMFGEN benchmark of §4.4 could not be rerun with the option (its inputs are lost). As a stand-in, iin_D16A20H was run from its record state for 4 iterations, stock against `in_nltex_cdestf` + `in_nltex_cdestmc` (`in_nltex_cdestse` and `in_nltex_tecdest` off). x(H I) with the options over stock is 0.93–1.08 per cell (median 1.007). In cells 29–57, where Fe III holds 30–99 % of the iron, it is 0.999–1.008, except 0.948 at cell 57. J at 504–912 Å is 0–4 % lower inside cell 56 and 3–6 % lower outside cell 59. No group has f > 1, and about 1050 packets per iteration reach the diversion cap (rank 0). | `nltextrmod.f90` (`nxt_tables`: `pm_init`, `pm_lists`; `nxt_pmpick`, `nxt_gas_solve`), `nltexmod.f90` (`nx_el_rates`, `nx_bfscl`), `tebalmod.f90` (`te_terms`, `te_pisums`), `GAS/te_update.f90`, `TRANSPORT1/transport11.f90`, `TRANSPORT1/diffusion11.f90` |
| `in_nltex_cdestse` (default f; with `in_nltex_cdestmc`) | The statistical-equilibrium side of `in_nltex_cdestmc`. For symmetry the share f of a group's continuum absorption that the Monte Carlo diverts to the lines would leave the continuum: with this option the bound-free photoionization and stimulated recombination of the rates and the tables take J (1 − f) in group g (also the dissolved continuum, whose opacity is in κ_c), and so do the heating terms of the thermal balance (LTE/free-free absorption, photoionization and dissolved-continuum heating; Compton scattering is not changed). f is that of the last tables, one iteration behind the populations, and the loop is unstable: E06f from the c2 state, 6 iterations, the undamped change of the populations is 1.5–4.8 every iteration, Lucy's ratio of the injection cells alternates (1.58, 1.76, 0.97, 1.49, 0.86, 1.24), the line absorption below 1000 Å is 51, 376 and 1055 times the packets' on the even iterations, and 2000–10000 packets per iteration reach the diversion cap (rank 0). Off, the rates and the heating keep the whole J, and the bound-free channel counts the diverted share twice, once as line pump and once as photoionization. Measured (E06f from the 6-iteration state above, 2 iterations, option on against off): T_e of the thermal balance is higher with it on by 1.3–3 % at cells 24–26, 5.5–8.6 % at 27–41 (8.3 % at 30–36) and 2.4–3.8 % at 42–43, within 1 % elsewhere; the NLTE photoionization heating is 1.35–1.9 times higher in cells 27–43. The heating is higher although J is lower; the population response that causes it is not traced. So the omitted symmetry is an inconsistency of order 8 % in T_e in the injection zone. Open: damping f does not remove the oscillation. A scratch test relaxed the f of the rates and the heating linearly, 0.3 of the new f each iteration, with the Monte Carlo diversion on the current f (E06f from the c2 state, 6 iterations). Lucy's ratio of the injection cells still alternates (1.63, 0.95, 1.32, 0.95, 1.11 at iterations 2–6), and the line absorption below 1000 Å reaches 135–703 times the packets'. The f itself hardly moves: in cells 30–36 the mean of min(f, 1) over the groups below 912 Å goes 0.64, 0.56, 0.58, 0.46, 0.52, 0.40, and 0.94–0.98 over those at 912–2000 Å. The populations swing by factors 2–6 per iteration at almost the same f. So the oscillation is the statistical equilibrium's response to taking that share of J out of the bound-free rates, not the lag of f. Next steps would be damping on the populations' side, or a partial symmetry. Off by default; with the default f the code is that of `in_nltex_cdestmc` above (byte-identical with `in_nltex_cdestmc` off: E06f and icn_D22U12S, state, flx_luminos and tot_energy of one iteration). | `nltextrmod.f90` (`nxt_cdestse`, `nxt_gas_solve`, `nxt_tables`), `GAS/te_update.f90`, `superlite.f90` |
| `in_nltex_tecdest` (default t) | The continuum destruction in the thermal balance's own solves of the rates (`te_update`) with each cell's group opacity κ_c, J_c and microturbulence. `nxt_gas_solve` sets these module arrays (`nx_kcg`, `nx_jcg`, `nx_pc_vtb`) per cell, `te_update` did not: the solves inside `te_balance` took those of the last cell of the rank's previous `nxt_gas_solve`. E06f (2 iterations, the default continuum destruction, T_e of the thermal balance after the second): with the option T_e is 1.6–4.5 % higher in cells 28–43 (+4.5 % at 37–39, +1.6 to +3.9 % at 30–36, +2.6/+1.8 % at the dense shell, cells 42/43) and within 0.2 % elsewhere. The other cell's arrays did not show up as a dependence on the number of ranks: 1 and 3 ranks agree to 0.4 % in cells 1–46 with and without the option. In the outer, thin cells 52–80, T_e from 1 and 3 ranks differs by up to a factor 2 (cell 62: 9246 against 4844 K), with and without the option. This is not a code path that depends on the rank, and not a second root. Each rank count reproduces its T to every digit, and the random streams are seeded by rank, so 1 and 3 ranks are two Monte Carlo realizations. The scan of the balance (`SL_TESCAN`) is monotonic over T_old·e^±0.3 with one root, and the band J of the two runs agrees within 1–6 % there. One term sets T: the collisional net exchange of O II ⁴S–²D (the upper term of [O II] 3726/3729) is 10³–10⁴ times every other term (cell 62 at T_old: −2.8e-13 against +1.8e-14 erg/s/cm³ in the two runs; photoionization heating 1.6e-16). The radiation fixes n(²D)/n(⁴S) at 1.2–3.3 × 10⁻² at any T_e, near Boltzmann at ~7000 K, so the balance is the gross exchange times (1 − b(²D)), and b is set by the lines' incident J (tallies with an iteration-to-iteration noise of 0.1 dex), the O III recombination into ²D and the trial solves' tolerance. A ±15 % change in the [O II] line J turns the sign of f and moves the root by ×2–5: an ill-conditioned T_e of the thin cells, not an error of the solver. Remedies: (i) more packets in the outer CSM, or the existing averages over iterations, `in_nltex_jbavg` and `in_nltex_javg` (runs only; `in_te_damp` and `in_te_secant` act on all cells); (ii) the expectation in place of the tally for the weak and forbidden lines of thin cells; (iii) a tighter population tolerance in the trial solves when one pair dominates the balance. (ii) and (iii) are code changes and have not been made. Remedy (i) tested: 4 more iterations from each final state with `in_nltex_jbavg` = `in_nltex_javg` = 0.6. The spread of 1 and 3 ranks shrinks in cells 52–66, but the outer cells are not brought together. The roots of the balance in the last iteration are 10.1 / 8.3 kK (1 / 3 ranks) at cell 62 (×1.22, ×2 before) and 8.2 / 7.4 kK at cell 64; at cell 78 it is above 8.6 against 3.3 kK. With 1 rank the steps are still limited by the ±30 % bracket (cell 62: 4.8, 7.3, 8.9, 9.6 kK). Each scan stays monotonic with one root, and O II sets every term. Inner cells: within 1.9 % (cells 4–12; 0.5 % before). The formal integral of 3 ranks over 1 rank: continuum within 1 % from 1000 Å to 2.5 µm, He I 5876 1.00, C II 6580 1.02, O I 7774 1.05, C III 4650 0.98, He II 4686 1.20 (net flux within ±1500 km/s; before, 0.83, 0.91, 1.09, 0.95, 0.85). The 4 iterations themselves move the lines more than the rank count does, in the same direction at both: O I 7774 ×2.1–2.2, C III 4650 ×1.55–1.60, [O II] 3727 ×1.2. A control without the averages (3 ranks, 4 + 4 + 4 + 4 iterations from the same state) separates them. After its first chunk the EWs (the record's measure) equal those with the averages within the floors of `icn_E06f`: C III 4650 44.8 against 47.4 Å, C II 6580 69.6 against 66.1, O I 7774 3.4 against 6.2, O I 8446 37.3 against 41.6. The bands agree within 1 %. The ×2 of O I 7774 was its net flux within ±1500 km/s, which is near zero; it changes sign between chunks, while the EW stays within its floor (3.4–12.7 Å). Over the four chunks C III 4650 still rises (39.5 → 44.8, 48.8, 48.8, 55.5 Å), while the bands (≤ 1.5 %) and C II, O I 7774 and O I 8446 change within the floors. All these runs (the 1/3-rank pairs above, the averages and the control) used `in_nltex_esrates = f` in the Monte Carlo and in the formal integral, unlike the E06f record (`re2_e06f_a`/`b`, §4.10). Their lines are those of the replaced esrates-f state (C II 6580 60–70 Å, C III 4650 40–56 Å, 3700–4500 Å 2.1–2.2), not those of `icn_E06f` (18.0, 3.3, 1.52). The record's own lineage is converged within its floors: a third chunk (`re2_e06f_c`, FI `re2_e06f_cfi`) gives bands within 1.6 %, C III 4650 −1.7, C II 6580 21.4, O I 8446 13.6 Å. The same test on the record's lineage (`in_nltex_esrates = t`, no averages, 4 iterations from `re2_e06f_b` with 3 and with 1 rank, then the record's FI recipe on each state) shows the same rank dependence of the outer cells and no effect on the record's metrics. The 3-rank run reproduces `re2_e06f_c` to every digit of T. Cells 1–51 agree within 0.8 % (108 K). In cells 52–66 T_e of 3 over 1 rank is 0.78–1.98 (cell 62: 8439 against 4406 K, cell 60: 8486 against 4837 K), in cells 67–80 0.60–1.82, and neither run settles there: T in each cell moves by 10–50 % from iteration to iteration. The roots of the last balance are 6.6 / 7.9 kK (3 / 1 rank) at cell 62, 8.2 / 9.6 kK at cell 64 and 4.9 / 1.6 kK at cell 78, and O II sets the largest term in each. The FI of 3 ranks against 1 rank: bands 1.522/1.519, 1.185/1.192, 0.647/0.641, 0.514/0.522, 0.353/0.360 (within 1.8 %), L 5.363/5.367e42; EWs C III 4650 −1.7/0.8, C III 5696 12.9/14.8, C IV 5801 −13.6/−11.0, C II 6580 21.4/22.6, O I 7774 −10.1/−9.7, O I 8446 13.6/9.8 Å. Every difference is within the floors of `icn_E06f` (largest: O I 8446 3.8 against 7.45 Å, C IV 2.6 against 4.8, C III 4650 2.5 against 9.4), and both lie within the floors and 3 % of the record. These FIs used the radiation-field files the new runs write (`output.nltex_jgc` with the others), which the record's state predates; both rank counts have them. So the factor-2 spread of the outer T_e is real at both settings of `in_nltex_esrates`, but on the record's lineage it does not reach the spectrum beyond the floors. The inner cells (≤ 50) agree within 0.4 %. With the option on, the results equal those of the fix in a scratch build exactly. A correction, on by default since the Icn analogs were recorded again with it (§4.10); off it is byte-identical to the code before the flag (E06f, icn_D22U12S, slsn_X30, iin_D16A20H: state, flx_luminos and tot_energy of one iteration). Converged E06f (10 iterations with the option from the c2 state, last step ≤ 0.25 % per iteration in cells 34–41, the drift still monotonic, est. +1.4 % to come in cells 37–39): T_e +5.6 to +10.9 % in cells 34–41 over 4 iterations without it (cell 38 13.9 → 15.4 kK), the FI-only spectrum (12 passes) 3700–4500 Å 1.552 → 1.593 of 5300–5900 Å, C III 4650 9.6 → 14.7 Å, C II 6580 65.8 → 63.7 Å, O I 8446 35.5 → 27.0 Å. D22U12S: T_e within 0.7 % in cells 25–45, bands ≤ 0.003, EWs ≤ 0.6 Å. Runs with `in_tesolve = f` (slsn_X30, iin_D16A20H) never call `te_update` and are unaffected. | `GAS/te_update.f90` |
| `in_nltex_jtrap` (default 0: off) | Trapped radiation in the statistical equilibrium. Where τ_es v/c ≥ 1 (τ_es from the outer edge) photons diffuse out more slowly than the flow carries them: with T held fixed (as in CMFGEN) the field there is B(T_e). A steady-state Monte Carlo loses that radiation (each packet escapes within its flight), and in IIn model A (D16A20H) its J in the ejecta was 0.02–0.3 B(T_e) in every band: C III 20 and He I 60 times their LTE fractions, He III 0.25 against 0.83, and the C III 4650 / He II 4686 emission of the ejecta. With x0 = `in_nltex_jtrap` the rates take J = (1 − w) J_MC + w B(T_e), w = 1 − exp(−(x/x0)²), x = τ_es v/c, in the groups and in the incident intensities of the lines (no ALI where w > 10⁻³). The squared form keeps w ≈ 0 in the dense shell: 1 − exp(−x/x0) leaked w ≈ 0.1 there and raised He II 4686 again (1.08 → 1.19 of the continuum); a hard switch left jumps of ×240 in C IV at the threshold, the smooth weight none. D16A20H with x0 = 1 and `in_fi_hotscale`: C III / He II 4650/4686 peak over continuum 1.27/1.26 → 1.13/1.10 (CMFGEN 1.00, SN 1998S 1.04), optical continuum +4 % (`Runs/iin_day20/D16A20H/README.md`). SLSN-IIn X30, 8 iterations at x0 = 0.5 / 2 against 1: U−B −0.11 / +0.06 mag, B−V −0.10 / 0.00, L(> 3000 Å) −5 % / +3 %, against an iteration noise of σ ≈ 0.01 mag in these colours; the Hα (σ 16 %) and r−i (σ 0.033 mag) differences are within the noise (`Runs/slsn_iin/README.md`). | `nltextrmod.f90` (`nxt_set_trap`, `nxt_gas_solve`), `GAS/nltex_gas_update.f90` |
| `in_fi_hotscale`, `in_fi_escale` (default f) | With `in_lumg_tkill`: the formal integral scales the continuum and line emissivity of each hot cell of the hybrid by the share of its fixed-T emissivity that the Monte Carlo injects (`nxt_fhot`). Their absorption is killed, so the injection is all the power such a cell has, and the formal integral then conserves energy as the Monte Carlo does (pass 1 of D16A20H, 900 Å–2.5 µm: 2.0×10⁴³ against 1.97×10⁴³ erg/s). `in_fi_escale` extends the cap to every cell that is not thermalized, at its injection plus thermal absorption of the last iteration (`output.lumg_power`): in D16A20H it lowered the optical continuum by 10 % and raised Hα (1.27 → 1.35 of the continuum), so it stays off. | `SOURCE/sourceenergy.f90`, `formalmod.f90` (`fhot`) |
| `in_lumg_tsolve_cut` (default 0: off; needs `in_lumg_tkill`) | Fixed-T lumg hybrid with T_e from the thermal balance in part of the grid: the cells that receive an injection below this share of their thermal emissivity and are neither hot nor thermalized get T_e from `te_update` (as `in_tesolve`, with its damping inputs and the injection as external heating); the others keep the input T. The cells are chosen once, at the first iteration (at the warm-start T_e with `in_nltex_init`, which then sets T_e in every cell, so the state should come from the same hybrid) and listed in the log. A dense shell held at an unresolved post-shock T emits far more than it receives. Runs with `in_tesolve = t` (e.g. the 2 d e2X chunks) are not affected. Bit-identical spectra with the option off (D16A02D, D16A20H, D16A40 FI-only regressions). Functional test on the 2 d hybrid e2A, cut 0.5, 2+2 iterations from e2A, FI recipe as fwE2A: the cut selects c19–28 (the inner ejecta); their T_e falls 5–19% and is still falling after 4 iterations. Flash EWs fall (fwTS4 vs fwE2A, Å): N III 4640 3.48 vs 4.55, He II 4686 8.27 vs 10.79, blend 25.6 vs 32.6, C III 5696 0.19 vs 0.33, He I 5876 4.08 vs 4.51, Hα 150 vs 161. The MC Hα EW falls the same way (e2A 230, after 2 it 130, after 4 it 116), so the drop is in the state, not an FI artefact. Not converged; not a default. | `SOURCE/sourceenergy.f90` (`nxt_tsolve`), `GAS/te_update.f90`, `GAS/gas_update.f`, `superlite.f90` |
| `in_nltex_jbbeta` (default f; experimental) | Incident intensity of the Sobolev lines in the rates, weighted by the escape probability of each direction. Sobolev's mean intensity over the line is J̄ = (1 − β̄)S + ⟨β(μ) I_inc(μ)⟩, the mean over directions of the escape probability times the intensity that reaches the resonance. The resonance estimator Σ e c/(ν|Q|)/(4πV) is the plain mean ⟨I_inc⟩, and the rates took β̄⟨I_inc⟩: right where β or I_inc is isotropic (homologous flows, a diffuse field), wrong where the radiation of a core comes along the directions of small |Q(μ)|. In a wind of nearly constant velocity the radial escape is (dv/dr)/(v/r) times the tangential one, and the core is seen radially: in the CMFGEN benchmark wind (dv/dr = 0.02–0.10 v/r beyond 2×10¹⁵ cm) the core's pumping of a thick line is 0.49, 0.27, 0.10 and 0.05 times β̄⟨I_inc⟩ at 2.2, 3.1, 6.2 and 10×10¹⁵ cm, and in a constant-velocity wind (τ₀ = 30) ⟨I_inc⟩/S grows from 1.09 at the core to 127 at 8 R_c (`Tests/benchmarks/wind`). With the weight β(μ)/β̄ = (1 − e^(−τ))/(τβ̄) on each crossing (`nxt_jbw`; β̄ from the cell's escape table with the transport's K) the estimator is ⟨βI_inc⟩/β̄, and β̄J_b in the rates is Sobolev's term: in the pure-scattering benchmarks it is S within the noise (χ²/dof 0.81–1.46 for constant velocity, a IIn-like shell and an accelerating–decelerating wind), and its terms are bounded (≤ 1/β̄; the plain ones grow as 1/|Q|). Homologous flows: the weight is 1 (to 7×10⁻¹⁰). Most lines of a wind get too few crossings for the estimator (fewer than 30 per cell and iteration: in the IIn benchmarks the Lyman lines, Hα beyond 1.1×10¹⁵ cm and most metal lines), and the J of their group stands in for it, which has the same fault. The Monte Carlo therefore tallies the path length of every flight in eight bins of |μ| (edges 0, 0.5, 0.75, 0.88, 0.94, 0.97, 0.985, 0.995, 1; analytic along the straight flight, μ = z/√(p² + z²)), and the stand-in is weighted by Σ_b f_b β_b/Σ_b Δμ_b β_b, with f_b the group's share in bin b (the DDMC and local-detailed-balance part isotropic) and β_b the bin means of the escape probability (per-cell tables against K, `nx_betab_table`, `nx_bfac`): 1 for an isotropic field or a thin line; for a core seen within μ > 0.97 exact to 10⁻⁴ for any depth, within a bin to 7.5 % (`test_nltex`). In the constant-velocity benchmark (τ₀ = 30) the incident intensity the rates take, estimator or weighted group J, is 0.80–1.29 times S in every cell out to 10¹⁶ cm; before, it was 2.4–3.6 times S at 1.2–2×10¹⁵ cm and 22–112 times beyond 4×10¹⁵ cm. Off by default: in the CMFGEN H/He wind it takes b₁ further from CMFGEN's comoving-frame solutions, not closer. At 2.5×10¹⁵–1.5×10¹⁶ cm b₁ with it is 1.4–4.6 times `blk`'s; without it (`rayGq_hhe`) 0.86–1.5 times, and 0.9–1.3 times CMFGEN's Sobolev `sob` from 2.5×10¹⁵ cm out (§4.4). Probably because in a comoving-frame solution the core radiation that reaches a resonance has been processed by the electron scattering and the lines on the way, which the weighting of an isolated line leaves out. | `nltextrmod.f90` (`nxt_jbw`, `nxt_btab`, `nxt_bfac`, `nxt_jmsum`), `nltexmod.f90` (`nx_betab_table`, `nx_bfac`), `TRANSPORT1/transport11.f90`, `particle_advance.f90` |
| `in_nltex_dmpsec` (default t) | Adaptive damping of the NLTE populations between iterations. With the fixed weight `in_nlteh_damp` = 1/2 of the new solution (geometric mean of the old and new populations), an iteration whose solve answers a change of its input with −3 times that change (slope g = −3) oscillates with period 2 and does not decay. That is the full-metal IIn wind with continuum destruction (`in_nltex_cdest`): H and the metals that absorb in the Lyman continuum are strongly coupled, and the change between solves stayed at 1–4 (the largest relative change of a state above 10⁻⁴ per cell). With this option each cell takes the weight 1/(1 − g): g is the secant slope of the solve's output against its input along the last step, projected on the change of the log populations of the states above 10⁻⁴. That cancels the dominant mode of the iteration; a monotone approach (0 ≤ g < 1) keeps the weight 1. The weight is clipped to [0.1, 1] and averaged geometrically with the cell's last weight (Monte Carlo noise). Cells without a history, or with a step below 5 %, keep their last weight. The log prints the median and smallest weight. Each rank saves the history (weights and the log populations of the last solve's input and output) every iteration in `output.nltex_dmp_<rank>`; a run continued from its state with `in_nltex_init` reads those files from the same directory, matched by cell index (same cells and model atoms only), and keeps the weights instead of restarting at 1/2. Tested on toy01: a 2-iteration continuation of a 3-iteration run restored the history of all 100 cells; median weight 0.84 instead of 0.5. In the full-metal IIn wind with continuum destruction (`rayFs` → `rayFs2`) the change between solves fell from 2.1 (fixed weight 1/2: a period-2 cycle, x(H I) of cell 45 alternating between 10⁻³ and 1.5×10⁻²) to 0.58, 0.16 and 0.076 at a median weight of 0.2, and x(H I) of cell 45 settles at 3.3×10⁻³ (CMFGEN 9.3×10⁻⁴: the inner-wind offset of §4.4, not the iteration). On by default since the full-metal IIn benchmark restart without its saved J (`m002_dmp`, `m002_dmp2`, from `cmf_m002re_dm16e`) showed the cycle again with the fixed weight (median change alternating 0.6 and 1.8 for eight iterations, `m002_fij_off`): with it the damped step fell to 0.08 in five iterations and 0.015 in eight more, the undamped change (`in_nltex_tol`) from 0.48 to 0.16 at a median weight of 0.17 — converging, at ~15 % per iteration. A monotone approach takes the full step (weight 1) where `in_nltex_damp` takes half. **Zero states:** the damping is geometric (x_old^(1−w) x_new^w), so it moves a state's logarithm only by the fraction w toward the solve per iteration: a state that starts at ~0 (clipped to 10⁻³⁰⁰) needs tens of iterations to appear, whatever the solve says. Seen in the 2 d IIn analog with the extended atoms (C V–VI, N V–VII, O VI–VIII, Ne V–VIII added to e2X_16): with the old top put in the first added ion and the higher ions at 0, after the first solve the hot outer CSM (5×10⁵ K) stayed in C V, N V, O VI, Ne V (≥ 0.998) with every higher ion below 10⁻⁹⁹, while the undamped solution had already ionized them (C V of cell 83: 0.999 → 4×10⁻⁴). Any remap or newly added ion therefore needs a non-zero seed: `Tools/extend_nltex_state.py --spread` shares the old top fraction equally by the added ions' ground states and the new top. (If it recurs elsewhere, the code fix is a log-space floor in the damping, e.g. x ≥ 10⁻³⁰ of the element; not done.) | `nltextrmod.f90` (`nxt_gas_solve`, `dmp_weight`, `nxt_write_dmp`, `nxt_read_dmp`) |
| `in_nltex_tol`, `in_nltex_nconv` | Convergence test of the NLTE iteration: the run ends when the median over the cells of the largest relative change of a state above 10⁻⁴ between a solve's output and its input, before the damping, stays below `in_nltex_tol` (0.02) in `in_nltex_nconv` (2) consecutive iterations; `in_niter` is the maximum, and the last iteration does the formal integral and the outputs as before (0: off). The undamped change is used because the adaptive damping shrinks the step by up to ten. With the adaptive damping the change is multiplied by the cell's weight 1/(1 − g): an oscillating mode of slope g makes the undamped change 1 − g times the distance to the fixed point (in m002 g ≈ −5, w ≈ 0.17: an undamped change of 0.13–0.19 that four times the packets did not lower, `m002_n20`, while the populations moved by a median 2–4 % over those iterations); for a monotone mode (0 < g < 1) the weight is 1 and the estimate is low by 1 − g. The converged H/He IIn wind (estimate 0.6 %) stops after three of ten iterations (`hhe_conv2`); m002 stays at 2.2–2.8 % (`m002_conv2`) and runs to `in_niter`. Anderson acceleration of the populations (`in_nltex_acc`, experimental, off) did not lower that floor (`m002_acc3` against `m002_acc0`). | `nltextrmod.f90` (`nxt_resid`), `superlite.f90` (`conv_test`) |
| `in_nltex_maxit` (default 300) | Iteration limit of each cell's statistical equilibrium (`nx_solve_cell`, previously fixed at 300). Cells that reach it keep their last solution and are counted (`nxt_gas_solve: statistical equilibrium at its iteration limit in cells`); the thermal-balance trial solves (`tebalmod`) keep their own limit. Default unchanged: FI-only regressions bit-identical. | `nltextrmod.f90` (`nxt_maxit`), `superlite.f90`, `inputparmod.f` |
| `in_nltex_topcore` (default f) | Leaves the core shells (Verner & Yakovlev 1995) of the top states (the ion one stage above each element's last model ion, with its full core) out of the opacity. These shells enter as absorption only, so where the tops hold an element (hot, dilute gas) they heat the thermal balance at every T; this is the suspected cause of the outer-CSM runaway (§4.3). The model ions' core shells and their Auger term are unchanged. Diagnostic switch, off by default. It is a bracket, not a fix: the absorption is real heating, and what is missing is the further ionization (and recombination cooling) of the real ions above the top; with the switch on that heating is lost, so T_e where line cooling balances it (inner CSM) is biased low. The fix is to extend the atoms above the tops (Fe VIII+ first). Off, the code path is guarded by `if(.not.in_nltex_topcore)` and is byte-identical: the FI-only spectra of iin_D16A02D, iin_D16A20H and iin_D16A40 are cmp-identical to their references, and the regression PASSes at +0.0 % (the Icn, Ibn and SLSN records were not rerun). On: §4.3 (outer-CSM runaway). | `GAS/physical_opacity_nlte.f`, `inputparmod.f` |
| `in_nt_sf`, `in_nt_sfemax` = 1000, `in_nt_sfde` = 1; `in_nt_lumg` | Fast electrons (from X-rays above `in_nt_emin`, or γ-rays and positrons) share their energy among heating, ionization and excitation of all NLTE species by the Spencer–Fano degradation (Kozma & Fransson 1992), as CMFGEN's non-thermal solver (Li, Dessart & Hillier 2012), in place of Shull & van Steenberg's shares for H I and He I. One electron is injected at `in_nt_sfemax` eV on a uniform grid of `in_nt_sfde` eV and degraded from the top down. A finished bin pushes its collisions to the bins the electrons land in (linear split), which conserves the number of electrons exactly. Secondaries follow Opal et al. (1971) with width 0.6 I. The Coulomb loss is n_e(2πe⁴/E) ln(2E/ħω_p) (Kozma & Fransson's form, as CMFGEN). Ionization acts on the levels of the ground term of each ion. It uses the subshell fits of Arnaud & Rothenflug (1985), read as `nt_ar.dat` from the model-atom directory (`Tools/cmfgen2superlite_nt.py` writes it from CMFGEN's `arnaud_rothenflug` data), or Lotz (1967) with the subshell thresholds of Verner et al. (1996) for ions without fits (Co). Excitation runs from every level above 10⁻⁴ of its element (in ions above 10⁻³) to every level above with a line or a tabulated collision strength. Allowed lines (A > 10³ s⁻¹, or no collision strength) use van Regemorter with the neutral or ion Gaunt factor; the others use the collision strength at the table's highest temperature, constant in energy. Ionization routes of ions below 10⁻³ of the most populated target are left out, keeping at least the ten most populated ions. Each cell is solved from its populations once per population solve and per thermal balance. The rate matrix gets the ionization rate of each state and the excitations between states (`nx_el_matrix`); the thermal balance gets the heat share. The Monte Carlo deposits a fast electron into heat, the continuum state of an ionized ion (energy I) or the upper state of an excitation (energy ε) by the cell's cumulative shares (`nxn_pick`, gathered across ranks). `in_nt_lumg` is the share of the `lumg` energy of each cell deposited by fast electrons: the decay deposition over the injected energy, e.g. 0.75 for the StaNdaRT toy01 at 19.5 d, where L_bol is 1.32 times the deposition. Those source packets enter through the same channels, and the cell's thermal heating keeps only their heat share. `output.nltex_nt_<rank>` lists per cell the deposited power and the shares of heat, ionization and excitation. | `nonthermmod.f90`, `nltentmod.f90`, `nltexmod.f90`, `nltextrmod.f90` (`nxt_nonthermal`), `GAS/te_update.f90`, `SOURCE/interior_source.f90` |
| `in_nltex_vturb`, `in_nltex_vturbmax` (km/s; the scattering with `in_thm_thermal`), `in_nltex_esrates`, `in_nltex_esdamp` | Electron scattering of line photons trapped in their Sobolev resonance zones. A photon of a thick line is absorbed and re-emitted about 1/β times before it escapes, while its comoving frequency drifts across the line core, |x| < x_c ≈ √ln(τ/√π) Doppler widths. That is a path of several Sobolev lengths v_D/\|Q\|, on which an electron can scatter it out of the line with a Doppler shift of hundreds of km/s: to the red it escapes, to the blue the flow brings it back to the line. Point resonances (the Sobolev approximation) have no such path. In a IIn wind σ_es v_D/\|Q\| ≈ 0.1–0.4 where Hα forms, so the trapped scattering is as likely as a scattering on the whole free path, and it builds the red shoulder of the Balmer lines (CMFGEN's comoving-frame transfer of the observer spectrum includes it). Per emission its probability is β_es = σ_es v_D ⟨y(τ_μ)⟩_μ/K × exp(−K Γλ/(4π²⟨\|Q\|⟩v_e)), with y = τG(τ) for complete redistribution over a Doppler profile (`nx_ytrap`; tabulated, and checked by a Monte Carlo of a resonance in `Tests/unit/test_estrap.f90`). The exponential is the escape of the scattered photon, shifted by v_e = √(2kT/m_e), through the Lorentz wings of the line (radiative damping Γ; off with `in_nltex_esdamp = f`, Doppler profiles as CMFGEN's iterations): Lyα and the low Lyman lines of a dense wind keep their photons. v_D² = 2kT/m + v_turb², with v_turb linear in v from `in_nltex_vturb` (v = 0) to `in_nltex_vturbmax` (outer edge), as CMFGEN's VTURB_MIN/MAX. By default the formal integral adds the emissivity n_u A β_es hν/4π of every line, redistributed with the angle-averaged thermal-electron kernel, to the resonances, with the populations of the iterations, which do not include it: as CMFGEN's observer spectrum adds the incoherent scattering to iterations with coherent scattering. CMFGEN's iterations with incoherent scattering change n₃ by < 10 % and Hα by 4 % in the H/He benchmark, so the populations need not see it. With `in_nltex_esrates` (experimental) the statistical equilibrium, the macro-atom and the transport have it as well. A line de-activation emits, with probability β_es/(β + β_es), the photon scattered by a thermal electron (comptonmod kernel about the line centre, new direction), and the rates and the macro-atom have the escape probability β + β_es. A photon that an electron scatters into the Doppler profile of a Sobolev line (in the transport, and the scattered line emission at its first step) is absorbed there with the depth of the profile over its further path, τ = (K/2\|q\|) e^(−x²) erfcx(a/2 − x), a = σ_es v_D/\|q\|, x the offset in Doppler widths, positive on the side it drifts in from (`nxt_esfar`): the Sobolev depth K/\|q\| ahead of a line and (K/\|q\|) erfc(\|x\|)/2 behind it without the scattering, and the profile against the electrons, K φ(x)/(σ_es v_D), where electrons scatter it many times per Doppler width of drift; the lines ahead have then been tested for its whole path, and it passes their resonances until it scatters again. The rates take this absorption from its tally per line and cell, as the incident intensity (β J_b + E c/(4πVνK))/(β + β_es) (the static lines of a slow cell: β_es J_es, J_es the group J averaged over the electron kernel). Where the tally has fewer than 30 events its expectation stands in for it, σ_es v_D ⟨W(K/\|Q(μ)\|)⟩_μ J_es/K (`nx_bew`), with W(t) = ∫₋₅⁵ (1 − e^(−t erfc(−x)/2)) dx the window in which `nxt_esfar` absorbs where the flow drifts the photon across the profile before it scatters again (tabulated, `nx_wwin`; `test_estrap`). W is wider than the core of β_es (W/y = 1.7 at t = 200, 1.1 at 10⁸) because the photons that land ahead of the core drift into it and pass the resonance. In the outer H/He wind Lyα gets a few hundredths of a packet per cell and iteration, Lyβ–Lyζ none, and even Hα has 30 events only below 1.075×10¹⁵ cm (where the tally is 0.8–1.36 times β_es J_es): before, those lines had the escape β_es without its inflow (a zero tally), or once in a while tens of times its mean, and x(H I) of the outer wind swung by 2.4 between iterations (`rayGe_hhe`); with the expectation by at most 15 % (`rayGf_hhe`, five solves from `rayG_hhe`). Its b₁ at 2.5, 3.6, 5.9 and 9.5×10¹⁵ cm: 8.9, 77, 807, 7110, against 6.0, 52, 583, 4150 without `in_nltex_esrates` (`rayG_hhe`) and CMFGEN's 4.2, 37, 312, 1620 (`ies`) and 3.9, 47, 496, 2650 (`blk`): the trapped-photon scattering in the rates makes the outer wind 1.4–1.7 times more neutral, away from `ies`. Redistributing the Rayleigh-scattered photons of the Lyα wing with the thermal electrons as well, as `ies` does (`in_rayleigh = 'lymes'`, `rayGel_hhe`, six iterations from `rayG_hhe`), raises b₁ there by another 1.3–1.8 (2.8–5.7 times `ies`' at 2.5–9.5×10¹⁵ cm), so `in_nltex_esrates` stays off by default. In the H/He benchmark (six iterations from the Sobolev state, Doppler profiles in the escape as in CMFGEN's iterations, `in_nltex_esdamp = f`; `cmf_hhe_esy`) the layer just above the photosphere ionizes as in `ies` but much less (x_HI ≤ 0.15 at 1.06–1.10×10¹⁵ cm, 0.20 without it, 0.006 in `ies`), the Balmer continuum comes 7–10 % closer to `ies`', and the formal integral with the Monte Carlo J gives Hα, Hβ, Pβ 103.4, 25.2, 59.1 Å (without it 91.3, 17.3, 55.4; `ies` 100.9, 21.1, 55.2); but b₁ of the outer wind rises to 3.7 times `ies`' (1150 against 311 at 5.9×10¹⁵ cm; 366 without it) and the converging Balmer series goes into emission (3650–4000 Å 17 % above `ies`, 3 % below without it). In the full-metal wind (four iterations from the hybrid, `cmf_m002re_dm16e`, formal integral with 12 scattering passes) Hα, Hβ, Pβ are 87.4, 15.8, 56.7 Å against CMFGEN's 87.2, 17.5, 50.5 (without it 98.5, 19.8, 52.7), the optical continuum 2–4 % brighter relative to CMFGEN's than without it, and b₁, b₃ of the outer wind 15 and 7 % lower (where CMFGEN's are already 6 and 1.2 times SuperLite's). Earlier versions, which took the incident intensity of the scattered photons from the group J and let only the Sobolev resonances absorb them, over-ionized the H/He wind 2–150 times (Hα 198 Å) and put the converging Balmer series of the full-metal wind into emission at 2.6 times CMFGEN's flux. Sharing a line's photons between the line and its wings in the transport alone (rates with β) keeps the populations but takes Pβ from 56 to 34 Å. The red shoulder depends on the microturbulence (CMFGEN H/He wind, EW of +300–2700 km/s on the air scale: 21, 25 and 38 Å for 1, 10–20 and 50 km/s; §4.4). The microturbulence also sets the Doppler widths of the lines in the formal integral (`in_fi_doppler`), and with `in_fi_nes` the trapped photons come from the iterated J of the formal integral instead of β_es. | `nltexmod.f90` (`nx_ytrap`, `nx_es_table`, `nx_bes`, `nx_wq`, `nx_jes`), `nltextrmod.f90` (`nxt_esfar`, `nxt_efsum`), `TRANSPORT1/nxemitmod.f90` (`nx_linees`, `nx_lineabs`), `TRANSPORT1/transport11.f90`, `particle_advance.f90`, `formalmod.f90` |
| `in_nltex_dopmc`, `in_nltex_dopz`, `in_nltex_dopes` | Static Doppler profiles of the NLTE lines in the Monte Carlo transport of slow cells, for the overlapping line forest of a slow wind (default `in_nltex_dopmc` = 2). A cell is slow where the velocity changes over the radius by less than `in_nltex_dopmc` Doppler widths, max(\|dv/dr\|, \|v/r\|)·r < `in_nltex_dopmc`·v_D (the radial and the lateral gradient, at the cell centre, with the smallest Doppler width of the cell's lines): there the Sobolev length v_D/\|Q\| exceeds r/`in_nltex_dopmc` in every direction and the Sobolev approximation fails. Homologous ejecta have no slow cells (\|dv/dr\|·r = v). There a packet sees the active lines of the elements from Z = `in_nltex_dopz` (default 3) within 4 Doppler widths of its comoving frequency as opacity K/(√π v_D) e^(−x²) per unit length, except the line it was emitted in, whose trapping stays with the Sobolev escape of the macro-atom. Its flights end after a drift of half a Doppler width, so the opacity follows the comoving frequency and a drift through a profile has the Sobolev depth K/\|Q\|. An absorbed packet activates the macro-atom in the upper level of the line chosen by its share of the opacity, and line photons leave along the directions of their Sobolev escape. The incident intensity of these lines is the path-length estimator over a window 4–6 Doppler widths from the line, on the side the comoving frequency drifts in from (blue where the projected velocity gradient of the flight is positive); a drift through the window gives the Sobolev crossing e c/(ν\|Q\|). Inside the profile of a thick line the photons drifting in are absorbed in the wing, so the intensity there is about 1/τ of the incident one: the first version estimated it there, and the incident intensity of Hα in the H/He wind fell to 1 % of the Sobolev estimate, that of Hβ to 3 %. H and He lines keep their Sobolev resonances in slow cells (`in_nltex_dopz` = 3). In a dense wind an electron scatters a photon about as often as it drifts across a Doppler width. A static profile absorbs every photon scattered into the core of a thick line, while the macro-atom's Sobolev escape treats each absorption as a whole trapping episode, with no escape by electron scattering. Static H and He lines (`in_nltex_dopz` = 1) thus took the electron-scattering wings out of the Balmer lines of the H/He wind (EW of Hα 82 Å and Hβ 8 Å, against 102 and 22 Å with resonances and 101 and 21 Å in CMFGEN's comoving-frame model), cut the wind's Lyman-continuum J to a quarter and raised b₁ fourfold. With resonances, the scattered photons that point resonances miss and the absorptions that the Sobolev macro-atom over-converts appear to offset each other: that configuration agrees with CMFGEN. `in_nltex_dopes` (default t; needs `in_nltex_vturb` ≥ 0 and `in_thm_thermal`) gives the static lines of the slow cells the electron scattering of their trapped photons in the rates and the macro-atom, as `in_nltex_esrates` does for all lines: escape probability β + β_es, incident intensity (β J_b + β_es J_es)/(β + β_es), and the scattered emission (em_lines). The transport scatters photons into the static cores explicitly, and without the escape the macro-atom converted every one of them: in the full-metal benchmark the hybrid moved 2.6×10⁴¹ erg/s from the UV to the optical (1100–2000 Å at 0.52 of CMFGEN's luminosity, 5000–10 000 Å at 1.27–1.30); with it 1.03 and 1.07–1.09 after ten iterations, as with coherent scattering, and against CMFGEN's model with incoherent scattering in its iterations the spectral shape agrees within 4 % from 1100 Å to 2.5 µm but at 3000–3650 Å, Hα, Hβ and Pβ within 12, 14 and 4 % (§4.4). With it the static H and He lines of the H/He wind keep their wings (Hα 93, Hβ 18.5, Pβ 49 Å after four iterations, `cmf_hhe_dm5d`, against 82, 8, 38 Å without it), but b₁ of the outer wind stays 2.5–4 times CMFGEN's (84–92 against 37 at 3.6×10¹⁵ cm) and b₃, b₄ 10–30 % below, as without it: H and He keep their resonances by default. In the full-metal wind static H and He lines with this escape (`cmf_m002re_dm10s`) put the converging Balmer series into emission as well (1.36 times CMFGEN's flux at 3650–4000 Å). `test_dopmc`. | `nltextrmod.f90` (`nxt_static_line`, `nxt_static_tally`, `nxt_sobolev_neighbors`, `nxt_useb`, `nxt_es_cell`), `nltexmod.f90` (`nx_esm`), `TRANSPORT1/transport11.f90`, `TRANSPORT1/nxemitmod.f90`, `particle_advance.f90` |
| `in_nltex_dophom` | Obsolete (no effect): the slow-cell test is always on the velocity scale of the flow, max(\|dv/dr\|, \|v/r\|)·r (the row above). Kept so that inputs of the Ibn runs read. |
| `in_nltex_auger` | X-ray inner-shell photoionization of the NLTE ions with the Auger electron in the rates: an ion with at least 4 electrons goes up two stages, a Li-like one up one, at the rate 4π∫J σ_core dν/hν of the core shells (Verner & Yakovlev 1995, as in the X-ray opacity). Default on (off with `in_nobfopac`); it matters only where the J has X-rays and metals are NLTE (ζ Pup: N V, O V and the top stages of Ca and Fe from 10³–10⁶ below CMFGEN's to within 1.5–8, §4.7). | `nltexmod.f90` (`aug_rates`, `nx_el_matrix`) |
| `in_nltex_fij`, `in_nltex_fijwl1`, `in_nltex_fijwl2`, `in_nltex_fijdv`, `in_nltex_fijnes` | (1 on, 0 off; default on with an X-ray source, `in_xray_table`, else off) The J of the groups between `in_nltex_fijwl1` and `in_nltex_fijwl2` [Å] (default 5–912) in the rates from the formal solution, every iteration after the transport: `fi_spectrum` in a J mode, `in_nltex_fijnes` (3) electron-scattering passes on a comoving grid of `in_nltex_fijdv` (300) km/s from the Monte Carlo J, with the source functions of the iteration; the J of its last pass averaged over each group replaces the Monte Carlo J, except in the groups in local detailed balance. For the X-rays and the He II continuum of a thin wind, where the Monte Carlo has few packets (ζ Pup, §4.7). | `formalmod.f90` (`jgout`), `superlite.f90` (`fij_update`) |
| `in_nltex_overlap` (km/s; 0: off) | Overlapping lines in the Sobolev rates and the macro-atom. A photon trapped in the resonance zone of a thick line is absorbed also by the lines whose Doppler profiles reach its own: Lyβ's by O I 1025.76 Å, 11.7 km/s to its red (the Bowen fluorescence of O I 8446 and 11 287 Å); the converging members of a series; blends of multiplets. Point resonances keep each line's trapped photons to itself. The lines within this separation are a line's partners. Per cell the code solves the Sobolev zone of the line and those partners whose profiles reach it (`nx_ovl_zone`): complete redistribution over Doppler profiles (thermal and `in_nltex_vturb` widths), with the comoving frequency drifting to the red by \|Q(μ)\| per unit length. Each grid cell of a quarter Doppler width absorbs a photon in proportion to each line's depth there, averaged over the directions. Per emission this gives the escape from the zone, ρβ (ρ = 1 for a line alone; a blend of two equal lines escapes as one line of their summed depth), and the probability P_kj that partner j absorbs the photon. The photons line k gives to a partner j of the same element, n_u(k) A_k P_kj, are linear in k's upper population. They de-excite k and excite j in the element's rate matrix, so a blend converges like a single line. Partners of other elements enter through k's escape probability, ρβ + Σ_j P_kj, and their photons that k absorbs, Σ_j K_j S_j P_jk/K_k, with their populations of the moment; that coupling is one-sided (Lyβ and O I). The zone's incident intensity (that of its bluest line) is absorbed with the factor of detailed balance, ρβ + Σ_j P_kj − Σ_j K_j P_jk/K_k over all partners, so LTE stays exact. The macro-atom escapes the zone and hands the net photons of each pair to the partner's macro-atom (a channel that activates it). Zones are made at the first iteration of a cell's statistical equilibrium and again every tenth while a population has moved by more than 10 % since. Partners thinner than 10⁻³ for the mean projected gradient stay out of a zone. The thermal balance keeps the cell's zones for its trial temperatures. On cells of the full-metal benchmark that costs 0.14–0.19 s per cell (48–55 iterations, against 0.02–0.04 s and 12–37 without the overlap). With the partners of the element lagged as well, the blends of He I, C, N and Fe ran into the iteration limit. In the IIn wind O I absorbs a trapped Lyβ photon with probability χ(O I)/χ(Lyβ) ≈ 1.3×10⁻⁴ per emission, 300–3000 times its escape probability. So O I converts it long before it escapes, n = 3 empties into the ground state, and O I 3d ³D° is pumped (§4.4). `test_overlap`. | `nltexmod.f90` (`nx_ovl_init`, `nx_ovl_zone`, `nx_ovl_cell`, `nx_ovl_terms`), `nltextrmod.f90` (`ovl_tables`, `em_ovl`), `tebalmod.f90` |
| `in_nltex_ovlz` (default 0: all pairs) | Overlapping lines only in the pairs with a line of an element up to this Z; 2 keeps the pairs with an H or He line (Lyβ and O I 1025.76 Å, the Bowen pumping of O I 8446 Å; He II Lyα and O III 303.80 Å). In the slow, dense CSM of the IIn models all 903 546 pairs within 150 km/s made the NLTE iteration swing between iterations: the metal blends couple the populations of each cell to the noisy Monte Carlo incident intensities of many partners (A4 from the same state, median largest change 672, 21, 411, 18, 60; with the pairs of the lowest five levels, `in_nltex_ovllmax` 5, 11 582 pairs: 11, 4.4, 4.8). With the 9 384 pairs of H and He the iteration runs as without the overlap (A7: 4.2, 0.70 against 4.2, 0.74; A4: 11.4, 14.9, 1.9 against 10.5, 14.3, 1.2), and an A4 iteration takes 4–5 min instead of 20 on 4 ranks. `Runs/iin_day20` uses 2. | `nltexmod.f90` (`nx_ovl_init`) |
| `in_nltex_ovlsame` (default f) | With `in_nltex_ovlz` > 0, also the overlapping pairs of lines of one element (exchange implicit in its rate matrix). Why the pairs of two metals fail: in A7's cells with the radiation field of the run held fixed (`cell_jtest`, `SL_UNIQ`: the solution from the saved state, from LTE and again from itself) the statistical equilibrium with all 903 546 pairs stops at its iteration limit in 6 of 7 cells, and the three solutions differ by factors of 2 to 10⁴ (cell 15: 1.2 from LTE, 130 from itself after 3000 iterations); rebuilding the zones only at the first iteration does not help (0.8–6). With the pairs of H and He only it converges (cell 55: 37 iterations, 3×10⁻⁶ between the solutions); with the pairs of one element near the saved state it is stable (a solution from itself within 0.2–0.5 %), slow from LTE. The solution goes element after element, and lines of two metals that absorb each other's photons couple the elements through terms lagged by one element step. In A7 (sn3 atoms, H/He and same-element pairs, 564 592 pairs, eight iterations) the median largest change falls as with the pairs of H and He alone: 4.2, 0.77, 0.93, 0.52, 0.51, 0.33, 0.27 (H/He only 4.2, 0.67, 0.78, 0.45, 0.36, ...). The NLTE solution now reports the cells at its iteration limit. `Runs/iin_day20` uses it. What breaks the solution with the pairs of two metals (`cell_jtest`, `SL_TRACE`): the zones' pair probabilities P are made from the populations of their making, every tenth iteration, while the rates take the depths of the moment; when a partner's depth falls between two remakes the stale P over its depth of the moment drives the populations negative (clipped, the largest change stuck at 1), and each remake makes a burst (changes of 10²–10³ at iterations 10, 20, ...). Zones remade at every iteration (`nx_ovl_every` 1) hold a solution to 1–3 % from itself (cell 15: 130 with 10), but cost 0.8 s per remake and cell; scaling P to the absorber's depth of the moment between remakes, P r/(1 + P(r − 1)), made it worse (changes of 10⁷–10¹⁰): the exchange between two elements needs an implicit, simultaneous solution of the coupled elements. That is `nx_ovl_impl` (off): each element's system and the exchange between the lines of two elements, written without the division by the absorber's depth (net rate l_k → u_k = B_lu(k)/(F_k n_b) P(j,k) [K_j S_j − K_j J_zone], linear in the populations of j), in one block system solved by restarted GMRES with the element LUs as preconditioner (≈35 Krylov steps per iteration in A7). It keeps `test_overlap` (LTE limit identical, Bowen pumping of O I 3d ³D within 0.5 %) and shrinks the bursts at the zone remakes from 10²–10³ to 10–50, but the solution with all pairs is still not unique: cell 15 re-solved from itself moves by 25 % (by a factor of 220 with the zones remade at every iteration), cell 55 converges from itself (to 3×10⁻⁴ with zones every iteration) but from LTE ends elsewhere. With consistent zones and the coupled solution the pairs of two metals still give no single solution in these cells, so the Sobolev zones of strong blends of two elements appear to admit several or no stable solutions of the statistical equilibrium; the kit keeps the pairs with H or He and of one element. In the slow cells the static Doppler profiles of the transport (`in_nltex_dopmc`) already let the metal lines of two elements absorb each other's photons in the Monte Carlo. | `nltexmod.f90` (`nx_ovl_init`) |
| `in_nltex_init` | Warm start: the `output.nltex_state` (written after every iteration, so a run that stops can be continued) of a run on the same structure and model atoms (populations, and T_e with `in_tesolve`, matched by exterior mass as `in_nltex_prev`), and its Monte Carlo radiation field, `output.nltex_jmc` next to it (the J of the groups, averaged over this run's groups, and the incident J of the lines; written with the state). The first iteration keeps the populations instead of solving with J = B(T_R) and makes its macro-atom tables with the saved J, so it is an iteration of the saved state: a rerun with other output settings (formal integral, its line profiles) needs one iteration. Without the J file (runs before it existed) the first iteration's tables have J = B(T_R) and no line incident intensity: the line re-emission of its transport differs and its Monte Carlo J is not that of the state (the Hα electron-scattering wings of a formal integral with it were a third to a half of the converged ones); do not average it into the formal integral. `in_nltex_hold` (diagnostic) keeps the saved populations in every iteration, without statistical equilibrium: the transport and the formal integral on given populations, e.g. those of a CMFGEN model (`Tools/cmfgen2superlite_state.py`: the levels of its POP files summed into the super-levels of SuperLite atoms converted from the same data, averaged over each cell between CMFGEN's depths). That separates the radiative transfer from the rate equations (§4.4). | `nltextrmod.f90` (`nxt_read_init`, `nxt_read_jmc`, `nxt_write_jmc`, `nxt_gas_solve`, `nxt_hold`), `superlite.f90`, `Tools/cmfgen2superlite_state.py` |
| Local refinement (resolution tests) | `Tools/str_refine.py` splits chosen cells of an `input.str` into N sub-cells of equal radial width, each parent's mass conserved (by volume, or by the raw density profile of the Dessart et al. 2016 extraction with `--raw`; checked after writing), velocity and T linear or from the raw profile, `lum` linear in r so the lumg injection per parent is unchanged, composition the parent's; every other row is copied. It works on the run's own structure, so earlier edits of it (cut inner cells, scaled CSM mass or `lum`) are kept. `Tools/nltex_state_refine.py` gives the sub-cells their parent's saved state (fractions, T_e, n_e) and refuses to write unless every parent's sub-cells sum to its mass; it prints the parent → sub-cell map. Without it a warm start still runs: `nxt_read_state` and `nxt_read_jmc` map the saved state and J by exterior mass, linearly between the old cell centres, which spreads a thin layer over its neighbours. The damping history (`output.nltex_dmp_*`) is per cell index; `nxt_read_dmp` already skips it, with a log line, when its cell count differs from the grid's, so a refined grid restarts the damping. Motivation: at 2 d (model A) the He⁺⁺ front sits in the one-cell cold dense shell (cell 43 of the 106-cell grid). | `Tools/str_refine.py`, `Tools/nltex_state_refine.py`, `nltextrmod.f90` (`nxt_read_dmp`) |
| `in_fi`, `in_fi_wl1`, `in_fi_wl2`, `in_fi_dv`, `in_fi_npc`, `in_fi_navg`, `in_fi_doppler`, `in_fi_nes`, `in_fi_nesdv`, `in_fi_only`, `in_fi_lgrid`, `in_fi_ldv`, `in_fi_lcut` | Formal integral of the emergent spectrum after the last iteration, as CMFGEN's `cmf_flux`: noise-free line profiles at the spacing `in_fi_dv` [km/s] between `in_fi_wl1` and `in_fi_wl2` [cm] (`output.fi_spectrum`: λ [Å], L_λ, L_ν). The observer-frame invariant I/ν³ is integrated along rays of impact parameter p through the spherical grid, with the comoving source functions of the last iteration (first order in v/c). Continuum: absorption and thermal emission of the LTE opacities, the recombination emissivity of the NLTE levels, electron scattering of the Monte Carlo J redistributed by the thermal electrons with the angle-averaged kernel of Thomson scattering (isotropic, or dipole with `in_trn_thm_aniso`), the scattering part of the LTE expansion opacity. The Monte Carlo noise of J is that of the scattering emissivity, so of the continuum where electron scattering dominates (≈ 3 % per 100 km/s group with 2¹⁸ packets): `in_fi_navg` averages J over the last iterations of a converged model. NLTE lines: the source function of the level populations (complete redistribution) with Doppler profiles, the thermal width of the ion and the microturbulence of `in_nltex_vturb` (`in_fi_doppler`, default): opacity K/(√π v_D) e^(−x²) per unit length, which gives the Sobolev depth K/\|Q(μ)\| where the flow crosses the profile quickly and, in a slow flow, the depth along the path through the profile (the narrow P-Cygni absorption of a coasting wind, §4.4); a line whose profile a ray crosses within a tenth of the cell width is a point resonance there (fast flows: supernova ejecta, at the cost of the Sobolev integral); with `in_fi_doppler = f` Sobolev resonances wherever the comoving frequency crosses a line. With `in_nltex_vturb` also the electron scattering of the photons trapped in the lines (above), added where they are scattered first. `in_fi_nes` > 0 (with the Doppler profiles) iterates the electron scattering instead, as CMFGEN's `cmf_flux`: the comoving J of each cell on the grid of the spectrum (extended by the kernel and the flow) starts from the Monte Carlo J; each pass integrates the rays of all frequencies with the scattering emissivity of the previous J and tallies the new J along them (parallel rays sample every direction of a spherical shell: J = V⁻¹ Σ_p 2πp dp ∫ I dz, core rays also behind the inner boundary, with V the volume the rays sample, Σ_p 2πp dp times their chords in the cell, so that a uniform I gives J = I: the shell volume differs from it by 0.2–7 %, by 70 % in a thin innermost cell, an excess the scattering amplifies pass by pass). Inside a line J approaches its source function, so the trapped photons and their further scatterings through the flow (with its Doppler shifts) are in J, and the scattering emissivity has no Monte Carlo noise; the trapped-photon terms above are then left out. Each pass costs a formal integral; Ng's extrapolation every third pass; 12 passes converge the H/He IIn wind (τ_es ≈ 5) to 0.07 % of L and 0.05 % of the J of any cell per pass. `output.fi_jes`: per cell the frequency-integrated J of the last pass over the Monte Carlo J. `in_fi_nesdv` [km/s] runs the J and the rays of all passes but the last two on a coarser grid (the scattering emissivity is smooth over the electron kernel) and the last two on the grid of the spectrum: the cost of 10 passes falls by the ratio of the spacings. H/He benchmark with 60 km/s against 20 km/s: L and the continuum within 0.1 %, line cores unchanged, the electron-scattering wings of Hα and Hβ within 5 % (±0.25 Å per bin) — in the slow inner wind a ray samples one comoving frequency, so a coarse grid of rays samples the line cores unevenly, and the wing J of the coarse passes converges too slowly for the last two to correct it: for exploration, not for final spectra. `in_fi_only` computes only the formal integral of the saved state and Monte Carlo J of `in_nltex_init` (no transport; one iteration): a rerun with other spectrum settings, as CMFGEN's `cmf_flux` after a model. Rays through the inner boundary (`in_fi_npc`, uniform in p²) start with the Monte Carlo J of the innermost cell; two per cell outside. L_ν = 8π² ∫ I p dp; the frequencies are shared among the MPI ranks. Line wavelengths are in air above 2000 Å (row 9 of §1), so a CMFGEN observer spectrum (c/ν: vacuum) must be converted to air before profiles are compared (83 km/s at Hα). Speed (§4.8): with `in_fi_lgrid` (default) the NLTE lines of the Doppler profiles are summed once per cell on a comoving frequency grid of spacing `in_fi_ldv` [km/s] (0, default: a sixth of the smallest Doppler width), opacity and emissivity piecewise linear along the rays, consecutive pieces one step while their optical depth stays below 10⁻³ (not in the J mode of `in_nltex_fij`, which keeps each line's profile); `in_fi_lgrid = f` integrates each line's profile along each ray as before. `in_fi_lcut` (10⁻⁶; 0: all lines) leaves out a line in a cell where its opacity at the line centre over the continuum's, times its source function over the continuum's if larger, is below it (lines active elsewhere, absent there). The output line `formal integral: time [s]` gives the wall-clock time of the stages. | `formalmod.f90` |
| `in_shock_nocore` (default f) | `in_nltex_topcore` restricted to the prescribed shock cells (`src_tsh` > 0: the detected shocks and `in_shock_rs1`..`rs2`): there the top states' core shells are left out of the opacity, elsewhere they stay. In the reverse shock of the IIn twin those shells absorb nearly all of the CIE cooling flow's own < 100 Å emission (§4.11, tsE), while the global switch also removes them from the dense shell and the CSM, where they are real absorbers (emF, §4.11). A bracket of the same kind as `in_nltex_topcore`, not a fix. Off, the guard `.not.(in_shock_nocore .and. src_tsh > 0)` is always true and the code path is unchanged. | `GAS/physical_opacity_nlte.f`, `inputparmod.f` |
| `in_nltex_coreheat` (default f) | The core-shell absorption heats with hν − ΔI (ΔI: the ionization energy of the stages the Auger rule puts the ion up, stored in the populations); the top states (with `in_nltex_topemit = 'none'`) re-emit their ΔI share as κB_ν(T_e) scaled to the absorbed J (§4.18). Off: all of hν heats. | `GAS/physical_opacity_nlte.f`, `GAS/te_update.f90`, `inputparmod.f` |
| `in_nltex_jseed` (default t) | A warm start's saved J seed the running averages of `in_nltex_javg`/`in_nltex_jbavg`, so the first estimate of a continued run has weight 1 − javg (§4.18). f: weight 1, a noise jump at each restart. | `nltextrmod.f90` (`nxt_read_jmc`, `nxt_seed_javg`, `nxt_tally_finish`), `superlite.f90` |
| `in_fi_cellem` (default f) | Diagnostic: `output.fi_cellem`, per cell and band the energy the formal integral's source functions emit (continuum, scattering, NLTE lines with and without β) and the continuum absorption of the Monte Carlo J, against `output.src_luminos` (§4.18). | `formalmod.f90` (`cellem`) |
| `in_fi_mask` (default ' ': off) | Diagnostic: attribution of a line to the regions that make it. `'wl1 wl2 c1 c2 mode [Z]'` takes the NLTE lines with wavelengths in [wl1, wl2] Å (air above 2000 Å) in the cells c1..c2 out of the formal integral (mode 0: no opacity and no emission) or makes them pure absorbers (mode 1: source function 0); with Z > 0 only the lines of that element. The output lists the masked lines. With the Doppler profiles only (`in_fi_doppler`). The masked lines also emit no trapped-photon electron scattering (`trapped_es`, the n_u A β_es term); before this was added the mask removed only the line opacity and source function, so the e.s. part of a masked line stayed in the spectrum (the 14 % narrow-share bound of §4.12). The Monte Carlo state is untouched, so a masked run against an unmasked one of the same range gives the region's net contribution, its occultation and absorption included. D16A20H (Hα, 5800–7200 Å): without the ejecta's Hα the spectrum changes by ≤ 0.17 % (hidden behind the dense shell), without the shell's it rises (1.31 → 1.35 of the continuum: the shell absorbs), without the CSM's it is an absorption (0.93): the CSM makes all of Hα's emission. | `formalmod.f90` (`fimask`) |
| `in_nltex_prev`, `in_nltex_dtprev` (with `lumg`) | Time-dependent statistical equilibrium of the NLTE elements over a sequence of models (Dessart & Hillier 2008, CMFGEN's time-dependent terms). Each model writes the populations of all states per cell (`output.nltex_state`). A later model reads them, matched by exterior mass, which is Lagrangian when both models end at the same mass shell, and solves dx/dt = M x per element as a backward-Euler step over dt: (M − 1/dt) x = −x_prev/dt, with particle conservation exact. Recombination therefore lags behind a falling radiation field, and ionization behind a rising one. The change of ionization and excitation energy, Σ n_el ε_s (x_prev − x)/dt, is part of the cell's injected energy, since the hydro L(r) contains what the gas releases. The macro-atom emits it, activated in the states that empty, so the stored ionization comes out as recombination lines and continua (the Hα of SNe II on the plateau). It is added where it exceeds the injected energy, and taken from that energy where the gas ionizes; the thermal pool heats only on the rest. | `nltexmod.f90`, `nltextrmod.f90`, `SOURCE/sourceenergy.f90`, `SOURCE/interior_source.f90`, `GAS/te_update.f90` |

Validation (`Tests/unit/run_tests.sh` with `SL_ATOMS` = the converted atoms):

| Test | Checks | Result |
|---|---|---|
| `test_nltex` | built-in H against the stage-1 H atom; Case B; the He I macro-atom and the H macro-atom against the statistical-equilibrium emissivities; every converted atom (14 elements, 44 ions, 2005 states; with N V, O V–VI and super-levels: 450–1100 states) in a Planck field at high density at 8000, 25 000 and 10⁵ K; charge exchange at LTE | rates to 2×10⁻³, LTE populations to 7×10⁻⁵; Hα/Hβ = 2.74 (Storey & Hummer 2.86 l-resolved), He I 5876/4471 = 2.53; macro-atom He I 2.34 ± 0.03 against 2.37, Hα/Hβ 3.15 ± 0.02 against 3.14; all elements Saha–Boltzmann to < 2 %; no net charge-exchange flow into any state to 10⁻¹⁴ |
| level dissolution (`test_nltex`) | occupation probabilities against CMFGEN's `OCCUPATION_PROB` formula (H at n = 8–30 and He II at n = 20, n_e = 10¹³ and 10¹⁵ cm⁻³, values computed independently); built-in H in a Planck field at 10⁴ K, n_H = 10¹⁵ cm⁻³ (n_e = 4.4×10¹⁴, 1 − w(n = 12) = 0.36); every converted atom at 2.5×10⁴ K, n_e = 10¹⁷; the bound-free level choice of the transport just to the red of the Lyman, Balmer and Paschen edges (915, 3700, 8400 Å) | w to 2×10⁻⁷; the statistical equilibrium returns the dissolved Saha–Boltzmann populations to 1.3×10⁻⁵ (H) and 2.8×10⁻⁴ (all elements); the level choice follows n_l σ_l with the dissolved continua (χ² 35, 3.4, 26 for 29, 5, 29 degrees of freedom) |
| bound-free level choice (`test_nltex`) | all atoms at LTE (25 000 K): the chosen levels at 3000, 900, 500 and 200 Å against n_l σ_l, with the default lists (2×10⁵ choices) and with lists of 4 levels (5×10⁴; a walk of the other levels in 21 % of the choices) | χ² = 39.8, 4.1, 45.1, 167.8 for 30, 4, 62, 182 degrees of freedom; with lists of 4: 25.3, 2.4, 33.3, 89.9 for 18, 2, 28, 105 |
| formal integral (`formalmod.f90`) | m002 (§4.4, IMC everywhere) with `in_fi` over 3500–13 500 Å at 20 km/s, against the Monte Carlo spectrum of the same iteration | L of 3500–5500, 5500–7500, 7500–13 500 Å within +3.1, +1.7 and +0.9 % of the Monte Carlo spectrum, which it follows without its noise |
| X-ray source (`xraysrcmod.f90`) | emitted X-ray luminosity of CMFGEN's ζ Pup model (f = 0.078 at 3 and 5 MK, onset 500 km/s, smooth-wind densities, microclumped wind) against CMFGEN's `OBSFLUX` | > 0.1 keV: 3.80×10³³ against 3.77×10³³ erg/s; > 1 keV: 3.76×10³² against 3.75×10³² erg/s (1 % and 0.3 %) |
| ALI (`test_nltex`) | built-in H at 10⁴ K, n_H = 10¹⁰: at the populations with which J was made the solution must not move; a lambda iteration of the Lyman continuum (J = J_ext + Λ* S, Λ* = 0.999) with and without ALI | fixed point kept to 3×10⁻⁷; converged in 2 iterations instead of 68, x(H II) the same to 7×10⁻⁶ |
| Continuum destruction (`test_nltex`) | P(r) against a quadrature of (2/√π)∫₀^∞ r/(1 + r e^(x²)) dx at r = 10⁻¹⁴–10¹² (on and between the table's points); H at 10⁴ K, 10¹⁷ cm⁻³ in LTE (J = B) with a continuum of 10⁻⁵ cm⁻¹ in every group; the Case B nebula with a continuum that takes every trapped photon where J = 0, against the same with a velocity gradient that makes β = 1 | P to 2×10⁻⁴; LTE kept to 7×10⁻⁹; P → 1 identical to the thin lines (x(H II) 0.94989) |
| Local detailed balance (`test_nltex`) | slab share Λ* against E₃ by quadrature (τ = 0.1–30); J of a one-cell grid (thick groups, DDMC lump share; with DDMC Lyβ inside a thick group: S = (κS_c + η_l)/(κ + κ_l) from the populations and β); the toy cell of the ALI test with a thick Lyman continuum (cell 10¹³ cm): J = J_ext + Λ*S, with the Monte Carlo estimate missing the cell's own emission in the groups above τ = 30 | Λ* to 1×10⁻⁷; J exact (line term to 2×10⁻¹⁶, moving J from S_c towards the line's source function); x(H II) 0.816 with the estimate alone (case A), 0.97447 for the exact J (125 lambda iterations) and with local detailed balance (4 iterations), the same to 10⁻¹⁴ |
| Resonance-estimator weights (`test_nltex`) | β(μ)/β̄ (`nxt_jbw`) in a homologous flow; its mean over directions for an isotropic field in flows of constant velocity, acceleration, deceleration and a gradient that changes sign over directions (K/max|Q| = 2×10⁻⁴–10⁷); its mean over the cone of a core (μ > 0.9) in a constant-velocity wind with a thick line, against (1 − μ_c)(2 + μ_c)/2; the weighting of the group J by its bins of |μ| (`nx_bfac`) for a core within μ > 0.97 (a bin edge) and μ > 0.9 (inside a bin), dv/dr = 0 and 0.05 v/r, K/qv = 10⁻³–10⁴, against the exact ⟨β⟩_core/β̄, and for an isotropic field | 1 to 7×10⁻¹⁰; unbiased to 6×10⁻⁴; 0.1450 (expected 0.1450); 8.6×10⁻⁵, 7.5 % and 0 |
| DDMC through the macro-atom (H/He wind, §4.4) | CMFGEN's H/He IIn-like wind (Sobolev lines, converged, radiative-equilibrium T_e), SuperLite at CMFGEN's T_e with DDMC (`in_trn_tauddmc` = 5) and local detailed balance, 6 iterations from the same state; Monte Carlo spectrum of the last two iterations against CMFGEN's observer-frame spectrum | EW of Hα 27 → 101 Å (CMFGEN 96), Hβ 0.7 → 21 Å (21), Pβ 8 → 29 Å (49; the Monte Carlo IR is noisy, 13–40 Å per iteration); the H I fraction stays within a factor 3 of CMFGEN's. With the continuum fallback of the lines' incident intensity: Hα 82, Hβ 16, Pβ 48 Å, the formal integral 81, 20, 43 Å. IMC everywhere: Hα 84, Hβ 16 Å, but H 3–200 times more ionized than in CMFGEN |
| time-dependent SE (`test_nltex`) | built-in H in a Case B nebula: the steady state with itself as the previous model, dt → 0, and one backward-Euler step of recombination in the dark (10⁴ K, n_H = 10⁴ cm⁻³, dt = 10⁸ s) against the root of x = x₀/(1 + α n_H x dt) | steady state kept to 1.4×10⁻⁷; frozen to 4×10⁻¹²; x(H II) = 0.7627 against 0.7626 |
| `test_tebal` | Planck field with LTE opacities, H, He I and He II must return T₀; pure-H nebula; fast-electron shares | T₀ to 0.2 %; 21 500 K; Shull & van Steenberg values |
| `test_superlevel` (`SL_ATOMS_SL`, `SL_ATOMS_FULL`) | Fe II–IV (400, 300, 300 levels) with CMFGEN's super-levels (136, 55, 51) against the same atoms with every level a state: photospheric, diluted nebular (W = 0.1), dense and cool cells | Fe ion fractions and Fe II level populations to ≤ 7 % (nebular), ≤ 2.5 % otherwise; the same atoms with super-levels and the CMFGEN-matched C, N, O, Ca, Fe set pass the LTE and charge-exchange checks of `test_nltex` |
| `test_dopmc` | static Doppler profiles of slow cells: the opacity of a line at its centre and one Doppler width off, of two overlapping lines, none beyond 4 widths, none of the packet's own line or of an H line (Z < `in_nltex_dopz`), which the resonance search of the cell finds instead; the absorbing line by its share of the opacity; the incident intensity of a drift through the window outside the profile, on the blue side for Q > 0 and the red side for Q < 0, against the Sobolev crossing e c/(ν\|Q\|); nothing from inside the profile, of the own line or of the H line | opacities to 2×10⁻¹²; share 0.66670 against 2/3 (3×10⁴ draws); the window against the crossing to 10⁻¹⁵ |
| `test_rayleigh` | H I Rayleigh cross-section against an independent Kramers–Heisenberg sum (Python/scipy, the continuum term by adaptive quadrature) at 1050–5000 Å; the static-polarizability limit 1.2654 σ_T x⁴; the cap at Lyα (1732.2 σ_T); Gavrila's fit; a group mean | to 5×10⁻⁶ |
| `test_overlap` (`SL_ATOMS_OVL`: atoms with `h1.atom`, `o1.atom`) | Sobolev zone of overlapping lines: one line against (1 − e^{−τ})/τ; Lyβ with O I 1025.76 against an independent evaluation (a five times finer grid); detailed balance of the zone; a blend; two lines three Doppler widths apart. With the H and O I atoms: the LTE limit with the overlap terms; the Bowen pumping of O I 3d ³D° in a dilute field; the macro-atom of that cell, whose H recombinations reach O I through the overlap channel | escape to 2×10⁻¹⁵; O I absorbs 1.2997×10⁻⁴ of the Lyβ photons (1.300×10⁻⁴), Lyβ 0.99979 of O I's (0.99980); detailed balance to 10⁻⁸; the blend escapes with 1/(τ₁+τ₂) exactly; LTE to 3.4×10⁻⁴; O I 3d/3P 2900 times higher with the overlap; 4.3 % of the H recombinations end as O I line packets with it, 0.1 % without (through the thermal pool). Without it every unit test gives the output of the code before it bit for bit |
| `test_xray` | X-ray source on a synthetic plasma table (CMFGEN's `RS_XRAY_FLUXES` format): the power of each cell against Σ_k f_k² Λ_k e^(−V_k/v) n_e,X N_atom V, with a component between two table temperatures; the emission per group: all groups together hold the power, a group over half a table bin half of that bin's share of each component, groups outside the table nothing | to 2×10⁻¹⁶ |
| `test_nontherm` | Spencer–Fano degradation of 3 keV electrons: pure H (Arnaud & Rothenflug ionization, van Regemorter Lyman series) against the heat, ionization and excitation shares of Shull & van Steenberg (1985) at x_e = 10⁻⁴–0.9; the work per ion pair of neutral H and He; grid convergence (1 and 0.5 eV bins); with the NLTE atoms (`nt_tests` of `test_nltex`, H at x_e = 0.01): the shares sum to 1, the ionization rate per atom gives the ionization share, and the Monte Carlo draws heat with the heat share | shares within 0.073; W(H I) 33.9 eV (36.3 eV, Dalgarno et al. 1999); W(He I) 45.8 eV (46 eV); heat share 0.2960 vs 0.2953; heat 0.308, sum 1 to 10⁻¹⁰, heat drawn 0.3085 |
| dielectronic resonances (`Tools/atom_recomb.py`) | recombination added by the resonances against the α columns of `die_data` for the transitions matched to model levels (×10⁻¹² cm³ s⁻¹ at 1, 2, 3×10⁴ K) | C III, 12 WI transitions: 7.95, 3.58, 2.30 against 7.94, 3.57, 2.30; its 40 AUTO transitions: 6.62, 3.50, 2.47 against 6.60, 3.50, 2.47; N IV, 11 WI: 4.12, 2.94, 2.15 against 4.07, 2.93, 2.15; `DIE=none` reproduces the atoms without them byte for byte; `test_nltex` passes with them |
| CIE table (`Tools/chianti_cie_spectra.py`, CHIANTI 11) | solar cooling function Λ_N = Σ_el (n_el/n_H) ε_el(T) from the per-element tables (Asplund et al. 2009 abundances) against Sutherland & Dopita (1993) and Gnat & Sternberg (2007) | log Λ_N = −21.41, −21.38, −21.89, −22.07, −22.54, −22.65 at log T = 5.0, 5.3, 6.0, 6.3, 7.0, 8.0 (literature −21.2 to −21.4 at the C/O peak, −21.9, −22.0, −22.6, −22.6): within 0.2 dex; C and O dominate at 10⁵ K, Fe at 10⁶–10⁷ K, free-free above (below 1 Å, ≈ 25 % of it at 10⁸ K, is outside the table) |
| cross-sections | converted valence-shell cross-sections against Verner et al. (1996) | O I at 23 eV 12.1 Mb (route A alone 3.5 Mb) against 11.9 Mb; C II, N III within 10 % to 1 keV; Fe II/III below Verner above 40 eV (CMFGEN's own data) |

## 3. Roadmap

Done in stage 2: electron temperature from the thermal balance, non-thermal
ionization/excitation of H by shock X-rays, Sobolev opacity with thermalization for the
lines of the other elements, direction-dependent Sobolev escape (§2).

Done in stage 3: items 1, 2 and 6 below (NLTE model atoms, macro-atoms and ionization
for H, He and the abundant metals), charge exchange, core-shell X-ray opacity.

**Next — physics needed for reliable line strengths across regimes**
1. ~~He I / He II macro-atoms~~ (stage 3).
2. ~~Ionization of the other elements beyond LTE~~ (stage 3).
2b. ~~Super-levels (CMFGEN's F_TO_S)~~ (stage 3); ~~low-temperature dielectronic recombination~~ (CMFGEN's `die_data` as cross-section resonances); high-temperature (Burgess) dielectronic recombination at T ≳ 5×10⁴ K for the ions without such data, and explicit autoionizing levels (CMFGEN's `auto_data`). Known limitation: CMFGEN has no `die_data` for C II, whose low-T DR runs through the 2s2p(³P°)nl autoionizing terms above the limit (`auto_data`, 14 terms), so the C II atom misses it. The atom's Milne α(C III→C II) is 5.3e-12 at 7 kK and 3.9e-12 at 10 kK, against Badnell's (2023 fits) RR + DR 8.3e-12 and 6.8e-12: 60–65 % of the total, ~60 % of the DR missing. O I is covered: 4.2e-13 against 4.3e-13 at 7 kK, the DR being in its OP cross-sections. The candidate fix (physics audit) is those terms or Badnell's DR as a recombination channel into the stabilized levels (Runs/iin_day20/D22U12S/README.md); ~~non-thermal ionization and excitation of the metals (Spencer–Fano)~~ (`in_nt_sf`).
3. ~~Time-dependent ionization~~ (`in_nltex_prev`: statistical equilibrium and release of the ionization energy over model sequences; the time-dependent thermal energy of the gas comes with the hydro L(r) of the `lumg` source).
4. ~~Non-thermal deposition of ⁵⁶Co γ-rays (Kozma & Fransson 1992)~~: `Tools/gamma_deposition.py` (Monte Carlo γ-ray transport with Compton scattering and photoabsorption, or gray absorption) gives the deposition of a homologous model for the `lumg` source, and `in_nt_lumg` routes it through the Spencer–Fano channels (`in_nt_sf`); §4.5.
5. Shock structure: adiabatic vs radiative from the cooling time; ~~cooling-function spectra (line cooling at 10⁵–10⁷ K) instead of bremsstrahlung shapes~~ (CIE spectra, `in_shock_cie`; non-equilibrium ionization behind the shock still missing); T_e ≠ T_i behind fast shocks.
6. ~~NLTE macro-atoms for Fe II, Ca II, O I, Mg II~~ (stage 3; the ε treatment of stage 2 remains for the LTE elements and the lines beyond the model atoms).
7. DDMC: the NLTE lines (Sobolev resonances exist only in IMC, so a DDMC group carries no NLTE line opacity) and thermal Compton broadening in optically thick cells. ~~Macro-atom re-emission and non-thermal deposition~~: with the NLTE macro-atoms every absorption in a DDMC group (the cell's lump of thick groups, by the rate κ S of each group) goes to the macro-atom or the thermal pool as on IMC steps, and X-ray photons make fast photoelectrons. A re-emission in a thick group of the cell keeps the packet in DDMC; any other leaves as an IMC packet from a random point of the cell, on the line it was emitted in. Before, DDMC re-emitted the absorbed energy with the continuum emissivity κ_LTE B + η of the cell, without the lines: the energy absorbed in the thick continua (the H Lyman and He continua of a wind are DDMC groups in every cell) never cascaded through the recombination lines, and the H/He benchmark lost three quarters of its Hα (§4.4). ~~NLTE source functions~~: with the NLTE macro-atoms DDMC weights its groups with the source function S = (κ_LTE B + η)/κ of the absorption opacity instead of the Planck function at T_e (η: the recombination emissivity of the NLTE levels from the Milne relation; `ddmc_spectra`). In LTE S = B. In a thick NLTE continuum the Planck weights forced J → B(T_e): the Lyman continuum of a wind, where S = B/b₁ with b₁ ≪ 1. For line work in dense CSM keep DDMC for the thick continua only: `in_trn_tauddmc` = `in_nltex_ldb` (e.g. 30), so that the optical and UV lines stay IMC (A4/A7 have only 4 cells with Δτ_es > 5, τ_es ≈ 50–65 in total) and the Lyman and He continua are DDMC groups in local detailed balance. IMC everywhere (`in_puretran = t`) with local detailed balance does not converge in the H/He benchmark and over-ionizes its wind (§4.4).

**Stage 3 — dynamics and geometry**
8. Time-dependent radiation transport (SuperNu's IMC with census) with light-travel time, for interaction phases where t_diff ≈ t_dyn.
9. 2D/3D CSM (disks, clumps, asymmetric shells) with the SuperNu 2D/3D transport.
9a. Continuum absorption of trapped line photons (Hummer & Rybicki 1985 line-photon destruction: the same trapped path as `in_nltex_vturb`, with the absorption opacity at the line, to the bound-free macro-atom or the thermal pool, and the photoionization it drives in the rates). In the H/He benchmark it matters only below 1.07×10¹⁵ cm, in the near-LTE layer above the photosphere (trapped Lyα photoionizing n = 2: β_abs/β > 1), and is below 0.2 % of β in the wind. Partial redistribution and pressure broadening of the Lorentz wings (only radiative damping now blocks the escape of scattered photons, as for Lyα).
9b. Formal integral as CMFGEN's `cmf_flux`: ~~Doppler line profiles~~ (`in_fi_doppler`), ~~electron scattering with the J of the formal solution~~ (`in_fi_nes`, Ng's extrapolation every third pass), ~~the dissolution of the high levels of H and hydrogenic ions~~ (`in_nltex_dis`, in the rates as well; Hummer & Mihalas 1988 occupation probabilities, bound-free opacity redward of the edges, as CMFGEN's `DO_DIS`). Still: an accelerated lambda operator for the scattering passes (the inner wind of a IIn, τ_es ≈ 5, converges slowly), the same scattering J in the statistical equilibrium (CMFGEN's incoherent scattering in its iterations; `in_nltex_esrates` is an experimental first step), the depth of the narrow P-Cygni trough of the H/He benchmark (0.7 of the continuum against CMFGEN's 0.25: CMFGEN's intensities on those rays fall below its own outer-wind source function, §4.4), and Stark profiles of the H and He lines (CMFGEN's `LIST_VGT`), which merge the high Balmer lines near 3646 Å. At the densities of a IIn their scale is small: the quasi-static (Holtsmark) width K_ij F₀ of H lines, K_ij = 5.5×10⁻⁵ (n_i n_j)⁴/(n_j² − n_i²) Å per esu (Underhill & Waddell 1959) and F₀ = 1.25×10⁻⁹ n_e^(2/3) esu, is 0.08, 0.9 and 8 km/s for Hα, H10 and H30 at n_e = 10¹² cm⁻³ and 0.4, 4 and 38 km/s at 10¹³ (Doppler widths 12–20 km/s), so they matter only for the series members above n ≈ 20 in the densest shells, which level dissolution already turns into continuum. On CMFGEN's own populations SuperLite's formal integral without them is within 3 % of `cmf_flux` at 3500–3800 Å relative to 4000–6500 Å (full-metal benchmark); with its own populations it is 5 % bright there in the H/He benchmark and 6–14 % in the full-metal one, which is the Balmer continuum of the populations (§4.4).
9c. Comoving-frame line transfer in slow flows: static Doppler profiles of the metal lines in the Monte Carlo (`in_nltex_dopmc`, experimental) with ~~the electron scattering of their trapped photons~~ (`in_nltex_dopes`: without it the photons scattered into the static cores were all converted, §4.4). Still: the noise of the static incident intensities (2–5 % per iteration against 0.6 % with resonances), static H and He lines (b₁ of the outer H/He wind 2.5–4 times CMFGEN's), and the outer wind of the full-metal benchmark, where CMFGEN's comoving-frame lines make H fourteen times more neutral than its Sobolev lines at 3.5×10¹⁵ cm and the hybrid four times: CMFGEN's J between Fe III 1214.56 Å and Lyα, which pumps n = 2, lies 4–13 times below the neighbouring continuum and below SuperLite's incident intensity of Lyα. CMFGEN's own incoherent scattering in its iterations makes H three times more neutral at 2×10¹⁵ cm (b₁ 13 against 4.0) and less neutral further out; the trapped-photon scattering of all lines in SuperLite's rates (`in_nltex_esrates`, four iterations from the hybrid) moves b₁ the other way (4.5 → 3.8). On CMFGEN's own populations SuperLite's J follows CMFGEN's in every band but the Lyα region (1200–1240 Å: 1.3–9 times CMFGEN's at 1.05–1.13×10¹⁵ cm), and leaving out the line-list lines beyond the model atoms (`in_nltex_bbext`) leaves the outer wind as it was (§4.4): the Lyα transport in the line forest (where CMFGEN's Fe III 1214.56 Å shadows Lyα) is what remains.

**Stage 4 — validation and production**
9d. ~~Thermal balance at sharp ionization fronts~~: the root search of the balance warm-started each trial temperature from another trial's statistical equilibrium, which at an H recombination front with the Lyman continuum in local detailed balance has a neutral and an ionized solution besides the continuing one; every trial now starts from the cell's populations (§4.4). Still: a linearization of T with the populations and the response of J, as CMFGEN's, would converge in fewer iterations.
9e. Warm starts in chunks (open, no implementation yet). A run warm-started from a saved state keeps those populations in its first iteration, so a 2-iteration chunk makes one NLTE update, and without the `output.nltex_dmp_*` files beside `in_nltex_init` the adaptive damping restarts at `in_nltex_damp`. The IIn chains D16A02D (e2E) and D16A40H (e40c) ran this way: 8 and 5 updates at fixed damping where 16 and 10 iterations were counted. Run continuations in chunks of 6–8 iterations with the state, `output.nltex_jmc` and `output.nltex_dmp_*` side by side (named `output.nltex_*`: the jmc and dmp are found by name from the state path). Proposed code changes, to decide after those chains converge: (a) skip the first-iteration keep rule when the warm start brings both the jmc and the damping history; (b) print the number of NLTE updates of the run in the final convergence summary.
9f. Monte Carlo J under `in_nltex_fij = 1` (open, no implementation yet). `fij_update` replaces the group J at `in_nltex_fijwl1`–`fijwl2` (5–912 Å) in `nxt_jg` with the formal solution's before the outputs are written, so `output.nltexj` and `output.nltex_jmc` hold the formal-solution J in that band, not the Monte Carlo J. A warm start from that `nltex_jmc` (chunks of `in_nltex_init`) therefore builds the first iteration's macro-atom tables in that band from the formal solution's J, and no output shows the Monte Carlo J there for a same-state check of the two. The `formal integral: e.s. pass N, L =` log lines of `fij_update` are the luminosity in that band only, not the total (compare them with the Monte Carlo's 5–912 Å escape, not with its total). Measured at the 2 d IIn twin (e2S_13 state, shock cells on): the in-run formal solution (`in_nltex_fijnes` 3) gives L(5–912 Å) 10 % below 12 converged electron-scattering passes, and 1.4–2.6 times the Monte Carlo's 5–912 Å escape over e2E_08–e2S_13 (cell-local J in the CDS within 3 % of the converged passes at 228–912 Å). Same-state check with `in_nltex_fij = 0` (one 4-iteration chunk e2Z_14 from the e2S_13 state, so `nltexj` is the Monte Carlo J; formal solution with 12 converged passes on its final state): L(5–912 Å) formal 8.75e42 erg/s against Monte Carlo 7.91e42 (1.11; 228–504 Å 0.98, 504–912 Å 1.15), against 1.59 on the e2S_13 state, so most of the earlier gap goes with the state the formal-solution J built. Cell-local formal/Monte Carlo J at 228–912 Å within 10 % in the CDS (cells 36–43) and 1.15–1.19 at 504–912 Å outside it (cells 44–80); below 228 Å 2.2–2.8 in the hot cells 36–41 (few Monte Carlo packets there: noise not yet separated from bias) and 0.79 in cell 43. Without the formal-solution J the CDS recombines faster: cell 43 He II fraction 0.231 → 0.384 in the chunk (+0.08 in the chunk before, with it), T_e 22.5 → 21.4 kK, Monte Carlo 504–912 Å escape 8.98e42 → 5.76e42 erg/s with the total unchanged (4.73e43). Needed: the Monte Carlo J of the band kept apart (saved for the warm start and the diagnostics) or a flag that records which J `nltex_jmc` holds.
9g. Hα electron-scattering wings of the unscaled 2 d model A against CMFGEN (open). On the CMFGEN-comparable 2 d case (e2A: model A's structure, slow CSM unscaled, L_bol 7.6e42 = CMFGEN's emergent L, T held at the hydro values as CMFGEN's FIX_T), a clean run (eA: 4 Monte Carlo iterations from e2A with `in_nltex_esrates`, mean of iterations 3–4; its formal integral fwEA0 without electron-scattering passes) gives Hα EW 136 Å (Monte Carlo) and 152 Å (formal integral), peak 2.7 and 4.1 times the continuum, on the flash.py windows (6500–6630 Å, continuum 6380–6430 / 6720–6760 Å). The 12-pass formal integral fwE2A gives 161 Å, so on this state the passes add little. The vector Fig. 6 of Dessart et al. (2016), at the 20 d calibration of `Tools/obs/iin_evol.py`, gives EW 9.2 Å and peak 1.21. The wings differ most: F/F_cont at ±4000 km/s is 1.25–1.39 here, 1.00–1.01 in CMFGEN, and with a continuum through 6150–6230 / 6900–6980 Å (|v| > 15000 km/s) the standard windows themselves sit at 1.07–1.31 (EW 181–187 Å). The wings are electron scattering. The slow CSM is fully ionized (He²⁺ ≥ 0.999 from the dense shell out), with τ_es 7.0 from cell 45 outward (n_e 1.9e10 cm⁻³ at 1.1e15 cm, 4.2e9 at 1.95e15 cm). That is model A's τ_es of 7.1, so CMFGEN's model has the same scattering depth and its near-absent wings are not explained. Either its Hα forms outside most of that depth, or the published figure's normalization hides them; at 20 d our own CMFGEN on the same structure already gave a much stronger Hα than the published one (D16A20H README). Resolving it needs our own CMFGEN run of the 2 d structure (not scoped). The same clean run gives flash lines at or above SN 1998S (EW Å, Monte Carlo / formal integral: N III 4640 7.3 / 5.6, He II 4686 12.9 / 11.2, blend 40.6 / 37.5; 1998S 8.9, 7.8, 30.5), where CMFGEN's 2.0 d trace of Fig. 5 shows none above one pixel. With the slow CSM density ×0.1 (D16A02D, τ_es 0.82) the flash lines vanish (deep Monte Carlo mcD: Hα −9.9 Å, He II 0.0 Å), so the CSM density sets them. A density scan between the two (×0.3, ×0.5) is the next analog step. Geometry limit of model A at 2 d for that scan: the forward shock (cell 45) sits at 1.060–1.065e15 cm and the slow CSM starts outside it, so no CSM lies inside 1e15 cm, and the dense shell and shock cells 42–45 (unscaled) alone give τ_es ≈ 1.75 at r > 1e15 cm. No choice of the CSM in this structure can meet the τ_T ≈ 0.2–0.3 outside 1e15 cm of Chugai (2001) for SN 1998S, and r(τ_es = 2/3) cannot fall below about 1.09e15 cm (×0.1: 1.09e15, ×0.3: 1.58e15, ×1: 1.91e15 cm). Microclumping (`fcl`) raises the CSM emission measure at fixed τ_es: ×0.1 with fcl 0.03 has the emission measure of ×1 inside 1.2e15 cm and ×0.05 outside (1/3 of model A's) at the ×0.1 photosphere.
9h. Electron-scattering passes of the formal integral in an electron-scattering-thick CSM (diagnosed, no change). On the D16A02D state (tcOn), formal integrals with `in_fi_nes` = 1, 2, 4, 12 and `SL_FIJCELL=1`, against the comoving J of one deep Monte Carlo iteration of the same state (mcD, 2²³ packets, relative noise 2.9 % per 8 Å element), show where the 12-pass spectrum's excess over the Monte Carlo (FI/MC 1.13) comes from. The passes leave the ejecta and the reverse shock within 1 %. From the dense shell outward (cell 43 on) every pass raises J, with smaller increments each pass, to a converged but biased level. Over 3500–10000 Å the forward shock goes from FI/MC 1.027 after one pass to 1.136 after 12, and the CSM from 1.011 to 1.131. In the Hα window the forward shock goes from 1.11 to 1.36, and in the N III/He II window from 1.08 to 1.35. A small first-pass excess amplified as δ₁/(1 − ω) with an effective scattering albedo ω ≈ 0.8 fits these numbers (an inference, not tested). The flash lines of the 12-pass spectrum come from this (fwTcOn: N III 4640 +4.6 Å, blend +10.7 Å, Hα +6.6 Å). The deep Monte Carlo gives −2.1, −6.8 and −9.9 Å, close to the formal integral without passes and with `in_nltex_esrates` (fwEsA0: 0.25, −5.1, −8.1 Å); its Hα and N III profiles agree with fwEsA0 within about 0.05 of the continuum and show no electron-scattering emission hump. In D16A02D the `in_nltex_ldb` groups sit only in the ejecta (and cell 43), where LS/J_MC is 0.8–0.97, so the LDB closure does not cause the excess. On the unscaled model A (9g) the 12-pass and the no-pass formal integrals differ in Hα by 6 % only (161 and 152 Å, on states 4 iterations apart). Recipe for comparisons from here: `in_nltex_esrates = t`, formal integral with `in_fi_nes = 0`.
9i. Held T in the CSM breaks the energy balance, so the Monte Carlo and the formal integral part (diagnosed, open). The CSM density scan of 9g on the CMFGEN-comparable recipe (eA: T held at the hydro values, `in_tesolve = f`, `in_lumg_tkill = 3e4`, L_bol 7.6e42, 6 Monte Carlo iterations warm from eA with the exterior mass rewritten so that the cells map one to one) gives two cases. sx03 has the slow CSM (cells 46–106) at ×0.3 of model A. sfc03 has it at ×0.1 with microclumping `fcl` 0.03, which is ×3.3 the clump density of model A and 1/3 of its emission measure. Their Monte Carlo (mean of iterations 5–6) and no-pass formal-integral EWs (Å, N III 4640 / He II 4686 / blend / Hα) part more as the CSM clumps. sx03 gives 1.5 / 8.3 / 18.5 / 33 (Monte Carlo) and −0.1 / 16.7 / 24.0 / 58 (formal integral). sfc03 gives −2.6 / 10.6 / 9.0 / 12.5 and 1.6 / 67 / 86 / 131. On eA the two were 136 and 152 Å in Hα. The formal integral treats the clumps consistently. Line K is ×fcl (`nxt_tables`), the continuum is the volume mean (`clump_scale` runs after `nxt_tables` and before `fi_spectrum`, so f enters once), the trapped electron scattering is ×fcl, and the source functions come from the populations. The populations themselves give the CSM (cells 45–106) Hα emission Σ n₃ A₃₂ β hν V fcl of 1.1e40 (eA), 7.9e39 (sx03) and 1.4e40 erg/s (sfc03). That is close to the formal integral (sfc03 net Hα 1.7e40), not to the Monte Carlo (1.5e39). The cause is the held T. A cell below `in_lumg_tkill` does not emit its thermal emissivity in the Monte Carlo (`sourceenergy`). It injects its lumg share (zero in the slow CSM, where L(r) is flat) and reprocesses what it absorbs, so the Monte Carlo conserves energy there. The formal integral emits what the populations at the held T give, as CMFGEN does with FIX_T. `output.lumg_power` gives the mismatch per cell: thermal emissivity × clump volume (the cooling at the held T) over the lumg injection plus the thermal absorption (the heating). Over cells 46–106 this ratio is 0.84 for eA, 1.16 for sx03 and 3.46 for sfc03, and in sfc03 it is 4.0–4.6 in cells 48–55, 3.4 at cell 60 and 2.1 at cell 70. Clumping raises the ρ² cooling of the held gas and nothing supplies it. So the comparison with CMFGEN's FIX_T model (criterion C) has to use the default formal integral, and the Monte Carlo's weaker flash lines there are missing heating, not better physics. A SuperLite mode that matches FIX_T in the Monte Carlo also exists (`in_lumg_thermal`: each cell emits its thermal emissivity and its thermal absorption is lost). Only T-solved runs count for the SN 1998S analog (criterion D). Those runs (D16A02D structure at L_bol 5e43, `in_tesolve = t`, CSM ×0.3 uniform and ×0.1 with fcl 0.03) are running. A held-hydro-T test of the CSM with the shocks solved needs no new code: write the input temperatures into T_e (field 4 of each cell header of `output.nltex_state`) for cells 45–106, then run with `in_tesolve = t` and `SL_TEHOLD=45,106,0`. Caveat on atom data: the eA family (eA, sx03, sfc03) uses `atoms_co`, built before converter fix e4217dd (an explicit zero cross-section at the edge and steps of repeated u are kept; C II 4P recombination ×180). `atoms_co2` (tcOn, mcD, the T-solved runs) is the rebuild after it. The two sets have the same ions, levels, lines and collision rows. Twelve files differ, all in photoionization tables (C II most, then Fe I and II, Fe VIII, Ca V, Mg V, Ne VI, O III, S III and IV, Si VII, Ti II), and H, He and N are untouched. The effect of this on the eA-family flash lines is not measured.
9j. Measuring the IIn flash lines, and what the line-masked formal integrals show (diagnosed; method fixed, physics open). The flash-line EWs in 9g–9i and in the run notes up to here come from `flash.py`/`iin_lines.py` (8 Å smoothing, a straight continuum through two windows 60–200 Å from the line). On the T-solved ×0.3 analog (aX03: the D16A02D structure, slow CSM cells 46–106 ×0.3, L_bol 5e43, `in_tesolve = t`, `atoms_co2`, `in_nltex_esrates`) line-masked formal integrals (`in_fi_mask`, mode 0: a line's opacity and emission removed in chosen cells) show that most of what that method calls the line is continuum curvature. The He II 4686 line of the formal integral is a 3 Å feature of 2.8e39 erg/s (what the He mask removes), against 8.2e39 from `flash.py`, and Hα is 1.45e39 against 1.02e40. These narrow lines come from the outer CSM: removing Hα in cells 61–106 takes 94 % of it (cells 1–44 1 %, 45 0.1 %, 46–60 5 %), and removing He II there takes all of it. The rest of each feature is broad structure that no mask removes, because `fimask` zeroes the line tables only and the electron scattering of the trapped line photons (`trapped_es`, 2.89e44 erg/s gross, the same in every masked run) is not masked. With all lines of 3500–5500 Å masked in all cells, 75 % of the He II feature and 83 % of the N III/He II blend remain. One method is now used for model and observed spectra (`Tools/obs/iin_lm.py`): native resolution; a straight continuum fitted by least squares to line-free windows outside the electron-scattering wings (|v| > 3000 km/s for Hα, chosen on SN 1998S at MJD 50877 with its flat continuum at 4450–4580 and 4770–4825 Å); fixed integration windows (N III 4615–4660, He II 4670–4710, blend 4590–4730, Hβ 4830–4895, C III 5675–5720, He I 5840–5920, Hα 6497–6628 Å); N III and He II are partitions of the blend. On the masked runs it reproduces each mask's removal (He II 2.83e39, Hβ 1.09e39 erg/s), and the masked residual is the part of a model value that is not the line's own emission. EWs (Å, emission > 0; N III / He II / blend / Hβ / C III / He I / Hα): SN 1998S x_2 (E(B−V) 0.15) 13.9 / 13.1 / 34.8 / 8.8 / 0.7 / −1.0 / 33.9; mcD (Monte Carlo, 2²³ packets) −4.0 / −0.4 / −6.4 / 2.0 / 0.4 / −10.0 / −7.4; fwTcOn (12 passes) 6.5 / 0.1 / 7.3 / −1.1 / 0.2 / −5.4 / 6.7; eA (Monte Carlo, it 3–4) 11.6 / 21.5 / 45.5 / 29.1 / 3.8 / 11.8 / 121; fwEA0 11.0 / 20.3 / 43.8 / 30.9 / 1.5 / 13.2 / 127; sx03 (it 5–6) 5.5 / 15.2 / 31.1 / 13.1 / 4.8 / 0.1 / 32.9; fwSx03 3.0 / 25.5 / 36.5 / 20.7 / −2.9 / −6.3 / 58.1; aX03 (Monte Carlo, mean of 8 iterations) 2.4 / 1.9 / 7.3 / 1.5 / 2.0 / −8.4 / 8.5; fwAX03 1.2 / 6.6 / 11.0 / 2.6 / 5.1 / −4.7 / 19.6, of which the all-line mask leaves 1.0 / 5.0 / 9.1 / 1.8 in the masked band; aB (×0.1, fcl 0.03; it 5–6) 3.6 / 3.7 / 9.5 / 6.6 / 1.6 / −0.1 / 6.1; fwAB 7.6 / 13.9 / 24.4 / 10.8 / 2.7 / −6.0 / 23.7. Monte Carlo noise at 2¹⁸ packets: one iteration scatters by 3.7 / 1.5 / 6.5 / 3.1 / 2.9 / 4.1 / 9.7 Å (aX03 it 3–6 and four continuation iterations), so a two-iteration mean has about 0.7 of that and the formal integral of one state differs from the next state's by up to 6–8 Å (N III, blend), because the noise of the Monte Carlo J enters the populations. Convergence: the logged median change (states above 1e-4 of their element) stayed at 0.6–0.86 over 10 iterations; over the states above 1e-2 (from `output.nltex_dmp_*`) it is 0.04 (cells 1–44 0.005, 46–60 0.025, 61–80 0.06–0.28), so the trace states set the logged value. FI against Monte Carlo for the narrow lines of the outer CSM, with the line-free formal integral as a template fitted to each Monte Carlo spectrum's sidebands (unbiased on the formal integral at offset windows, |FI| < 4e37; Monte Carlo offset-window means of 8 iterations scatter by ±0.8e39): He II formal integral 2.2–2.8e39, Monte Carlo −1.4 ± 0.8e39; Hα 0.85–1.45e39 against −1.65 ± 0.8e39. The Monte Carlo shows no narrow emission from cells 61–106 where the formal integral does (5σ for He II). No thermal source packets start in cells 46–106 (`output.src_number`), so all Monte Carlo emission there is reprocessing, and the <228 Å J of cells 61–106 is 1e-3 of that of cells 46–60 and changed by factors 2.8–5 between consecutive final states: these cells are sampled by few EUV packets. The Hα tally of `output.nlteh` (LHa_emMC) counts every macro-atom emission into Hα, including the repeated scatterings in the static profiles (τ_Hα 6–9 in cells 46–60), and the absorption column counts Sobolev resonances only, so no per-region net Monte Carlo line emission is available. Colour: masking every line of 3500–5500 Å in all cells, or H, He, N, O or Fe alone, changes B/V by ≤ 0.001 (1.412) and R/V not at all (0.446), so line blanketing does not make the analogs red. The formal-integral continuum is not Planckian: 3600–5100 Å fits a 13.3 kK and 5500–9000 Å a 7.8 kK blackbody, and B/V 1.41 lies below a diluted blackbody at T_e of the τ_es = 2/3 layer (20.9 kK: 1.93) and at T_eff (12.5 kK: 1.64). A hydrogenic free-free plus bound-free estimate with LTE (Kirchhoff) absorption, weighted by exp(−τ_th) with τ_th the thermalization depth (no electron-scattering redistribution, no He), puts 61–65 % of the escaping V light in the ejecta (thermalized at τ_es ≈ 14–15, T_e ≈ 18 kK, B/V 1.57), 32–33 % in the dense shell and shock cells 42–45 (optically thin emission, B/V 1.23) and 2–7 % in the CSM. It gives B/V 1.45 (formal integral 1.41) but R/V 0.58 (0.45), so it is only a first estimate of where the colour forms. Open: SN 1998S at MJD 50877 has B/V 1.98 at E(B−V) 0.15 (1.72 at 0) against 1.41–1.46 for the analogs at 5e43, and every line mask leaves that unchanged. If the colour forms where the estimate puts it, the observed blue needs a hotter or more compact thermalization layer (less ejecta-diluted light, a smaller or hotter dense shell), which is a property of the structure, not of the CSM lines; not yet tested. With `iin_lm.py` the held-T ×0.3 case (sx03) is close to SN 1998S (He II 15 against 13 Å, blend 31 against 35 Å, Hα 33 against 34 Å; N III 5.5 against 13.9 Å), and the T-solved analogs at 5e43 are 3–7 times too weak, so at that luminosity the solved CSM temperature and the brighter continuum remove the flash lines.
9k. Monte Carlo noise and the EUV J of the rates in the T-solved ×0.3 analog (diagnosed; open). Four times the packets (aX03n20: aX03c continued 2 iterations at 2²⁰) scale the spectrum noise as photon noise: the across-iteration scatter of the flux in line-free 40 Å windows (continuum fitted to 40 Å sidebands; 5000–5600, 5950–6400, 7000–7900 Å) falls from 2.7–3.3e39 (aX03, aX03c) to 1.2e39 erg/s, and in Hα, C III and He I the it-to-it scatter falls in proportion. The NLTE change does not fall. Over the states above 1e-2 of their element (`output.nltex_dmp_*`, the median of all such states in a region) aX03, aX03c and aX03n20 give 0.021, 0.020 and 0.025, with cells 1–44 at 0.008–0.010, 46–60 at 0.03–0.05, 61–80 at 0.25–0.27 (0.07 in aX03) and 81–106 at 0.05–0.10, and the logged median (states above 1e-4) stays at 0.6–0.65. The median over all states differs from the 0.04 quoted in 9j, which took another statistic. The narrow outer-CSM lines keep their FI/MC gap at 2²⁰ (template fit of 9j): He II 4686 formal integral 2.64e39, Monte Carlo −2.2 ± 0.8e39 erg/s (two iterations); Hα 2.37e39 against −0.7 ± 0.7e39. So the gap is systematic, not packet noise. These runs have `in_nltex_fij = 1`: `fij_update` replaces the J of the rates in 5–912 Å (groups and the incident J of the lines, except the groups in local detailed balance) with the formal solution's, so the EUV that sets He²⁺ and H⁺ in the CSM is not the J the packets carried. `output.nltexj` and `output.nltex_jmc` are written from that J, after `fij_update`; the raw Monte Carlo J below 912 Å is in no output. In cells 61–80 (aX03n20, the J of the rates, hydrogenic cross-sections and recombination coefficients) He⁺ ground photoionization absorbs 5.3e41 erg/s and recombination to the He⁺ ground state emits 5.45e41 (threshold τ 117 across these cells, 6–16 per cell in 60–68; the <228 Å luminosity entering cell 61 is at most 1.1e40): an on-the-spot cycle with no net absorption. The ground photoionizations are 0.31 of all recombinations, the ground share α₁/α_A, so the case-B recombinations that make 4686 (case-B estimate 1.3e40 erg/s in cells 61–80, 1.7e40 in 46–60) are re-ionized from the excited He⁺ levels: n = 2 (edge 912 Å, in the fij band, where 4πJ at 228–912 Å is 10³–10⁵ times that below 228 Å) and n = 3 (2052 Å, Monte Carlo J). J averaging does not reach that band under fij: `in_nltex_javg` acts in `nxt_store_jg` and `in_nltex_jbavg` in `nxt_tally_finish`, both before `fij_update` overwrites 5–912 Å, so a javg run (aX03ja) tests the averaging only above 912 Å and in the groups in local detailed balance. Averaging the J of the rates (aX03ja: aX03c continued 4 iterations with `in_nltex_javg` = `in_nltex_jbavg` = 0.7 at 2¹⁸) halves the drift of the outer CSM, although above 912 Å only: the median change over the states above 1e-2 is 0.018 (cells 1–44 0.008, 46–60 0.064, 61–80 0.111, 81–106 0.029). It does not change the Monte Carlo spectrum noise (2.6–2.7e39 erg/s per iteration in the line-free windows), since the escaping packets of each iteration are new, nor the narrow-line gap (He II formal integral 2.93e39, Monte Carlo mean of iterations 2–4 −2.2 ± 1.1e39; Hα 1.95e39 against −0.3 ± 1.1e39). EWs (as 9j): Monte Carlo iterations 2–4 6.2 ± 0.9 / 1.3 ± 1.5 / 12.8 ± 0.8 / 4.4 ± 2.8 / −0.9 ± 2.9 / −5.2 ± 3.6 / 12.6 ± 5.6; formal integral 6.9 / 6.1 / 18.0 / 4.5 / 0.9 / −2.5 / 20.3. Over the states of aX03c, aX03n20 and aX03ja the formal integral stays within ±3 Å in N III, He II and the blend. The rates with the Monte Carlo J (aX03fj0: aX03c continued 2 iterations with `in_nltex_fij = 0`; its first iteration is the same as aX03ja's, since the transport starts from the same state and seed and fij acts on the rates after it) do not remove the gap either. The formal integral of that state has more He II, not less: 9.2 Å, 3.16e39 erg/s, against 6–7 Å and 2.6–2.9e39 with fij; its second Monte Carlo iteration has −0.1 ± 2.0e39. On the same state (aX03fj0x: one iteration with fij = 1 from aX03fj0, whose `output.nltex_jmc` holds the formal-solution J, against aX03fj0's Monte Carlo J) the formal solution's J over the Monte Carlo's is 1.08 at 228–504 Å, 1.34 (cells 46–60) and 1.14 (61–80) at 504–912 Å, and 1.1–1.5 below 228 Å, against 0.99–1.01 at 912–2000 Å and 1.03 at 3000–9000 Å, where both are Monte Carlo (the sampling difference between the two iterations). The Monte Carlo J below 228 Å is starved beyond cell 70: 1.5e3 against 1.5e6 erg/s/cm² in cell 75, and none in cell 80. With it the He²⁺ fraction of cell 75 fell to 0.25 (0.997 in aX03ja). The NLTE change of aX03fj0 (0.054 over the states above 1e-2, 0.74 in cells 61–80) is the transient of the switch after two iterations. So the formal solution adds 8–34 % to the EUV J of the rates, but that does not make the formal integral's narrow He II, and fij = 1 stays: without it the outer CSM's He ionization rests on a few packets. The gap is on the emission side of the Monte Carlo, in how the reprocessed energy of cells 61–106 leaves as line photons, not in the rates.

9l. Emission-measure scan of the slow CSM (cells 46–106) at fixed emission measure (in progress). Both runs clump cells 46–106 harder without moving mass: A (emA: the ×0.1 state aB with `fcl` 0.03 → 0.01, n²·fcl and so the emission measure ×3, back to model A's) and B (emB: the ×0.3 structure of aX03ja with `fcl` 1 → 0.1, emission measure 0.9 of A's). Each is 6 iterations at 2¹⁸ from the parent's state with `in_nltex_javg` = `in_nltex_jbavg` = 0.7 (fij 1, tesolve t, `atoms_co2`), then the formal integral (fwEmA, fwEmB; fwAX03's input). The electron-scattering depth of the CSM uses the volume-mean n_e (n_e of the clumps × `fcl`). From the outer edge of cell 44 outward it is 0.822 in A and aB (equal, since the same mass is fully ionized) and 2.31 in B and aX03ja. The photosphere (τ = 2/3, interpolated) is at 1.12e15 cm in A and 1.62e15 cm in B. The ejecta (cells 1–33, `fcl` 1) carry the total τ of about 333. In cells 46–70 the clump n_e is 2.1e11 → 1.2e10 cm⁻³ in A and 6.4e10 → 3.7e9 in B, T_e 24.3 → 16.7 kK (A) and 23.9 → 16.0 kK (B), and He²⁺ is above 0.993. At these densities no atomic-data limit is reached: the collision strengths do not depend on density, level dissolution is on, collisional quenching of Hα needs about 1e13 cm⁻³, and the density suppression of dielectronic recombination (not modelled) may lower the C III and N III recombination by tens of percent at most. EWs (iin_lm; N III / He II / blend / Hβ / C III / He I / Hα; Monte Carlo mean of iterations 3–6 ± standard error; floor: the flux scatter in line-free windows is 3.3–3.4e39 erg/s per iteration, about 1.7 Å at 4686): A Monte Carlo 7.8 ± 2.2 / 8.3 ± 1.7 / 20.6 ± 6.6 / 1.3 ± 2.4 / 1.3 ± 0.9 / −6.7 ± 2.5 / 6.1 ± 2.5, formal integral 10.6 / 20.7 / 37.0 / 8.2 / 0.6 / −5.8 / 25.9 (aB's formal integral 7.6 / 13.9 / 24.4 / 10.8 / 2.7 / −6.0 / 23.7); B Monte Carlo 11.2 ± 0.3 / 13.1 ± 1.3 / 35.0 ± 2.8 / 10.6 ± 1.8 / 0.6 ± 0.8 / −3.4 ± 1.4 / 22.3 ± 3.4, formal integral 10.9 / 19.6 / 39.6 / 11.5 / 1.0 / −1.0 / 29.9. SN 1998S (9j) has 13.9 / 13.1 / 34.8 for N III / He II / blend and 33.9 for Hα. B/V (4150–4250 over 5100–5300 Å) and R/V (6800–6900 over 5100–5300 Å): A 1.39 / 0.46 (Monte Carlo), 1.39 / 0.48 (formal integral); B 1.57 / 0.52 and 1.51 / 0.50; aB's formal integral 1.44 / 0.45. Neither run has converged. The logged undamped median falls 1.36 → 0.26 in A (the transient of the switch) and stays at 0.47–0.48 in B over iterations 4–6. Over the states above 1e-2 the change is 0.014 in A (cells 46–60 0.054) and 0.009 in B (cells 46–60 0.058), and the Monte Carlo He II still rises from iteration to iteration (A 6.0 → 13.0 Å, B 10.6 → 15.7 Å over iterations 3–6). So the Monte Carlo means are lower bounds; continuations of 4 iterations (emA2, emB2) are running. For the first time the Monte Carlo has narrow He II and Hα well above the floor. At nearly equal emission measure the gap between the formal integral and the Monte Carlo is much smaller in B (Hα 22 against 30 Å, He II 13 against 20) than in A (6 against 26, 8 against 21). Working hypothesis, until the per-ion emission tally (SL_EMION, scratch build) names the emitters: the Monte Carlo's narrow-line deficit in A depends on the CSM's scattering depth and geometry, how narrow line photons from cells 46–60 escape compared with being broadened by electron scattering, not on the emission measure alone.
9m. Continuing the scan, the emitters of the Monte Carlo spectrum by ion, line and region, and the colour criterion (diagnosed; the line deficit and the reverse-shock emission open). Four more iterations of each run (emA2, emB2; the same recipe, then fwEmA2, fwEmB2) give, as 9l (iterations 3–4 of the continuation for the Monte Carlo; its first iteration is biased, see below): A Monte Carlo 17.0 / 10.6 / 35.0 / −1.6 / 3.5 / −1.1 / 4.3, formal integral 15.2 / 20.3 / 42.9 / 6.4 / 0.0 / −3.2 / 19.2; B Monte Carlo 9.7 / 15.7 / 35.0 / 11.0 / 4.7 / −4.0 / 27.1, formal integral 11.9 / 22.0 / 43.1 / 11.4 / 0.1 / −2.8 / 34.2. One iteration scatters widely: in B the blend of iterations 1–4 is 33.4 / 52.1 / 32.8 / 37.2 Å, so a two-iteration mean scatters by about 6 Å in the blend. The logged undamped median falls to 0.26 (A) and 0.35 (B), and over the states above 1e-2 cells 46–60 still change by 0.06 (A) and 0.094 (B, cells 1–44 0.003) per iteration. The damping weights of cells 46–60 are 0.82–1.0, so this is a slow monotone drift, not a period-2 cycle. B (emB2) is the IIn analog state of model A, with that drift as a known limitation. Anderson acceleration of the populations (`in_nltex_acc` = 3, emB3: emB2 continued, stopped after iteration 4 by the rule set in advance: cells 1–44 above 0.005 or the undamped median above 0.35) halves the drift of cells 46–60 (0.094 → 0.044) but triples that of cells 81–106 (0.032 → 0.107) and moves cells 1–44 to 0.0057; its EWs (iterations 2–3: blend 52.1 and 51.9, He II 18.2 and 23.0, Hα 29.0 and 31.7 Å) lie within the per-iteration scatter of emB2. It stays off. The far-side core-absorption tally of `in_nltex_esrates` (`nxt_efsum`) was not saved in a state, so the first iteration of every warm start had no far-side core absorption; `output.nltex_jef` now carries it (port of the csm-icn fix). The three IIn analogs are byte-identical, an esrates = f run is byte-identical, and a formal integral of an esrates = t state without the file is byte-identical to the one before the fix: the tally acts in the Monte Carlo rate iterations only. Emitters (scratch diagnostic `SL_EMION`, not committed: escaped luminosity by the last emission's ion and line, and by the region of the cell of the last emission and whether the packet was electron-scattered after it; validated by two iterations from A's state byte-identical to emA2's, and the regions summing to the escaped spectrum; an earlier run on a build without MPI, emE, is consistent within the Monte Carlo noise but not byte-validated). In A at 4000–5000 Å He II 4686 is the last emitter of 25 % of the escaping light (3.9e41 erg/s; Hβ and Hγ 1.3e41 each), and at 6100–7000 Å He II 6560 (4–6) escapes 5.6e40 against Hα's 1.16e41: a third of the line light in the Hα window is He II, so the "Hα" EW of a model includes He II 4–6. By region (iteration 2): the CSM (cells 56–106) emits narrow He II 4686 of 2.0e40 erg/s (1.4e40 of it not electron-scattered after the emission) and Hα of 1.03e40 (6.8e39), close to the formal integral (4.2e40 and 1.6e40), but the light last emitted in the reverse shock, the dense shell and the ejecta has negative features in the same windows against its own continuum (He II: CDS −5.6e39, reverse shock −3.7e39; Hα: ejecta −1.15e40, reverse shock −2.8e39), and the total is 1.37e40 (He II) and −1.0e39 erg/s (Hα). So electron scattering of the CSM's own line photons is not the main cause of the Monte Carlo deficit (the hypothesis of 9l); the narrow lines are there and are offset by structure in the light from the shock and the ejecta (one iteration, so the size of the offset is uncertain). Colour. Of the escaping B light (4150–4250 Å) 43 % was last emitted in the ejecta, 38 % in the dense shell, 11 % in the reverse shock (cells 34–41) and 7 % in the CSM; of the V light (5100–5300 Å) 34 %, 28 %, 30 % and 8 %. The ejecta and dense-shell light has B/V 1.91 and 2.06, the reverse-shock light 0.57, and the total 1.51. By process the reverse-shock light is all thermal emissivity (Planck at T_e times the emission opacity), and it is red as emitted (`output.src_luminos`: B/V 0.59, a spiky spectrum, 87.5 % of the emitted V source light; the reverse shock gets 35 % of L_bol from the luminosity column), not filtered on the way out. At T_e 1.2–1.6e5 K the Planck function is Rayleigh–Jeans in the optical, so the emission opacity must rise to the red; in the reverse-shock cells every element is entirely in its top state (H II, He III, C V, O VI, Ne V, Na III, Mg V, Si V, S V, Ca V, Fe VII), whose lines enter the LTE opacity with Boltzmann populations at T_e. The continuum of every region is red (thermal and bound-free B/V 0.57–1.29); the ejecta and dense shell reach 1.9–2.1 through line light in the B window (He II 4200 and the electron-scattering red wings of Hδ, Si IV 4116, He II 4100 and N III 4103). SN 1998S has line light there too: in the same windows on the dereddened x_2 spectrum (E(B−V) 0.15) B/V is 1.98 (1.72 undereddened), but over the line-free 4450–4580 Å window V it is 1.70, against 1.65–1.82 for the analogs (emA2 1.67, emB2 1.82, formal integrals 1.65–1.74). The continuum colour criterion is therefore 4450–4580 over 5100–5300 Å, and 4150–4250 over 5100–5300 Å is reported as a line-affected index; the B/V gap of 9j is mostly line strength, of the same kind as the flash-line deficit. A mild residual remains at 4770–4825 Å (over V: analogs 1.23–1.28, SN 1998S 1.41). (`98S:50877` in the line tools took the first file of the epoch, which starts at 5180 Å; it now takes the one that covers most of 3800–7000 Å, x_2.) Open: which opacity sets the reverse shock's thermal emission and its thermal balance (a per-component split of the LTE terms is running), and which ions the model atoms need above their top states. Caution on the colour match: the per-component split (lsR) shows that the reverse-shock thermal balance, and its red emission above, come from the LTE lines of the top ions with Boltzmann populations at T_e, i.e. from the truncation of the model atoms. The continuum-colour match of A and B is therefore not evidence for their reverse-shock emission. A first test with the next ion of N, O, Ne, S, Ca and Fe added (emX) is void: its seed (`extend_nltex_state.py --spread`) left the excited super-levels of the added ions at zero, where the geometric damping of the populations keeps them (44 decades below their grounds after four solves); `--boltz` seeds them, and the run is being repeated (emY). Provisional, from a rate dump of that state (`SL_RATEDUMP`, cells 34–60; to be redone on the emY state): in the reverse shock (cell 37, T_e 2.1e5 K, n_e 1.1e10) the ionization out of O VI, N V, Ne V and C IV is photoionization by the field below 504 Å, electron impact is 2e-4 of it, and the recombination coefficients the code uses (O VII→VI 2.5e-12, N VI→V 1.6e-12, Ne VI→V 1.1e-11, C V→IV 5.6e-13 cm³/s) equal the Milne integrals of the model atoms' cross-sections (within a factor of about 1.5 of the published RR+DR values; C V→IV about 2 low, the C IV atom having 15 levels). The field below 89 Å (4πJ 2.7e9 erg/s/cm², 1e-7 of 4πB at T_e) is made in the reverse shock: it is 6–7 decades lower in the ejecta and the dense shell on either side and absent from the forward shock, so it is not injected; with it the O VI ground alone gives O VI/O VII of about 0.7 %. emY (provisional; the `--boltz` seed, the jef port and the Icn fixes B and A, two chunks of two iterations, not converged: the undamped median stays near 47 and T_e outside the reverse shock moves by 0.87–1.30 per iteration): with the next ion of N, O, Ne, S, Ca and Fe and their excited states, the reverse shock is pinned again by the LTE lines of the new top ions (cooling/heating 1.03 at 1.8–2.15e5 K, against 1.2–1.64e5 K in B), one stage higher and about 35 % hotter; in the first chunk, before the walls ionized, it had no root below te_tmax and the adjacent ejecta and dense-shell cells (31–33, 42) heated at the step cap toward roots of 1.5e5–2.7e6 K, which fell to their T_e in the second chunk as their own collisional line cooling came in (×10–30). 45 % of the reverse shock's emitted power is now at 100–228 Å (B: 2 %; 912–2000 Å 41 → 14 %, above 4000 Å 18 → 11 %), the inner forward shock is heated (cell 46 23.8 → 31.8k K, O V instead of O IV there), and the hard field below 89 Å stays in the reverse shock and its walls. The rate dump of the emY state confirms the photoionization balance above (O VI → VII 2.7e-2 up, 2.8e-2 down per O, electron impact 2e-4 of it). The continuum colour 4450–4580/V goes from 1.75 to 1.44–1.56 (formal integral 1.74 → 1.40; SN 1998S 1.70), i.e. it moves by about 0.3 per ion stage of the reverse shock's ladder, and the lines move by more than their differences from SN 1998S (Monte Carlo blend 39 → 20–31 Å drifting, Hβ 11 → 0–2 Å; formal integral Hα 34 → 48 Å). Neither B nor emY is the physical reverse-shock spectrum: a single-temperature zone with distributed shock heating stands for a radiative shock that cools through 1e7 → 1e4 K, and the truncation of the ion ladder either pins its T_e (the LTE lines of the top ions) or lets it run to te_tmax (1e7 K, a module default in tebalmod.f90, not an input). B stays the IIn analog with this as a known limitation; the emY line is stopped. Options (a design choice, open): the full ladder for C, N, O (to the bare nucleus), Ne (to Ne IX), S (S VIII), Ca (Ca VII) and Fe (Fe XI–XVII) from atoms_co2, a data run of about 2520 states and 153k lines; deposition of the reverse shock's power in the dense shell (the lum column of input.str, no code); or a prescribed emergent cooling-flow spectrum, for which the CIE shock source (`in_shock_dvmin`, `in_shock_cie`) exists but finds shock cells by a velocity drop, which in D16A02D is in the dense shell (cells 42–44), not in the reverse-shock cells. emC7 (negative result; the second option combined with the third, input only, no Fortran): emB2's parameters, state, damping memory and Monte Carlo J, with the reverse shock's power moved into the dense shell (the lum column of input.str: the emission of cells 34–41 set to zero and 8.863e42 erg/s each added to cells 42 and 43, L_bol unchanged) and emitted there as the CIE cooling flow (`in_shock_dvmin` 1d8, `in_shock_cie` shock_cie_t9.dat, `in_shock_tmax` 1d7); two chunks of two iterations, a formal integral after them, and gates set in advance after each chunk (|ΔL_bol| above 5 % of emB2, any of cells 31–33 and 41–46 above twice its emB2 T_e, RSS above 12 GB). The shock finder takes four cells (42–45, post-shock T up to 9.6e8 K, capped at 1e7 K). The first chunk passed (L/L_emB2 1.008, RSS 8.2 GB); the second tripped the T_e gate in cell 42 (5.93e4 K, 2.25× emB2's 2.64e4), so the formal integral was not run. Neither side converges: the reverse-shock cells, now without heating, cool at the step cap (1/1.5 per iteration; cell 37 1.64e5 → 1.09e5 → 7.3e4 K, cell 34 1.19e5 → 5.3e4 K), and cell 42 heats at it (2.64e4 → 3.96e4 → 5.93e4 K); cells 43–46 move by less than 12 %. Monte Carlo EWs (iin_lm; N III 4640 / He II 4686 / blend 4660 / Hβ / C III 5696 / He I 5876 / Hα, Å): emC7 iteration 4 21.8 / 32.4 / 77.8 / 14.5 / −0.8 / −3.8 / 30.0 (iteration 2 22.4 / 31.6 / 73.8 / 13.9 / 4.3 / 7.2 / 68.0), emB2 (last iteration) 12.1 / 17.4 / 37.2 / 16.0 / 3.9 / −2.6 / 27.1, SN 1998S 13.9 / 13.1 / 34.8 / 8.8 / 0.7 / −1.0 / 33.9. Indices (He II 4200 and 4100 blend EWs, Å; 4450–4580/V, 4770–4825/V, B/V, R/V): emC7 2.41 / 6.82 / 2.383 / 1.420 / 1.828 / 0.526, emB2 (its last Monte Carlo iteration, as for the EWs) 0.80 / −1.67 / 1.899 / 1.250 / 1.636 / 0.550, SN 1998S −0.15 / 3.27 / 1.699 / 1.409 / 1.982 / 0.378. Reading: the cooling-flow EUV deposited in the dense shell doubles He II 4686 and the 4660 blend (to 2.5 and 2.2 times SN 1998S) and makes the continuum too blue (4450/V 2.38 against 1.70), while 4770/V reaches SN 1998S's value; the reverse shock and the dense shell run away at the step caps in opposite directions. The continuum colour now brackets the observation by recipe: emY (4450/V about 1.5, too red) < SN 1998S 1.70 < emB2 1.90 < emC7 2.38. The emC line is stopped (no 3e8 K variant); emB2 stays the analog. The CIE band shares and the location of the EUV absorption were not measured. Decision: the reverse shock is parked and no ladder run is made. With the full ladder (C, N, O to the bare nucleus; Ne to Ne IX, S to S VIII, Ca to Ca VII, Fe to Fe XVII; about 2880 states, +82.5k lines, about 4.5–5 GB per rank, so 2 ranks only) the top stages of S, Ca and Ne would still carry LTE line lists with Boltzmann populations, so the expected outcome is the pin moved up once more (as in emY) or no root below te_tmax; neither is the cooling flow. The limitation of the analog is stated in §4.11.
10. The observed-line-metric harness (EW, decrement, absorption share, peak velocity on a common ±5000 km/s window; `balmer_validation`) as regression tests; grids for the A/B/C model series; comparison with CMFGEN/ARTIS spectra of the same hydro snapshots.

## 4. Results

### 4.1 Transport benchmark

`Tests/benchmarks/pcygni/`: pure-scattering line (τ = 3 at the photosphere,
τ ∝ r⁻⁷, homologous), photosphere as a Lambertian inner boundary
(`in_innerbc = 'thrm'`), against the analytic Sobolev profile (`analytic.py`):
χ²/dof = 1.21 over 32 velocity bins, largest deviation 2.9σ.

### 4.2 Stage-1 integration runs (STELLA A4 and A7 at day 20)

Line metrics on the common ±5000 km/s window (EW positive = net emission), measured
with the same code as the observations (`balmer_validation`):

| Run | L_out (erg/s) | EW5(Hα) Å | EW5(Hβ) Å | Hα absorption share | Hα peak (km/s) |
|---|---|---|---|---|---|
| legacy (A4) | 1.1e42 | +1.5 | +2.8 | 0.46 | 50 |
| exact Doppler only | 1.1e42 | −15.6 | −9.3 | 0.78 | 300 |
| + NLTE H, legacy surface source | 1.1e42 | −95 | −79 | 1.00 | −5000 |
| stage 1, all switches (A4, 0.2 M☉ CSM) | 2.2e42 | −79 | −49 | 1.00 | 300 |
| stage 1, all switches (A7, 2 M☉ CSM) | 1.0e43 | +17 | −55 | 0.31 | 3950 |
| observed SNe IIn, 10–30 d (median, n = 21/20) | — | ≈ +100 | ≈ +25 | 0 | 0 |

What the runs show:
* The exact Doppler treatment moves the A4 Hα absorption trough from −1000 to
  −3000…−5000 km/s, where the line-forming ejecta are.
* With NLTE H the CSM of A7 is photoionized by the shock radiation out to
  4.35×10¹⁵ cm (n_e ≈ 10⁹–10¹⁰ cm⁻³, τ_es ≈ 5); b₃/b₂ grows outward to ≈ 3, so
  the Hα source function exceeds B(T_gas). The cold dense shell stays neutral.
* Hα is still far too weak. A slow (300 km/s) optically thick CSM can emit an
  optically thick Sobolev line only at a rate ∝ S·|dv/dr|; with the hydro gas
  temperature (12 000 → 4700 K) this gives EW ≈ 10–20 Å. The observed ≈ 100 Å
  needs the CSM electron temperature from heating by the shock radiation instead of
  the hydro temperature (B_Hα rises 27× from 6000 to 25 000 K).
* The shock luminosity absorbed by metals is re-emitted as LTE metal lines (Ca II,
  Si II 6355, Fe II), broadened by electron scattering. Two causes: metal line
  opacity is smeared over the group without Sobolev saturation, which overestimates
  it by up to τ_line in the slow CSM, and lines are pure absorbers (ε = 1).

These define stage 2 below.

### 4.3 Stage-2 runs (A7 and A4 at day 20)

Same metrics; each step adds to the previous one (10–12 iterations for the runs with
the electron-temperature solve; final runs: all stage-2 switches as written by
`Tools/stella2superlite_csm.py`):

| Run | EW5(Hα) Å | EW5(Hβ) Å | Hα absorption share | Hα peak (km/s) |
|---|---|---|---|---|
| A7 stage 1 | +17 | −55 | 0.31 | 3950 |
| A7 + Sobolev lines of the other elements, H bound-free fix | −57 | −48 | 1.00 | 5000 |
| A7 + T_e from the thermal balance, other elements at the hydro temperature | +970 | +295 | 0.00 | −100 |
| A7 + T_e, other elements in the nebular approximation (final) | +32 | −42 | 0.05 | 600 |
| A4 stage 1 | −79 | −49 | 1.00 | 300 |
| A4 all stage-2 physics, nebular approximation (final) | +241 | +9 | 0.00 | −50 |
| observed SNe IIn, 10–30 d (median) | ≈ +100 | ≈ +25 | 0 | 0 |

What the runs show:
* Sobolev lines of the other elements remove the narrow LTE metal emission (Ca II,
  Si II 6355, Fe II, the IR triplet) that the smeared opacity produced in the slow
  CSM; part of the stage-1 "Hα emission" of A7 was this contamination.  The
  transport is 4× faster.
* With the Balmer and higher continua in the opacity (stage-1 bug) and the dilute
  radiation field above the photosphere, n = 2 is overpopulated in the CSM
  (b₂ ≈ 6–10 ≈ 1/W, set by photoionization from n = 2), the Balmer continuum is
  optically thick (τ ≈ 1.5) with a source function ≈ B/b₂, and the UV below
  3646 Å is absorbed.  With the hydro temperatures Hα is in absorption.
* The electron temperature is decisive and is set by the other elements.  With
  their LTE populations at the hydro temperature, their photoabsorption of the shock
  EUV/X-rays dominates the energy exchange of the CSM and the shocked gas, T_e
  reaches 2–4×10⁴ K, and the Balmer lines are 5–10× stronger than observed with a
  flat decrement (≈ 1.7) but the observed shape: narrow core on electron-scattering
  wings.  In the nebular approximation, with their recombination emission computed
  from Saha equilibrium with the next ion at T_e (Kirchhoff's law with the actual
  populations misstates it), the outer CSM settles at 6000–12 000 K, close to the
  hydro temperatures, photoionization heating balancing recombination cooling.
* Final runs (nebular approximation): the CSM of both models is fully ionized with
  T_e ≈ 6000–9000 K in most of it (median 8900 K for A4, 8300 K for A7; T_rad of
  the dilute field 2400–11 000 K) and n = 2 strongly overpopulated (median b₂ ≈ 220
  in A4, 12 in A7).  A4 (0.2 M☉ CSM) now has a clean continuum and a strong narrow
  Hα on electron-scattering wings with no absorption — the SN IIn morphology — but
  the core is 7× higher than the observed median and Hβ is weak (Hα/Hβ ≈ 17
  against ≈ 3.6 observed).  A7 (2 M☉ CSM) has weak Hα (+32 Å) and Hβ in absorption.
  The observed median lies between the two models.
* The temperature of the shocked gas behind the cold dense shell is not converged in
  12 iterations (changes of ~20 % per iteration in a few cells, T_e up to
  4–5×10⁴ K): its cooling depends on metal ions that the nebular approximation
  describes only roughly.  The cold dense shell oscillated between iterations before
  the adaptive damping.

The line strengths of these models therefore hinge on the ionization and cooling of
the elements heavier than He in the photoionized CSM, which LTE-based treatments
bracket but cannot settle (EW(Hα) from ≈ 30 to ≈ 1000 Å for A7).  NLTE ionization
with consistent recombination and line cooling for the abundant metals (§3, items 2
and 6) is the next step; He I/He II (item 1) adds the main missing EUV opacity and
coolant of the CSM.  The steep decrement of A4 points to the Balmer line transfer in
gas with b₂ ≫ 1 (Hβ optically thicker and converted to Hα + Pα), to be checked
against an independent code (e.g. CMFGEN) on the same snapshot.

With the stage-3 physics (NLTE macro-atoms for all 43 ions of the model,
DDMC with local detailed balance for the thick continua, edge-aligned
groups, the CIE spectrum of the shock cells, T_e from the thermal balance,
the formal integral with Doppler profiles; `s9_A4`, 16 iterations and 2
more from its state) A4 has the observed decrement (R5 = 3.1–4.2 against
≈ 3.6) but EW5(Hα) = 340–390 Å, 3–4 times the observed median, and He I
5876 as strong as Hα (EW ≈ 130 Å within ±3000 km/s) with He II 4686 and
He I 7065: the shocked shell (T_e ≈ 1.8×10⁴ K, He fully He⁺) and the
CSM photoionized by the shock's CIE spectrum (He⁺ up to 6 % at 2×10¹⁵ cm,
H I 2×10⁻⁴–2×10⁻²). The solver matters here: IMC everywhere with uniform
515 km/s groups (the Lyman edge inside a group, `s8_A4`) left the same CSM
neutral (H I 0.8–0.97). There is no independent reference for this flow:
its velocity falls outward from the cold dense shell (4800 → 630 →
240 km/s), while CMFGEN's comoving-frame transfer assumes a monotonic flow.

Most of that He I emission was an artefact of the thick groups. DDMC
gives a packet absorbed in a cell's lump of thick groups to a group by
its rate κ S (`grd_spk`), and S held only the cell's own emission: at
T_e ≈ 2×10⁴ K the H and He I continua, not the He II continuum and the
EUV where the cooling flow of a shock cell emits. The shock's EUV
therefore cascaded through He I while the rate equations, whose J in
these groups is S, saw no extra ionizing radiation: He I at 10⁻³ of He
re-emitted 1.5×10⁴¹ erg/s in 5000–7000 Å (He I 5876, 6678) and
1.2×10⁴¹ erg/s at 1–2.5 µm, 17 % of the escaping luminosity in He
lines. With the emission of the shock cells in S (`s10_A4`, 6
iterations from `s9_A4_c2`) the shocked gas is 50–86 % He²⁺ between
1.52 and 1.65×10¹⁵ cm (T_e up to 3.7×10⁴ K), the edge of the cold
dense shell and the CSM out to 1.9×10¹⁵ cm are He⁺ (0.54–0.99; before
He⁰ with 0.09–0.17 He⁺ in the CSM), the He I lines vanish (8×10³⁹ erg/s
in 5000–7000 Å), He II 4686 grows, and the UV lines of C, N and O carry
4.6×10⁴¹ instead of 1.3×10⁴¹ erg/s, so that the optical luminosity
(3500–10 000 Å) falls from 1.05 to 0.88×10⁴² erg/s. EW5(Hα) is 190–200 Å
(Monte Carlo, formal integral), twice the observed median; part of the
340–390 Å before was the blueshifted He I 6678 within 5000 km/s of Hα.
He II 4686, blueshifted to −5000 km/s, fills the blue sideband of Hβ
(−16 000 to −12 000 km/s), so that the sideband continuum puts Hβ into
net absorption (EW5 −3 to −7 Å); against the red sideband alone Hβ is
67–80 Å in emission and R5 = 2.0–2.4 (`s9_A4_c2` on the same continuum:
2.7–2.8). The single-pass formal integral follows the Monte Carlo
spectrum within 2 % in every band of 3500–10 000 Å.

The formal integral of A4 against its own Monte Carlo spectrum. With
the Monte Carlo J for the electron scattering, the formal integral of
`s9_A4_c2` followed the Monte Carlo spectrum within 1–9 % in every band but
He I 5876 (0.78 of the Monte Carlo flux at 5800–5960 Å). With 12 passes
of the electron-scattering J (`in_fi_nes`) it lost flux in the bands of
the strong lines (He I 5876: 0.42, Hα: 0.64, 5500–5800 Å: 0.74,
3500–4500 Å: 0.83 of the Monte Carlo flux) while the continuum bands stayed
within 3 %; its J was 0.78–0.82 of the Monte Carlo J in every cell outside
the cold dense shell. The passes scattered photons into the cores of the
He I lines, whose source functions belonged to the inconsistent He I
populations above. With the shock in the source functions (`s10_A4`,
`fi_A4s10_c60`) the 12 passes take L 3 % below the single pass, their J is 0.95–1.05
of the Monte Carlo J in every cell (median 0.98), and the spectrum
follows the Monte Carlo one within 1–4 % in every band of 3500–10 000 Å
but 3500–4000 Å (0.92); the Balmer lines lose 10 % (Hα, F5) and 17–25 %
(Hβ, against the red sideband) of their flux to the scattering. Static
profiles of the metal lines in the slow CSM (58 of 82 cells,
`in_nltex_dopmc` 2 with `in_nltex_dopes`; `s11_A4h`, six iterations from
`s10_A4`) barely move the optical spectrum (EW5(Hα) 163–187 Å, 158 Å in the formal
integral with 12 scattering passes, `fi_A4h_q12`, within 3 % of the Monte
Carlo spectrum; with level dissolution, four more iterations after the
fixes of the MPI broadcast of the nebular ζ table, which the other ranks
had read beyond its end, and of the thermal balance (§4.4), `s12_A4`:
180 Å in the Monte Carlo, 160 Å in the 12 passes; Hβ
against the red sideband 48–54 Å, R5 2.7–2.8; He II 4686 a little
stronger and bluer), but the populations of the CSM still change by
22–29 % per iteration after six: for A4 the Sobolev lines stay the
default.

A7 with the stage-3 physics (`s10_A7`, 16 iterations from scratch, the
default reflecting inner boundary where the stage-2 A7 runs had the
thermalizing one): the CSM is fully ionized (x(H II) ≥ 0.995) at
T_e = 6000–9700 K with b₂ = 1.4–5 and b₃ = 1.7–12 (Hα thick: Sobolev depth
400–1600), and the photosphere lies in it (4.3×10¹⁵ cm). The Monte Carlo
spectrum has a narrow Hα core on weak wings, EW5(Hα) 97 Å, Hβ 47 Å,
R5 1.1 (observed median ≈ 100, 25 and 3.6): the decrement is far too
flat. It is not converged (the largest change of a state per cell,
median, 27–43 % per iteration in the last five), and its formal integral
does not follow the Monte Carlo: on the same populations (two more
iterations with 2¹⁶ packets, `s10_A7c`) the formal integral's Hα has 3–4.5 times the
Monte Carlo flux within ±500 km/s (EW5 248 against 97 Å; with 12
electron-scattering passes alike, `fi_A7c_c60`), where A4's agree within
7 %. With Sobolev resonances in the formal integral (`fi_A7c_sob`) the
core is 0.75 of the Doppler one's and the line (8.1×10⁴⁰ erg/s within
±5000 km/s) matches the Sobolev escape of the populations (net
7.5×10⁴⁰ erg/s, 5.3×10⁴⁰ of it from the CSM), while the Monte Carlo
emits 0.5–0.7 of that: the populations of the CSM are not those of the
Monte Carlo's energy flow through H. Their Hα incident intensity is the
continuum fallback (no resonance estimate in the CSM cells: the CSM
decelerates outward, so the photons of the faster gas inside reach it
blueshifted and drift further to the blue). A7's line strengths are not
reliable yet.

The cause is the electron scattering of the CSM. A7's CSM (1.9–5.3×10¹⁵ cm)
moves at 225–300 km/s and slows outward, so the velocity changes by
about one Doppler width across a cell, and electrons scatter a photon
many times while it drifts through a line: a photon that an electron
scatters into the core of Hα is absorbed there, which a Sobolev point
resonance, met only by a photon whose comoving frequency drifts through
it, does not do. Static Doppler profiles of all lines in the slow cells
absorb those photons, and the Monte Carlo and the formal integral agree
(EW5 of Hα in Å; single-pass formal integral with the Monte
Carlo J and its trapped-photon term, and with 12 scattering passes as
`cmf_flux`; the runs from `s10_A7p` on had 2¹⁶ packets per iteration,
`s10_A7y2` 2¹⁸):

| A7 day 20 | Monte Carlo | formal integral | 12 passes | R5 (MC, 12 passes) |
|---|---|---|---|---|
| Sobolev lines (`s10_A7p`) | 104 | 254 | | 0.95 |
| Sobolev lines, level dissolution (`s10_A7d`, four more iterations) | 121 | 248 | | 1.40 |
| `in_nltex_esrates` (`s10_A7y`, four more iterations) | 187 | 209 | | 1.47 |
| `in_nltex_esrates`, four more (`s10_A7y2`) | 176 | 216 | 253.6 | 1.62, 1.71 |
| static Doppler profiles of all lines in the slow cells (`in_nltex_dopmc` 2, `in_nltex_dopz` 1, with `in_nltex_dopes`; `s10_A7s`, six more iterations) | 209 | 300 | 222.5 | 1.45, 1.73 |
| the same with level dissolution and 2¹⁸ packets, eight more iterations (`s12_A7`, the recommended configuration of §5) | 236 | 290 | 232.7 | 1.47, 1.61 |
| the same after the fixes of the ζ broadcast and the thermal balance (§4.4), six more iterations (`s13_A7`) | 237 | | 226.8 | 1.45, 1.63 |

With static profiles the single-pass formal integral adds the
trapped-photon scattering of the Sobolev escape on top of the profiles'
own (300 Å); the 12 passes, which take the scattering from the J of the
formal solution, follow the Monte Carlo within 6 % (1.5 % after eight
more iterations with 2¹⁸ packets). With
`in_nltex_esrates` (Sobolev resonances that absorb the scattered photons
in their profiles) the single pass came close to the Monte Carlo, but the
12 passes give 1.44 times its Hα. A7's Hα is thus 220–235 Å with a flat
decrement (R5 1.45–1.75; the observed median is
≈ 100 Å and 3.6). The largest change of a state per cell is still
10–12 % per iteration (median over the cells; 15–17 % with 2¹⁶ packets),
which the noisy trace states dominate: EW5(Hα) of the Monte Carlo stays at
227–263 Å over the last seven iterations of `s12_A7` (236 ± 12 Å), as
A4's at 180–189 Å over those of `s12_A4`. For dense, slow CSM the static profiles
of all lines are needed; the default Sobolev lines are consistent where
the flow is fast (A4's formal integral follows its Monte Carlo within 3 %).

#### Production with the current physics (`Runs/iin_day20`, #83)

A4 and A7 with the kit's defaults (local detailed balance, Auger
ionization, static Doppler lines in the slow CSM, level dissolution,
Lyman Rayleigh scattering, continuum destruction, adaptive damping) and
the overlapping lines of the pairs with H or He (`in_nltex_ovlz` 2, §2):
with all 903 546 pairs the NLTE iteration of A4 swung by factors of
10–600 per iteration (median largest change 672, 21, 411, 18, 60), from
the metal blends of the slow line forest; Auger ionization by the shock
X-rays slows A7 (2.4 against 0.84 at the third iteration) but is not the
cause. 15 iterations on 4 ranks (A4 from four iterations of the same
configuration), then the formal integral with 12 electron-scattering
passes. The median largest change per cell fell steadily for A4 (1.9 at
the first iteration to 0.15 at the last) and reached 0.2 for A7 by the
fifth, the floor of its Monte Carlo noise (0.1 in `s13_A7`); neither
reached `in_nltex_tol` 0.02. Against observed SNe IIn near day 20 (the
duperfit templates, 300 km/s per pixel, rest frame, not dereddened; the
models smoothed to 600 km/s FWHM; `Tools/compare_obs_iin.py`):

| spectrum | EW(Hα) Å | FWHM(Hα) km/s | Hα/Hβ | F(4500)/F(6100) |
|---|---|---|---|---|
| A4 | 126 | 840 | 2.7 | 1.38 |
| A4 with all overlap pairs (`s15_A4` configuration) | 161 | 960 | 3.4 | 1.40 |
| A7 | 234 | 1200 | 1.4 | 1.95 |
| A7 with all overlap pairs (`s13_A7`) | 226 | 1200 | 1.5 | 1.89 |
| SN 2010jl, +19 d | 134 | 1800 | 3.5 | 1.43 |
| SN 2005ip, +18 d | 131 | 1500 | (blend) | 1.17 |
| SN 2006jd, +21 d | 197 | 1500 | (blend) | 1.43 |
| SN 1998S, +17 d | 6 | 2100 | | 2.20 |
| SN 2006gy, +23 d (SLSN-IIn) | 19 | 3000 | | |

The models are not fits to these events. A4 has the morphology of a
day-20 SN IIn and resembles SN 2010jl: the continuum from 4000 to
7500 Å within a few per cent of its shape, the EW of Hα of 2010jl and
2005ip, a narrow core on electron-scattering wings that follow 2010jl's
on the blue side to 1 % of the peak. Differences: the red wing falls
faster beyond +2000 km/s (2010jl has He I 6678 Å at +5300 km/s, weak in
A4), the core is narrower (840 against 1500–1800 km/s), and A4 has
N III/C III 4640 Å and He II 4686 Å, which no spectrum of the sample has
at this phase (SN 1998S only in its first days): A4 is too ionized near
the shock. A7 is bluer (the slope of SN 1998S) with Balmer lines of a hot,
thick gas (Hα/Hβ 1.4, Hβ peaking above Hα), unlike the day-20 sample; it
did so with every configuration since `s12_A7`. Neither model has the
broad Hα shoulder or the Ca II triplet of SN 2006jd. The overlap of the
metal blends had raised A4's Hα by a quarter (161 against 126 Å).
Three more iterations (18 in all) move the measures by Monte Carlo
noise only: A4 EW(Hα) 126 Å and FWHM 840 km/s unchanged, Hα/Hβ 2.71 to
2.58, slope 1.38 to 1.42; A7 EW(Hα) 234 to 220 Å (the ±5 % scatter of
`s12_A7`), Hα/Hβ 1.43 to 1.46, slope 1.95 to 1.93. The spectra are
converged to about 5 %, although the largest change of a state per cell
stays at 0.15–0.2.

A4's N III 4640 Å and He II 4686 Å (EW 25 and 6 Å, 43 Å for 4600–4720 Å)
are not from the Auger ionization (without it: 25.1 and 5.9 Å). They form
in the unshocked CSM ahead of the shock (1.8–2.9×10¹⁵ cm, T_e ≈ 19 000 K,
nitrogen all N IV out to 2.2×10¹⁵ cm, He III up to 0.37), photoionized by
the X-rays of the shock cells (1.3×10⁴² erg/s of shock luminosity at
n_e ≈ 10⁹ cm⁻³ and 1.6×10¹⁵ cm: an ionization parameter of a few hundred,
for which X-ray-heated gas is at ~10⁵ K). Those cells (1.5–1.7×10¹⁵ cm)
are at 9×10⁴–1.2×10⁵ K with every metal in the top state of its atom
(sn3: C V, N VI, O VII, Fe VII and above), which has no lines: neither
their cooling nor their absorption of the X-rays is in the model. With
sn4 (`Runs/iin_day20/table_sn4.txt`: C V, N VI, O VII, Ne IV–VI, Mg IV,
Si V, S V–VI, Ca V, Fe VII; 56 ions, 107 773 lines; eight iterations from
the converted state, `Tools/extend_nltex_state.py`) N III 4640 falls to
16 Å, He II 4686 stays at 5.7 Å, Hα rises from 123 to 156 Å and He I 5876
falls from 5.7 to 1.4 Å; the shock cells are still at 4×10⁴–1.4×10⁵ K
with nitrogen fully stripped and iron above Fe VIII. sn5
(`table_sn5.txt`) takes C, N and O to their hydrogen-like ions, Ne to
VIII, Mg to V, Si and S to VII, Ca to VI and Fe to XVI (Fe XVII, closed
shell, as the top state), with CMFGEN's super-levels; 75 ions, 3090
states, 208 434 lines: the extent of CMFGEN's atomic data (nothing above
Fe XVI; nxa_maxion raised from 8 to 26). Ten iterations from the
converted sn3 state (median largest change 0.10–0.17): the shock cells
stay at 7.8×10⁴–1.4×10⁵ K (sn3 0.9–1.2×10⁵, sn4 0.4–1.4×10⁵), now with
iron in Fe XIII–XVI (10–50 %) and Fe XVII and above (49–88 %), carbon
bare, nitrogen and oxygen hydrogen-like or bare: the X-ray heating of the
precursor does not depend on the atoms, the temperature is that of the
photoionized gas. The CSM ahead of it is 0.4–0.9×10³ K warmer than with
sn3, He III there half as abundant. Measures (models smoothed to
600 km/s; sn3 / sn4 / sn5): EW(Hα) 126 / 157 / 131 Å, FWHM 840 / 960 /
960 km/s, Hα/Hβ 2.6 / 3.9 / 4.1 (SN 2010jl 3.5), N III 4640 25 / 16 /
18 Å, He II 4686 5.8 / 5.7 / 3.5 Å, He I 5876 5.7 / 1.4 / 1.9 Å. The
higher stages of iron (Fe XVII and above hold half to nine tenths of the
iron of the shock cells) need atomic data beyond CMFGEN's (levels and
collision strengths of CHIANTI, photoionization of Verner or the
Opacity Project).
With sn6 (`table_sn6.txt`: sn5 and, from CHIANTI with
`Tools/chianti2superlite_atom.py`, Ne IX–X, Na III–XI, Mg VI–XII,
Si VIII–XIV, S VIII–XVI, Ca VII–XX, Fe XVII–XXVI; 133 ions, 6011 states,
280 291 lines; every element to its bare nucleus, ten iterations from the
converted sn3 state) no element is above its last ion: the iron of the
shock cells is Fe XIV–XIX, which cool them to 6.5–7.9×10⁴ K (sn5
0.8–1.4×10⁵ K); the CSM ahead is 1–2×10³ K cooler than with sn5 and its
He III half as abundant. sn3 / sn5 / sn6 (smoothed to 600 km/s): EW(Hα)
126 / 131 / 168 Å, Hα/Hβ 2.6 / 4.1 / 2.1, N III 4640 25 / 18 / 19 Å,
He II 4686 5.8 / 3.5 / 2.8 Å, He I 5876 5.7 / 1.9 / 0.7 Å, continuum
slope 1.42 / 1.35 / 1.34. The Balmer lines gain a blueshifted component
at about −2500 km/s (Hα 6510 Å, Hβ 4820 Å) from the accelerated gas of the
shock zone, whose cooler gas recombines faster; it carries most of the
change of Hα/Hβ. A7 (no gas above 2.5×10⁴ K, no element above sn3's
ions) does not depend on the atoms (sn3 / sn5: EW(Hα) 234 / 220 Å,
Hα/Hβ 1.43 / 1.45).
With the overlapping pairs of one element as well (`in_nltex_ovlsame`,
the kit's default; ten iterations, A4 from its sn6 state, A7 from the
saved sn3 state extended to sn6): A4 EW(Hα) 168 to 185 Å, Hα/Hβ 2.13 to
2.11, slope 1.34 to 1.30, 3500–4000 Å 10 % brighter relative to 6000–
6200 Å (1.19 to 1.31), N III 4640 bump 30 to 31 Å, He II 4686 2.8 to
4.0 Å, luminosity +7 %; A7 unchanged within the noise (EW(Hα) 220 to
221 Å, Hα/Hβ 1.45 to 1.47). A7's median largest change was still 0.4–0.6
at the last iterations (it started without the estimators of its state).

Cost of the statistical equilibrium (A7, sn3 atoms, 4 ranks,
`SL_NXTIMING=t`): one gas update spends 230–270 s per rank in `nx_el_step`
(the per-line escape and e.s. terms 120–160 s, the matrices 30–35 s,
`dgesv` 65–75 s) and about as much again in the overlap zones and terms;
the 11–17 cells per rank that end at the iteration limit (300) take most
of it.  The overlap terms now take the partners' K and K S from a cache
per element (identical numbers; a cell 10 % faster).  Two other changes
were dropped: profiles truncated at 7.1 Doppler widths in `nx_ovl_zone`
and the escape tables taken in logarithms agree with the full forms to
1e-12 and to the last bit, yet a gas update then ended with 60 instead
of 17 cells at the limit per rank and populations of those cells moved
by up to 15 % (`cell_jtest`, cell 20): the cells at the limit do not
converge, and where they stop is set by rounding.  Making them converge,
not a faster iteration, is what decides the cost and the reproducibility
of A7.  `in_nltex_iwin` (off by default) solves an element over its
populated ions, their neighbours and the ions they feed (others kept,
their inflows on the right side; the full system in the first three
iterations, every tenth and at convergence): Fe I–XVI cells within 1e-7
of the full solution (`test_ionwin`), 30 % less per iteration with 33–60
% of the states, but up to twice the iterations where the ionization
moves; it is for atoms of many ions (sn6 Fe: 1568 states).

Convergence of A4 with sn6 (4 ranks; runs of 2–10 iterations each from
the state of the one before, `SL_NXKEEP=t` keeping `output.nltex` of
every iteration).  What kept the cells from converging, and what was done:

| cause | effect | fix |
|---|---|---|
| geometric damping `sqrt(x*xn)` underflowed to 0 below ~1e-154 | a state at 0 never came back (an A7 Si state with 99.7 % of Si for 300 iterations) | `sqrt(max(x,1e-300))*sqrt(xn)` |
| lagged overlap terms of other elements over the line's own depth (`nxo_ins/K`) | rates of 1e299/s where the lower state is nearly empty: singular systems | incident intensity bounded by the partners' largest S |
| zones remade every tenth iteration of a solution | each remake kicks the lagged terms (A4 cells 300 vs 49–129 iterations) | `in_nltex_ovlremake = f`: the zones of the solution's start |
| pairs of H/He lines with metal lines | no unique metal ionization (solutions from LTE and the saved state 8–200× apart) | `in_nltex_ovlx = f`; N III 4640 + He II 30 vs 34 Å, O I 8446 3.5 vs 3.6 Å |
| limit cycles in negligible states (Ca at 6e-18, H at 6e-12 of the element) | cells at the limit of 300 with everything above 1e-10 converged | `in_nltex_dmask = 1d-10` |
| the full Fe matrix (1568 states) | `dgesv` 1350–1535 s per rank and gas update | `in_nltex_iwin = 1d-12`: slowest rank 2062 → 873 s |

The ion window is not what keeps cells at the limit (cell 48 cycled the
same without it), and Monte Carlo noise is not what keeps the outer
iteration from converging (4× the packets: the same states, T within 1 %,
Hα EW 177 vs 172 Å).  After these, 60 iterations from `prodset` to
`prodset6`: the median ion fraction (of those above 1e-4) moves 1 % per
iteration, 12–16 % of them by more than 20 % (16–25 % before); Hα EW
172, 156, 154, 150 Å, Hα/Hβ 2.17, 1.86, 2.08, 1.96, F(4500)/F(6100) 1.34,
1.03, 1.05, 1.08 at the ends of `prodset`, `prodset3`, `prodset5`,
`prodset6`.  9–18 cells per rank still end some solutions at the limit.

The cells beside the shock run away to a hot branch one after the
other: cell 29 (1.83e15 cm, unshocked CSM next to the last shock cell)
31 200 → 49 400 → 113 000 K over 12 iterations, then cell 30 33 000 →
76 000 K over the next 10, cell 31 starting.  The thermal balance
(`SL_TESCAN`, with the LTE term by band) has a root near 1.3e5 K for a
cell once heated, and what heats it is the LTE-opacity term at 10–100 Å
(4.9e-6 of 4.9e-6 erg/s/cm^3 absorbed in cell 28, 3.2e-6 in cell 29,
nothing emitted there): the K and L shells of C, N, O, Ne, Mg, Si, S
and Fe (`bfxs_inner`, absorption only, fast electrons that heat in this
ionized gas) absorbing the soft X-rays of the shock.  The extended lines
of the NLTE ions (`in_nltex_bbext`) are not it (the same term without
them).  A hot cell absorbs less, the X-rays reach the next: an X-ray
heating front of thermally bistable gas, physical, which in steady state
moves about one cell per 5–10 iterations (`in_te_secant` hardly faster,
as the cell's root rises with it).  How far it goes in a real precursor
depends on the time the gas has been exposed, so the place to settle it
is the time-dependent mode (model sequences, `in_nltex_prev`), not more
steady-state iterations; each cell that flips moves Hα EW and the
4440–4640 Å emission by 3–6 %.

Narrow P Cygni of the CSM in the CMFGEN twin of model A (`Runs/iin_day20/D16A20H`):
the narrow Hα is a blue-shifted emission peak without a trough. An absorption needs
the line source function below the intensity behind the gas (S/I_c < 1, not S/J): the
outer CSM has S/I_c = 0.2-0.5, but the CSM hugs the dense shell (1.6-2.4×10¹⁵ cm against
1.59×10¹⁵) and its emission beyond the disc fills the absorption, and its 110-230 km/s
are far from the -370 to -480 km/s minimum of SN 1998S. A cooler CSM (at its radiation
temperature) raised the narrow emission (peak 1.61 → 1.83). A structural limit of the
model; a 1998S-like variant needs a more extended CSM at about 400 km/s.

Hα core of the same twin, an open difference with CMFGEN: by region (`in_fi_mask`)
the ejecta are hidden behind the dense shell, the shell absorbs, and the CSM makes all
of Hα's emission, a core of FWHM 260 km/s at 1.30 of the continuum at 8 Å (1.67 native)
against CMFGEN's 1.06 (1.14 native, their Fig. 6 calibrated on Fig. 5): 4-5 times its
line flux, on the paper's own CSM (structure, velocities, hydro T held fixed as in
CMFGEN). In the CSM b₂ = 3-7, b₃ = 1.6-3, τ(Hα) = 70-90, S(Hα) ≈ 0.45 B(T_e); its net Hα
is 0.1 of Case B for the same gas (thick-line emission beyond the shell's disc, not
over-recombination). Excluded: the resolution of the comparison (at 40 Å still 1.105
against 1.026), the structure, the slow-cell line treatment (H and He with Sobolev
resonances in the slow cells, `in_nltex_dopz = 3`, raise b₂, b₃ 1.4-1.9 times and Hα
to 1.46), the Lyα escape (Sobolev β ≈ 10⁻³ against a static escape of ≈ 10⁻⁴ for
τ₀ = 0.8-1.9×10³: a static treatment traps more), a weak Balmer continuum (the CSM's J is
1.6-2.8 times the diluted emergent continuum). Settling it needs CMFGEN's populations of
the CSM of model A.


Time evolution of the twin of model A (`Runs/iin_day20/D16A02H`, `D16A20H`,
`D16A40H`). These are the structures of Dessart et al. 2016 Figs. 3-4 at 2, 20 and
40 d, with the hybrid lumg source and T held fixed. The table of peak/continuum
values against SN 1998S at +5, +20 and +31 d is in the D16A20H README.

- **Direction.** Every trend has the right sign: the continuum reddens, mostly
  between 20 and 40 d, C III 4650 and He II 4686 fade, and Hα falls.
- **40 d.** Every line is within 0.03 of 1998S +31 d. This run is not converged
  (median NLTE change 0.25 after 16 iterations).

Three points about the 2 d epoch:

- **Inner cut.** At 2 d the 14 innermost cells of the structure are cut. The
  inner boundary is then at τ_es = 364, still deep in the diffusion regime.
- **L_bol.** The hybrid source must be normalised to the luminosity that
  crosses the CSM. With CMFGEN's emergent 7.6e42 the optical continuum is too
  faint against the lines (Hα 4.1 of the continuum), and with 1.9e42 it is
  fainter still (Hα 5.4). With 2.75e43 (D16A02H; emergent L 3.5 times CMFGEN's)
  Hα falls to 2.6 against 1998S's 1.9 and CMFGEN's 1.2. So Hα/continuum is set
  by the continuum, not by the line, which changes little. A steady state
  cannot hold the radiation that the young shock has stored and is still
  releasing, so this run overshoots L. That is a limit of the steady-state
  model, not a parameter to tune.
- **Thermal emission at fixed T (`in_lumg_thermal`).** It thermalises J at
  τ_es = 10 (T_rad/T_e 1.05 against 0.55-0.75 with the lumg source). He II 4686
  and C III 4650 then come out at the 1998S level (1.49 and 1.38 against 1.41
  and 1.36), but the model emits 1.55e44 erg/s, 20 times CMFGEN's, and drifts
  by 6-30% per iteration.

  T_e comes from the input structure in all these runs (`in_tesolve = f`), at
  18 kK at τ_es = 2/3. The 2 d continuum is too red (B/V 1.70 against 1.97)
  because J stays below B(T_e) there, not because T_e is low. The construction
  that keeps L and lets T_e respond is the lumg source with `in_tesolve`, which
  is the next run (with the te_balance fix of 8c0a8f3).

The model atoms of csm-physics 9bfd7c2 (`atoms_co2`: C II, N III and Fe II with
the converter fix) raise λ4650 from 1.08 to 1.23 and He II 4686 from 1.14 to
1.32 at 2 d. The continuum is unchanged (B/V 1.49). Both runs are unconverged,
with a median change of about 0.3.

**The T_e solve and the 2 d analog (`Runs/iin_day20/D16A02D`).**

- **T_e solve on model A's CSM (e2S).** lumg with `in_tesolve` and `atoms_co2`,
  at L 7.6e42 and 8 iterations. L is conserved to 0.5%.
  - T_e at τ_es = 2/3 relaxes from 18.0 to 15.0 kK, and T_rad is 9.6 kK.
  - The continuum gets redder, not bluer: B/V 1.47, against 1.56 with T_e held
    fixed at the same L.
  - The reason is geometric. 92% of the lumg power is deposited at τ_es 7–18,
    in the shock region. Model A's slow CSM (w = 4πr²ρ = 6.3e17 g/cm, about
    0.1 Msun/yr at 100 km/s, τ_es 7.1) puts τ_es = 2/3 at 1.95e15 cm. At that
    radius L = 7.6e42 gives T_eff = 7.3 kK. A scattering photosphere's colour
    temperature is about 1.4 T_eff, near 10 kK, and B/V 1.47 is the colour of
    a 10 kK blackbody.
  - Hα is 4.8 of the continuum.
- **The 2 d analog.** 1998S's photosphere is ≲ 1e15 cm in the first week
  (Chugai 2001; Fassia et al. 2000). Chugai 2001 gives τ_T ≈ 0.2–0.3 outside
  1e15 cm (w ~ 1e16 g/cm), and Shivvers et al. 2015 give Mdot ≈ 6e-3 Msun/yr.
  So the 2 d analog scales the slow-CSM density by 0.1 (τ_es 0.7, w 6.3e16
  g/cm), between those values, and takes L_bol = 5e43 from Fassia et al. 2000.
  This is part of the analog's definition, not a fit.
  - τ_es = 2/3 moves to 1.13e15 cm, and T_rad there to 15.3 kK.
  - Hα drops to 1.46 (1998S 1.92).
  - C III 4650 and He II 4686 are 1.51 and 1.21 (1998S 1.36 and 1.41).
  - B/V is 1.66 (1998S 1.97). It is unconverged: the median change is 1.55
    after 16 iterations from a cold start, and B/V was 1.79 at iteration 8.
  - At the photosphere T_rad/T_e is 0.5. A 1998S-like continuum of 22–24 kK
    would need the photosphere nearer 5e14 cm (Chugai 2001).
  - At 2 d the 6800–6900 Å "R" window is dominated by the electron-scattering
    wing of Hα, so R/V there is not a continuum colour.
- **Reverse-shock variant (negative).** The 2 d analog with `in_tesolve`
  (e2X_16: `in_shock_tmax` 3e8, `in_nltex_fij` 0) puts the shock luminosity
  on the forward-shock side of the merged shock cells 42–45 (c44–45, 1.74e43
  erg/s). Chevalier & Fransson (1994) give a reverse shock that outshines the
  forward shock for steep ejecta. The test moved that luminosity, total
  conserved, into c42 on the ejecta side of the CDS. It ran two 4-iteration
  chunks from e2X_16 (e2R_17, e2R_18), then the 12-pass FI fwR18.
  - The flash lines vanish. EWs in Å (fwR18 / forward side fwX16 / 1998S
    +5 d): He II 4686 0.02 / 6.1 / 7.8, Hα −0.28 / 14.3 / 39.0. N III 4640
    reads 6.0 (fwX16 12.8, 1998S 8.9) inside a 14.8 Å blend, C III 5696 0.17,
    He I 5876 −2.5.
  - The optical bands rise by 25–50 %. The escaping EUV collapses: 228–504 Å
    falls by 80× (4.3e41 → 5.3e39 erg/s), and 504–912 Å halves.
  - The reason is that the CDS (c43, the densest cell) now sits between the
    hot source and the CSM. It absorbs the reverse-shock EUV/X-rays and
    re-emits them in the optical. T_e (kK, fwX16 → fwR18): c42 27 → 170,
    c44 39 → 20, c45 71 → 22, c46 164 → 34, c50 124 → 30. So the CSM that
    forms the flash lines is no longer photoionized.
  - The caveat is on the model, not on Chevalier & Fransson: the 1-D merged
    shock puts all of the reverse-shock power behind a CDS of one cell, with
    no clumping or mixing. In 1998S the flash lines show that the
    ionizing photons reached the CSM.
  - The forward-shock side (e2X_16/fwX16, e2Z_14/fwZ14) stays the analog.
- **Outer-CSM runaway (open, cause suspected).** With `in_tesolve` the
  outer CSM (c80–106, n_e ~ 3–4e3 cm⁻³ at c90–100) heats by the te_step
  limit, ×1.5 per iteration (RS chunks: 351 → 1185 → 3010 kK; extended-atom
  chunk exX_1: c90 790 → 1185 kK), and the root of the thermal balance sits
  at the bracket top te_tmax = 1e7 K: no root below it. The split of the
  balance at c90 (exX_1, erg/s/cm³, positive = net cooling): LTE-opacity
  term −1.5e-11, Compton −2.0e-12 (heating below T_C), NLTE
  photoionization, recombination and collisional terms ≤ 3e-16.
  - It is not free-free. Free-free with n_e from the structure and J from
    `output.nltex_jmc` gives heating 5e-22 and cooling 4e-17 at 1.2e6 K. The
    same J and n_e reproduce the code's Compton term to 3 % (−2.08e-12 vs
    −2.02e-12). The ff + Compton equilibrium is the Compton temperature,
    2.8e6 K at c90 and c100.
  - Suspect: the core shells (Verner & Yakovlev 1995) of the NLTE ions and
    top states enter the opacity as absorption only
    (`physical_opacity_nlte.f`, "fast photoelectrons"), so in the balance
    they heat at every T. A top state is the ion one stage above the last
    model ion, with its full core: Fe VII (20 e) with Fe I–VI, Mg V, Si V,
    S V, Ca V, Na III. In the hot outer CSM these tops hold almost all of
    those elements, with no recombination or collisional cooling of the
    real ions (Fe XVII–XX, Mg XI–XII, Si XIII–XIV at 1e6 K) to balance them.
    A diagnostic run (`SL_TESCAN` bands at c46, c80, c90, c100) is queued to
    confirm it. No change yet.
  - The lte_net term stays at −1.54e-11 (c90) from exX_1 to exX_3 while
    T_e rises ×7 (1.2e6 → 8.8e6 K). Absorption that does not change with
    T is what the core-shell suspect predicts.
  - **Do not cite fwEX3 (flash spectrum from exX_3) as an atom-set result.**
    Its outer CSM is at ~8.8e6 K from this runaway. Its EWs are N III 7.0,
    He II 4.3 and Hα −10 Å (X16: 12.8 / 6.1 / 14; SN 1998S: 8.9 / 7.8 / 39).
    The extended set is on hold until the runaway is fixed and fwEX3 is
    rerun on a clean outer CSM.
  - Test switch `in_nltex_topcore` (default off, byte-identical off) drops
    the top states' core shells from the opacity. Runs from exX_3 with it
    on are queued.
  - Confirmed by a scratch diagnostic (an `SL_LTESPLIT` split of the
    LTE-opacity term by element and kind, 2 iterations from exX_1, at the
    final T_e; erg/s/cm³, negative = heating). At c90 (1.78e6 K) lte_net
    −1.525e-11 is top-state core shells −1.568e-11 plus line opacity
    +4.3e-13. Model-ion core shells are −3.7e-15 and free-free +8e-17. Of
    the top-state term, Fe (Fe VII) is 74 %, then Si, S, Mg and Ca. c100
    is the same (−7.54e-12 of −7.33e-12, Fe 74 %). The top-state cores
    are also the largest heating term at c46 (−7.1e-4) and c80 (−5.2e-8),
    where line cooling (+7.5e-4, +6.8e-8) balances them. So the switch
    will move T_e in the dense shell and inner CSM too, not only in the
    runaway cells.
  - With `in_nltex_topcore` on (4 iterations from exX_3 in 2+2 chunks,
    `in_nltex_tecdest` off as in exX_3; "off" below is the exX_3 endpoint,
    not an off run of the same length) the runaway stops. The c90/c100
    root of the balance leaves the bracket top and sits at 3.1e6 K, near
    the Compton temperature (2.8e6 K); T_e falls 8.8e6 → 5.9e6 → 4.3e6 K
    at the te_step limit. It will still settle ~10× hotter than e2X_16
    (351 kK), with no cooling by the real high ions. The CDS (c42–44)
    moves ≤ 1.7 %. The inner CSM c45–50 falls 40–46 % (c46 192 → 104 kK,
    root 84 kK, below e2X_16's 164 kK): the low bias above. c60/c70 rise
    ~50 % (45 → 68, 39 → 59 kK), cause not checked. Not converged.
  - Flash spectrum of that state (fwTX5, optical FI recipe), EW Å (peak):
    N III 6.19 (1.29), He II 4.34 (1.30), blend 25.1, C III 0.15, He I
    −0.99, Hα −9.0 (1.24). This is the same as fwEX3 (6.96 / 4.29 / 24.5 /
    0.17 / −0.70 / −10.3), and the 5400–5600 Å continuum is the same
    (1.13e39 vs 1.14e39; X16 8.2e38). Halving the outer-CSM T_e and
    cooling the inner CSM by 40 % leave the extended-set flash lines
    unchanged. That does not clear the runaway, since the outer CSM is
    still > 1e6 K in both. But it makes the hot outer CSM an unlikely
    sole cause of the extended set's weak N III / He II and absorbed Hα
    against X16. A bracket only (see the flag row).
- **Extended atom set (C V–VI, N V–VII, O VI–VIII, Ne V–VIII): the
  flash-line change is physical in kind.** The change from X16 (N III 12.8 →
  7.0 Å, He II 6.1 → 4.3, Hα +14 → −10) is in the Monte Carlo spectrum too
  (exX_3 vs e2X_16, last two of four iterations), so it is not a
  formal-solution artefact. The 5400–5600 Å flux is ×1.42, and the MC Hα EW
  is −66 vs +5.5 Å. The total luminosity is equal (4.667e43 vs 4.662e43
  erg/s), but 2.8e42 erg/s moves from 912–3500 Å into the optical and IR.
  In 100 Å bins the gain is in broad humps at ~4000, ~5000, 5900–6100 and
  6800–6900 Å (×1.6–1.9), with Hα in the trough between the last two.
  - The humps are the Δn = 1 Rydberg ladders (n ≈ 6–10, collapsed
    l-levels, gf 50–450) of the new ions. They coincide across ions
    because λ ∝ 1/Z_eff²: C V + N V 6→7 at 4945 Å; O VII, Ne VII, Ne VIII
    and N VII near 6069–6085 Å. The atom files reproduce the measured
    O VI 3811/3834, N V 4604/4620, C V 2271 and O VI 5290 Å. Missing
    collision strengths follow the code's van Regemorter / omegaset rule,
    as for the standard ions, with no inflated default.
  - In X16 these stages were single-level top states, which hold the gas
    but cannot emit, and whose K-shell absorption entered the balance as
    absorption-only heating. The ext set gives them levels, so recombination
    cascades through the ladders. These are C V 0.96 and N V 0.65 in the
    dense inner ejecta (c1), O VII and N VI ≈ 1 in the reverse shock
    (c34–41), and O VIII, N VII and Ne VIII in the shocked CSM (c45–55).
    The absorption-only heating becomes photoionization with recombination
    cooling. So the ext set is the more complete physics. **The X16 / D16
    flash-line agreement with SN 1998S is conditional on the missing
    emission of these stages.**
  - The ladders are not truncated. Milne recombination from the files'
    cross sections at 190 kK: n_max is 29–30 (O VIII: 9), ≤ 0.3 % of the
    recombinations go into the top level, and 5–30 % go into n ≥ 7 (the
    optical ladders) depending on the ion.
  - The shocked zones are 20–60 % hotter with ext (c35–41: 176–197 vs
    141–164 kK; c46–54: 153–192 vs 100–164 kK). The extra heating is the
    new ions' NLTE photoionization heating (×3–9), not core shells (their
    tops are bare nuclei; their own core shells are ≤ 10 % of it, Ne only).
    The MC J is unchanged above 3 keV (the shock source), but ×1.3–8 at
    100–1000 eV in c46/c50 and ×150 at 100–200 eV in c36. The new ions'
    own soft emission photoionizes the neighbouring shocked cells: a
    radiative feedback whose strength is not yet tested. A thermal-balance
    scan at fixed J is queued. In c36, 200–3000 eV has no MC packets (both
    sets), so that band is unsampled there.
  - **Correction (emission measure):** the shocked zones cannot make the
    humps. With EM = Σ n_e² V in exX_3: ejecta c1–33 5.7e69 cm⁻³ (EM-weighted
    T 33 kK), reverse shock c34–41 1.0e65 (185 kK), CDS c42–44 5.1e66
    (23 kK), forward shock c45–55 4.2e64, CSM c56–106 2.8e64. The excess at
    5900–6100 Å over X16 is ~1.5e41 erg/s. Recombination cascades from the
    reverse shock give at most ~1e38 erg/s. In the dense ejecta, where the
    new stages sit (c1: C V 0.96, N V 0.65 at 41 kK), the n = 6–10 levels
    (~300 eV up) can be fed neither by collisions nor by recombination (no
    C VI / N VI there). So the Rydberg-ladder coincidence names the
    wavelengths but not the energy source. The likelier source is the UV
    removed at 912–3500 Å (−2.8e42 erg/s), absorbed in new resonance lines
    from ground states that were line-less tops in X16 (N V 1238/1242 is the
    prime candidate), thermalized in the dense ejecta and re-emitted in the
    optical. Not yet confirmed: a per-ion emission tally (`SL_EMION`) is
    needed. The statement above that the ext set is the more complete
    physics, and that the X16 agreement rests on missing emission, stands.
  - **Why the shocks run hotter with the ext set (balance scans):** at
    c36 (reverse shock), c46 and c50 (forward shock), `SL_TESCAN` scans
    from exX_3 and e2X_16 (each at its own J; n_e equal to 0.3 %) put the
    roots at 191 vs 157 kK, 190 vs 162 kK and 163 vs 125 kK. At c36, where
    the shock injection (2.8e-2 erg/s/cm³) balances the cooling and pi/rec
    are negligible, the ext set loses cooling rather than gaining heating:
    at 186 kK the LTE-opacity net cooling is 2.5e-2 vs 3.7e-2. In X16 the
    bbext lines of O and N (the stages above its model ions) carry
    ~1.2e-2 of it. In the ext set those elements sit in O VII / N VI
    (≥ 0.99), which barely cool at 190 kK, and only the Ne NLTE collisional
    cooling (2.2e-3) partly replaces them. In the forward shock the
    photoionization heating is ×6–10 higher with the ext set, and the NLTE
    collisional cooling is lower.
  - **200–1000 eV sampling is not limiting:** biasing the NLTE emission
    ×20 into 12–62 Å (`in_nltex_fbias`, 2 iterations from exX_3; the bias
    acts from iteration 2, so the populations, which respond at iteration 3,
    are unchanged by construction) leaves J at 200–1000 eV in the reverse
    shock c35–41 as empty as before (≤ 4e5 against 5e10 at 100–200 eV;
    552–1000 eV is zero in both). J at 54–200 eV moves by ≤ 20 % (MC noise
    level at c46/c50), and the MC luminosity moves by ≤ 4 % in every UV
    and optical band (the humps at 4000/5000/6000/6850 Å: +3.1, −1.3,
    +2.7, −4.1 %; L(3500–10000 Å) −0.1 %). The cells have no emitters at
    those energies to bias, so the empty band is physical, not a sampling
    deficit.

### 4.4 Benchmark against CMFGEN: IIn-like dense wind

CMFGEN models computed for this comparison (CMFGEN 2023 with the 21jun23
atomic data), all on one structure: R* = 10¹⁵ cm, L = 2.4×10⁴² erg/s,
Ṁ = 0.02 M☉/yr, v∞ = 250 km/s (β = 1), VTURB = 20 km/s. Electron
scattering is coherent in the comoving frame during CMFGEN's iterations
(`COH_ES`) and incoherent in its observer-frame spectrum (`cmf_flux`).
SuperLite runs on the same structure with T_e fixed to CMFGEN's, the same
model atoms (CMFGEN super-levels) and groups of 100 km/s at 3000–10 000 Å
(1000 km/s elsewhere). CMFGEN's observer spectra are in vacuum wavelengths
(c/ν) and SuperLite's lines at air wavelengths above 2000 Å: the CMFGEN
spectra are converted to air before profiles are compared (83 km/s at Hα;
the comparisons before this was done had CMFGEN's profiles 83 km/s to the
red, which moved part of its line core into its red wing).

Summary of the full-metal benchmark (details below). With the same atomic
data (`in_nltex_bbext = f`: no line-list lines beyond the model atoms) and
CMFGEN's own populations (`in_nltex_hold`), SuperLite's transport gives
CMFGEN's emergent spectrum within 5 % from 1500 Å to 2.5 µm and its J
within 4 % in the Lyman and He continua; its formal integral makes Hα, Hβ
and Pβ 6, 12 and 3 % stronger than `cmf_flux`. With its own populations,
like for like, Hα, Hβ and Pβ are 17, 30 and 5 % stronger, the Balmer
continuum 10–14 % brighter relative to the optical (b₂ 2–17 % low where
it forms), and H in the outer wind 2–4 times more ionized. Most of that
Balmer continuum is energy CMFGEN's model does not re-emit: at the fixed
T_e of its Sobolev model its gas absorbs 1.6×10⁴¹ erg/s (6.6 % of L) more
than it emits where the Balmer continuum forms, while SuperLite's Monte
Carlo re-emits what the gas absorbs; against CMFGEN's radiative-equilibrium
Sobolev model SuperLite's Balmer continuum agrees within 3 % (below).
Open: the Lyα transport in the slow line forest and the H ionization of
the outer wind (roadmap 9c).

Summary of the H/He benchmark. On CMFGEN's own populations SuperLite's
formal integral (12 scattering passes) gives `cmf_flux` within 1–4 % in
the continuum and Hα, Hβ, Pβ, He I 10830 within 2.5 %. With its own
populations (Sobolev lines in the iterations, as CMFGEN's Sobolev
option; Doppler profiles and 12 scattering passes in the formal
integral) Hα, Hβ and Pβ are 105.9, 22.6 and 55.0 Å against `ies`'
100.9, 21.1 and 55.2 (+5, +7, 0 %), with level dissolution 108.0, 23.0
and 54.2. Its T_e from the thermal balance stays within 0.5 % of
CMFGEN's radiative-equilibrium T_e in 64 of 69 cells and within 1.8 %
in all, the H recombination front included. Open: the incoherent
scattering of CMFGEN's iterations, which ionizes H just above the
photosphere (`in_nltex_esrates`, experimental, does part of it).

| CMFGEN model | lines | T_e | state |
|---|---|---|---|
| m002: H, He, C, N, O, Ca, Fe | comoving frame | held at its starting structure (≈ 5000 K beyond 2×10¹⁵ cm) | inner wind converged; beyond ≈ 2×10¹⁵ cm the H I ground state changes by factors of several per iteration |
| H/He | Sobolev | the same | outer wind oscillates by ≈ 10 %, ionized |
| H/He | Sobolev | radiative equilibrium (released after 25 iterations; ≈ 7400 K in the outer wind) | converged (< 10⁻⁴) |
| H/He | comoving frame | that T_e, fixed | converged |
| H/He | comoving frame, incoherent electron scattering in the iterations | that T_e, fixed | converged |
| m002 (`sn_iin_m002_re`, `_blk`, `_ies`) | Sobolev; comoving frame; comoving frame with incoherent electron scattering in the iterations | radiative equilibrium of the Sobolev model, then fixed | converged; the last: 4.8 % in the outer wind after 70 iterations |

* m002's 5000 K outer wind is CMFGEN's starting guess, never relaxed. At
  that temperature n = 2 is photoionized by the Balmer continuum ≈ 300
  times faster than it decays, so net recombination runs only through
  two-photon decay, Lyα escape and the escape of Lyman-continuum photons,
  with an effective recombination time (≈ 10 yr) longer than the flow
  time (≈ 8 yr): an ill-conditioned state that neither code holds well.
  The H/He models below are the reference.
* Sobolev against comoving-frame line transfer in CMFGEN's iterations,
  H/He at the same radiative-equilibrium temperature: populations within
  1–5 %, Hα EW 96.2 against 96.7 Å, Hβ 21.1 against 20.9 Å, Pβ 49
  against 51 Å. Incoherent electron scattering in CMFGEN's iterations:
  Hα 101, Hβ 21, Pβ 55 Å. The observer spectra of all three are
  comoving-frame transfer (`cmf_flux`) with the Doppler profiles of the
  lines, so they include the electron scattering of photons trapped in
  the resonance zones, which Sobolev point resonances lack (below).

The H/He wind at the radiative-equilibrium T_e (SuperLite: DDMC with
`in_trn_tauddmc` = 5 and local detailed balance from τ = 30, from the
same converged state; EW of the Monte Carlo spectrum of the last two
iterations, and of the formal integral):

| | H I fraction at 1.1 / 1.7 / 3.5 / 9.5×10¹⁵ cm | Hα | Hβ | Pβ (EW, Å) |
|---|---|---|---|---|
| CMFGEN (Sobolev) | 0.038 / 4.0×10⁻⁴ / 0.0047 / 0.095 | 96 | 21 | 49 |
| DDMC re-emitting with the continuum emissivity (before) | 0.12 / 5.6×10⁻⁴ / 0.0034 / 0.036 | 27 | 0.7 | 8 |
| DDMC through the macro-atom | 0.098 / 2.9×10⁻⁴ / 0.0024 / 0.031 | 101 (formal 137) | 21 (29) | 29 (38) |
| … and the continuum as the fallback incident intensity of the lines | 0.11 / 3.5×10⁻⁴ / 0.0029 / 0.038 | 82 (formal 81) | 16 (20) | 48 (43) |
| IMC everywhere (`in_puretran`), before the fallback | 1.6×10⁻⁴ / 5.4×10⁻⁵ / 2.2×10⁻⁴ / 0.0045 | 84 | 16 | 19 |

* Case A in the Monte Carlo Lyman continuum. Its estimate in a cool,
  thick wind is mostly zero, as the continuum carries a small share of the
  cells' emission, and the on-the-spot cycle turned into net
  recombination: m002's outer wind recombined (H I fraction 0.5–0.9 against
  CMFGEN's 0.01–0.2) in every transport mode. Local detailed balance
  (`in_nltex_ldb`) removes it.
* DDMC lost the recombination lines. The Lyman and He continua of the
  wind are DDMC groups in every cell, and DDMC re-emitted the energy
  absorbed there with the continuum emissivity of the cell, never through
  the macro-atom. In a thick Lyman continuum ≈ 60 % of the activations of
  the H continuum state recombine to the ground state, so most of the
  energy that photoionizes the wind circulates there; with the continuum
  emissivity it left as Balmer and Paschen continuum instead of cascading
  through the lines (case B). Every DDMC absorption now goes through the
  macro-atom or the thermal pool (roadmap 7): Hα rose from 27 to 101 Å,
  Hβ from 0.7 to 21 Å, with 4–5 times more DDMC steps (still a third of
  the IMC steps; the absorbing group in a lump is drawn by bisection).
* The lines' incident intensity. Hα has fewer than 30 resonance crossings
  per cell in the whole wind (≈ 9 photons per cell and iteration within
  25 km/s of it), so the rates and the macro-atom used the J of the line's
  1000 km/s group. In the outer wind that group carries 4–5 times more Hα
  photons than continuum, and those only redshift away from their line:
  the pumping by its own escaping photons raised n₃ (and S_Hα) 2–2.7
  times above CMFGEN's, and the formal integral with these populations
  gave Hα 137 Å against 101 Å of the Monte Carlo spectrum. The fallback
  is now the group J without the photons of its lines that have kept
  their frequency history (`nxt_tally_finish`), the continuum incident
  intensity of CMFGEN's Sobolev option. The Sobolev Hα emission of the
  populations dropped from 3.6 to 2.1×10⁴⁰ erg/s (CMFGEN 1.9×10⁴⁰), and
  the formal integral and the Monte Carlo spectrum now agree (Hα 81 and
  82 Å).
  Later restricted to the line's own photons (`nxt_jlown`): in a line
  forest the photons of the group's other lines redshift into the next
  lines. In the Fe II/Co II UV forest of the stratified Ibn twin (D22SCo
  shell, 1200–2600 Å) 80–99 % of the lines have fewer than 30 crossings,
  and the fallback without all of the group's line photons was 2.0–3.3
  times below the formal solution's incident intensity (`in_nltex_fij`
  extended to 3600 Å), while the resonance estimator of the well-sampled
  lines agreed with it (0.89–1.05 in the shell core). The share of lines
  on the fallback falls with the packet count, so the UV of the Ibn twin
  depended on it: from the same state, 2^18 packets took the Monte Carlo
  1500–2000 Å band from 1.37 to 1.10 of CMFGEN's in 3 iterations, 2^20
  to 1.36 in 4. With the line's own photons only, the fallback is within
  0.71–1.19 of the formal solution in every shell cell, and the Monte
  Carlo at 2^18 follows the run with the formal-solution J to 3600 Å
  within 4 % per band (1500–2000 Å: 1.60/1.74 against 1.57/1.68 in two
  iterations). In model A (rerun from the converged state with the new
  fallback, `runH6`) the populations move by 5 % or less and the formal
  solution's Hα keeps its shape: peak 1.48 of the continuum (CMFGEN at
  20 d 1.41, before the change 1.50), blue absorption minimum 0.92 at
  −2600 km/s (CMFGEN 0.94 at −2000 km/s), and 3500–10 000 Å 8.39×10⁴² erg/s
  (8.29×10⁴² before). A first formal solution of that state had lost the
  absorption and broadened the wings; that came from the trapped-photon
  electron scattering of commit 5e97d40, which the electron-scattering
  passes already contain (their rays resolve the line profiles, so J in
  a line approaches S and the passes scatter it). Counting it twice added
  25 L_bol of gross emission in the dense shell; it is again used only
  in the single-shot formal solution (5e7a19e).
* Remaining in the populations: the outer wind 1.6–2.5 times more
  ionized; He I 5876/10830 stronger. IMC everywhere with local
  detailed balance does not converge in this wind (8–17 % changes per
  iteration) and drifts to an over-ionized state, also with the balance
  extended to τ ≥ 1: there J_ext adds 13–25 % to the Lyman-continuum J
  of the outer wind, where He is neutral; its source is not yet
  identified. Use DDMC for the thick continua (roadmap 7).
* m002 with all elements (H, He, C, N, O, Ca, Fe; CMFGEN rerun to
  convergence with Sobolev lines and T_e in radiative equilibrium,
  `sn_iin_m002_re`, 6544 lines against SuperLite's 6663 from the same
  atoms and cut; SuperLite with T_e fixed to it): the emergent spectrum
  agrees within 2–14 % in every band from 1250 Å to 1 μm (912–1250 Å:
  1.67 times CMFGEN's, 0.8 % of L), the continuum of 3500–13 500 Å within
  0–5 %, and b₂, b₃ of H within 10–20 % inside 3×10¹⁵ cm. The formal
  integral with 12 passes of the scattering J: Hα 102.8 against 92.4 Å,
  Hβ 22.8 against 19.8, Pβ 52.3 against 47.4, He I 10830 −3.4 against
  −3.5, He I 6678 −1.7 against −1.4 Å; the electron-scattering wings
  within 0.45 Å per bin of 150–1300 km/s (Hα; Hβ 0.35, Pβ 0.2 Å), the
  continuum 1.5–3.4 % above CMFGEN's at 5000–13 300 Å, and the excess in
  the line cores (Hα +5.5 Å at −150…+300 km/s), where SuperLite's
  outer-wind n₃ is 1.1–1.5 times CMFGEN's Sobolev model's, as in the H/He
  wind, whose outer populations agree with CMFGEN's comoving-frame `ies`
  model instead. (With the Monte Carlo J the wings and Hβ, Pβ lie in its
  noise: Hα 89, Hβ 16, Pβ 59 Å.) Inside the wind, SuperLite's J
  at 912–1240 Å and in the Lyman continuum is 1.6–4 times CMFGEN's
  (CMFGEN's J at depth from its `EDDFACTOR` records) at 1.1–2×10¹⁵ cm,
  while longward of 1240 Å it agrees within 10–18 %. Fe II has
  photoionization edges from its excited levels at 900–1600 Å, so Fe II
  (and H I and O I, tied to it by charge exchange and the Lyman
  continuum) is 2–3 times less abundant there (b₁ 2–5 times lower). (The
  narrow absorptions of Fe II 4924, 5018, 5169 Å, smeared over the
  100 km/s groups of the Monte Carlo spectrum (EW 0.6–1.2 Å), are in the
  formal integral with Doppler profiles: EW 1.6–2.0 Å against 1.8–2.2 Å in
  CMFGEN's Sobolev model and 1.6–2.1 Å in its comoving-frame model,
  troughs to 0.11 of the continuum against 0.05; O I 7774 1.4 Å against
  1.8 and 3.0 Å.) The H/He wind shows no such
  excess (912–1230 Å within 25 %), so it is the metal lines. Neither DDMC
  (`in_trn_tauddmc` 5 → 30: no NLTE lines in DDMC groups, roadmap 7) nor
  incoherent scattering (coherent as CMFGEN's `COH_ES`) changes it.
  CMFGEN's Sobolev option leaves the lines out of its continuum J (no
  blanketing, and no line photons in the J of the photoionizations),
  whereas SuperLite's J holds both, so the reference itself was in
  question there. CMFGEN's comoving-frame model at the same T_e
  (`sn_iin_m002_blk`: `GLOBAL_LINE = BLANK`, converged) settles it the
  other way: the blanketing of its line forest takes the far-UV J further
  down. Against it SuperLite's J (`in_trn_tauddmc` 30) is 6–16 times
  higher at 912–1100 Å and 2.3–3.5 times at 1100–1200 Å at
  1.1–6×10¹⁵ cm; in the Lyman continuum 1.2–3.8 times inside 2×10¹⁵ cm
  and 15–34 times at 2.5–6×10¹⁵ cm; 1.1–1.7 times at 1230–3000 Å; within
  13 % at 3700–5000 Å. With the comoving-frame lines CMFGEN's b₁ of H
  rises over its Sobolev model's (×1.9, 6.7, 17 at 2, 2.5, 3.6×10¹⁵ cm;
  b₂–b₄ within 15 %), and H, O and, by charge exchange, Fe recombine in
  the outer wind: H I 3.7×10⁻³, 7.2×10⁻², 0.17 of H at 2, 3.5,
  6×10¹⁵ cm against SuperLite's 8.5×10⁻⁴, 3.1×10⁻³, 1.0×10⁻²; Fe II
  0.19, 0.83, 0.93 of Fe against 0.04, 0.15, 0.42. The Sobolev Monte
  Carlo misses most of the blanketing of this slow wind (250 km/s,
  coasting outside 2×10¹⁵ cm): along its whole path through the coasting
  wind a photon's comoving frequency drifts by v(1 − μ) at most (μ where
  it starts; not at all for radial photons), so it meets only the
  resonances just to its red, while CMFGEN's Doppler profiles let
  overlapping lines absorb and fluoresce the line photons in place.
  Static Doppler profiles of the metal lines in the slow cells
  (`in_nltex_dopmc` 2, `in_nltex_dopz` 3; six iterations from the
  Sobolev state, microturbulence 10–20 km/s) take SuperLite's J to
  1.0–2.9 times CMFGEN's at 912–1100 Å, 0.5–0.7 times at 1100–1500 Å and
  0.8–1.3 times at 1500–3000 Å, the Lyman continuum beyond 2.5×10¹⁵ cm to
  7–16 times, b₁ there up by 2.2 and Fe II to 0.28 and 0.58 of Fe at 3.5
  and 6×10¹⁵ cm. With CMFGEN's iteration microturbulence (VTURB 20 km/s
  everywhere: wider profiles, more overlap; eight more iterations) H I
  is 3.0×10⁻³, 1.1×10⁻², 5.2×10⁻², 0.19 of H at 2, 3.5, 6, 9.5×10¹⁵ cm
  against CMFGEN's 3.7×10⁻³, 7.2×10⁻², 0.17, 0.19 (Sobolev:
  8.5×10⁻⁴…4.1×10⁻²), Fe II 0.15, 0.39, 0.77, 0.95 against 0.19, 0.83,
  0.93, 0.95, b₁ 4.8, 14, 72, 836 at 2, 2.5, 3.6, 5.9×10¹⁵ cm against
  4.0, 59, 666, 3033; the J at 912–1100 Å is 0.4–1.0 times CMFGEN's,
  but 1100–1500 Å falls to 0.2–0.6 times and the Lyα band to 0.1–0.9.
  Against CMFGEN's comoving-frame spectrum (`cmf_flux`, VTURB 10–20 km/s;
  EW within ±2700 km/s against the continuum at 4000–6000 km/s) Hα is
  82.9 Å (10–20 km/s) and 71.8 Å (20 km/s, formal integral at 10–20 km/s)
  against 80.4 Å (Sobolev: 98.1; CMFGEN's Sobolev model 91.5), Hβ 13.6
  and 17.3 against 17.4, Pβ 51.0 and 53.2 against 45.7; the narrow Fe II
  absorptions 1.2–1.4 Å, O I 7774 1.9 Å (CMFGEN 3.0 Å). The iterations
  with static profiles still change the populations by 4.5–6 % per
  iteration after 14 (largest change per cell, median; 0.6 % with
  resonances). Four more, counting the window crossings instead of the
  short flights of the slow cells for the incident-intensity threshold
  (`cmf_m002re_dm7`), change them by 4.8, 4.6 and 3.5 % and carry the
  outer wind further towards CMFGEN (b₁ 6.1, 18, 90, 883; H I 3.8×10⁻³,
  1.4×10⁻², 5.4×10⁻², 0.24; Fe II 0.19, 0.44, 0.78, 0.96), while Hα
  falls to 63.3 Å (core 45 Å against 53, wings 7 and 11 Å against 10
  and 18; Hβ 18.1, Pβ 52.8 Å): b₃ of the inner wind stays at 0.75–0.8 of
  CMFGEN's (1.23 against 1.62 at 1.1×10¹⁵ cm, 4.9 against 6.1 at
  1.65×10¹⁵ cm). The hybrid is not converged and stays experimental.
  Its far-UV deficit is not a transport inconsistent with its
  populations: a formal solution of 1100–2000 Å with 12 electron-
  scattering passes on the populations of `cmf_m002re_dm7`
  (`cmf_m002re_dm7_fiuv`) gives the emergent luminosity there within 5 %
  of the Monte Carlo one and a J 5–20 % above the Monte Carlo J in every
  cell of the wind (the trapped photons of the static cores). It comes
  with the electron scattering. The hybrid's emergent luminosity at
  1100–2000, 2000–3000 and 5000–10 000 Å is 0.52, 0.70 and 1.27–1.29 of
  CMFGEN's (Sobolev transport: 1.10, 1.13, 1.01–1.03): energy moves
  from the UV to the optical continuum, whose excess lowers the EW of Hα.
  With coherent scattering in the comoving frame (`in_thm_thermal = f`,
  as CMFGEN's iterations, `COH_ES`; `cmf_m002re_dm8c`, four iterations
  from `cmf_m002re_dm7`) the same populations give 0.87, 0.87 and
  1.15–1.17 in the first iteration and 0.92, 0.91 and 1.13–1.14 after three
  more, with populations changing by 6 and 1.5 % in the last two
  iterations instead of 3.5–4.8 %; b₃ of the inner wind rises to 1.32
  (1.1×10¹⁵ cm). Scattering off thermal electrons (±550 km/s at 10⁴ K)
  moves the photons between
  the lines into the cores of the static metal-line profiles, where the
  macro-atom converts them; coherent scattering leaves them between the
  lines. The macro-atom of a static line escaped by the Doppler escape β
  alone, not by the electron scattering of its trapped photons, which
  takes part of them out of the core unconverted. With that escape and
  the photons scattered into the core in the rates of the static lines
  (`in_nltex_dopes`; `cmf_m002re_dm9`, four iterations from
  `cmf_m002re_dm7` with incoherent scattering) the bands are 0.98, 0.91
  and 1.11–1.13 of CMFGEN's (whose emergent luminosity is 6 % below its
  inner-boundary luminosity at the fixed T_e, so that SuperLite's bands
  lie 6 % high on average), b₃ of the inner wind is 1.32, and the formal
  integral at 10–20 km/s gives Hα 76.9 Å against 80.4 Å (core 53.3
  against 52.6 Å, wings 9.2 and 14.4 against 10.2 and 17.6 Å), Hβ 12.4
  against 17.4 Å and Pβ 43.7 against 45.7 Å, with the populations still
  changing by 4.6 % per iteration. Six more iterations
  (`cmf_m002re_dm11`; 3.8, 4.3, 3.5, 2.7, 2.1 % per iteration) give the
  bands 1.03, 0.96 and 1.07–1.09 of CMFGEN's (0.97, 0.90 and 1.00–1.02 of
  its shape) and b₃ = 1.39 in the inner wind. Like for like, with 12
  electron-scattering passes in the formal integral (`in_fi_nes`, as
  CMFGEN's 10 incoherent passes of `cmf_flux`), the hybrid gives Hα
  96.3 Å (core 60.4, wings 13.2 and 22.7 Å), Hβ 19.4, Pβ 52.9 Å, and the
  Sobolev transport 104.8, 20.4, 52.9 Å, against CMFGEN's 80.4, 17.4,
  45.7 Å (its Sobolev model: 91.5, 19.5, 48.1 Å). CMFGEN's comoving-frame
  model with incoherent scattering in its iterations as well
  (`sn_iin_m002_ies`: `COH_ES = F` from the converged model, 70 more
  iterations, the last change 4.8 % in the outer wind; `cmf_flux` as
  before) loses 3, 11 and 7 % of its luminosity at 1100–2000, 2000–3000
  and 3000–3650 Å (the optical within 0.6 %), and gives Hα 85.8, Hβ 17.0,
  Pβ 51.1 Å; its H I is 3 times higher at 2×10¹⁵ cm and 0.4–0.6 times at
  3.5–9.5×10¹⁵ cm (b₁ 13, 85, 365, 1007 at 2, 2.5, 3.6, 5.9×10¹⁵ cm),
  Fe II 0.43 and 0.74 of Fe at 2 and 3.5×10¹⁵ cm. So the scattering
  shifts CMFGEN's UV by a tenth, not by half as the hybrid without the
  trapped-photon escape did. Against this model, the physically complete
  one, the hybrid's lines are 12, 14 and 4 % stronger (Sobolev
  transport: 22, 20, 4 %), and its spectral shape (normalized to its 9 %
  higher total: CMFGEN's emergent luminosity is below its inner-boundary
  one at the fixed T_e) agrees within 4 % from 1100 Å to 2.5 µm except
  in 3000–3650 Å (15 % high). Static
  H and He lines as well (`in_nltex_dopz` 1, six more iterations,
  `cmf_m002re_dm10s`) change the populations by 1.6–2.5 % per iteration
  and do not bring the outer wind closer (b₁ 14, 61, 685 at 2.5, 3.6,
  5.9×10¹⁵ cm). The outer wind does not follow the
  scattering: H I is
  2.9×10⁻³, 9.5×10⁻³, 3.9×10⁻² at 2, 3.5, 6×10¹⁵ cm with coherent
  scattering (b₁ 4.5, 13, 61, 585). There CMFGEN's comoving-frame J
  between
  Fe III 1214.56 Å and Lyα is 4–13 times below the continuum next to it
  from 1.1×10¹⁵ cm outward (1.1–1.7×10⁻⁸ erg s⁻¹ cm⁻² Hz⁻¹ sr⁻¹ at
  1.65–3.6×10¹⁵ cm), while SuperLite's incident intensity of Lyα is
  2–7 times that (Sobolev transport: 7–19 times): Lyα pumps n = 2, and
  the Balmer continuum ionizes it, less in CMFGEN (b₂/b₁ = 0.12 at
  3.6×10¹⁵ cm against 2.0 in its Sobolev model and 1.0 in the hybrid).
  With Sobolev lines both codes agree there (H I 3.1×10⁻³ and 1.0×10⁻²
  against CMFGEN's 5.1×10⁻³ and 1.4×10⁻² at 3.5 and 6×10¹⁵ cm); the
  comoving-frame lines raise CMFGEN's H I fourteenfold, the hybrid's
  fourfold, and O follows H by charge exchange in both. Without the
  trapped-photon escape, static profiles of all lines, H and He
  included, gave nearly the same far-UV J but took Hβ to 8 Å and Pβ to
  30 Å (the H/He benchmark, below). With DDMC only from τ = 30 the iterations are 2.5 times faster (fewer
  DDMC–IMC swaps) with the same populations.
* What sets the H ionization of the outer full-metal wind (roadmap 9c).
  Two pieces were missing. (1) Rayleigh scattering by H I in the Lorentz
  wing of Lyα (CMFGEN's `INC_RAY`): 1732 σ_T per H I atom within
  ≈ 1500 km/s of Lyα, a scattering depth of 25–40 above the photosphere
  (electrons: 0.1–3.5). On CMFGEN's own populations (`rayE_hold`,
  `in_rayleigh = 'lyman'`) SuperLite's J at 1210–1220 Å goes from 7.0,
  5.0, 2.4 and 1.5 times CMFGEN's to 1.6, 1.2, 1.05 and 0.86 times at
  1.10, 1.13, 1.65 and 3.6×10¹⁵ cm. The dip of CMFGEN's J between Fe III
  1214.56 Å and Lyα was this scattering, not the Fe III line. With its own
  populations (`rayF_nb`, six iterations) b₁ rises from 1.45 to 2.0 at
  1.65×10¹⁵ cm (CMFGEN 2.7), and the outer wind does not move. In the H/He
  wind (`rayG_hhe`) b₁ is within 1.05–2.6 times `ies`'. Redistributing the
  scattered photons with the electrons as CMFGEN's incoherent scattering
  does (`'lymes'`) brings that to 5–33 % (`rayG2_hhe_es`), and changes the
  full-metal wind by ≈ 10 % (`rayF2_nb_es`).
  (2) Overlapping lines. The rates of the outer wind (`SL_RATEDUMP`,
  against CMFGEN's `HIPRRR`) feed SuperLite's ground state of H with Lyα
  and drain it by charge exchange with O II (6.5×10⁻⁸ s⁻¹ per H atom at
  3.4×10¹⁵ cm), whose O I is photoionized from excited levels.
  CMFGEN's own models disagree with each other there: with Sobolev lines
  (`re`) b₁ = 38 at 3.6×10¹⁵ cm, half of SuperLite's, and with comoving-
  frame lines 663 (`blk`) and 364 (`ies`). In the H/He wind the three
  agree within 15 %, so the effect comes with the metals. In CMFGEN's
  comoving-frame models the Lyman lines feed the ground state 2.5–6 times
  more per H atom than in its Sobolev model, with 10–17 times more H I:
  25–100 times the Sobolev escape. And O I 3d ³D° is 10–100 times more
  populated, relative to the O I ground level, than in SuperLite (5–15
  times more than in CMFGEN's Sobolev model). O I 1025.76 Å lies 11.7 km/s
  to the red of Lyβ, inside its Doppler core, and absorbs the trapped Lyβ
  photons: the Bowen fluorescence of O I 8446 and 11 287 Å, which CMFGEN's
  spectrum shows in emission (EW 0.3 and 1.4 Å; SuperLite without
  the overlap −0.9 and −0.9 Å). With χ(O I)/χ(Lyβ) ≈ 1.3×10⁻⁴, O I takes a trapped Lyβ
  photon long before it escapes (β ≈ 1–4×10⁻⁷), and n = 3 empties into
  the ground state, with SuperLite's n₃ ≈ 10⁻⁶ s⁻¹ per H atom, ten times
  its Lyα flow. Point resonances keep each line's trapped photons to
  itself; `in_nltex_overlap` (§2) shares the zone.
* The far-UV radiation field of the IIn wind (925–1200 Å). It pumps the
  higher Lyman lines (Lyβ–Lyζ are in net absorption in the outer wind of
  both codes, from the continuum on their blue side, 16–1000 times their
  source functions), so it enters the ground-state balance of H.
  SuperLite's Monte Carlo J there is 0.68–0.90 times that of CMFGEN's
  model with incoherent electron scattering (`ies`) at 925–1020 Å and
  0.63–1.0 times at 1030–1190 Å (H/He wind; 0.55–0.86 times `blk`'s,
  whose coherent scattering keeps the far-UV photons out of the Lyman
  lines: with thermal electrons they random-walk in frequency and land in
  the lines). The innermost cell has J/B(T) = 0.7 at 950–1300 Å against
  CMFGEN's 1.02–1.07. Ruled out, each with one iteration on the same
  populations (`bcG_*`): the spectrum of the injected luminosity
  (`in_srcdiff`, the diffusion flux: ≤ 4 % in any cell), a thermalizing
  inner boundary (`in_innerbc = 'thrm'`: 2–10 %), and the lumping of the
  thick DDMC groups (`in_taulump` = 10³⁰: no change). The CMFGEN
  `EDDFACTOR` J of the full-metal `ies` is not consistent with its own
  populations to a few 10⁻³: every Lyman line and the Lyman continuum
  have the same J/S − 1 at a given radius (+0.003 to +0.008 at
  1.4–2.1×10¹⁵ cm), which a thick line cannot have. `blk` is consistent
  to ≤ 2×10⁻⁴: Lyα–Lyδ within 10⁻⁴ of S, the Lyman continuum +1×10⁻⁴
  at its edge. (An earlier figure of +0.012 to +0.017 came from an
  analysis script that applied the reduced-mass correction twice.)
  CMFGEN's own rates (`HIPRRR`) have P₁ = R₁ in the H/He wind (in both
  models), as SuperLite's local detailed balance. In the full-metal wind
  P₁ − R₁ = 1–2×10⁻⁶ s⁻¹ per H particle (both models): the metal lines
  inside the Lyman continuum (next item).
* The incident intensity of the Lyman lines and the ground state of H.
  With the β-weighted estimators (`in_nltex_jbbeta`, `rayGk_hhe`) b₁ of
  the H/He wind is 2.1 times `sob`'s at 1.6×10¹⁵ cm and 1.6–2.1 times
  beyond. Before the weighting (`rayGh_hhe`) it was 1.5 and 0.67–0.98
  times.
  The same binary without the weighting (`rayGq_hhe`, six iterations from
  `rayG_hhe`), b₁ at 2.5, 3.6, 5.9, 9.5 and 15×10¹⁵ cm:

  | | 2.5 | 3.6 | 5.9 | 9.5 | 15 |
  |---|---|---|---|---|---|
  | `rayGq_hhe` (no weighting) | 4.42 | 42.5 | 524 | 3540 | 4380 |
  | `rayGk_hhe` (weighting) | 9.05 | 68.2 | 905 | 10 600 | 13 600 |
  | CMFGEN `sob` | 3.40 | 48.5 | 560 | 5150 | 7090 |
  | CMFGEN `blk` | 3.53 | 49.2 | 489 | 2620 | 2930 |
  | CMFGEN `ies` | 3.78 | 38.8 | 308 | 1600 | 1770 |

  | `rayGkl_hhe` (no weighting, `in_rayleigh = 'lymes'`) | 3.84 | 38.0 | 403 | 3420 | 4400 |

  So the weighting is off by default (`in_nltex_jbbeta`). Redistributing
  the Rayleigh-scattered Lyα-wing photons with the thermal electrons as
  `ies` does (`'lymes'`, six iterations from `rayG_hhe`) brings b₁ to
  `ies`' within 2 % at 2.5–3.6×10¹⁵ cm and to 1.3, 2.1 and 2.5 times it at
  5.9, 9.5 and 15×10¹⁵ cm (without it 1.2–2.8 times). `'lymes'` copies
  CMFGEN's approximation (Rayleigh scattering is coherent in the atom's
  frame), so it stays an option for like-for-like comparisons with
  CMFGEN's incoherent-scattering models. The single-cell harness (`Tools/cell_jtest.f90`, J sampled 100
  km/s to the blue of each line) takes the rates out of the question: the
  difference is in the incident intensities of the H lines, and which line
  matters depends on CMFGEN's electron scattering. x(H I) of cell 47
  (1.9×10¹⁵ cm):

  | J in the harness | x(H I), cell 47 |
  |---|---|
  | SuperLite's own | 1.33×10⁻³ |
  | `sob` J, H lines / below 980 Å only | 3.9×10⁻⁴ / 4.5×10⁻⁴ |
  | `blk` J (coherent e.s.), H lines | 4.3×10⁻⁴ |
  | `ies` J (incoherent e.s.), H lines / Lyα and up / Lyβ and up / below 980 Å | 6.3×10⁻⁴ / 6.8×10⁻⁴ / 1.35×10⁻³ / 1.7×10⁻³ |
  | CMFGEN's own result: `sob`, `blk`, `ies` | 5.7, 5.9, 8.1 ×10⁻⁴ |

  With coherent scattering the continuum just blueward of the higher
  Lyman lines stays at its level (8×10⁻⁸ erg s⁻¹ cm⁻² Hz⁻¹ sr⁻¹), where
  SuperLite's estimator gets 3.8×10⁻⁸ at Lyγ (unweighted; 2.6×10⁻⁸
  weighted). With thermal electrons, which SuperLite has, the higher
  Lyman lines see less than SuperLite's estimators give. What is missing
  then is Lyα: `ies` has J ≈ 2×10⁻⁷ at 100–5000 km/s on either side of
  it, 0.73 of its source function, and no trough. `sob`, `blk` and
  SuperLite have a trough over that range (1–7×10⁻⁸). SuperLite's Lyα is
  fed at 0.15 S (0.23 with `in_nltex_esrates`, `rayGel_hhe`), so its net
  decay into the ground state is 3 times `ies`'s. The trough comes from
  the Rayleigh wing of Lyα (scattering depth 25–40 above the photosphere,
  item above). It forms between 1.08 and 1.11×10¹⁵ cm: inside that,
  SuperLite's J near Lyα is 0.7–1.1 times `ies`'s; at 1.1–1.3×10¹⁵ cm,
  0.1–0.25 times at 1000–3000 km/s from the line. `ies` has no trough
  because CMFGEN's incoherent scattering redistributes its whole scattering
  opacity with the thermal electrons, Rayleigh included (`comp_j_blank`:
  the source of the e.s. term is ESEC_EXT × RJ_ES with ESEC_EXT built from
  CHI_SCAT = ESEC + CHI_RAY). Scattering by an H atom is coherent to its
  thermal speed (10 km/s), and the coherent models (`blk`, `sob`) have the
  trough as SuperLite has. `'lymes'` reproduces CMFGEN's treatment for the
  like-for-like comparison: before the β weighting it brought b₁ to 5–33 %
  of `ies`'s (`rayG2_hhe_es`); with it, `rayGkl_hhe`. The trapped-photon
  scattering (Hummer & Rybicki's P(r), r = κ_es/κ₀ = 1.3×10⁻⁸ in cell 47)
  sends 40 % of the escaping Lyα photons out of the core, but in the
  Monte Carlo it acts only with `in_nltex_esrates` (`nx_linees`).
* The H ionization of the inner full-metal wind (1.2–2.5×10¹⁵ cm),
  where SuperLite's x(H I) was 3–16 times CMFGEN's (`blk`) after the
  overlap runs (`rayFo1b`, `rayFo1c`). `Tools/cell_jtest.f90` solves
  SuperLite's statistical equilibrium of those cells in CMFGEN's
  radiation field (`Tools/cmfgen_j_cells.py`: CMFGEN's comoving J
  averaged over the groups, the incident intensity of each Sobolev line
  CMFGEN's J five Doppler widths to its blue, every group with Lyman-
  continuum opacity in detailed balance with the current populations).
  It gives x(H I) 6–9 times CMFGEN's at 1.2–1.9×10¹⁵ cm (own J: 7–14
  times), with n = 2–30 within 4 % of CMFGEN's: only the ground state is
  off. (The first version of the tool fed CMFGEN's J to the group that
  straddles the Lyman edge, 911.44–911.84 Å. That J, CMFGEN's S_LyC,
  pinned n₁ to CMFGEN's and gave a false agreement within 1.2–2.0 times.)
  The ground state of thick Lyman lines and continuum is set by small net
  flows. In SuperLite (cell at 1.58×10¹⁵ cm) Lyβ photons absorbed by
  O I 1025.76 (Bowen) feed it, 5×10⁻⁷ s⁻¹ per H particle. Charge
  exchange O⁺ + H → O + H⁺ after O I photoionization drains it at the
  same rate. With both switched off x(H I) stays ~10 times too high.
  CMFGEN drains it by a net photoionization in the Lyman continuum:
  740 cm⁻³ s⁻¹ at 1.65×10¹⁵ cm, 0.75 % of the gross rate (`HIPRRR`; its
  O I and charge exchange are in balance, `OIPRRR`). In CMFGEN's J the
  net comes from J/S_LyC = 1.1–1.6 at the Fe III 3d⁶ ⁵D–3d⁵4p lines
  (808–866 Å), C II 858 and O II 832, while the continuum between them
  is within 10⁻⁴ of S_LyC. These are line photons emitted inside the
  Lyman continuum, which H I absorbs. SuperLite's lines there emit about
  as much (Fe III 325, C II 330, O II 51 cm⁻³ s⁻¹). With DDMC, however,
  the rates of the thick Lyman continuum took J = S of the continuum
  alone and never saw these photons (net 38 cm⁻³ s⁻¹). The source
  function of the groups in local detailed balance now holds the lines'
  net emission (§2, `in_nltex_ldb`). The neutral inner wind also makes
  O I 8–13 times CMFGEN's through charge exchange. Its 2p⁴ ¹D level
  (bound-free edge 1064 Å, with routes A and B of CMFGEN's data as
  CMFGEN takes them) then blankets 912–1064 Å: κ = 1–5×10⁻¹⁵ cm⁻¹ in the
  wind, 3–40 times the electron scattering. There SuperLite's Monte
  Carlo J is zero, starved of packets: in CMFGEN's model the band holds
  ~10⁻⁴ of the J at 1300–1500 Å. A one-iteration test from the same
  state without the static metal profiles raises the 1030–1190 Å J from
  0.63–0.67 to 0.98–1.17 times CMFGEN's; level dissolution adds little at
  912–930 Å.
* Against `ies` (thermal-electron scattering, as SuperLite's) rather than
  `blk`, the H ground state of the full-metal wind agrees within 20 %
  at 1.58–2.42×10¹⁵ cm (`rayFs2`, adaptive damping, continuum
  destruction); the discrepancy is the layer just above the photosphere,
  1.1–1.4×10¹⁵ cm (b₁ 1.35 and 1.04 at 1.17 and 1.30×10¹⁵ cm against
  0.41 and 0.30), and 2.4 times at 3.6×10¹⁵ cm. Three continuations of
  `rayFs2` (six iterations each) leave the layer where it was: without the
  O I 1025.76–Lyβ overlap (`in_nltex_overlap = 0`: 1.25, 0.93; the outer
  wind falls to 35 and 471 at 2.42 and 3.6×10¹⁵ cm against `ies`' 65 and
  373), local detailed balance only for groups with τ ≥ 1000
  (`in_nltex_ldb = 1000`: 1.20, 0.90) and the Rayleigh photons of the
  Lyman lines redistributed by the thermal electrons as in `ies`
  (`in_rayleigh = 'lymes'`: 1.32, 1.06). T_e and n_e there are CMFGEN's
  (the structure is fixed). In cell 41 (1.17×10¹⁵ cm) the Lyman-continuum
  J is 0.13 times `blk`'s, which the thick continuum ties to b₁ (J = S ∝
  1/b₁); the net photoionization of the ground state is 1700 cm⁻³ s⁻¹
  against CMFGEN's 2300 (`HIPRRR`, 1.19×10¹⁵ cm), 0.5 % of the gross rate
  in both. C, O and Fe ionization in the layer agree with CMFGEN's: the
  second number of each depth record of CMFGEN's `XzVOUT` files is the
  population of the ground *level* of the next ion (C II ²P°₁/₂ is 1/3 of
  C II, Fe III ⁵D₄ 1/2.6), not of the whole ion.
  The layer has two solutions of SuperLite's equations. Started from
  CMFGEN's `ies` populations and Monte Carlo J (`cmf_m002re_hold`), with
  the physics of `rayFs2` and the populations free (`rel_cmf`, `rel_cmf2`:
  eleven iterations), it stays at CMFGEN's ionization: b₁ 0.134, 0.076,
  0.49, 0.43 at 1.07, 1.10, 1.17, 1.30×10¹⁵ cm against `ies`' 0.126,
  0.072, 0.41, 0.30 (x(H I) 6.3–6.8×10⁻⁴ at 1.17×10¹⁵ cm in every
  iteration, `rayFs2` 1.8×10⁻³). The iteration from SuperLite's own start
  ends on the neutral branch. Further out the wind drifts away from
  CMFGEN's state in both runs (b₁ 25, 159, 2040 at 2.0, 2.42, 3.6×10¹⁵ cm
  after eleven iterations, still rising; `ies` 16, 65, 373): without the
  O I–Lyβ overlap `rayFs2` gives 9.7, 35, 471 there. From CMFGEN's state
  without the overlap (`rel_cmf_ovl0`, five iterations) every radius is
  within 7–30 % of `ies`: b₁ 0.135, 0.073, 0.50, 0.39, 1.56, 14, 65, 460
  at 1.07–3.6×10¹⁵ cm (`ies` 0.126, 0.072, 0.41, 0.30, 1.73, 16, 65, 373).
  The overlap's bookkeeping is consistent: at 2.42×10¹⁵ cm (cell 50 of
  `rel_cmf2`, `cell_jtest` with the flows into O I 3d ³D°) the net
  pumping of 3d ³D° from the ground (6.2×10⁻⁴ s⁻¹ per O particle) leaves
  by 11287 Å to 3p ³P (6.3×10⁻⁴), which is the net Lyβ decay of H
  (5.2×10⁻⁷ per H particle, O/H = 8.5×10⁻⁴). There H's ground state gains
  5.2×10⁻⁷ by Lyβ and loses 3.4×10⁻⁷ by charge exchange with O⁺, 0.9×10⁻⁷
  by Lyman-continuum photoionization and 0.9×10⁻⁷ through n = 2. CMFGEN
  pumps O I as hard (3d ³D°/ground 2–3 times SuperLite's, ¹D/³P within
  20 % of SuperLite's at 1.2–3.6×10¹⁵ cm), so its Bowen loss is not
  smaller: what keeps its H ionized is on the drain side. SuperLite's J
  there is 0.25 of `blk`'s in the Lyman continuum, 0 at 912–1000 Å (no
  packets), 0.3–0.5 at 1000–1240 Å and 0.8–1.1 longward of 1440 Å.
  Which part of J matters (`cell_jtest`, cell 50 of `rel_cmf2`, H solved
  with SuperLite's rates and other elements, J replaced by `blk`'s in one
  band): x(H I) 0.051 with SuperLite's J, 0.032 with all of `blk`'s, 0.044
  with its Lyman continuum only, 0.030 with its continuum below 1250 Å
  and 0.041 with its lines below 1250 Å. The groups at 912–1250 Å,
  which ionize O I 2p⁴ ¹D and C I and so feed the charge exchange that
  drains H's ground state, carry most of it. Their J is zero there
  because no packet crosses them: beyond 1.3×10¹⁵ cm 30–47 of the 47
  groups at 912–1064 Å are empty in an iteration. `in_nltex_jfill`
  (§5) gives such groups J from their neighbours. Interpolated in log J
  between the nearest nonzero groups (`rel_jfill`, six iterations from
  `rel_cmf2`) it overestimates the band 3–11 times at 1.6–2.6×10¹⁵ cm,
  since the nonzero groups hold one or two packets each, yet cell 50 then
  gives the same x(H I) with SuperLite's J as with `blk`'s (0.031 and
  0.030) and b₁ falls to 21 and 92 at 2.0 and 2.42×10¹⁵ cm (from 25 and
  159). Beyond 3×10¹⁵ cm the whole band is empty and b₁ stays at 1830
  (`ies` 373) at 3.6×10¹⁵ cm. Smoothing every group of a sparse window
  (`rel_jbox10`, `rel_jbox30`) broke the line incident intensities,
  which subtract each line's own share from the group J: the wind went
  neutral (b₁ 3.4 at 1.07×10¹⁵ cm) or over-ionized within six iterations.
  The fill now gives only the empty groups the window mean (zeros
  included). With 10 groups (`rel_jz10`) b₁ is 22, 104, 1340 at 2.0,
  2.42, 3.6×10¹⁵ cm; with 30 (`rel_jz30`) 18, 67, 360 and 760 at
  6×10¹⁵ cm (`ies` 16, 65, 373, 1020) with the inner wind unchanged. But
  the 30-group window carries the J of 1064–1200 Å, a thousand times the
  band's, into it: J at 1000–1064 Å is 15–38 times `ies`'s beyond
  3×10¹⁵ cm. The agreement depends on the window, so the fill is a
  diagnostic, not the remedy. `in_nltex_fbias` (§5) samples the band
  instead. Biased in every cell (`rel_fb100`) it lost the luminosity
  (2×10⁴¹ of 2.4×10⁴² erg s⁻¹ emerged after one iteration): a packet of
  the dense wind meets thousands of macro-atom events, and the product of
  its weights is carried by exponentially rare packets. Biased only in
  the cells where a quarter of the band had no flight (`rel_fb100b`, 100,
  q ≤ 0.1) the energy is kept to 10⁻³, the empty groups at 1.4–2.6×10¹⁵ cm
  fall from 18–45 to 2–28 of 47, but beyond 3×10¹⁵ cm the band stays
  empty and b₁ is that of `rel_cmf2` (29, 180, 2120 at 2.0, 2.42,
  3.6×10¹⁵ cm). The outer band is empty for a physical reason: its red
  edge, 1064 Å, is the edge of O I 2p⁴ ¹D (11.65 eV), so O I absorbs
  the whole band, and its J at 1000–1064 Å falls from 1.07 of `ies`'s at
  1.6×10¹⁵ cm to 0.08 at 3.4×10¹⁵ cm. O I follows H I through the
  charge exchange (SuperLite's O I fraction 0.06, 0.14, 0.20 at 2.4, 2.9,
  3.4×10¹⁵ cm against CMFGEN's 0.024, 0.038, 0.049), so a neutral wind
  shields the band that would ionize it: the same loop as the inner
  layer's two branches. The outer wind is the neutral branch of that
  loop, reached from CMFGEN's state through the Bowen drain; what keeps
  CMFGEN on the ionized one is still open. The transport is not it: on
  CMFGEN's populations held (`cmf_m002re_hold`) SuperLite's J at
  1000–1064 Å is 1.2–1.9 times `ies`'s out to 3.4×10¹⁵ cm (empty only
  beyond 4×10¹⁵ cm, where `ies`'s is 10⁻³ of the neighbouring bands'), so
  the band goes dark in the free runs because SuperLite's own O I is
  3–4 times CMFGEN's. The rates themselves agree: started from `ies`'s
  populations (`cell_jtest` on `ies_ovl`: `ies`'s state, the J of
  `cmf_m002re_hold`, the overlap on, `SL_MAXIT=3000` so that every solve
  converges) SuperLite's statistical equilibrium keeps x(H I) within 1 %
  of `ies`'s at 1.7, 2.4, 3.1, 3.7 and 4.4×10¹⁵ cm. There the ground
  state's budget is that of CMFGEN's HIPRRR: the Bowen inflow (Lyβ,
  5.5×10⁻⁷ s⁻¹ per H) leaves by net Lyman-continuum photoionization
  (3.4×10⁻⁷, a few 10⁻³ of the gross rates) and charge exchange (1.2×10⁻⁷);
  CMFGEN's net photoionization of the ground state is also about three
  times its net charge exchange. What holds the outer wind ionized is that
  small excess of J over S in a Lyman continuum thick across each cell
  (τ ~ 10³–10⁴). With the Lyman continuum in local detailed balance
  (J = S, Λ* = 1: any `cell_jtest` mode with the external J, even with no
  external J below 1250 Å) the same cells go to x(H I) 0.043–0.13, two to
  three times `ies`'s. In the free runs those groups are in local
  detailed balance (`in_nltex_ldb = 30`, DDMC), J = S with no radiation
  from elsewhere (J_ext = 0 in `output.nltex_ldb`), while on CMFGEN's
  populations the Monte Carlo J there is 1.07–1.42 S at 1.6–4.4×10¹⁵ cm.
  Restricting local detailed balance to τ ≥ 10⁶ (`rel_ldb6`, six
  iterations from `rel_cmf2`) does not keep it: the Monte Carlo J there
  falls to 0.14–0.23 of `ies`'s and b₁ is 150 and 2570 at 2.42 and
  3.6×10¹⁵ cm (the 1.3×10¹⁵ cm layer comes closest yet, 0.344 against
  0.303). On `ies`'s populations held with every option of the free runs
  (`hold_full`: overlap, Lyman Rayleigh scattering, continuum
  destruction) SuperLite's J is within 2–10 % of `ies`'s at 1200–1500 Å
  and 504–912 Å, and `cell_jtest` keeps `ies`'s state with it (x(H I)
  0.0226, 0.0392, 0.0487, 0.0567 against 0.0225, 0.0390, 0.0483, 0.0561
  at 2.4–4.4×10¹⁵ cm): CMFGEN's outer wind is a fixed point of
  SuperLite's own physics. Switching on only the Λ* of the groups in
  local detailed balance, with the same J (mode `fuv 912`), moves the
  cells to 0.030, 0.060, 0.085, 0.110. In a Lyman continuum thick
  across the cell the ground state's own cycle drops out and what is left
  is the absorption of the other species' recombination photons there
  (O⁺ → O I ground at 910 Å, inside H's continuum, a 10⁻³ share of the
  recombinations, comparable with the net term of a few 10⁻³), which the
  ALI holds at the J of the last transport while it lets H's own part
  follow the populations. The coupling of O and H through those photons
  and the charge exchange is then solved with one side frozen. Solving it
  with both sides free (`in_nltex_ldbse`: the groups with Λ* = 1 take
  J = (κ₀J₀ + δη)/(κ₀ + δκ) from the bound-free emission and opacity of the
  current populations of all elements in every iteration of the
  statistical equilibrium) does not keep the state either: x(H I) 0.0036,
  0.038, 0.070, 0.102, 0.139 at 1.7–4.4×10¹⁵ cm (`ies` 0.0052, 0.0225,
  0.039, 0.048, 0.056), after 2000–3000 iterations. The innermost cell
  moves to the ionized side, the others to the neutral: with J frozen the
  rates reproduce `ies`'s state to 0.5–0.8 % at every radius, and with
  the thick Lyman continuum's J following the populations that mismatch
  is amplified about a hundred times, toward whichever side it has. The
  outer wind of this model sits next to the fork between the two
  branches (a loop gain close to 1): its H ionization is set by a few
  10⁻³ of the gross rates and changes by factors of 2–5 for differences of
  a few 10⁻³ in them, below the agreement of two codes' atomic data and
  discretizations. It is not a quantity on which to benchmark the
  physics; the agreement of the rates at fixed J (0.5 %) is. The layer at
  1.1–1.4×10¹⁵ cm is the same kind of fork (its two branches above); the
  wind inside 1.1×10¹⁵ cm, where the continuum and most of the lines
  form, is not near one and agrees with `ies` to 1–10 % in b₁.
  `in_nltex_ldbse` stays off: it changes the answer only through the
  conditioning and multiplies the iterations of the solve.
* The Balmer jump of the full-metal wind. Against the optical continuum
  (4000–8300 Å), SuperLite's Balmer continuum (3000–3646 Å) is 11–16 %
  too bright with Sobolev lines (against CMFGEN's Sobolev model) and
  14–20 % with the hybrid (against `ies`), and 3650–4000 Å is 4–6 % too
  faint: L(3300–3646)/L(3650–4000) is 1.35 against 1.14 and 1.29 against
  1.03. In formal integrals of 2400–4600 Å (`fi_bj_coh`, `fi_bj_dm11`)
  SuperLite's Sobolev flux falls across the edge (5.8 → 4.6×10³⁸
  erg s⁻¹ Å⁻¹) where CMFGEN's rises (5.2 → 5.5). The excess is the H
  Balmer continuum itself: the ratio of the two codes' J steps at 3646 Å
  (hybrid, 1.07–1.6×10¹⁵ cm: 1.24–1.28 blueward, 0.97–1.00 redward). In
  the layers where it forms (1.03–1.13×10¹⁵ cm, τ_es 8 → 1) SuperLite's
  photoionization rate per n = 2 atom is 6–28 % above CMFGEN's and b₂
  5–24 % below (Sobolev: 2–14 % and 1–11 %), their product within 4 %
  inside 1.11×10¹⁵ cm: in both codes the Balmer continuum ionizes n = 2,
  and the brighter continuum and the smaller b₂ (S ∝ 1/b₂) hold each
  other up. In the H/He wind it is 8–13 % above `ies` (b₂ 3–5 % below
  where it forms, 1.03–1.07×10¹⁵ cm). On CMFGEN's own populations (below)
  SuperLite's Balmer continuum in the full-metal wind agrees with CMFGEN's
  within 4 %, and its J of the Balmer continuum in the wind is 15–21 %
  above CMFGEN's with the line-list lines of the NLTE ions beyond the
  model atoms (SuperLite's default, not in CMFGEN's model), 0–7 % without
  them. Most of the excess is the energy balance of CMFGEN's comparison
  models (next item). Ruled out: the inner boundary
  (SuperLite: a reflecting surface, the injected luminosity with a Planck
  spectrum; CMFGEN: the diffusion approximation): a thermalizing boundary
  at CMFGEN's core temperature (`in_innerbc = 'thrm'`, 17 027 K;
  `cmf_m002re_dm13t`, two iterations) changes J in the two innermost
  cells only and the spectrum not at all. T_e from SuperLite's thermal
  balance with the hybrid's J (`cmf_m002re_dm13e`) is within +0.6 % of
  CMFGEN's from the base to the photosphere (one cell +1.9 %) and 0.5–5 %
  below it beyond 2.5×10¹⁵ cm: SuperLite's radiation field balances the
  gas at CMFGEN's T_e, CMFGEN's own does not (next item). The deficit at
  3650–4000 Å is in the H/He wind as well (3 % in the Monte Carlo
  spectrum): level dissolution (`in_nltex_dis`, as CMFGEN's `DO_DIS`)
  makes up 0.4 % of it; CMFGEN also gives the H and He lines Stark
  profiles in its observer's spectrum (`LIST_VGT`), which merge the high
  Balmer lines near the edge (roadmap 9b). Deep inside (τ_es = 10–30)
  SuperLite's radiation field is not thermalized at CMFGEN's T_e: J is
  0.89–0.98 of B(T_e) (bolometric), 0.70 at 912–2000 Å, 1.07–1.14 at
  5000–8300 Å, and b₁ of H 1.3 (the Lyman continuum in local detailed
  balance holds S = B/b₁), where CMFGEN has J = B(T) within 1 % in every
  band and b₁ = 1.00: its diffusion boundary sets J = B(T) at the core,
  while SuperLite carries the luminosity with its own opacities (J/H at
  τ_es = 15–30 is 4–9 % below that of CMFGEN's Sobolev model). These
  layers lie below the photosphere of every band. On CMFGEN's LTE
  populations there (below) J at 1500 Å stays 0.7–0.8 of B, with dips to
  0.3–0.6 in the strongest line regions of 1700–2300 Å: a group's Monte
  Carlo J holds the photons between the lines and those drifting into
  the thick line cores, not the photons trapped in them, which the
  macro-atom's escape probability carries.
* The energy balance of the comparison models (CMFGEN's `GENCOOL`, net
  cooling integrated over the volume). CMFGEN's radiative-equilibrium
  Sobolev models are balanced (H/He `sob` 1.4×10⁴⁰ erg/s, m002 `re`
  2×10³⁹: < 0.6 % of L). Its comoving-frame models keep their T_e, and at
  that T_e their gas absorbs more than it emits inside 1.12×10¹⁵ cm, where
  the Balmer continuum forms, by up to 60 % of the local rates: H/He `blk`
  1.8×10⁴⁰ erg/s (0.7 % of L), `ies` 1.9×10⁴¹ (8 %), m002 `blk` 1.4×10⁴¹,
  `ies` 1.6×10⁴¹ (6.6 %); the emergent luminosity of `ies` is 3.3 % (H/He)
  and 4.3 % (m002) below that of the Sobolev model. SuperLite's Monte Carlo
  re-emits what the gas absorbs (k-packets and macro-atoms at the fixed
  T_e), so it emits this energy, much of it in the Balmer continuum: on
  `ies`' own populations (H/He, `cmf_hhe_holdies`, three iterations) its
  Balmer continuum is 5 % above `ies` relative to 4000–6500 Å, and its J
  at 3000–3646 Å 4–9 % above CMFGEN's at 1.04–1.10×10¹⁵ cm, while the
  formal integral of those populations (12 scattering passes,
  `fi_holdies_q12`), which emits with their emissivities as `cmf_flux`
  does, gives CMFGEN's spectrum: 3500–3700 Å within 1 %, 3700–13 000 Å
  0–4 % above (−2.5 to +1.4 % relative to 4000–6500 Å), Hα, Hβ, Pβ 103.3,
  21.6, 56.0 Å against 100.9, 21.1, 55.2, He I 10830 −3.7 Å against −3.7
  (H/He; the full-metal wind alike, below). CMFGEN's own
  comoving-frame models are fainter there than its Sobolev model by about
  their imbalance (3000–3646 Å: `blk` 0.98, `ies` 0.92 of `sob`; the
  optical within 1 %). Against the balanced models SuperLite's Balmer
  continuum agrees within 2–4 % relative to the optical: H/He
  (`cmf_hhe_sob_ldb`, Sobolev lines) 1.03 and 1.02 at 3000–3300 and
  3300–3646 Å of `sob`'s against 0.98–1.03 at 4000–8300 Å, and the default
  configuration (`cmf_hhe_e4c`) 1.04 and 1.04; m002 like for like
  (`cmf_m002re_nb1`) 1.05 against 1.06–1.08 in the optical of `re`. Of its
  excess against `ies` (H/He 8–13 %, m002 10–14 %), the larger part is
  thus the energy CMFGEN's fixed-T_e models do not re-emit. The rest is
  the incoherent scattering of Lyα in `ies`' iterations, which ionizes H
  just above the photosphere: at 1.06–1.10×10¹⁵ cm x_HI is at most 0.006
  in `ies`, against 0.10 in `blk` and 0.20 in SuperLite (0.17 with
  `in_nltex_esrates`), so SuperLite's n₂ is 7–43 % below `ies`' in the
  layer above the thermalization depth of the Balmer continuum (within 3 %
  of `blk`'s inside 1.07×10¹⁵ cm, 7–27 % below it outside).
* SuperLite's thermal balance against CMFGEN's radiative equilibrium
  (H/He, Sobolev lines in both; `cmf_hhe_teS`: T_e from `in_tesolve`, eight
  iterations from CMFGEN's T_e of `sob`, `cmf_hhe_teF`). T_e stays within
  0.5 % of CMFGEN's in 64 of the 69 cells and within 1.8 % in all (the
  innermost cell −1.8 %, the outer wind at 3.7–4.4×10¹⁵ cm −0.7 to −1.4 %),
  the H recombination front just above the photosphere (1.065–1.24×10¹⁵ cm,
  x_HI 0.02–0.2) included. Before (`cmf_hhe_teS`) two cells of the front
  ran 13 % hot and ionized fully: the root search of the balance
  warm-started the statistical equilibrium of each trial temperature from
  another trial's, and with the Lyman continuum in local detailed balance
  (J = S of the cell) the equations of a front cell have a nearly neutral
  (x_HII 0.01) and a fully ionized solution besides the one that continues
  its state (0.8): f(T) alternated between them from one trial to the
  next (`SL_TESCAN`, §5), and the roots were spurious. Every trial now
  starts from the cell's populations. The bands of the spectrum stay
  within 1–6 % of `sob`'s, as with CMFGEN's T_e, and the formal integral
  (12 passes, `fi_teF_q12`) gives Hα, Hβ, Pβ, He I 10830 108.3, 22.9, 54.5,
  −3.0 Å against `sob`'s 96.3, 21.2, 49.4, −3.2 (+12, +8, +10 %; `ies`
  100.9, 21.1, 55.2, −3.7). The
  two hot cells had changed the bands by < 2 % (relative to the total)
  and Hα, Hβ, Pβ of the formal integral with the Monte Carlo J by +13,
  +2, +8 % (91.3, 17.3, 55.4 → 103.6, 17.7, 59.7 Å, Monte Carlo noise of J
  included). In A4's and
  A7's CSM (ionized, x_HI ≤ 10⁻³) T_e varies by 4–8 % from cell to cell, as
  the noise of the heating rates. CMFGEN with T released from `ies`
  (`sn_iin_hhe_iesT`, 50 iterations; its linearization had to be rebuilt
  with T free, `FIX_BA`) does not converge either: T rises by 0–4 % over
  the Sobolev model's, most at the recombination front and in the outer
  wind, and its emergent luminosity from 97.6 to 99.5 % of the inner one,
  but its balance overshoots (net cooling 2.9×10⁴¹ erg/s inside
  1.12×10¹⁵ cm, locally up to 97 % of the rates) and the corrections stay
  at 6–20 % per iteration. SuperLite's T_e lies within 0.5–4 % of it.
* SuperLite's transport on CMFGEN's populations (`in_nltex_hold`,
  `Tools/cmfgen2superlite_state.py`: the populations of `ies` held in
  every iteration, the hybrid's transport, three or four iterations).
  With the line-list lines of the NLTE ions beyond the model atoms
  (default, `cmf_m002re_hold`) the Lyman and He continua (228–912 Å)
  have CMFGEN's J within 4 % in every cell (with SuperLite's own
  populations 0.6–13 times: there the rates differ) and the optical
  continuum CMFGEN's J within its 8 % lower luminosity, but J is 1.2–1.7
  times CMFGEN's at 912–2000 Å and 1.05–1.25 times at 2000–4000 Å from
  the photosphere outward, with Sobolev resonances for all lines as well
  (`cmf_m002re_holds`: 1.15–1.6), so not the static profiles, and the
  emergent 2000–2600 Å is 22 % faint (relative to the total). Without them
  (`cmf_m002re_holdnb`: `in_nobbopac`, all elements being NLTE; in general
  `in_nltex_bbext = f`), as in CMFGEN's model with the same atoms, the
  emergent spectrum agrees with CMFGEN's within 5 % from 1500 Å to
  2.5 µm (1000–1500 Å 7 % bright, 3650–4000 Å 5.5 % faint; normalized to
  CMFGEN's 9 % lower total), J within 0–4 % of the optical's ratio at
  2000–4000 Å and 3–12 % above it at 912–2000 Å in the photosphere and
  wind, the Balmer continuum's J within 7 %, and Hα has EW5 83–87 Å
  against CMFGEN's 86 Å (EW5 against the continuum at 12 000–16 000 km/s;
  Hβ 9.8 against 14.5 Å: the line itself as CMFGEN's, its sidebands 10 %
  brighter with SuperLite's stronger emission of Fe II 4924 and 5018 Å).
  So the transport reproduces CMFGEN's radiation field for the same
  populations and atomic data, and the extra lines account for the
  near-UV differences of all the full-metal comparisons above. What
  remains with the same populations: the J of the Lyα region (1200–1240 Å)
  1.3–9 times CMFGEN's at 1.05–1.13×10¹⁵ cm, and the deep layers (above).
* Like for like, SuperLite's own populations without those lines
  (`cmf_m002re_nb1`: the hybrid, six iterations from `cmf_m002re_dm11`,
  populations changing by 1.3–1.5 % per iteration in the last two): the
  near UV comes to CMFGEN's (1000–3000 Å 4–8 % bright, normalized to the
  total, where 2000–2600 Å was 14 % faint), the Balmer continuum's excess
  over the optical falls from 14–20 to 10–14 %, b₂ is 2–17 % below
  CMFGEN's where the Balmer continuum forms (was 3–24 %) and b₃ within 6 %
  (was 10 %). The outer wind does not change: H I 3.1×10⁻³, 1.1×10⁻²,
  3.5×10⁻² of H at 2, 3.5, 6×10¹⁵ cm against CMFGEN's 1.1×10⁻², 4.5×10⁻²,
  7.0×10⁻² (Fe III 0.84, 0.61, 0.30 of Fe against 0.57, 0.26, 0.17).
  Equivalent widths with 12 scattering passes in the formal integral, as
  `cmf_flux` (Å, within ±2700 km/s against the continuum at
  4000–6000 km/s, 200 km/s smoothing):

  | | CMFGEN `ies` | SuperLite on CMFGEN's populations (`cmf_m002re_holdnb_fi12`) | like for like (`cmf_m002re_nb1_fi12`) | hybrid with the extra lines (`cmf_m002re_dm11_fi12`) |
  |---|---|---|---|---|
  | Hα | 87.2 | 92.6 | 101.8 | 98.5 |
  | Hβ | 17.5 | 19.6 | 22.7 | 19.8 |
  | Pβ | 50.5 | 52.0 | 53.2 | 52.7 |
  | He I 10830 | −3.2 | −3.4 | −3.2 | −3.6 |
  | He I 6678 | −1.4 | −1.7 | −1.6 | −1.8 |
  | Ca II 8542 | −0.7 | −0.7 | −0.4 | −0.5 |

  On the same populations the formal integral makes Hα 6 % and Hβ 12 %
  stronger than `cmf_flux` (which has Stark profiles and dissolved high
  levels, roadmap 9b), and SuperLite's own populations add 10 and 16 %:
  b₂ (and b₃) where the lines form, with the transport now as CMFGEN's.

Line profiles of the H/He wind (Hα; EW in Å of −2700…−300, ±300 and
+300…+2700 km/s against the continuum fitted at 4000–6000 km/s on both
sides). SuperLite: formal integrals (`in_fi_only`) of one converged state
and Monte Carlo J (three iterations from the run above, with the J
restored at the warm start), CMFGEN: `cmf_flux` of its converged model.

| | blue | core | red | total |
|---|---|---|---|---|
| CMFGEN, VTURB 1 km/s | 12.1 | 58.2 | 21.3 | 92.1 |
| CMFGEN, VTURB 10–20 km/s | 14.2 | 57.5 | 24.6 | 96.8 |
| CMFGEN with comoving-frame lines and incoherent scattering in its iterations (`ies`), VTURB 10–20 km/s | 14.1 | 62.2 | 24.8 | 101.6 |
| SuperLite, Sobolev lines, trapped-photon scattering (10–20 km/s) | 14.0 | 69.5 | 20.8 | 104.4 |
| Doppler profiles (10–20 km/s), no trapped-photon scattering | 9.0 | 62.5 | 15.2 | 87.0 |
| Doppler profiles, trapped-photon scattering, 1 km/s | 11.7 | 65.6 | 18.1 | 95.6 |
| Doppler profiles, trapped-photon scattering, 10–20 km/s | 14.0 | 67.4 | 20.8 | 102.3 |
| Doppler profiles (10–20 km/s), 12 passes of the electron-scattering J (`in_fi_nes`) with Ng's acceleration (converged to 0.07 % per pass) | 15.0 | 64.4 | 24.3 | 104.5 |

EW (Å; the windows and 200 km/s smoothing of the earlier tables) of the other
lines, CMFGEN against SuperLite's formal integral with the Monte Carlo J and
with 12 passes of the electron-scattering J:

| | Hα | Hβ | He I 5876 | He I 6678 | He II 4686 | Pβ | He I 10830 |
|---|---|---|---|---|---|---|---|
| CMFGEN (VTURB 10–20 km/s) | 96.3 | 21.2 | 0.3 | −1.5 | 0.0 | 49.4 | −3.2 |
| CMFGEN `ies` (VTURB 10–20 km/s) | 100.9 | 21.1 | −0.0 | −1.6 | −0.0 | 55.2 | −3.7 |
| SuperLite, Monte Carlo J | 94.7 | 20.7 | −1.6 | −1.6 | 1.5 | 41.7 | −7.7 |
| SuperLite, 12 passes | 104.1 | 21.9 | 0.4 | −1.6 | −0.0 | 43.2 | −2.6 |
| SuperLite, edge-aligned groups, 12 passes | 105.9 | 22.6 | 0.4 | −1.6 | 0.0 | 55.0 | −3.1 |

* Doppler profiles: beyond 2×10¹⁵ cm the wind coasts (226–245 km/s;
  dv/dr ≈ v/r / 20), so along most directions a photon stays within the
  Doppler core of a line over a large part of the wind. With Sobolev
  point resonances only the material at the photon's projected velocity
  absorbs: a 20 km/s notch at −235 km/s instead of CMFGEN's P-Cygni
  trough at −300…−190 km/s. With the thermal and turbulent widths the
  trough appears (EW of −300…−150 km/s 7.3 → 1.4 Å; CMFGEN −0.7) and the
  emission peak moves 30–40 km/s to the red, the line photons escaping
  from the red wing of the profile (0…150 km/s 24.6 → 28.0 Å; CMFGEN
  26.0); the electron-scattering wings do not change. Hβ: trough at 0.10
  of the continuum (CMFGEN 0.08), peak 3.5 (3.3).
* Microturbulence 1 → 10–20 km/s changes Hα by +2.3 / +1.8 / +2.7 Å
  (blue / core / red) in SuperLite and +2.1 / −0.7 / +3.3 Å in CMFGEN.
* The trapped-photon scattering (5.6×10³⁹ erg/s against 1.7×10⁴⁰ erg/s
  of Hα escape) happens 82 % at τ_es > 0.3, so its photons scatter again
  in the expanding wind before they escape. Added where they are first
  scattered (with one more scattering, without Doppler shifts), a third
  of them land in the line core (+4.9 Å), whereas CMFGEN's core loses
  5 Å to the trapped scattering and its red wing gains twice its blue.
  Iterating the electron-scattering J in the formal integral
  (`in_fi_nes`), which contains the trapped photons and their further
  scatterings, halves the core excess. Converged (12 passes, Ng's
  extrapolation every third pass: the last pass changes L by 0.07 %)
  the electron-scattering wings agree with CMFGEN's `ies` to 0.35 Å in
  every bin of −2700…−300 and +300…+2700 km/s (Hβ 0.25 Å), and the weak
  features of the Monte Carlo J (He I 5876, He II 4686, He I 10830: its
  noise in the scattering emissivity, ±2–5 % of the continuum) are gone.
  The first pass (the scattering emissivity of the Monte Carlo J, no
  trapped-photon terms) gives the Monte Carlo L of 3500–13 500 Å (1.318
  against 1.317×10⁴² erg/s); the converged passes give 1.373×10⁴²
  (+4 %; the continuum is 3.7–4.8 % above CMFGEN's `ies` at 5000–13 300 Å
  and 9 % at 3700 Å): with the populations fixed, the photons that
  electrons scatter out of the line cores are not taken from the lines
  (the trapped-photon terms add 1.8 % to the formal integral with the
  Monte Carlo J), as in CMFGEN's `cmf_flux` of a model with coherent
  scattering. (Normalizing J by the shell volume instead of the volume
  the rays sample had raised L by 7 %, with the J of a cell still
  changing by 0.5 % per pass.)
* The Monte Carlo J of Hα varies between iterations (the line carries
  ≈ 0.5 % of the packets): with the J of two consecutive iterations the
  red wing of the formal integral is 20.8 and 25.7 Å. Average J over
  iterations (`in_fi_navg`) or iterate it (`in_fi_nes`).
* Against CMFGEN's most complete model of this wind (comoving-frame
  lines and incoherent electron scattering in its iterations, `ies`)
  the converged formal integral agrees within 2.2 Å in each part of Hα
  (blue, core, red 15.0, 64.4, 24.3 against 14.1, 62.2, 24.8 Å) and
  within 0.35 Å in every wing bin.
  The outer-wind populations that differ from CMFGEN's Sobolev model
  (b₃ 1.3–1.9 times, b₁ 2–3 times lower beyond 4×10¹⁵ cm) are those of
  `ies` (b₁ 725 against SuperLite's 685–727 at 7.4×10¹⁵ cm, b₃ 12.8
  against 14.1): there n = 3 is fed as much by Hα absorption from the
  overpopulated n = 2 and by the cascade from n = 4 as by recombination
  (a rate breakdown of the cell at 8.2×10¹⁵ cm), and the incident J of
  the Balmer lines includes the line photons scattered by electrons,
  which `ies` has and CMFGEN's Sobolev option (continuum J only) lacks.
  Just above the photosphere (1.05–1.10×10¹⁵ cm, v ≈ 2–30 km/s) `ies`
  empties the ground state of H (b₁ 0.01 against b₂ 0.37 at 1.08×10¹⁵ cm),
  where CMFGEN's Sobolev model and SuperLite have b₁ ≈ b₂ (0.22/0.34 and
  0.36/0.34): the Lyα photons that electrons scatter out of the line bring
  the energy of the hotter layers below (a net Lyα excitation of only
  5×10⁻⁷ of the gross rate balances the collisional de-excitation of n = 2
  there; CMFGEN's `HIPRRR`/`GENCOOL`). SuperLite's iterations do not
  include that scattering (`in_nltex_esrates`), so the layer is more
  neutral (x_HI up to 0.18 against 0.003, n_e 15 % lower), with n₂ and n₃
  within 25 % of `ies`.
* Pβ and the grid: with the n = 4 (Brackett) edge inside a group b₅ was
  10–30 % below CMFGEN's where Pβ forms (1.1–2.2×10¹⁵ cm; b₅ < b₆ there,
  unlike CMFGEN's monotonic b_n) and Pβ 22 % weak (43 Å). With the edges
  as group boundaries (`Tools/make_wlgrid.py`, §2) b₂…b₈ agree with
  `ies` within 4–20 % at 1.1–6×10¹⁵ cm (b₅ within 4 %), and the formal
  integral with 12 passes gives Pβ 55.0 Å against 55.2 Å, within 0.2 Å
  in every wing bin (Hα 105.9, Hβ 22.6 Å; the J of the passes is 4 %
  above the Monte Carlo J in every cell, 6 % at 3500–4650 Å).
* Remaining: the P-Cygni trough
  is shallower than both CMFGEN models' (0.7 of the continuum against
  0.25, ≈ 2 Å). At −220 km/s the line is thick on every ray out to
  p ≈ 6×10¹⁵ cm and ends at the outer edge, so a formal solution gives
  the source function of the outermost wind there: SuperLite's, and an
  independent one (Python, with either code's populations), give I ≈ S_L.
  CMFGEN's own intensities on those rays (its `IP_DATA`, which integrate
  to its spectrum within 0.5 %) are 10⁻⁹–2×10⁻⁷, up to 100 times below the
  Hα source function of its own outermost populations (5.7×10⁻⁷ erg/s/
  cm²/Hz/sr), although its observer-frame emissivity and opacity are the
  usual ones; the difference is in CMFGEN's treatment at the outer
  boundary and was not traced further (with CMFGEN's Sobolev model the
  outer-wind b₃ is also 1.3–1.9 times lower than SuperLite's, see above;
  b₂, n_e, T_e and the Hα escape probability agree, and Lyβ pumping is
  10⁻³ of the Hα escape there).
* X-ray-irradiated wind (the He I and He II lines of CSM ionized by
  shocks). The H/He wind at CMFGEN's Sobolev T_e with CMFGEN's shock
  X-rays (`INC_XRAYS`: two components, f = 0.128, 3×10⁶ and 5×10⁶ K,
  onset 100 km/s, smooth-wind densities; 5.0×10⁴⁰ erg/s, 2 % of L) in
  both codes. CMFGEN needs its X-rays switched on slowly (`XSLOW`:
  f from 5×10⁻⁴, doubled whenever a lambda iteration changes the
  populations by < 100 %); at f = 0.5 its full linearization diverges
  (corrections of 10⁹ % at one depth), at 0.128 it converges (10⁻⁴ % from
  the ramp's state at that f). Its `cmf_flux` of this model blows up near
  Lyα and runs from 3000 Å (`F_LAM_BEG`). The X-rays ionize the wind's
  He: He II from 2×10⁻⁵ to 0.99 of He beyond 1.1×10¹⁵ cm, He III 0.6–0.8 %,
  H I down 10 times; He I 10830 goes from −3.7 Å (absorption) to 18.5 Å.
  SuperLite first kept the He ionization of the wind without X-rays
  (He II 3×10⁻⁵): the He continua are thick (local detailed balance,
  J = S), and S lacked the X-ray emissivity, so the photons the source
  emits there never reached the photoionizations. With the X-ray
  emission in the source functions (`in_xray_*` row of §2): He II 0.99,
  0.99, 0.98, 0.96, 0.86 of He at 1.3, 2, 3.5, 6, 9.5×10¹⁵ cm against
  0.99, 0.99, 0.99, 0.98, 0.92; He III 0.64–0.26 % against 0.72–0.59 %;
  b(2³S) of He I within 1–5 % beyond 1.3×10¹⁵ cm; He I 10830 18.4 Å
  against 18.5 Å. Remaining: He I 2–6 times and H I 1.4–3 times more
  abundant than in CMFGEN; at 1.1×10¹⁵ cm (just outside the photosphere)
  He is still 0.76 neutral (CMFGEN 0.01); He I 5876 1.3 Å against 3.7 Å;
  the X-rays raise the H lines more than in CMFGEN (Hα 115.6 against
  103.6 Å, Hβ 25.2 against 22.7, Pβ 76.4 against 55.2; without X-rays
  102.4, 22.5, 65.7 against 100.9, 21.1, 55.2). Eight iterations from the
  state without X-rays (formal integral with the Monte Carlo J). The
  shock cells of the `lumg` source (`in_shock_cie`) emit into thick
  groups the same way, and their emission is now in the source functions
  as well (`shc_group_frac`).

### 4.5 StaNdaRT toy01: SN Ia-like ejecta at 19.5 d

The metal NLTE in a supernova rather than a wind: the StaNdaRT toy01
model (Blondin et al. 2022; `Tools/standart2superlite.py`, 100 zones,
the energy deposition of CMFGEN's model as the `lumg` source scaled to
its L_bol = 2.40×10⁴² erg/s), NLTE Si II–IV, S II–IV, Ca II–IV, Fe I–V,
Co II–V and Ni II–V, T_e from the thermal balance (`in_tesolve`), DDMC
for the thick continua with local detailed balance, 12 iterations.

Ion fractions at 19.48 d without (`toy01_ref`) and with the fast electrons
(`toy01_nt2`: `in_nt_sf`, `in_nt_lumg` = 0.754, CMFGEN's deposition over
L_bol, 12 iterations each), against CMFGEN's. Fe, Co and Ni exist only
below about 5000 km/s in toy01; outside that the ejecta are Si, S and Ca
(55, 35 and 10 % by mass).

| v [km/s] | 2000 | 5000 | 8000 | 11 000 | 14 000 | 18 000 | 22 000 | 26 000 |
|---|---|---|---|---|---|---|---|---|
| T_e SuperLite [K] | 25 450 | 10 220 | 6884 | 4884 | 3900 | 4022 | 4202 | 3828 |
| T_e CMFGEN [K] | 18 683 | 8600 | 6223 | 5097 | 4446 | 4665 | 5644 | 6010 |
| Ca IV, no fast electrons | 0.54 | 9e-13 | 7e-24 | 1e-36 | 4e-47 | 1e-53 | 5e-51 | 3e-65 |
| Ca IV, Spencer–Fano | 0.61 | 3.9e-4 | 1.1e-4 | 7.7e-5 | 1.8e-5 | 8.9e-5 | 1.8e-5 | 2.1e-5 |
| Ca IV CMFGEN | 0.091 | 3.5e-4 | 9.5e-5 | 6.2e-5 | 4.4e-5 | 8.3e-5 | 2.0e-4 | 4.7e-4 |
| Si IV, no fast electrons | 3.7e-3 | 4.7e-5 | 2e-13 | 2e-22 | 1e-27 | 1e-35 | 1e-37 | 1e-52 |
| Si IV, Spencer–Fano | 3.7e-3 | 2.5e-4 | 1.7e-5 | 4.3e-7 | 1.2e-7 | 5.0e-7 | 1.4e-6 | 6.2e-6 |
| Si IV CMFGEN | 0.80 | 2.2e-4 | 2.5e-6 | 7.7e-8 | 9.8e-8 | 4.3e-7 | 6.2e-7 | 1.3e-6 |
| S III, no fast electrons | 1.3e-4 | 0.79 | 5.6e-4 | 6e-8 | 2e-11 | 2e-16 | 2e-17 | 1e-26 |
| S III, Spencer–Fano | 1.2e-4 | 0.80 | 1.7e-3 | 6.2e-4 | 5.0e-4 | 1.3e-3 | 8.8e-4 | 1.2e-3 |
| S III CMFGEN | 5.5e-3 | 0.019 | 6.1e-4 | 4.5e-4 | 5.0e-4 | 1.1e-3 | 1.5e-3 | 2.2e-3 |
| S IV, Spencer–Fano | 0.96 | 9.8e-5 | 5.8e-8 | 2.1e-8 | 2.0e-8 | 1.1e-7 | 1.6e-7 | 4.4e-7 |
| S IV CMFGEN | 0.97 | 2.2e-6 | 2.3e-8 | 1.4e-8 | 2.0e-8 | 9.8e-8 | 1.7e-7 | 4.7e-7 |

* The fast electrons give the higher stages of the IME layers the floors
  of CMFGEN: Ca IV, S III and S IV within a factor 1.5 from 8000 to
  18 000 km/s, Si IV within 1–7. Without them those stages are 10⁻¹³–10⁻⁶⁵.
  The dominant stages and the core (Fe, Co, Ni IV at 2000 km/s 0.95–0.97
  against CMFGEN's 0.99; III at 5000 km/s) do not change.
* Ions below 10⁻³ of the most populated target (`nxn_omion`) are left out
  of the degradation but ionized by its spectrum (`nt_solve`'s rate per
  particle; checked in `test_nontherm`). Without that, trace elements (Fe in
  the IME layers of a model with mixing) would get no floor.
* Not from the fast electrons: SuperLite's IME layers are 500–2200 K
  cooler than CMFGEN's from 14 000 km/s out (the same with and without
  them), so S I and Ca II dominate there where CMFGEN has S II and Ca III
  (S II 0.27–0.39 against 1.00 at 22 000–26 000 km/s); the core is 6800 K
  hotter (and Si IV 3.7×10⁻³ against 0.80 at 2000 km/s, while S IV
  agrees). The population change per iteration was still 20 % in the
  last iterations (`toy01_nt3` continues it).
* T_e against the other codes of StaNdaRT at 19.5 d. In the IME layers
  (14 000–26 000 km/s) SuperLite's 3800–4300 K is within their spread
  (Sedona, SuperNu, URILIGHT: 3300–5400 K); only CMFGEN warms outward, to
  6000 K. These layers are converged (the root of the thermal balance
  within 1–4 % of T_e; secant steps, `in_te_secant`, end at the same
  temperatures), and there the line radiation the gas absorbs and
  thermalizes sets T_e (collisional terms 100–1000 times the deposition).
  The core is too hot: 24 000–25 500 K at 2000 km/s against 18 700–20 800
  K. The CMFGEN-like super-level atoms (`t01`: Fe IV 1000 levels in 100
  super-levels against 50 levels) take 900–1600 K off (`toy01_t01`),
  DDMC only above τ = 30 (`in_trn_tauddmc`) another 1000–2300 K
  (`tdd30`). The source was CMFGEN's deposition scaled to its L_bol
  (×1.33), so the radiation stored at earlier times was injected as heat
  where the γ-rays deposit; with the deposition alone the core is up to
  2300 K cooler (`toy01_dep`, but L_bol too low), and with that share
  emitted as radiation (`in_lumg_rad` = 0.2457, a Planck spectrum at the
  cell's T_R, not in the heating) 750 K cooler (`toy01_rad`: the core is
  thick, so most of it is absorbed there anyway). All three together
  (`toy01_comb`, seven iterations from `toy01_t01`):

  | v [km/s] | 2000 | 3000 | 4000 | 5000 | 8000 |
  |---|---|---|---|---|---|
  | other codes [K] | 18 700–20 800 | 15 100–16 900 | 10 700–12 700 | 8600–9800 | 6100–7200 |
  | v2 atoms, τ_DDMC = 5 [K] | 25 452 | 20 934 | 16 213 | 10 221 | 6884 |
  | t01 atoms, τ_DDMC = 30, `in_lumg_rad` [K] | 20 835 | 18 471 | 14 513 | 9716 | 6296 |

  The rest of the excess was the far UV of the thick core, as in DDC10
  (§4.6): its groups had no local detailed balance, so the Monte Carlo
  J of the continua thick across a cell was the few packets emitted in
  them. With `in_nltex_ldb = 30` (eight iterations from `toy01_comb`,
  `toy01_ldb`, and four more, `toy01_ldb2`):

  | v [km/s] | 2000 | 3000 | 4000 | 5000 | 6000 | 8000 | 12 000 |
  |---|---|---|---|---|---|---|---|
  | CMFGEN [K] | 18 683 | 15 081 | 10 734 | 8600 | 7466 | 6223 | 4832 |
  | Sedona, SuperNu, URILIGHT [K] | 18 700–20 800 | 15 400–16 900 | 11 000–12 700 | 8600–9800 | 7600–8500 | 6100–7200 | 4800–5700 |
  | `toy01_comb` [K] | 20 835 | 18 470 | 14 513 | 9716 | 7804 | 6296 | 4712 |
  | `toy01_ldb2` [K] | 17 341 | 15 558 | 12 714 | 9022 | 7631 | 6305 | 4714 |

  From 3000 km/s out T_e is within the codes' spread (12 714 K at
  4000 km/s against Sedona's 12 674); at 2000 km/s it is 1300 K below
  CMFGEN's. The optical rises by 15–28 %: L at 3500–4500, 4500–5500 and
  5500–6500 Å is 3.47, 2.97, 2.01×10⁴¹ erg s⁻¹ (before 2.71, 2.41, 1.58;
  CMFGEN 4.74, 3.94, 2.51; Sedona 4.67, 4.15, 3.72). For supernova ejecta
  use super-level atoms, `in_trn_tauddmc = 30`, `in_nltex_ldb = 30`,
  `in_lumg_rad` = 1 − deposition/L_bol and `in_nltex_taumin = 1d-2` (§5).
* An earlier version of this section compared Fe II beyond 5000 km/s;
  SuperLite has no Fe there, so its fractions in those cells are only the
  initial values.

**γ-ray deposition** (`Tools/gamma_deposition.py --mc --pe`, 200 000 packets,
100 zones, against the deposition of CMFGEN in StaNdaRT). The share of the
decay power deposited outside 1000 km/s (the extent of CMFGEN's grid) and the
deposition here over CMFGEN's at a few velocities:

| model, t [d] | deposited, here / CMFGEN | 2000–14 000 km/s | 17 500 km/s | 21 700 km/s | 26 400 km/s |
|---|---|---|---|---|---|
| toy06, 14.6 | 0.961 / 1.004 | 0.95–0.98 | 1.03 | 1.26 | 1.66 |
| toy06, 19.5 | 0.908 / 0.953 | 0.95–1.05 | 0.96 | 1.10 | 1.66 |
| toy06, 31.4 | 0.714 / 0.745 | 0.94–1.00 | 1.07 | 0.86 | 1.19 |
| toy06, 41.0 | 0.562 / 0.579 | 0.95–0.97 | 0.94 | 0.98 | 1.34 |
| toy06, 197 | 0.068 / 0.071 | 0.95–0.98 | 0.96 | 0.97 | 0.99 |
| toy01, 19.5 | 0.949 / 0.974 | 0.96–1.10 | 1.03 | 1.82 | 2.49 |

The Monte Carlo traps 2–5 % less than CMFGEN overall and reproduces its
profile to 5–10 % where 99.9 % of the energy goes. Before about 20 d the
outermost, thinnest layers get up to 2.5 times CMFGEN's deposition. Gray
absorption (κ = 0.03 cm²/g) does as well from 40 d on (total within 4 %),
but before that it carries too much energy outward: 2–7 times CMFGEN's in
the outer layers of toy01 at 19.5 d. A Compton-scattered γ-ray is degraded
near where it scatters. Without photoabsorption (below ~150 keV in Fe-group
matter) the deposited share at 41 d is 0.545.

### 4.6 StaNdaRT DDC10: O-rich outer ejecta at 18.7 d

CMFGEN's delayed-detonation model DDC10 of StaNdaRT (`Tools/standart2superlite.py`,
100 zones from 874 to 30 000 km/s, the ⁵⁶Ni chain decayed to 18.72 d; CMFGEN's
deposition scaled to its L_bol = 1.35×10⁴³ erg/s, 0.8645 of it through the fast
electrons), the CMFGEN-like super-level atoms of C I–IV, O I–IV, Ne I–III, Mg I–III,
Si I–IV, S I–IV, Ca I–IV, Fe I–VI, Co and Ni II–V, 12 iterations (`ddc10_t1`).
O dominates from 18 000 km/s out (0.57–0.67 by mass), C beyond 24 000 km/s.

| v [km/s] | 3000 | 9000 | 15 000 | 18 000 | 22 000 | 26 000 |
|---|---|---|---|---|---|---|
| T_e SuperLite [K] | 20 861 | 15 275 | 9129 | 7662 | 7696 | 7906 |
| T_e CMFGEN [K] | 19 857 | 12 695 | 9328 | 7801 | 8873 | 8338 |
| T_e Sedona, SuperNu, URILIGHT [K] | 20 000–22 700 | 12 100–13 600 | 7300–7700 | 5800–6500 | 4900–5700 | 5000–5200 |
| O III SuperLite | 0.99 | 0.39 | 0.022 | 0.0066 | 0.043 | 0.048 |
| O III CMFGEN | 0.99 | 0.16 | 0.065 | 0.11 | 0.27 | 0.20 |
| C III SuperLite | 0.91 | 1.00 | 0.048 | 0.020 | 0.072 | 0.089 |
| C III CMFGEN | 0.50 | 0.99 | 0.15 | 0.57 | 0.84 | 0.58 |
| Ca IV SuperLite | 0.094 | 0.0081 | 8.6e-4 | 1.5e-4 | 1.5e-3 | 1.4e-3 |
| Ca IV CMFGEN | 0.39 | 0.039 | 0.018 | 0.021 | 0.047 | 0.061 |

n_e within 15 % of CMFGEN's everywhere. In the O-rich layers only SuperLite
and CMFGEN have the higher stages: there the codes without non-thermal
ionization at this epoch (ARTIS, Sedona, SuperNu, URILIGHT) have O III
10⁻²⁷–10⁻⁵, Ca IV 10⁻³⁵–10⁻⁶ and C III 10⁻¹⁷–10⁻⁶ beyond 15 000 km/s, so
these stages come from the fast electrons. SuperLite's are below CMFGEN's by
2–16 (O III), 3–30 (C III) and 15–140 (Ca IV), with T_e and n_e close to
CMFGEN's; the fast electrons put 9 % of their energy into ionization there
and 85 % into heat. Inside, the core is too ionized out to 9000 km/s (Si IV
0.92 against 0.17, Fe IV 0.96 against 0.30), as toy01's core is too hot.
The deficit is the Monte Carlo far UV, not the fast electrons. SuperLite's
deposition per volume is CMFGEN's to 2–7 % from 3000 to 26 000 km/s, and with
the recombination coefficients of the atoms (O III → O II 2.8×10⁻¹² cm³ s⁻¹ at
7700 K, C III → C II 7.4×10⁻¹²) the fast electrons alone give C III/C II ≈ 0.1–0.2
at 22 000 km/s, against CMFGEN's 5. In the O-rich cells beyond 15 000 km/s every
group from 150 to 912 Å had J = 0 (no packet crossed it) while the continua of
O II (353 Å), Ne II, C II (508 Å) and Ca III (243 Å) are thick across a cell
(τ ~ 10⁴): the recombinations into their ground states went unreabsorbed (case A
in place of case B) and the far-UV emission of the gas was lost. Local detailed
balance (`in_nltex_ldb = 30`, with DDMC from τ = 5; six iterations from
`ddc10_t1`, `ddc10_ldb`) gives those groups J = S:

| v [km/s] | 3000 | 9000 | 15 000 | 18 000 | 22 000 | 26 000 |
|---|---|---|---|---|---|---|
| T_e SuperLite [K] | 18 711 | 14 184 | 9118 | 7661 | 7709 | 7612 |
| O III SuperLite (CMFGEN) | 0.996 (0.99) | 0.98 (0.16) | 0.092 (0.065) | 0.098 (0.11) | 0.21 (0.27) | 0.24 (0.20) |
| C III | 0.74 (0.50) | 0.97 (0.99) | 0.066 (0.15) | 0.19 (0.57) | 0.31 (0.84) | 0.24 (0.58) |
| Ca IV | 0.035 (0.39) | 0.23 (0.039) | 0.023 (0.018) | 0.017 (0.021) | 0.043 (0.047) | 0.058 (0.061) |
| Ne III | 0.93 (0.98) | 0.85 (0.18) | 0.16 (0.093) | 0.12 (0.12) | 0.28 (0.23) | 0.35 (0.22) |
| Si IV | 0.47 (0.41) | 0.95 (0.17) | 0.015 (0.010) | 0.008 (0.008) | 0.018 (0.027) | 0.018 (0.028) |
| Fe IV | 0.99 (0.97) | 0.98 (0.30) | 0.016 (0.017) | 0.039 (0.087) | 0.075 (0.22) | 0.052 (0.089) |

From 15 000 km/s out O III, Ne III, Ca IV and Si IV are now within 1.6 of
CMFGEN's (2–140 below before), Fe IV within 3 and C III within 1.4–3. Use
`in_nltex_ldb` (30, with DDMC) for supernova ejecta as for the IIn wind. The
intermediate layer at 9000 km/s, already too ionized and too hot, is more so
with it (O III 0.98 against 0.16, Ca IV 0.23 against 0.039): J = S there is
the source function of gas 1500 K hotter than CMFGEN's, the same excess as
toy01's core (§4.5, #98).

### 4.7 CMFGEN ζ Pup-like O-star wind (T fixed)

CMFGEN's sample ζ Pup-like model (`sample_grid/zpup_like_model`: clumped
wind, f = 0.05, its X-ray source at 3 and 5 MK, f_X = 0.078), converted with
its atom set, with T fixed to CMFGEN's. `zpup_sl` (DDMC from τ = 5) ran 10
iterations; with DDMC from τ = 50 the first transport did not end (the thick
He II and Lyman continua stay IMC and packets random-walk). Ion fractions
against CMFGEN's at 1.5×10¹² cm (inner wind) and 1.2×10¹³–10¹⁴ cm (outer):

| | inner, CMFGEN | inner, SuperLite | outer, CMFGEN | outer, `zpup_sl` | outer, `zpup_aug` |
|---|---|---|---|---|---|
| He II | 0.0026 | 0.0006 | 0.50–0.99 | 0.26–0.92 | 0.34–1.00 |
| N V | 0.29 | 0.69 | 3.4–4.4×10⁻⁴ | 1.4×10⁻⁵–2.5×10⁻⁴ | 2.0–3.3×10⁻⁴ |
| N VI | 9.7×10⁻⁴ | 3.2×10⁻³ | 7–9×10⁻⁴ | 10⁻¹⁰–10⁻⁸ | 1.1–1.3×10⁻⁴ |
| O V | 0.083 | 0.38 | 2.5–3.6×10⁻⁴ | 1.9×10⁻⁵–3.9×10⁻⁴ | 2.2–4.1×10⁻⁴ |
| O VI | 3.4×10⁻⁴ | 4.7×10⁻⁴ | 0.7–3.4×10⁻⁴ | 10⁻⁹–10⁻⁸ | 3–8×10⁻⁵ |
| Ca top (Ca VIII) | 4.4×10⁻⁵ | 4.8×10⁻⁵ | 0.6–1.4×10⁻⁷ | ~10⁻¹² | 0.5–1.4×10⁻⁷ |

* Local detailed balance (`in_nltex_ldb = 30`, `zpup_ldb5`, five iterations
  from `zpup_sl`) brings the outer He to CMFGEN's (He II 0.88, 0.99 at 3×10¹³
  and 10¹⁴ cm against 0.93, 0.99; He III 0.0061 against 0.0067) and changes
  the inner wind little.
* The outer wind's highest stages are X-ray ionization with the Auger
  electron. SuperLite absorbed the X-rays in the core shells but gave the
  energy only to the fast electrons; with `in_nltex_auger` (a core-shell
  ionization moves an ion with ≥ 4 electrons up two stages, a Li-like one
  up one; four iterations from `zpup_ldb5`, `zpup_aug`) N V, O V and the top
  stages of Ca and Fe come within 1.5–8 of CMFGEN's, from 10³–10⁶ below, and
  N VI and O VI within 7 and 2–5.
* Still open: the inner wind (1.5–6×10¹² cm) is too ionized (He II 4–5, C IV
  3–5 too low; N V, O V 2–5 too high), and from 1.2×10¹³ cm out O IV stays
  0.9 where CMFGEN has 0.16–0.74 (its O III 0.25–0.84). What it is not:
  the clumping (SuperLite's filling factor, T and n_e follow CMFGEN's to
  20 %), and the He II Lyα–O III 303.80 Å overlap (`in_nltex_overlap` 150
  with `in_nltex_ovllmax` 5, 86 603 pairs; `zpup_ovl`: no change). CMFGEN's
  He II ionizes through n = 2 (photoionization 3.0 against recombination
  1.2×10¹⁰ cm⁻³ s⁻¹ at 1.5×10¹² cm), its ground state is on the spot
  (2.53 against 2.41). SuperLite's transport on CMFGEN's populations held
  (`zpup_hold`, `Tools/cmfgen2superlite_state.py`) and `cell_jtest` with
  that J (`SL_IONS`, `SL_AUGER`) give at 1.5×10¹²–3.3×10¹³ cm He II
  0.44–1.25, C IV 0.24–1.0, N V 0.12–3.2, O V 0.09–2.6 and O III 0.28–0.6 of
  CMFGEN's (with `cell_jtest` before it used the clump densities: He II
  0.04–0.15, O III 0.01–0.02, which these notes first read as a J that is
  far off). The J of CMFGEN's populations is therefore close; what remains
  is O III, 1.7–3.6 times low throughout. Its He II ground photoionization per ion is
  1.2–2.9 times CMFGEN's (PRRR over POPHE) at 1.5–12×10¹² cm. In this
  clumped wind no cell is thick in the He II continuum (no group below
  504 Å reaches local detailed balance even from τ = 5, `zpup_ldbs`, which
  only over-ionized the outer He), so that J is the Monte Carlo's: 7–34 of
  the 39 groups at 200–228 Å empty and the others up to 14 times the mean.
  Biasing the emission into 150–228 Å (`in_nltex_fbias` 30, `zpup_fb`)
  fills those groups (1–24 empty) and leaves the inner wind as it was: the
  noise is not the cause. On CMFGEN's populations SuperLite's He II
  photoionization per ion is CMFGEN's to 1 % in the photosphere (1.23–
  1.25×10¹² cm, 52 000–39 000 K; 3.3 times at the inner boundary, whose
  123 000 K Planck spectrum the photosphere thermalizes) and 1.7–2.9 times
  from 1.27×10¹² cm out, where the flow passes ~100 km/s: there the
  Sobolev point resonances let through the far UV that the Doppler
  profiles of the line forest (Fe V–VI, O IV–V, …) block in CMFGEN's
  comoving-frame transfer. With static Doppler profiles of all lines in
  the slow cells (`in_nltex_dopmc` 2, `in_nltex_dopz` 1; 44 of 83 cells;
  three solves from `zpup_aug`, `zpup_dop`) He II is 0.030, 0.19, 0.94 at
  3, 6×10¹² and 3×10¹³ cm (CMFGEN 0.025, 0.14, 0.93; before 0.007, 0.083,
  0.69), C IV 0.32 and 0.73 at 3 and 6×10¹² cm (0.50, 0.89; before 0.11,
  0.47), N V 0.41 and O V 0.22 at 1.5×10¹² cm (0.29, 0.083; before 0.69,
  0.38); O III of the outer wind doubles (0.12 against 0.69 at 3×10¹³ cm).
  For O-star winds use static profiles of all lines in the slow cells, as
  for the slow CSM of the IIn models.
* Convergence: after those three solves the NLTE changes were still 48 %
  (median, per iteration). Four more (`zpup_dop2`, from `zpup_dop`; still
  16 % median) bring O III to 0.0089, 0.041, 0.16, 0.52, 0.75 at 3, 6×10¹²,
  1.2, 3×10¹³ and 10¹⁴ cm (CMFGEN 0.0086, 0.048, 0.25, 0.69, 0.84), O IV
  and Ca IV with it, C IV 0.60–0.99 (0.50–0.98); the outer high stages
  swing below CMFGEN's (He III 3.8×10⁻⁴ against 0.072 at 3×10¹³ cm; N V,
  O V, O VI 2–3 low). The outer O III was the slow convergence of the
  damped iteration (`cell_jtest` on the `zpup_dop` state with its own J
  gives 0.57 at 3.3×10¹³ cm in one solve), not missing physics (CMFGEN has
  no dielectronic recombination for O III, O IV in this model). Four more
  (`zpup_dop3`; median change 18, 23, 17, 7.6 %): the dominant stages
  inward of 10¹³ cm stay within 1.5 of CMFGEN's (O III 0.011, 0.049, 0.19
  at 3, 6×10¹², 1.2×10¹³ cm; C IV, Ca IV, O IV to 20 %), the outer wind
  drifts on below CMFGEN's ionization (O III 0.75, 0.95 at 3×10¹³, 10¹⁴ cm
  against 0.69, 0.84; He II 0.77 against 0.50 at 1.2×10¹³ cm) and the
  trace stages jump by up to 10⁵ between runs (He III 1.6×10⁻⁴ → 4.2×10⁻⁵
  at 10¹⁴ cm against 6.7×10⁻³; N VI, O VII, Ca and Fe top). Those are set
  by the He II continuum and X-ray J of the outer cells, where most groups
  below 260 Å get no packets: a noise floor, not an oscillation. An outer
  wind needs a convergence test and the emission biasing (`in_nltex_fbias`)
  into the He II continuum of the outer cells, or more packets, before its
  trace ions mean anything.
* X-ray sampling (`in_xray_q`, default 0.05: at least that share of an
  X-ray cell's packets start as X-rays, weighted). The wind's X-rays are
  ~10⁻⁶ of its luminosity, so before it hardly any packet was an X-ray;
  with it the X-ray J reaches the inner wind (cell 40: 10⁻⁵² → 3×10⁻¹²).
  Three iterations (`zpup_xq`) and two more with `in_srcepwr` 0.5 (more
  packets to the faint wind cells, `zpup_xp`) leave the dominant stages
  where they were (O III, C IV, Ca IV within 20–30 % of CMFGEN's inward of
  3×10¹³ cm) and move the outer N V, O V, O VI to 0.4–1.0 of CMFGEN's
  (0.1–0.6 before), but the trace stages still jump by 10²–10⁴ between
  iterations (O VII, Ca and Fe top stages at 1.5–3×10¹² cm 10⁻¹³–10⁻⁹
  against 10⁻⁶–10⁻⁵; O VI at 1.2×10¹³ cm 2.6×10⁻⁴, then 10⁻⁷, then
  3.5×10⁻⁶ against 3.4×10⁻⁴), and outer He III stays ~10⁻⁴ (CMFGEN
  0.072 at 3×10¹³ cm). In the thick inner wind the X-ray groups are DDMC
  groups (their J the cell's diffused energy shared by its emission
  spectrum, X-rays included) and from τ = 30 in local detailed balance,
  so the empty Monte Carlo groups there are not a starved J; the noise of
  those trace stages is not yet explained. Limitation: ion fractions
  below ~10⁻⁵ set by X-rays, and He III of a thin outer wind, are not
  reliable; the dominant stages are.
* Formal-solution J of the starved band (`in_nltex_fij`, experimental):
  every iteration after the transport the formal integral, with three
  electron-scattering passes on a 300 km/s comoving grid over 5–912 Å and
  the source functions of the iteration, gives the J of those groups in
  the rates (the groups in local detailed balance keep Λ*S + J_ext): a
  deterministic J where the Monte Carlo has few packets, as CMFGEN's.
  It costs a few minutes of a 24-minute iteration. Six iterations from
  `zpup_xq` (`zpup_fij`, `zpup_fij2`): the trace stages no longer
  collapse in single cells and move steadily toward CMFGEN's between
  snapshots (ratios to CMFGEN at 1.5×10¹²–10¹⁴ cm after six: N V
  0.35–0.82, N VI 0.65–1.0, O V 0.5–0.8, O VI 0.24–1.0, O VII 0.25–0.8
  except 0.3 at 1.5×10¹² cm, top stages of Ca 0.13–0.56 and Fe 0.23–0.92;
  before 10⁻⁶–1 with jumps of 10²–10⁴), outer He III 0.08–0.16 of
  CMFGEN's (0.002–0.03 before) and still rising; the dominant stages as
  before (O III 0.9–1.3, C IV within 10 % outside 3×10¹² cm). The median
  change per iteration stays ~13 %: not yet converged. In the H/He IIn
  wind it changes nothing that matters: twelve iterations each with and
  without it from the same state (`hhe_fij_*`, `hhe_fij2_*`, `hhe_fij3_*`;
  median change 0.2–0.3 % at the end) give L within 0.02 %, H I and
  He II fractions within 5 %, Hα 102.0 against 100.7 Å, He I 10830 −2.07
  against −1.99 Å, He I 5876 2.3 against 1.3 Å (CMFGEN `ies` 99.8, −0.64,
  ≈0 with the same measurement). In the full-metal IIn wind (`m002_fij_*`, eight
  iterations each from `cmf_m002re_dm16e` without its saved J) the ion
  fractions agree within 5 % and L within 0.4 %; the lines are not
  comparable there, as this restart swings by ±8 Å in Hα between
  iterations in both. Default: on where an X-ray source is set (it
  removes the noise floor of the X-ray-ionized stages), off otherwise.
* He III of the outer wind (item 3 of the plan). With the formal-solution
  J of the band the outer He III stayed 4–9 times below CMFGEN's
  (`zpup_c3`, five iterations with the defaults). CMFGEN ionizes He II
  mostly from n = 2 (65 and 58 % of the photoionizations at 1.3 and
  2.9×10¹³ cm, He2PRRR); SuperLite's He II photoionization per ion was
  4.5 and 32 times lower and its b₂/b₁ 1341 and 23 against CMFGEN's 25 541
  and 8586. He II Lyα (β ≈ 2×10⁻⁵) had an incident intensity of 0.08–0.35
  of its source function, and 0 at 3.3×10¹³ cm (`cell_jtest` dump): the
  Monte Carlo resonance estimator is starved in that band as the group J
  is, and its fallback, the group J without the lines' own photons, comes
  from the Monte Carlo tallies, not from the formal J that replaces the
  group J. CMFGEN's He II Lyα source function there (from its b₂/b₁, ≈
  1.7×10⁻⁷) is the local J of the band (SuperLite's formal J 1.4×10⁻⁷):
  the line is in equilibrium with its surroundings. `in_nltex_fij` now
  also gives the lines of the band their incident intensity from the
  formal solution, the J five Doppler widths blueward of each line. Four
  iterations from `zpup_c3` (`zpup_jb`): He III 0.93, 0.76, 0.45, 0.054,
  0.0072 at 3, 6×10¹², 1.2, 3×10¹³ and 10¹⁴ cm against CMFGEN's 0.97, 0.86,
  0.49, 0.072, 0.0067 (before 0.85, 0.47, 0.11, 0.0078, 0.0016), He II
  0.55 against 0.50 at 1.2×10¹³ cm; O III, C IV, N V, O V, Ca IV within
  25 % of before.

### 4.8 Speed of the formal integral (`in_fi_lgrid`, `in_fi_lcut`)

A full model of the stratified Ibn twin (`D22SCoNi`, 80 cells, 2¹⁸
packets) took about 4 h, most of it the formal integral after the last
iteration (96 570 frequencies at 10 km/s over 1000–25000 Å, 180 rays). The
time of each stage is now in the log (`formal integral: time [s] setup,
trapped e.s., tables, rays, passes, rest`). Profiled with `perf` on a
formal integral of the saved state (`in_fi_only`), the rays took all of it,
and in the rays the Doppler profiles of the lines (`substep_dop`): every
line within ±4.5 v_D of a substep, at every frequency, integrated along
the ray in pieces of at most half a Doppler width with exact erf integrals
(1300–1302 Å, rank 0: 0.76 M substeps with lines, 24 lines each, 12.5
pieces, 21 lines in each piece: 2×10⁸ erf evaluations).

* **Exact changes** (bit-identical spectra, 1200–1400 Å): the geometry of
  each ray (its substeps, ν_cmf/ν at their ends) once rather than for
  every frequency; K, S/ν³ and the element of the active lines per cell
  in the order of wavelength (the lookups had jumped through the atom
  arrays for each line of each substep); lookup tables for the line and
  group searches; the profiles a substep enters kept in order of entry and
  the ones it is in (instead of a loop over all its lines for each piece),
  the erf at the start of a piece taken from the end of the previous one;
  `trapped_es` and `rescat` with the cells shared out among the ranks and
  the exponentials tabulated; one exp per step of the integration.
  Together 1.7× (850 → 506 s on 3 ranks).
* **`in_fi_lcut`** (10⁻⁶): 63 % of the erf evaluations were of lines with
  a Sobolev depth below 10⁻¹² in that cell (85 % below 10⁻⁸): lines
  active somewhere in the grid (τ > 10⁻⁴) but absent where the ray is. A
  line is left out of a cell where its opacity at the line centre over the
  continuum's, times its source function over the continuum's (the larger
  of J and the continuum emissivity over opacity) if larger, is below
  `in_fi_lcut`: 34 % of the line–cell pairs of 1200–1400 Å, 38 % of
  1000–25000 Å. 1200–1400 Å: 506 → 292 s; largest change of the smoothed
  (R = 600) spectrum 1.2×10⁻⁴.
* **`in_fi_lgrid`** (default): the lines on a comoving frequency grid per
  cell, as CMFGEN's `cmf_flux` puts them on its comoving grid: the sum of
  K/(√π v_D) e^(−x²) (|x| < 4.5) of all lines, and of the same times
  S/ν³, at the points ln ν = l₀ + k h, h = min v_D/6 (2.0 km/s for the
  metal-rich twins, 3.3 km/s for the H-rich IIn model: 5×10⁵ points per
  cell over 1000–25000 Å, 330 MB per rank). Along a substep ν_cmf is
  linear, so the line opacity and emissivity are linear between the
  points it crosses and their mean over each piece is exact; continuum and
  lines share the source function within a piece as before. Consecutive
  pieces form one step of the integration while their optical depth stays
  below 10⁻³ (to first order in the depth the same intensity; in the
  electron-scattering passes also within a point of the J grid, so the J
  tallies stay in place). The cost of a substep no longer grows with the
  number of overlapping lines: 25 grid points of 2 km/s per 50 km/s
  substep against 12 pieces × 21 erf. The J mode of the rates
  (`in_nltex_fij`, 5–912 Å, 2.6×10⁶ points per cell) keeps each line's
  profile (with the tables and `in_fi_lcut`); a grid larger than 1.5 GB per
  rank falls back to it as well.

Time and agreement against the original code on the same state and Monte
Carlo J (`in_fi_only`, `Tools/fi_compare.py`: band luminosities, peak and
peak/continuum of the strongest emission peaks of the R = 600 spectrum,
the R = 600 spectra pixel by pixel):

| model, range [Å] | formal integral | ranks | original [s] | now [s] | bands, test/orig. | strongest peaks (peak, peak/cont.), largest deviation | R = 600 pixels: largest, 99 % |
|---|---|---|---|---|---|---|---|
| D22SCoNi, 1000–25000 | single | 3 | 8012 | 345 (23×) | 0.99956 (2700–2900) … 0.99999; total 0.99989 | −0.21 % (He I 10830; 20 peaks) | 1.0 % (1000–1500), 0.15 % |
| D22SCoNi, 1200–1400 | single | 3 / 1 | 790 / – | – / 60 (40× in CPU) | 0.99986 | −0.18 % | 0.25 %, 0.22 % |
| D22SCoNi, 5600–6000 | single | 1 | 133 | 23 (5.8×) | 0.99973 | −0.12 % (He I 5876) | 0.16 %, 0.16 % |
| D16A20H (IIn), 3500–10000 | single | 3 | 491 | 224 (2.2×) | 0.99988 … 1.00002 | +0.05 % | 0.29 %, 0.12 % |
| D16A20H, 6000–7200 | 12 passes (60 km/s, `in_fi_nestol` 10⁻³) | 3 | 708 | 265 (2.7×) | 0.99767, 0.99918 | Hα −0.42 % | 1.3 %, 1.3 % |
| D22U12N (Icn), 1650–1850 | single | 1 | 3365 | 40 (85×) | 1.00144 | +0.17 % | 0.45 %, 0.44 % |
| D22U12N, 7000–7400 | single | 1 | 128 | 18 (7×) | 0.99986 | −0.05 % (C II 7236) | 0.055 %, 0.054 % |
| D22U12N, 1000–25000 | single | 1 | – | 1017 | | | |

(original: the run's time less that of the same run with the new code
outside the formal integral; the states are one warm-start iteration from
the committed `init/` states.) The full stratified Ibn model (10
iterations of 4–5 min and the spectrum) now takes under 1 h instead of
about 4 h. The metal-rich models gain most: the cost no longer grows with
the line density (UV 40–85×); the H-rich IIn model, with few lines, 2–3×.

The largest deviation, in the 12-pass IIn spectrum, is not the grid's
resolution (a grid of 1 km/s instead of 3.3 gives the same) and not the
step merging or `in_fi_lcut` (unchanged without either): the original
integrates a line whose profile a ray crosses within a tenth of the cell
width as a Sobolev point resonance, the grid resolves every profile. The
original path with the point resonances switched off agrees with the grid
to 0.05 % in every pixel (Hα peak 0.04 %); the passes carry the
difference of the point resonances into the scattering J (single shot:
Hα −0.02 %).

Two further checks at the native resolution of the spectrum (10 km/s, not
smoothed):

* Hα of the IIn model, 6450–6650 Å: single shot largest deviation 0.30 %
  (line peak; 99 % of pixels 0.11 %); the narrow absorption of the CSM
  (−190…−130 km/s in this state) to 0.1 %. With the 12 passes the whole
  window is 0.6 % lower (rms 0.8 %, largest 1.4 % in the continuum at
  6519 Å) and the notch keeps its depth (0.14 %): the point-resonance
  difference above, carried by the passes into the continuum; grid against
  the original without point resonances 0.21 % at most. The grid spacing is
  a sixth of the smallest Doppler width of any element in any cell, so it
  holds in the coldest CSM cell by construction (here 20 km/s: the
  microturbulence dominates the thermal widths; without it the spacing
  falls to a sixth of the thermal width of Fe and the 1.5 GB limit sends
  the integral back to each line's profile).
* D22SCoNi 1000–1500 Å: band 0.99991; native pixels rms 0.13 %, 99 %
  0.31 %, largest 2.6 % in the trough at 1184 Å (flux 0.18 of the band's
  median; 1.0 % at R = 600, the only place above 0.5 %, 0.4 % of the
  pixels); in the brightest peak (1327–1328 Å, 20 times the median, ±10 %
  structure from pixel to pixel) single pixels differ by up to 1.2 %, the
  peak at R = 600 by 0.12 %.

The J mode of the rates (`in_nltex_fij`, 5–912 Å at 300 km/s, 3 passes)
takes 158 s of a 4-minute D22SCoNi iteration and gains little (241 → 237 s
for the iteration outside the transport): it keeps each line's profile
(the grid of its band would need 1.7 GB per rank). A coarser or sparse
grid there is the next step.

The deviations are those of the profile quadrature (the original
integrates each profile in pieces of half a Doppler width; the grid at a
sixth, linear between points) and of `in_fi_lcut`; neither is noise: the
spectrum is the same for any number of ranks. `in_fi_lgrid = f,
in_fi_lcut = 0` gives the original algorithm (with the exact speed-ups
above).

### 4.9 Stratified Ibn twin D22SCoNi: what keeps the shell's iron doubly ionized

(`Runs/iin_day20/D22SCoNi/README.md`, branch csm-ibn.) The twin's deposition is CMFGEN's (Dessart
et al. 2022 Fig. 7: a Gaussian of 50 km/s per unit volume). Fe II, Co II and Ni II are photoionized by
the O I recombination continuum (860-910 A; 91-96 % of their ionization in the core and the He layer).
Forcing the Fe group to singly ionized, with or without a 9000 K core, returns the core to 99 % Fe III
within one solve: there is no second, Fe II-rich solution (the core's T_e is the thermostat of the
collisional coupling to the trapped line radiation, root 10.6-12 kK). With the rate J at 504-1700 A
scaled by 0.01 the core stays 87-99 % Fe III, Fe II then being ionized below 504 A and above 1600 A;
Saha at 12 kK gives Fe III/Fe II ~ 1e5, at 7 kK (n_e 2e9) ~ 3, so the Fe III is about what T_e allows. The Fe-group ionization is the lever of
the UV excess: with the shell's Fe group singly ionized the Monte Carlo spectrum has 1000-1500 A at
1.55 of CMFGEN (4.1 otherwise), 4000-5500 A at 0.91 (0.81).
Convergence: the logged median change is set by trace states near 1e-4 of their element; ion fractions
move 4-8 % per iteration and the spectrum 1-3 %. `in_nltex_jbavg` (new, off by default) averages the
incident line J over iterations as `in_nltex_javg` does the group J; with both at 0.5 and 2^19 packets the
logged median fell from 0.46-0.74 to 0.30-0.43. Ten more iterations with 2^20 packets and both weights at 0.7, counting the states above 1e-2 (`in_nltex_tolmin`, new; default 1e-4): 0.04-0.08, with no sign alternation (a slow relaxation, which the J averaging also slows); the optical bands stay within 1 % and 1000-1500 A rises 1 % per iteration. In the He layer Fe II is photoionized mostly from its ground term by He I 584 A photons (`Tools/ibn/fe2_ionization_audit.py`). A bounded CMFGEN reference (`Tools/cmfgen_ibn/`) did not converge. `in_nltex_ng` (experimental, off by default): Ng extrapolation of each cell's last four damped solves (log populations). From the same state and random numbers the plain extrapolation raised the median change over the states above 1e-2 from 0.035-0.058 (no Ng) to 0.63, 0.30, 0.33 in the solves after it: it extrapolates the Monte Carlo noise. It now applies only when the sequence contracts and the coefficients stay below 3, each state's step limited to twice its last step (not yet validated). `output.emitchan` has the bands 912-1500, 1500-2000 and 2000-3000 A: in D22SCoNi the escaping 912-1500 A light was last emitted by lines of Fe (29 %), Co (23 %), Cr (10 %), Si (8 %), C (8 %), Ni (8 %), Ti (6 %).

CMFGEN's cooling at SuperLite's state (`Tools/cmfgen_ibn/gencool_read.py`): one CMFGEN iteration with T fixed and
SuperLite's departure coefficients writes GENCOOL after its transfer and rate evaluation, before the
population solve, so these are CMFGEN's rates and J for SuperLite's T and populations. It cools less than
SuperLite, not more: 4.3e41 erg/s in total (bound-free -3.9e41, i.e. net heating; collisional +6.7e41;
free-free +1.5e41) against 2.27e42 of heating. The emergent L of that iteration, 6.2e42 erg/s (2.7 times
the deposition), is 14 times its thermal cooling: SuperLite's populations are out of statistical
equilibrium in CMFGEN's field. The earlier "3x L" was this inconsistency, not a missing cooling term.
Per volume [erg/s/cm^3]:

| | core (2000 km/s, 12.2 kK) SuperLite / CMFGEN | He layer (2105 km/s, 7.6 kK) SuperLite / CMFGEN |
|---|---|---|
| heating | 1.15e-4 / 1.35e-4 | 8.7e-7 / 1.73e-6 |
| collisional net | 9.6e-5 / 4.9e-5 (C II 3.2e-5; Fe III -5.4e-6, Co III -1.9e-6, Ni III -1.4e-6) | 6.2e-7 / 2.9e-7 (Mg II 5.3e-7; Fe II -1.7e-7, Co II -7.9e-8, Ni II -5.6e-8) |
| bound-free net | +2.8e-6 / -2.7e-5 (He I -1.6e-5, C II -8.5e-6) | -4.4e-7 / -2.2e-8 |
| LTE opacity (SuperLite) / free-free | 1.7e-5 / 1.1e-5 | 5.9e-7 / 9.6e-9 |
| total cooling | = heating / 3.3e-5 | = heating / 2.8e-7 |

The SuperLite column is from run R (T within 1.4 % of the state given to CMFGEN). In CMFGEN's field, the Fe-group III (core) and II (He layer) lines
heat the gas (J above their source function). SuperLite's LTE-opacity term includes the extension
lines (`in_nltex_bbext`), which CMFGEN with the same atoms does not have.

**Corrected twin D22SF4.** This twin follows the composition of the paper's Fig. 4: stable Fe per
layer, and 56Ni of 0.0445 Msun in the Fe/He shell, half decayed to 56Fe at this epoch. The old
twin had about 40 % too little Fe group (it lacked the decay 56Fe). With the corrected twin,
the UV excess at 1000–1500 Å goes from 5.0x to 6.4x CMFGEN, and 3800–5500 Å stays 14–15 % faint
(run F4, `Runs/iin_day20/D22SF4/README.md`). The ionization is unchanged: Fe and Co are 96–99 %
doubly ionized from the core outward. The gap to CMFGEN is therefore not a composition effect.
Without the extension lines (`in_nltex_bbext = f`, run F4NB), no band moves by more than 5 %
(1000–1500 Å: 6.7x, 3800–5500 Å: 15 % faint). Unlike the dense-wind benchmark of §4.4, the
extension lines are not the cause here.

**Collisional term per element, core (cell 34, 12.2 kK) against GENCOOL (depth 57, 12.15 kK)**,
bound-bound, erg/s/cm³, positive = cooling. Sources: `Tools/cell_jtest.f90` with
`SL_LINECMP=t` on run C (the state CMFGEN was given); `SL_TESCAN` in run CS2 (one iteration
on from C, with the populations re-solved).

| populations | C | N | O | Mg | Si | Fe | Co | Ni |
|---|---|---|---|---|---|---|---|---|
| SuperLite, C's saved state | 6.1e-5 | 1.2e-5 | 8.2e-6 | 1.5e-5 | 1.3e-5 | -5.3e-6 | -1.7e-6 | -1.0e-6 |
| SuperLite, re-solved, own J | 5.2e-5 | 1.1e-5 | 7.3e-6 | 1.3e-5 | 1.1e-5 | +6.5e-7 | +3e-8 | -3.8e-7 |
| SuperLite, re-solved, CMFGEN's J | 5.0e-5 | 1.0e-5 | 7.3e-6 | 8.6e-6 | 8.3e-6 | +5.2e-6 | +2.8e-6 | +5.6e-7 |
| SuperLite, CS2 (`SL_TESCAN`) | 4.8e-5 | 1.0e-5 | 6.4e-6 | 1.4e-5 | 1.2e-5 | +3.8e-6 | -1.8e-6 | -1.1e-6 |
| CMFGEN (GENCOOL) | 3.3e-5 | 5.8e-6 | 3.0e-6 | 5.3e-6 | 1.1e-5 | -5.2e-6 | -1.5e-6 | -1.2e-6 |

- **Fe, Co and Ni.** At the same populations they agree with GENCOOL to 3–30 %, including the
  sign. The Fe sign flip seen in CS2 comes from re-solving the populations, not from the
  collision data or the radiation field. C's state is not a fixed point of the statistical
  equilibrium: one solve with its own J moves Fe III so that its collisional term changes sign.
  This is the non-convergence of §4.9 (a median change of 0.15–0.35 per iteration).
- **J in the lines.** Solving the populations with CMFGEN's J instead of SuperLite's lowers
  the total collisional cooling by only 7 %, and makes Fe cool more, not less. A lower
  line-incident J in SuperLite is therefore not the cause of the over-cooling.
  - Isolated resonance lines agree in J_b/S (Mg II 2796: 0.057 against CMFGEN's 0.067, with
    CMFGEN's J taken 5 Doppler widths to the blue).
  - In the UV forest CMFGEN's J there is 2–40 times higher (Si III 1892, N II 2143, Fe III
    1435–1895 Å). Both are far below S, and the escape probabilities are small, so the net
    radiative rates of the main cooling lines differ by at most 30 %. Pair sums of hν × net:
    C II 2326 3.4e-5 / 2.3e-5, Mg II 2796 1.19e-5 / 1.18e-5, N II 2143 8.9e-6 / 7.9e-6,
    Si III 1892 5.0e-6 / 4.8e-6, O II 2471 equal.
  - All of these lines have the resonance estimator, not the group fallback.
- **C, N, O and Mg** cool 1.8–2.8 times more than in GENCOOL at the same departure coefficients,
  but CMFGEN's populations then have a different n_e. DC_METH R gives CMFGEN 0.73 times
  SuperLite's n_e at depth 57: 5.85e9 against 8.03e9 from the departure-coefficient file. The
  ratio across the shell ranges from 0.53 to 1.29, so the ionization is not SuperLite's.
  Collisional cooling scales with n_e times the ion density. In the He layer (depth 40), where
  the two n_e agree (ratio 1.03), the codes agree: Mg 5.7e-7 / 5.3e-7, Fe -2.5e-7 / -1.7e-7
  (Fe II), Co -1.4e-7 / -7.9e-8, Ni -1.0e-7 / -5.6e-8.
  - The GENCOOL comparison in the core therefore does not test the collision data of the light
    ions. For that, CMFGEN needs SuperLite's n_e (populations rather than departure
    coefficients).
  - The total-cooling verdict above (CMFGEN cools less than SuperLite at SuperLite's state)
    carries the same caveat in the core.
- **Matched n_e (cmfs3_ne): a bad start.** The SN_HYDRO_DATA of the CMFGEN start can carry
  SuperLite's n_e (`snhydro_d22sconi.py --ne-state`): 8.77e9 against 8.96e9 at depth 56 (cell
  34). That run still did not keep SuperLite's ionization. In the He layer (cell 40) CMFGEN's He
  II was 4.0e5 cm^-3 against 2.0e9, and every III stage was short by 1e-5 to 1e-20.
  - The cause is the file format, not the method. Without a `!Format date` line,
    `REGRID_LOG_DC_V1` takes an XzV_IN file whose last value is below 0.2 for b-1 and adds 1
    to every departure coefficient. Small departure coefficients then become about 1, i.e. an
    LTE start. `DC_METH R` does read the ion density of each depth record.
  - Scaling the top stage alone (`dc_rescale_top.py`) cannot help: CMFGEN renormalizes each
    species, and that cancels it.
  - The fix: `superlite2cmfgen_dc.py` now writes the format line and 7-value depth records.
    `dc_fix_ionization.py` then matches the ratio of each stage to the next to SuperLite's,
    with a `NUM_ITS = 0` CMFGEN run (about a minute) as the test bench
    (`Tools/cmfgen_ibn/README.md`). After three passes every stage at cells 34 and 40 is within
    10 % of SuperLite (run cmfs3_clean). For the Icn twin it takes three passes and gives 5 %
    in cells 29–37.
  - All CMFGEN-side numbers above that came from cmfs3_ne or earlier starts are suspect. That
    includes the n_e caveat for C, N, O and Mg and the He-layer agreement. The comparisons
    below come from cmfs3_clean: one CMFGEN iteration at SuperLite's T, n_e and ionization
    (SuperLite run C, the old atoms with the C II bug below).
- **Collisional cooling from the clean start** (bound-bound, erg/s/cm^3, SuperLite / CMFGEN
  GENCOOL; cell 34 / depth 56 at 12.2 kK, cell 40 / depth 38 at 7.5 kK):

  | | total | He | C | N | O | Mg | Si | Fe | Co | Ni |
  |---|---|---|---|---|---|---|---|---|---|---|
  | cell 34 | 1.01e-4 / 1.24e-4 | 1.1e-6 / 1.4e-6 | 6.1e-5 / 7.6e-5 | 1.2e-5 / 1.1e-5 | 8.2e-6 / 9.8e-6 | 1.5e-5 / 1.8e-5 | 1.3e-5 / 1.7e-5 | -5.3e-6 / -5.6e-6 | -1.7e-6 / -2.0e-6 | -9.9e-7 / -1.2e-6 |
  | cell 40 | 4.6e-7 / 5.6e-7 | 7.4e-9 / 9.7e-9 | 1.4e-7 / 1.5e-7 | 1.5e-7 / 1.6e-7 | 9.3e-10 / 1.0e-9 | 5.7e-7 / 6.7e-7 | 1.4e-7 / 1.6e-7 | -2.5e-7 / -2.8e-7 | -1.4e-7 / -1.9e-7 | -1.0e-7 / -1.2e-7 |

  CMFGEN's element densities at depth 56 are 1.13–1.21 times SuperLite's cell 34 (interpolation
  across the density gradient), and 1.01–1.03 times at depth 38. Per unit element density the
  two codes agree within 10–15 % for every element in both cells, signs included (Co in cell
  40: 25 %). The collision data and the collisional cooling are therefore not a difference
  between the codes. The earlier O and Mg factor of 1.6–2.6 came from the bad start.
- **Ionization rates from the clean start (cell 34, per volume).** SuperLite's own J against
  CMFGEN:
  - Fe II ionization: 1.09e4 / 1.15e4 cm^-3 s^-1.
  - Co II: 1.37e4 / 0.94e4; Ni II: 3.3e3 / 4.2e3.
  - He I: 2.25e7 / 2.48e7; O I: 1.61e6 / 1.59e6; Mg II: 3.0e5 / 3.6e5.
  - The earlier "CMFGEN ionizes Fe II twice as fast" came from a CMFGEN J computed with the
    bad start's populations; from the clean start Fe II agrees within 6 %.
  - C II ionization is 6.6e6 / 3.9e6. With the old atoms, SuperLite's C II has the spurious
    quartet cross-section (next item).
- **EUV J from the clean start.** CMFGEN's J/B(T_e) at depth 56 is 0.020 (228–504 Å), 0.028
  (504–600), 0.031 (600–700), 0.039 (700–800) and 0.061 (800–912). SuperLite's at cell 34 is
  0.037–0.083 over 504–912 Å, about 1.3 times higher.
  - The bad start's CMFGEN J was 0.065–0.17, which made SuperLite look three times low.
  - In the Icn twin (U12g, shell cells 29–37, 7.4–8.4 kK, CMFGEN at SuperLite's state)
    4π∫J dν agrees within about 10 % in both 228–504 and 504–912 Å.
  - The C II C III→C II balance agrees within 15–25 % there. So does the departure
    coefficient of the C II 9234 upper level (4p ²P° – 5s ²S; 5s within 10–15 % in cells
    29–33).
- **C II quartet cross-section bug (fixed in the atoms_co2 set).** CMFGEN's `phot_data_A`
  gives the C II quartets (2s2p² ⁴P, 2p³ ⁴S°, 2s2p(³P°)3s ⁴P°) σ = 0 from the edge up to
  u = 1.31, 1.90 and 2.64, then a step. The converter's `np.unique` turned the step into a ramp
  and its edge fill (`sig[0] = sig[1]`) overwrote the zero.
  - That gave a spurious ~10 Mb cross-section at the ⁴P edge near 650 Å. The ⁴P
    recombination came out 180 times CMFGEN's, and the total C III→C II α twice CMFGEN's
    (6.07e-12 against 3.18e-12 at 12.2 kK; 3.16e-12 after the fix).
  - `cmfgen2superlite_atom.py` now keeps tabulated zero-edge steps. `Tools/atomsets/scan_zero_edge.py`
    lists the levels concerned.
  - Effect on the Ibn twin (run F4C, F4 continued with the fixed atoms) is small:
    - The bands move by up to 6 % (1000–1500 Å: 6.4 to 6.0 times CMFGEN; 3800–5500 Å: 0.853
      to 0.849).
    - The core ionization barely changes: cell 34 C III 0.199 to 0.188.
    - C III doubles only where the EUV is thin (cell 40: 0.015 to 0.028).
    - Untested explanation: in the thick core the false ⁴P photoionization undid most of the
      false ⁴P recombination.
  - The convergence is unchanged: the median change per solve is still 0.08–0.14.
- **Convergence of the Ibn twin by region.** The convergence test (median over all cells of the
  undamped change of the populations, `in_nltex_tol = 0.02`) never passed for F4 and its
  continuations: 0.14–0.16 after 10–17 iterations. `SL_RESIDDUMP` shows where that comes from.
  - The line-forming shell is converged. Cells 28–40 have a median change of 0.008–0.018, and
    no cell is above 0.02 after 15 iterations.
  - The log now also prints the change by region (report only; the test itself is
    unchanged). The region is weighted by each cell's thermal emission (k-packet emissivity
    times clump volume). At F4E, 90 % of the emission comes from 10 cells (27–36). Their
    median change is 0.0088, and so is the emission-weighted median. The other cells give
    0.17.
  - The residual sits in the tenuous outer CSM (cells 44–80: n_e 1e3–1.5e7, T 1–6 kK) and,
    less, in the hot inner ejecta (cells 1–27: 0.07–0.14).
  - In the outer CSM it is a drift, not an oscillation: the sign of each cell's change stays
    the same for many iterations. Over 15 iterations N III vanished (N all N II), the outer
    T reached the 1000 K floor, and He I keeps recombining. In cell 80 the He I fraction went
    0.12 → 0.76, with each step 20 % smaller than the last; cells 55–60 still grow by ×1.2
    per iteration. The drift continues at a fixed T (cell 80), so it is not a T_e–ionization
    feedback. It looks like the ionizing field responding, one iteration at a time, to the
    outer opacity.
  - Effect on the spectrum, F4C → F4E (7 more iterations): the 1000–1500 Å band falls 5.5 %
    (5.96 to 5.63 × CMFGEN). The other bands move by ≤ 3 % and the optical bands by ≤ 0.3 %.
    The outer-CSM He I 10830 absorption stays at 0.27 deep at -3650 km/s.
  - F4E → F4F (9 more solves): the shell median falls from 0.014 to 0.0026 and the other
    cells from 0.19 to 0.096. The 1000–1500 Å band goes 5.63 → 5.50, a step half the
    previous one, so it levels off near 5.4 and not near 1. The 1500–2000 Å band stays at
    2.50, and the bands from 2000 to 9500 Å move by ≤ 0.3 %.
  - The far-UV drift comes from the shell, not the outer CSM. Its T falls by 3–5 K per
    iteration in cells 32–33 and by 0.5–1.2 % in cells 26–30. At hν/kT ≈ 9 that changes the
    1000–1500 Å flux by about 5 % over 7 iterations, evenly in every bin. The excess itself
    is not a convergence artefact.
- **State or transfer.** CMFGEN's transfer at SuperLite's populations and T (`cmfs3_clean`,
  one iteration with T fixed) reproduces SuperLite's UV excess, and in absolute units its
  bands are within 10 % of SuperLite's at run C's state. The UV excess and the blue deficit
  are therefore in the state (T, n_e, populations), not in SuperLite's transfer.
  - At that state CMFGEN has net heating at most shell depths, and the dominant ion stages
    barely change in its solve.
  - A further lambda iteration from CMFGEN's output (`cmfs3_lam`, T fixed) changes the
    departure coefficients of Fe II and Co II in the shell by 1–2 % and those of He I by up
    to 7 %. The 1000–1500 Å band falls by only 2 % (1500–2000 Å: 0.4 %), against an excess
    of 5.5. Relaxing the Fe-group level populations at SuperLite's T does not remove the
    far UV; it comes from the shell T and structure.
  - Caveat: a lambda iteration converges slowly in thick lines. CMFGEN's `SCALE_OPT = NONE`
    clips each change separately, so its small "minimum scale" applies only to a few
    extreme outer-depth entries.
- **He I triplets at equal populations.** SuperLite's formal integral at run C's state (`FIC`,
  12 e.s. passes) against CMFGEN at the same state.
  - Relative to the local continuum, CMFGEN's cores (|v| < 1500 km/s) are 1.3–2.1 times
    SuperLite's.
  - A single CMFGEN iteration always uses coherent e.s.: `COH_ES = F` takes effect only
    once an EDDFACTOR/ES_J_CONV exists, and the first run's OBSFLUX was byte-identical. A
    flux-only pass with incoherent e.s. (`FLUX_CAL_ONLY`, three passes) moves 10–20 % of
    each core into the wings. The ratios become 1.63 (10830), 1.51 (3889), 1.32 (5876),
    1.20 (7065), 1.18 (6678 and 4471), on the air scale.
  - The rest is the continuum. In absolute L_λ, CMFGEN/SuperLite is 0.92–1.13 in the cores
    (10830 1.13, 3889 1.06, 5876 1.02, 7065 1.01, 6678 0.93, 4471 0.92). It is 0.78–0.95 in
    the continuum windows at ±5000–7000 km/s.
  - Masking the lines of one element at a time around 10830 (`in_fi_mask`, 9500–12000 Å,
    all cells, mode 0; 14 elements) finds no overlap absorption. Without Fe the windows
    fall to 0.83–0.87 of the unmasked spectrum and the core to 0.92. Fe II emission makes
    13–17 % of the pseudo-continuum there. Every element other than Fe, Co, C and Mg
    changes the core by less than 1 %.
  - So the triplet line emission agrees within about 10 % once CMFGEN uses incoherent
    e.s. The apparent deficit is SuperLite's brighter pseudo-continuum, which belongs to
    the state, as above.
- **What remains.** At the same state, the two codes agree on the EUV J, the ionization rates,
  the collisional cooling and the He I line emission. The UV excess and the blue deficit of
  the Ibn twin do not come from a rate or transfer difference at a given state, nor from
  non-convergence of the shell. They come from where SuperLite's iteration settles: the
  shell T for the far UV, and the Fe II pseudo-continuum.

- **The formal integral's luminosity deficit is in the rates' J (Dec 2026, F4Tb2 to FJ4).**
  - At F4Tb2's state the formal integral (FI, 12 e.s. passes) emits 0.815 of the
    injected luminosity, while the Monte Carlo (MC) emits 0.95 of CMFGEN's total.
  - A per-cell tally of the FI's own J closes on its luminosity to 1e-4. It finds the
    missing 0.555e42 erg/s in the line channel of cells 26–32 and 33–40. There, the
    populations solved with the MC J cannot re-emit the 2000–3000 Å light that the
    overlapping Mg II/Fe II forest reabsorbs: about 3400–4800 lines with τ > 1 per cell,
    3–4 per 100 km/s.
  - Switching off the rates' escape channels changes nothing: FI/injected is 0.808–0.815
    with `dopes` and `cdest` on or off.
  - The inner boundary (`IN_INNERBC = refl`, zero net flux) adds a spurious core term of
    +0.131e42 (0.057 of injected) to the FI. A reflecting FI boundary is still to do.
- **Test (A): the FI's J for 1500–4000 Å in the rates (diagnostic build only, not in the
  repository).** `in_nltex_fij` already feeds the FI J for 5–912 Å. A second band,
  1500–4000 Å at 60 km/s with 3 e.s. passes (21 min per iteration), replaces the group J
  and each line's incident J there.
  - Results over 2 + 3 + 3 + 3 iterations from F4Tb2:

    | Run | FI/injected | FI/MC | cool/heat | NLTE median |
    |---|---|---|---|---|
    | F4Tb2 | 0.815 | 0.856 | 1.033 | 0.030 |
    | FJ1 | 0.833 | | | |
    | FJ2 | 0.878 | | | |
    | FJ3 | 0.913 | | | |
    | FJ4 | 0.942 | 0.985 | 0.975 | 0.058 |

  - FJ4 is still moving: +0.029 in its last round.
  - T_e rises 200–260 K in cells 26–32 and 510 K in cell 34.
  - Against CMFGEN, FI 1000–1500, 1500–2000, 2000–3000 and 3000–4000 Å move from
    0.65, 0.70, 0.65, 0.67 to 0.73, 0.99, 0.73, 0.82. The optical bands move from
    0.86–0.87 to 0.96–1.04.
  - The MC's own UV rises too: 1500–2000 Å from 0.75 to 0.95.
  - The Mg II/Fe II band (2000–3000 Å) stays the largest gap.
- **The regression record (`ibn_F4Tb2`) fails, but every FI band rises toward CMFGEN in
  absolute terms.** The record's band ratios are normalized to 5300–5900 Å. That band
  rises 18% and now overshoots CMFGEN, so the normalized 4500–5300 Å (−7.8%) and
  7000–8000 Å (−6.5%) "drops" are an artefact of the normalization. Absolute FI/CMF:

  | Band [Å] | F4Tb2 | FJ4 |
  |---|---|---|
  | 3700–4500 | 0.77 | 0.93 |
  | 4500–5300 | 0.92 | 1.01 |
  | 5300–5900 | 0.91 | 1.08 |
  | 6200–7000 | 0.91 | 1.11 |
  | 7000–8000 | 0.82 | 0.91 |
  | 8000–9000 | 0.85 | 1.01 |
  | L(3500–10000 Å) | 0.83 | 0.97 |

  - The overshoot of 5300–7000 Å by 8–11% is what needs justifying, not the normalized
    drops.
  - The change is broadband. In 100 Å bins the bin-minimum ratio FJ4/F4Tb2 tracks the
    bin-mean ratio, so it is a pseudo-continuum change, not a few lines. It is largest at
    5500–6100, 6800–7000 and 8000–8300 Å (+20–40%) and smallest under the strong lines.
  - MC last emission changes from bound-free He and thermal emission to Fe lines (+3e40
    erg/s at 7000–10000 Å). The rise is therefore Fe II pseudo-continuum, not the
    Paschen/free-free shape of the warmer gas.
  - Ca II 8460–8700 Å over the normalization band goes 0.509 to 0.457, against CMFGEN's
    0.421. The tool's equivalent width falls from 81 to 46 Å. CMFGEN's own value (4.2 Å)
    is not comparable: its continuum windows fall on blends.
  - He II 4686 rises from 15.3 to 18.8 Å, against CMFGEN's 12.5 Å. The line flux grows
    32% while the local continuum grows 7%.

- **(B), the production form of (A): `in_nltex_fij2wl1/wl2/dv/nes/rpc`.** This is a second
  `in_nltex_fij` band, off by default; with it off the output is byte-identical to the code
  before it.
  - What the line J is: the J tallied on the formal integral's comoving grid. It is a forest
    average at the grid scale, not the intensity at +5 v_D. A finer grid does not converge it
    per line: 30 against 60 km/s differs by 3–4% (median), 12–13% at the 90th percentile.
  - V1 compares the variants from one MC iteration on FJ4's populations against (A)'s
    setting (60 km/s, 3 passes, 2 rays per cell). Lines are at 1550–3950 Å in cells 20–45.
  - Passes: they hardly move the line J (1 vs 3 passes: 0.3%). The group J of some cells is
    5% low with 1 pass and within 1.3% with 2.
  - Grid spacing: per-line scatter is 4–5% at 120 km/s and 6–7% at 180 km/s (90th percentile
    14–21%). It is unbiased, with a geometric mean within 0.5%.
  - One ray per cell, at the cell centre, gives the same statistics as two at 56% of the
    cost.
  - Grid-phase jitter is a negative result. An option shifted the grid by a fraction of a step
    every iteration, so that with `in_nltex_jbavg` each line's J would average over phases.
    Shifting the phase moves a line's J by 1.3% (median), and the mean over four phases
    deviates from the reference as much as one phase does (5.7%). The deviation is the
    grid's smoothing scale, not sampling noise. The option was removed.
  - The choice is 120 km/s, 2 passes, 1 ray per cell, at about 3.5 min per iteration;
    (A)'s setting takes 18.4 min.
  - V2 tests that choice: 3 iterations from FJ4, judged against FJ5c, which is (A)
    continued 3 iterations from FJ4 (FJ4 was not converged: FJ5c moves the UV by
    +1.5–4% on its own). Against FJ5c, V2 is within 0.8% in the optical bands and within
    0.5% in L. T_e is within 36 K, and He II 4686's equivalent width is 2.4% lower. The UV
    is 2.3–4.2% high at 1000–2900 Å, worst at 2000–2700 Å, inside the replaced band.
  - At 60 km/s (2 passes, 1 ray per cell; V2b, chunked like FJ5c) every band from
    1000 to 9500 Å is within 0.4% of FJ5c. L is 0.1% lower and T_e agrees to within 1 K.
    The equivalent widths are He II 4686 −2.5% and He I −3.4% to +0.2%. V2's UV bias
    is therefore the 120 km/s grid's smoothing scale. The second band then costs
    7.2 min per iteration, against about 20 min for (A).
  - V3 is (B) at 60/2/1 from F4Tb2 over the 11 iterations of FJ1–4 (chunks of 2, 3, 3
    and 3). It follows (A): FI/CMF, F4Tb2 → V3 (FJ4 in brackets):

    | Band [Å] | F4Tb2 | V3 (FJ4) |
    |---|---|---|
    | 1000–1500 | 0.65 | 0.72 (0.73) |
    | 1500–2000 | 0.70 | 0.98 (0.99) |
    | 2000–2700 | 0.63 | 0.72 (0.73) |
    | 2900–4000 | 0.67 | 0.81 (0.81) |
    | 3800–4500 | 0.78 | 0.94 (0.95) |
    | 4000–5500 | 0.86 | 0.96 (0.96) |
    | 5500–8000 | 0.87 | 1.04 (1.04) |
    | 8000–9500 | 0.79 | 0.92 (0.92) |
    | total | 0.81 | 0.94 (0.94) |

    - Each chunk matches its FJ round: the largest band differences are 0.3% after 2
      iterations, 2.2% after 5 (UV), 0.9% after 8 and 1.4% after 11 (1500–2000 Å).
    - At the end, L(FI) is 2.160e42 against 2.164e42 erg/s, cool/heat is 0.975 in both,
      and T_e in cells 26–40 agrees to within 5 K. He II 4686's equivalent width is
      19.1 Å against 18.8 Å, and Ca II 8500's is 42 Å against 46 Å.
    - The wall time is 4.8 h against 6.6 h for FJ1–4. The saving is smaller than in the
      second band alone, because the MC transport and each chunk's output spectrum
      (about 28 min) are unchanged.
- **The first band, `in_nltex_fij` at 5–912 Å, stays on for the Ibn twin.** Turning it
  off made the IIn twin's H I photoionization consistent with the MC's absorption and
  freed the Icn twin's convergence. On the Ibn twin it does neither. Test: V3 plus 3
  iterations with `in_nltex_fij = 0` (W4f0), against 3 with it on (W4c); the second band is
  on in both.
  - Optical bands, L and the line EWs agree to within 1.4%. He II 4686's line flux is
    +0.6% (7.77 against 7.73e39 erg/s), so its 50% excess over CMFGEN does not come from
    the EUV band's J.
  - The UV is 2–4% lower with the band off (1000–1500 Å −4.2%, 1500–2000 −3.1%,
    2000–2700 −2.2%), away from CMFGEN. FI/MC is 1.001 against 1.005.
  - Convergence is no better. The cells carrying 90% of the emission reach the same
    median change (0.052 against 0.053). Turning the band off jolts the populations
    (median change 2.9 in the first iteration), and the outer cells are still at 0.38
    after 3 iterations, against 0.18.
  - c34: T_e 11501 K against 11550 K; collisional net cooling +2.2%; PI heating −1.3%.
  - The control also shows that V3 is not converged: 3 more iterations raise the UV by
    another 4–8% and L by 1.7% (still a PASS against `ibn_V3`).
  - Open item, not yet checked: the first iteration of every warm-started chunk changes
    the populations more (median 0.15–0.20, against 0.08–0.14 later), even though the
    state, `output.nltex_jmc` and the damping history are all read. The suspected cause is
    that the running averages of `in_nltex_javg`/`in_nltex_jbavg` are not part of the
    state and restart at each warm start. Chunked and unchunked runs are therefore
    compared only with the same chunking.
    Resolved (§4.18): `nxt_read_jmc` restores the averaged J but `nxt_jgh`/`nxt_jbh`, the
    histories of the averages, were allocated only after a run's first estimate, so that
    estimate entered with weight 1 instead of 1 − javg = 0.3. `in_nltex_jseed` (default
    on) seeds them from the saved J.

- **Static line profiles in the Ibn shell are a resolution artifact (`in_nltex_dophom`, off by
  default).** The per-cell slow test of `in_nltex_dopmc` marks 40 of the 80 cells as slow
  only because the homologous shell is finely resolved (17.5 km/s per cell). With
  `in_nltex_dophom` no cell of this model is slow, which is the same as `in_nltex_dopmc = 0`.
  The effect was measured with `in_nltex_dopmc = 0`, 3 warm iterations each:
  - From V3_4 (D0, against W4c with the same chunking): MC 1500–2000 Å +32%, 2000–2700 Å
    +40%, 5500–8000 Å −4%. The ratios used to compare with SN 2011hw and SN 2006jc move by
    3–6%, against gaps of 30–45%, and the Fe II departure coefficients do not change. The
    static profiles therefore act as a UV-to-optical converter; they do not explain
    the mismatch with the observed spectra.
  - In the reduced-iron model P1 (Ti–Ni ×0.1 after the no-⁵⁶Ni cut; P1D0 against P1b), the MC
    bands from 1000–1500 Å to 8000–9500 Å change by ×1.49, 1.02, 1.08, 0.96, 0.97, 1.01 and
    0.91. The far-UV shape relative to CMFGEN moves from 0.37 to 0.55; the optical changes by
    less than 4%.
  - Neither pair is thermally converged; the reduced-iron runs were still warming by 4–5%
    per iteration. Whether the Ibn twin adopts the flag is decided after those runs
    converge.

- **Known limitation: the shell cells' statistical equilibrium cannot yet be checked
  offline.** A single-cell re-solve of the SE (one cell's state, T_e and saved Monte Carlo J;
  not in the repository) reproduces the run's ion fractions in cells 25 and 30 of the
  P0hv state: median |Δln x| 0.003–0.004, all ions above 10⁻³ within 20%. In cells 35 and 40,
  where the local diffusion balance (LDB) holds 59–102 of the 184 groups at 504–912 Å, it does
  not: median 0.12–0.16 and 0.44, with 29/33 and 10/28 ions within 20%. Started from LTE and
  from the run's own state, the solve ends at different solutions (ierr 2 at 300
  iterations). One SE piece at a time:
  - The Λ* term of the LDB groups alone gives the failure and the multiple solutions.
  - Fast electrons alone agree in all three cells tested.
  - The continuum-destruction J has no effect there.
  The failure is not explained by any of these, each tested:
  - the ground-state opacity used for the group list and the level share (replacing it with
    the run's own groups and `gas_cap` from `SL_LDBDUMP` helps cell 35 a little, 17 → 28 of 33
    within 20%, and leaves cell 40 unchanged);
  - the one-iteration lag of the SE behind J (J of the previous iteration: 28 → 29 of 33,
    cell 40 unchanged);
  - group flips across `in_nltex_ldbtau` (none in cell 35 over four calls; in cell 40 a
    one-way drift of 15 groups per call out of the set, 102 → 57).
  In the run, these cells' populations change between iterations by a median |Δln x| of 0.003
  (cell 35) and 0.05 (cell 40). The re-solve is therefore not used as a test of these cells. A τ-hysteresis of the LDB set would not change either cell, and is not adopted.

- **The slow T_e mode at the inner edge of the shell (V3, a mode shared with the Icn shell).**
  The V3 continuation (chunks W5–W10 of three iterations each, q36) does not meet its criterion:
  the UV bands < 1 % and the total < 0.5 % per chunk. Every chunk moves the formal-integral
  bands the same way:
  - 1000–1500 Å: +6.9 %, +4.9, +6.2, +2.7, +5.2, +3.2 %;
  - total: +1.9 %, +1.6, +1.2, +0.8, +0.85, +0.7 %.

  It is not an oscillation. The drift sits at the Fe II/Fe III front of cells 31–33, where the
  ultraviolet is made:
  - Fe II fraction over W8, W9, W10: cell 32 0.497, 0.485, 0.473; cell 33 0.079, 0.073, 0.067.
  - T_e of cell 33: +0.73 % per chunk.
  - At the last update of each chunk, the root R of the thermal balance lies above T_old by
    ln(R/T_old) = 0.0062, 0.0068, 0.0071, 0.0072, 0.0072 (W6–W10). Over the same chunks T and R
    both rose by Δln = 0.029.
  - So g = d ln R/d ln T ≈ 1 (1 − g ≲ 0.013): the root moves with T. The step sits at the cap
    `te_damp` = 0.5 every iteration, the geometric mean of T_old and R, with no sign reversal, and
    `te_maxfac` is never reached.
  - The group and line J relax with weight 0.3 per iteration (`in_nltex_javg` =
    `in_nltex_jbavg` = 0.7) and add the lag.
  - Cells 31 and 32 converge: their gap shrinks by ~0.75 per chunk. Cells 34–42 are steady.

  A scan of the balance function at the J of one iteration from W10 (`SL_TESCAN`, cells 32–34,
  T_old × 0.74–1.35, populations re-solved at each T) finds exactly one root per cell, stable
  (net heating below it):
  - cell 32: 7655 K (T_old 7633);
  - cell 33: 9727 K (T_old 9655, +0.74 %), with no sign change near 11–12 kK, where cell 34 sits;
  - cell 34: 11730 K (T_old 11709).

  This is the signature of the Icn shell (E06f with `in_nltex_cdestf` + `in_nltex_cdestmc` +
  `in_nltex_tecdest`; §4.10 on the Icn branch). There, cells 34–43 cool by 30–45 K per
  update with R 0.5–1 % below T and g ≈ 1. The fixed-J scan finds a unique stable root 0–0.6 %
  below T_old and no second root down to 7.7–10.5 kK. The per-ion collisional split shows no
  thermal instability. A step weight of 1 is stable but no faster.

  In both shells, at fixed J the balance has a single nearby root. The damping only sets the speed;
  the rate is that of the Monte Carlo J's relaxation (the J feedback). An Aitken or Ng
  extrapolation of the T_e history is ill-posed with g ≈ 1, and `in_te_secant` (weight ≤ 2) at best
  halves the time. The difference: the Icn shell cools toward a nearby root, while the Ibn front
  heats and ionizes, and whether it runs away through the J feedback (a hot cell 33 that makes
  more UV) is not settled by the fixed-J scan.

  The J-coupled test settles it: no runaway, and a single fixed point between the two sides.
  Cell 33 was held at cell 34's T_e, 11700 K (`SL_TEHOLD=33,33,11700`), for one chunk from W10
  (H1), then released for five normal chunks (H2–H6, build b, 3 iterations each):

  | chunk | T_old | T_e | root (J coupled) |
  |---|---|---|---|
  | W10 | 9655 | — | 9727 (fixed-J scan) |
  | H1 (held) | 11700 | 11700 | 10632 |
  | H2 | 11219 | 11007 | 10799 |
  | H3 | 10864 | 10783 | 10704 |
  | H4 | 10711 | 10667 | 10622 |
  | H5 | 10626 | 10598 | 10570 |
  | H6 | 10579 | 10562 | 10546 |

  - Holding cell 33 hot hardens its own J: the root rises by ~1 kK, but stays below the held T_e.
  - After the release, cell 33 cools. The gap to the root shrinks by about 0.6 per chunk
    (−79, −45, −28, −16 K). That points to a fixed point near 10.5 kK, approached from above.
  - The normal sequence approaches the same point from below: at W10 the root lies above T.
  - So W10's cell 33 (9.66 kK) was ~0.9 kK short of the converged front.
  - Cells 31, 32, 34 and 35 stay within 10 K of their roots throughout.
  - In H6 the band steps are +0.005, +0.008 and +0.009 in the three UV bands (1000–1500,
    1500–2000 and 2000–2700 Å) and −0.0001 in total, against W10's +0.03 and +0.007.
  - The hold works as one large extrapolation step that the free run then relaxes from. It is
    a test, not a recipe.

- **The red Fe II emission: a CMFGEN reference and the pumping field.** In the V3 run the
  5500–6100 Å band (1.25–1.34 × CMFGEN when both are normalized at 4000–5500 Å) is a forest of
  Fe II lines plus He I 5876, not continuum. The per-line diagnostic `SL_EMION` (§5) attributes
  the escaping light as follows:
  - He I 5876: 13 %.
  - About 23 Fe II lines: 5535 Å b²H→z⁴F° 7 %, 5991 Å a⁴G→z⁶F° 5 %, 5568/5587 Å b⁴G→w⁴F°, and
    others at 1–3 % each.
  - Si II 5958/5979: 4.5 %; Na I D: 2.7 %.

  The ultraviolet Fe-group lines escape at 1.5–5 % per emission, their red lines at 45–55 %:
  trapping plus fluorescence.
  - The Fe II atom is CMFGEN's 19apr23 data with the `f_to_s_SN_A` grouping: 827 levels in 209
    term-wise super-levels, up to 13.7 eV of the 16.2 eV ionization energy (5s, 4d, 5p, 6s
    included). No truncation forces the cascades through the optical lines.
  - The published spectra of the reference model (Zenodo 8069692,
    `pwr2e42_he4p0_CDS_3e15{,_fe2,_he1}.fl`) include CMFGEN's continuum + Fe II-only and
    continuum + He I-only spectra (Dessart et al. 2022, Fig. 5). As fractions of its full flux
    (not additive):

    | Å | 2000–3000 | 3000–4000 | 4000–5000 | 5000–5500 | 5500–6100 | 6100–7000 | 7000–8000 |
    |---|---|---|---|---|---|---|---|
    | Fe II only | 1.23 | 0.88 | 0.70 | 0.80 | 0.62 | 0.77 | 0.59 |
    | He I only | 0.80 | 0.48 | 0.26 | 0.21 | 0.47 | 0.34 | 0.47 |

    CMFGEN's red is therefore Fe II- and He I-dominated too; the codes differ in the amount, not
    in the mechanism. Caveat: the paper gives no atom table, so whether its Fe II atom had the
    same 209 super-levels is not known.
  - The pumping field is not the cause. CMFGEN's transfer at SuperLite's populations and T
    (`cmfs3_clean`, one iteration at run C's state) gives J_ν against SuperLite's Monte Carlo J
    of the same state in cells 38–46:

    | Å | ratio CMFGEN / SuperLite |
    |---|---|
    | 2000–2500 | 0.92–1.01 |
    | 2500–3000 | 0.95–1.02 |
    | 3000–3500 | 0.75–0.92 |
    | 3500–4000 | 0.96–1.01 |
    | 4000–5500 | 0.89–0.91 |

    The UV pumping field is within ~10 % of CMFGEN's (relative to the optical, SuperLite is
    5–10 % lower at 2000–3000 Å and ~15 % higher at 3000–3500 Å). The remaining difference
    is in the state (T_e, ionization), not in the transfer.

    The 3000–3500 Å difference is a difference in species, not in transfer. The CMFGEN test run
    (`cmfs3_clean`) carries He, C, N, O, Ne, Mg, Si, S, Ca, Fe, Co and Ni. SuperLite also carries
    Na, Ti II–III and Cr II–III; in cells 38–46 the mass fractions are Ti 2.4e-5 and Cr 1.1e-4,
    against Fe 1.4e-3.

    The Sobolev optical depths of all lines in the SuperLite atoms locate it. They are computed
    from the cell populations, with LTE inside each super-level and t = r/v = 1.5e7 s. The weight
    is Σ min(τ, 1) per band, averaged over cells 38–46. Ti II + Cr II carry:

    | Å | 2500–3000 | 3000–3500 | 3500–4000 | 4000–5000 |
    |---|---|---|---|---|
    | run C's state | 28 % | 61 % | 31 % | 25 % |
    | H6 | 42 % | 74 % | 71 % | 61 % |

    - At 3000–3500 Å the strong Ti II (a⁴F–z⁴G 3349–3383 Å, 3234–3242 Å) and Cr II multiplets
      dominate. At 2500–3000 Å Fe II dominates (50 %).
    - A run without Ti and Cr has less trapping in exactly that band. Its lower J at 3000–3500 Å
      (0.75–0.92), with agreement within ~10 % on either side, is what that predicts.
    - Neither the paper nor the Zenodo README lists the reference model's species, so whether
      it carried Ti and Cr is not known.
    - In H6 the cooler, more Fe II-rich shell raises the Ti II + Cr II share in all bands (above).
      The Fe-group mixture of the shell, not only Fe II, shapes SuperLite's 3000–5000 Å, which is
      a caveat for comparisons with any reference that lacks Ti and Cr.
  - In that state (W10) the metastable lower levels of the red lines are overpopulated, and
    more so outward as n_e falls from 8.5e9 (cell 36) to 2.8e6 (cell 46). Their n/g relative to
    the ground a⁶D, over Boltzmann at T_e:
    - a⁴G: 0.93 → 5.6;
    - b²H: 0.79 → 4.9;
    - c²F: 0.77 → 25;
    - d²D: 0.62 → 17.

    The odd upper terms z⁶F°/z⁴F° are at 0.05–0.4 of Boltzmann. Fe II/Fe III rises from 0.03
    to 0.48 (cell 43). Both the ionization and the excitation of Fe II in cells 38–46 set the red
    lines. CMFGEN's populations for this model are not available to say which one differs.

- **The final state (H6) against CMFGEN.** Most of the ultraviolet deficit was a convergence
  effect; the physics was not changed. The bands below are SuperLite's over CMFGEN's (Zenodo
  `pwr2e42_he4p0_CDS_3e15.fl`), both normalized at 4000–5500 Å. The Monte Carlo spectrum
  (`output.flx_luminos`, mean of the chunk's iterations) is the primary measure. The formal
  integral is given beside it, because in the converged states it does not conserve the Monte
  Carlo luminosity (next sub-bullet).

  | state | MC 2000–3000 | MC 3000–4000 | MC 5500–6100 | FI 2000–3000 | FI 3000–4000 | FI 5500–6100 |
  |---|---|---|---|---|---|---|
  | V3_4 | 0.77 | 0.81 | 1.15 | 0.76 | 0.86 | 1.20 |
  | W5 | 0.84 | 0.86 | 1.20 | 0.82 | 0.91 | 1.23 |
  | W10 | 0.94 | 0.90 | 1.23 | 0.95 | 0.97 | 1.25 |
  | H3 | 1.00 | 0.93 | 1.24 | 1.04 | 1.00 | 1.26 |
  | H6 | 1.03 | 0.93 | 1.24 | 1.08 | 1.02 | 1.26 |

  - The rise after H3 comes while cell 33 cools, so it is the slow relaxation of the Fe-group
    ionization in the shell, not cell 33's T_e. In H6 it is ≲ 1 % per chunk.
  - The formal integral (`in_fi_nes` 12, `in_fi_nesdv` 60) over the Monte Carlo, per band:

    | state | 1–2k | 2–3k | 3–4k | 4–5k | 5–6k | 6–7k | 7–9k | 9–12k | 12–25k Å |
    |---|---|---|---|---|---|---|---|---|---|
    | V3_4 | 1.06 | 0.94 | 1.01 | 0.97 | 0.97 | 0.97 | 0.99 | 0.99 | 1.00 |
    | W10 | 1.18 | 1.07 | 1.13 | 1.06 | 1.05 | 1.04 | 1.06 | 1.06 | 1.08 |
    | H6 | 1.23 | 1.13 | 1.17 | 1.08 | 1.07 | 1.06 | 1.08 | 1.07 | 1.10 |

    - The Monte Carlo luminosity at 1000–25000 Å stays at 2.20e42 erg/s from V3_4 to H6,
      while the formal integral rises from 2.16e42 to 2.42e42.
    - About two thirds of the rise is in its first e.s. pass, with σJ_MC as the e.s. source:
      2.17e42 → 2.34e42, or 0.99 → 1.06 × Monte Carlo.
    - The rest is growth over the e.s. passes: × 0.996 in V3_4, × 1.038 in H6. The passes
      converge in both (last change < 1e-4, largest cell change ≤ 2e-5).
    - The excess grows with the convergence of the shell state and is bluest at 1000–4000 Å.
      That points at the formal integral's source terms in the converged state. It is open.
    - Until it is understood, the formal-integral luminosity of these states is not a
      measure: H6's +6.8 % in L(3500–10000 Å) against the V3 record is the formal integral;
      the Monte Carlo changed by +0.3 %.
  - The electron-scattering optical depth of the H6 state, Σ n_e σ_T Δr over the grid, is
    1.05 (0.999 in the shell, cells 29–50; V3_4 1.01, W10 1.04). The reference model gives
    0.85 (Dessart et al. 2022), so SuperLite's n_e column is ~20–25 % higher.
  - The reference's Rosseland-mean optical depth (1.42) is not comparable: CMFGEN's Rosseland
    mean includes the comoving-frame line opacity of the resonance zones as well as e.s.
  - The red excess, 1.26 × CMFGEN at 5500–6100 Å (25–30 % since W10), is documented as a state
    difference: the Fe II ionization and excitation of cells 36–46 (the bullet above). It has not
    changed since W10, does not respond to cell 33, and is not tuned.
  - Per line (`SL_EMION`, V3_4): the UV Fe-group lines absorb and emit about equally (Fe II:
    absorbed 8.7e42 and emitted 8.3e42 erg/s in lines at 2000–3000 Å). Fe II's 5500–6100 Å
    lines emit 2.6 × what they absorb (1.2e41 against 4.7e40). The surplus, ~0.8 % of Fe II's
    UV absorption, is fed from above by pumping cascades and collisions, which this tally does
    not separate. The Monte Carlo diffusion steps are not tallied.
  - The feature near 4686 Å in the model is an Fe-group blend: He II 4686 emits 8.8e37 erg/s
    (EW ~0.2 Å).

- **The local detailed balance of the thick groups and the He I lines (T5–T7, from H6).** The
  He I lines of H6 are about half of CMFGEN's (formal integral, EW of He I 5876 111 Å against
  207 Å). One candidate was the J of the groups in local detailed balance
  (`in_nltex_ldb = 30`). In cells 34–42 of H6 the term Λ*S of those groups is 1.06–4.6 times
  the Monte Carlo estimate at 228–912 Å (`output.nltex_ldb`; J_ext = 0 everywhere). Each test
  restarted from the H6 state with nothing else changed, and none changed the code.

  | run | `in_nltex_ldb` | iterations | emission-weighted median change per iteration | FI He I 5876 / 6678 / 7065 / He II 4686 EW [Å] |
  |---|---|---|---|---|
  | H6 | 30 | 3 | 0.0135, 0.0071 | 111 / 51 / 132 / 21 |
  | T5 | 0 (off) | 3 | 0.35, 11.3 (diverges) | 240 / 72 / 177 / 62 |
  | T6 | 300 | 4 | 0.091, 0.078, 0.047 | 112 / 53 / 135 / 21 |
  | T7 | 3000 | 4 | 0.141, 0.105, 0.066 | 113 / 53 / 136 / 21 |
  | CMFGEN | | | | 207 / 85 / 182 / 13 |

  - Only T5 reaches CMFGEN's He I lines, and only in its third iteration, where the state runs
    away: the largest change of a state in a cell is up to 4×10⁴. In that iteration the He II
    4686 EW triples and 3700–4500 Å brightens by 15 %.
  - In the Monte Carlo spectrum of each iteration, He I and He II rise together only in that
    iteration. The He I 5876 EW of the Monte Carlo is 59 Å in iteration 2 and 126 Å in
    iteration 3, against 66–70 Å in H6, T6 and T7.
  - With the term restricted to τ ≥ 300 or τ ≥ 3000 the state converges and is H6's to within a
    few per cent in every band and line.
  - The He I deficit is therefore not set by the local detailed balance of the thick groups. The
    gain of T5 belongs to its divergence, and `in_nltex_ldb = 30` stays.
  - The ratio of the formal integral to the Monte Carlo at 1000–25000 Å is 1.100 (H6), 1.097
    (T6) and 1.095 (T7).
- **Monte Carlo against CMFGEN without normalization.** Every band of H6 normalized at
  5500–5750 Å looked low (0.62–0.83). The normalization window itself is high: SuperLite has
  no counterpart of CMFGEN's broad absorption at 5500–5800 and 5950–6050 Å, where CMFGEN falls
  to 0.45–0.7 of SuperLite. That absorption is Fe II, not He I. The published spectra with
  only the He I lines and the continuum (`_he1.fl`) are flat there, while those with only the
  Fe II lines (`_fe2.fl`) carry it. A trough at −4000 to −19000 km/s could not come from a
  shell at 2000 km/s in any case. It is the Fe II state difference of the bullet on the red
  excess above.
  - In absolute L_λ (Monte Carlo of the last iteration over CMFGEN's 4πd²F_λ), the bands
    are 0.97 (2000–3000 Å), 0.81 (3000–3800), 0.91 (3800–4500), 0.98 (4500–5200), 1.30
    (5500–5750), 1.17 (6000–6200), 1.08 (6300–6900), 0.89 (7000–8000), 1.01 (7300–7500) and
    1.03 (8000–9000).
  - At 1000–25000 Å the Monte Carlo has 0.953 of CMFGEN's 2.309e42 erg/s, and the formal
    integral 1.050.
- **He I in line luminosity.** The equivalent widths compare a line with the continuum under
  it, and CMFGEN's continuum under the red He I lines is lower. The line flux is integrated
  over |v| < 4000 km/s above a linear continuum fitted at 5000–7000 km/s, in 1e39 erg/s. The
  continuum under the line, in 1e38 erg/s/Å, is in brackets.

  | line | CMFGEN | H6 | H6 / CMFGEN |
  |---|---|---|---|
  | He I 5876 | 33.4 [1.30] | 27.6 [2.05] | 0.82 |
  | He I 6678 | 6.2 [1.38] | 5.0 [1.73] | 0.80 |
  | He I 7065 | 16.5 [1.27] | 14.2 [1.42] | 0.86 |
  | He I 3889 | 15.1 [5.02] | 32.2 [5.44] | 2.1 |
  | He I 4471 | 7.9 [5.14] | 11.7 [4.47] | 1.5 |
  | He II 4686 | 6.3 [3.80] | 11.0 [3.93] | 1.8 |

  - The red He I lines are 14–20 % weak in flux. Their EW ratio, 0.54 for 5876, is mostly the
    continuum: 0.82 × 1.30/2.05 = 0.52. SuperLite's pseudo-continuum there lacks CMFGEN's Fe II
    absorption.
  - The blue triplet line 3889 (2³S–3³P) and 4471 are 1.5–2 times CMFGEN's.
  - SuperLite has ~25 % more He⁺ than CMFGEN (from the e.s. depth: He gives 0.76 of H6's 1.05,
    the metals ~0.28, against CMFGEN's total of 0.85). The model contains no ⁵⁶Ni-driven He I
    either: without ⁵⁶Ni CMFGEN's He I 5876 and 7065 get stronger (`_no_ni56.fl`).
  - Departure coefficients of H6 against the He⁺ ground state, core cells 33–37 (T_e
    9.3–11.8 kK): 2³S 23–53, 2¹S 34–68, 2³P 22–41, 2¹P 32–57.
  - CMFGEN's populations of this model are not published.
- **Other closures of the formal integral against the Monte Carlo (T1, T3, T4; 3 iterations
  each from H6).**
  - The far-side e.s. rates (`in_nltex_esrates = t`, T1) give FI/MC 1.094.
  - Capping the continuum destruction by the forest and diverting continuum absorption into
    lines (`in_nltex_cdestf`, `in_nltex_cdestmc`, T3) give 1.100, with a near-UV Monte Carlo
    further from CMFGEN (0.67 at 2000–3000 Å, normalized at 5500–5750).
  - Without continuum destruction (`in_nltex_cdest = f`, T4), the ratio is 1.106. The formal
    integral's J at 1000–1200 Å becomes 2–5 times the Monte Carlo's in cells 33–38, against
    1.5–1.8 in H6, and the Monte Carlo at 2000–3000 Å falls to 0.84 of CMFGEN in absolute
    terms.
  - None closes the 10 % excess. The H6 settings stay.
- **Rate-equation line net against the Monte Carlo (T9; interpretation withdrawn).** One Monte
  Carlo iteration and the formal integral from H6, with a per-line dump of the rate terms
  (K = τ_Sob/t, β, β_es, S, J_line, J_es, P_cdest, J_c) in cells 33–39.
  - Rebuilt in escape form, 4πV κ [β(S − J_line) + β_es(S − J_es) + P(S − J_c)], the rate
    equations' net line emission summed over cells 33–39 is 7.9e42 erg/s, against the Monte
    Carlo's 1.37e42 (line emission minus Sobolev and static line absorption).
  - Gross emission agrees (cell 33: 4.46e42 against 4.29e42). The difference is in the
    absorption, 1.75e42 against 3.94e42.
  - This was first read as the Monte Carlo absorbing about 2.5 times too much in the static
    profiles. It is withdrawn: T10 shows the same gap without static profiles, and the
    rebuilt net exceeds what the cells' own thermal balance allows (next item).
  - The drift of a static-line packet is continuous and its own line is excluded from its
    static opacity (`nxt_static_line`), so there is no own-line reabsorption either.
- **Sobolev for every line (T10, `in_nltex_dopmc = 0`, 4 iterations from H6).**
  - Not converged after 4 iterations: emission-weighted median change 0.29, 0.15, 0.12
    (H6: 0.05).
  - FI/MC 1.127 (H6 1.10).
  - Monte Carlo / CMFGEN, absolute (H6): 2000–3000 Å 1.27 (0.97), 3000–3800 0.83 (0.81),
    3800–4500 0.86 (0.91), 4500–5200 0.91 (0.98), 5500–5750 1.17 (1.30), 6000–6200 1.07
    (1.17), 7000–8000 0.87 (0.89), 8000–9000 0.92 (1.03).
  - He I line luminosity / CMFGEN (H6): 5876 0.86 (0.82), 6678 0.80 (0.80), 7065 0.85 (0.86),
    3889 2.42 (2.14), 4471 1.69 (1.49), He II 4686 1.93 (1.76).
  - Cells 33–37 keep their T_e (10.5–11.7 kK, within 1 %) and their Fe⁺ fraction
    (0.005–0.06 against 0.007–0.07). Static profiles are not what keeps the core's iron doubly
    ionized.
  - The escape-form rebuild still gives 4.9e42 in cells 33–39, against 1.57e42 in the Monte
    Carlo. The rate solver's own thermal balance (`output.tebal`) has a collisional net
    cooling of 1.02e42 and external heating of 1.23e42 there. With the continuum the Monte
    Carlo absorbs (~1.4e42), the bound-bound net cannot exceed ~2.5e42. So the rebuild from
    the dumped terms does not represent the solver's rates, and the Monte Carlo's absorption is
    the one the thermal balance needs.
  - Neither local detailed balance (it acts on continuum groups only) nor line overlap (362
    pairs within 150 km/s) accounts for the factor of 2.
- **The solver's own bound-bound net agrees with the Monte Carlo (T12).** From T10's state,
  2 iterations with the rate equations solved in the second. A diagnostic build sums, per
  cell after the solve, hν n_el β [(A + B_ul J_eff) w_u − B_lu J_eff w_l]. It uses the
  solver's solved populations, escape probability and effective J (with the e.s., continuum
  destruction and overlap terms).
  - Cells 33–39: 1.50e42 erg/s against the Monte Carlo's 1.54e42 (per cell 0.91–1.03). All
    cells: 2.38e42 against 2.57e42.
  - Collisional net cooling there is 0.99e42 and external heating 1.23e42.
  - So the rate equations and the Monte Carlo agree on the lines. The 3–6 times larger net of
    the escape-form rebuild (4.98e42 in the same run) is an error of the rebuild from the
    dumped terms, not of the code.
- **Static-line absorption against crowding (T11; H6, 1 iteration, J_b window 2–3 v_D
  instead of 4–6, and a per-line tally of the static absorption).**
  - The narrow window changes the incident intensity by +5 % (median per line; 16–84 %:
    0.86–1.31).
  - Against the escape-form rebuild, the tallied absorption is 1.28 times the rebuilt one for
    lines with no τ > 1 neighbour within 4 v_D on the blue side, rising to 2.25 with 4–7
    neighbours.
  - With T12 this ratio measures the rebuild, not the transport. Overlapping static profiles
    are not treated as a separate problem.
- **The formal integral's own line net (T13, T14; H6, 1 iteration, diagnostic builds).**
  - In the slow cells the formal integral does not use each line's profile. It uses the
    comoving line grid (`in_fi_lgrid`, `substep_grid`), so a tally in `substep_dop` stays
    empty (T13).
  - The tally in `substep_grid` (T14), per merged step of the last e.s. pass: line emission
    minus line absorption with the step's mean intensity, per cell and per grid node. The node
    sums reproduce the per-cell totals exactly.
  - Cells 33–39: formal integral 2.67e42 erg/s against the Monte Carlo's 1.37e42 (×1.95).
    Per cell: 3.0, 2.3, 1.8 and 1.15 in cells 33–36. Cells 37–39 absorb more in the formal
    integral.
  - Gross line emission and absorption are each ~1e48 erg/s in the core, so a net rebuilt
    from J̄ outside the integrator is ill-conditioned.
  - In the same run the formal integral's continuum absorbs 2.01e42, against 1.36e42 in the
    Monte Carlo (1.34–1.86 per cell).
  - The net is mostly ultraviolet: 1.08e42 at 2000–3000 Å, 0.68e42 below 2000 Å.
  - Attributed by emissivity share, the lines involved are Mg II 2796/2803, C II] 2326,
    C II 1036, C III] 1909, He I 3889, Si III] 1892; by element Fe, C, He, Co, Mg.
- **Profile extent (T15).** Cutting the formal integral's profiles at 4 Doppler widths, as the
  Monte Carlo's static profiles, instead of 4.5 changes the core line net by < 0.2 % and L not
  at all.
- **Profile-weighted J̄ per static line (T17).** A Monte Carlo tally of the path-length
  estimator weighted by each static line's profile, the line's own photons apart, against the
  formal integral's J on the line grid. Medians in cells 33–39, J̄/S (Monte Carlo; formal
  integral):

  | τ_Sob | Monte Carlo | formal integral | own-line share of the Monte Carlo J̄ |
  |---|---|---|---|
  | 1–3 | 0.63 | 1.016 | 0.27 |
  | 10–30 | 0.44 | 1.005 | 0.59 |
  | 100–1000 | 0.33 | 1.001 | 0.92 |
  | > 1000 | 0.20 | 1.000 | 0.99 |

  - The formal integral's J̄ sits on the source function, as complete redistribution through
    a thick profile requires.
  - The Monte Carlo's is far below it, and mostly the line's own photons streaming through its
    profile unabsorbed. That is by construction (`in_nltex_dopmc`): a packet does not see its
    own line's static profile, and the line's trapping is the macro-atom's Sobolev escape. The
    rate equations use the same escape, so the Monte Carlo and the rate solver agree (T12).
  - Photons from other lines and the continuum give J̄/S ≈ 0.001–0.04 in the thick lines,
    near the rates' J_b/S.
  - So the line-net difference is the formal integral's own-line escape (complete
    redistribution over Doppler profiles) against the Sobolev escape of the rate equations and
    the Monte Carlo.
- **The emergent excess does not depend on the line mode (T18, T19).** Formal integral L over
  Monte Carlo L (2.203e42) from H6:

  | formal integral | FI/MC |
  |---|---|
  | Doppler profiles, iterated e.s. (`in_fi_nes` 12; T14) | 1.100 |
  | Doppler profiles, trapped-photon e.s. (`in_fi_nes` 0; T19) | 1.132 |
  | Sobolev resonances, trapped-photon e.s. (`in_fi_doppler = f`; T18) | 1.142 |

  - The Sobolev formal integral uses the same own-line escape as the rate equations and the
    Monte Carlo and is still 14 % brighter.
  - He I line luminosity over CMFGEN's (T14, T19, T18): 5876 0.82, 0.82, 0.82; 7065 0.86,
    0.85, 0.85; 6678 0.80, 0.57, 0.46; 3889 2.14, 2.54, 2.33; 4471 1.49, 1.58, 1.55;
    He II 4686 1.76, 1.56, 1.49.
  - Formal integral over CMFGEN at 2000–3000 Å: 1.07, 1.19, 1.31; the optical bands differ by
    ±0.02.
- **Status of the formal integral against the Monte Carlo in the Ibn twin.**
  - The formal integral exceeds the Monte Carlo by 10–14 % in L in every mode.
  - The line-net difference is real and comes from the transport's construction: Sobolev
    against complete-redistribution own-line escape.
  - The emergent excess is common to all modes. The leading suspect is the formal integral's
    continuum absorption, 1.5 times the Monte Carlo's in cells 33–39.
  - The Monte Carlo bands stay the primary comparison with CMFGEN for this model.
  - A non-Sobolev own-line escape for the slow cells, from the formal integral's per-line net
    or an analytic Sobolev-to-static table, would change the line nets. It would not by itself
    close the emergent excess. It is not implemented.
- **The Ibn regression record is H6 (`ibn_H6`, replaces `ibn_V3`).** V3 was not converged; the
  record is the FI-only rerun of the H6 state, within 0.1 % of H6's in-run formal integral. Against
  `ibn_V3`: 3700–4500 Å +4.3 %, L(3500–10000 Å) +6.8 %, Ca II 8500 EW 42 → 28 Å. The L and blue
  rise are the open formal-integral excess (the Monte Carlo L(3500–10000 Å) falls 3.4 % from V3_4
  to H6). The Ca II change is the metric's left continuum window, inside a blend; the line window's
  flux changes by −1.5 %. `Tools/regress/README.md` keeps H6's Monte Carlo bands beside the record,
  so that a fix of the formal-integral excess is checked against them.
- **The slow-cell test on the flow's velocity scale does not help (DH1, negative).**
  - DH1: H6 with `in_nltex_dophom = t`, 8 iterations from the H6 state.
  - Band ratios to CMFGEN (absolute), H6 → DH1:
    - Monte Carlo: 2000–3000 Å 0.95 → 1.34, 5500–5750 Å 1.30 → 1.15, 6000–6200 Å 1.17 → 1.03.
    - Formal integral: 2000–3000 Å 1.07 → 1.34, 5500–5750 Å 1.31 → 1.29, 6000–6200 Å 1.17 → 1.15.
  - The Fe II troughs at 5520–5800 and 5920–6040 Å are unchanged: formal integral over CMFGEN
    1.27–1.60 in 40 Å bins.
  - He I 3889 2.14 → 2.73 and He II 4686 1.76 → 2.11 of CMFGEN's luminosity.
  - The shell ionizes further: Fe II 0.71 → 0.66, Ca II 0.037 → 0.005, T up by 150–250 K in cells
    33–39. Ca II 8500's emission is lost (EW 27.9 → −6.2 Å).
  - The populations do not converge: the NLTE median change per solve plateaus at 0.11–0.16
    (tolerance 0.02).
  - Both Ibn checks fail. H6 stays the recipe.
- **Replacing the J at 912–1500 Å too changes little (N2).**
  - N2: H6 with the formal-integral J replacement extended to 912–4000 Å
    (`in_nltex_fij2wl1 = 912`), 4 iterations from the H6 state. That closes the one UV band
    where H6's populations keep the Monte Carlo J (see below).
  - Bands over CMFGEN change by 1–4 %. Formal integral, H6 → N2: 2000–3000 Å 1.07 → 1.12,
    5500–5750 Å 1.31 → 1.30, 6000–6200 Å 1.17 → 1.16.
  - The Fe II troughs drop by 1–2 %, to 1.23–1.62 of CMFGEN in 40 Å bins.
  - The Mg II 2800 region rises by 4–9 % (2750–2900 Å).
  - Ionization: Fe II 0.712 → 0.707, Mg II 0.550 → 0.543, Ca II 0.037 → 0.020. Ca II 8500's EW
    falls 27.9 → 17.6 Å, the only failing check. Ca II is a trace ion in the shell (2–4 % of
    Ca), so it reacts strongly to the 912–1500 Å J. It is the model's one fragile diagnostic.
  - Neither the Lyman-continuum population loop nor the Monte Carlo J at 912–1500 Å drives
    the Fe II excess.
- **The formal integral's Sobolev transport is correct.**
  - Test: a separate fixed-emissivity Monte Carlo (not in the repository) on the formal
    integral's own input: the opacities, emissivities, line K and source functions and the inner
    boundary, dumped per cell. It uses Sobolev resonances and Thomson scattering with
    first-order Doppler shifts. It agrees with analytic slabs to 0.3–0.9 %.
  - On the H6 state (T20, `in_fi_doppler = f`), the code's J over the test's, cells 17–60:
    1500–2000 Å 0.99–1.01, 2000–3000 Å 0.98–1.01, 3000–10000 Å 0.98–0.99, 10000–25000 Å
    0.96–0.98.
  - Escaping L agrees within 0.4 %.
- **The static-profile Monte Carlo is low in the UV inside the shell.**
  - Setup: one Monte Carlo iteration on the H6 populations without the formal-integral J
    replacement (`in_nltex_fij = 0`, fij2 off). T21 uses Sobolev resonances everywhere
    (`in_nltex_dopmc = 0`), T22 static profiles in the slow cells (`in_nltex_dopmc = 2`, as H6).
  - Band J over the Sobolev formal integral's (T20), same populations:

    | cell | Doppler FI (H6) 1500–2000 / 2000–3000 Å | static MC (T22) | Sobolev MC (T21) |
    |---|---|---|---|
    | 23 | 1.07 / 1.03 | 0.52 / 0.51 | 1.14 / 1.13 |
    | 27 | 0.94 / 0.98 | 0.38 / 0.31 | 1.13 / 1.09 |
    | 29 | 0.85 / 0.95 | 0.34 / 0.25 | 1.09 / 1.04 |
    | 31 | 0.82 / 0.97 | 0.31 / 0.23 | 0.90 / 0.87 |

  - Above 5000 Å all four agree within about 5 %.
  - The formal integral with Doppler profiles is an exact formal solution with Gaussian static
    profiles. The static Monte Carlo sits at 0.24–0.70 of it in cells 21–35, with the deficit
    deepest in cells 27–31.
  - The Monte Carlo's line emission (macro-atom) and the formal integral's (fixed S) differ by
    only ±15 % at 1500–3000 Å in the Sobolev pair. They cannot explain a factor of 2–4.
- **The profile cut is excluded (T24).**
  - T24 is T22 with the static profiles extended from 4 to 6 Doppler widths (`nxt_dopx`), as a
    diagnostic build.
  - J changes by ≤ 4 % at 1500–3000 Å in cells 21–39.
  - The cut is thin in the formal integral too: 4.5 widths, τ(4.5) ≈ 0.8 for τ₀ ≈ 5e8.
- **A fixed-emissivity static reference does not work here.**
  - Gross static-line emission in the shell is about 7e48 erg s⁻¹ against a net escape of a few
    1e42. A Monte Carlo that absorbs explicitly needs importance weights up to about τ₀.
  - It passes static slabs to τ₀ = 1e9 (within 1 %, once its profiles extend to
    τ₀ e^(−x²) = 1e-3). With the H6 velocities scaled ×20, where static profiles must reproduce
    Sobolev, it is wrong by orders of magnitude.
  - A static reference needs a net-emission or exact comoving-frame solution.
- **Static absorptions are not over-destroyed (T25, T26; energy-flow tally).**
  - Hypothesis from the code: a packet absorbed in a static profile activates the macro-atom
    (`transport11.f90`, `d == dlin`), whose branching uses the Sobolev escape β of the rates.
    β ≈ 1e-9 for Mg II 2796 in cell 31, so if the explicit static transport absorbed a photon
    again at every core it met, trapping would be counted twice.
  - Test: a diagnostic build (not committed) tallies, per cell, the energy of every UV line
    absorption (< 3000 Å) and where the macro-atom sends it. T25 repeats T22 (static) and T26
    repeats T21 (Sobolev); T25's spectrum is identical to T22's.
  - UV energy absorbed in lines, then the fractions re-emitted in the same line / elsewhere
    below 3000 Å / at or above 3000 Å (none killed):

    | cell | static (T25) | Sobolev (T26) |
    |---|---|---|
    | 23 | 2.43e41: 0.018 / 0.668 / 0.314 | 2.71e41: 0.020 / 0.687 / 0.293 |
    | 27 | 4.74e41: 0.010 / 0.530 / 0.460 | 5.33e41: 0.012 / 0.567 / 0.421 |
    | 29 | 7.56e41: 0.008 / 0.537 / 0.455 | 8.23e41: 0.011 / 0.572 / 0.417 |
    | 31 | 1.84e42: 0.008 / 0.629 / 0.363 | 1.69e42: 0.010 / 0.652 / 0.338 |
    | 33 | 3.50e42: 0.013 / 0.862 / 0.124 | 2.20e42: 0.015 / 0.859 / 0.126 |
    | 35 | 2.10e42: 0.018 / 0.904 / 0.077 | 1.48e42: 0.021 / 0.896 / 0.083 |

  - The UV energy absorbed per cell and its branching agree within about 10 %, so the two
    modes move the same UV energy into the red. Re-emitting the static lines at the full A_ul
    (β = 1) is not indicated. It would also break the agreement of the macro-atom with the rate
    equations, which use the Sobolev escape with an incident intensity J_b tallied 4–6 Doppler
    widths outside the profile (`nxt_static_tally`).
  - So the 2–4× lower J of the static Monte Carlo in the shell, at the same energy flow, is the
    path-length estimator's: static packets are absorbed in the wings of the overlapping line
    forest after shorter flights. It says where the photons are, not how many are destroyed.
- **What reaches the observables.**
  - Emergent Monte Carlo bands over CMFGEN, static (T22) against Sobolev (T21): 1500–2000 Å
    1.32 / 1.61, 2000–3000 Å 0.94 / 1.17, 3000–3800 Å 0.86 / 0.87, 3800–4500 Å 0.92 / 0.88,
    5500–5750 Å 1.29 / 1.20, 6000–6200 Å 1.16 / 1.08, 7300–7500 Å 1.01 / 0.98. L is the same.
  - The choice of line transport in the slow cells is a systematic of about 20 % in the
    emergent UV and 7–8 % in the Fe II optical bands, on the same populations.
  - H6's populations do not see the static Monte Carlo's J for most UV lines. With
    `in_nltex_fij = 1` and `in_nltex_fij2` at 1500–4000 Å, the formal integral (Doppler
    profiles) replaces the group J and the lines' J_b at 5–912 Å and 1500–4000 Å (`fij_band`;
    H6 replaced 6.95e6 line-cells at 1500–4000 Å).
  - The lines and the continua at 912–1500 Å keep the Monte Carlo J. There the static
    Monte Carlo is at 0.38–0.74 of the Doppler formal integral in cells 21–35.
  - Replacing that band too (N2, above) moves the bands by 1–4 %.
  - The X30 static cells (dopz 1) need the same check of which bands the formal integral
    replaces.
- **Against the observed spectra, the Fe II troughs are not a defect, and of He I only 3889 is
  clearly wrong.**
  - Shape comparison, not a fit. Each spectrum, observed or model, is normalised to its own
    mean flux; line EWs are measured over a linear pseudo-continuum (R = 600, Milky Way
    reddening only; data not committed). Models: CMFGEN he4p0 and H6's formal integral.
  - Epochs: Dessart et al. (2022) fit SN 2006jc at +14 d after maximum (MJD 54008) with a CDS at
    2e15 cm and 6e42 erg s⁻¹, and at +54.6 d with 6e15 cm and 2e42 erg s⁻¹. The twin's 3e15 cm and
    2e42 erg s⁻¹ lies between them, at about +24 d by radius.
  - SN 2006jc's He I lines grow steadily over that interval:

    | EW (Å) | CMFGEN | H6 | +14 d | +24.5 d | +30.6 d | +54.6 d |
    |---|---|---|---|---|---|---|
    | 5876 | 262 | 145 | 54 | 147 | 223 | 382 |
    | 6678 | 52 | 30 | −5 | 34 | 63 | 103 |
    | 7065 | 139 | 111 | 39 | 114 | 187 | 354 |
    | 4471 | 23 | 18 | 22 | 6 | 5 | 5 |
    | 3889 | 20 | 91 | 12 | −4 | −3 | 5 |

  - At +24.5 d, H6's 5876, 6678 and 7065 match SN 2006jc within 2–12 %. CMFGEN's match about +30 d.
    The red He I lines are not a clear defect of either code: the result depends on the epoch.
  - He I 3889 is far too strong in H6 at every epoch, at 91 Å against ≤ 12 Å observed. CMFGEN's
    is 20 Å. Dessart et al. note that their model also predicts 3889, which is not observed,
    and suggest Fe II blanketing with mixing.
  - He I 4471 is too strong in both codes after +14 d.
  - Fe II troughs at 5640–5760 Å, flux over the 5400–6300 Å mean:
    - CMFGEN 0.51–0.64 and H6 0.62–0.70.
    - SN 2006jc 0.67–0.83 at +24.5 d, 0.63–0.81 at +30.6 d and 0.55–0.77 at +54.6 d.
    - SN 2011hw (+13 d) 0.70–0.86. SN 2010al (+15 d) shows no troughs.
    - So the observed troughs are no deeper than H6's, and CMFGEN's are deeper than the data.
      H6's excess over CMFGEN (1.23–1.62 in absolute flux) is not a defect against the
      observations.
  - No usable UV spectra exist locally for Mg II 2800: the SN 2010al STIS near-UV files have no
    wavelength scale.
- **He I 3889 is set by the radiation field fed back into the rates, not by the He I rate balance.**
  - Runs from the H6 state:
    - T27: formal integral only.
    - T28–T31: `SL_LINEDUMP` (cell, He, s_l, s_u).
    - T32: H6 with the 1500–4000 Å formal-integral J in the rates turned off (`in_nltex_fij2wl2 = 0`),
      `in_nltex_fij` kept, 3 iterations.
    - A warm start (`in_nltex_init`) skips the NLTE solve in iteration 1 (nltextrmod.f90,
      `nxt_warm .and. it==1`). A 1-iteration warm run therefore solves nothing and dumps nothing,
      and a line dump needs `in_niter` ≥ 2.
    - `in_fi = f` drops only the final spectrum. `in_nltex_fij`/`fij2` still run the formal solution
      every iteration.
  - Where the lines form (T27, net line emission on the comoving line grid, c33–39): 3889, 4471,
    5876, 6678, 7065 and 10830 all emit throughout the shell, 70–80 % of it from c34–37 (T_e
    9.3–11.8 kK, peak c35–36).
    - Against the formal integral's in-line J averaged over ±30 km/s, S/J̄ is 1.6–2.0. That J̄ is
      diluted by the wings and by blends, so it is not the J of the rates.
  - The J the rates use, cell 35 (T 11.5 kK; J and S in erg cm⁻² s⁻¹ Hz⁻¹ sr⁻¹):

    | line | β_Sob | S | J_inc | J_group | B(T_e) | S/J_inc |
    |---|---|---|---|---|---|---|
    | 3889 | 1.1e-2 | 1.60e-4 | 1.32e-4 | 8.8e-5 | 2.8e-4 | 1.21 |
    | 10830 | 6.3e-4 | 1.13e-4 | 1.15e-5 | 1.5e-5 | 1.4e-4 | 9.8 |

    In cell 39, 3889 has S/J_inc 1.13. So 3889 sits near detailed balance: its net radiative rate
    is about 4 % of the throughput of 3³P. A ~20 % change in J_inc or S flips it between emission
    and absorption.
  - 3³P budget, cell 35 (per He atom; in = out = 2.1e-4 s⁻¹):
    - In: recombination from He II 42 %, absorption in 3889 from 2³S 20 %, collisional exchange
      with 3³D 17 %, cascades from n ≥ 4 16 %. Electron collisions from 2³S give 0.06 %.
    - Out: photoionization (edge 7845 Å) 38 %, 3889 25 %, to 3³D 20 %, to 3³S 8 %.
  - 2³S budget, cell 35:
    - In: recombination 33 %, the 3889 cascade 25 %, the 10830 cascade 24 %, higher ³P 17 %,
      collisions with the singlets about 1 %.
    - Out: photoionization (edge 2600 Å) 57 %, 3889 up 20 %, 10830 up 9 %.
    - No Penning or charge-exchange sink enters the solve.
    - So both levels are set by recombination against photoionization, that is by n_e n(He II)
      and by J below 7845 Å and 2600 Å.
  - CMFGEN at a shared state (`cmfs3_clean`: one CMFGEN iteration at fixed T from SuperLite run C,
    same structure). HeIOUT against HeI_IN, interpolated in log r, populations after / before:
    - Where 3889 forms (r 3.00–3.08e15 cm, 9.7–12.2 kK, ≈ cells 34–36), n(3³P)/n(2³S) is
      1.04–1.10: CMFGEN's own rates raise S(3889) slightly, they do not lower it.
    - In the dense shell CMFGEN lowers n(2³S) by 13–24 % and raises He II by 11–20 %.
    - In the cooler edge (7.4–7.9 kK, ≈ cells 39–40) n(3³P)/n(2³S) is 0.84–0.89.
    - This is one unconverged iteration from an older state, so it gives a direction only. It
      gives no sign that SuperLite's He I rate balance over-excites 3³P.
  - The formal-integral J feedback (T32 against H6; T29, one more solve with the feedback on, as
    the drift control):

    | core emission (continuum × 1000 km/s) | CMFGEN | H6 | T32 |
    |---|---|---|---|
    | 3889 | 1.86 | 2.55 | 1.93 |
    | 4471 | 0.81 | 1.05 | 0.85 |
    | 5876 | 8.24 | 4.21 | 4.20 |
    | 7065 | 4.24 | 3.09 | 3.31 |
    | 6678 | 1.97 | 1.15 | 1.46 |
    | 10830 | 5.97 | 4.28 | 3.61 |

    - Without the feedback, n(2³S) is 1.2–2.8 times H6's in c31–40 (less photoionization below
      2600 Å), and n(3³P)/n(2³S) is 0.46–0.66 of H6's, so S(3889) falls.
    - In T29 that ratio moves by only 1–3 %, so the T32 change is the feedback, not drift.
    - 3889/5876 goes from 0.61 to 0.46 (CMFGEN 0.23). 3889 and 4471 reach CMFGEN's; 5876 does not
      move.
  - T32 is not a fix.
    - The J it uses in the rates is the static-MC tally, in cell 35 1.2e-5 for 3889: a tenth of
      the formal integral's and a quarter of the MC's own group J. That is the in-shell deficit of
      T22 (band J 0.24–0.70 of the Doppler formal integral's at 1500–3000 Å, cells 21–35).
    - After 2 solves it is not converged (median change 0.29 → 0.11; 0.33 in the emitting cells
      28–37).
  - Energy: the formal integral against the MC of the same state (1000–25000 Å):

    | | MC | FI | FI/MC | FI/L_bol |
    |---|---|---|---|---|
    | H6 (feedback on) | 2.203e42 | 2.423e42 | 1.100 | 1.055 |
    | T32 (feedback off) | 2.190e42 | 2.083e42 | 0.951 | 0.907 |

    - The MC conserves the luminosity in both (0.994 of in_L_bol overall).
    - In H6 the formal integral's excess is 18–28 % on the He I lines against 0–13 % in the
      continuum beside them. Its ∫J/MC (`output.fi_jes`) peaks at 1.06–1.07 in c34–38, where He I
      forms.
    - In H6, 60 % of the excess is in the first pass (+6 %) and the scattering passes add +3.7 %.
      There is no trapped-photon term (`in_nltex_esrates = f`, `in_fi_nes = 12`).
    - The excess changes sign with the J the populations were solved with, so it is not a fixed
      property of the formal integral's ray path. Each population set is consistent only with the
      J it was solved with.
  - T_e balance (H6 `output.tebal`): T_e is within 0.15 % of the root in c30–42.
    - Cell 33 lies above it (−16 K, net cooling 1.1 % of the heating). Cells 34–42 lie below it
      (+2 to +7 K, net heating 0.1–2.8 %).
    - The largest single collisional term is 3×10³–10⁵ times the net, so these offsets are a few
      per cent of the local emission, with mixed signs. Summed over c33–39 the net is about +0.04 %.
    - H6 carries no uniform T_e offset of the kind that makes the formal integral over-emit
      everywhere.
  - Open: which J below 4000 Å is right in the shell.
    - The MC J conserves the luminosity by tally (T25/T26), and the formal-integral J gives more
      than L_bol in H6. So the burden of proof is on the formal-integral J.
    - But the static-MC J deficit in the shell needs its own explanation before it is trusted;
      tally resolution in the narrow shell cells is one candidate.

### 4.10 Icn twin D22U12N: the shell's temperature was pinned by the root search

(`Runs/iin_day20/D22U12N/README.md`, U12T; branch csm-icn.) At the U12g state CMFGEN's GENCOOL (one
fixed-T lambda iteration from U12g's departure coefficients, every stage matched within ~3 % by
`dc_fix_ionization.py`) and SuperLite's `te_terms` agree on the net collisional cooling of the dense
shell: Fe, Co and Ni (90 % of it) within 0–20 % in cells 29, 33 and 35, in total 1.5/1.3, 7.1/6.7,
4.9/5.1 ×10⁻⁴ erg/s/cm³. Both cool the shell about five times faster than it is heated, so U12g was not
in thermal balance although its T had stopped moving.

The cause was in `te_balance`. After its first evaluation it re-solves only the elements whose terms
are at least 1 % of the cell's, and it counted each element's net collisional term. An element in
collisional balance at the old T (net term small, gross exchange large; here sulfur) was held at its
old populations, and off the old T those populations gave a collisional term that swung by ~10² times
the heating within a few per cent of T (cell 33: −1.3e-2 erg/s/cm³ at 6.2 kK; +7.1e-4 at T_old and
−1.2e-4 at 1.5 % below). The root stayed at the old temperature whatever the heating. Now the gross
collisional exchange counts, against the non-collisional terms (LTE opacity, photoionization,
recombination, Compton, external heating). `SL_TESCAN` lists the re-solved elements per trial.

Effect: Icn shell (cells 29–37) 950–1300 K cooler in 6 iterations (cell 33 8370 → 7060 K), the Fe group
and Mg recombine (cell 33 Fe III 0.59 → 0.23, Mg III 0.80 → 0.28), O I triples. Against CMFGEN's
he12p0 (peak over the local continuum, R = 300): 4650 1.97 → 1.69 (CMFGEN 1.25), O I 7774 1.48 → 1.64
(2.00), O I 8446 1.36 → 1.40 (1.80), 9234 1.27 → 1.46 (2.68), C II 7234 1.72 → 1.57 (2.98); every band
from 3500 to 9500 Å closer to CMFGEN or unchanged (4000–4500 Å 0.69 → 0.79 of CMFGEN). In the Ibn twin
D22SCoNi the old code held 7–10 elements per cell, but the roots move only +0.2 to +3 % (heating
dominates there). The IIn model D16A20H holds its temperatures fixed (`in_tesolve = f`) and is
unaffected.

Test: `Tests/unit/test_tebal.f90` case 4 (with He atoms), a dense He-rich cell (He/H = 30, n_H = 1e13) in a
dilute 5e4 K field from 1e4 K: the full balance (every element re-solved) has one root, at 34 kK. With
the net-term selection hydrogen was held and `te_balance` returned 13.0 kK, where the full balance is off
by 98 % of its terms (the test fails); now 34.2 kK, 0.4 % (passes). Cost: one T update re-solves nearly
every element (held: Na, and Ca in some cells); 645 s against 628 s for two iterations of D22SCoNi and
413 against 387 s per Icn iteration (+5–7 %), so the selection stays (a full re-solve would cost about
the same). The luminosity is unchanged: L_out/L_bol 0.993 (Ibn) and 0.990 (Icn) with either code.

Affected before the fix: every run with `in_tesolve = t`, i.e. all the Ibn and Icn twins (D22S…,
D22U…, IBN…, ICN; §4.9 and the D22* READMEs, including the early-epoch E06 series), the IIn models A4,
A7, C14, C14H (§4.3 and the iin_day20 README), the CMFGEN wind benchmark with T from the thermal
balance (`cmf_hhe_teS`, §4.4) and StaNdaRT toy01 (§4.5). The size of the error depends on how far
the held elements were from collisional balance at the cell's T: large in the dense, weakly heated
Icn shell (~1000 K), small in the Ibn twin (roots +0.2 to +3 %). Runs with `in_tesolve = f` (D16A20*,
D22SCrT, D22UCMF, D22UT9/10, ζ Pup with fixed T) are unaffected.

The O II → O III ionization that is 5–8 times CMFGEN's at this state is the non-thermal ionization (76–82 %
of it in the shell), which that CMFGEN run did not include; photoionization and recombination agree
within 1.5 and 0.8 (README).

**Where C II 6580 and O I 8446 form (E06f, 12 iterations with `in_nltex_cdestf` + `in_nltex_cdestmc`).** Both lines come from the dense shell. About 90 % of the emission comes from cells 30–41, peaking at 36–40, and none from the outer cells 52–80. There T_e is 12.5–14 kK and n_e is 1.5e10–1.1e11 cm⁻³. The excited levels are close to LTE relative to their ion's ground state (b = 1.5–2.8), and S/J is 3–5 against a diluted J (W ≈ 0.1–0.35). n(C III)/n(C II) is 0.6–0.8 times the Saha value at the local T_e in cells 30–42, with ground-state statistical weights. Only beyond cell 43 does photoionization push the ratio above Saha. So in the emitting shell the ionization and excitation are collisional, near LTE. The lines' strength (EW 44 and 28 Å, against 1–6.5 and ±5 Å observed) is set by the shell's density and T_e, not by the shock's EUV. That EUV is absorbed in the shell from the inside (J at 504–912 Å falls ×25 from cell 33 to 41). The 60 % of the injection deposited outside cell 52 does not reach the shell. No converged CMFGEN structure (T_e, n_e, ionization against depth) is available for the Icn shell. Dessart et al. (2022) publish spectra only, and `cmf_u12t` is one CMFGEN iteration at SuperLite's own state. So these numbers have no direct CMFGEN check.

**Formal-integral recipe of the Icn record and its residual against the Monte Carlo (E06f).** The Icn
records (`icn_E06f`, `icn_D22U12S`) are FI-only spectra with 12 electron-scattering passes on the
saved state (`in_fi_only`, `in_fi_nes = 12`, `in_fi_nesdv = 60`, 10 km/s, 1000–25000 Å). On E06f
(c2 state) the Monte Carlo spectrum of the last 3 iterations gives 1.568, 1.273, 0.667, 0.523, 0.347
in the five bands of the regression record (spread ≤ 0.011). The 12-pass formal integral matches the
blue bands within 0.02 but is 0.05–0.07 low in the three red bands, a deficit not yet explained. The
passes are converged: the last ones change L by ~0.1 %, and 20 passes would move the bands by ≤ 0.01.
Without the passes (`in_fi_nes = 0`, the scattering emissivity of the Monte Carlo J) 3700–4500 Å is
2.10, 35 % above the Monte Carlo. The former record `icn_E06u` was probably made without the passes;
its inputs are lost, so this is unverified. With the passes and `in_nltex_tecdest`, C II 6580 is
63.7 Å and O I 8446 27.0 Å, against 1.5 and −1.2 Å in `icn_E06u`. That state was not converged:
E06r, the same structure with `in_nltex_fij = 1`, also gives C II ≈ 65 Å.

The recipe is validated against the Monte Carlo per model class, not assumed. The SN 2010jl twin
X30 (fixed T, `in_lumg_tkill`; `slsn_X30`) is recorded without the passes by design. Against its
Monte Carlo (last 4 iterations: 1.813, 1.468, 0.816, 0.459, 0.316, scatter ~0.03 in the blue) the
formal integral without the passes is within 1σ in every band (L 1.014 of the Monte Carlo), and with
12 passes 3700–4500 Å is 0.11 low (~3.5σ, L 1.072). Its line EWs depend strongly on the recipe
(without/with the passes: Hα 158.5/131.0, Hβ 48.5/32.6, He I 5876 9.5/3.0, He II 4686 4.3/1.7,
C III 4650 10.9/0.4 Å). The Monte Carlo spectrum is too coarse to choose between them, so this is an
unvalidated systematic of the formal integral for the hybrid models.

**The shell's T_e with `in_nltex_cdestf` + `in_nltex_cdestmc` + `in_nltex_tecdest` converges slowly
(E06f).** From the 12-iteration state above, 25 more iterations (21 T_e updates: 10 with the default
damped step, 11 with `in_te_secant`) lower T_e in every shell cell. Between the start and the end,
cell 34 goes 15.64 → 14.22 kK, cell 38 13.34 → 12.40, cell 41 12.14 → 10.37 and cell 43
11.02 → 9.53. The drift is
0.3–0.5 % per iteration and still falling at the end. At every update the thermal-balance root R
lies below T_old, mostly by 0.5–1 %. No cell's R − T changed sign, except cell 43 once by +1 K.
The secant step mostly stays at its 0.5 fallback because g = d ln R/d ln T ≈ 1: the root moves down with T as fast as T does. It is not a
thermal instability. Split per ion (cells 39–41), the collisional cooling of every major coolant
falls as the shell cools: S III, C III, Si III, Co III and O II by 30–75 %, Mg II by 27 %; Co II,
Fe II and S II stay flat. C II is a net collisional heater in cells 39–40, and O I is not among the
ten largest terms. Total collisional cooling falls by 33–76 %. Photoionization heating and
recombination cooling cancel to 2 %, and the remainder is free-free plus collisional cooling. The
LTE-opacity term (`te_terms` terms(1)) is 97–99 % free-free (C, O, He and Ne ions), plus 1–3 %
from the lines of the NLTE ions above their model atoms. There is no LTE bound-free and no line of a
non-NLTE element, since every element present has a model atom; so nothing is counted twice. A scan
of the balance function at the J of one iteration (`SL_TESCAN`, cells 34–43, T_old × 0.74–1.35,
populations re-solved at each T) finds exactly one root per cell, 0–0.6 % below T_old. It is stable
(net heating below it), with no second, cooler root down to 7.7–10.5 kK. So at fixed J the cell's
balance is unique and near the current T, and the drift is the feedback of the Monte Carlo J. Each
step down in T lowers the next iteration's photoionization heating by about as much, which is
physical but slow. The formal-integral spectrum (the record recipe) moves steadily with the drift.
After the first 6 of the 25 iterations, against the end: 3700–4500 Å 1.93 → 2.08 over 5300–5900 Å; C III 4650
−4.2 → −4.7, C III 5696 5.5 → −0.6, C II 6580 42.6 → 31.1, O I 8446 23.4 → 15.6 Å; L(3500–10000 Å)
6.19 → 6.11 ×10⁴² erg/s. Observed (2019hgp +9 d / 2021csp +14 d): blue 2.02 / 1.80, C III 4650 −4.6
/ 5.3, C II 1.0 / 6.5, O I 8446 4.6 / −4.8 Å. The blue band and C III approach the observations, but
C II and O I remain 5–30 and ~3 times too strong. They are still falling, so these values are upper
bounds for this option set. The options are not defaults. The `icn_E06f` record (defaults with
`in_nltex_tecdest`) is converged by its own criterion and is not affected.

**Formal integral against the Monte Carlo per band: where the FI excess comes from (Icn control state
`ctl_S3`, nes 12).** Over 1000–25000 Å the formal integral (FI) gives 1.076 of the Monte Carlo L of
the same state. Per band (912, 2, 3, 4, 5, 5.5, 6.1, 7, 10–25 kÅ) the ratio is 0.92, 0.95, 1.09,
1.14, 1.16, 1.14, 1.10, 1.08, 1.12, so the excess is in the optical and near-IR. The relaxed
`clf_S3d` state gives 1.048. Its regression metrics are 2.096, 1.401, 0.722, 0.544, 0.399, and C II 6580
is 1.7 Å, O I 7774 −6.6 Å and O I 8446 5.4 Å. Against `icn_E06f` every metric fails `regress_analogs.py check`, as `ctl_S3fi` does too. This is a
change of model, not a regression, and the record is not replaced. The diagnostic `output.fi_jes`
(per cell, ∫J dν of the last pass over the Monte Carlo's) gives 1.08, 1.05 and 1.03 in cells 35, 41 and 55 of
`clf_S3d`.

*Established: the excess builds up inside the electron-scattering passes.* Pass 1 uses the Monte
Carlo J as the scattering source, and its L (9.41e42 erg/s) is 0.996 of the Monte Carlo
(9.45e42). Passes 2–12 raise it monotonically to 1.018e43 (+8 %): about 1 % per pass at first,
with steps of +2.5 % and +0.2 % after the two Ng accelerations, and 0.03 % per pass at the end
(largest change of a cell's J 4e-4). So the passes have converged, and the FI−MC difference is the
self-consistent J of the passes rising above the Monte Carlo's. It does so mainly in cells 30–37
(per-cell J_FI/J_MC 1.10–1.23). Pass 1 cannot show such an excess, because its scattering source
σJ_MC is fixed: photons emitted in excess at high τ_es are absorbed by the electrons and not
re-emitted.

*Ruled out.*
- The scattering by the LTE lines (`grd_capsc`), which the FI re-emits with the Monte Carlo J. With that
  term on the J of the passes (scratch build, `SL_FICAPSC`), the FI becomes 0.4–2.3 % brighter in
  3–10 kÅ, widening the gap. Its gross change Σ capsc (J_FI − J_MC) 4πV is +6e42 erg/s (ratio
  1.06–1.17 per band, again cells 31–36), and only about a tenth of it escapes.
- The frequency redistribution of the electron scattering. The Monte Carlo scatters off thermal
  electrons (`in_thm_thermal`; `in_nltex_esrates` is off, so `nxt_esfar`/`kskip` are inactive). The
  passes redistribute their scattering emissivity with the same thermal kernel (`es_kernel`), and
  `etrap`/`rescat` enter only with `in_fi_nes = 0`.
- The NLTE line resonances. Both use the Sobolev depth K/|Q(μ)| per ray (the Monte Carlo with a
  floor of 1e-3 max(|dv/dr|, v/r) on Q).
- The FI's 10 km/s grid (code reading).
- The line emission of the FI against the continuum destruction of the Monte Carlo
  (`in_nltex_cdestmc`). The FI emits χβS, and the Monte Carlo's line de-activations escape with the
  share β/(β+P), so both emit the β channel. The P channel goes into the continuum in both: through
  `nxt_pdest` in the Monte Carlo, and through the thermal and bound-free emissivity of the state in
  the FI.

*Withdrawn: the line/continuum split.* An attempt to separate the line and continuum parts by
masking the NLTE lines in the FI ran in two modes. Mode 1 sets the line source to 0, leaving pure
absorbers. Mode 0 removes the lines. Each was compared with the Monte Carlo's channels by last
emission (scratch build `SL_EMION`). It is not reliable, for three reasons.
1. The masked FI still re-emits the unmasked Monte Carlo J (line light included) through σJ_MC at
   `in_fi_nes = 0`. With mode 0, the lines-removed FI is 1.07–6.7 times brighter than with 12
   passes.
2. It also re-emits that light through capsc·J_MC at any nes.
3. With the passes, it starts from J_MC and converges slowly at this τ_es. After 12 passes the
   masked L still falls by 2.3 % per pass (6.4e42 → 2.0e42), and the lines-removed L by 0.4 % per
   pass.

So the masked continuum transmissions T_FI (0.27–0.52 over 5–10 kÅ with `SL_FICAPSC`) are upper
bounds. The Monte Carlo's continuum transmission, 0.6–0.85 of them, does not show that the Monte
Carlo blankets more. The per-element mask (He, C, O) differences are affected the same way.

*Lead, not established.* The energy balance per cell with the Monte Carlo J (`output.fi_ebal`,
scratch `SL_FIDUMP`) puts the lines' net β-channel emission 4πVχβ(S − J_b) at 5.7–7.5 % of their
gross emission in exactly cells 30–37, against ±1–2 % elsewhere. J_b is the rates' own resonance
estimator, `nxt_jb`. The cell totals leave out the P channel, so they do not close against
`grd_emit` and cannot be read as an energy error. Untested is whether the damping of the populations
between iterations leaves S out of step with the last J_b.

*Test across classes.* The mechanism needs a source in excess of the Monte Carlo's J where τ_es
traps it, so it should vanish where either is small. The FI/MC ratio is about 0.98 and flat in the
Ibn twin, and flat or bluer in the IIn D16A40 and D16A02D, while the Icn control state and IIn
D16A20H are red-heavy. Since pass 1 matches the Monte Carlo, the growth L(last pass)/L(pass 1) − 1
should track FI/MC − 1 class by class, and the excess should sit in the cells with high τ_es and a
large (S − J_b)/S. The growth is 1.08 for `ctl_S3fi` and 1.06 for `clf_S3dfi`; across the other FI
runs it ranges from 1.00 to 1.24. These have not yet been matched to their classes' FI/MC.

*Resolution of the lead and the class test (scratch builds; no defaults changed).* The two
paragraphs above are superseded as follows.

- **Populations, lag and noise.** Each iteration solves the populations from the previous Monte
  Carlo J and then runs the Monte Carlo with them. An FI-only warm start keeps them as saved. So
  the FI pairs S(P_n), solved from J_{n−1} and damped, with J_n.
  - The thermal balance closes in c30–37 (residual ≤ 1e-4, dT −0.2 to +0.1 %), and the LTE,
    bound-free and deposition terms of `fi_ebal` agree with `output.tebal`. The lines' net
    radiative loss with the saved populations is 4.6 times the collisional net cooling.
  - With the energy balance R = (E − A)_cont + (Lem − Labs)_β + (Pem − Pabs) − grd_emit, c30–37
    give R = +1.75e43 erg/s, 1.9 × grd_emit. One undamped update (`in_nlteh_damp = 1`) lowers it
    to +1.11e43.
  - A re-solve of the statistical equilibrium at the saved T_e and Monte Carlo J, undamped and
    before the FI (scratch `SL_FIRESOLVE`), gives R = −2.9e42 and −2.7e42 on two Monte Carlo
    realizations of the state. The imbalance therefore came from the lag and the damping. The
    small negative remainder is reproducible; candidates are the warm start's J_c in LDB-thick
    groups and T_e not being re-solved.
  - The FI excess does not move with any of this. FI/MC over 1–25 kÅ is 1.076 (saved), 1.071
    (undamped), 1.074 and 1.070 (re-solved, two realizations), with growth 1.08. C II 6580 is
    23.5–25.6 Å and O I 8446 12.4–14.7 Å across all four, which is the realization scatter
    (±1 Å).
- **Convergence floor of the shell.**
  - The NLTE change per iteration in c29–37 is 5–7 % in ctl, flat over 6 iterations. Along the
    clf chain it falls 0.58 → 0.09 over 22 iterations, then stalls.
  - The per-line J_b of two Monte Carlo realizations at the same state differ by σ ≈ 5–7 % (median
    |ΔJ_b/J_b|/√2 = 0.034–0.046). The median ratio is 1.0000 ± 2e-4, so J_b is unbiased.
  - The cells' largest changes are set by minor states (x = 1e-4–1e-3).
  - The shell has therefore reached the Monte Carlo noise floor of J_b, and damping, Ng or
    Anderson acceleration cannot push it lower. More packets or an average of J_b over iterations
    could. The outer cells' oscillation (0.3–2.7) has negligible spectral weight.
  - The Icn analog states (the record lineage, ctl, clf) are not NLTE-converged to `in_nltex_tol`
    in the shell, and their grades carry this.
- **Where the FI excess comes from: trapped-photon electron scattering.**
  - The passes resolve the line profiles, so J inside a thick line approaches S, and each pass
    scatters that J with the thermal kernel (formalmod: "the trapped photons' scattering is
    already in the emissivity"). The FI therefore contains the electron scattering of trapped
    line photons.
  - With `in_nltex_esrates = f` (ctl) neither the Monte Carlo nor the rates do. `nx_linees` acts
    only with esrates or static profiles, and ctl has `in_nltex_dopmc = 0`, so no static cells.
  - Per process, with the per-cell tally (`SL_CELLEM`, csm-ibn 221315d) in c30–37 over 1–25 kÅ:
    - FI line emission χβS is 1.10 times the Monte Carlo's line emission. The FI's line absorption
      at its line-centre J is 1.11 times the Monte Carlo's. Continuum absorption agrees (1.007).
    - FI NLTE bound-free emission equals the Monte Carlo's re-emission-origin bound-free emission
      to 0.1 % (5.47e43). The Monte Carlo's further 2.0e43 comes from continuum absorption that
      the cdestmc pump diverts into lines.
    - The SE carries that pump as P·J_c in the line rates and as the reduced photoionization, so
      χβS counts the pumped upper levels.
    - The saved and re-solved population sets change these by ≤ 0.4 %.
  - The FI's line-centre J exceeds J_b(MC) by 1.15–1.77 for C II 6578/6583 and 1.05–1.31 for
    C III 4650/4651 in c30–37.
- **Pairing of `in_nltex_esrates` and the FI recipe (ctl, FI/MC over 1–25 kÅ; FI on the saved
  populations, no re-solve).** The FI runs on the populations that the last Monte Carlo
  iteration used, and is compared with that iteration.

| state | esrates | in_fi_nes | FI/MC | per band (912, 2, 3, 4, 5, 5.5, 6.1, 7, 10 kÅ) |
|---|---|---|---|---|
| `ctl_S3` | f | 12 | 1.074 | .906 .941 1.094 1.135 1.169 1.122 1.092 1.071 1.122 |
| `ctl_es2` | t | 0 | 1.067 | 1.011 1.047 1.112 1.073 1.094 1.052 1.051 1.043 1.034 |
| `ctl_es2` | t | 12 | 1.319 | .993 1.061 1.425 1.421 1.503 1.410 1.352 1.295 1.240 |

  - With esrates = t the Monte Carlo and the rates carry the trapped photons' scattering (escape
    β + bes, emission of the scattered photons off the line centre). The FI recipe that the code
    pairs with it is nes = 0: `trapped_es` emits n_u A bes hν/4π, and J_MC carries their further
    scattering. On `ctl_es2` (four iterations from `ctl_es`, eight from `ctl_S3`) it gives the
    Monte Carlo's band ratios to ≤ 0.03: 2.066 1.469 .713 .550 .466 against 2.041 1.439 .718
    .558 .470. The EWs are C III 4650 −8.2, C III 5696 0.0, C IV 5801 −4.6, C II 6580 13.4,
    O I 7774 −11.1 and O I 8446 9.7 Å, against −6.6, −1.7, −3.7, 19.0, −12.0 and 4.7 Å in the
    Monte Carlo, whose own EWs scatter by 5–12 Å between realizations.
  - The residual of the paired recipe is +5–11 % at 3–7 kÅ and +7 % in total. The esrates = f
    pairing with the passes (+7.4 % on `ctl_S3`) and Ibn (+7.9 %) have the same size. In the
    shell (c25–39) the LDB groups' Λ*S is 1.4–1.7 times the Monte Carlo's J at 228–504 and
    504–912 Å, in both states. Whether this is the common residual is under test (LDB off).
  - esrates = t with the passes counts the trapped scattering twice: the passes grow the
    luminosity by 1.277 (pass 1 9.79e42, pass 12 1.25e43 erg/s).
  - The J split on the record's lineage (FI-only from `re2_e06f_c`, esrates = t, the record's FI
    recipe but for `in_fi_nes`, `output.fi_jes`: ∫J dν of the last pass over the Monte Carlo per
    cell, 1000–25000 Å and its thirds on the log grid, 1000–2920, 2920–8550, 8550–25000 Å).
    12 passes repeat the double count: L 1.006e43 after pass 1, 1.382e43 after pass 12 (×1.37,
    L_bol 1.010e43), FI/MC 1.14–1.19 in cells 1–21 and 1.39–1.85 in cells 29–80. One pass (`jsp_c1`)
    keeps L (1.006e43). Its J is the formal solution of the Monte Carlo's own emissivities, and
    it is within 3–5 % of the Monte Carlo J in cells 1–21 and 45–80 (red third 0.99–1.03). The
    excess sits in the dense shell's ultraviolet: FI/MC 1.32–1.48 in cells 29–41 (cell 37 1.48),
    1.58–1.80 in the blue third, 1.09–1.19 in the middle third and 1.02–1.04 in the red third.
    So the formal solution of the shell's emissivity gives 1.6–1.8 times the Monte Carlo J at
    1000–2920 Å there, while the escaping L agrees. Not yet explained.
  - Per group (the 327 Monte Carlo groups at 1000–2920 Å; the FI J averaged over each group in ν;
    Sobolev τ of every model-atom line from the saved populations). Every group of cells 29–41 holds
    10–76 saturated lines (Σ(1 − e^−τ) median 11–76 per group), so no group there is line-free. The
    excess is not the in-line J that the Monte Carlo's path-length estimator leaves out. At the
    frequencies of the FI with no line of τ > 0.1 within ±30 km/s (0.6–37 % of them) the FI J is
    still 1.42–1.82 times the Monte Carlo J over 1000–2920 Å (2000–2920 Å: 1.24–1.89). The 10th
    percentile of the FI J in each group is 1.20–1.37 times it, in the median group. The ratio
    follows the line strength across cells (cell 25: Σ 5–37, 1.21; cells 29–37: Σ 11–76,
    1.58–1.80), but not one for one: cell 45, Σ 3–25, gives 1.09. `in_nltex_fij` = 0 and
    `in_nltex_fij2` is off on E06f, so its bound-free rates at 1000–2920 Å use the Monte Carlo J.
    With the FI J in its place (σ ∝ ν⁻³, the Monte Carlo J kept below 1000 Å) the photoionization
    rates of levels with edges in the band rise by ×1.4–1.8 in cells 29–37 (×1.2–1.5 in 25 and 41).
    The edges are approximate, from the levels' energies: Mg II 3p ~1170 Å ×1.39–1.53, C II 3s
    ~1250 Å ×1.43–1.48, C II 3p ~1540 Å ×1.48–1.61, O I 3s ⁵S ~2770 Å ×1.53–1.84.
  - CMFGEN as referee (D22U12S: the `re2_u12s_b` state, which `cmf_u12s` carries; a one-pass FI
    on it, `jsp_u`, 1000–25000 Å, keeps L at 2.33e42 against L_bol 2.53e42 in the range; CMFGEN's
    comoving J from `JH_AT_CURRENT_TIME`, r²J interpolated in log r to the cell centres). CMFGEN's
    radii span 2.85–3.37e15 cm, cells 27–48; cells below 27 would be extrapolated and are left out.
    Over 1000–2920 Å:

| cell | T_e [K] | FI/MC | CMFGEN/MC | CMFGEN/FI | line-free: FI/MC, CMFGEN/MC |
|---|---|---|---|---|---|
| 29 | 6582 | 1.169 | 1.138 | 0.973 | 1.42, 1.40 |
| 33 | 7934 | 1.388 | 1.350 | 0.973 | 1.46, 1.31 |
| 37 | 6813 | 1.272 | 1.314 | 1.033 | 1.46, 1.45 |
| 41 | 5803 | 1.060 | 1.128 | 1.064 | 1.34, 1.50 |
| 45 | 5426 | 1.011 | 1.143 | 1.131 | 1.19, 1.39 |

    By sub-band CMFGEN follows the FI within 0.87–1.08 in cells 29–41: both are below the Monte Carlo
    at 1000–1300 Å (0.63–0.92) and above it at 1600–2920 Å (1.06–1.40). The line-free subset uses
    SuperLite's lines, which CMFGEN does not share exactly, and holds only 3–28 % of the points.
    So CMFGEN sides with the formal solution: the Monte Carlo group J of the shell is low by
    13–35 % at 1000–2920 Å on D22U12S, and the bound-free rates of levels with edges there use the
    low J (`in_nltex_fij2` is off). The FI excess on E06f (×1.5–1.8) has no CMFGEN model to check it.
  - Energy check of the formal solution (E06f record state `re2_e06f_c`, FI-only, esrates = t;
    D22U12S `re2_u12s_b`; FI/MC of the escaping L over 1000–25000 Å; scratch builds only). The
    record FIs (`in_fi_nes = 0`) carry this systematic until it is found and fixed:

| E06f | nes 0 | nes 1 | nes 3 | nes 0, trapped e.s. × 0.5 | nes 0, trapped e.s. off |
|---|---|---|---|---|---|
| 1000–25000 Å | 1.123 | 1.071 | 1.205 | 1.097 | 1.071 |
| 1000–4000 Å | 1.164 | 1.092 | 1.234 | | 1.093 |
| 4000–25000 Å | 1.086 | 1.052 | 1.180 | | 1.053 |

    D22U12S: nes 0 1.029, trapped e.s. off 1.004, so it conserves energy without that term. The
    Monte Carlo emits 9.39e42 erg/s in the range on E06f (9.70e42 in all; L_bol 1.010e43).
    - Gross FI emission, 4πV∫ dν summed over the cells (E06f): continuum 2.02e45, e.s. of J_MC
      1.68e45 (= σJ_MC to 1.0000), trapped e.s. 1.80e45 (0.94 of n_u A bes hν V, the
      e.s.-assisted escape bes of `nx_bes`; D22U12S 1.000), lines n_u A β hν V 1.76e45. The E06f excess has two parts:
      the trapped e.s. term, +5 % of L (1.071 → 1.123), and +7 % that remains without it.
    - The growth over the passes amplifies that remainder; it is not a separate defect. Pass 1
      scatters J_MC and emits the same L as nes 0 without the trapped term (1.0055e43 erg/s); each
      later pass scatters the FI's own J (cell 34: J/J_MC 1.000, 1.456, 1.575; e.s. emissivity
      over σJ_MC summed 0.950, 1.325, 1.425; L 1.0055, 1.0771, 1.1317e43), as δ/(1 − ω) for a
      source excess δ where scattering dominates.
    - Not the shell's temperature (negative). At the stored T_e of cells 22–43 heating exceeded
      cooling by a median 3.8 % (max 8.3 %; T_root − T_e ≤ 0.37 %, from `in_te_damp` 0.5), so the FI's
      κB(T_e) was a candidate. Six further Monte Carlo iterations without damping
      (`in_te_damp = 1`, `in_nltex_tol = 0`, three restarts of 2):

| stage | (heat − cool)/heat, median (max) | \|ΔT\|/T per iteration, median (max) |
|---|---|---|
| record | −3.8 % (8.3 %) | — |
| +2 | 0.0 % (0.2 %) | 5.1e-3 (7.0e-3) |
| +4 | 0.0 % (0.2 %) | 2.3e-3 (5.7e-3) |
| +6 | 0.0 % (0.3 %) | 1.0e-3 (6.2e-3) |

      The 1e-4 target is below the Monte Carlo's iteration noise; T moved ~0.5 %. Monte Carlo L
      9.704e42 (9.703e42 before), no errors. On the balanced state the FI's continuum emission
      falls by 2.5 %, and the escaping L does not move: FI/MC 1.073 (trapped e.s. off; 1.071
      before), 1.124 (nes 0; 1.123), 1.207 (nes 3; 1.206), per band within 0.006 of the table
      above, with the same growth over the passes (cell 34 1.000, 1.452, 1.569).
    - Where the field excess sits: the FI's J from the pass-1 sources is 1.03–1.06 J_MC in the
      thin cells (1–21, 49–80) and 1.32–1.47 in the dense shell (c29–37, ρ ~1e-12 g cm⁻³), where
      the e.s.-assisted escape bes of the lines is 0.9–1.6 times β (bes/β; < 0.02 outside c22–45). The macro-atom
      line emission of the Monte Carlo over n_u A β hν V of the saved populations (scratch per-line
      tally, all model-atom lines) is 0.94, 2.2 and 1.00 in cells 10, 34 and 40 (bes/β 0, 1.6,
      0.36) on E06f, and 1.00, 1.04, 1.17, 1.14 in cells 21, 29, 33, 37 (bes/β 0.002–0.26) on
      D22U12S. So the Monte Carlo emits part of the bes route as line photons, which the FI carries
      as trapped e.s. instead; this bears on the 5 % term, but the remaining 7 % is without that term
      and is not localized by this comparison, because the cells with bes ≈ β are also the densest
      and carry 80 % of the line emission. Open.
    - `in_nltex_fij2` at 1000–4000 Å (the FI J in the rates) is not adopted for E06f: it feeds the
      excess back (FI L 1.27 L_bol with the line J too) and fails `regress_analogs.py check`
      (3700–4500 Å +42 %, C III 4650 EW changes sign, Monte Carlo L −10 %).
    - Other classes: IIn `fwEmE4` (esrates = t, nes 0, trapped e.s. 5.7 L_bol) 1.019; Ibn H6
      (esrates = f, nes 12) 1.100, pass 1 1.060. Untested for IIn: the microclumping (fcl 0.1 in
      the CSM) and `in_fi_hotscale` there.
  - The Monte Carlo itself changes with esrates. Its ctl_es/ctl_S3 per band (last iterations)
    is .95 .91 .95 1.02 1.07 1.06 1.04 1.08 1.10, and its 3700–4500 Å band ratio goes 2.13 → 2.02
    (2019hgp: 2.02).
- **Warm starts with esrates = t (defect, found here).**
  - `output.nltex_jmc` saves J of the groups and J_b of the lines, but not `nxt_efsum`, the
    far-side core absorption tally of the electron-scattered photons. A warm start sets
    `nxt_have_mc` and leaves `nxt_efsum` = 0. The first iteration's macro-atom tables then take
    zero core absorption for every Sobolev line, where they should take the tally or, failing
    that, its expectation (−2 → `nx_bew`).
  - In ctl (`in_nltex_dopmc` = 0, so every line is Sobolev) the first Monte Carlo iteration after
    each such warm start is off by −5 to −16 % below 7 kÅ and +6 to +28 % redward. The next
    iteration recovers to within 3 %. With esrates = f (`ctl_ud1` against `ctl_S3`) there is no
    such offset (≤ 1 %). The Ibn T1 run (40 static cells, which keep bes J_es) shows none either.
  - The rates are guarded at it = 1 (`lfar` needs it > 1). A re-solve before an FI-only run
    (scratch `SL_FIRESOLVE`, `gas_update(2)`) is not, and solves the rates with no core
    absorption. All re-solved FIs of esrates = t states were wrong for this reason, and are
    replaced above. Their blue deficit (0.85–0.89 below 3 kÅ) was this defect.
  - A plain FI-only run on a saved state is unaffected: the FI reads only the analytic
    `nxt_bes`.
  - Scratch fix: write `nxt_efsum` to `output.nltex_jef` next to `output.nltex_jmc`, and read it
    back at a warm start; without the file, take the expectation (−2). With esrates = f the
    build is byte-identical to the old one (`ctl_jfoff` against `ctl_ud1`: spectrum, emitchan
    and state). On `ctl_es2` with the populations held, the first iteration is within 3.3 % of
    the reference with the expectation fallback, and within 1.7 % with the saved tally, which is
    the realization noise. Committing it is the user's decision.
- **Other classes.** The FI/MC excess splits into a pass-1 part and the growth over the passes:

| case | pass-1 FI/MC | growth | FI/MC | colour |
|---|---|---|---|---|
| Icn ctl (`ctl_S3`) | 0.996 | 1.081 | 1.076 | red-heavy |
| IIn D16A02D | 1.032 | 1.123 | 1.159 | flat |
| IIn D16A20H | 1.019 | 1.157 | 1.178 | red-rising |
| IIn D16A40 | 1.065 | 1.113 | 1.185 | flat |
| Ibn V3_4 | 0.987 | 0.996 | 0.984 | — |
| Ibn H6 | 1.060 | 1.0375 | 1.100 | bluest, 1–4 kÅ |

  - The IIn and Ibn rows are from their sessions' logs; the IIn L is over 3500–10000 Å.
  - The pairing result is not universal. The Ibn H6 state with esrates = t and nes 12 stays at
    1.094, because its excess is continuum (a Fe-group UV forest with a cdest pump mismatch; under
    test there).
  - A hybrid FI (12 passes on a J masked within ±3 v_D of every thick line, plus the analytic
    trapped scattering) was tried and withdrawn. It was built to close a blue deficit of the
    nes 0 recipe, and that deficit was the warm-start defect above. On the re-solved state it
    also over-produced the red lines (C II 6580 38 Å against 19 Å in the Monte Carlo). It
    weakened the C III 5696 wings, because a mask in frequency removes the scattering of photons
    that have just escaped the line as well.
- **The remaining FI excess with the paired recipe (esrates = t, nes 0; `ctl_es2` state).**
  - Per cell, per process (`SL_CELLEM`): the excess is line emission in the shell, c29–37. Cells
    above 42 carry < 1 %, and the continuum is lower in the FI (0.75), mostly by the Monte Carlo's
    diverted bound-free.
  - Per line, per cell (scratch per-line tally; C III 4650, He I 5876/6678, C II 6580, O I
    7774/8446): 80–98 % of these lines' Monte Carlo absorption in c29–37 is far-side core
    absorption of electron-scattered photons (`nxt_esfar`). Only 2–15 % is Sobolev resonance
    absorption. He I 5876/6678 and O I 7774 are net absorbers in the shell. The FI's
    4πV K ν/c · besp, with besp the saved `nxt_efsum`, matches that far-side tally to 1–9 %.
  - A scratch correction of the FI's trapped e.s. emission by the far-side fraction (`SL_FIFAR`:
    × (1 − efsum/(bes S)), capped or uncapped) lowers FI/MC from 1.068 to 1.047 and 1.030, but it
    is a double count, and it is withdrawn. With `in_fi_doppler` the rays carry every line's
    profile on the comoving grid, so the electron-scattered photons are already absorbed where
    they redshift into resonance. Removing 7.2e44 and a further 3.5e44 erg/s of trapped emission
    lowered the FI L by only 2.05e41 and 1.6e41, escape fractions of 2.8e-4 and 4.6e-4. The flag
    off was byte-identical.
  - Bound: the FI without its trapped e.s. term (scratch `SL_FINOTRAP`) gives FI/MC 1.034, against
    1.068 with it, so the term carries about half of the residual. Its escaping part (3.3e41 erg/s,
    3–5 kÅ the most) is a quarter of the light that the Monte Carlo emits last as an e.s. out of a
    line core (1.38e42 erg/s, 18–19 % of 3–7 kÅ). The two are not like for like, since the FI
    carries the further scattering in σJ_MC, and this does not decide whether the term is too
    high.
  - The residual is therefore a 3–7 % FI excess at 3–7 kÅ (total 1.07). About half of it is the
    trapped e.s. term, and the rest is in the shell's optical lines. It is not LDB (1.069 with
    LDB off), not the bound-free diversion, not the lag, and not the outer cells. With the paired
    recipe the FI gives the Monte Carlo's band ratios to ≤ 0.03; for the bands the Monte Carlo is
    primary.
  - At a line level the warm-start defect is larger than in the totals. With the populations
    held, the first iteration with the expectation fallback (−2) moves single multiplets by up to
    +70 % (O I 7774) and −15 % (C III 4650) against the next iteration with the tally, while the
    spectrum moves ≤ 3 %. This argues for saving the tally (`output.nltex_jef`) over the
    fallback alone.

**Icn records with the paired recipe, and the line gap to CMFGEN that remains (open).** Both Icn
records were re-taken with `in_nltex_esrates = t` (8 Monte Carlo iterations from the previous record
states, warm-started with `output.nltex_jef`; FI-only `in_fi_nes = 0`, no re-solve; the bands from the
Monte Carlo records `icn_E06f_mc`, `icn_D22U12S_mc`). Before/after tables are in
`Tools/regress/README.md`.
  - The line changes are the state's, not the FI's. In E06f the Monte Carlo's own C II 6580 falls from
    34 to 16–21 Å, O I 8446 from 16–24 to 3–7 Å and C III 4650 to ~0; the new FI is inside the Monte
    Carlo's spread for every line. The old E06f record (`in_fi_nes = 12`, esrates f) gave C II 6580
    63.7 Å, twice its own Monte Carlo's. On the new states, 12 passes give E06f FI/MC L 1.61 and do not
    restore the old lines (C II 25.8 Å).
  - Open, now the main Icn item against CMFGEN: the he12p0 twin's red C II/O I lines are about half of
    CMFGEN's (D22U12S, `Tools/icn_lines.py`, R = 300, EW in ±2150 km/s, emission positive; the Monte
    Carlo spectrum is the mean of iterations 7–8, and 5–6 in brackets):

    | line | FI | Monte Carlo | CMFGEN he12p0 |
    |---|---|---|---|
    | C II 6580 | 43.4 | 41.5 (40.3) | 82.4 |
    | C II 7234 | 31.4 | 29.9 (29.1) | 166.4 |
    | O I 8446 | 51.2 | 48.1 (46.4) | 87.4 |
    | 9234 (components 9234.0, 9262.7 Å) | 131.1 | 123.8 (123.6) | 195.1 |
    | O I 7774 | 83.3 | 80.0 (82.3) | 85.6 |

    The FI and the Monte Carlo agree within 2–7 %, so the gap is in the populations or the shell's
    temperature, not in the spectrum calculation. O I 7774 matches. The missing low-T dielectronic
    recombination (`Runs/iin_day20/D22U12S/README.md`) redistributes only a few per cent of the 3d
    feeding, so it does not explain this gap.
  - What the windows hold in SuperLite (D22U12S `re2_u12s_b`, `Tools/nltex_line_cells.py`, escaping
    Sobolev emission): the 7234 window is O I 7254 (9.6e39 erg/s) against C II 7231/7236/7237
    (3.0e38); the 9234 window is O I 9263 (1.2e41) against C II 9234 (4e36); the 4650 window is Fe II
    (3.7e38) and O II 4649/4651 (1.4e38), with C III 4647–4651 at 2e33 erg/s. Only CMFGEN's version
    of these features can carry strong C II.
  - C II 6580 forms in cells 30–37 (1940–2060 km/s, T_e 6.8–7.9 kK, n_e 0.8–1.1e10 cm⁻³) and is
    optically thin (τ 0.07–0.6). Carbon there is 99.4–99.9 % C II (C III 3e-5–3e-4), and the
    excited levels are far below Boltzmann relative to the C II ground (cell 33: b(3s)/b(gs) 0.12,
    b(3p)/b(gs) 0.029, b(3d)/b(gs) 0.021), so the C II lines are set by collisional and
    non-thermal excitation out of the ground at 7–8 kK. The Boltzmann factor of 3p doubles per
    ~230 K there. A larger C II atom cannot raise this; a hotter C-rich layer (the power is
    deposited at 1930–2020 km/s, where C is 0.06 by mass; the C-rich layer outside 2030 km/s is at
    6.2–7.5 kK) or more excitation of C II could. The twin's structure matches Dessart+22 by
    construction (M_ej 5.32 M_sun, Gaussian shell at 2000 km/s with σ 70 km/s, 3e15 cm, 2e42 erg/s
    plus decay); CMFGEN's deposition width is not given in the paper (here 50 km/s).
  - Deposition width, negative (experiment `dvp100_u12s`: `--dvpow` 100 instead of 50 km/s, only the
    power column of `input.str` changed, 4 iterations from `re2_u12s_b` with esrates, FI nes 0).
    About 0.2–0.35e42 erg/s moves outwards into cells 35–45. T_e flattens: cells 33–36 cool by
    70–420 K (7934 → 7516 K at 33), cells 37–40 warm by 200–1200 K (6813 → 7013, 6478 → 7011,
    6178 → 7059, 5945 → 7141 K). The warmed outer cells have n_e 2.7–8e9 cm⁻³ and add little, the
    peak cells lose: C II 6580's Sobolev emission goes 2.00e39 → 1.84e39 erg/s, and its EW
    (`Tools/icn_lines.py`) stays 43.4 → 43.5 Å (FI) and 41.5 → 42.2 Å (Monte Carlo); the 7234
    window 31.4 → 28.4, O I 8446 51.2 → 54.3 Å. The Monte Carlo bands move ≤ 1.9 %, L −2.2 %. So
    within this structure the deposition width does not set the C II lines; closing the ×2 needs
    the dense cells 31–36 themselves hotter (more heating or less cooling there).
  - Thermal budget of cells 33–36 (`SL_TESCAN`, 2 iterations from `re2_u12s_b`): the heating is
    the deposited power (1.2e-4 erg/s/cm³ at cell 33, 49–69 % of the heating); photoionization
    heating and recombination cooling cancel. It is carried off by bound-bound collisional cooling
    (~88 %) and LTE opacity (~12 %). Of the collisional cooling Fe gives 47–61 %, Co 7–15 %, Ni
    4–13 %, O 9–12 %, Mg 4–8 %, C 3–9 %: even the stratified shell is cooled 70–75 % by the Fe
    group. At matched populations the Fe-group cooling agreed with CMFGEN's GENCOOL to 0–20 %
    (U12g, `Runs/iin_day20/D22U12N/README.md`), where CMFGEN's heating exceeded its cooling by
    9–32 % at SuperLite's T, i.e. its root would lie a few hundred K higher; that check is on the
    uniform, pre-fix state and has not been repeated on D22U12S.
  - Fast-electron share, negative (experiment `nt042_u12s`: `in_nt_lumg` 0.2081 → 0.42, 4
    iterations from `re2_u12s_b`). The deposited heat in cells 33–35 falls only 4 %
    (1.22e-4 → 1.17e-4 erg/s/cm³ at cell 33): the fast electrons return most of their energy as
    heat. T_e moves −15 to −17 K in cells 31–37 and C III/C II doubles (2.8e-4 → 5.7e-4 at cell 33),
    C II 6580's Sobolev emission rises 15 % (2.00e39 → 2.31e39 erg/s), and its EW does not move
    (FI 43.4 → 41.5, Monte Carlo 41.5 → 38.7 Å); the Monte Carlo bands move ≤ 0.4 %. The share of
    the power given to fast electrons is no lever on the Icn C II lines.
  - Cooling of the dense cells against CMFGEN, negative (`cmf_u12s`: one fixed-T CMFGEN lambda
    iteration on `re2_u12s_b`'s departure coefficients, every stage matched within 7 % by four
    `dc_fix_ionization.py` passes; atom densities within 1.4 % at the matched depths). Heating agrees
    (SuperLite / CMFGEN shock + decay 0.94–1.09). SuperLite's collisional cooling is 1.17 times
    CMFGEN's in cells 33 and 35 (1.08e-4 / 9.2e-5 and 8.2e-5 / 7.0e-5 erg/s/cm³), its Fe-group
    cooling 1.13–1.18 times in cells 33–35 (cell 33: Fe 5.1e-5 / 4.3e-5, Co 1.7e-5 / 1.5e-5,
    Ni 1.4e-5 / 1.2e-5; Fe II carries ~45 % in both codes), O and Mg 1.04–1.25 times, C 1.12–1.14;
    the LTE-opacity term 1.3 times CMFGEN's free-free. Cell 36 (1.37 for the Fe group, Ni 1.74) sits
    where CMFGEN's interpolated T is 64 K lower; at equal T (the cooling rises 14–20 % per 100 K)
    every cell is within 1.13–1.25. At SuperLite's T CMFGEN cools 0.80–0.87 of what SuperLite does,
    i.e. 19–22 % less than its own heating, and with that cooling curve the thermal-balance root of
    cells 33–36 moves up by 105–125 K (1.4–1.7 %). That is far short of the factor 2 in C II 6580
    and the T lever is weak anyway (`dvp100_u12s`: −420 K in cell 33 left the EW at 43.5 Å): the
    cooling of the dense shell is not the cause of the C II and O I gap. Open; no candidate left in
    the thermal budget.
  - Line physics of C II and O I 7774/9234 at matched structure (closed: agrees with CMFGEN).
    CMFGEN's own formal solution of `cmf_u12s`, which holds SuperLite's populations, gives these
    line luminosities relative to SuperLite's:

    | line | CMFGEN / SuperLite |
    |---|---|
    | C II 6580 | 0.94 (7.0e39 against 7.4e39 erg/s) |
    | C II 7234 window | 1.18 |
    | O I 7774 | within 10 % |
    | 9234 window | within 10 % |

    The EW gap to `cmf_u12s` (56.6 against 43.4 Å for C II 6580) is in the continuum: CMFGEN's grid
    covers only the shell (1900–2250 km/s) and has no inner-boundary flux. The gap to he12p0
    (82.4 Å) is therefore structure and T_e: D22U12S does not have he12p0's structure. The chain of
    tests:
    - **Thermal budget.** Heating, cooling and the GENCOOL comparison (the two items above) move
      the T_e root by only 105–125 K.
    - **Atomic data.** These are CMFGEN's own:
      - C II collision strengths (664 transitions) are identical.
      - The photoionization cross sections of route A agree point for point, resonances included.
      - Route B is zero for 3s/3p/3d.
      - There is no DR file.
    - **J by band.** `cell_jtest` re-solves cells 31–37 with CMFGEN's J. This raises
      b(3p)/b(3s) by ×1.40–1.47. At cell 33 all of that comes from the incident intensities of
      the lines above 2000 Å: the continuum alone and the J below 2000 Å give ×1.00.
    - **Incident J of C II 6578.** A scratch dump in cells 31–37 shows that the line uses the
      resonance tally (160–290 crossings against the threshold of 30). The tally is 0.5 times the
      group J (4.7–9.6e-6 against 6.8–15e-6); the line's own emission (`jlown`) is ~10 % of it.
      Setting its jb to the group J two groups to the blue (4 iterations, against a 4-iteration
      control) raises b(3p)/b(3s) there by 13–16 % (cell 33: 0.248 → 0.281). C II 6580 does not
      move (EW 43.4 → 43.5 Å, peak 1.72 in both), and the other lines and bands move < 1 %. The
      window of that test missed 6583 (6584.7 Å vacuum).
    - **Line luminosity.** CMFGEN's formal solution matches SuperLite's (the table above).

    Open sub-items:
    - **The 6578 tally at 0.5 times the group J (closed: by design).** With `in_nltex_esrates`,
      `nxt_esfar` tests the thick lines within 5 Doppler widths ahead of a photon just scattered by
      an electron (`TRANSPORT1/transport11.f90` at the Thomson scattering, `ptcl2%kskip`) for its
      whole path. Their next resonance crossing is then passed with no jb tally
      (`transport11.f90`, `d == ddop`). So the tally keeps only the crossings whose last electron
      scattering lies more than 5 v_D of drift back. The drift between scatterings is exponential
      with mean |Q|/σ_es per length, so the kept fraction is ≈ exp(−5a), a = σ_es v_D/|Q|. D22U12S
      state (`re2_u12s_b`, C II v_D with v_turb 10–20 km/s, Q = v/r ≈ dv/dr):

      | cell | a | exp(−5a) |
      |---|---|---|
      | 25 | 0.011 | 0.95 |
      | 29 | 0.066 | 0.72 |
      | 33 | 0.136 | 0.51 |
      | 37 | 0.109 | 0.58 |
      | 41 | 0.022 | 0.90 |

      Cells 33–37, where 6578 forms, give the observed 0.5. Weak lines (depth < 10⁻⁶) are not
      skipped, so the C II median of jb over the group J stays 0.99. The skipped photons' absorption
      enters the rates as besp (here its expectation σ_es v_D ⟨W⟩ J_es/K, since efsum has fewer than
      30 events). For a thick line W ≈ 5, and the missing Sobolev part β J (1 − e^(−5a)) ≈ 5 σ_es v_D J/K
      equals it to first order in a. At 5a ≈ 0.7 the linearisation may over-supply the skipped part
      by up to ~1.4 times (1 − e^(−0.68) = 0.49 against 0.68). This second-order term is not
      quantified. The jb := group-J test above double-counted, since it restored the skipped
      crossings and kept besp, so it is an upper bound: C II 6580 moved by 0.1 Å.
    - **C III/C II.** SuperLite's ratio is 1.6–2 times CMFGEN's post-solve ratio in the shell.
    - **Ca II IR triplet absorption.** In CMFGEN's `cmf_u12s` spectrum the blueshifted absorption
      (8498/8542/8662 Å at −2000 km/s, 8360–8604 Å) is deeper than SuperLite's (F at 8600 Å
      8.6e37 against 1.54e38). The populations agree:
      - Shell medians of τ_Sob of 8498/8542/8662 are 164/1469/837 in SuperLite and 181/1620/923
        in CMFGEN.
      - T_ex(8542) agrees within 1–4 % over cells 28–42.
      - CMFGEN has no other line with τ > 0.3 at 8590–8680 Å.

      Iterated incoherent electron scattering in the formal integral does not close it.
      `in_fi_nes = 12` on `re2_u12s_b` moves the trough by ≤ 1.5 %: 20 Å bins at 8580 Å are
      1.49e38 → 1.47e38, against CMFGEN's 0.66e38. It also moves r − i and r − z by 0.03–0.05 mag
      away from SN 2019hgp. Details are in `Runs/iin_day20/D22U12S/README.md`, and the Icn record
      keeps `in_fi_nes = 0`. Two further FI-only tests are null as well. With CMFGEN's populations in
      the shell cells (≤ 0.15 dex from SuperLite's), the spectrum is within 0.6 % of the record.
      With an opaque electron-scattering core to 1895 or 1650 km/s, which occults the far side
      seen through the near-empty cavity, the trough moves by ≤ 0.01 of the 8250–8300 Å level, and
      the red sides of O I 7774 and C II 6580 change by ×0.6–1.05, against CMFGEN's ×1.75–3.
      CMFGEN's `HOLLOW` inner boundary diverges on this grid with every N_TYPE. So the inner
      boundary is not confirmed, and the C II/O I attribution above stands. The bins at 8820–9000 Å
      are not continuum but the blueshifted absorption of Ca II 8914/8930 and C I 9061–9078. Both
      codes give these lines the same depths, and CMFGEN absorbs more deeply. In line-free windows
      over 7300–9700 Å, CMFGEN's flux is a flat 0.86–0.89 of SuperLite's. Also excluded: continuum
      opacity (≥ 98 % electron scattering in both, bound-free ≤ 1.6 % of it, from the same data), the
      line lists (identical once CMFGEN's own gf cut is applied), and the formal integral's
      trapped-photon electron scattering (off, the troughs move by ≤ 0.007). CMFGEN's S equals
      its own line-centre J in these lines and matches SuperLite's S/B, and line overlap is resolved
      in both codes (Ca II dominates by 10³–10⁴). Details are in `Runs/iin_day20/D22U12S/README.md`.
      Open: the line formation of the formal solution. The populations, τ, S, the continuum and the
      line lists are verified to be the same in both codes.
  - O I 8446 (closed: the emergent flux agrees). With `Tools/icn_lines.py`'s continuum (the 10 %
    quantile within ±250 Å), CMFGEN's `cmf_u12s` gave 1.8 times SuperLite's line flux ∫(F − C)
    (1.48e40 against 8.22e39 erg/s, re2_u12s_b's FI-only spectrum). The total ∫F in the line's
    window (±2150 km/s, R = 300) agrees: SuperLite / CMFGEN 1.04 (2.76e40 against 2.65e40); so do
    8150–8300 Å (1.07) and 6300–6450 Å (1.02). The difference is in C only. CMFGEN's quantile lies in
    the deeper Ca II IR absorption above (0.97e38 against 1.60e38). The line itself:
    - All three components are very thick in both codes. At cell 33 SuperLite has
      τ_Sob 517 / 2580 / 1550 (8446.25 / .36 / .76 Å). CMFGEN, from its full-level populations
      over 1924–2130 km/s, has medians 394 / 1970 / 1180.
    - The line forms over the whole shell: cells 23–44 give 98 % of the escaping emission, peaking
      at cells 33–34.
    - CMFGEN has no other line with τ > 0.1 in 8385–8480 Å.
    - Collapsing the triplet into one resonance (the three upper levels at their f-weighted mean
      energy, in a scratch copy of the atom set; FI-only) changes the line flux by +0.5 %.

    So EW and ∫(F − C) comparisons with `cmf_u12s` must use ∫F or a matched continuum. Its
    shell-only grid with zero inner-boundary flux, and its deeper absorption troughs, set a
    different local continuum. That holds for the C II 6580 EW (56.6 Å) above too.

- **Static-profile criterion over the radius, not the cell (fixed).** The slow-cell test compared
  the velocity span across a cell, max(\|Δv\|, \|v/r\|Δr), with `in_nltex_dopmc` Doppler widths.
  That measures the zoning, not the flow: a finely zoned cell of fast ejecta was "slow", though its
  Sobolev length v_D/\|Q\| is far below the radius. X30 (finely zoned dense ejecta under the CSM)
  had 70 such static cells. The test is now max(\|dv/dr\|, \|v/r\|)·r <
  `in_nltex_dopmc`·v_D, so a static profile replaces the Sobolev resonance only where the
  approximation fails over the whole radius. Effect: X30 0 static cells (was 70); E06f 0 of
  80 static cells before and after (Monte Carlo byte-identical); slsn_X30 (FI-only on a saved state)
  +0.0 %. X30 Monte Carlo (3 iterations from `re2_x30`'s state, mean of its 2–3) against its old
  record: bands 3700–4500 +21.2 %, 4500–5300 +20.7 %, 6200–7000 −12.4 %, 7000–8000 −2.8 %,
  8000–9000 +1.0 %, L(3500–10000 Å) −13.5 %, UV/red 3.01 → 2.79; slsn_X30_mc is re-recorded from it
  (Tools/regress/README.md).

- **First-iteration static lines (fixed).** `nxt_init` builds the list of lines with static
  profiles in slow cells (`nxt_lstat`, `nxt_act_lookup`) as Z ≥ `nxt_dopz` while `nxt_dopz` still
  had its default 3; `superlite.f90` set it from `in_nltex_dopz` only afterwards, and the list was
  rebuilt only at the end of each `nxt_tables` call. So the first tables call of every run, fresh
  or warm-started, treated H and He as Sobolev lines in the slow cells (`nxt_useb` false: no
  trapped-photon electron-scattering escape β_es and pump in the macro-atom, the failure that
  `in_nltex_dopes` exists to remove, §4.4), while that iteration's transport, after the rebuild,
  treated them as static. Only `in_nltex_dopz` < 3 is affected: X30, X30T and the D16A* IIn
  models. It showed as X30's "warm-start offset": every chunk's first Monte Carlo iteration had
  6200–7000 Å 0.72–0.77 of 5300–5900 Å against 0.78–0.86 later, the static CSM (cells 51–80,
  v 106–230 km/s) emitted 0.3–0.75 of its Hα, and 3700–4500 Å was 9–20 % high with
  `in_nltex_esrates`. Found with a replica test (a one-iteration restart from the snapshot state and
  J of iteration 3 of a continuous run, compared with that iteration; other random streams,
  `in_nltex_fij` off, `in_nltex_cdest` off and the Monte Carlo `rad_temp` did not remove it) and a
  scratch dump of the H tables of four static cells: everything equal but `nxt_useb` (all false),
  so bu of Lyα 6.3e-4 against 4.7e-3 and β_es J_es = 0. The list is now rebuilt once `nxt_dopz`
  is set. With the fix the replica's tables equal the continuous run's within 5e-5 (the precision
  of `output.nltex_jmc`), its k-packet emissivity to 1e-4 in all 120 cells and the static CSM's Hα
  within 0.92–1.01; a new X30 chunk's first iteration has 6200–7000 Å 0.792 (iterations 2–3:
  0.801, 0.800) and its iterations 2–3 pass `slsn_X30_mc` at 3 %. Byte-identical for
  `in_nltex_dopz` ≥ 3 (E06f: FI-only spectrum, and one Monte Carlo iteration's `flx_luminos` and
  state); the FI-only records do not use the list (slsn_X30: bands +0.0 %, EWs within 0.01 Å).
- **Warm start of the lines' group J (fixed).** `nxt_jgc`, the group J that the lines see (the
  continuum-destruction pump P_c J_c of `nxt_tables` and `nx_jcg` of the solve), was not saved: a
  warm start set it equal to `nxt_jg`. In a run they differ wherever DDMC is on: `nxt_store_jg`
  copies J_c = J, then `nxt_ldb` adds the DDMC-lump share to J and puts the groups in local
  detailed balance at Λ* S + J_ext (J_c only with `nxt_ldbone`), and `in_nltex_fij` replaces J in
  its band. The first iteration of every warm start therefore pumped the lines of those groups
  with the wrong J: in X30 the k-packet emissivity of the dense inner ejecta (cells 1–10) was
  5.5–8 % high (replica test with `in_nltex_cdest` off: 1.0000), every model with DDMC and the
  default continuum destruction is affected. `nxt_write_jmc` now also writes `output.nltex_jgc`
  (the group J of the lines, 'ng ncell' and ng values per cell, ~9 MB for X30), and `nxt_read_jmc`
  reads it next to `output.nltex_jmc` with the same group averaging and mass interpolation; without
  it (older states, other grids) J_c = J as before, so the records' saved states give the same
  results (E06f FI-only and one Monte Carlo iteration, slsn_X30 FI-only: byte-identical). X30
  replica restart with the continuous run's `output.nltex_jgc` (cdest on): k-packet emissivity
  equal to 1.0000 in all 120 cells, static CSM Hα 0.88–1.08 of the continuous run's, bands within
  its iteration scatter. It may also be the first-iteration population jump of the Ibn chunks
  (§4.9 open item); not yet checked there.

### 4.11 IIn twin D16A02D: the reverse shock is set by the truncation of the model atoms

(Records in 9m; branch csm-iin; the analog is emB2, its formal integral fwEmB2.) A known limitation of
the IIn analog of model A, not a property of the supernova. Its reverse shock (cells 34–41, n_e
0.9–1.4e10, 35 % of L_bol injected as distributed heating from the luminosity column) has no physical
thermal balance. In every cell of it every element is entirely in the top state of its model atom
(H II, He III, C V, N V, O VI, Ne V, Na III, Mg V, Si V, S V, Ca V, Fe VII). 99 % of the cooling that
balances the heating is the LTE lines of those top states with Boltzmann populations at T_e (lsR, by
element O 31 %, S 24 %, Ca 18 %, N 12 %, Ne 7 %, Fe 7 %; free-free 0.5 %). This pins T_e at
1.2–1.6e5 K. The same lines make the reverse shock's red thermal emission (B/V 0.59 as emitted,
30 % of the escaping V light). The ionization is photoionization by a field below 504 Å that the
reverse shock makes itself (electron impact 2e-4 of it). The recombination coefficients equal the
Milne integrals of the atoms' cross-sections, so the rates are not in error. The ladder is.

The match of the analog's continuum colour to SN 1998S is therefore not evidence for its
reverse-shock emission. The line-free index 4450–4580 Å over 5100–5300 Å moves by more than its
difference from SN 1998S when only the treatment of the reverse shock changes:

| run | change against emB2 | 4450–4580/V | He II 4686 (Å) |
| --- | --- | --- | --- |
| emY | next ion of N, O, Ne, S, Ca, Fe; pin one stage higher, 1.8–2.15e5 K | ≈ 1.5 (1.44–1.56; FI 1.40) | — (lines drift) |
| SN 1998S | x_2, E(B−V) 0.15 | 1.70 | 13.1 |
| emB2 | the analog | 1.90 (last MC iteration; 1.75–1.82 earlier, FI 1.74) | 17.4 |
| emC7 | reverse-shock power in the dense shell as a CIE cooling flow (≤ 1e7 K) | 2.38 | 32.4 |
| emD | reverse-shock cells 34–41 prescribed as shock cells (`in_shock_rs1/rs2`), CIE cooling flow ≤ 1e7 K, no heating | 2.20 (FI 2.19; emD_4 2.32, FI 2.18) | 23.4 (FI 27.0; emD_4 27.4, FI 31.7) |

(Monte Carlo values unless marked FI.) emY moves the pin one stage up and turns the continuum too
red; emC7 removes the reverse shock's heating and turns it too blue, doubles He II 4686, and is not
converged: the reverse shock cools and the dense shell heats at the step caps. A complete ladder
would only move the pin again (the top stages of S, Ca and Ne keep LTE line lists) or remove the
root below te_tmax (1e7 K, a module default). The cause is structural: a single-T_e zone with
distributed heating stands for a radiative shock that cools through 1e7 → 1e4 K. The physical
remedy is a resolved reverse shock, or its emergent cooling-flow spectrum prescribed per cell. The
CIE shock source (`in_shock_dvmin`, `in_shock_cie`) finds shock cells by a velocity drop, which in
D16A02D lies in the dense shell, not in the reverse-shock cells (emC7 used it there). The second
option now exists as `in_shock_rs1`, `in_shock_rs2`, `in_shock_rstsh` (§1 table; off by default,
byte-identical for the three IIn analogs) and was tried as emD.

**emD: the reverse shock as a prescribed cooling flow (a better-posed, worse-matching result).**
emD is emB2 with cells 34–41 prescribed as shock cells: their 1.77e43 erg/s leaves as the CIE
cooling flow between T_e and 1e7 K (`shock_cie_t9`) and no longer heats their gas. Warm starts from
emB2, 2 MC iterations per chunk, then the formal integral with the fwEmB2 recipe. Unlike emC7 it
stays inside every gate: T_e of cells 31–33 and 41–46 within 0.75–1.23 × emB2, L_bol within
0.4 %, nothing at the step caps. The reverse shock, now heated only by the radiation field, cools
slowly: T_e of cell 37 1.64e5 (emB2) → 1.38e5 → 1.33e5 → 1.31e5 → 1.30e5 K after 2, 4, 6, 8
iterations; cells 34 and 41 still drift 2 % per iteration at the end (9.1e4, 1.04e5 K).

| run | N III 4640 | He II 4686 | blend 4660 | Hβ | C III 5696 | He I 5876 | Hα | 4450/V | 4770/V | B/V | R/V |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| fwEmD (4 its) | 17.5 | 27.0 | 57.6 | 16.1 | 0.9 | −4.5 | 41.1 | 2.194 | 1.423 | 1.735 | 0.500 |
| fwEmD3 (6 its) | 19.3 | 29.6 | 63.1 | 17.0 | 2.1 | −1.9 | 44.7 | 2.168 | 1.428 | 1.767 | 0.509 |
| fwEmD4 (8 its) | 23.4 | 31.7 | 73.3 | 16.2 | −1.5 | 1.4 | 44.5 | 2.183 | 1.385 | 1.713 | 0.513 |
| fwEmB2 (analog) | 11.9 | 22.0 | 43.1 | 11.4 | 0.1 | −2.8 | 34.2 | 1.744 | 1.229 | 1.495 | 0.500 |
| SN 1998S | 13.9 | 13.1 | 34.8 | 8.8 | 0.7 | −1.0 | 33.9 | 1.699 | 1.409 | 1.982 | 0.378 |

(Formal integrals; EWs in Å, emission positive, Tools/obs/iin_lm.py; the colour indices are flux
ratios of line-free windows to 5100–5300 Å.) The emitted reverse-shock spectrum moves from emB2's
red, truncation-made one (504–2000 Å 69 %, > 4000 Å 18 %) to the cooling flow (< 100 Å 61 %,
100–504 Å 33 %, > 4000 Å 0.3 %). None of the < 100 Å light escapes. The reverse shock is nearly
thin to it (4π∫J dν over 50–100 Å flat at 0.7–1.1e11 erg/s/cm² across cells 34–41). The cells
next to it are He III too (He II ground fraction 4–15e-6 in cells 32, 33, 42; He II optical depth
per cell at 228 Å 0.1–0.4, at 100 Å ≤ 0.03), so they let it through and run only warmer (3.2e4 K,
1.22 × emB2). It is absorbed one cell further on each side, by He II: in cell 43, the inner dense
shell (He II 12 %, τ₂₂₈ 3e4, τ₁₀₀ 3e3, τ₅₀ 380 per cell), and in cells 30–31 of the ejecta
(τ₂₂₈ 50–565). 4π∫J dν over 50–100 Å falls from 2.6e10 (cell 42) to 0.05 erg/s/cm² (cell 43). He II
absorbs mostly near its edge (mean absorbed photon 65 eV), so only ≈ 15 % of the absorbed energy
is photoelectron heat; the rest is ionization energy that comes back as the He II recombination
cascade (304 Å, which pumps the O III/N III Bowen lines, 1640, 4686). The heating of the thermal
balance per cell agrees with the He II photoelectric heating computed from the Monte Carlo J and
the saved populations (κ·J·V, hydrogenic cross-section): 6.6/7.7e40 (cell 32), 6.0/5.6e40 (33),
7.9/8.5e40 (42) erg/s, and in cells 30, 31 and 43 the balance's total exceeds the He II part. The
energy is conserved; there is no missing heating at the front. The emitted He II-ionizing photon
rate of the cooling flow (3.6e52 /s) sets the He II recombination count, about 0.16–0.2 of which
gives 4686 (case B): 2.4–3.0e40 erg/s expected, +1.7e40 erg/s measured against fwEmB2 (N III 4640
+2.3e40). He II 4686 and the 4660 blend grow with every iteration, away from SN 1998S, while the
continuum turns too blue (4450/V 2.17–2.19 against 1.70).

emB2 stays the analog, for three reasons. (1) It is closer to SN 1998S on every feature but
4770/V and B/V. (2) No numerical spectrum of CMFGEN model A (Dessart et al. 2016) is at hand.
Their Fig. 5 at 2.0 d (normalised and shifted, so no EW or colour can be read from it) shows
strong narrow Balmer and He I 5876/7065 lines and a weak or absent He II 4686/N III blend, so
emD is further from it than emB2, though both overpredict 4686. (3) Dessart et al. deposit the
shock power as heat in the shocked gas, not as a cooling-flow X-ray spectrum, so emB2's heat
deposition is the closer treatment to the reference. The absorption of the cooling flow in one
cell per side (τ₂₂₈ 3e4 in cell 43) is limited by the grid: a resolved dense shell and ejecta edge
would spread the reprocessing over a column of temperatures and ionization states. The count of He II
recombinations is set by the photons, not by the grid, so resolution should move the photoelectron
heat and the line ratios more than He II 4686 itself. The prescribed-cell option stays in place as a tool. Until a resolved
reverse shock exists, the analog's reverse-shock spectrum, and any quantity it dominates (the red
part of the optical continuum, the EUV that ionizes the dense shell and the inner forward shock),
carry this systematic.

### 4.12 IIn twin D16A02D: the narrow He II 4686 is too strong in the analog itself

The narrow component's share of a line is measured from the profile. The broad profile is a
quadratic in velocity fitted to v_c < |v| < v_b and interpolated under the core; the narrow flux is
∫(f − broad) over |v| < v_c; the total is the `Tools/obs/iin_lm.py` line flux. At v_c = 150 km/s
(v_b = 800):

| spectrum | Hβ narrow share | He II 4686 narrow share | He II narrow EW [Å] |
| --- | --- | --- | --- |
| fwEmB2 (analog) | — | 0.235 | 5.2 |
| fwEmD4 | — | 0.160 | 5.1 |
| fwEmE4 | 0.130 | 0.151 | 3.7 |
| fwEmF | 0.223 | 0.148 | 3.5 |
| SN 1998S +4.5 d (HIRES) | 0.133 | 0.082 | 0.76 |

The +4.5 d spectrum is the only one that resolves the core: at +5 d (LRIS, ~100 km/s pixels) the
instrumental profile spreads the narrow flux into the broad fit. The HIRES spectrum is not flux
calibrated, which moves a ratio within a 65 Å window little. The method returns the line-mask
share on the model: removing the NLTE lines at 4855–4868 Å (`in_fi_mask`) from cells 56–106
lowers the Hβ EW by 13 %, the same as its profile share. The narrow Hβ share agrees with SN 1998S.
The narrow He II is 4–7 × too strong in every run, the analog included.

The mask does not split the rest of each line. `in_fi_mask` removes the line-table opacity and
source, but not the formal integral's emissivity of trapped line photons scattered by electrons
(`trapped_es`, computed from the NLTE rates; 2.8e44 erg/s over all lines in fwEmE4). Masking
cells 56–106 or cells 1–55 removes 0.6 % and 0.1 % of N III 4640, 13 % and 0.5 % of Hβ, 14 % and
1.3 % of He II 4686. The rest, the electron-scattering wings that are characteristic of early SN
1998S, is that trapped emission. Masking cells 56–106 also leaves out the forward-shock cells
45–55, whose 120–127 km/s gas lands in the narrow core. That makes the 14 % a lower limit on the
narrow He II.

The narrow He II comes from the dense gas just outside the dense shell. Weighting cells by
n_e n(He III) V T^−0.9 gives 0.22 from cells 45–55, 0.47 from 56–59, 0.31 from 60–70, and nothing
farther out. Cells 46–56 are fully He III in emB2, emD_4, emE_4 and emF_2 (x = 0.999–1.000, T_e
22.4–23.8 kK, n_e 5.6–6.4e10 cm⁻³). The runs differ only from cell 60 outward, where little of
the line forms. The narrow EW does not follow the dense shell's temperature: cell 42 runs at 26,
32, 40, 34 kK and the narrow EW is 5.2, 5.1, 3.7, 3.5 Å.

He stays ionized there by photoionization out of He II n = 2. In cell 56 of emE_4 (hydrogenic
cross-sections, Monte Carlo J, saved populations):
- Ionizations: 2.2e-2 /s per He from the ground state, 4.1e-2 /s from n = 2.
- Recombinations: x(He III) n_e α_A = 7.3e-2 /s.
- Ground-state recombinations (α_1 ≈ 0.4 α_A) alone give ≈ 2.9e-2 /s, so the ground-state channel
  mostly recaptures the zone's own recombination photons. The net source is n = 2.
- Collisional ionization is ≤ 1e-6 of the total; T_e is not raised.
- He II n = 2 is depopulated mostly by photoionization (Γ₂ ≈ 4.4e5 /s, against β_Sob A ≈ 4e3 /s for
  304 Å and the 2s two-photon decay at 131 /s). So n₂/n₁ (1–3e-4) depends little on the 304 Å
  escape. He that recombines is re-ionized from n = 2 before it reaches the ground state.

The rates of the slow cells are consistent. Their lines have static Doppler profiles in the
transport (`in_nltex_dopz = 1`) and the Sobolev escape in the rates. The J_b of a static line is
the incident intensity outside the profile (`nxt_static_tally`, unit-tested). The Sobolev depth is
set by the lateral term v/r (1.1e-8 /s in cell 56), not by the small radial gradient
(qb/qv = −0.77, ⟨|Q|⟩ = 0.59 v/r): τ_Sob(304 Å) = 1.4e6, β = 4.3e-7. A static slab of the layer's
depth would escape about 5 × less.

The n = 2 ionization is driven by the 504–912 Å field. In cells 46–60 its J is 0.8–1.2 × B(T_e).
Scaled by r², 4πJ in that band is flat from the ejecta (cell 38, 7.3e12 erg/s/cm²) to cell 44 and
falls to 5.3e12 at cell 46. Its luminosity across cell 46 (≈ π r² 4πJ ≈ 1.9e43 erg/s) is larger
than the forward shock's whole injection. So ≥ 85–90 % of it comes from the dense shell and the
photosphere, at most ≈ 12 % from the forward-shock cells. In the inner CSM, photoionization heating
(4.6e-3 erg/s/cm³ in cell 46) balances recombination (3.2e-3), collisional (0.6e-3) and LTE-opacity
(0.7e-3) cooling. An estimate from the H and He ground and n = 2 rates gave ≈ 9 % of that heating
(He II n = 2 ≈ 3 %), so there is no thermal loop through n = 2. The rate dump (rdE: 2 iterations warm
from emE_4, `SL_RATEDUMP=46,50,56`) rules out the metals as the rest. Of the photoionizations per
volume in cells 46, 50 and 56, H makes 0.56, He II 0.42–0.43 and all metals 0.015 (O III 0.008). By
band, < 504 Å makes 0.14–0.15, 504–912 Å 0.40–0.41, 912–1600 Å 0.025 and > 1600 Å 0.41–0.43. Half
of the H I photoionizations come from its excited states; for He II, 0.30 come from the ground state,
0.30 from n = 2 and 0.34–0.36 from n ≥ 3. So the missing heating is most likely these excited-state
photoionizations of H and He II, which the first estimate left out. With a mean excess energy of
≈ 2 eV they give the right order (5e-3 against 4.6e-3 erg/s/cm³), but that energy is assumed, so
the budget is not closed exactly. He II electron-impact ionization (0.123 /s) balances three-body
recombination; the net ionization is photoionization against radiative recombination (0.094 /s).

Resolving the faces does not help (rzA: the 140-cell grid of §4.11, with old cell 30 nested ×4 to
its outer face and old cell 43 ×4 to its inner face, warm from emE_4, 2 + 2 iterations). Every face
cell has τ(228 Å) ≤ 0.9. The inner face of the dense shell heats to 38–46 kK, against 22 kK in the
unresolved cell. The He III → He II edge of the CSM moves inward by only ≈ 2 old cells. The narrow
share of He II rises from 0.151 to 0.162 and that of Hβ from 0.130 to 0.187 (SN 1998S +4.5 d: 0.082,
0.133). EWs in Å (N III 4640 / He II 4686 / blend / Hβ), fwRzA against fwEmE4: 19.6 / 22.3 / 57.6 /
12.8 against 17.6 / 24.6 / 57.2 / 17.7. These changes in Hβ, He II, the narrow shares and Hα/Hβ are
within the Monte Carlo scatter of the 2 d analog (below, **Noise**): a replica of emE_4 alone gives
Hβ 10.8, Hα/Hβ 1.27 and a narrow Hβ share of 0.179. Only the redder 4450/V of rzA (+0.11) is
significant. The face physics is not the lever.

The two shocks are injected differently. The reverse-shock cells (`in_shock_rs1/rs2`) emit their
power as CIE cooling-flow packets (§4.11). The forward shock receives the rise of the `lum` column
at cells 44–45 (1.47e43 + 2.7e42 erg/s) as heat (`ext_heat`), which holds them at 48 and 67 kK by
collisional line cooling. That is why their T_e is identical in all four runs.

The model's narrow gas also moves faster than SN 1998S's. Cells 45–80 of the Dessart input
structure move at 110–127 km/s; the narrow lines of SN 1998S come from ≈ 40 km/s gas. A v_c of
150 km/s therefore takes the forward shock and the CSM together in the model, but only the CSM in
SN 1998S.

The mismatch is the analog's own, not one introduced by the reverse-shock tests: the inner CSM is
fully He III because the 504–912 Å UV of the photosphere and the dense shell re-ionizes He II from
n = 2 faster than it recombines. The 0.08 narrow share of SN 1998S implies partly He II gas. The
levers are that UV field and the CSM's density and velocity, not the shock X-rays.

### 4.13 IIn twin D16A02D: continuum colour and Balmer decrement against SN 1998S

**Which spectrum is "+5 d".** `iin_lines.sn98s('50877.0')` takes the file covering most of
3800–7000 Å. That is `SN1998S_50877.0_x_2`, from Fassia et al. 2001 (MNRAS 325, 907), 3850–11129 Å,
in erg/s/cm²/Å; it is not LRIS. The LRIS spectrum of that night (`LRIS_3`) starts at 5164 Å. The
nearest LRIS spectrum with a blue side is `50878.0_LRIS_4` (+6 d, relative units). The HIRES
echelle spectrum at +4.5 d is not calibrated across orders. Its Hα/Hβ flux ratio, 0.95, differs
from 1.33–1.41 in x_2 and LRIS_4/6, so it is used only for ratios inside one window (the narrow
share, §4.12), never for EWs or ratios between lines.

**Lines against continuum.** Against x_2 at 15 Mpc, model/observed L of fwEmE4 (fwRzA):
- Continuum: 4050 Å 0.73 (0.70), 4200 0.83 (0.78), 4515 1.08, 5200 0.93 (0.90), 6100 1.12,
  6850 1.20 (1.27), 8000 1.19. The continuum level at V matches; the optical SED is too red.
- Line fluxes: N III 4640 1.28 (1.44), He II 4686 1.84 (1.68), Hβ 1.70 (1.24), Hα 1.16 (1.12).
  The blue EWs, ≈ 2 × those of SN 1998S, are line excess, not a faint continuum. Hα's EW agrees
  only because its 16 % line excess sits on a ≈ 20 % brighter continuum.
- Hα/Hβ flux: 0.95 in fwEmE4, but 1.36 ± 0.58 over three consecutive states (**Noise**, below),
  against 1.41 (x_2), 1.33 (LRIS_4), 1.38 (LRIS_6). The decrement does not differ significantly.
These ratios scale with distance squared; at 17 Mpc the lines are ×0.78.

**Reddening and distance** (the tools assume E(B−V) = 0.15 and CCM):
- Fassia et al. 2000 (MNRAS 318, 1093), from Na I D (W(D1+D2) = 828 ± 45 mÅ): host 0.20
  (+0.11/−0.08), total 0.22 (+0.11/−0.08), A_V 0.68, at d = 17.0 ± 1.2 Mpc (Tully 1988).
- Lentz et al. 2001: E(B−V) 0.15 (from Garnavich et al. 2000), d = 15.5 Mpc. Chugai et al. 2008:
  0.26. Milky Way alone (catalog): 0.020.
So the published total is 0.15–0.26.

**Colours.** Synthetic Bessell colours on the common range 3950–8900 Å (B−V / V−R / V−I, AB
offsets; only differences between rows mean anything):

| spectrum | B−V | V−R | V−I |
|---|---|---|---|
| fwEmE4 | −0.21 | −0.04 | −0.27 |
| x_2, E(B−V) 0.02 / 0.15 / 0.22 / 0.26 | −0.16 / −0.28 / −0.35 / −0.38 | −0.13 / −0.21 / −0.24 / −0.27 | −0.32 / −0.49 / −0.58 / −0.63 |
| LRIS_4, same | −0.20 / −0.33 / −0.40 / −0.43 | −0.16 / −0.23 / −0.27 / −0.29 | −0.43 / −0.60 / −0.69 / −0.74 |
| blackbody 10 / 12 / 15 / 20 / 30 kK | +0.13 / +0.03 / −0.06 / −0.15 / −0.23 | −0.07 / −0.13 / −0.18 / −0.24 / −0.28 | −0.24 / −0.36 / −0.47 / −0.58 / −0.68 |

The model's V−R and V−I are those of a ≈ 10 kK body. Its B−V is bluer, because the flash lines
fill the B band. At E(B−V) 0.22 the model is redder by 0.20–0.23 in V−R and 0.31–0.42 in V−I; with
the Milky Way's reddening only, still by 0.09–0.12 in V−R. A blackbody fit to line-free windows
gives 12.2 kK (fwEmE4), against 14.5–16 kK (E(B−V) 0.02) to 22–28 kK (0.15) for SN 1998S at
+5 to +7 d. In the optical, which is near Rayleigh–Jeans, that fit depends strongly on E(B−V).

**Where the light goes.** In the Monte Carlo spectrum of emE_4 (4.8e43 erg/s), 0.17 of L is below
912 Å, 0.52 at 912–2000 Å, 0.16 at 2000–3500 Å and only 0.15 longward of 3500 Å. The formal
integral fjE (1000–9000 Å) agrees. With this UV-peaked SED, the red optical colours are consistent
with L = 5e43 and a matching V: unreddened V at 15.5 Mpc is 12.50, against 12.83 observed in x_2.

**Transport.** The same state gives the same UV field in the formal integral and the Monte Carlo
(fjE: one pass, `SL_FIJCELL`, 1000–9000 Å, against the MC J of that state):
- FI/MC of 4π∫J dν per band is 0.98–1.00 in the ejecta (cells 25–38) at all bands, 0.95–0.98 in
  cell 42, and 1.00 ± 0.02 longward of 2000 Å everywhere.
- The excess at 1300–1600 Å from the dense shell outward (1.07–1.53) sits in the cores of
  C IV 1548/1551, O V 1371 and Si IV 1400. There the FI's J includes the photons trapped in the
  line, which the MC group J leaves to the escape probability.
- Optically thick UV lines (Sobolev, model atoms only) number ≤ 0.08 per Doppler width in
  1000–2920 Å (≤ 0.007 in the ejecta).
So the UV down-conversion bias found in line-dense Icn shells does not act here.

**Where the optical continuum forms.** The thermalisation depth τ_eff = ∫√(κ_a(κ_a + κ_es)) dr = 1
uses H bound-free (all 30 levels), free-free and optionally He II bound-free, with clump densities
× fcl. It lies in the ejecta: cell 18 at 5500 Å, cell 19 at 7000 Å (≈ 6000 km/s, T_e 18.5–20.5 kK).
Above it lie τ_es ≈ 13–15, and ε = κ_a/(κ_a + κ_es) is 1.1e-2 at 5500 Å and 1.4e-2 at 7000 Å. The
emission-weighted T_e of the optical continuum (a crude κ_a B e^(−τ_eff) weight) is ≈ 22 kK.

A two-stream (Eddington) solution along the radius uses the model's own ε_ν(τ) and T_e(τ),
(1/3) J'' = ε (J − B), with J = B at the inner edge and H = J/√3 at the surface. Its flux ratios
5500/7000 and 8000/7000 are 1.69 / 0.73 without He II bound-free and 1.80 / 0.73 with it, against
1.59 / 0.67 in the formal integral and 1.93 / 0.67 for a 12 kK blackbody. J/B at 7000 Å is 0.25 at
τ = 1 and 0.73 at τ = 10. The plane-parallel solution agrees with the formal integral within 6–12 %.
So the red optical tail comes from this structure: a dilute electron-scattering photosphere whose
thermalisation lies at ≈ 20 kK under τ_es ≈ 13–15, with ε rising to the red. It is not a transport
or opacity error, and the lever is the input structure (T_e and ρ at τ_es ≈ 10–15).

**Balmer decrement.** In the outer ejecta (cells 22–31, where the Balmer emission forms), b2 is
1.1–2.3, b3 0.92–1.23 and b4 0.85–1.08. τ(Hα) falls from 26 to 0.6 and τ(Hβ) from 3.9 to 0.09. S/B
is about the same for both lines: Hα 0.37–0.72, Hβ 0.35–0.71. Both lines are thick and equally
sub-thermal in 19–30 kK gas, so their ratio tends to that of B_ν Δν, ≈ 0.5 at 20 kK. In the dense
shell (cells 42–44) Hβ is more suppressed (S/B 0.12–0.38 against 0.17–0.59), and the local
decrement is 3.0. The net escaping emission Σ n_u A β hν V fcl (1 − J/S) gives Hα/Hβ 0.48 from the
ejecta and 3.0 from the dense shell, 0.63 in all (formal integral 0.95). In the ejecta J ≈ S, so
these per-cell nets are limited by Monte Carlo noise. This describes the single state emE_4. Over
three consecutive states the emergent Hα/Hβ is 1.36 ± 0.58, so the decrement is not measurably flatter
than SN 1998S's; the robust blue excesses are He II 4686 and N III 4640 (**Noise**).

**Noise.** The random streams depend only on the rank index (`rnd_init(in_nomp, impi)`, no seed
input), so a run with the same rank count and starting state repeats bit for bit. A replica with
`in_nomp = 2` was bit-identical: the build has no OpenMP and resets it to 1. The scatter therefore
comes from formal integrals on the states of consecutive iterations (fwEmE on emE_2, fwTsE on tsE,
fwEmE4 on emE_4: noise plus drift), mean ± σ in Å (emission +):
N III 4640 17.2 ± 0.7, He II 4686 24.1 ± 0.4, blend 55.6 ± 1.4, Hβ 14.2 ± 3.9, C III 5696 0.5 ± 1.2,
He I 5876 1.9 ± 4.3, Hα 36.0 ± 5.0, 4450/V 2.02 ± 0.05, Hα/Hβ (flux) 1.36 ± 0.58. A replica on two
ranks (`SL_NP=2`, which shares two of the three random streams with emE_4) adds a fourth sample and
gives similar σ. Against SN 1998S at +5 d (x_2: 13.9 / 13.1 / 34.8 / 8.8 / 0.7 / −1.0 / 33.9, 4450/V 1.70)
the excesses in He II, N III, the blend and 4450/V are significant; Hβ, Hα and He I are within
≈ 1.5σ. Hβ, Hα and the narrow Hβ share change by up to 40 % between random streams. A seed input
(a Fortran change) would give true replicas.

**The analog's L_bol.** The analog takes L_bol = 5e43 from Fassia et al. 2000 (above). That paper's
Table 4 gives the blackbody luminosity, fitted to the dereddened UBVRIJHK and integrated, "a large
extrapolation into the UV". It is 6.80e43 at day 11.3 after discovery (T_BB 18000 K), 5.30–5.35e43
at days 13.8–14.8 (15.5–15.7 kK) and 2.65e43 at day 23.4, at 17 Mpc. Their optical-only
luminosity (3500–25000 Å) is ≈ 2.2e43 at days 11–15. Nothing earlier is tabulated. So 5e43 is a
day-14 value at 17 Mpc, applied here at +5 d: a definition issue of the analog, not a physics bug.
A lower L would make the model fainter, not bluer.

**Line-list lines in the far UV.** The LTE line-list lines (the `bbext` lines of the NLTE ions above
their model atoms) scatter coherently unless they thermalise with ε = X/(X + β) (van Regemorter):
they cannot pass FUV energy redward through other lines. On the 20 d state jt6 they carry ≈ 19 % of
the J-weighted line interactions at 1150–2000 Å (Σ(1 − e^(−τ)), Sobolev), with ⟨ε⟩ ≈ 9e-4; the
model-atom lines, which do fluoresce, carry ≈ 81 %. A known, second-order gap. (That count read
column 9 of the 20-column `input.str` of D16A20H, the H mass fraction 0.626, as fcl; it scales the
optical depths of both kinds by 1.6 alike, so the split is unaffected.)

**Open: the shared-physics benchmark.** No CMFGEN spectrum of model A at 2 d is on disk, only the
Hα region of Dessart et al. 2016's Fig. 6 and the structure of Figs 3–4. Whether CMFGEN gives the
same red tail on this structure needs our own CMFGEN run of it (§9g).

### 4.14 IIn twin D16A02D: no top cores in the prescribed shock cells (`in_shock_nocore`, negative)

`in_shock_nocore = t` drops the truncated-top core opacity only in the prescribed shock cells
(src_tsh > 0), where the earlier diagnosis (4.11) put the reverse shock's self-absorption. On the
2 d working state emE_4 (CSM ×0.3, fcl 0.1), one Monte Carlo chunk (emN_1) has these effects.
- The reverse-shock cells cool: c34 102 → 68 kK, c38 144 → 96 kK, c41 117 → 78 kK.
- Their neighbours heat: c33 41.7 → 62.6 kK, c42 39.8 → 59.7 kK. T_e over emB2's is 2.34 and
  2.27 there, so the run stopped on the T_e gate.

The formal integral on that state (fwEmN) is compared with the three-state σ table of emE_4.

| | emE_4 | fwEmN | SN 1998S direction |
|---|---|---|---|
| N III 4640 (Å) | 17.2 ± 0.7 | 20.3 | away |
| He II 4686 (Å) | 24.1 ± 0.4 | 21.8 | toward, but the narrow-line flux is unchanged |
| blend 4660 (Å) | 55.6 ± 1.4 | 55.0 | no change |
| Hβ (Å) | 14.2 ± 3.9 | 14.2 | no change |
| Hα (Å) | 36.0 ± 5.0 | 37.6 | no change |
| 4450/V | 2.02 ± 0.05 | 2.21 | away (emB2 1.74) |

FI/MC at 3500–10000 Å is 1.029, so the energy is consistent. The narrow 4686 flux is 1.538e40
against 1.531e40 erg/s, so the lower He II EW is a brighter continuum, not a weaker line. The
narrow He II excess does not come from the shock cells' top cores. The flag stays in the code,
default off; it is not used for the analog.

### 4.15 IIn 20 d analog (D16A20H): the far-UV excess is EUV leaking through the CDS (open)

The 20 d analog applies the 2 d recipe (emE_4 input.par) to D16A20H with an fcl column.
- Unshocked CSM c63–120: ×0.3 in mass, fcl 0.1. It was carried over from the 2 d analog for
  consistency, not tuned at 20 d.
- L_bol 2.377e43, the structure's own.
- The shock luminosity is injected as prescribed CIE cells (T uniform in [T_e, 5e7 K]).
- It is judged against SN 1998S at +24 to +28 d and against the STIS far-UV share.
  - The far-UV share is L(1150–2000)/L(1150–10000): 0.065 in STIS.
  - The flash lines are N III / He II / blend, at 2.8–4.4 / 2.0–3.5 / 7.5–12 Å.

| run | change | FUV share MC / FI | N III / He II / blend (FI) | FI/MC (1150–2000 / 2000–3500 / 3500–10000) |
|---|---|---|---|---|
| e20iF | CIE in c57–61 | 0.41 / 0.41 | 48 / 33 / 110 | 1.07 / 1.06 / 1.05 |
| e20iC | c60's excess mass into c59, injection in c57–59 | 0.30 / 0.32 | 33 / 19 / 72 | 1.23 / 1.09 / 1.08 |
| e20iB | e20iC with fcl 0.1 in c57–59 | 0.29 / 0.28 | 8.5 / 5.8 / 20.5 | 1.40 / 1.62 / 1.40 |

In e20iB the FI and MC part by 40–60 %, so its formal-integral flash EWs are not reliable. The
cause is not diagnosed.

**What ionizes the shell.** The CDS has no Fe II anywhere from c46 out. Fe III lies only at
τ_es ≥ 6.4, and Fe IV–VI from c58 out. Clumping c57–59 (e20iB) moves c59 from Fe IV 0.72 / V 0.20
to Fe IV 0.90 / V 0.09. The rate of H-ionizing photons through the CDS outer face is
4πr²·4πJ/hν below 912 Å, an upper bound on the net outward rate.
- e20iC: 6.8e53 s⁻¹. e20iB: 2.2e54 s⁻¹.
- A blackbody at T_eff 10.7 kK over the photosphere gives 2.4e50 s⁻¹.
The shock's EUV crosses the CDS without being thermalised, and clumping the CDS at fixed mass
lowers its volume-mean opacity and raises the leak ×3.

**The CSM cannot form an Fe III curtain.** Fe III → IV needs λ < 404 Å. In e20iB at c62–63,
4πJ(228–404 Å) is 7.6e8 and 6.5e8 erg/s/cm². The CSM is He II throughout (He I < 0.005) and
x(H I) ≈ 8e-8.
- Scaled on c57's Fe IV/III, Fe IV/III ∝ J/(α n_e) gives ≈ 4e3 at c63. Fe III needs J(228–404)
  cut by ~4e3, τ ≈ 8.
- Photons vs the CSM's recombinations (c63–120), per second:
  - He-ionizing (228–504 Å): ≈ 9e51 (upper bound) against 1.6e52 He⁺ → He⁰ recombinations
    (case B, clump n_e). He stays He II anyway, so He I is kept ionized by more than this
    ground-state budget (not traced).
  - H-ionizing: 1.2–1.7e54 at c62 (upper bound) against 1.1e53 H⁺ → H⁰ recombinations. The net
    Lyman continuum escaping to infinity in the Monte Carlo is 1.1e53 s⁻¹, so the CSM's capacity
    is of the order of what escapes. τ(912 Å) from outside is 0.22 at c60.
  - (The first version of these numbers took the volume-mean n_e of `output.profile` as the clump
    n_e and was 10× low in the fcl 0.1 cells.)
- In ionization equilibrium the neutral absorbing column scales with the emission measure. The
  ×0.3 / fcl 0.1 CSM keeps 0.9 of the unscaled emission measure (8.2e65 against 9.2e65 cm⁻³;
  N_H 8.2e23 against 2.75e24 cm⁻²; τ_es 0.71 against 2.35). The unscaled CSM would therefore
  fall short of absorbing the EUV as much as the scaled one. The scaling is not the leak.
- The lever is the EUV source and its absorption at the CDS, not the CSM mass.

### 4.16 IIn 20 d analog: local detailed balance overheats the τ(912) ≈ 1 layer of the CDS (diagnosed; LDB off costs the ejecta; in_te_ldbself tested, not sufficient)

e20iBA (e20iB with the shock injection in c58 and rs 57–58) still has c59, where the escaping Lyman
continuum forms (τ(912) from outside: c60 0.23, c59 10.6, c58 51), at T_e 22.7 kK with T_root 28.7 kK.
Its π-heating in the thermal balance (`output.tebal_*`, ×V×fcl) was 1.6e46 erg/s against 1.7e44 from
the Monte Carlo J (`output.nltex_jmc`) with the atoms' cross sections, and against 4.3e44 of cooling;
in c57 1.44e45 against 1.38e44. Elsewhere (c55, c58, c60–63) the two agreed to 10–15 %.

**Diagnostic e20iBL** (one chunk warm from e20iBA_2, input only, `in_nltex_ldb = 0`, all else equal):

| cell | T_old → T_e (kK) | T_root (kK) | π-heat tebal / from J (erg/s) |
|---|---|---|---|
| c57 | 23.8 → 18.6 | 14.4 | 1.68e44 / 1.43e44 |
| c58 | 18.2 → 16.5 | 14.9 | 4.63e44 / 4.36e44 |
| c59 | 22.7 → 18.7 | 15.4 | 1.14e44 / 1.02e44 |
| c60 | 15.5 → 15.8 | 16.1 | 1.44e40 / 1.29e40 |
| c61 | 15.7 → 15.5 | 15.3 | 1.77e40 / 1.57e40 |

- With the LDB off, both heatings use the Monte Carlo J, so their agreement mainly checks the
  per-band estimate. The 100× gap in c59 with the LDB on is entirely the LDB J.
- The balance T of c57–59 falls from 23–29 kK to 14–15 kK. T_e moved only one damped step in this
  chunk, so the cells are not yet at T_root.
- The escaping LyC changes little: L(<912) 2.55e42 against 2.74e42 erg/s, Q 1.01e53 against
  1.08e53 s⁻¹. The MC FUV share L(1000–2000)/L is 0.240 against 0.253 (same estimator).
- Fe in c59 is still Fe IV 0.95 / III 0.04 at the unconverged T. No change in Fe IV yet.

**Three chunks with the LDB off** (e20iBL_3, then the formal integrals fwE20BL/fuE20BL):
- T_e / T_root (kK): c57 15.9/14.5, c58 15.5/14.5, c59 15.0/13.9, c60 15.9/16.0. The π-heatings still
  agree within 4 %.
- Fe III/IV: c57 0.85/0.15, c58 0.57/0.42, c59 0.23/0.77 (e20iBA 0.03/0.97). c60 out stays Fe IV.
- Escaping LyC: L(<912) 2.38e42 erg/s, Q 9.5e52 s⁻¹.
- FUV share L(1150–2000)/L(1150–10⁴): Monte Carlo 0.216, formal integral 0.250 (e20iBA
  0.263/0.269; STIS 0.065). FI/MC 1.58 / 1.45 / 1.22, a larger split in the far UV than e20iBA's
  1.39 / 1.42 / 1.31.
- Flash lines (formal integral, N III / He II / blend / Hβ / Hα): 7.2 / 2.2 / 14.1 / 1.2 / −1.0 Å
  (e20iBA 6.9 / 9.7 / 23.1 / −2.5 / 4.9; SN 1998S 2.8–4.4 / 2.0–3.5 / 7.5–12 / 2.1–2.5 / 0–3.9).
  In the Monte Carlo they scatter by 5–10 Å per iteration.
- UV EWs (FI; N V / Si IV / C IV / He II 1640 / Mg II): −20.7 / 1.6 / −18.8 / −7.0 / 2.2 Å
  (e20iBA −20.8 / 30.9 / −7.5 / −6.0 / −0.3; SN 1998S 4.1 / 3.5 / −6.4 / 2.8 / −7.0).
- B−V 0.04, V−R −0.25, both unchanged.
- **The cost.** Without the LDB the deep ejecta cool every chunk: c1 22.1 → 18.1 → 15.8 → 14.5 kK,
  c30 19.8 → 17.1 → 15.8 → 14.7 kK, and they are still drifting. This is the case-A loss of the
  thick continua that the LDB was adopted for (§4.4). The T_e steps in c40–56 scatter twice as
  much: median 0.007–0.013 against 0.004–0.005. Part of the drop in the FUV share may therefore
  come from the cooler ejecta and not from the CDS layer; the two are not separated.
- So `in_nltex_ldb = 0` is not a recipe. The fix has to keep the LDB and make the thermal balance
  consistent with it, and it should reproduce the CDS result above with the ejecta held.
- The outer CSM (c96–120) drifts in both e20iBA and e20iBL (c96 160 → 35 kK over five chunks). It is
  not converged, and that is not specific to the LDB.

**Where the LDB enters.** `nxt_ldb` (nltextrmod.f90) sets J = Λ*S + J_ext in groups with τ ≥
`in_nltex_ldb` across the cell. With DDMC, Λ* = 1 and J = S, where S is the source function of the
populations and T with which the packets ran (the previous iteration). The statistical equilibrium
removes the cell's own re-absorbed recombinations per level (`nxt_ali_cell`; nltexmod.f90 ALI block
after the rate sums, `gsf`/`dal`). The thermal balance (`te_terms`, tebalmod.f90) does not: it heats
with the full J = S(T_old, n_old) in `terms(2)` and cools with the full recombination rate at the
trial T in `terms(3)`. In a Λ* = 1 group, heating and cooling should cancel at any trial T. Here the
heating is frozen at the old, hotter state, and the populations are those of a statistical
equilibrium without that self-photoionization. The result is net heating that holds the layer hot.

**CMFGEN at 20 d.** The recorded CMFGEN D16A20H spectrum (FIX_T, no shock deposition) has
1000–2000 Å 6.3e42 of 2.47e43 erg/s, a share of ≈ 0.26, the same as SuperLite. So the gap to SN
1998S's far-UV share is not specific to SuperLite. It is set by the structure and T at τ ≈ 1.

**Fix (implemented, off by default; tested, does not cure the overheating).** `in_te_ldbself = t` (tebalmod `te_ldbself`)
takes each NLTE level's own on-the-spot recombination cycle out of the thermal balance in the
groups with Λ* ≥ 0.99, with the same share as the statistical-equilibrium ALI,
f_g = Λ*_g min(1, n_l σ_g/κ_g), where n_l is the trial population:
- the photoionization heating by the level's own recombination photons is removed at the
  temperature, populations and n_e that S was computed from (T_old, the cell's populations before
  the solve); this is the part of J = S that the level emitted itself;
- the recombination cooling into those photons is removed at the trial T and populations.
The two cancel at T = T_old, so only the mismatch between a heating frozen at T_old and a
cooling that follows T goes away. Each removal is capped at the level's own heating or
recombination cooling (Monte Carlo noise of κ). Cross-level and cross-element absorption of the
cell's emission in those groups, and J_ext, stay in the heating. With the flag off, the three IIn
regression states are byte-identical (FI spectrum, fi_jes, fi_jcheck) and pass `regress_analogs`.

**Test e20iBS (negative).** Two chunks warm from e20iBA_2 with the flag on, LDB at 30, all
else the same. The CDS stays hot: c57/58/59 T_e 26.1/20.4/21.8 kK with T_root 26.7/21.9/25.4 kK
(e20iBA_2: 23.8/18.2/22.7), not the ≈ 14 kK of the J-based balance. The tebal photoionization
heating, times volume and filling factor, is 1.3e45/3.8e45/3.8e45 erg/s, against
1.2e44/4.4e44/1.2e44 from the cell's Monte Carlo J and the same populations: still 9–31 times
too high. Per volume it moved c57 69→63, c58 21→181, c59 760→182, so the per-level
self-cycle is not the main part of the excess. The ejecta c1–56 stay within 4.7 % rms of
e20iBA_2, except c32 (−17 % then −25 %, a drift) and c38–40 (±8–11 %). The escaped 912–2000 Å
emission is unchanged (6.73e42 against 6.69e42 erg/s), and so is the far-UV share. The removed
heating and cooling (`te_ldbrm`) are summed but not written out, so the size of the removal
is not measured. The next step is to print that sum and the per-group heating with Λ* = 1,
to find which groups carry the excess. The flag stays off. emB2 stays the 2 d analog and
e20iBA the 20 d state.

**Diagnostic (`SL_LDBDIAG`).** Setting the environment variable `SL_LDBDIAG` to a comma list
of cells (e.g. `57,58,59`) makes the last NLTE iteration write `output.ldbdiag_NNNN` for each
listed cell. Its header gives T_e, T_old, `te_ldbrm` and the te_terms totals. Each group row
gives the wavelength, the final J, then from `nxt_ldb`: τ, Λ*, the Monte Carlo J before the
DDMC lump, the lump share, J_ext, the thermal and non-thermal-bound-free source functions,
the line η and κ, the total κ and the final S. It also gives the photoionization,
dissolved-continuum and stimulated-recombination heating from te_terms in that group. Each
level row gives n·w, its photoionization, dissolved and stimulated heating, and the part
`in_te_ldbself` removes. Without the variable nothing changes. Regression ryE8/ryJT6/ry40c
is byte-identical to before.

**Result e20iBD_1** (one chunk warm from e20iBS_2, flag on, cells 57–59).
- **The LDB is not the source.** The Λ* ≥ 0.99 groups carry only 4.8/13.7/2.6 % of the photoionization heating. The thick-group treatment is not where the excess comes from.
- **H I ground dominates.** 60–90 % of the heating comes from the H I ground state at 504–912 Å.
- **The formula is right.** te_terms equals n₁·σ·J, computed from the same J, to 7 %.
- **The J in those groups is about 2× the Monte Carlo J.** In those groups Λ* = 0 and there is no J_ext, so this J is the `in_nltex_fij` formal solution (5–912 Å). In c58, 51 groups at τ 26–38 have no Monte Carlo J and get their J from the DDMC lump.
- **Same-state check.** On BD's own final state, the J-based heating agrees with te_terms in c57 and c59 to 8 %: 1.31e44 against 1.41e44 erg/s, and 0.94e44 against 1.02e44.
- **c58 is the exception.** It differs by 3.3× (4.7e44 against 1.54e45), and its H I ground population in te_terms is 3.3× the written one (8.6e7 against 2.6e7 cm⁻³). The T_e solve reports one cell with unconverged trial populations.
- **The 9–31× of e20iBS_2 was mostly not physics.** It was the difference between the trial populations the thermal balance uses and the final written state, in an NLTE that is not converged (median change 0.4–0.5 against `in_nltex_tol` 0.02, 7–35 cells at the iteration limit).
- **In BD c57 and c59 relax.** T_root falls to 17.0 and 15.4 kK, close to the J-based ≈ 14 kK.

What remains:
1. Make the thermal balance use converged populations, or check how the trial populations converge.
2. Test the fij formal-solution J (≈ 2× J_MC in the Lyman continuum) against the Monte Carlo J. U0 runs with fij 0.

**U1 and the top-state shells on the 20 d U0 state (u1c_6, u1t_6; 2 iterations each from u0e20_5).** U1 (`in_nltex_ovlsame = f`, `in_nltex_dopz = 3`) heats the outer CSM: T_e / root (kK) of cells 94, 95–105 go from 40.8/47.5, 45–46/56–58 (u0e20_5) to 57.4/80.6, 66–69/94–146 (u1c_6). Cells 110 and 115 rise by the 1.5× step limit to 92.3/88.2 kK without a root, the values of the ion-ladder run u0x_1, so the u0x_1 heating came from these two keys, not from the ladder. The shell (cells 56–63) moves by ≤ 0.5 kK except cell 61 (71.8 → 73.6 kK); the deep ejecta by ≤ 4 %; MC FUV share 0.319 → 0.331. Adding `in_nltex_topcore = t` (u1t_6: the core shells of the top states left out of the opacity) lowers the roots where the top states hold the gas: cell 61 75.4 → 57.1 kK (T_e 64.0), cells 94–100 by 12–17 % (c95 95.0 → 81.6), cell 120 55.8 → 10.6 kK; cells 62–63 warm (31.8/32.6 → 37.4/45.1). Cells 105–119 are unchanged (no root in 108–119), FUV share 0.333. So the absorption of the top-state shells without emission is part of the outer-CSM heating, not all of it, and leaving it out is not the cure (it removes real opacity); the energy-conserving re-emission (`in_nltex_topemit`, designed, not yet coded) is the test that remains. Which U1 key heats cells 94–119 (u1a_6: U1 + `in_nltex_dopmc = 0`, no static-line cells; u1z_6: U1 with `in_nltex_dopz = 1`, H and He lines static too; both 2 iterations from u0e20_5): T_e / root (kK) of cells 94, 95, 100 are 49.1/59.0, 56.4/70.2, 57.3/71.1 with dopmc 0 and 58.7/84.5, 67.5/100.3, 67.6/99.0 with dopz 1, against 57.4/80.6, 65.7/95.0, 65.7/93.7 for U1 and 40.8/47.5, 45.4/56.1, 46.1/57.9 for U0. Cells 105–119 are the same in all three U1 runs (cells 108–119 at the 1.5× step limit, no root). Static H/He lines therefore do not cool the coasting CSM (they warm it slightly); the static metal lines (dopz 3, dopmc 2) supply part of the heating of cells 94–100, and `in_nltex_ovlsame = f` the rest, including all of cells 105–119. Shell and ejecta are unchanged to 0.2 kK. MC FUV share 0.346 (dopmc 0) and 0.341 (dopz 1). FI on the u1a_6 state (nes 0, `in_fi_hotscale = f`): FUV share 0.374 (1150–10000 Å), EWs (`iin_lm.py`, Å) N III 20.3, He II 16.2, blend 48.8, Hβ −1.0, C III 0.0, He I −1.1, Hα −10.4 (MC of u1a_6: 17.4 / 13.4 / 42.5 / −3.4 / −1.1 / −2.9 / −14.2; U0 MC u0e20_5: 30.0 / 25.4 / 80.8 / 1.8 / 0.3 / −1.5 / 9.0).

**The no-root cells 108–119 are lumg injection, not line physics (u1o_6, u1L_6).** In every U1 run, the tebal terms of cells 108–119 (and cell 72) are dominated by the lumg external heating `ext_heat` (10⁻⁷–3·10⁻⁶ erg s⁻¹ cm⁻³, against ≲10⁻¹³ for every other term). That is why the cells sit at the 1.5× step limit with no root. The source is the hydro structure: the luminosity column of the CMFGEN D16A20H input (`grd_lum`, L at the inner cell edge; `grd_emit(i) = max(0, L(i+1) − L(i))`) still rises in the coasting outer CSM. That rise is reprocessed shock radiation, not dissipation, so SuperLite injected it a second time as heat. Rule for every class: `Tools/lum_redistribute.py IN OUT RS1 RS2` moves the positive luminosity steps outside the shock cells rs1..rs2 into those cells, in proportion to their own steps, and keeps L_bol and every other column unchanged. On model A at 20 d (rs 57/61) it moves 1.04·10⁴² erg s⁻¹ (4.35 % of L) from cells 72, 108, 110, 112, 115, 118 and 119 into cells 57–61 (×1.051). u1o_6 is U1 + `in_nltex_dopmc = 0` + `in_nltex_ovlsame = t`, run on the original structure. u1L_6 is the same keys on the redistributed structure. Both ran 2 iterations from u0e20_5. T_e / root (kK) for u0e20_5 | u1o_6 | u1L_6: cell 105 45.7/57.2 | 57.4/72.0 | 56.8/70.6; cell 108 63.0/– | 94.6/– | 66.4/70.0; cell 115 58.8/– | 88.2/– | 60.4/62.1; cell 119 57.6/– | 86.4/– | 52.5/47.8; cell 72 21.3/21.5 | 21.6/22.0 | 17.6/14.6. The redistribution gives every outer cell a root at the U0 level and leaves the shell unchanged to 1 kK (cell 61 74.8/77.9). The earlier attribution of cells 105–119 to `in_nltex_ovlsame = f` is therefore corrected: overlap (ovlsame t) restores only cell 105 (68.6 → 57.4 kK), and cells 108–119 were injection. Cells 94–105 stay about 11 kK above U0 in u1L_6 (mean 56.6 against 45.6 kK). Their tebal balance is set by the absorption-only terms of the opacity (top-state and inner-shell core absorption in `capabs` with no `capemit` counterpart). MC FUV share is 0.309 (u1o_6) and 0.306 (u1L_6). The FIs on u1L_6 (nes 0, `in_fi_hotscale = f`, dv 20) give FUV share 0.339 (fuU1a 0.374, SN 1998S 0.065). EWs (`iin_lm.py`, Å) N III / He II / blend / Hβ / C III / He I / Hα: FI fwU1L 32.1 / 21.6 / 75.8 / 3.1 / 4.9 / 2.6 / +1.1; MC u1L_6 30.7 / 22.5 / 74.2 / 1.4 / 4.7 / −0.3 / −0.9; MC u1o_6 33.2 / 23.8 / 80.6 / 7.8 / 0.05 / −0.2 / −3.5. The published CMFGEN model A 20 d spectrum (digitised Dessart+16 Fig. 5, same windows) gives −0.1 / 0.1 / 0.1 / 0.7 / −0.0 / 0.4 / 1.5. So the Hα absorption of u1a_6 (FI −10.4) is gone, and Hα in the FI is within 0.3 Å of the published model. Both are far below SN 1998S, which is a property of the model, not of SuperLite. The remaining SuperLite-specific discrepancy is the flash-line strength (blend ~75 Å against ~0) and the FUV excess, both formed in the overheated cells 94–105. u1L_6 is the IIn day-20 U1 baseline.


**Absorption-channel diagnostic and two energy-conserving options (`in_te_ldiag`, `in_nltex_topemit`, `in_nltex_corent`; all off by default).** `physical_opacity_nlte.f` now keeps, per group and cell, the opacity of five channels that enter `capabs` with no or a different `capemit` share: (1) inner shells of the NLTE ions, (2) core shells of the top states, (3) LTE bound-free absorption of non-NLTE elements (ground-level population), (4) the same channel's emission (Saha ground state), (5) the thermal share of the LTE lines. They are stored in `gas_capch` (`nltextrmod`).
- `in_te_ldiag = t` writes `output.teldiag_NNNN`: per cell, the contribution of each channel to the `lte_net` term of `te_terms`, split below and above `in_nt_emin`, with the same `J` and heat share `fh` as `te_terms`, plus the remainder and the top-state scale. It changes nothing else.
- `in_nltex_topemit = 'kirc'` adds re-emission κ·B for the top-state core shells (Kirchhoff, as for every thermal channel). `'econ'` scales that emission per cell by s = ∫κJ dν / ∫κB dν from the Monte Carlo J of the previous iteration, so the channel emits what it absorbs and adds no net heat. The thermal balance then removes it from both `capabs` and `capemit`. The formal integral uses `grd_capemit` and so the same s (with `fi_only` the restart J sets it).
- `in_nltex_corent = t` routes the core-shell absorption below `in_nt_emin` through the non-thermal deposition (`edep`, then the Spencer-Fano or SvS heat share) instead of local heat, and removes it from `capabs`. With `topemit = 'none'` the top-state core shells are included. The full photon energy hν is deposited. For Z ≤ 14 the K-shell vacancy decays by Auger emission with yield > 0.9 (ω_K: C 0.003, N 0.005, O 0.008, Ne 0.02, Si 0.05; Krause 1979), so the energy stays with the electrons. Fe-group K-shell fluorescence (ω_K ≈ 0.3) escapes and is not subtracted: a caveat for metal-rich compositions. The extra ionization stage of Auger ejection is not in the rates yet (later work).

Check: flags off, the Monte Carlo restart run mxN is byte-identical to mzN in all 31 outputs. The FI regression rxE8/rxJT6/rx40c is identical to rnE8/rnJT6/rn40c and `regress_analogs.py check` passes for D16A02D, D16A20H and D16A40.


### 4.17 Monte Carlo noise of the outer-CSM X-ray heating: hard-band shock sampling (`in_shock_hfrac`, adopted in U1) and K-shell fluorescence (`in_nltex_kfluor`, off: open)

**Why the outer CSM swung between iterations.** At 20 d the shock cells 57–61 already receive 90 % of the 262,143 packets per iteration, so stratifying packets by cell would gain nothing. The noise is spectral: the 7–20 keV band, which the Fe K shell absorbs in the coasting CSM (about 2/3 of the opacity at 8–15 keV), carries only 2.6 % of the shock CIE energy (bands < 0.1 / 0.1–1 / 1–4 / 4–7 / 7–20 keV: 0.17 / 0.39 / 0.34 / 0.068 / 0.026). About 22 such packets per iteration reach beyond cell 80. The random seed was also the same in every run, so restarts did not give independent realisations. In ldL_7 → ldL_8 (identical keys) the mean T_e of cells 94–105 moved 67.4 → 60.3 kK, with T_root − T_e of +10 to +15 kK and then −6 kK.

**Options (commit be57f2d; all off by default, flags-off output bit-identical, IIn regress checks pass).**
- `in_shock_hfrac` f, `in_shock_hemin` E (eV, default 7000): the shock CIE photon energy is drawn from the mixture (1 − f)·p(ν) + f·p(ν | bins wholly above E)/P_h. The packet weight is 1/((1 − f) + f/P_h) in the hard bins and 1/(1 − f) elsewhere, so the expected emitted spectrum is unchanged and only its variance moves. With f = 0.3 the 7–20 keV band gets about 11× more packets.
- `in_rnd_offset` n: the seed becomes impi + nmpi·n, for independent realisations of the same model.
- `in_nltex_kfluor = t`: K-shell photoabsorption on NLTE elements with Z = 20–30 re-emits a Kα photon (E_Kα = 10.2 (Z − 1)² eV) with the fluorescence yield ω_K = Z⁴/(Z⁴ + 8.9·10⁵) (Ca 0.152, Fe 0.339). That share leaves the deposition, `capabs` and the non-thermal rates. Until now 100 % of the absorbed energy was deposited, which overestimates the Fe K heating by about ω_K.

**Test on the u1L_6 → ldL_8 state (20 d, 2 iterations each, `in_rnd_offset` 1).** kfH = `in_shock_hfrac` 0.3. r²J(7–20 keV) beyond cell 80 is 1.4–1.8·10³⁸ erg s⁻¹ (4π r² ∫J dν; ldL_8 1.2–1.3, ldL_7 1.6–1.9), within the earlier spread, so there is no bias. The mean T_e of cells 94–105 is 59.7 kK, with T_root − T_e of −0.4 to −0.8 kK (ldL_7/8: up to ±15 kK). The optical spectrum (band fluxes 3700–9000 Å and L_3500–10000) is within run-to-run noise. **`in_shock_hfrac = 0.3` is part of the U1 numerics from here on, for every class** (variance reduction only, not a per-class knob).

kfK = kfH + `in_nltex_kfluor`. The Kα line raises r²J(4–7 keV) by 10–48 % in cells 66–80 and lowers it to 0.75× beyond cell 94, and 7–20 keV is unchanged. But the outer CSM heats instead of cooling: mean T_e 63.4 kK (roots 66–68 kK, still rising), with LTE-opacity heating +19 % and NLTE photoionisation heating +41 % in cell 100 at EUV J equal to 1 %. The heating sign is not understood (candidate: less non-thermal ionisation leaves more He⁺/H⁰ to absorb), and the energy of the re-emission path has not been checked yet. kfluor stays off until both are resolved.

### 4.18 Energy of the inner-shell photoionization, the top states' re-emission scale, a per-cell FI emission table, and the J averages at a warm start

Four changes in one package (scratch build pk5; all but the last off by default):

- **`in_nltex_coreheat` (default f).** The core-shell (Verner & Yakovlev 1995) absorption of the NLTE ions heated with all of hν, while the Auger rule (`in_nltex_auger`, on) also puts the ion up one stage (3 electrons) or two (4 or more), so the ionization energy ΔI of those stages is stored in the populations and returns as recombination radiation: ΔI was counted twice. With the switch the NLTE ions' core absorption heats with the weight 1 − ΔI/hν per group (channel 6 of `gas_capch`: the ΔI/hν share, taken out of `capabs` in `te_update`); ΔI is the sum of the model ions' `chi` over the Auger stages (none past the top state). The top states have no model ion above them, so their core absorption changes no population; with `in_nltex_topemit = 'none'` they heat with the same weight, ΔI of the one or two stages above from `data.ion` (no energy there: ΔI = 0, logged), and re-emit the ΔI share as their recombination continuum κ₇B_ν(T_e), scaled per cell so that 4π∫κ₇J dν of the last Monte Carlo J returns (channel 7, scale `gas_topdi`; Kirchhoff before the first Monte Carlo J), out of the thermal balance as `'econ'`. With `in_nltex_kfluor` the K-α share is also out (hν − ΔI − ω_K E_Kα); not with `in_nltex_corent`, which takes the core shells into the non-thermal deposition. Off: as before.
- **Overflow guard of the re-emission scales.** s = ∫κJ dν/∫κB dν (`'econ'` and channel 7) overflowed where B_ν(T_e) of the shells' X-ray groups underflows against their J (cool cells); now s = 1 (Kirchhoff) there, counted in the log. Unchanged wherever the ratio is finite.
- **`in_fi_cellem` (diagnostic, default f).** `output.fi_cellem`: per cell and band (edges 0, 100, 504, 912, 1150, 2000, 3000, 3500, 10⁴, 3·10⁴ Å) the energy that the formal integral's source functions emit, 4πV∫η dν: true continuum, scattering (LTE expansion lines and electrons, of the Monte Carlo J), the NLTE lines that the rays reach (4πV K ν S/c, with and without the Sobolev escape probability β), and the continuum absorption of the Monte Carlo J. Against the Monte Carlo's emission per cell and group (`output.src_luminos`) it locates where the formal integral and the Monte Carlo spectra part (§4.15 and the +30–35 % far-UV excess of the FI over the Monte Carlo at 2 d).
- **`in_nltex_jseed` (default t).** A warm start's saved J seed the running averages of `in_nltex_javg`/`in_nltex_jbavg` (`nxt_seed_javg`, after the weights are set): the first Monte Carlo estimate of a continued run enters with weight 1 − javg, as in an uninterrupted run. Before, it entered with weight 1, and the first solve of every chunk jumped (day 2, U1: median undamped change 0.099 at the end of one chunk, 0.31 and 0.21 at the first solve of the next two). Lines without a saved J are not averaged. f: as before.

Checks: with the switches off (`in_nltex_jseed = f`, coreheat f, cellem f) a 2-iteration MC run from u1d2_s26 is bit-identical to the committed build in all 33 compared output files; with the defaults (jseed on) the outputs differ, as intended. The FI regression of the three IIn analogs (iin_D16A02D, iin_D16A20H, iin_D16A40) passes with fi_spectrum, fi_jes and fi_jcheck identical. (A)+(B) on the 40 d state u1d40_x against a control: pending.

## 5. Running

Build type: CMake now builds Release (-O3) unless `CMAKE_BUILD_TYPE` is given;
before, a build without it had no optimization (-O0). On toy01 (t01 atoms, 2
ranks, 2¹⁸ packets) -O3 takes 1234 s for two iterations against 1820 s at -O0
(transport 1.43 times, the NLTE update 2 times faster), with identical results
for the same random numbers. Memory: the per-line arrays of the transport are
(lines × cells) on every rank; with the super-level atoms of a supernova (3.8×10⁵
lines, 100 cells) each takes 300 MB. The tallies of `in_nltex_jbwin` and
`in_nltex_esrates` are allocated only with those options and the MPI sums are
in place: 3.4–3.6 GB per rank instead of 4.5 GB. Two such runs of two ranks each
exceeded the 16 GB container (one was killed for memory): plan about 4 GB per rank.
Active lines: the transport steps at the Sobolev resonance of every line whose
depth exceeds `in_nltex_taumin` (default 10⁻⁴) in some cell, in every cell; the
log prints how many. With the toy01 atoms that is 92 028 of 379 700 lines and
most of the transport's steps (gprof: 5×10⁸ steps for 2×2¹⁵ packets). With
`in_nltex_taumin = 1d-2` 47 379 lines remain and the transport takes 260 s per
iteration instead of 500 s (2¹⁸ packets, four iterations from `toy01_comb`,
`tau2` against `tau4`); T_e within 0.7 %, ion fractions within 1–4 % (the noise),
the emergent luminosity within 0.1 % and every band from 1500 Å to 2 μm within
2 %. Use 10⁻² for supernova ejecta; the IIn benchmarks were made with 10⁻⁴.
Noise: `in_nltex_javg` averages the Monte Carlo group J over iterations (weight of
the previous ones; off by default). In toy01 (six iterations from `tau2`, weight
0.5 against none) the median of the largest population change per cell fell from
0.19, 0.16, 0.12, 0.12 to 0.13, 0.12, 0.09, 0.11 in iterations 3–6, while the T_e
scatter between iterations stayed at 0.3–0.4 % (0.8–1.1 % in the outer half) and
outer trace stages (Ca III at 14 000–22 000 km/s) still move by ±30 %: the rest of
the noise is in the line estimators and the coupling to T_e. More packets (2¹⁹
instead of 2¹⁸) are the remedy for final models; the transport is now 2.8 times
faster than at -O0 with τ_min = 10⁻⁴.
Starved groups: `in_nltex_jfill = n` gives every group within n groups of one
that no packet crossed in a cell (J = 0 after the LDB) the mean J over the n
groups on each side, weighted by the group widths (off by default). It is meant
for the far UV of thin winds, where a zero J switches off the photoionization of
levels with edges there (§4.4: O I ¹D and C I at 912–1064 Å in the IIn wind).
Band biasing: `in_nltex_fbias = B` (band `in_nltex_fwl1`–`in_nltex_fwl2` Å,
default 912–1064) chooses the emission channels of a macro-atom state and the
k-packet outcomes that emit in the band with probability q = max(P, min(B P, 0.1))
instead of their share P, the packet weighted by P/q, the others by (1 − P)/(1 − q),
in the cells where a quarter of the band's groups had no flight in the last
iteration. Unbiased (`test_nltex`: weighted frequencies within 0.5σ); off by
default, and with it off every pick draws the random numbers it drew before.
Biasing every cell loses the energy in the weights (§4.4).

```
cmake -DUSE_MPI=ON <src> && make
python3 Tools/stella2superlite_csm.py mesa.day020_post_Lbol_max.data -o run --tau-max 50
python3 Tools/make_wlgrid.py -o run
# NLTE model atoms and charge-exchange reactions from the CMFGEN atomic data
# (atomic_data_21jun23 of https://sites.pitt.edu/~hillier/web/CMFGEN.htm);
# DIE=none leaves out the dielectronic resonances (as CMFGEN with [DIE_XzV] = F,F)
Tools/make_nlte_atoms.sh <CMFGEN atomic dir> atoms
# input.par: in_grp_ng = 0, in_flx_ndim = -1,1,1 (written grids);
#   in_nlte = t, in_nlteh = t, in_grp_ngs = 1,
#   in_nltex_dir = 'atoms', in_nltex_atoms = 'he1.atom he2.atom c1.atom ... fe4.atom'
mpirun -np 4 superlite
```
IIn models with the physics of the benchmarks (§4.4) and the A4/A7 runs
(§4.3); the switches are those of §2:
```
 in_srctype = 'lumg'                  ! L(r) of the hydro model, shocks where v drops outward
 in_shock_cie = 'shock_cie.dat'       ! shock emission as CIE spectra (Tools/chianti_cie_spectra.py)
 in_grp_ng = 0, in_flx_ndim = -1,1,1  ! groups of Tools/make_wlgrid.py, edges as boundaries
 in_src_n2s = 18                      ! 2^18 packets per iteration
 in_niter_early = 8, in_src_n2s_early = 16   ! from scratch only: 0 in warm starts
 in_thm_thermal = t                   ! thermal electrons: the scattering wings
 in_nlte = t, in_nltex_dir = 'atoms', in_nltex_atoms = 'h1.atom he1.atom ... fe6.atom'
 in_tesolve = t, in_tion = 'nebu'     ! T_e from the thermal balance
 in_trn_tauddmc = 30d0               ! (in_nltex_ldb = 30 by default with DDMC)
 in_nltex_vturb = 10d0, in_nltex_vturbmax = 20d0
                                      ! (static metal lines in slow cells,
                                      !  in_nltex_dopmc = 2, and in_nltex_auger
                                      !  are defaults)
 in_nltex_dis = t                     ! level dissolution, as CMFGEN's DO_DIS
 in_fi = t
```
In a dense, slow CSM (a velocity change of about a Doppler width per cell
where electron scattering dominates, as A7's) also `in_nltex_dopz = 1`
(static H and He lines there): with Sobolev H lines the Monte Carlo and
the formal integral differ by a factor of two in Hα, with
`in_nltex_esrates` by 1.44 (§4.3). The emergent spectrum is the formal integral of the
last state with 12 scattering passes, as CMFGEN's `cmf_flux`:
`in_fi_only = t, in_fi_nes = 12, in_fi_nesdv = 60d0, in_nltex_init =
'<run>/output.nltex_state'` (it reads `output.nltex_jmc` next to it).
Warm starts (`in_nltex_init`) continue a converging model; the log prints
the source particles of every iteration.

Outputs: `output.flx_luminos` (spectrum per iteration), `output.nltex` (ion fractions
of every NLTE element and n_e per cell), `output.nlteh` (H populations,
departure coefficients, Sobolev optical depths, escape probabilities per cell),
`output.tebal_<rank>` with `in_tesolve` (heating and cooling terms per cell at the last
iteration; with the environment variable `SL_TESCAN=<cell>,<cell>,...` also
`output.tescan_<cell>`, the balance function f(T) around the old T_e in every
iteration, with n_e and the top-state fraction of the first element); with `SL_RATEDUMP=<cell>,...` `output.ratedump_<cell>`, the rates of the statistical equilibrium of those cells at every iteration (the net flows into the ground state of H from each state and by charge exchange; per Lyman line (the first six) and Hα the escape probability without and with β_es, the incident intensities of the resonance estimator, of the trapped-photon e.s. term and in the rates, the source function, the net radiative rate and, with `in_nltex_esrates`, the e.s. term of the expectation `nx_bew`; and per element and ion stage the flows up and down and the net charge exchange, and the same flows by process: photoionization in the bands < 504, 504–912, 912–1600 and > 1600 Å, electron-impact and fast-electron ionization, radiative + stimulated and three-body recombination, the `P` lines); with `SL_JSCALE=wl1,wl2,f` the group J of the rates and of the thermal balance between wl1 and wl2 Å is multiplied by f after each Monte Carlo/formal-solution update (a sensitivity test, not physics); with `SL_RESIDDUMP=t` (standard error) the state that sets each cell's undamped change of the convergence test (`in_nltex_tol`): iteration, cell, T_e, the change, element, ion charge, state within the element and its fractions before and after the solve; with `SL_FIJCELL=1` and `in_fi_nes` also `output.fi_jcell`, the J of the formal integral per cell on its comoving grid. With `SL_LDBDUMP=t` (and `in_nltex_ldbtau` > 0) `output.nltex_ldbg`: at every call of the local diffusion balance (`nxt_ldb`), per cell the number of groups at 504–912 Å and at 228–504 Å, how many of them have τ = κ Δr ≥ `in_nltex_ldbtau`, 10 ≤ τ < `in_nltex_ldbtau` and `in_nltex_ldbtau` ≤ τ < 3 `in_nltex_ldbtau`, the number of LDB groups and how many groups entered or left the LDB set since the previous call, then their indices and opacities κ; written by the master rank. Off (the default), the run is byte-identical: two iterations from the P0h state of the Ibn twin reproduce output.nltex_state, nltex_jmc, grd_temp, grd_radtemp, flx_luminos, nltex_dmp_0000, tebal_0000 and nltex_ldb exactly. With `SL_EMION=t` also `output.emitchan_ion`: the escaped luminosity of the last line and bound-free emissions by element and ion stage (1 = neutral; bound-free: the stage of the recombined level) in the bands 912–2000, 2000–3000, 3000–4000, 4000–5000, 5000–5500, 5500–6100, 6100–7000, 7000–10⁴ and 10⁴–2.5·10⁴ Å (the stage is carried in `packet%em` as + 10000·stage, which the existing decoders ignore); written by the master rank at the last iteration. Off (the default), the run is byte-identical: one iteration from the V3_4 state of the Ibn twin reproduces output.nltex_state, nltex_jmc, grd_temp, grd_radtemp, flx_luminos, fi_spectrum, emitchan, nltex_dmp_0000 and nltex_ldb exactly, with no output.emitchan_ion; on, the same files are unchanged. With `SL_EMION=t` and the NLTE solver on, also `output.emitchan_line`: per NLTE line (air wavelength, ion, lower and upper level) the escaped luminosity of the packets whose last emission was that line in each band, the luminosity emitted in it (thermal/interior sources and macro-atom re-emissions) and the luminosity absorbed in it; the top 40 lines escaping at 2000–4000, 4000–5000, 5500–6100 and 6100–7000 Å, the top 40 absorbers at 2000–4000 Å, and a per-ion table of absorbed and emitted luminosity by line wavelength and of escaped luminosity by band. The absorption is tallied on the IMC steps only (resonance absorption, continuum absorption diverted into the line, static-profile absorption and the core absorption after an electron scattering); DDMC steps are not tallied, so absorbed/emitted is a lower limit in optically thick cells. The line is carried in a new `packet%lem` (0 unless `SL_EMION`). Off, byte-identical: one iteration from V3_4 reproduces the nine files above exactly and writes no output.emitchan_*; on, they and output.emitchan_ion are unchanged. With `SL_CELLEM=t` (a diagnostic of the formal integral's energy budget against the Monte Carlo), at the last iteration, written by the master rank, both in erg/s in the comoving frame and limited to the formal integral's range `in_fi_wl1`–`in_fi_wl2` (comoving wavelength): `output.cellem_mc`, per cell the Monte Carlo emitted energy by outcome (line, NLTE bound-free, thermal = free-free + LTE opacities, two-photon, other = shock/X-ray/radiation release) × origin (interior source, re-emission after an absorption, continuum absorption diverted into a line by `kpm`; the last is zero unless `in_nltex_cdestmc`), its total, the absorbed energy by process (NLTE bound-free, other continuum, diverted into a line, fast electrons, Sobolev resonance, static line profile, line core after an electron scattering), its total and the difference; IMC and DDMC steps are both tallied, the IMC ones converted from the lab to the comoving frame; `output.cellem_fi`, per cell (centre radius, T_e) the formal integral's emissivity ∫4πη dν dV of the last pass by process: κ_emit B(T_e) (free-free + LTE opacities), NLTE bound-free, lines, Sobolev-continuum scattering of J_MC and electron scattering; and the absorbed ∫4πχJ dν dV: continuum, lines, Sobolev continuum, electrons; `e_true`/`a_true` leave out the two scatterings and are the counterparts of the Monte Carlo totals. The line terms are weighted by the μ-averaged Sobolev escape probability β (8-point Gauss, τ(μ) = K/|μ² dv/dr + (1−μ²) v/r|): e_line = Σ K ν/c β S, a_line = Σ K ν/c β J_c with J_c the pass J at the line centre. Unweighted, the K ν/c S of the thick lines (τ up to 10⁶, about 10⁴⁷ erg/s per cell) is reabsorbed in place and swamps the totals. Caveat: J_c is the continuum J, not the intensity inside the line, so the formal integral's per-cell net (`et-at`) is not reliable; in the V3_4 state it sums to −9.7·10⁴¹ against +2.3·10⁴² for the Monte Carlo, with e_true and a_true summing to 2.79·10⁴³ and 2.89·10⁴³ against 3.35·10⁴³ and 3.12·10⁴³. Compare emission by process and cell, not the net. The tally is carried in new `packet2` fields set by pure setters in `nxemitmod` and summed in `particle_advance` (the transport routines are pure), and reduced over MPI ranks with the flux tallies. Off (the default), byte-identical: one iteration from V3_4 reproduces output.nltex_state, nltex_jmc, grd_temp, grd_radtemp, flx_luminos, fi_spectrum, emitchan, nltex_dmp_0000 and nltex_ldb exactly (3 MPI ranks) and writes no output.cellem_*; on, the same nine files are unchanged.  Unit tests: `Tests/unit/run_tests.sh`.
