# Exclusive lepton-pair benchmark: EpIC vs lAger and a reference Bethe-Heitler calculation

Tests e p → e′ p′ μ⁺μ⁻ at small virtuality of the exchanged photon, i.e. timelike Compton scattering
(TCS) and the Bethe-Heitler process, in [EpIC](https://pawelsznajder.github.io/epic/) (1.1.8, as in
the container; `TCSGeneratorService` of PARTONS), with one [Rivet](https://rivet.hepforge.org)
analysis.

Bethe-Heitler, which is more than 98 % of the cross section here, is compared with two others: the
pair model of [lAger](https://eicweb.phy.anl.gov/monte_carlo/lager) (3.7.0, as in the container), and
the benchmark's own reference, an independent calculation of this pure QED process with the proton form
factors. Neither has TCS.

For every setup seven samples are generated, without radiative corrections,

| sample | how |
| --- | --- |
| `epic_bh`, `epic_tcs`, `epic_all` | `epic`, `TCSGeneratorService`: cross section of Berger, Diehl, Pire (`TCSProcessBDP01`), coefficient functions from the DVCS tables (`TCSCFFFromDVCS`, `tables_GK.root`, LO), `subprocess_type` BH, TCS, ALL, lepton helicity 0, `TCSRCNull` |
| `epic_angles` | `epic_bh` in a window of the lepton angles: θ from the setup's lower edge to π/2, 0.5 < φ < 1.5 |
| `reference_bh` | `scripts/bh_pairs.py`: Bethe-Heitler from Dirac traces, with the lepton mass |
| `reference_massless` | the same without the lepton mass in the cross section, which is what EpIC implements |
| `lager_bh` | `lager`, `oleksii_jpsi_bh`: Bethe-Heitler plus the J/ψ amplitude, e⁺e⁻ pairs, photon flux of Budnev et al. |

and every sample goes through the Rivet analysis `MC_EIC_TCS` (`rivet/`), normalised to the cross
section its generator integrated. `compare.py` reads only the YODA files.

```
setups.yml ─┬─ epic (container) ─ HepMC3 ──────────┐
            ├─ lager (container) ─ HepMC3 ─────────┤
            └─ bh_pairs.py ─ HepMC3 ───────────────┼─ rivet MC_EIC_TCS ─ *.yoda ─┬─ compare.py ─ report.md, tests.json
                                                   │                             └─ rivet-mkhtml ─ plots/
               rivet/MC_EIC_TCS.cc ─ rivet-build ──┘                                summary.py ─ summary.md
```

## Reference calculation

`scripts/bh_pairs.py` is a small event generator for

dσ/(dy dQ² dt dQ′² dcosθ dφ) = flux(y, Q²) · dσ(γ p → l⁻ l⁺ p)/(dt dQ′² dcosθ dφ)

- **Photoproduction cross section**: the two Bethe-Heitler diagrams squared, evaluated numerically
  from the Dirac traces of the lepton and the proton line (4×4 matrices, no closed formula), for a
  real photon of energy y E in the proton rest frame, with or without the lepton mass.
- **Inputs shared with EpIC**: the proton form factors (as `TCSProcessBDP01`: G_E a dipole with
  0.71 GeV², G_M = 2.7928 G_E) and the equivalent-photon flux
  α/(2π Q²) [(1 + (1−y)²)/y − 2 (1−y) Q²_min/(y Q²)]. The benchmark does not test these two choices.
- **Not shared**: the matrix element, the phase space, the sampling (flat in ln|t|, ln Q′², ln y,
  ln Q², θ, φ, then unweighted; the 0.1 % largest weights are kept as event weights) and the
  construction of the events.
- **Self-test** in every run: without lepton mass it reproduces eq. 17 of Berger, Diehl, Pire
  (Eur. Phys. J. C23 (2002) 675), the formula EpIC uses, to 5×10⁻⁸ (10×100 GeV) and 2×10⁻⁶
  (18×275 GeV) at 2000 points of the range, and |M|² with the photon's polarisation replaced by its
  momentum vanishes to 3×10⁻⁶ of |M|².

## lAger

- **Container**: `lager` has to include
  [eic/eic-spack#1167](https://github.com/eic/eic-spack/pull/1167) (in `eic_xl:nightly` since the end of
  December 2026). Before, it stopped with a segmentation fault at start-up: it defines a stable particle
  with PDG code −9999, and `TDatabasePDG::AddParticle` of ROOT ≥ 6.38 dereferences the particle with the
  opposite code without checking that it exists. lAger now defines that one first.
- **Pairs are e⁺e⁻**, whatever the setup's pair. The cross section is compared with the reference without
  lepton mass, for which the electron mass is negligible. The scattered electron is told from the pair's
  by the Rivet analysis (smallest Q²).
- **The J/ψ amplitude** cannot be switched off (`T_0` = 0 is its subtraction constant, not its size). It
  is small below the J/ψ mass, see finding 2.
- **Accept-reject**: lAger needs the maximum of the cross section in its configuration, and samples all
  lepton angles and |t| up to 4 GeV², i.e. also the collinear peaks. `scripts/lager_config.py` sets the
  maximum for the fiducial range only (the 99.99 % quantile there, which loses 4×10⁻⁴ of the fiducial
  cross section). lAger warns "Cross section maximum exceeded" for the points above it; they distort its
  sample outside the fiducial range, not inside. The cross section lAger prints is therefore not a
  prediction; the one the Rivet analysis finds in the fiducial range is.
- About one event in six is in the fiducial range, so four times the events of the other samples are
  generated, in 4 parallel runs merged by `scripts/lager_merge.py`.

## Rivet analysis

`MC_EIC_TCS` uses the final state only: the scattered beam lepton (of several candidates the one with
the smallest Q²), the proton, and the pair.

- Q², y from the beam leptons; Q′² the squared pair mass; t = (q − q′)².
- θ, φ: angles of the l⁻ in the pair's rest frame, z axis opposite to the scattered proton, x axis
  along the transverse momentum of the incoming proton. This is the convention of the cross-section
  formula (a = 2 (k − k′)·p′ = r cos θ with k the l⁻) and of PARTONS' documentation ("θ: angle between
  positively charged lepton and scattered proton in lepton CMS").
- Azimuth of the scattered proton about the photon, counted from the electron's scattering plane.
- Fiducial range from the options `Q2MIN`, `Q2MAX`, `YMIN`, `YMAX`, `TMIN`, `TMAX` (|t|), `MLL2MIN`,
  `MLL2MAX` (Q′²), `THMIN`, `THMAX`, `PHIMIN`, `PHIMAX`; the Snakefile passes each sample's range.
- Histograms in nb: dσ/dQ′², dσ/dM_ll, dσ/d|t|, dσ/dy, dσ/dlog₁₀Q², dσ/dW, dσ/dθ, dσ/dφ (also for
  θ below and above π/2), the azimuth of the proton, and laboratory quantities (η of the three
  leptons, p_T of the l⁻ and the proton). Counters: fiducial cross section, the part of it with
  |Σp_in − Σp_out| > 10⁻⁴ √s, and Σ cos φ.

⟨cos φ⟩ is odd under the exchange of l⁺ and l⁻. Bethe-Heitler and TCS alone are even, so it vanishes
for them and measures their interference in the sum.

```
rivet-build RivetMC_EIC_TCS.so MC_EIC_TCS.cc
RIVET_ANALYSIS_PATH=$PWD rivet -a MC_EIC_TCS:TMAX=0.3:THMIN=0.785:THMAX=2.356 -x <cross section in pb> events.hepmc
```

## Fiducial range

For massless leptons the Bethe-Heitler cross section has a pole where a lepton is collinear with the
incoming photon (L = 0 in the formula): the l⁻ at φ = π and θ = θ_c, the l⁺ at φ = 0 and θ = π − θ_c.
It is not integrable over the angles. θ_c grows with |t|/Q′² and hardly depends on the energy:

| θ_c [rad] | \|t\| = 0.05 | 0.2 | 0.5 | 1 GeV² |
| --- | --- | --- | --- | --- |
| Q′² = 2 GeV² | 0.31 | 0.61 | 0.93 | 1.23 |
| Q′² = 4 GeV² | 0.22 | 0.44 | 0.68 | 0.93 |
| Q′² = 9 GeV² | 0.15 | 0.30 | 0.46 | 0.64 |

The range of EpIC's example scenario (π/4 < θ < 3π/4, |t| < 1 GeV², Q′² > 2 GeV²) contains the pole,
which is why that scenario cuts φ. The setups here keep all φ and stay away from it instead:
the Snakefile refuses a setup whose range in θ comes within 0.05 rad of θ_c at its largest |t| and
smallest Q′² (0.71 rad for the setups below, against π/4 = 0.785).

## Checks

Per setup, in the fiducial range (test names `exclusive_tcs_<setup>_<test>`):

| test | quantity | passes when |
| --- | --- | --- |
| `reference_formula` | reference without lepton mass against the formula; gauge invariance | both ≤ 10⁻⁴ |
| `bh_formula` | σ_BH(EpIC) / σ_BH(reference, massless) | within 3 % of 1 |
| `bh_cross_section` | σ_BH(EpIC) / σ_BH(reference with lepton mass) | within 3 % of 1 |
| `bh_shape` | EpIC / massless reference in 5 bins of each of Q′², \|t\|, y, Q², θ, φ | every bin within 10 % of 1 |
| `bh_electron_plane` | the same in the 12 bins of the proton's azimuth from the electron plane | every bin within 10 % of 1 |
| `lager_bh_cross_section`, `lager_bh_shape`, `lager_bh_electron_plane` | the same as `bh_formula`, `bh_shape`, `bh_electron_plane` for lAger | the same |
| `epic_lepton_angles` | part of `epic_angles` whose l⁻ is at the angles EpIC was asked for | ≥ 0.99 |
| `epic_process_sum` | (σ_sum − σ_BH − σ_TCS) / σ_sum | within 5 % of 0 |
| `epic_charge_symmetry`, `lager_charge_symmetry`, `reference_charge_symmetry` | ⟨cos φ⟩ of the Bethe-Heitler sample | within 0.01 of 0 |
| `epic_momentum`, `lager_momentum`, `reference_momentum` | part of the fiducial cross section violating four-momentum conservation, largest of the samples | ≤ 10⁻³ |
| `epic_fiducial`, `reference_fiducial` | part of the generated cross section the analysis finds in the range it was generated in, smallest of the samples | ≥ 0.99 |

Ranges are met within 2 standard errors (statistical, plus the error of each generator's integral
for integrated cross sections). The interference integrates to zero over a range symmetric under
(θ, φ) → (π − θ, φ + π), which is what `epic_process_sum` relies on.

## Findings

Results with 50000 events per sample, seed 1, EpIC 1.1.8 (`eic_xl:nightly`, December 2026);
2.25 < Q′² < 9 GeV², 0.01 < |t| < 0.3 GeV², 0.05 < y < 0.95, 10⁻⁶ < Q² < 0.1 GeV², π/4 < θ < 3π/4.

| | `ep_10x100_mumu` | `ep_18x275_mumu` |
| --- | --- | --- |
| Bethe-Heitler, EpIC [nb] | 0.03425 ± 0.00004 | 0.03461 ± 0.00004 |
| Bethe-Heitler, reference without lepton mass [nb] | 0.03429 ± 0.00004 | 0.03457 ± 0.00004 |
| Bethe-Heitler, reference [nb] | 0.03449 ± 0.00004 | 0.03477 ± 0.00004 |
| EpIC / reference without lepton mass | 0.999 ± 0.007 | 1.001 ± 0.007 |
| Bethe-Heitler, lAger (e⁺e⁻) [nb] | 0.03430 ± 0.00018 | 0.03462 ± 0.00019 |
| lAger / reference without lepton mass | 1.000 ± 0.007 | 1.001 ± 0.007 |
| EpIC / lAger | 0.998 ± 0.007 | 1.000 ± 0.007 |
| EpIC / reference | 0.993 ± 0.007 | 0.995 ± 0.007 |
| largest deviation in bins of Q′², \|t\|, y, Q², θ, φ, EpIC | 0.028 ± 0.017 | 0.031 ± 0.014 |
| the same, lAger | 0.038 ± 0.019 | 0.036 ± 0.019 |
| proton azimuth from the electron plane, largest deviation, lAger | 0.060 ± 0.025 | 0.058 ± 0.023 |
| TCS, EpIC [nb] | 0.000285 | 0.000384 |
| TCS / Bethe-Heitler, EpIC | 0.83 % | 1.11 % |
| (sum − BH − TCS) / sum, EpIC | 0.002 ± 0.007 | −0.002 ± 0.007 |
| ⟨cos φ⟩: EpIC BH, EpIC sum | 0.000 ± 0.003, 0.012 ± 0.003 | 0.003 ± 0.003, 0.015 ± 0.003 |
| ⟨cos φ⟩: lAger | −0.005 ± 0.004 | −0.008 ± 0.004 |
| events of `epic_angles` at the angles asked for | 0 | 0 |
| checks passed | 16 of 18 | 16 of 18 |

Errors of the cross sections in nb are those of the integrals; the ratios also carry the statistical
error of the samples. lAger's cross section is a count of its events in the fiducial range, its error purely
statistical.

1. **EpIC's Bethe-Heitler cross section is confirmed.** Integrated to (0.1 ± 0.7) % at both
   energies against the independent calculation of the same (massless) cross section, and within
   statistics in bins of Q′², |t|, y, Q², θ and φ. This covers the formula, the photon flux as
   coded, the Jacobians and the FOAM sampling. A FOAM grid three times finer (6000 cells, 1200
   samples; initialisation 114 s instead of 15 s) gives the same cross section at 10×100 GeV,
   0.03428 ± 0.00004 nb.
2. **lAger's Bethe-Heitler cross section is confirmed as well**, integrated and in the same bins, and so
   agrees with EpIC's to (0.2 ± 0.7) % and (0.0 ± 0.7) %. All 5 checks of lAger pass. At points of the
   fiducial range its pure Bethe-Heitler function (`oleksii_bh_impl`) equals the formula to 1.5×10⁻⁵ and
   its photon flux is EpIC's up to terms in Q²/ν²; what the samples test beyond that is the phase space,
   the sampling and the events. The J/ψ amplitude adds 0.03 % and 0.06 % to the cross section (0.3 % and
   0.6 % for Q′² > 7.5 GeV²), and its interference gives ⟨cos φ⟩ = −0.0033 and −0.0041, compatible with the
   samples (these numbers are from calls of lAger's library outside this workflow).
3. **The lepton mass is a 0.6 % effect** for muons in this range (reference with / without mass
   1.006); EpIC is 0.7 % and 0.5 % below the massive reference, within the check's 3 %.
4. **EpIC exchanges the charges of the pair** (`epic_lepton_angles` fails). Asked for
   π/4 < θ < π/2 and 0.5 < φ < 1.5, every event has its l⁻ at (π − θ, π − φ): EpIC's kinematics
   module (`TCSKinematicDefault`) puts the lepton of `decay_type` (the l⁻) at the angle θ from the
   scattered proton, where the formula and PARTONS' documentation have the l⁺. Bethe-Heitler and
   TCS alone are symmetric under the exchange, so every other check passes; the TCS/Bethe-Heitler
   interference, which is the observable TCS is measured through, changes sign. ⟨cos φ⟩ of the l⁻ is
   +0.012 ± 0.003 and +0.015 ± 0.003 in EpIC's sum of the processes, so the formula it evaluates
   has −0.012 and −0.015.
5. **EpIC has no angle between the electron's scattering plane and the hadron plane**
   (`bh_electron_plane` fails): the scattered proton is always opposite to the scattered electron
   in azimuth about the photon, where it is uniform for an unpolarised quasi-real photon (reference, lAger).
   This matters for studies that tag both the electron and the proton.
6. **TCS is 0.8 % and 1.1 % of Bethe-Heitler** in this range (GK coefficient functions at LO); the
   sum of the processes equals Bethe-Heitler plus TCS within 0.7 %.
7. **EpIC does not generate e⁺e⁻ pairs with an electron beam**: `decay_type` e- stops with "Same
   type of scattered lepton as decay type, not implemented". The setups are μ⁺μ⁻ only.
8. **Event records**: every fiducial event of EpIC, lAger and the reference conserves four-momentum to
   10⁻⁴ √s; those of EpIC and the reference lie in the range they were generated in.
9. **EpIC's and lAger's events have Q² larger than generated by Q²_min = m_e² y²/(1−y).** The scattered electron
   gets its angle from cos θ = 1 − Q²/(2 E E′), which holds for a massless electron, and four-vectors
   with the electron mass. The effect is confined to Q² ≲ 10⁻⁵ GeV²: no event of EpIC has
   Q² < 2 Q²_min(y) (the reference reaches Q²_min), and the lowest bin of the spectrum,
   10⁻⁶ < Q² < 1.8×10⁻⁶ GeV², is at 0.87 ± 0.03 and 0.91 ± 0.03 of the reference. lAger builds the
   scattered electron in the same way (sin²(θ/2) = Q²/(4 E E′)) and has the same deficit, 0.89 ± 0.03 in
   that bin at both energies. Not a check of its own; the 5 coarse bins of `bh_shape` do not resolve it.

![cross sections](snapshots/2026-12-30/ep_10x100_mumu_cross_sections.png)

![angles](snapshots/2026-12-30/ep_10x100_mumu_angles.png)

## Running

```
snakemake --cores 4 exclusive_tcs                                     # CI selection
snakemake --cores 8 exclusive_tcs --config EXCLUSIVE_TCS_SETUPS=all
snakemake --cores 4 results/exclusive_tcs/ep_10x100_mumu/report.md    # one setup
snakemake --cores 1 exclusive_tcs_check                               # non-zero exit unless pass
```

| `--config` | default | |
| --- | --- | --- |
| `EXCLUSIVE_TCS_SETUPS` | `ci` | `ci`, `all`, or names of `setups.yml`, comma-separated |
| `EXCLUSIVE_TCS_N_EVENTS` | 50000 | events per sample (`epic_angles`: a fifth, `lager_bh`: four times) |
| `EXCLUSIVE_TCS_SEED` | `BENCHMARK_RNG_SEED` | seed of the generators |
| `EXCLUSIVE_TCS_EPIC_CELLS`, `EXCLUSIVE_TCS_EPIC_SAMPLES` | 2000, 400 | FOAM cells and samples per cell |
| `EXCLUSIVE_TCS_REFERENCE_POINTS` | 200000 | points per round of the reference's sampling |

One setup takes about 5 minutes on 4 cores: an EpIC sample about 20 to 25 s, a reference sample 1.5 to
2.5 minutes, and lAger's 4 runs 2 to 3 minutes in parallel.

Outputs in `results/exclusive_tcs/`: `summary.md`, `versions.txt`, and per setup `report.md`,
`tests.json`, `comparison.json`, `cross_sections.png`, `angles.png`, the seven `*.yoda` files with each
sample's `*.json` (generator cross section, event counts), and `plots/` (rivet-mkhtml, every
histogram). `results/exclusive_tcs.json` is the benchmark result.

## Not covered

- The TCS amplitude itself: there is no second calculation of it here, only its size and its
  interference with Bethe-Heitler as EpIC gives them.
- The form factors and the photon flux, which the reference takes from EpIC, and the equivalent-photon
  approximation (Q² up to 0.1 GeV² against Q′² above 2.25 GeV²).
- Radiative corrections, beam and target polarisation, e⁺e⁻ pairs of EpIC (finding 7), pair masses in the
  resonance regions.
- Setup `ep_5x41_mumu` is not in the CI selection.
