# Exclusive vector-meson benchmark: Sartre vs eSTARlight

Compares the coherent cross section of e + A → e′ A′ V in
[Sartre](https://github.com/tobiastoll/sartre) (dipole model, bSat/bNonSat) and
in [eSTARlight](https://github.com/eic/estarlight) (vector dominance + Glauber),
starting from the coherent φ sample of Fig. 15 of the ePIC Early Science Report
([Zenodo 25020766](https://zenodo.org/records/25020766)): e+Au at 9×100 GeV,
1 < Q² < 10 GeV², 0.01 < y < 0.85, where the two differ by a factor of about 6.

For every setup four samples are generated,

| sample | how |
| --- | --- |
| `sartre_eA`, `sartre_ep` | Sartre 2.20.1 `sartreMain`, runcard of `eic/SARTREdataset` (`sartre_bsat_eAu_phi_9x100.txt`) |
| `estarlight_eA`, `estarlight_ep` | `e_starlight` of the container, configured as `eic/eSTARLIGHT_MC_samples` (`PROD_MODE = 12`, `QUANTUM_GLAUBER = 1`) |

and every event is weighted with (printed cross section)/(generated events), so
that both generators go through the same cuts. Next to the generators runs a
reference calculation of eSTARlight's formulae (`scripts/estarlight_model.py`),
which reproduces the cross section eSTARlight prints and can switch its
ingredients one at a time.

```
setups.yml ─┬─ Sartre (built here, patched) + tables ─ sartre_eA, sartre_ep ────────┐
            ├─ e_starlight (container) ──────────────── estarlight_eA, estarlight_ep ─┼─ compare.py ─ report.md, tests.json
            └─ estarlight_model.py (eSTARlight's formulae, switchable) ──────────────┘                └─ summary.py ─ summary.md
```

## Checks

Per setup, in the fiducial range (Q², y of `setups.yml`; coherent events;
no branching ratio):

| test | quantity | passes when |
| --- | --- | --- |
| `estarlight_closure` | reference calculation / cross section eSTARlight prints | within 2 % of 1 |
| `ratio_fiducial` | σ(Sartre) / σ(eSTARlight) | 0.5–2 |
| `ratio_q2_dependence` | that ratio, highest of 5 log Q² bins over lowest | 0.5–2 |
| `sartre_nuclear_ratio` | Sartre σ(eA, coherent)/σ(ep, elastic), highest Q² bin over lowest | ≥ 0.8 |
| `estarlight_nuclear_ratio` | the same for eSTARlight | ≥ 0.8 |

The ranges are met within 2 statistical errors. The nuclear ratio must not fall
with Q²: absorption of the q q̄ pair in the nucleus weakens as the pair shrinks,
so the ratio rises towards the impulse approximation. Test names are
`exclusive_vm_<setup>_<test>`.

The report of a setup also has dσ/dQ², dσ/dW, dσ/d|t| with their ratios, the
cross section where x_ℙ < 0.01, what each generator prints against what it
means, the reference calculation with one ingredient changed at a time, and the
grid of Sartre's amplitude tables against the generated range.

## Findings

Results of this benchmark with 100000 events per sample, seed 1, Sartre 2.20.1,
eSTARlight 1.2.0 (`eic_xl:nightly`, December 2026). Fig. 15 setup
(`eAu_phi_9x100`) unless noted.

| | Sartre | eSTARlight | ratio |
| --- | --- | --- | --- |
| e+Au coherent φ, fiducial [nb] | 469 ± 2 | 87.1 ± 0.3 | 5.38 ± 0.03 |
| the same, x_ℙ < 0.01 [nb] | 363 ± 2 | 59.8 ± 0.2 | 6.06 ± 0.04 |
| e+p elastic φ, fiducial [nb] | 1.60 | 0.92 | 1.74 |
| σ(eAu)/σ(ep) | 292 | 94.5 | |
| σ(eAu)/σ(ep), Q² 1–1.6 → 6.3–10 GeV² | 281 → 332 | 135 → 4.7 | |

### 1. eSTARlight applies the Q² factor to σ(VN), so the coherent e+A cross section gets it squared (×6.2)

`photonNucleusCrossSection::getcsgA` (`src/photonNucleusCrossSection.cpp`,
lines 291 and 301 at commit `939b11a`; same logic in 1.2.0), with
F(Q²) = (M²/(M² + Q²))ⁿ, n = c₁ + c₂(Q² + M²):

```cpp
csgA = getcsgA_Q2_dep(Q2) * sigmagp(Wgp);   // e+p:  sigma(gamma* p -> V p) = F sigma(gamma p -> V p)
cs   = getcsgA_Q2_dep(Q2) * sigma_N(Wgp);   // e+A:  sigma(VN)             = F sigma(VN; Q2 = 0)
cvma = sigma_A(cs, beam);                   //       Glauber
Av   = (alpha * cvma * cvma) / (16. * pi * _vmPhotonCoupling * hbarc * hbarc);
```

`sigma_N` is the optical-theorem inversion σ(VN) = √(16π f_V b ħ²c² σ(γp→Vp)/α),
so σ(γp→Vp) ∝ σ(VN)². With F on σ(VN), the forward γ*A cross section ∝ σ(VA)²
falls as F² when absorption is weak (σ(VA) → Aσ(VN)), while e+p falls as F. The
nuclear ratio then falls with Q² as F: by a factor 29 between the lowest and the
highest Q² bin for φ (check `estarlight_nuclear_ratio`: 0.035), in the direction
opposite to colour transparency. For φ, F = 0.23 at Q² = 1 GeV² and 0.005 at
Q² = 10 GeV².

| reference calculation, fiducial | σ [nb] | Sartre over it |
| --- | --- | --- |
| as coded: σ(VN) → F σ(VN) | 87.1 | 5.38 |
| σ(VN) → √F σ(VN): what σ(γ*p→Vp) = F σ(γp→Vp) and the optical theorem give | 540 | 0.87 |
| σ(γ*A→VA) = F σ(γA→VA): Eq. 6 of [arXiv:1803.06420](https://arxiv.org/abs/1803.06420) read literally | 316 | 1.49 |

With √F, Sartre over the calculation is flat in Q² (0.89, 0.85, 0.83, 0.85, 0.87
in the five bins); as coded, it runs from 3.9 to 85. A build of eSTARlight with the one-line
change `cs = sqrt(getcsgA_Q2_dep(Q2)) * sigma_N(Wgp)` prints 558 nb instead of
89.9 nb in the generated range (done by hand, not part of the benchmark; the
reference calculation gives 558.1 and 89.94). Which of the two alternatives is
intended is for the eSTARlight authors; both remove most of the difference.

The same holds for J/ψ, weaker because F is closer to 1 (`eAu_jpsi_10x100`:
nuclear ratio 258 → 75, ×1.7 on the cross section), and it disappears towards
photoproduction (`eAu_phi_9x100_lowQ2`: Sartre/eSTARlight = 1.5, ×1.2).

### 2. Sartre's corrections and their λ cap (×1.8; ×3.4 with Sartre's default cap)

Sartre multiplies the cross section by (1 + tan²(πλ/2)) · R_g(λ)², the
real-amplitude and skewedness corrections, with λ = ∂ln A/∂ln(1/x) from the
proton tables, limited to `maxLambdaUsedInCorrections`. The product is 3.1 at
λ = 0.4 (the ePIC runcard) and 11.7 at λ = 0.65 (Sartre's default).

| setup | Sartre coherent [nb] | Sartre e+p [nb] | Sartre / eSTARlight, e+A |
| --- | --- | --- | --- |
| `eAu_phi_9x100_uncorrected` | 261 | 0.89 | 3.0 |
| `eAu_phi_9x100` (λ ≤ 0.4) | 469 | 1.60 | 5.4 |
| `eAu_phi_9x100_lambda065` (λ ≤ 0.65) | 877 | 3.11 | 10.1 |

The corrections cancel in Sartre's nuclear ratio (292, 292, 282). Without them
Sartre's e+p cross section equals eSTARlight's HERA parameterization (0.97).

### 3. What the generators print is not the same quantity

| printed | value [nb] | content |
| --- | --- | --- |
| Sartre `Total cross-section` | 693 | coherent + incoherent (68.9 % coherent), full W and y, \|t\| < 0.5 GeV², no branching ratio |
| eSTARlight `Total cross section` | 89.9 | coherent, full y, no branching ratio |
| eSTARlight `The cross section of the generated sample` | 44.0 | × branching ratio (φ → K⁺K⁻: 0.489) |

Ratios of printed numbers: 7.7 and 15.8. For PID 443 eSTARlight averages the
e⁺e⁻ and μ⁺μ⁻ branching ratios, and uses different Q² exponents for 443/443011
(c₁ = 2.45) and 443013 (c₁ = 2.36).

### 4. Smaller differences

| item | where | size in the Fig. 15 setup |
| --- | --- | --- |
| coherence-length cut: σ = 0 unless 2E_γ/(Q² + M²) ≥ 6.1 A^⅓ GeV⁻¹ (x_ℙ ≲ 0.03 for Au) | eSTARlight `getcsgA` | −17 % of eSTARlight (87 of 105 nb) |
| Sartre generates up to x_ℙ = 1, outside the dipole model's range | Sartre `xpomMax` | 23 % of Sartre coherent at x_ℙ > 0.01 (eSTARlight: 31 %) |
| nuclear absorption: bSat dipole against quantum Glauber on σ(VN) | models | Sartre/√F-calculation 0.87 with, 0.48 without Sartre's corrections; bNonSat: 4.9 |
| quantum against classical Glauber | eSTARlight `QUANTUM_GLAUBER` | −14 % |
| longitudinal photons: Sartre has Γ_T and Γ_L, eSTARlight transverse flux only (the fluxes Γ_T agree) | both | inside Sartre's numbers |
| amplitude tables in W²: 55 linear bins of 367 GeV², read between bin centres and frozen below the first (W = 13.6 GeV); 10 grid points below √s | Sartre tables, `Table::get` | 7 % of Sartre coherent at W < 13.6 GeV |
| amplitude tables in \|t\|: frozen below the first centre, 0.0015 GeV², where \|F(t)\|² is 30 % below its value at t = 0 (eSTARlight's form factor) | Sartre tables, `Table::get` | 39 % of Sartre coherent at \|t\| < 0.0015 GeV² |
| shape in t: eSTARlight uses one form factor (R = 6.38 fm hard sphere ⊗ Yukawa) for every meson and Q²; in Sartre the profile widens with absorption. First diffractive minimum for φ at \|t\| ≈ 0.014 GeV² (Sartre) and 0.019 GeV² (eSTARlight); for J/ψ both at 0.018 GeV² | both | shape of dσ/d\|t\| |
| t integral: 10-point Gauss over [t_min, t_min + 0.25 GeV²] | eSTARlight `getcsgA` | 0.1 % |
| `pz_squared = Eγ² − Q² − pt²`: sign of Q² | eSTARlight `getcsgA` | not evaluated (replicated in the reference calculation) |
| no Sartre tables for Cu and Ru, the nuclei of `eic/eSTARLIGHT_MC_samples`; eSTARlight has tabulated radii for Au, Pb, Cu and 1.2 A^⅓ fm otherwise | both | comparison on Au |

### 5. Sartre 2.20.1 does not start outside UPC mode

`CrossSection::CrossSection` reads the radius and charge of the UPC photon
source, `mPhotonFlux.nucleusUPC()`, which exists only with `UPC = true`; with
this build (clang, Release) `sartreMain` segfaults at initialization with the
ePIC runcard. `patches/sartre-2.20.1-non-upc-nucleus.patch` reads it in UPC
mode only. The benchmark builds Sartre with this patch; nothing else is changed.

## Layout

| Path | Description |
| --- | --- |
| `setups.yml` | setups: target, beam energies, meson, Q² and y range, Sartre model and corrections, CI flag |
| `Snakefile` | Sartre build, table download, generation, comparison and summary rules |
| `config.yml` | GitLab CI jobs |
| `benchmark.json` | benchmark definition (name, target pass fraction) |
| `patches/` | the Sartre patch |
| `scripts/estarlight_model.py` | reference calculation of eSTARlight's coherent narrow-resonance cross section (numpy) |
| `scripts/events.py` | readers of `slight.out` and of the `sartreMain` tree; printed cross sections |
| `scripts/compare.py` | per-setup `report.md`, figures, `comparison.json` and `tests.json` (common_bench test format) |
| `scripts/summary.py` | `summary.md` over all setups and `results/exclusive_vm.json` |
| `scripts/check.py` | exits non-zero unless the benchmark result is pass (CI collect job) |

## Setups

| setup | process | Q² [GeV²] | Sartre | CI | Sartre / eSTARlight |
| --- | --- | --- | --- | --- | --- |
| `eAu_phi_9x100` | e+Au → φ, 9×100 | 1–10 | bSat KMW, corrections on, λ ≤ 0.4 (Fig. 15) | yes | 5.38 |
| `eAu_phi_9x100_lowQ2` | | 0.01–1 | the same | yes | 1.53 |
| `eAu_phi_9x100_uncorrected` | | 1–10 | corrections off | yes | 3.00 |
| `eAu_phi_9x100_lambda065` | | 1–10 | λ ≤ 0.65 (Sartre default) | | 10.1 |
| `eAu_phi_9x100_bNonSat` | | 1–10 | bNonSat KMW | | 30.4 |
| `eAu_jpsi_10x100` | e+Au → J/ψ, 10×100 | 1–10 | bSat KMW, real-amplitude correction only | yes | 0.94 (0.74 → 2.1 with Q²) |
| `eAu_jpsi_10x100_lowQ2` | | 0.01–1 | the same | | 0.59 |

A new setup needs a table bundle on the Sartre table server for its nucleus,
model, meson and parameter set (`tableIndex.csv`: p, Au, Pb, Ca).

## Running

```bash
snakemake --cores 4 exclusive_vm                                    # CI selection
snakemake --cores 8 exclusive_vm --config EXCLUSIVE_VM_SETUPS=all
snakemake --cores 4 results/exclusive_vm/eAu_phi_9x100/report.md    # one setup
snakemake --cores 1 exclusive_vm_check                              # non-zero exit unless pass
```

inside `eic_xl` (eSTARlight, ROOT, cmake, numpy, matplotlib, uproot). Sartre is
not in the container: the first run clones the tag from GitHub, patches and
builds it and downloads the table bundles (2–30 MB each, cached with `--cache`).
The CI selection, build included, takes about 3 minutes on 4 cores.

| `--config` key | default | meaning |
| --- | --- | --- |
| `EXCLUSIVE_VM_SETUPS` | `ci` | `ci`, `all`, or a comma-separated list of setups |
| `EXCLUSIVE_VM_N_EVENTS` | 100000 | events per sample |
| `EXCLUSIVE_VM_SEED` | `BENCHMARK_RNG_SEED` | seed of both generators |
| `EXCLUSIVE_VM_SARTRE_VERSION` | `2.20.1` | Sartre tag (the patch is for this tag) |
| `EXCLUSIVE_VM_SARTRE_URL` | `https://github.com/tobiastoll/sartre.git` | Sartre repository |
| `EXCLUSIVE_VM_TABLE_SERVER` | `https://rhig.physics.yale.edu/~ullrich/sartre-tables` | Sartre table server |

## Outputs

| Path | Content |
| --- | --- |
| `results/exclusive_vm/summary.md` | all setups on one page, generator versions |
| `results/exclusive_vm.json` | benchmark result (collect_tests format) |
| `results/exclusive_vm/<setup>/report.md` | checks, cross sections, decomposition, table grids |
| `results/exclusive_vm/<setup>/cross_sections.png` | dσ/dQ², dσ/dW, dσ/d\|t\| and ratios |
| `results/exclusive_vm/<setup>/nuclear_ratio.png` | σ(eA)/σ(ep) against Q² |
| `results/exclusive_vm/<setup>/comparison.json`, `tests.json` | the numbers and the tests |
| `sim_output/exclusive_vm/<setup>/<sample>/` | generator input, output and log |

## Status

The benchmark result is **fail** (11 of 20 checks in the CI selection), by
finding 1 above; the CI collect job is `allow_failure`. With the Q² factor of
eSTARlight under a square root the Fig. 15 ratio would be 0.87 and the
nuclear-ratio check would pass.

Not covered: incoherent production, decay angular distributions, wide
resonances (ρ), beam effects, the detector-level spectrum of Fig. 15 itself
(K⁺K⁻ acceptance and t reconstruction).
