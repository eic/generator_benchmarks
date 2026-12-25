# Exclusive vector-meson benchmark: Sartre vs eSTARlight

Compares the coherent cross section of e + A → e′ A′ V in
[Sartre](https://github.com/tobiastoll/sartre) (dipole model, bSat/bNonSat) and
in [eSTARlight](https://github.com/eic/estarlight) (vector dominance + Glauber),
starting from the coherent φ sample of Fig. 15 of the ePIC Early Science Report
([Zenodo 25020766](https://zenodo.org/records/25020766)): e+Au at 9×100 GeV,
1 < Q² < 10 GeV², 0.01 < y < 0.85, where the two differ by a factor of about 6.

For every setup five samples are generated,

| sample | how |
| --- | --- |
| `sartre_eA`, `sartre_ep` | Sartre 2.20.1 of the container, `sartreMain`, runcard of `eic/SARTREdataset` (`sartre_bsat_eAu_phi_9x100.txt`) |
| `estarlight_eA`, `estarlight_ep` | `e_starlight` of the container, configured as `eic/eSTARLIGHT_MC_samples` (`PROD_MODE = 12`, `QUANTUM_GLAUBER = 1`) |
| `estarlight_eA_impulse` | `estarlight_eA` with `SELECT_IMPULSE_VM = 1` (no absorption); only its printed cross section is used |

and every event is weighted with (printed cross section)/(generated events), so
that both generators go through the same cuts. Next to the generators runs a
reference calculation of eSTARlight's formulae (`scripts/estarlight_model.py`),
which reproduces the cross section eSTARlight prints and can switch its
ingredients one at a time.

```
setups.yml ─┬─ Sartre (container) + tables ────── sartre_eA, sartre_ep ───────────────────┐
            ├─ e_starlight (container) ─ estarlight_eA, estarlight_ep, estarlight_eA_impulse ──┼─ compare.py ─ report.md, tests.json
            └─ estarlight_model.py (eSTARlight's formulae, switchable) ────────────────────────┘                └─ summary.py ─ summary.md
```

## Checks

Per setup, in the fiducial range (Q², y of `setups.yml`; coherent events;
no branching ratio):

| test | quantity | passes when |
| --- | --- | --- |
| `estarlight_closure` | reference calculation / cross section eSTARlight prints | within 2 % of 1 |
| `estarlight_impulse_limit` | eSTARlight e+A without absorption / (A² × its forward e+p cross section, through its nuclear form factor) | within 5 % of 1 |
| `ratio_fiducial` | σ(Sartre) / σ(eSTARlight) | 0.5–2 |
| `ratio_q2_dependence` | that ratio, highest of 5 log Q² bins over lowest | 0.5–2 |
| `sartre_nuclear_ratio` | Sartre σ(eA, coherent)/σ(ep, elastic) where x_ℙ < 0.01, highest Q² bin over lowest | ≥ 0.8 |
| `estarlight_nuclear_ratio` | the same for eSTARlight | ≥ 0.8 |

The ranges are met within 2 statistical errors. The nuclear ratio must not fall
with Q²: absorption of the q q̄ pair in the nucleus weakens as the pair shrinks,
so the ratio rises towards the impulse approximation, or stays flat if the
absorption does not change. It is taken at x_ℙ < 0.01, where eSTARlight's
coherence-length cut (x_ℙ ≲ 0.03 for Au) is inactive and the ratio without
absorption is flat in Q².
`estarlight_impulse_limit` does not involve Sartre: without absorption the
forward coherent amplitude on A nucleons is A times the nucleon's, whatever the
model ([physics](#physics-of-estarlights-glauber-calculation-in-electroproduction)).
Test names are `exclusive_vm_<setup>_<test>`.

The report of a setup also has dσ/dQ², dσ/dW, dσ/d|t| with their ratios, the
cross section where x_ℙ < 0.01, what each generator prints against what it
means, the reference calculation with one ingredient changed at a time, the
forward transparency for each placement of the Q² factor, and the grid of
Sartre's amplitude tables against the generated range.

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
| σ(eAu)/σ(ep) at x_ℙ < 0.01, Q² 1–1.6 → 6.3–10 GeV² | 293 → 353 | 164 → 9.6 | |

![Coherent cross section against Q², W and |t|, Fig. 15 setup](figures/eAu_phi_9x100_cross_sections.png)

*`eAu_phi_9x100`: coherent cross section of Sartre (blue) and eSTARlight (orange)
against Q², W and |t|, with the reference calculation of eSTARlight's formulae as
coded (dashed) and with √F on σ(VN) (green); below, Sartre over eSTARlight
(black) and over the √F calculation (green), the band is the range 0.5–2 of the
checks.*

![Nuclear ratio against Q², Fig. 15 setup](figures/eAu_phi_9x100_nuclear_ratio.png)

*`eAu_phi_9x100`: σ(eAu, coherent)/σ(ep) at x_ℙ < 0.01 against Q². Lines:
eSTARlight's formulae without absorption (dotted), with √F (green), with
absorption frozen at its photoproduction value (dash-dotted) and as coded
(dashed).*

The figures in `figures/` are copies of `results/exclusive_vm/<setup>/*.png`
from the run described above.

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
nuclear ratio then falls with Q² as F: by a factor 17 between the lowest and the
highest Q² bin for φ (check `estarlight_nuclear_ratio`: 0.059), in the direction
opposite to colour transparency. For φ, F = 0.23 at Q² = 1 GeV² and 0.005 at
Q² = 10 GeV².

| reference calculation, fiducial | σ [nb] | Sartre over it |
| --- | --- | --- |
| as coded: σ(VN) → F σ(VN) | 87.1 | 5.38 |
| σ(VN) → √F σ(VN): what σ(γ*p→Vp) = F σ(γp→Vp) and the optical theorem give | 540 | 0.87 |
| σ(VN) → M²/(M²+Q²) σ(VN) (size of the q q̄ pair), rest of F on the γ*→V vertex | 526 | 0.89 |
| σ(γ*A→VA) = F σ(γA→VA): Eq. 6 of [arXiv:1803.06420](https://arxiv.org/abs/1803.06420) read literally | 316 | 1.49 |

With √F, Sartre over the calculation is flat in Q² (0.89, 0.85, 0.83, 0.85, 0.87
in the five bins); as coded, it runs from 3.9 to 85. A build of eSTARlight with the one-line
change `cs = sqrt(getcsgA_Q2_dep(Q2)) * sigma_N(Wgp)` prints 558 nb instead of
89.9 nb in the generated range (done by hand, not part of the benchmark, see
[Local patches](#local-patches); the reference calculation gives 558.1 and 89.94).
Which alternative is better justified, independently of Sartre, is worked out in
[Physics of eSTARlight's Glauber calculation](#physics-of-estarlights-glauber-calculation-in-electroproduction):
√F.

The same holds for J/ψ, weaker because F is closer to 1 (`eAu_jpsi_10x100`:
nuclear ratio 390 → 137, ×1.7 on the cross section), and it disappears towards
photoproduction (`eAu_phi_9x100_lowQ2`: Sartre/eSTARlight = 1.5, ×1.2).

![Nuclear ratio against Q², J/ψ](figures/eAu_jpsi_10x100_nuclear_ratio.png)

*`eAu_jpsi_10x100`: the same nuclear ratio for J/ψ.*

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

With the ePIC runcard (`UPC = false`) `sartreMain` segfaults at initialization
(clang, Release). eic-spack's `sartre@2.20.1`, which the container installs,
carries the fix (`non-upc-nucleus.patch`); see [Sartre](#sartre).

## Physics of eSTARlight's Glauber calculation in electroproduction

No Sartre result enters this section.

### The calculation at Q² = 0

eSTARlight inherits STARlight's procedure (Klein, Nystrand, PRC 60, 014903):

```
sigma(gamma p -> V p)  ──VMD + optical theorem──►  sigma(VN)  ──Glauber──►  sigma(VA)  ──VMD + optical theorem──►  dsigma/dt(gamma A -> V A)|t=0
```

* dσ/dt(γp→Vp)|₀ = b σ(γp→Vp) = (α/(16π f_V ħ²c²)) σ(VN)², with f_V the code's
  `_vmPhotonCoupling` (f_V²/4π) and b its `_slopeParameter`;
* σ(VA) = 2∫d²b [1 − exp(−σ(VN) T_A(b)/2)] (quantum Glauber);
* dσ/dt(γA→VA)|₀ = (α/(16π f_V ħ²c²)) σ(VA)², times ∫|F_A(t)|²dt.

Without absorption σ(VA) = A σ(VN), and dσ/dt(γA→VA)|₀ = A² dσ/dt(γp→Vp)|₀: the
forward amplitudes of A nucleons add. This holds for any model.

### Extending it to Q² > 0

The input is the measured σ(γ*p→Vp) = F(Q²) σ(γp→Vp), F = (M²/(M²+Q²))ⁿ. In the
chain above F can go to two places: a factor S on σ(VN), and a factor V on the
γ*→V vertex (amplitude). The forward nuclear cross section is then
V² (α/(16π f_V ħ²c²)) σ_A(S σ(VN))², and the limit without absorption requires

**V² S² = F.**

| choice | S | V² | physics |
| --- | --- | --- | --- |
| as coded | F | 1 | V²S² = F²: violates the condition |
| √F | √F | 1 | the q q̄ pair that makes the meson interacts with the strength measured in γ*p→Vp |
| pair size | M²/(M²+Q²) | F/S² | colour dipole of radius r ∝ 1/√(Q²+M²), σ ∝ r² |
| frozen absorption | 1 | F | strict vector dominance: all of F is the γ*→V propagator; the nucleus sees the meson of photoproduction (Eq. 6 of the eSTARlight paper, literally) |

Forward transparency T = dσ/dt(γ*A→VA)|₀ / (A² dσ/dt(γ*p→Vp)|₀) for φ on Au at
W = 30 GeV (reference calculation; σ(φN) = 13.6 mb, mean free path 4.3 fm at
Q² = 0):

| Q² [GeV²] | 0 | 1.26 | 2.0 | 3.16 | 5.0 | 7.9 |
| --- | --- | --- | --- | --- | --- | --- |
| as coded | 0.41 | 0.15 | 0.088 | 0.045 | 0.020 | 0.0083 |
| as coded, no absorption | 1 | 0.18 | 0.098 | 0.048 | 0.021 | 0.0084 |
| √F | 0.41 | 0.67 | 0.74 | 0.81 | 0.86 | 0.91 |
| pair size | 0.41 | 0.65 | 0.72 | 0.78 | 0.84 | 0.89 |
| frozen absorption | 0.41 | 0.41 | 0.41 | 0.41 | 0.41 | 0.41 |

(J/ψ at 5 GeV²: 0.34 as coded, 0.91 √F, 0.86 frozen.) The same in the
generated samples is `nuclear_ratio.png` of each setup: at x_ℙ < 0.01 the ratio
σ(eAu)/σ(ep) is flat without absorption and with frozen absorption, rises with
√F, and falls from 164 to 9.6 in eSTARlight.

### As coded: not a model choice, an inconsistency

* With absorption switched off, T must be 1. As coded it is F. eSTARlight shows
  this itself: with `SELECT_IMPULSE_VM = 1` (σ(VA) = A σ(VN)) it prints 105.5 nb
  for e+Au → φ in the Fig. 15 range, while A² times its own forward e+p cross
  section through its own form factor gives 777.8 nb: a ratio 0.136 (check
  `estarlight_impulse_limit`; J/ψ: 0.57).
* T falls with Q² below its photoproduction value, to 0.008: the smaller the
  pair, the more the nucleus would suppress it. No picture of the process gives
  this; absorption alone can only move T between its Q² = 0 value and 1.
* The line is unchanged since the first import of the code (2018). The
  photoproduction branch has `cs = sigma_N(Wgp)`; the electroproduction branch
  multiplies both `sigmagp` (a cross section) and `sigma_N` (the square root of
  one) by the same factor.
* The paper says of quantum against classical Glauber that "the difference
  drops as Q² rises", which needs a σ(VN) that falls with Q² (S < 1): the
  intent was a Q²-dependent absorption, not the frozen one of Eq. 6.

### √F against frozen absorption

Both satisfy V²S² = F. They differ in what crosses the nucleus: a q q̄ pair of
the size selected by the virtual photon (S < 1), or the full-size meson (S = 1).

* **Same definition at every Q².** eSTARlight defines σ(VN) from σ(γp→Vp) with a
  fixed coupling f_V. Applying this definition to σ(γ*p→Vp) gives S = √F and
  nothing else. Frozen absorption needs a second assumption, a coupling that
  falls as √F.
* **Time scales.** The pair is formed before the nucleus when the coherence
  length l_c = 2ν/(Q²+M²) exceeds R_A, and keeps its size across it when the
  formation length l_f = 2ν/(M_V′²−M_V²) does. eSTARlight generates only
  l_c > 6.1 A^⅓ GeV⁻¹ (7.0 fm for Au), and l_f/l_c = (Q²+M²)/(M_V′²−M_V²) is
  above 1 for Q² > 0.74 GeV² (φ, φ(1680)) and above 2.4 always (J/ψ, ψ(2S)). In
  the accepted range the nucleus therefore meets the small pair, not the meson.
  Frozen absorption is the opposite limit, l_f ≪ R_A.
* **Size of the pair.** A pair of radius r interacts with σ ∝ r², and the
  photon selects r ∝ 1/√(Q²+M²) (Kopeliovich, Nemchik, Nikolaev, Zakharov,
  PLB 309, 179 and PLB 324, 469; Brodsky et al., PRD 50, 3134), so
  S ≈ M²/(M²+Q²). √F = (M²/(M²+Q²))^(n/2) with n/2 = 1.08–1.12 (φ) and 1.23
  (J/ψ): the two agree to 3 % in the cross section (526 and 540 nb; J/ψ 79.9 and
  80.4 nb).
* **Data.** Nuclear transparency in ρ⁰ electroproduction rises with Q² (E665,
  PRL 74, 1525; HERMES, PRL 90, 052501; CLAS, PLB 712, 326). Not φ and not EIC
  energies, but the sign is that of S < 1.

**Conclusion.** √F is the better justified choice: it is the only one that
adds no assumption to eSTARlight's own chain, it has the right limit without
absorption, it coincides with the dipole-size scaling, and its regime of
validity is the one the generator's coherence cut selects. Frozen absorption is
consistent but is the limit of a pair that has grown to a meson before it
interacts; it is a lower bound on the cross section (316 nb against 540 nb for
φ; 77 against 80 nb for J/ψ, where absorption is weak anyway).

### What √F does not settle

None of these brings back the coded behaviour; each moves the φ cross section
by less than the distance between √F and frozen absorption.

| item | effect |
| --- | --- |
| slope b: fixed in eSTARlight, falls with Q² at HERA; the forward cross section is bσ | S = √(F b(Q²)/b(0)), a little less absorption |
| σ_L: F is fitted to σ_T + σ_L, eSTARlight's flux is transverse | F is too large where ε < 1 (ε = 0.29 at y = 0.85); same in e+p and e+A, cancels in T |
| leading-twist gluon shadowing at small x falls only logarithmically with Q² and is not in an eikonal of a small pair (nor in the bSat dipole) | more suppression than √F at large Q² and small x_ℙ; between √F and frozen (Frankfurt, Guzey, Strikman, Phys. Rept. 512, 255) |
| one σ(VN) for all pair sizes; the same F_A(t) at every Q² | shape in t, size of the absorption at the 10 % level |

## Sartre

Sartre is the container's (`eic_xl`, eic-spack package `sartre`,
`$SARTRE_DIR`). The benchmark adds two things the installation lacks:

| what | why | where |
| --- | --- | --- |
| `sartreMain` | Spack installs the library and the table tools (`tableInspector`), not the example programs | rule `exclusive_vm_sartre_main`: `$SARTRE_DIR/examples` compiled against the installed library |
| amplitude tables | Sartre reads them from `$SARTRE_DIR/tables`, read-only in the container | `sim_output/exclusive_vm/sartre/tables`; `sartreMain` runs with `SARTRE_DIR=sim_output/exclusive_vm/sartre` |
| Gemini data (`gemini/tbl`, `gemini/tl`) | read from `$SARTRE_DIR/gemini` at start-up, also without nuclear breakup | `sim_output/exclusive_vm/sartre/gemini`: link to the container's |

### Non-UPC fix (in eic-spack)

* **Problem.** In Sartre 2.20.1 (tag `a304470`), `CrossSection::CrossSection`
  (`src/CrossSection.cpp`) reads the radius and charge of both nuclei through
  `mPhotonFlux.nucleusUPC()` and `mPhotonFlux.nucleus()`. `PhotonFlux` creates
  these two `Nucleus` objects only when `UPC = true` (`src/PhotonFlux.cpp`);
  otherwise the pointers are uninitialized, and the constructor dereferences
  them. Undefined behaviour; here a segfault before the first event, in e+p and
  in e+A.
* **Change.** 9 lines added, 5 removed, one function: `mBmin`, `mZ1`, `mZ2` are
  set to 0 and filled from the two nuclei inside `if (mSettings->UPC())`.

  ```cpp
  mBmin = 0;
  mZ1 = mZ2 = 0;
  if (mSettings->UPC()) {  // PhotonFlux creates its nuclei in UPC mode only
      double R_A1=mPhotonFlux.nucleusUPC()->radius(); //fm
      double R_A2=mPhotonFlux.nucleus()->radius(); //fm
      mBmin = R_A1 + R_A2;  // radius cutoff (fm)
      mZ1=mPhotonFlux.nucleusUPC()->Z();
      mZ2=mPhotonFlux.nucleus()->Z();
  }
  ```
* **Effect on results.** None. The three members are read only in
  `dsigmadp2dy_FFT`, `FFTAmplitude_k` and `FFTAmplitude_D`, reached only through
  the UPC version of `dsigdtdxp_coherent`. In UPC mode the code is unchanged.
* **Where.** `spack_repo/eic/packages/sartre/non-upc-nucleus.patch` of
  `eic/eic-spack` (PR #1145), applied `when="@2.20.1"`. Formerly applied by this
  benchmark's own Sartre build. A container whose Sartre lacks it fails in
  `exclusive_vm_sartre` at start-up.

## Local patches

One file in `patches/`, not applied: every eSTARlight number of the benchmark
comes from the container's unmodified `e_starlight`, and Sartre's tables are
used as downloaded.

| file | to | applied | changes physics |
| --- | --- | --- | --- |
| `estarlight-939b11a-sqrt-q2-factor.diff` | eSTARlight, commit `939b11a` | **no**: kept for reproducing finding 1 | yes (that is its purpose) |

### `estarlight-939b11a-sqrt-q2-factor.diff` (not applied)

* **Purpose.** Confirms with the generator itself what the reference
  calculation says in finding 1: one line of `getcsgA`,

  ```diff
  -		cs = getcsgA_Q2_dep(Q2) * sigma_N(Wgp); // Use member function instead
  +		cs = std::sqrt(getcsgA_Q2_dep(Q2)) * sigma_N(Wgp);
  ```
* **Result.** e+Au → φ, 9×100 GeV, 1 < Q² < 10 GeV², `Total cross section`:
  89.933 nb unpatched, 558.089 nb patched (reference calculation: 89.94 and
  558.1 nb). Run once by hand, outside the workflow.
* **Why commit `939b11a` and not 1.2.0.** The 1.2.0 source does not compile with
  the container's clang (`-Werror,-Warray-parameter` in
  `twophotonluminosity.cpp`). The unpatched build of `939b11a` prints the same
  89.933 nb as the container's 1.2.0 binary.
* **Status.** Not applied, because the benchmark tests the released generator.
  [Physics of eSTARlight's Glauber calculation](#physics-of-estarlights-glauber-calculation-in-electroproduction)
  argues that √F is the better justified form; making the change is for the
  eSTARlight authors. The file's header has the build commands.

## Layout

| Path | Description |
| --- | --- |
| `setups.yml` | setups: target, beam energies, meson, Q² and y range, Sartre model and corrections, CI flag |
| `Snakefile` | `sartreMain` build, table download, generation, comparison and summary rules |
| `config.yml` | GitLab CI jobs |
| `benchmark.json` | benchmark definition (name, target pass fraction) |
| `figures/` | sample figures of this README, copied from a run |
| `patches/` | an eSTARlight what-if diff, not applied ([Local patches](#local-patches)) |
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

inside `eic_xl` (Sartre, eSTARlight, ROOT, cmake, numpy, matplotlib, uproot).
The first run compiles `sartreMain` against the container's Sartre and downloads
the table bundles (2–30 MB each, cached with `--cache`).

| `--config` key | default | meaning |
| --- | --- | --- |
| `EXCLUSIVE_VM_SETUPS` | `ci` | `ci`, `all`, or a comma-separated list of setups |
| `EXCLUSIVE_VM_N_EVENTS` | 100000 | events per sample |
| `EXCLUSIVE_VM_SEED` | `BENCHMARK_RNG_SEED` | seed of both generators |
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

The benchmark result is **fail** (11 of 24 checks in the CI selection), by
finding 1 above; the CI collect job is `allow_failure`. With the Q² factor of
eSTARlight under a square root the Fig. 15 ratio would be 0.87 and the
nuclear-ratio and no-absorption checks would pass.

Not covered: incoherent production, decay angular distributions, wide
resonances (ρ), beam effects, the detector-level spectrum of Fig. 15 itself
(K⁺K⁻ acceptance and t reconstruction).
