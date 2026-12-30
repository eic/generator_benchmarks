# DEMPgen benchmark: deep exclusive meson production

Runs the EIC module of [DEMPgen](https://github.com/JeffersonLab/DEMPgen)
(e p → e′ π⁺ n, e′ K⁺ Λ, e′ K⁺ Σ⁰, e′ π⁰ p) and checks what it writes: the
HepMC3 event record, conservation laws, the kinematic ranges, the seed, and,
for π⁺, the event weights against a reference calculation of the cross section
the generator means to produce.

```
setups.yml ─ DEMPgen ×3 (main; same seed, fewer tries; next seed) ─┐
DEMPgen source ─ PiPlus_sig_Param.cc ─ model.py (reference) ───────┼─ analyze.py ─ report.md, tests.json
                                                                   └─ summary.py ─ summary.md, dempgen.json
```

DEMPgen samples the scattered electron's energy and direction and the meson's
direction uniformly in a box (collider frame), solves for the meson energy,
and gives each event the weight

    weight [Hz] = d⁵σ/(dE′ dΩ_e dΩ_X) × (volume of the box) × luminosity / (tries),

so that Σ weights = σ × luminosity. Most tries have no solution or fall outside
the generator's range of Q², W, −t and are not written (0.06–0.4 % are).

## Checks

Per setup; test names are `dempgen_<setup>_<test>`.

| test | quantity | passes when |
| --- | --- | --- |
| `generator_runs` | the three runs end with exit status 0 and write events | all three |
| `event_record` | events with beams e⁻, p (status 4; energies of the setup; along −z, +z), final state e⁻, meson, recoil baryon (status 1), a finite positive weight; units GeV, mm | all |
| `four_momentum` | largest component of (beams − final state) | < 10⁻⁶ GeV |
| `mass_shell` | largest deviation of √(E²−p²), and of the mass entry, from the PDG mass | < 10⁻⁴ GeV |
| `kinematic_range` | events with Q², W, −t (from the four-vectors) inside the generator's range for the meson, and E′, θ_e, θ_X inside the configured sampling ranges | all |
| `seed` | a run with fewer tries gives the first events of the main run, weights scaled by the ratio of tries; the next seed gives other events | all three |

π⁺ setups, against the reference ([below](#reference-calculation)):

| test | quantity | passes when |
| --- | --- | --- |
| `weight_normalization` | DEMPgen's weight / reference weight for the same four-vectors, median over events | within 2 % of 1 |
| `weight_shape` | that ratio, 97.5 % quantile over 2.5 % quantile | within 5 % of 1 |
| `cross_section` | Σ weights / luminosity over the reference cross section, integrated independently in (Q², W, −t) | 0.8–1.25, within 2 standard errors |
| `phase_space_coverage` | share of the reference cross section inside the box DEMPgen computes and samples | ≥ 0.99 |
| `reference_jacobians` | the reference's two Jacobians against numerical derivatives of the kinematic maps, median over events of \|ratio − 1\| | < 10⁻³ |

`weight_normalization` and `weight_shape` compare event by event and have no
statistical error. `cross_section` has a large one: with weights that follow
the reference, 15000 events are worth about 13 ([sampling](#sampling)).

## Running

    snakemake --cores 4 dempgen                                   # CI selection
    snakemake --cores 8 dempgen --config DEMPGEN_SETUPS=all
    snakemake --cores 4 results/dempgen/pip_5x100/report.md       # one setup
    snakemake --cores 1 dempgen_check                             # non-zero exit unless the result is pass

| `--config` | default | |
| --- | --- | --- |
| `DEMPGEN_SETUPS` | `ci` | `ci`, `all`, or names of `setups.yml` separated by commas |
| `DEMPGEN_N_EVENTS` | 20000000 | tries of the main sample (about 15000 events for π⁺) |
| `DEMPGEN_N_SEED` | 200000 | tries of the two seed samples |
| `DEMPGEN_SEED` | `BENCHMARK_RNG_SEED` | seed of the main sample |
| `DEMPGEN_VERSION` | `v1.2.5` | tag or branch of DEMPgen: source of the reference's parametrization, and of the build |
| `DEMPGEN_REPOSITORY` | `https://github.com/JeffersonLab/DEMPgen` | |
| `DEMPGEN_BUILD` | `auto` | `auto`: build only where the environment has no DEMPgen; `always` |

The CI selection (4 setups) takes 2 minutes on 4 cores, all 10 setups
about 10 (the Solve method alone 6).

**DEMPgen.** Where the environment has the executable `DEMPgen` on `PATH` and
`$DEMPgen` pointing at its inputs (Spack package `dempgen`,
[eic/eic-spack#1181](https://github.com/eic/eic-spack/pull/1181); not yet in
eic_xl), that one runs, whatever its version (`results/dempgen/versions.txt`
names it). Otherwise `DEMPGEN_VERSION` is built from source in
`sim_output/dempgen/build` (it needs ROOT and CMake only). The source is cloned
in both cases, for `src/eic_evgen/PiPlus_sig_Param.cc`. DEMPgen writes
into `$DEMPgen/data/output`; each run therefore gets its own `$DEMPgen` with
links to the inputs.

## Outputs

| file | |
| --- | --- |
| `results/dempgen/summary.md` | all setups on one page, versions |
| `results/dempgen.json` | benchmark result (`collect_tests` format) |
| `results/dempgen/<setup>/report.md` | checks, cross sections, weight decomposition, generator's cut flow |
| `results/dempgen/<setup>/tests.json`, `comparison.json` | the tests; every number of the report |
| `results/dempgen/<setup>/cross_sections.png`, `weights.png` | π⁺ setups |
| `sim_output/dempgen/<setup>/<sample>/` | `config.json`, `events.hepmc3`, `summary.txt`, `dempgen.log`, `status.txt` |

## Results with DEMPgen 1.2.5

Built from v1.2.5 (f4a3e5a) against ROOT 6.42.02, 2×10⁷ tries, seed 1
(66 of 90 checks pass):

| setup | checks | fails |
| --- | --- | --- |
| `pip_5x41` | 8/11 | weights ×2339 (median), spread 64; σ ×436 |
| `pip_5x100` (CI) | 8/11 | weights ×6686, spread 43; σ ×1320 |
| `pip_10x100` | 8/11 | weights ×6651, spread 41; σ ×1330 |
| `pip_18x275` (CI) | 7/11 | weights ×21220, spread 32; σ ×3660; box coverage 0.989 |
| `pip_9x130` (CI) | 8/11 | weights ×9116, spread 37; σ ×1760 |
| `pip_9x275` | 8/11 | weights ×21390, spread 31; σ ×4780 |
| `pip_5x100_solve` | 7/11 | as `pip_5x100`; particles up to 7 MeV off their mass shell |
| `kp_lambda_5x100` (CI) | 6/6 | |
| `kp_sigma0_5x100` | 6/6 | |
| `pi0_5x100` | 0/1 | segmentation fault |

Event record, four-momentum conservation (10⁻¹³ GeV), ranges and seed pass
wherever the generator runs.

v1.2.4 (18f2aed) gives the same numbers for the eight setups it has in common:
v1.2.5 differs from it in the luminosities of 9×130 and 9×275 only.

### Event weights (π⁺)

DEMPgen's weights are reproduced to 2×10⁻⁶ for every event by the expressions
of `DEMP_Reaction.cc` (`model.weight_as_coded`), so the difference to the
reference is in two of those expressions and nowhere else:

| factor | DEMPgen 1.2.5 | reference | DEMPgen / reference |
| --- | --- | --- | --- |
| photon flux Γ in collider variables | α/(2π²) · E′/E · K/(Q²(1−ε)), E′ and E both in the collider frame | the same with E the beam energy in the proton rest frame | (E_p + p_p)/M: 87.4, 213.2, 277.1, 586.2 at 41, 100, 130, 275 GeV |
| Jacobian dΩ\*/dΩ_X | p²/γ · p\* · (p − βE cos θ), θ between meson and photon | p² / (γ p\* (p − βE cos θ)), θ between meson and the γ\*p momentum | event dependent: median 32, central 95 % 5–210 at 5×100; unit GeV⁴ |

(K = (W²−M²)/2M; p, E the meson's momentum and energy in the collider frame;
p\* its momentum in the γ\*p centre of mass; β, γ of the γ\*p system in the
collider frame.) The flux: dσ/(dE′dΩ_e) = Γ σ_v holds in the proton rest frame
with Γ ∝ E′/E; d³k′/E′ is invariant, so in another frame E′ becomes that
frame's, while E stays the rest-frame beam energy (equivalently,
∂(Q², W²)/∂(E′, cos θ_e) = 4E′·(k·P) in any frame). The Jacobian: the coded
expression multiplies by p\*(p − βE cos θ) where the solid-angle ratio divides
by it (the commented-out predecessor in the source divides).

![weights](figures/pip_5x100_weights.png)

The sum of weights is the rate DEMPgen attributes to the sample, so rates and
weighted distributions from 1.2.4 and 1.2.5 are too large by three to four orders of
magnitude, with a weight that rises with Q² and W relative to the model:

![cross sections](figures/pip_5x100_cross_sections.png)

Green: the same DEMPgen events carrying the reference weight. They follow the
reference within the fluctuations of a heavy-tailed weight (next section; the
error bars underestimate them): the sampling is right, the weight is not.

### Sampling

- Weights that follow the cross section are heavy-tailed under uniform sampling
  of collider-frame angles, because dΩ\*/dΩ_X spans 0.04–1700: (Σw)²/Σw² is 13
  for 15000 events, and 153 for 300000 (4×10⁸ tries, where Σ of the reference
  weights is 0.064 ± 0.005 nb against the reference's 0.0709 nb). Statistical
  errors computed from such samples are underestimates.
- At 18×275 the box DEMPgen computes starts at a meson angle of 0.7°; 1.1 % of
  the reference cross section lies at 0.59–0.7°. The scan that finds the box
  steps the configured range (0–100°) in 0.1° at one meson azimuth.
- The summary file proposes two "weight correction factors" (box spanned by
  the recorded events over the sampled box; tries over tries with a solution).
  Neither belongs on the weights: Σ weights = σ × luminosity already holds
  with every try counted. The checks use the weights as written.

### Other

- `calc_method: Solve` stores energies in single precision: masses from the
  four-vectors scatter by up to 7 MeV (neutron) and 0.7 MeV (π⁺). It also
  prints four messages per try (8×10⁷ lines; the benchmark counts them instead
  of keeping them).
- `ejectile: pi0` reaches `GetKPlus_CrossSection` and ends with a segmentation
  fault in a 2×10⁷-try run (2×10⁵ tries survive).
- `reference_output/` of the repository is from an earlier version: v1.2.4
  gives 70 events for its `Test_EIC.json`, the reference 73, with −t < 1.3 GeV²
  where 1.2.4 applies 1.0. v1.2.5 no longer has `Test_EIC.json`.
- `src/Asymmetry.cxx` needs `<iostream>` with ROOT 6.42
  ([eic/DEMPgen#4](https://github.com/eic/DEMPgen/pull/4)); the build here adds it.

## Reference calculation

`scripts/model.py`. Shared with DEMPgen: only its parametrization of
dσ_L/dt and dσ_T/dt on a grid of (W, Q²), read from
`src/eic_evgen/PiPlus_sig_Param.cc` and evaluated as `PiPlus_sig.cc` does
(Landau, exponentials, a parabola in −t; σ = σ_T + ε σ_L, integrated over the
meson's azimuth). Everything else follows from the invariant form

    d³σ/(dQ² dW² dt) = α (W²−M²) / (8π M² E² Q² (1−ε)) × dσ/dt,     E = (s−M²)/2M,
    ε = (1 − y − γ²y²/4) / (1 − y + y²/2 + γ²y²/4),                  γ²y² = Q²/E²

(Hand convention, massless electron), used in two ways:

- **integrated**: Monte Carlo in (ln Q², W, −t) over the generator's range,
  events built in the collider frame to apply the sampling ranges
  (`sample_invariant`) → `cross_section`, `phase_space_coverage`, the curves;
- **per event**: d⁵σ/(dE′dΩ_e dΩ_X) = Γ_frame · (q\*p\*/π) dσ/dt · dΩ\*/dΩ_X
  in the collider frame (`five_fold`) → the reference weight.

The two Jacobians of the per-event form are verified against central
differences of the maps (E′, cos θ_e) → (Q², W²) and (cos θ_X, φ_X) → (t, φ)
in every run (`reference_jacobians`: below 10⁻⁶). The Landau function
reproduces ROOT's `TMath::Landau` to 4×10⁻⁷ (absolute).

There is no reference for K⁺ (parametrization interpolated from tables in a
long routine) and π⁰; those setups run the event checks only. DEMPgen's weight
expression is the same for all mesons.

## Setups

`setups.yml`: π⁺ at 5×41, 5×100, 10×100, 18×275; 5×100 with the Solve method;
K⁺Λ, K⁺Σ⁰ and π⁰ at 5×100. Sampling ranges as in DEMPgen's `Config_EIC.json`
(E′ 0.5–2.5 × beam energy, θ_e 60–175°, θ_X 0–100°), −t < 1 GeV². The
luminosity per setup is the one DEMPgen multiplies into its weights for those
beam energies.
