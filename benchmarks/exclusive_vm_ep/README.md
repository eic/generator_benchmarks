# Exclusive vector mesons in e+p: eSTARlight, Sartre and lAger against HERA

Compares e p → e′ p′ V (ρ, φ, J/ψ, Υ(1S)) in
[eSTARlight](https://github.com/eic/estarlight),
[Sartre](https://github.com/tobiastoll/sartre) and
[lAger](https://eicweb.phy.anl.gov/monte_carlo/lager), in photoproduction
(Q² → 0) and electroproduction, at 10×100 and 18×275 GeV, and each of them with
HERA measurements of σ(γp → Vp)(W), its Q² dependence and its t slope.

This is a separate benchmark from [`exclusive_vm`](../exclusive_vm) (e+A,
Sartre against eSTARlight): nothing in that directory is changed, so its setups,
results and checks stay as they are. It reuses that benchmark's reference
calculation of eSTARlight (`estarlight_model.py`, by import), its `check.py`,
and its rule for `sartreMain` (`use rule … as …` with this benchmark's own
output files: the CI jobs of the two benchmarks share `sim_output/` and must not
write the same files).

Sartre's e+p tables (bSat KMW) are the container's where it has them
(`$SARTRE_DIR/tables`, `sartre +tables`): φ and J/ψ in `eic_xl` since
eic/containers#678. The ρ tables are not installed there and are downloaded from
the Sartre table server (`EXCLUSIVE_VM_EP_TABLE_SERVER`), as is any set an older
container lacks. `versions.txt` lists the source of each set.

```
setups.yml ─┬─ e_starlight (container) ────────────── estarlight ─────────┐
            ├─ sartreMain + e+p tables ─────── sartre, sartre_nocorr ─────┼─ compare.py ─ report.md, tests.json ─ summary.py
            ├─ lager (container, or built) ──────────── lager ────────────┤
hera.yml ───┴─ scripts/models.py (flux; eSTARlight and lAger formulae) ───┘
```

## Generators and models

| | eSTARlight 1.2.0 | Sartre 2.20.1 | lAger 3.7.0 |
| --- | --- | --- | --- |
| model | parameterizations of σ(γp → Vp)(W), fitted to data, × (M²/(M²+Q²))^n(Q²) × exp(−b\|t\|) (ρ: dipole form factor) | dipole model bSat with the KMW parameters, amplitude tables | `oleksii_2vmp`: dispersive forward amplitude of Gryniuk and Vanderhaeghen (PRD 94, 074001; PRD 102, 014016), dipole in Q², R = σ_L/σ_T = ((cM²+Q²)/(cM²))^n − 1 |
| ρ, φ | yes (ρ as a narrow resonance, `PROD_MODE = 12`) | yes | no (φ only as `phi_clas12`, a CLAS12 parameterization with a fixed-target example; no EIC configuration) |
| J/ψ | yes | yes | yes (`examples/eic/00mrad`, 10on100 and 18on275) |
| Υ(1S) | yes; uses the Q² exponent of the ρ | no e+p tables | yes |
| Q² | 0 to any | 0.001–200 GeV² (tables); no Q² = 0 | from Q²min(y) |
| W | above its coherence cut (below) | W² < 20164 GeV² in the tables, continued above; \|t\| < 3 GeV² | from threshold |
| stated validity | fits to HERA and fixed-target data | small x (x_ℙ < 0.01); perturbative scale Q² + M² | J/ψ and Υ, threshold to HERA energies |
| photon flux | transverse, Budnev | transverse, Budnev; σ_L added with ε | transverse (Q²min term differs by ≤ 2 % at high Q²) |
| sampling | independent events | Markov chain (UNU.RAN HITRO): half of the events repeat the previous t | independent events |

Sartre is run twice: `sartre` with its corrections (real part of the amplitude,
skewedness) and `sartre_nocorr` without, as in the runcards of
`eic/SARTREdataset`; both with `maxLambdaUsedInCorrections = 0.4`.

lAger in `eicweb/eic_xl:nightly` of 2026-12-25 does not start
(`lager --help` exits with 139) and has no examples. The benchmark then marks
every lAger check as `error` and says so at the top of the summary; it does not
fail the generation job. With `--config EXCLUSIVE_VM_EP_LAGER=build` it builds
lAger 3.7.0 with the patches of the `eic-spack` recipe (commit `72eb31c`, after
eic-spack#1167 and #1168) into `sim_output/`; **all numbers below are from that
build.**

## One convention for all three

Each e+p sample is turned into σ(γ\*p → Vp) by dividing the cross section in a
(W, Q²) bin by the integral of one transverse flux over that bin,

d²N/dy dQ² = α/(2πQ²) [ (1 + (1−y)²)/y − 2 mₑ² y/Q² ],  y < 0.9,

which is the flux of eSTARlight and Sartre (checked against their source,
ratio 1 to 10⁻⁴) and within 2 % of lAger's. All numbers are σ_T + σ_L:

| generator | generated | brought to σ_T + σ_L by |
| --- | --- | --- |
| eSTARlight | flux × σ(W) F(Q²) | nothing (F is fitted to σ_T + σ_L) |
| Sartre | flux × (σ_T + ε σ_L) | weight 1/ε on longitudinal events |
| lAger | flux × (1 + εR) σ_T | weight (1+R)/(1+εR) |

No branching ratio enters (events are weighted with the cross section printed
before the decay). Photoproduction is Q² < 0.01 GeV² of the samples generated in
0 (Sartre: 0.001) < Q² < 1 GeV². HERA cross sections are elastic (proton
dissociation subtracted by the experiments) in their own t ranges, which are
listed in `hera.yml` and not corrected for; the generators are integrated over
all t.

## Checks

Per setup; statistical errors of the generators (from the scatter of 50 batches
of events) enter every range with 2 standard errors.

| test | quantity | passes when |
| --- | --- | --- |
| `<gen>_closure` (eSTARlight, lAger) | independent integration of the generator's formulae / printed cross section | within 2 % of 1 |
| `<gen>_events` | events with a final state other than e′ p′ + decay products, or four-momentum imbalance > 10⁻³ √s | none |
| `ratio_<gen>_estarlight` | σ(γ\*p) of Sartre, Sartre without corrections, lAger over eSTARlight in the window | 0.5–2 |
| `ratio_q2_<gen>_estarlight` (dis) | that ratio, highest of 8 log Q² bins over lowest | 0.5–2 |
| `threshold_ratio_lager_estarlight` (photo) | lAger / eSTARlight in 1.01–2 × (M + m_p) | 0.5–2 |
| `<gen>_hera_sigma` | σ in the W bin of the measurement (Q² bin in dis) | within 2 data errors + 20 % |
| `<gen>_hera_delta` (photo) | δ of σ ∝ W^δ, fitted where the HERA range and the setup overlap by more than a factor 1.5 in W | within 2 data errors + 0.1 |
| `<gen>_hera_b` (photo) | b of exp(−b\|t\|) in the t range of the measurement | within 2 data errors + 10 % |
| `<gen>_hera_n` (dis) | n of (M²/(M²+Q²))^n over the generated Q² range | within 2 data errors + 0.1 |

The window is 30 GeV < W < 0.9 √s in photoproduction, (0.45–0.9) √(0.9 s) in
electroproduction. The allowances (20 %, 0.1, 10 %) are the stated model
allowance on top of the data errors (statistical ⊕ systematic). Test names are
`exclusive_vm_ep_<setup>_<test>`. The collect job has `allow_failure`: the
benchmark is expected to report the disagreements below.

## Running

```
snakemake --cores 4 exclusive_vm_ep                                   # CI subset, container's lAger
snakemake --cores 4 exclusive_vm_ep --config EXCLUSIVE_VM_EP_SETUPS=all EXCLUSIVE_VM_EP_LAGER=build
```

`EXCLUSIVE_VM_EP_SETUPS` (`ci`, `all` or a list), `EXCLUSIVE_VM_EP_N_EVENTS`
(100000), `EXCLUSIVE_VM_EP_SEED`, `EXCLUSIVE_VM_EP_LAGER` (`container` or
`build`). The CI subset is every 18×275 setup and J/ψ, Υ photoproduction at
10×100.

## Results

All 16 setups, 100000 events per sample, seed 1, from a clean tree in
`eic_xl:nightly` (2026-12-25), lAger built as above; 34 minutes on 4 cores.
**189 of 210 checks pass, 21 fail, none in error.**

Ratios to eSTARlight of σ(γ\*p) in the window (**bold**: outside 0.5–2):

| setup | eSTARlight [nb] | Sartre | Sartre, no corr. | lAger | lAger, threshold |
| --- | --- | --- | --- | --- | --- |
| ρ 10×100 photo | 12420 | 0.85 | 0.79 | | |
| ρ 18×275 photo | 12800 | 0.88 | 0.82 | | |
| ρ 10×100 dis | 237 | 1.33 | 1.06 | | |
| ρ 18×275 dis | 275 | 1.55 | 1.26 | | |
| φ 10×100 photo | 768 | **2.92** | **2.66** | | |
| φ 18×275 photo | 821 | **2.98** | **2.67** | | |
| φ 10×100 dis | 32.7 | **2.16** | 1.76 | | |
| φ 18×275 dis | 38.5 | **2.46** | 2.00 | | |
| J/ψ 10×100 photo | 44.6 | 0.93 | 0.52 | 0.94 | 1.34 |
| J/ψ 18×275 photo | 56.0 | 0.97 | 0.59 | 0.99 | 1.25 |
| J/ψ 10×100 dis | 13.4 | 0.93 | **0.48** | 1.37 | |
| J/ψ 18×275 dis | 22.7 | 1.01 | 0.60 | 1.51 | |
| Υ 10×100 photo | 0.0877 | | | 1.01 | **4.16** |
| Υ 18×275 photo | 0.121 | | | 1.03 | **4.24** |
| Υ 10×100 dis | 0.0593 | | | 1.14 | |
| Υ 18×275 dis | 0.122 | | | 1.18 | |

Against HERA, 18×275 unless noted (**bold**: fails the check; data errors are
stat. ± syst.; references in `hera.yml`):

| quantity | HERA | eSTARlight | Sartre | Sartre, no corr. | lAger |
| --- | --- | --- | --- | --- | --- |
| ρ σ(γp), W = 71.7 GeV [μb] | 11.2 ± 0.1 +1.1 −1.2 (ZEUS) | 13.1 | 12.0 | 10.8 | |
| ρ σ(γp), 50–60 GeV [μb], 10×100 | 10.9 ± 0.2 +1.5 −1.3 (ZEUS) | 13.4 | 11.5 | 10.4 | |
| ρ δ | 0.16 ± 0.06 +0.11 −0.15 (ZEUS) | 0.16 | 0.18 | 0.22 | |
| ρ b [GeV⁻²] | 10.9 ± 0.3 +1.0 −0.5 (ZEUS) | 8.5 | 12.2 | 11.9 | |
| ρ σ(γ\*p), Q² = 2.4 GeV², W = 90 GeV [nb] | 647 ± 9 +28 −42 (ZEUS) | 468 | 779 | 612 | |
| ρ n | 2.37 ± 0.02 ± 0.06 (H1) | 2.34 | 2.35 | 2.42 | |
| φ σ(γp), 60–80 GeV [nb] | 960 ± 190 +210 −180 (ZEUS) | 841 | **2470** | **2240** | |
| φ b [GeV⁻²] | 7.3 ± 1.0 ± 0.8 (ZEUS) | 7.0 | 8.7 | 8.9 | |
| φ σ(γ\*p), Q² = 2.4 GeV², W = 75 GeV [nb] | 105.5 ± 3.4 +4.6 −6.0 (ZEUS) | 63.6 | **161** | 135 | |
| φ n | 2.40 ± 0.07 ± 0.07 (H1) | 2.37 | 2.40 | 2.60 | |
| J/ψ σ(γp), 40–50 GeV [nb], 10×100 | 46.0 ± 2.4 ± 4.0 (H1) | 47.4 | 43.6 | **25.1** | 44.4 |
| J/ψ σ(γp), W = 90 GeV [nb] | 81 ± 3 (H1 fit) | 74.3 | 70.0 | **44.4** | 77.1 |
| J/ψ δ | 0.69 ± 0.02 ± 0.03 (ZEUS) | 0.69 | 0.73 | 0.82 | 0.78 |
| J/ψ δ, 30–60 GeV, 10×100 | same | 0.74 | 0.78 | **1.00** | 0.74 |
| J/ψ b [GeV⁻²] | 4.15 ± 0.05 +0.30 −0.18 (ZEUS) | 3.97 | 4.75 | 4.67 | 3.94 |
| J/ψ σ(γ\*p), Q² = 2.5 GeV², W = 90 GeV [nb] | 39.7 ± 2.9 +5.9 −2.9 (ZEUS) | 42.0 | 41.8 | 27.1 | 54.0 |
| J/ψ n | 2.44 ± 0.08 (ZEUS) | 2.46 | 2.35 | 2.68 | **1.22** |
| J/ψ n, 10×100 | same | 2.44 | 2.57 | **2.87** | **1.22** |
| Υ σ(γp), 60–130 GeV [pb] | 160 ± 51 +48 −21 (ZEUS) | 167 | | | 173 |
| Υ δ | 1.2 ± 0.8 (ZEUS) | 0.83 | | | 0.86 |
| Υ b [GeV⁻²] | 4.3 +2.0 −1.3 +0.5 −0.6 (ZEUS) | 3.84 | | | 4.70 |

![σ(γp → Vp) against W in photoproduction](figures/photoproduction.png)

*σ(γp → Vp), Q² < 0.01 GeV², against W for ρ, φ, J/ψ and Υ: eSTARlight (orange),
Sartre with and without corrections (blue, light blue), lAger (green);
triangles 10×100, circles 18×275.*

![J/ψ electroproduction at 18×275](figures/ep_jpsi_18x275_dis.png)

*`ep_jpsi_18x275_dis`: σ(γ\*p) against W and Q² (ZEUS points at W = 90 GeV in
black) and dσ/d|t|.*

![φ photoproduction at 18×275](figures/ep_phi_18x275_photo.png)

*`ep_phi_18x275_photo`.*

## Findings

1. **lAger of the nightly container does not run** (exit 139); with the patched
   recipe it runs and its printed cross section is reproduced within 0.5 % (eSTARlight: within 0.2 %).
2. **J/ψ and Υ photoproduction agree** between eSTARlight, Sartre (with
   corrections) and lAger within 7 % in 30 GeV < W, and with H1/ZEUS in σ, δ
   and b within the checks.
3. **lAger's J/ψ Q² dependence is too flat**: n = 1.22 against 2.44 ± 0.08
   (ZEUS); lAger/eSTARlight rises by a factor 6.9 (10×100) and 7.4 (18×275)
   from Q² = 1–1.6 to 31–50 GeV². In the model, R = σ_L/σ_T grows as
   ((2.164 M² + Q²)/(2.164 M²))^2.131 − 1. Integrated over 1 < Q² < 50 GeV² it
   is 1.4–1.5 × eSTARlight. The Υ electroproduction samples are within 18 % of
   eSTARlight (Q² ≪ M²).
4. **Sartre φ is 2.2–3 × eSTARlight** and 2.6 × the ZEUS photoproduction cross
   section (2470 against 960 ± 280 nb); at Q² = 2.4 GeV² it is 1.5 × ZEUS
   (161 against 105.5 nb). eSTARlight is 0.6 × ZEUS there (63.6 nb; within the
   check's allowance). Sartre's ρ is within 15 % of eSTARlight at Q² → 0, where
   a dipole model for a light meson has no hard scale.
5. **Sartre without corrections is 0.5–0.6 × the corrected J/ψ cross section**
   and fails against H1 (25.1 against 46.0 nb; 44.4 against 81 nb). Production
   runcards with `enableCorrections = false` underestimate J/ψ by that factor.
6. **eSTARlight generates nothing just above threshold in e+p.** Its
   coherence-length cut `2 E_γ/(Q² + M²) > R` with R = 4.4 GeV⁻¹ for the proton
   (`gammaavm.cpp`) removes W < √(m_p² + 4.4 m_p M²): 2.27 GeV (φ), 6.36 GeV
   (J/ψ), 19.2 GeV (Υ), against thresholds of 1.96, 4.04 and 10.40 GeV. This is
   why lAger/eSTARlight is 4.2 in the Υ threshold window (10.5–20.8 GeV) and
   1.25–1.34 for J/ψ. Above the cut the two agree.
7. **lAger Υ at 10×100: 1 of 100000 events violates four-momentum conservation
   by 91 GeV** (Υ decay; the log has PHOTOS warnings on four-momentum
   non-conservation once). lAger's logs also have 0–22 `GSLRootFinder::Solve` errors
   per 100000 events.
8. **Sartre's statistical precision is 1.4–3.2 × worse than its event count
   suggests** (Markov-chain sampler, 50 % of events repeat the previous t), and
   it labels 3–27 % of e+p events as incoherent, which has no meaning for a
   proton; all events are used here.
9. eSTARlight's b is below ZEUS for ρ (8.5 against 10.9 ± 0.3 +1.0 −0.5 GeV⁻²; ZEUS
   fits exp(−b|t| + c t²), here a single exponential in |t| < 0.5 GeV²); it
   passes with the allowance.
10. Branching ratios differ if used: Υ → l⁺l⁻ is 0.0243 in eSTARlight, 0.0191
    in lAger's example.

## Not covered, not established

- Not run: lAger φ (`phi_clas12`, no EIC configuration) and ρ (no model);
  Sartre Υ (no e+p tables) and Q² = 0; eSTARlight's wide-resonance ρ
  (`PROD_MODE = 13`); beam crossing angle (lAger `25mrad`); bNonSat.
- Not compared: threshold data (GlueX, fixed target) — the threshold region is
  only compared between lAger and eSTARlight; t slopes in electroproduction;
  σ_L/σ_T and decay angular distributions; proton dissociation (none of the
  three generates it here).
- Not established: why Sartre labels e+p events incoherent; the cause of
  lAger's broken Υ event; whether Sartre's φ excess is the wave function or the
  dipole cross section. The lAger build was not tested in EICweb CI, where the
  nightly's own lAger is used and reports `error`.
- HERA numbers were read from the arXiv sources of the papers cited in
  `hera.yml`; HEPData and errata were not consulted. Not verified from the
  text: whether the ZEUS ρ electroproduction table (arXiv:0708.1478) is
  σ_T + σ_L or σ_T + ε σ_L (ε ≈ 1 at HERA), and the t range of the tabulated H1
  cross sections of arXiv:0910.5831 (only its n is used). The H1 point at
  W = 90 GeV is the normalization of H1's fit, not a measured bin.
- The ρ, φ and Υ σ points of HERA have 20–40 % errors; agreement with them is
  correspondingly weak, and the Υ δ (± 0.8) and b (+2.0 −1.3 GeV⁻²) hardly
  constrain the models.
- The W ranges of the δ and n fits are those of the EIC setup inside the HERA
  range, not the full HERA range; at 10×100 δ is fitted over 30–60 GeV only
  (ρ, Υ: no overlap, not evaluated).
