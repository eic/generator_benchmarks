# Photoproduction benchmark

Compares the Pythia6 used for EIC low-Q² samples (`pythia6-eic`, EIC tune) with
Pythia8 from the kinematic limit of Q² to 10 GeV², against HERA data. It tests
the statement that Pythia6 is needed because Pythia8 does not describe
photoproduction, and shows what the generators' differences mean at EIC energies.

| generator | what | steering |
| --- | --- | --- |
| `pythia6` | `pythia6-eic` (PYTHIA-RAD-CORR 1.3.0, Pythia 6.428): γ*p mixture `MSTP(14)=30` (VMD, anomalous and direct photon, DIS), EIC tune, no QED radiation | `cards/pythia6_eic.card`: the early-science card `STEER-FILES-SIDIS-epESR/input.9x130_q2_0to1_001.data_noradcor.eic`, unchanged; beams and ranges are set per sample |
| `pythia8` | Q² < 1 GeV²: photoproduction (`PDF:beamB2gamma`, resolved and direct photons, `SoftQCD:all` and `PhotonParton:all`). Q² > 1 GeV²: `WeakBosonExchange:ff2ff(t:gmZ)` with the settings of the ePIC campaigns | `cards/pythia8_photoproduction.cmnd`, `cards/pythia8_dis.cmnd` (eicSimuBeamEffects `dis_eicBeam_hiDiv_*`, without beam effects) |
| `pythia8_q2` | `pythia8` with the DIS factorization and renormalization scale Q² (`SigmaProcess:factorScale2 = 6`) instead of Pythia8's default pT² = Q²(1 − y) | `generators.yml` |
| `pythia6_dis4` | `pythia6` with `MSTP(19)=4` (Pythia's default) instead of the tune's 1. Not in the default selection | `generators.yml` |
| `sherpa` | Sherpa 3 at leading order with its parton shower, where it has a process: DIS (e q → e q) above Q² = 2.7 GeV², and hard photoproduction (two jets with p_T > 2 GeV, direct and resolved photon, equivalent-photon spectrum) for the `tagged` sample | `cards/sherpa_dis.yaml`, `cards/sherpa_photoproduction_{resolved,direct}.yaml` |

Pythia8 has no generator of the whole Q² range: photoproduction is limited to
`Photon:Q2max` ≤ 2 GeV² and W > 5 GeV, and treats the photon as real. The two
Pythia8 samples are joined at Q² = 1 GeV², where the ePIC DIS samples start.

Sherpa is a third, independent generator for the hard part only:

- No sample of all photoproduction events (`lowq2`, σ(γp)): in Sherpa 3.0.0
  minimum-bias photoproduction (`EVENT_TYPE: MinimumBias` with an EPA beam)
  initializes and then does not get past the first event.
- Hard photoproduction needs a jet cut, so only charged particles above about
  the cut (p_T > 2 GeV, the H1 data) are meaningful. It needs Sherpa's internal
  photon PDFs (SaS1M, `libSASGSherpa`), which a build without internal PDFs
  (Spack `sherpa~internal_pdfs`, as in `eic_xl` at the time of writing) does not have.
- DIS uses `NNPDF31_nnlo_as_0118_mc`, the set that ships with Sherpa. Sherpa
  sets a PDF to zero below the set's lower limit, Q = 1.65 GeV: there is no cross
  section below Q² = 2.7 GeV², and Sherpa is not compared there (`q2_min` in
  `generators.yml`).
- The report leaves Sherpa out of what it does not provide (–), with the reason
  in the setup's table of samples; this includes the case of no `Sherpa` on `PATH`.

## Setups and samples

A setup (`setups.yml`) is a beam configuration with samples in disjoint ranges of
Q². Pythia6 and Pythia8 produce every sample, Sherpa `tagged` and `dis`; all go
through Rivet on the fly, no event files are kept.

| setup | beams | samples (Q² [GeV²]; y) | data | CI |
| --- | --- | --- | --- | --- |
| `hera_820` | 27.5 GeV e⁺ on 820 GeV p | `tagged` (< 0.01; 0.3–0.7), `lowq2` (< 1; 0.001–0.95), `dis` (> 1; 0.001–0.95) | H1 charged particles, HERA σ_red, H1 and ZEUS σ(γp) | yes |
| `hera_920` | 27.5 GeV e⁺ on 920 GeV p | `lowq2` (< 1; 0.1–0.95) | ZEUS charged particles at high multiplicity | no |
| `eic_9x130` | 9 GeV e⁻ on 130 GeV p | `lowq2` (< 1; 0.01–0.95), `dis` (> 1; 0.01–0.95) | – | yes |
| `eic_9x275` | 9 GeV e⁻ on 275 GeV p | as `eic_9x130` | – | |
| `eic_18x275` | 18 GeV e⁻ on 275 GeV p | as `eic_9x130` | – | |

All samples have W > 10 GeV. `9x130` and `9x275` are the ep beam energies of the
ePIC Early Science Report (arXiv:2608.05377).

## Checks

| check | reference | rule |
| --- | --- | --- |
| total γp cross section | H1 (Z. Phys. C 69 (1995) 27: 165.3 ± 2.3 ± 10.9 µb at W = 200 GeV) and ZEUS (Nucl. Phys. B 627 (2002) 3: 174 ± 1 ± 13 µb at W = 209 GeV); at the EIC the Donnachie-Landshoff fit, with 5 % assumed | 2 standard deviations |
| σ(ep) in four ranges of Q² | ALLM97 parametrization of the measured F₂ (hep-ph/9712415), with F_L = 0 | 20 % |
| reduced cross section, 0.05 < Q² < 13 GeV² | HERA combined data at √s = 300 GeV (EPJC 75 (2015) 580), Rivet `HERA_2015_I1377206` | χ²/ndf < 4 or mean deviation < 20 % |
| charged particles in photoproduction, p_T > 2 GeV | H1 (EPJC 10 (1999) 363), Rivet `H1_1998_I477556` | same |
| charged particles in events with N_ch ≥ 20 | ZEUS (JHEP 12 (2021) 102), Rivet `ZEUS_2021_I1869927` | same |

σ(γp) is the generated σ(ep) at Q² < 0.01 GeV² divided by the equivalent-photon
flux (Budnev et al.), in bins of W. The χ² uses the errors of the data and the
statistical errors of the generator, so a check passes more easily with few
events; `scripts/histograms.py` holds the rule.

Without data, for information: charged-particle spectra, multiplicity, energy
flow and identified hadron yields at Q² < 1 GeV², and the momentum spectra of π⁻
against those of the scattered electron in the backward (−3.5 < η < −1.7) and
central (−1.7 < η < 1.3) acceptance, summed over all Q². The last one is the
hadron contamination that an electron identification has to reject in
inclusive measurements.

`analysis/MC_EIC_LOWQ2.cc` is the Rivet analysis of the cross sections and of
the spectra without data. It classifies events by the generator's subprocess
code (resolved photon, elastic, diffractive, direct photon, DIS).

## Findings

Reference run of 2026-12-12 (Sherpa: 2026-12-19): Pythia 6.428 (PYTHIA-RAD-CORR
1.3.0), Pythia 8.316, Sherpa 3.0.0, Rivet 4.1.4, 250 000 events per `events: 1`
sample (Sherpa `tagged`: 46 772 events in the range of y). Generator statistical
uncertainties are below 1% for the cross sections. A range gives the spread
over the setups. –: not provided by the configuration.

| quantity | reference | Pythia6 (ESR card) | Pythia8 (ePIC settings) | Pythia8, DIS at scale Q² | Pythia6, MSTP(19) = 4 | Sherpa (LO) |
| --- | --- | --- | --- | --- | --- | --- |
| σ(γp) at W ≈ 200 GeV [µb] | 169 ± 8.5 (H1, ZEUS) | 218–219 | 180–181 | – | 143–145 | – |
| σ(γp) at EIC energies [µb] | 122–130 (Donnachie–Landshoff) | 171–177 | 133–141 | – | 100–106 | – |
| σ(ep) / ALLM97, 10⁻⁵ < Q² < 10⁻² GeV² | 1 | 1.28–1.36 | 0.99–1.00 | – | 0.80–0.84 | – |
| σ(ep) / ALLM97, 0.1 < Q² < 1 GeV² | 1 | 1.20–1.37 | 1.49–1.76 | – | 0.90–1.03 | – |
| σ(ep) / ALLM97, 1 < Q² < 10 GeV² | 1 | 1.16–1.24 | 0.74–0.85 | 0.82–0.95 | 0.96–1.03 | – |
| σ(ep) / ALLM97, 3.2 < Q² < 10 GeV² | 1 | 1.19–1.21 | 0.88–0.95 | 0.98–1.05 | 1.01–1.04 | 1.02–1.15 |
| σ_red / HERA, 0.05 < Q² < 1 GeV² | 1 | 1.14 | 1.39 | – | 0.91 | – |
| σ_red / HERA, 1 < Q² < 3 GeV² | 1 | 1.10 | 0.41 | 0.76 | 0.88 | – |
| σ_red / HERA, 3 < Q² < 13 GeV² | 1 | 1.27 | 0.62 | 1.09 | 1.06 | 0.87 |
| H1 charged particles, p_T > 2 GeV | 1 | 0.69 | 1.05 | – | 0.69 | 0.73 |
| ZEUS multiplicity, N_ch ≥ 20 | 1 | 0.57 | 1.71 | – | 0.58 | – |
| checks passed (all setups) | | 9 of 32 | 21 of 32 | 9 of 10 | 22 of 32 | 6 of 8 |

- **Q² → 0, collider energies.** Pythia8 photoproduction reproduces the total γp
  cross section (+7% at W ≈ 200 GeV, +1.3σ) and the H1 high-p_T charged-particle
  spectra (within 5–14%). The Pythia6 ESR card is 29–40% high in σ(γp) and
  25–31% low for p_T > 2 GeV.
- **Origin of the Pythia6 excess.** With `MSTP(19) = 1` the DIS process (ISUB 99)
  has a cross section ∝ 1/(Q² + m_ρ²) that stays finite at Q² → 0 and is added to
  the VMD, anomalous and direct photon classes. The excess is absent at
  W ≈ 10 GeV and reaches 35–40% for W ≳ 60 GeV. With `MSTP(19) = 4` (Pythia 6.4
  default) σ(γp) is 15–20% low instead, and the cross section is within 20% of
  the references over the full Q² range. `MSTP(19)` does not change the
  high-p_T deficit.
- **0.1 < Q² < 1 GeV².** Pythia8 photoproduction has no Q² dependence beyond the
  photon flux: it is at the HERA σ_red for Q² ≈ 0.1 GeV² and a factor 2 high for
  Q² = 0.4–0.85 GeV². `Photon:Q2max` is limited to 2 GeV² and `Photon:Wmin` to
  5 GeV, so there is a seam at the Q² where the sample changes to DIS, and the
  fixed-target (HERMES, COMPASS, JLab) range of W is not available. Pythia6
  covers this range with one sample, 14–37% high.
- **1 < Q² < 13 GeV².** Pythia8 with the ePIC DIS settings is a factor 2.4 below
  the HERA σ_red for 1–3 GeV² and 1.6 below for 3–13 GeV². The settings leave
  `SigmaProcess:factorScale2` at its default, which for this 2 → 2 process is
  p_T² = Q²(1 − y), so the CTEQ5L densities are evaluated below Q² at high y.
  With the scale Q² (`= 6`) the ratios are 0.76 and 1.09. The remaining deficit
  below 3 GeV² is that of CTEQ5L at low x (LO F₂ 0.59 against ALLM97 0.98 at
  x = 3.3·10⁻⁵, Q² = 2 GeV²).
- **Sherpa.** Leading-order DIS is within 15% of ALLM97 for 3.2 < Q² < 10 GeV²
  and 13% below the HERA σ_red for 3–13 GeV²; it has no cross section below
  Q² = 2.7 GeV² (PDF limit), so it says nothing about the range where the
  Pythia versions differ most. Hard photoproduction is 27% below the H1
  charged-particle cross sections for p_T > 2 GeV, about as low as Pythia6, with
  a flat ratio in p_T and the η dependence of the data.
- **High multiplicity.** Neither Pythia version describes the ZEUS N_ch ≥ 20 sample:
  Pythia6 (no multiparton interactions, `MSTP(81) = 0`) has no events beyond
  N_ch ≈ 27, Pythia8 with `pT0Ref = 3` has 1.7 times the data on average.
- **EIC kinematics (no data).** At 9×130 GeV Pythia8 has a harder hadron p_T
  spectrum (2 to 2.5 times the Pythia6 rate for p_T > 1 GeV), 18% fewer K± and 24% fewer
  p, p̄. The π⁻/e⁻ ratio for Q² > 1 GeV² electrons in −1.7 < η < 1.3 and
  0.5 < p < 2 GeV is 635 ± 12 (Pythia6), 1230 ± 53 (Pythia8, ePIC settings) and
  714 ± 19 (Pythia8, scale Q²). The π⁻ cross sections agree within 6%; the difference is
  in the rate of scattered electrons, which follows the DIS scale choice.

Pythia6 runs unseeded, so its checks that are close to the 20% tolerance can
change between runs. The benchmark result is `fail` as long as one default
configuration misses a check; the CI job is allowed to fail.

### Reference figures

From the reference run with all configurations (`PHOTOPRODUCTION_SETUPS=all
PHOTOPRODUCTION_GENERATORS=all`), kept in `reference/`. Bands and bars of the
generators are statistical uncertainties.

Total γp cross section against W, HERA and EIC 9×130 GeV:

![σ(γp) against W, HERA](reference/hera_820/sigma_gamma_p.png)
![σ(γp) against W, EIC 9×130 GeV](reference/eic_9x130/sigma_gamma_p.png)

Inclusive cross section against Q² with the subprocess classes, HERA and EIC 9×130 GeV:

![dσ/dlog Q² against ALLM97, HERA](reference/hera_820/cross_section_q2.png)
![dσ/dlog Q² against ALLM97, EIC 9×130 GeV](reference/eic_9x130/cross_section_q2.png)

Reduced cross section against the HERA combined data:

![σ_red against HERA data](reference/hera_820/sigma_reduced.png)

Charged particles in tagged photoproduction (H1) and at high multiplicity (ZEUS):

![H1 charged particles](reference/hera_820/h1_charged.png)
![ZEUS high-multiplicity photoproduction](reference/hera_920/zeus_multiplicity.png)

EIC 9×130 GeV, no data: hadronic final state for Q² < 1 GeV², and π⁻ against the scattered electron:

![Hadronic final state at 9×130 GeV](reference/eic_9x130/hadrons.png)
![π⁻ background to the scattered electron at 9×130 GeV](reference/eic_9x130/electron_background.png)

## Running

```
snakemake --cores 4 photoproduction
snakemake --cores 8 photoproduction --config PHOTOPRODUCTION_SETUPS=all PHOTOPRODUCTION_N_EVENTS=1000000
snakemake --cores 4 photoproduction --config PHOTOPRODUCTION_GENERATORS=pythia6,pythia6_dis4,pythia8
snakemake --cores 4 results/photoproduction/eic_9x130/report.md
```

| option | default | meaning |
| --- | --- | --- |
| `PHOTOPRODUCTION_SETUPS` | `ci` | `ci`, `all`, or a list of setups |
| `PHOTOPRODUCTION_GENERATORS` | `default` | `default`, `all`, or a list of configurations of `generators.yml` |
| `PHOTOPRODUCTION_N_EVENTS` | 250000 | events of a sample with `events: 1` in `setups.yml` (the CI job uses 50000) |
| `PHOTOPRODUCTION_SEED` | `BENCHMARK_RNG_SEED`, 1 | Pythia8 and Sherpa seed |
| `PHOTOPRODUCTION_SAMPLE_TIMEOUT` | 0 | minutes after which a generator run is stopped, with the ends of its logs in the rule's log (0: no limit; the CI job uses 45) |

On the GitLab CI runner, in `eic_xl`, Rivet 4.1.5 needs about 6 ms per event (150 to 250 events/s), and about
ten times that for the Pythia8 sample of `hera_920` (`ZEUS_2021_I1869927`): the CI job therefore runs 50000 events
per sample unit, without `hera_920`. Outside the container, with the builds named under Limitations,
`hera_820`, `hera_920` and `eic_9x130` take about 20 minutes on 4 cores, all setups with all configurations about 45 minutes,
without Sherpa. Sherpa adds about 8 minutes per `dis` sample and, where it has photon PDFs, about 50 minutes
for `tagged` (its resolved-photon run generates 40 events/s); each sample uses 2 cores.

`pythia6-eic` and `Sherpa` are taken from `PATH` (`eic_xl` has both); only the Pythia8 driver and
the Rivet plugin are built.

Outputs:

| path | content |
| --- | --- |
| `results/photoproduction/summary.md` | all checks of all setups |
| `results/photoproduction/<setup>/report.md` | samples, tables, figures of a setup |
| `results/photoproduction/<setup>/tests.json` | the checks in the common_bench test format |
| `results/photoproduction.json` | benchmark result (collect_tests format) |
| `results/photoproduction/versions.txt` | generator and Rivet versions |
| `sim_output/photoproduction/<setup>/<generator>_<sample>.*` | Rivet histograms (`.yoda`), cross sections (`.json`), steering, logs |

## Layout

| path | description |
| --- | --- |
| `setups.yml` | beam configurations and their samples |
| `generators.yml` | generator configurations and variants |
| `cards/` | steering cards (Pythia6, Pythia8) and run cards (Sherpa) |
| `analysis/MC_EIC_LOWQ2.cc` | Rivet analysis: cross sections against Q², y; spectra |
| `Snakefile` | build, generation, report and summary rules |
| `config.yml` | GitLab CI jobs |
| `benchmark.json` | benchmark definition (name, target pass fraction) |
| `reference/` | figures of the reference run (see Findings) |
| `scripts/pythia8_hepmc.cc` | Pythia8 with a steering file: HepMC3 and a JSON summary |
| `scripts/pythia6_hepmc.py` | runs `pythia6-eic` and converts its text events to HepMC3 on the fly |
| `scripts/sherpa_hepmc.py` | runs Sherpa and passes its HepMC3 events on: mirrored to the hadron beam along +z, range of y selected |
| `scripts/run_sample.py` | one sample: generator piped into Rivet |
| `scripts/reference.py` | photon flux, Donnachie-Landshoff, ALLM97, σ(γp) data |
| `scripts/histograms.py` | YODA readers and the comparison rule |
| `scripts/report.py` | per-setup figures, `report.md` and `tests.json` |
| `scripts/summary.py` | `summary.md` and `results/photoproduction.json` |
| `scripts/check.py` | exits non-zero unless the benchmark result is pass (CI collect job) |

## Limitations

* `pythia6-eic` seeds itself from `/dev/urandom`: its samples are not
  reproducible event by event. The seed is in the report.
* The ALLM97 reference neglects F_L (a few percent at high y) and has the
  accuracy of a fit, about 5 to 10 %. Radiative corrections are off in both Pythia
  generators, as in the data.
* The Rivet analysis of σ_red fills bins of Q² that are wider than the data's
  Q² points; where σ_red rises steeply with Q² this biases the comparison by up
  to 10 %. The first bin (Q² = 0.045 GeV²) is not tested for this reason.
* H1's charged-particle cross sections are σ(γp): the generated σ(ep) is divided
  by the flux integral of the measurement, 0.0136.
* Pythia8's direct-photon processes need a p_T cut (`PhaseSpace:pTHatMin = 1.5`);
  below it the resolved photon covers the same final states. The direct part is
  about 1 % of σ(γp).
* Pythia8 photoproduction needs W > 5 GeV, so the benchmark does not reach the
  fixed-target regime (HERMES, COMPASS, JLab), to which the EIC tune's
  fragmentation parameters are attributed, nor the lowest W of the 5 × 41 GeV
  setting.
* Sherpa's hard photoproduction has Q² = 0 exactly (collinear scattered lepton)
  and depends on the jet cut of 2 GeV; lower cuts were not tried. Its DIS and
  photoproduction runs use the NNLO set NNPDF31 with leading-order matrix elements.
* Tested with Pythia 8.316 built from source and Rivet 4.1.4 and Sherpa 3.0.0
  from conda-forge. Inside `eic_xl` (Rivet 4.1.5, Sherpa without internal PDFs), in the
  GitLab CI job, the Pythia6 and Pythia8 samples run; Sherpa generates its events but
  writes none to the FIFO of `scripts/sherpa_hepmc.py`, so its samples fail there.
* Nuclear beams are not covered.
