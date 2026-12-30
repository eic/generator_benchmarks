# Inclusive DIS benchmark: Pythia 8, Herwig 7, Sherpa and DJANGOH vs a leading-order reference

Compares inclusive neutral-current DIS, e⁻ p → e⁻ X, of
[Pythia 8](https://pythia.org), [Herwig 7](https://herwig.hepforge.org),
[Sherpa](https://sherpa-team.gitlab.io) and [DJANGOH](https://github.com/spiesber/DJANGOH) at leading
order with a reference calculation: the quark-parton-model cross section integrated with the same
LHAPDF set.

At leading order the cross section in Q², x and y of the scattered electron is fixed by the parton
distributions and the electroweak couplings,

    d²σ/dx dQ² = 2πα²/(x Q⁴) · [ Y₊ F₂ + Y₋ xF₃ ],    Y± = 1 ± (1 − y)²,

and neither shower nor hadronisation should change it. A generator configured with the same
distributions, scale and couplings has to reproduce it; where one does not, either a setting
differs or the event record is not what the hard process generated.

```
setups.yml ─┬─ Pythia 8  (pythia8/dis.cc) ─────────┐
            ├─ Sherpa    (Amegic, LO) ─────────────┼─ Rivet MC_EIC_DIS ─┐
            ├─ Herwig 7  (MEDISNC, LO) ────────────┤                    ├─ compare.py ─ report.md, tests.json
            ├─ DJANGOH   (Born; with QED radiation)┘                    │      └─ summary.py ─ summary.md
            └─ dis_reference.py (α(0) and running α) ───────────────────┘
```

## Samples

| sample | process | α | settings that differ from the generator's defaults |
| --- | --- | --- | --- |
| `pythia8` | `WeakBosonExchange:ff2ff(t:gmZ)`, shower as in Pythia's DIS examples (`dipoleRecoil`) | α(0) | `factorScale2 = 6`, `mHatMin = 1`, `pTHatMinDiverge = 0.5`, `alphaEMorder = 0` (finding 1) |
| `sherpa` | `11 93 -> 11 93`, Amegic, default (METS) scale | α(0) (`EW_SCHEME: alpha0`) | no QED radiation (`YFS`, `ME_QED`), no multiple interactions (finding 3) |
| `herwig` | `MEDISNC`, angular-ordered shower | running | no upper Q² limit, no parton distribution for the electron (finding 4) |
| `djangoh` | HERACLES Born cross section, LEPTO and JETSET for the hadronic final state | α(0) | `GSW-PARAM 2 0 0 0 0 0 0 0 0 0 0` (no corrections), only the non-radiative channel, `STRUCTFUNC 0 2 <LHAPDF id>`, `FLONG 0` (finding 7) |
| `pythia8_rad` | `pythia8` with photon emission from the electron in the time-like shower; **not checked** | α(0) | `TimeShower:QEDshowerByL = on`; the electron's parton distribution and the space-like QED shower stay off (finding 9) |
| `herwig_rad` | `herwig` with Herwig's default parton distribution for the electron (`LeptonLeptonPDF`): collinear photons before the hard process; **not checked** | running | `e-:PDF` left at `/Herwig/Partons/LeptonPDF` (findings 4, 9) |
| `pythia6` | PYTHIA 6.428 as `pythiaeRHIC` (pythia6-eic) with the steering file it ships for ep (`STEER-FILES-Orig/input.data_noradcor.eic`: `MSEL = 2`, `MSTP(14) = 30`, i.e. direct, VMD and anomalous photon processes, diffraction, its EIC tune); **not checked** | PYTHIA 6's | beams, `MSTP(51)` = LHAPDF id with `MSTP(52) = 2`, cuts 10⁻⁷ < x < 0.99, 0.9 y_min < y < 0.95, Q² > 0.9 Q²_min of the scattered electron (finding 10) |
| `pythia6_rad` | the same with RADGEN (switch for radiative corrections 1, after a run with 2 that makes its lookup table); **not checked, and only made with `--config INCLUSIVE_DIS_RADGEN=on`** | | as `pythia6` (finding 10) |
| `djangoh_rad` | the same with leptonic QED radiation; **not checked** | α(0) in the Born term, running in the corrections | `GSW-PARAM 2 1 3 1 0 0 2 0 0 0 0` (DJANGOH's defaults), channels: non-radiative, initial-state, final-state, Compton (finding 8) |

All use one LHAPDF set for the proton (`pdf` of the setup), no QED radiation from the lepton
(the three `_rad` samples excepted; Herwig's shower has its default `Interactions QEDQCD` in both of
its samples), and start at 0.9 times the lower Q² edge of the fiducial range. DJANGOH has
no cut on Q² alone that works in both modes: with `ICUT = 2` (Q² and W) its radiative integration stops
on a NaN, so both samples use `ICUT = 3` with Q², y and W of the scattered lepton from 0.9 times the
fiducial lower edges of Q², y and W² and y up to 1. DJANGOH's random numbers start from a built-in
seed; `INCLUSIVE_DIS_SEED` does not reach it. It writes HepMC3 itself (code word `HEPMC3` of the
`eic_xl` build), and only the events that got a hadronic final state: the sample's cross section is
the integrated one times the written part (99.99 % and 100 % of the Born events, 99.2 % and 99.4 %
with radiation). `scripts/pdfsets.sh` collects the sets:
the setup's and the two Herwig loads at start-up (CT14lo, CT14nlo), from `LHAPDF_DATA_PATH` or from the
set Sherpa ships. All three are in `eic_xl` (CT14 since eic/containers#682); nothing is downloaded, and
a set that is missing stops the benchmark with a message.

The reference (`scripts/dis_reference.py`) has F₂ and xF₃ of the quark-parton model with photon and Z
exchange, five massless flavours, F_L = 0, scale Q², and α either fixed at α(0) or running as in
Pythia and ThePEG. It is integrated with the midpoint rule in (ln Q², ln y) and binned as the Rivet
analysis bins (`rivet/binning.json`). Each generator is compared with the reference that has its α.

Electroweak inputs: the reference has α(0) = 1/137.036, G_F, M_Z = 91.1876 GeV and sin²θ_W = 0.23121,
with the Z terms normalised by G_F. DJANGOH's Born term has α(0), M_Z = 91.1876 GeV and the on-shell
sin²θ_W = 0.2215 (M_W = 80.457 GeV from G_μ, `LPARIN(1) = 2`), with the Z terms normalised by
1/(4 sin²θ_W cos²θ_W). Putting DJANGOH's values into the reference changes it by +0.007 % (10×100) and
+0.010 % (18×275), so the same reference is used. α_s does not enter (no F_L); LEPTO's first-order
matrix elements and parton showers (`CASCADES` 12, the default) only shape the hadronic final state.

## Checks

Per setup and generator, in the fiducial range (Q², y, W² of `setups.yml`), kinematics from the
scattered electron (Rivet analysis `MC_EIC_DIS`):

| test | quantity | passes when |
| --- | --- | --- |
| `<generator>_cross_section` | fiducial cross section / reference | within 3 % of 1 |
| `<generator>_shape` | the same in 5 groups of bins of each of log Q², log x, y: largest deviation | within 5 % of 1 |
| `<generator>_electron_x` | part of the events whose electron x is more than 2 % from the parton momentum fraction recorded for the hard process (`GenPdfInfo`; DJANGOH: event attributes `dtrueX`, `dtrueQ2`) | at most 5 % |
| `<generator>_electron_q2` | part of the events whose electron Q² is more than 2 % from the recorded scale squared | at most 1 % |
| `<generator>_momentum` | part of the cross section in events violating four-momentum conservation (10⁻⁴ √s) | at most 10⁻³ |
| `reference_convergence` | change of the reference when its grid is halved | at most 10⁻³ |

A check passes when its range is reached within two standard errors. The two `electron` checks
compare with what each generator writes into its event record; the recorded scale is the generator's
factorisation scale, which need not be Q². The `_rad` samples go through the same analysis and are drawn
with open markers, but their numbers are not checks: the reference is the Born cross section.

## Findings

Container `eic_xl:nightly` of 2026-12-30 (Pythia 8.316, Sherpa 3.0.5, Herwig 7.3.0, DJANGOH 4.6.22,
Rivet 4.1.5), NNPDF31_nnlo_as_0118_mc, 100000 events per sample:

| setup | generator | σ fiducial [nb] | reference [nb] | ratio | largest deviation in bins | x shifted | Q² shifted |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `ep_10x100` | Pythia 8 | 40.77 ± 0.14 | 41.13 | 0.991 ± 0.003 | −1.8 % | 10.1 % | 0.4 % |
| | Sherpa | 41.27 ± 0.14 | 41.13 | 1.004 ± 0.004 | −3.2 % (lowest x) | 4.1 % | 3.6 % |
| | Herwig 7 | 43.85 ± 0.15 | 43.55 | 1.007 ± 0.003 | −3.6 % (highest x) | 3.9 % | 2.9 % |
| | DJANGOH | 41.17 ± 0.14 | 41.13 | 1.001 ± 0.003 | −1.5 % | 0 | 0 |
| | DJANGOH with QED radiation (not checked) | 44.66 ± 0.15 | 41.13 | 1.086 ± 0.004 | +40 % (y > 0.45) | 41 % | 26 % |
| | Pythia 8 with QED radiation (not checked) | 40.16 ± 0.14 | 41.13 | 0.977 ± 0.003 | −11.7 % (highest x) | 23 % | 6.7 % |
| | PYTHIA 6 (not checked) | 43.48 ± 0.15 | 41.13 | 1.057 ± 0.004 | +9.7 % (x < 0.013) | – | – |
| | Herwig 7 with QED radiation (not checked) | 43.93 ± 0.15 | 43.55 | 1.009 ± 0.004 | −15.9 % (highest x) | 21 % | 14.5 % |
| `ep_18x275` | Pythia 8 | 63.96 ± 0.24 | 64.18 | 0.997 ± 0.004 | −1.2 % | 16.9 % | 0.5 % |
| | Sherpa | 64.40 ± 0.24 | 64.18 | 1.003 ± 0.004 | −11.4 % (y > 0.45) | 5.7 % | 4.1 % |
| | Herwig 7 | 69.08 ± 0.25 | 68.05 | 1.015 ± 0.004 | +4.3 % | 4.1 % | 2.2 % |
| | DJANGOH | 64.21 ± 0.22 | 64.18 | 1.001 ± 0.003 | +1.5 % | 0 | 0 |
| | DJANGOH with QED radiation (not checked) | 73.99 ± 0.25 | 64.18 | 1.153 ± 0.004 | +47 % (y > 0.45) | 45 % | 29 % |
| | Pythia 8 with QED radiation (not checked) | 63.60 ± 0.23 | 64.18 | 0.991 ± 0.004 | −4.9 % (y < 0.05) | 29 % | 6.9 % |
| | PYTHIA 6 (not checked) | 69.07 ± 0.23 | 64.18 | 1.076 ± 0.004 | +12.0 % (x < 0.003) | – | – |
| | Herwig 7 with QED radiation (not checked) | 71.18 ± 0.26 | 68.05 | 1.046 ± 0.004 | +11.0 % (y > 0.45) | 24 % | 15.7 % |

32 of 42 checks pass (26 of 34 without DJANGOH, whose two failures are finding 7); the samples with
QED radiation add no check and change no number of the others. The benchmark
result is **fail** by design until the items below are resolved.

1. **Pythia 8 defaults do not give the leading-order DIS cross section.** At 10×100 GeV, with only
   the process and Q² > 9 GeV² set, the fiducial cross section is 0.938 ± 0.005 of the reference,
   falling to 0.5 at the highest y. Three defaults cause this:
   - `SigmaProcess:factorScale2 = 1` (transverse mass, not Q²): 0.938 → 0.983 with `= 6` (−t̂);
   - `PhaseSpace:pTHatMinDiverge = 1` GeV removes y > 1 − 1/Q²: 0.983 → 0.990 with `= 0.5`,
     and the y dependence becomes flat;
   - `PhaseSpace:mHatMin = 4` GeV removes x·s < 16 GeV² (set to 1; its effect was not measured
     separately).

   With these and α(0) Pythia 8 agrees within 1 % in every bin.
2. **Pythia 8: x of the electron differs from the hard process's x in 10–17 % of the events** by more
   than 2 % (median ratio 0.992), while Q² is kept. The cross section in x and y is not visibly
   affected.
3. **Sherpa: 11 % deficit at y > 0.45 (lowest x) at 18×275 GeV**, 3 % at 10×100 GeV, with the
   integrated cross section right to 0.4 %; in 4 % of the events the electron's Q² differs from the
   recorded scale. `SHOWER: {KIN_SCHEME: 1}` (as in Sherpa's HERA example) gives identical events.
   Two technical points: Comix does not return from colour sampling for this 2 → 2 process (Amegic
   is used), and a scale `VAR{Abs2(p[2]-p[0])}` is negative, which leaves the integration without
   points.
4. **Herwig 7: `snippets/EPCollider.in` leaves a parton distribution on the electron**
   (`LeptonLeptonPDF`). With it the electron's x
   and Q² are not those of the hard process in 21–24 % and 15–16 % of the events, the cross section
   against x and y is off by up to 16 %, and the integrated cross section is 4.6 % high at
   18×275 GeV (numbers of the previous run of this benchmark). The benchmark sets `e-:PDF` to `NoPDF`: the cross section then agrees within 1.5 %
   and within 5 % in all groups of bins, and the shifted parts fall to 4 % (x) and 2–3 % (Q²), the
   latter still above the 1 % of the check. Herwig's default cut `NeutralCurrentCut:MaxQ2` removes
   everything above 100 GeV²; the benchmark lifts it.
5. **α**: Pythia 8 and Sherpa are run with α(0); Herwig's α runs, which raises the cross section by
   5.9 % (10×100) and 6.0 % (18×275) in the reference.
6. **Four-momentum** is conserved in every event of Pythia 8, Sherpa and Herwig 7.
7. **DJANGOH's Born cross section agrees with the reference to 0.1 %** (1.0010 ± 0.0034 and
   1.0005 ± 0.0034) and within 1.5 % in every group of bins, and the electron's x and Q² are those
   DJANGOH records for the boson vertex in every event. HERACLES' own integral in its generation
   cuts (Q² > 9 GeV², y > 0.009, W > 3 GeV; accuracy 10⁻⁴) is 1.0010 (10×100) and 1.0002 (18×275)
   of the reference integrated in the same cuts. **Its event record does not conserve
   four-momentum**: the final state misses the beams' four-momentum by more than 10⁻⁴ √s in 15.3 %
   (10×100) and 7.4 % (18×275) of the fiducial cross section, by more than 10⁻³ √s in 7.6 % and 0.6 %,
   and by more than 10⁻² √s (0.6 GeV) in 1.3 % at 10×100 GeV. The check fails in both setups. DJANGOH
   counts such events itself ("Energy-momentum mismatch" in its output). In the 20000 charged-current
   events looked at by hand (inclusive_cc_dis) the largest misses were in E and p_z along the proton
   with opposite sign.
8. **DJANGOH with leptonic QED radiation** (information, not a check): in the same fiducial range of
   the scattered electron's Q², y, W² the cross section is 1.086 ± 0.004 (10×100) and 1.153 ± 0.004
   (18×275) of the Born reference, rising with y to +40 % and +47 % above y = 0.45 and falling at the
   highest x (figure). In 41–45 % of the events the electron's x differs by more than 2 % from x at
   the boson vertex, in 26–29 % its Q². These numbers contain the photon self energy
   (`LPARIN(7) = 2`) and no weak corrections or quark radiation. 0.8 % and 0.6 % of the sampled events
   got no hadronic final state and are not in the sample.
9. **Pythia 8 and Herwig 7 with QED radiation** (information, not a check; leading-logarithmic
   photon emission, not the O(α) calculation of DJANGOH):
   - **Pythia 8, time-like emission from the electron only**: 0.977 ± 0.003 and 0.991 ± 0.004 of the
     Born reference (the Born sample: 0.991, 0.997), −11.7 % at the highest x at 10×100 GeV, −4.9 % at
     y < 0.05 at 18×275 GeV; the electron's Q² is shifted in 6.7 % and 6.9 % of the cross section
     (0.4–0.5 % without). There is no rise at high y: that comes from initial-state radiation.
     Four-momentum is not conserved to 10⁻⁴ √s in 1.6 % of the fiducial cross section at 10×100 GeV
     (none at 18×275 GeV, none in the Born sample).
   - **Pythia 8 with the electron's parton distribution (`PDF:lepton = on`, with or without the
     space-like QED shower and `dipoleRecoil`) does not sample the cross section**: at 18×275 GeV†
     47 ± 5 nb and 47 ± 9 nb for two seeds and 46 ± 5 nb without `dipoleRecoil`, against 86.5 ± 0.4 nb
     at Born level in the same generation range, with "maximum for cross section violated" and
     2.7·10⁷ trials for 20000 events. Initial-state radiation is therefore not in `pythia8_rad`.
     Pythia's DIS examples switch all of this off.
   - **Herwig 7 with its default electron distribution**: 1.009 ± 0.004 and 1.046 ± 0.004 of the Born
     reference (1.007 and 1.015 without), −15.9 % at the highest x at 10×100 GeV and +11.0 % at
     y > 0.45 at 18×275 GeV: the sign and place of DJANGOH's correction (+47 %) at about a quarter of
     its size. x is shifted in 21–24 %, Q² in 14.5–15.7 % of the cross section. This is the sample of
     finding 4 kept for comparison.

   † separate runs of 20000 events, not the benchmark's samples.
10. **PYTHIA 6 and RADGEN** (`pythiaeRHIC`; information, not a check). The container also has
    BeAGLE 1.03.02, which needs FLUKA at run time; FLUKA is not in the container (licence), so there
    is no BeAGLE sample.
    - **PYTHIA 6 without radiative corrections** is 1.057 ± 0.004 (10×100) and 1.076 ± 0.004 (18×275)
      of the leading-order reference, rising towards low x (+10 % and +12 % in the lowest group of
      bins) and falling to +2 % and +3 % at the highest x. Its EIC steering is not the quark-parton
      model: 11 % of the events at 18×275 GeV are not `q γ* → q` (subprocess 99) but resolved-photon,
      diffractive and first-order processes†. That is why it is not checked. Its text output is
      converted with eic-smear (`BuildTree`, `TreeToHepMC`), which writes no `GenPdfInfo`: there is
      no recorded hard process to compare the electron with. Four-momentum is conserved (at most
      2·10⁻⁵ of the cross section off by 10⁻⁴ √s). Mean charged multiplicity 8.5 and 11.2.
    - **RADGEN's cross section is not understood.** At 18×275 GeV (100000 events, run with
      `INCLUSIVE_DIS_RADGEN=on`)† PYTHIA reports 184.9 nb for the radiative sample against 79.6 nb
      without, and the fiducial cross section is 2.205 ± 0.008 of the Born reference: 2.60 for
      y < 0.05, 2.41, 2.26, 2.01, and 1.59 for y > 0.45. DJANGOH's correction in the same bins is
      0.93, 1.06, 1.16, 1.24, 1.47 (finding 8): half the size at high y and of the opposite trend.
      The factor RADGEN stores per event (`SigRadCor`) has a mean of 2.2 and lies between 0.8 and
      7.5; 78 % of the events have a radiated photon. Whether the cross section PYTHIA prints is
      the right normalisation of a RADGEN sample, and what the tabulated correction contains
      (RADGEN prints "Radiative corrections for photoproduction (xmin=1.e-09)" and "Elastic and
      quesielastric contributions set to ZERO"), could not be found out from the container, which
      has neither RADGEN's source nor its documentation.
    - **RADGEN does not return at 10×100 GeV** with the benchmark's cuts: the run stops producing
      events after 3060 (y > 0.009) at full CPU, after 450 with y > 0.02†, after 164 with
      `CKIN(77) = 1.2`†, and completes 20000 events only with y > 0.05†, which is inside the fiducial
      range. At 18×275 GeV 100000 events completed in 33 minutes (the sample without RADGEN takes 3).
    - RADGEN's table refuses x below 10⁻⁷ and y above 0.95 (`radgen.inc`), so both PYTHIA 6 samples are
      generated up to y = 0.95, the upper edge of the fiducial range.
    - For these reasons `pythia6_rad` is not part of the default selection. With
      `--config INCLUSIVE_DIS_RADGEN=on` its generation is stopped after `INCLUSIVE_DIS_RADGEN_TIMEOUT`
      seconds (default 3600) and the rule then fails with the number of events written.

    † separate runs, not the benchmark's default samples.

Not established: which step moves the electron in the remaining 2–4 % of Herwig's and Sherpa's events. Both were tried without their
shower; Herwig 7.3.0 then stops on an assertion (`ThreeVector::unit`) and Sherpa 3.0.5 on colour
checks, so the attribution to the shower is a hypothesis. The remaining 0.9 % (2.5 standard errors)
of Pythia 8 at 10×100 GeV is not explained either; bottom quarks contribute 0.1 % and charm 9 % of
the reference.

Not tested for DJANGOH: the cause of the four-momentum mismatch (LEPTO's remnant treatment and
single precision are candidates, neither was isolated); other seeds; `CASCADES`, `FRAG` and SOPHIA
settings other than the defaults; quarkonic radiation and weak corrections (`LPARIN(5–11)`); F_L
(`FLONG`); the low-Q² options (`ILQMOD`); positrons, polarisation and nuclei. DJANGOH's radiative sample
was not compared with another O(α) calculation of the radiative corrections. Not tested for the
radiative samples of Pythia 8 and Herwig 7: Vincia's QED shower, Herwig's dipole shower, photon
emission from quarks separately, a recombination of photons with the electron, why Pythia does not
sample with the electron's distribution, and where its record loses four-momentum. Why `ICUT = 2` gives a NaN in
the radiative integration was not looked into.

## Usage

```bash
snakemake --cores 4 inclusive_dis                                    # CI selection, 100000 events
snakemake --cores 8 inclusive_dis --config INCLUSIVE_DIS_SETUPS=all
snakemake --cores 4 results/inclusive_dis/ep_10x100/report.md        # one setup
snakemake --cores 1 inclusive_dis_check                              # non-zero exit unless all checks pass
```

| option (`--config`) | default | meaning |
| --- | --- | --- |
| `INCLUSIVE_DIS_SETUPS` | `ci` | `ci`, `all`, or a comma-separated list of setups |
| `INCLUSIVE_DIS_N_EVENTS` | 100000 | events per sample |
| `INCLUSIVE_DIS_RADGEN` | `off` | `on` adds `pythia6_rad` (PYTHIA 6 with RADGEN; finding 10) |
| `INCLUSIVE_DIS_RADGEN_TIMEOUT` | 3600 | seconds after which RADGEN's generation is stopped |
| `INCLUSIVE_DIS_SEED` | `BENCHMARK_RNG_SEED` or 1 | random seed |
| `INCLUSIVE_DIS_REFERENCE_POINTS` | 1000 | grid points per dimension of the reference |

A full run of the CI selection takes about 22 minutes on 4 cores (34 minutes measured together with `inclusive_cc_dis`, which takes 12 to 13 alone); Sherpa's samples and the Rivet
passes take longest (a DJANGOH sample takes under a minute).

## Outputs

| file | content |
| --- | --- |
| `results/inclusive_dis/summary.md` | all setups and generators on one page |
| `results/inclusive_dis.json` | benchmark result (collect_tests format) |
| `results/inclusive_dis/<setup>/report.md` | numbers, ratios in groups of bins, checks |
| `results/inclusive_dis/<setup>/cross_sections.png` | cross section against Q², x, y with ratios to the reference |
| `results/inclusive_dis/<setup>/plots/` | every histogram of the analysis (rivet-mkhtml) |
| `results/inclusive_dis/<setup>/<generator>.yoda`, `reference_<α>.json` | the inputs of the comparison |

![ep_18x275](figures/ep_18x275_cross_sections.png)

## Not covered

- Pythia 6 (`pythiaeRHIC`) and PEPSI: they use their own or LHAPDF 5 style PDF interfaces and are
  not in the comparison yet.
- Higher orders, F_L, heavy-quark masses, target-mass corrections and QED radiation: the reference
  is the massless leading-order quark-parton model.
- Positrons and polarised beams. Charged current is in `benchmarks/inclusive_cc_dis`.
- `ep_5x41` is defined but was not run.
