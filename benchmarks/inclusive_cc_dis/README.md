# Inclusive charged-current DIS benchmark: Pythia 8, Herwig 7, Sherpa and DJANGOH vs a leading-order reference

Compares inclusive charged-current DIS, e⁻ p → ν X by W exchange, of
[Pythia 8](https://pythia.org), [Herwig 7](https://herwig.hepforge.org),
[Sherpa](https://sherpa-team.gitlab.io) and DJANGOH (HERACLES with LEPTO and JETSET, Born level) at
leading order with a reference calculation: the
quark-parton-model cross section integrated with the same LHAPDF set and each generator's own
electroweak parameters. It is built on the neutral-current benchmark
([`inclusive_dis`](../inclusive_dis/README.md)), whose PDF sets, Pythia 8 driver, tolerances and
report format it uses.

At leading order, with massless quarks, for an electron beam of longitudinal polarisation P,

    d²σ/dx dQ² = (1 − P) · G²/(2π) · (M_W²/(M_W² + Q²))² · [ U + (1 − y)² D̄ ],

    U = Σ_{i=u,c} (|V_id|² + |V_is|² + |V_ib|²) q_i,    D̄ = Σ_{j=d,s,b} (|V_uj|² + |V_cj|²) q̄_j,

which is the PDG form 4πα²/(x y Q²) · η_W · [Y₊ F₂ + Y₋ xF₃] with F₂ = 2x(U + D̄), xF₃ = 2x(U − D̄).
G is the Fermi constant, or πα/(√2 sin²θ_W M_W²) in a generator that normalises with α and sin²θ_W.
There is no scattered electron: Q², x, y come from the neutrino (generator level only) or from the
hadronic final state (Jacquet–Blondel).

```
setups.yml ─┬─ Pythia 8  (ff2ff(t:W)) ──┐                          ┌─ sample_info.py ─ parameters ─┐
            ├─ Sherpa    (Amegic, LO) ──┼─ events ─ Rivet MC_EIC_CCDIS ─┐                          │
            ├─ Herwig 7  (MEDISCC, LO) ─┤                               ├─ cc_compare.py ─ report.md, tests.json
            └─ DJANGOH   (CC, Born) ────┘                               │
               cc_reference.py (per generator's parameters, and G_F) ───┘       └─ cc_summary.py ─ summary.md
```

## Samples

| sample | process | normalisation | CKM | settings that differ from the generator's defaults |
| --- | --- | --- | --- | --- |
| `pythia8` | `WeakBosonExchange:ff2ff(t:W)`, shower as in Pythia's DIS examples | α(M_Z)/sin²θ_W | full | those of the neutral-current benchmark, but `alphaEMorder = -1` (finding 1) |
| `sherpa` | `11 93 -> 12 93`, Amegic, default scale | G_F (`EW_SCHEME: Gmu`) | diagonal | no QED radiation, no multiple interactions |
| `herwig` | `MEDISCC`, angular-ordered shower | G_F (`GMuScheme`) | full | no PDF for the electron beam (finding 2), no upper Q² limit |
| `djangoh` | HERACLES charged current, non-radiative channel only (`INT-OPT-CC`, `SAM-OPT-CC` `1 0 0 0`; all neutral-current channels 0), LEPTO and JETSET for the hadronic final state | G_μ (`GSW-PARAM` `2 0 0 0 0 0 0 0 0 0 0`: G_μ fixed, no QED or weak corrections, no running α) | none in the cross section (finding 7) | electron beam polarisation 0 (`EL-BEAM` `E 0.0 -1`); `STRUCTFUNC` `0 2 <LHAPDF id>`; `FLONG` 0 |
| `herwig_rad` | `herwig` with Herwig's default PDF for the electron beam (`LeptonLeptonPDF`): collinear photons before the hard process; **not checked** | G_F | full | as `herwig`, `e-:PDF` left at its default (findings 2, 9) |
| `djangoh_rad` | `djangoh` with leptonic QED radiation (`INT-OPT-CC` `1 20 0 0`, `SAM-OPT-CC` `1 1 0 0`); **not checked** | G_μ | none in the cross section | `GSW-PARAM` `2 1 3 1 0 0 2 0 0 0 0` (DJANGOH's defaults: one-loop corrections, leptonic QED, photon self energy); M_W = 80.3729 GeV (finding 9) |

The two `_rad` samples are for information: they go through the same analysis, are compared with the
Born reference of `herwig` and `djangoh`, are drawn with open markers and add no check. There is no
such sample of Pythia 8 (finding 9).

All use one LHAPDF set for the proton (`pdf` of the setup) and start at 0.5 times the lower Q² edge of
the fiducial range. DJANGOH has no cut it imposes by itself beyond its card: `KINEM-CUTS` with ICUT = 3
is given 0.5 times the lower edges of Q² and y and W > √(0.5 W²_min) of the neutrino (Q² > 50 GeV²,
y > 0.005, W > 2.24 GeV), x from 10⁻⁵ to 1. Its random numbers start from a built-in seed (`RNDM-SEEDS`
`0 0`; a run repeats exactly, `INCLUSIVE_CC_DIS_SEED` has no effect on it). It writes HepMC3 itself
(code word `HEPMC3`, as in the neutral-current benchmark) and only events that got a hadronic final
state; x and Q² at the W vertex and the struck quark come from the event attributes `dtrueX`,
`dtrueQ2`, `dstruckparton` in place of `GenPdfInfo`. DJANGOH prints M_W = 80.4569 GeV (from G_μ and
M_Z = 91.1876 GeV; on-shell sin²θ_W = 0.2215) and not G_μ itself: `sample_info.py` gives the
reference G_μ = 1.1663788·10⁻⁵ GeV⁻² with that M_W, which is 1.0003 and 1.0006 of the G_F reference. `scripts/sample_info.py` reads each generator's cross section, rejected events and
electroweak parameters (coupling, M_W, CKM) from its own output; `scripts/cc_reference.py` integrates
the formula above with these parameters (five flavours, F_L = 0, scale Q², midpoint rule in
(ln Q², ln y), binned as `rivet/binning.json`), and once with the Fermi constant, the PDG W mass and
a diagonal CKM matrix ("G_F reference").

## Checks

Per setup and generator, in the fiducial range (Q², y, W² of `setups.yml`), kinematics from the
scattered neutrino (Rivet analysis `MC_EIC_CCDIS`):

| test | quantity | passes when |
| --- | --- | --- |
| `<generator>_cross_section` | fiducial cross section / its reference | within 3 % of 1 |
| `<generator>_shape` | the same in 5 groups of bins of each of log Q², log x, y: largest deviation | within 5 % of 1 |
| `<generator>_neutrino_x` | part of the events whose neutrino x is more than 2 % from the parton momentum fraction recorded for the hard process (`GenPdfInfo`; DJANGOH: event attributes) | at most 5 % |
| `<generator>_neutrino_q2` | part of the events whose neutrino Q² is more than 2 % from the recorded scale squared | at most 1 % |
| `<generator>_flavour` | parts of the cross section by incoming quark at the W vertex, and the part where the quark changes generation: largest difference from the reference | at most 0.01 |
| `<generator>_rejected` | part of the hard-process events the generator did not write | at most 1 % |
| `<generator>_momentum` | part of the cross section in events violating four-momentum conservation (10⁻⁴ √s) | at most 10⁻³ |
| `reference_convergence` | change of the reference when its grid is halved | at most 10⁻³ |

A check passes when its range is reached within two standard errors. Tolerances shared with the
neutral-current benchmark are imported from its `compare.py`. Reported without a check: the cross
section from the recorded hard process, and the Jacquet–Blondel quantities (particles but neutrinos
within |η| < 4; y = Σ(E − p_z)/2E_e, Q² = p_T²/(1 − y), x = Q²/(s y)).

## Findings

Container `eic_xl:nightly` (Pythia 8.316, Sherpa 3.0.5, Herwig 7.3.0, DJANGOH 4.6.22, Rivet 4.1.5),
NNPDF31_nnlo_as_0118_mc, 100000 events per sample, Q² > 100 GeV², 0.01 < y < 0.9:

| setup | generator | σ fiducial [pb] | its reference [pb] | ratio | ratio to G_F reference | largest deviation in bins | x shifted | Q² shifted | rejected | σ(JB) / σ(ν) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `ep_10x100` | Pythia 8 | 4.847 ± 0.018 | 4.859 | 0.998 ± 0.004 | 0.991 | −1.7 % | 0.7 % | 0.4 % | 0 | 0.997 |
| | Sherpa | 4.709 ± 0.017 | 4.892 | 0.963 ± 0.004 | 0.963 | −7.0 % (x < 0.13) | 0 | 0 | 4.9 % | 0.999 |
| | Herwig 7 | 4.849 ± 0.018 | 4.892 | 0.991 ± 0.004 | 0.991 | −2.0 % | 0.4 % | 0.3 % | 0.8 % | 0.996 |
| | DJANGOH | 4.913 ± 0.018 | 4.893 | 1.004 ± 0.004 | 1.004 | +1.8 % | 0 | 0 | 0.003 % | 0.996 |
| | Herwig 7 with QED radiation (not checked) | 4.696 ± 0.017 | 4.892 | 0.960 ± 0.004 | 0.960 | −10.6 % (x > 0.4) | 11.3 % | 11.5 % | 0.8 % | 0.993 |
| | DJANGOH with QED radiation (not checked) | 4.878 ± 0.018 | 4.893 | 0.997 ± 0.004 | 0.997 | −6.2 % (y < 0.3) | 13.6 % | 20.1 % | 0.03 % | 0.994 |
| `ep_18x275` | Pythia 8 | 22.81 ± 0.08 | 22.80 | 1.001 ± 0.003 | 0.994 | +1.4 % | 1.0 % | 0.4 % | 0 | 0.997 |
| | Sherpa | 16.85 ± 0.06 | 22.95 | 0.734 ± 0.003 | 0.734 | −51.8 % (x > 0.32) | 0 | 0 | 28.1 % | 0.999 |
| | Herwig 7 | 22.87 ± 0.08 | 22.95 | 0.996 ± 0.003 | 0.996 | −2.2 % | 0.5 % | 0.3 % | 0.5 % | 0.991 |
| | DJANGOH | 23.04 ± 0.08 | 22.97 | 1.003 ± 0.003 | 1.004 | +1.8 % | 0 | 0 | 0 | 0.998 |
| | Herwig 7 with QED radiation (not checked) | 22.27 ± 0.08 | 22.95 | 0.970 ± 0.003 | 0.970 | −10.7 % (x > 0.32) | 14.1 % | 12.3 % | 0.5 % | 0.995 |
| | DJANGOH with QED radiation (not checked) | 22.86 ± 0.08 | 22.97 | 0.995 ± 0.003 | 0.996 | −8.6 % (x > 0.32) | 17.5 % | 22.4 % | 0 | 0.999 |

G_F reference: 4.892 pb (10×100), 22.95 pb (18×275). 46 of 58 checks pass (36 of 44 without DJANGOH,
whose addition changes no number of the other generators; the samples with QED radiation add no
check and change no number either). The 12 failures: Sherpa's `cross_section`,
`shape`, `flavour`, `rejected` in both setups (item 3), DJANGOH's `flavour` and `momentum` in both
setups (items 7, 8). The benchmark result is **fail** until these are resolved.

Numbers marked † are from separate runs of 5000 to 20000 events at 18×275 GeV with Q² > 90 GeV²,
not from the benchmark's samples.

1. **Pythia 8 normalises the W exchange with α/sin²θ_W, not with G_F**, so `SigmaProcess:alphaEMorder`
   sets the cross section:
   - `= 0`, α(0), the neutral-current benchmark's choice: 0.861 ± 0.006† of the G_F reference;
   - `= 1`, running, Pythia's default: 0.957 ± 0.007†;
   - `= -1`, α(M_Z), used here: 0.993 of the G_F reference by its parameters
     (α = 1/127.92, sin²θ_W = 0.2312, M_W = 80.385 GeV), and Pythia reproduces that to 0.2 ± 0.4 %
     and 0.1 ± 0.3 %, within 2 % in every group of bins.

   Its CKM matrix is not diagonal: the quark changes generation in 5.2 % and 5.1 % of the events
   (reference 5.2 %). The cross section is unchanged by this to 10⁻⁴ (unitarity; no top).
2. **Herwig 7: the electron beam radiates before the hard process unless its PDF is removed.**
   `snippets/EPCollider.in` leaves `e-:PDF` at `LeptonLeptonPDF`. With it, at 18×275 GeV†: the
   generated cross section is 0.970 ± 0.003 of the G_F reference, flat in Q², x, y of the recorded hard
   process; the neutrino's x (Q²) is not the hard process's in 14 % (12 %) of the events; the cross
   section against the neutrino's y runs from 0.86 to 1.08 of the reference. With
   `set /Herwig/Particles/e-:PDF /Herwig/Partons/NoPDF` (used here; `INCLUSIVE_CC_DIS_HERWIG_LEPTON_PDF=default`
   restores the default) Herwig agrees with the G_F reference to 0.9 ± 0.4 % and 0.4 ± 0.3 %, within
   2.2 % in bins, and the shifts drop to 0.5 % and 0.3 %. Further:
   - `ChargedCurrentCut:MaxQ2` is 100 GeV² by default, as for the neutral current; the benchmark lifts it.
   - In its default `GMuScheme` the coupling is G_F: setting `EW/Sin2ThetaW` or `EW/AlphaEMMZ` does not
     change the cross section†.
   - CKM not diagonal: 4.9 % and 5.0 % of the events change generation (reference 5.0 %).
3. **Sherpa 3.0.5 rejects 28 % of the hard-process events at 18×275 GeV and 4.9 % at 10×100 GeV.** The
   log reports them as "amplitude failures" after `ShiftMassesDIS: Mass shift could not be
   completed. Momentum conservation fails by …`, and Sherpa lowers the cross section of the events
   accordingly (18×275: matrix element 26.87 pb for Q² > 50 GeV², events 19.37 pb). What is left is
   biased:
   - no event has a charm quark at the W vertex (c → s and s̄ → c̄ are 7.1 % and 3.4 % of the reference);
   - the ratio to the reference at 18×275 GeV falls from 0.85 at x ≈ 0.1 to 0.48 at x > 0.32.

   Tried at 18×275 GeV†, rejected fraction: default 28 %; `MASSLESS_PS: [4, 5]` 21 % (charm events
   then survive in part); `SHOWER: {KIN_SCHEME: 0}` 27 %; `SHOWER_GENERATOR: Dire` 27 %; Comix instead
   of Amegic 27 % (Comix does terminate for this process); the same √s with symmetric beams 17 %
   (10 % with `MASSLESS_PS`); e⁺ p → ν̄ X 34 %; the neutral current in the same Q² range 0.1 %.
   Before the rejection Sherpa's matrix element is right: integrated for Q² > 90 GeV² it is
   25.299 ± 0.016 pb† against 25.091 pb from the reference (+0.8 %), and 25.100 ± 0.016 pb† (+0.04 %)
   with `SCALES: VAR{-Abs2(p[0]-p[2])}`, i.e. Q². With that explicit scale the run then produced no
   event within 10 minutes†, so the benchmark keeps the default scale.
4. **The neutrino is where the hard process puts it**: in at most 1.0 % of the events (Pythia 8) its
   x is more than 2 % from the recorded one, Q² in at most 0.4 %. The shift of the scattered
   electron that the neutral-current benchmark saw in Herwig is the effect of item 2; that benchmark now
   removes the electron's PDF as well.
5. **Jacquet–Blondel** from particles within |η| < 4: the fiducial cross section is 0.991 to 0.999 of
   the neutrino's, 97.5 to 99.2 % of the events are in both fiducial ranges, ⟨y_JB/y⟩ is 0.995 to
   0.998 and ⟨Q²_JB/Q²⟩ 0.989 to 0.997. The generators agree on this to 1 %; mean charged
   multiplicities at 18×275 GeV are 13.9 (Pythia 8), 14.5 (Herwig 7), 12.7 (Sherpa, biased sample).
6. **Four-momentum** is conserved in every event of Pythia 8, Herwig 7 and Sherpa.
7. **DJANGOH at Born level agrees with the reference**: 1.004 ± 0.004 and 1.003 ± 0.003 in the fiducial
   range, within 1.8 % in every group of bins, and the neutrino's x and Q² are those recorded for the W
   vertex in every event; 3 of 100000 events (10×100) and none (18×275) are not written. HERACLES'
   own integral in the generation cuts is 6.445 pb and 26.709 pb, 1.0040 and 1.0044 of the reference
   with G_μ and DJANGOH's M_W integrated in the same cuts (the neutral current agrees to 0.1 % and
   0.02 % in the same comparison). With α(0) and its on-shell sin²θ_W, G = πα/(√2 sin²θ_W M_W²), the
   reference would be 0.940 of that, which DJANGOH excludes: its Born term is normalised with G_μ.
   **Its `flavour` check fails**: the quark changes generation in 5.1 % and 6.0 % of the cross
   section (reference without mixing: 0). In LEPTO's quark-parton-model events u → s is
   5.0 ± 0.2 %† of u → d, s: LEPTO gives the outgoing quark with quark mixing, which HERACLES'
   cross section does not have (no difference in the cross section, by unitarity). The struck quark
   is LEPTO's, after its first-order matrix elements: at 18×275 GeV u is 0.856 of the cross section
   against 0.880 in the reference, the sea quarks correspondingly more. The outgoing quark is read
   from an incomplete record (the W has no end vertex; the nearest quark of the right charge below
   the proton's vertex is taken), which is unambiguous only in the quark-parton-model events.
8. **DJANGOH's event record does not conserve four-momentum** to 10⁻⁴ √s in 6.3 % (10×100) and 1.6 %
   (18×275) of the fiducial cross section, as in the neutral-current benchmark (its finding 7). In a
   sample of 20000 events at 18×275 GeV†, 120 are off by more than 0.1 GeV and 7 by more than 1 GeV,
   ΔE and Δp_z of opposite sign. Jacquet–Blondel is not visibly affected (σ(JB)/σ(ν) 0.996, 0.998;
   ⟨y_JB/y⟩ 0.996, 0.995). Mean charged multiplicity at 18×275 GeV: 15.5.
9. **With QED radiation** (information, not a check; Q², x, y from the neutrino, whatever was
   radiated; reference: the Born one of the same generator):
   - **DJANGOH** (leptonic O(α), with the virtual and soft part): the fiducial cross section is
     0.997 ± 0.004 and 0.995 ± 0.003 of the Born reference (Born sample: 1.004, 1.003), i.e.
     −0.7 % and −0.8 % with errors of 0.5 %; in bins down to −6.2 % (y < 0.3, 10×100) and −8.6 %
     (x > 0.32, 18×275). The neutrino's x (Q²) is more than 2 % from that at the W vertex in 14–18 %
     (20–22 %) of the cross section. The radiative channel is 29 % and 34 % of the generated cross
     section (1.87 of 6.44 pb, 9.15 of 26.63 pb). The cross section from x and Q² at the W vertex
     is 1.000 and 1.001 of the Born reference. Four-momentum is not conserved to 10⁻⁴ √s in 23 %
     (10×100) and 3.0 % (18×275) of the fiducial cross section, against 6.3 % and 1.6 % at Born level.
   - **Herwig 7** (collinear photons from its default electron PDF): 0.960 ± 0.004 and
     0.970 ± 0.003, −10.6 % and −10.7 % at the highest x; x (Q²) shifted in 11–14 % (11–12 %). This
     is the setting of finding 2, kept as a sample; against its Born sample the integral changes by −3.1 % and
     −2.6 %, DJANGOH's by −0.7 % and −0.8 %; both corrections are negative at the highest x.
   - **Pythia 8: no sample.** There is no charged lepton in the final state to radiate, and with the
     electron's parton distribution (`PDF:lepton = on`, space-like QED shower on) Pythia does not
     sample the cross section: 34 ± 15 pb† in 20000 events at 18×275 GeV against 26.35 ± 0.05 pb of
     the Born sample, as for the neutral current (finding 9 there).
   - Jacquet–Blondel: ⟨y_JB/y⟩ falls to 0.977 and 0.968 (DJANGOH) and 0.968 and 0.955 (Herwig 7)
     from 0.995 to 0.998 without radiation, the neutrino's y being larger than the hadrons' when a
     photon was radiated; σ(JB)/σ(ν) stays at 0.993 to 0.999.

Not tested for DJANGOH: weak corrections and quarkonic radiation in the charged current (the
radiative sample has DJANGOH's default corrections and leptonic radiation only; it was not compared
with another O(α) calculation), where its radiative record loses four-momentum, a polarised electron
beam, e⁺, other PDF sets, a different seed, LEPTO's and JETSET's settings (all defaults), and which
quark-mixing values LEPTO uses.

Not established:

- the 0.4 % between HERACLES' charged-current integral and the reference in the same cuts (G_μ is not
  printed; the value given to the reference is the current one).
- where DJANGOH's record loses four-momentum.

- what in `ShiftMassesDIS` fails. The failures do not follow one kinematic boundary and occur for
  massless quarks too; the rescaling of the outgoing quark at the end of the shift comes out different
  from 1 in the failing events.
- which scale Sherpa's default is: it is not Q² (+0.8 % in the integral), though the scale recorded in
  the events equals Q².
- why Sherpa does not generate events with an explicit scale.

## Usage

```bash
snakemake --cores 4 inclusive_cc_dis                                    # both setups, 100000 events
snakemake --cores 4 results/inclusive_cc_dis/ep_18x275/report.md        # one setup
snakemake --cores 1 inclusive_cc_dis_check                              # non-zero exit unless all checks pass
```

| option (`--config`) | default | meaning |
| --- | --- | --- |
| `INCLUSIVE_CC_DIS_SETUPS` | `ci` | `ci`, `all`, or a comma-separated list of setups |
| `INCLUSIVE_CC_DIS_N_EVENTS` | 100000 | events per sample |
| `INCLUSIVE_CC_DIS_SEED` | `BENCHMARK_RNG_SEED` or 1 | random seed (not DJANGOH's) |
| `INCLUSIVE_CC_DIS_REFERENCE_POINTS` | 1000 | grid points per dimension of the reference |
| `INCLUSIVE_CC_DIS_PYTHIA8_ALPHAEM` | -1 | `SigmaProcess:alphaEMorder`: -1 α(M_Z), 0 α(0), 1 running (finding 1) |
| `INCLUSIVE_CC_DIS_HERWIG_LEPTON_PDF` | `none` | `default` keeps Herwig's PDF for the electron beam (finding 2) |

A full run takes about 15 minutes on 4 cores (33 minutes measured together with `inclusive_dis`). The top-level `Snakefile` has to include the neutral-current
benchmark's Snakefile before this one.

## Outputs

| file | content |
| --- | --- |
| `results/inclusive_cc_dis/summary.md` | all setups and generators on one page |
| `results/inclusive_cc_dis.json` | benchmark result (collect_tests format) |
| `results/inclusive_cc_dis/<setup>/report.md` | parameters, numbers, flavours, Jacquet–Blondel, ratios in groups of bins, checks |
| `results/inclusive_cc_dis/<setup>/cross_sections.png` | cross section against Q², x, y with ratios to the reference (neutrino and JB) |
| `results/inclusive_cc_dis/<setup>/plots/` | every histogram of the analysis (rivet-mkhtml) |
| `results/inclusive_cc_dis/<setup>/<generator>.yoda`, `<generator>.json`, `reference_<generator>.json`, `reference_common.json` | the inputs of the comparison |

![ep_18x275](figures/ep_18x275_cross_sections.png)

![ep_10x100](figures/ep_10x100_cross_sections.png)

## Not covered

- Polarised beams: the reference has the factor (1 − P); no generator was run with a polarised
  electron beam.
- Positrons: e⁺ p → ν̄ X was run once in Sherpa (finding 3) and is not in the reference.
- Higher orders, F_L, heavy-quark masses (charm threshold in s̄ → c̄), target-mass corrections and
  electroweak or QED radiative corrections: the reference is the massless leading-order
  quark-parton model.
- DJANGOH, which has the charged current with radiative corrections, is not in the container yet
  (eic/containers#675).
- HERA data: Rivet has one charged-current analysis, `ZEUS_2008_I780108` (multi-jet cross sections),
  at HERA energies; it was not run.
- A detector: the Jacquet–Blondel numbers are for ideal particles within |η| < 4, without thresholds
  or resolution.
- Other beam energies than 10×100 and 18×275 GeV: at 5×41 GeV, s is 820 GeV² and little is left
  above Q² = 100 GeV².
