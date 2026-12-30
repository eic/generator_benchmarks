# Charm in DIS benchmark: Pythia 8, Herwig 7, Sherpa and Pythia 6 vs leading-order references

Compares open-charm production in neutral-current DIS, e⁻ p → e⁻ c c̄ X, between the generators of
the [inclusive benchmark](../inclusive_dis/README.md), Sherpa with a massive matrix element and
Pythia 6, and with two leading-order calculations.

Charm reaches the final state through different mechanisms, and the samples do not contain the same
ones. The benchmark states which mechanism each configuration has, checks each sample against the
calculation of *its* mechanism, and records the ratio to the other as a result:

- **charm from the proton** (`zm`): the photon strikes a charm quark of a variable-flavour PDF set,
  e c → e c, massless, no threshold. F₂ᶜ = e_c² x (c + c̄) at leading order.
- **boson-gluon fusion** (`bgf`): γ* g → c c̄ with a massive charm quark and no charm in the proton
  (fixed-flavour-number scheme, n_f = 3), order α_s:

      d²σ/dx dQ² = 2πα²/(x Q⁴) · [ Y₊ F₂ᶜ − y² F_Lᶜ ],
      F_kᶜ(x, Q²) = e_c² α_s(μ²)/(2π) ∫_{ax}^{1} dξ/ξ · z · ξ g(ξ, μ²) · C_k(z, m_c²/Q²),   z = x/ξ,  a = 1 + 4 m_c²/Q²

The two are not to be added: at this order the charm distribution of a variable-flavour set is the
collinear part of boson-gluon fusion.

```
inclusive_dis ─┬─ Pythia 8  (ff2ff(t:gmZ)) ────────┐
 (its samples) ├─ Sherpa    (e j → e j) ───────────┤
               └─ Herwig 7  (MEDISNC) ─────────────┤
charm_dis ─────┬─ Sherpa    (e g → e c c̄, massive) ┼─ Rivet MC_EIC_CHARM_DIS ─┐
               ├─ Pythia 6  (pythiaeRHIC) ─────────┘   (+ H1_1996_I421105)    ├─ compare.py ─ report.md, tests.json
               └─ charm_reference.py (bgf, zm; α(0) and running α) ───────────┘      └─ summary.py ─ summary.md
```

## Samples

| sample | configuration | charm mechanism it contains | PDF set | scale |
| --- | --- | --- | --- | --- |
| `pythia8` | sample of the inclusive benchmark: `WeakBosonExchange:ff2ff(t:gmZ)`, shower | charm from the proton; the partner antiquark comes from the initial-state shower (c → g backwards). No γ* g → c c̄ matrix element; g → c c̄ in the final-state shower | `pdf` (5 flavours) | Q² |
| `sherpa` | sample of the inclusive benchmark: `11 93 -> 11 93`, Amegic | the same (93 contains massless c and b) | `pdf` | default (METS) |
| `herwig` | sample of the inclusive benchmark: `MEDISNC`, angular-ordered shower | the same | `pdf` | Q² |
| `sherpa_bgf` | `11 21 -> 11 4 -4`, Amegic, `PARTICLE_DATA: 4: {Massive: true, Mass: m_c}`, shower | boson-gluon fusion with a massive charm quark, nothing else | `pdf_ffns` (3 flavours) | default (METS); integrated also at μ² = Q² + 4 m_c² |
| `pythia6` | `pythiaeRHIC` with the steering file of the ePIC campaign (`MSEL = 2`, `MSTP(14) = 30`) | both: e q → e q with charm from the proton, γ* g → q q̄ and γ* q → q g with massive quarks, and resolved-photon processes | `pdf` through LHAPDF (the campaign file has CTEQ5L) | Pythia 6 defaults |

The inclusive samples are not copies: the rules and cards of `benchmarks/inclusive_dis` generate
them, and this benchmark runs a second Rivet analysis on the same events. All samples start at 0.9
times the lower Q² edge of the fiducial range; α is α(0) in Pythia 8 and Sherpa and runs in Herwig
and Pythia 6. `setups.yml` names the inclusive setup (beams, fiducial range, `pdf`) and adds
`pdf_ffns` and m_c.

**One download.** The container has the sets of the inclusive benchmark, but not the three-flavour
set (NNPDF31_nnlo_pch_as_0118_nf_3). `scripts/ffns_pdfset.sh` (rule `charm_dis_pdfsets`) links it
from the container if it is there and otherwise fetches member 0 and the `.info` file from
lhapdfsets.web.cern.ch; nothing else in this benchmark or in the inclusive one is downloaded. With
the set in the container the download is not reached.

Configurations that could not be run are listed under [Not covered](#not-covered).

## Charm tag

Particle level, Rivet analysis `MC_EIC_CHARM_DIS`, in the fiducial range of the inclusive benchmark
(Q², y, W² from the scattered electron, defined as in `MC_EIC_DIS`):

- an event is tagged if it has at least one **open-charm hadron**: a hadron with net charm that has
  no such hadron among its children, i.e. the last of each decay chain (D⁰, D⁺, D_s⁺, Λ_c⁺, Ξ_c,
  Ω_c and antiparticles; excited states count through the state they decay to);
- charmonium is not open charm, and charm hadrons from bottom hadrons do not tag; both are counted
  separately.

A parton-level definition (a c c̄ pair in the matrix element) differs in that the threshold is
2 m_c instead of the lightest pair of charm hadrons, in g → c c̄ from the shower (counted here: 0.3
to 0.6 % of the tagged events of the inclusive samples), and in charmonium and bottom decays
(excluded here). The generator-level origin is taken from the parton each generator records for
the hard process (`GenPdfInfo`; for Pythia 6 the event attribute `tgtparton` that eic-smear
writes).

## References

`scripts/charm_reference.py`, integrated like the inclusive reference (midpoint rule in
(ln Q², ln y), Gauss-Legendre for the convolution, repeated with half the points) and binned as
`../inclusive_dis/rivet/binning.json`:

| | boson-gluon fusion (`bgf`) | charm from the proton (`zm`) |
| --- | --- | --- |
| formula | above; C₂, C_L of Witten and of Glück, Hoffmann, Reya (in the script) | quark-parton model of `dis_reference.py`, charm term only |
| charm mass | m_c = 1.51 GeV (that of both PDF sets), pole mass, threshold W² − M² > 4 m_c² | none |
| scale | μ² = Q² + 4 m_c² for the gluon and α_s | Q² |
| PDF set, α_s | `pdf_ffns` = NNPDF31_nnlo_pch_as_0118_nf_3: n_f = 3, α_s(M_Z) = 0.1056 from the set | `pdf` = NNPDF31_nnlo_as_0118_mc: n_f = 5, α_s(M_Z) = 0.118 |
| exchange | photon | photon and Z (+0.01 %) |

- C₂ and C_L agree with APFEL++ (`Cm21gNC`, `CmL1gNC`) to 10⁻¹⁴ in their dependence on z and
  m_c²/Q² (`charm_reference.py --check-apfel`); the normalisation follows from the massless limit
  and is confirmed by Sherpa's matrix element (finding 2).
- The default set of the inclusive benchmark is a variable-flavour set: above the charm threshold
  its gluon and α_s are those of 4 and 5 flavours, and it has a charm distribution that a n_f = 3
  calculation must not use as well. The reference therefore takes a three-flavour set of the same
  family. With the gluon and α_s of the variable-flavour set instead it changes by +0.7 to +1.5 %
  (`bgf_zm_set` in the output): the larger α_s and the smaller gluon compensate.
- The PDF sets are NNLO sets in a leading-order formula; this is the same choice as in the
  inclusive benchmark and the same in generator and reference.

## Checks

Per setup and sample:

| test | quantity | passes when | samples |
| --- | --- | --- | --- |
| `<sample>_cross_section` | charm cross section / reference of its mechanism | within 3 % of 1 | `pythia8`, `sherpa`, `herwig` (against `zm`) |
| `<sample>_shape` | the same in 5 groups of bins of each of log Q², log x, y: largest deviation | within 5 % of 1 | the same |
| `<sample>_parton_level` | cross section integrated at the reference's scale (Q² above the generation limit, no other cut) / `bgf` in the same range | within 3 % of 1 | `sherpa_bgf` |
| `<sample>_charm_kept` | part of the events with a recorded incoming charm quark that have neither open charm nor charmonium | at most 10⁻³ | all with incoming charm |
| `<sample>_charm_number` | part of the tagged events without bottom whose numbers of charm hadrons and antihadrons differ | at most 10⁻³ | all |
| `<sample>_hadron_kinds` | part of the open-charm hadrons that are not D⁰, D⁺, D_s, Λ_c, Ξ_c, Ω_c (the six fractions then sum to one) | at most 10⁻³ | all |
| `<sample>_momentum` | part of the tagged cross section in events violating four-momentum conservation (10⁻⁴ √s) | at most 10⁻³ | all |
| `reference_convergence` | largest change of a reference when its grids are halved | at most 10⁻³ | |

A check passes when its range is reached within two standard errors. Not checked, because no
agreement can be expected: any sample against the reference of the other mechanism, the showered
`sherpa_bgf` events (default scale) and `pythia6` (several mechanisms, its own scales) against
either reference, and the measurements.

## Findings

Container `eic_xl:nightly` (Pythia 8.316, Sherpa 3.0.5, Herwig 7.3.0, pythiaeRHIC, Rivet 4.1.5),
100000 events per inclusive sample and for Pythia 6, 20000 for `sherpa_bgf`, one run (a second
full run reproduced the Pythia 8 and Sherpa numbers exactly; Pythia 6 is unseeded and moved by up
to 2 %). Ratios are to
the references with the sample's α; **bold**: the reference of the sample's mechanism.

| setup | sample | σ charm [nb] | part of all events | / charm from the proton | / boson-gluon fusion |
| --- | --- | --- | --- | --- | --- |
| `ep_10x100` | reference `bgf` | 1.289 | 3.1 % | 0.353 | 1 |
| | reference `zm` | 3.651 | 8.9 % | 1 | 2.83 |
| | Pythia 8 | 3.29 ± 0.04 | 8.1 % | **0.902 ± 0.011** | 2.56 ± 0.03 |
| | Sherpa | 3.18 ± 0.04 | 7.7 % | **0.871 ± 0.011** | 2.47 ± 0.03 |
| | Herwig 7 | 3.73 ± 0.04 | 8.5 % | **0.964 ± 0.011** | 2.73 ± 0.03 |
| | Sherpa, massive BGF | 1.38 ± 0.01 | 100 % | 0.378 ± 0.003 | 1.069 ± 0.008 (default scale) |
| | Pythia 6 | 4.22 ± 0.05 | 9.9 % | 1.092 ± 0.012 | 3.09 ± 0.03 |
| `ep_18x275` | reference `bgf` | 4.282 | 6.7 % | 0.440 | 1 |
| | reference `zm` | 9.722 | 15.1 % | 1 | 2.27 |
| | Pythia 8 | 9.34 ± 0.09 | 14.6 % | **0.961 ± 0.009** | 2.18 ± 0.02 |
| | Sherpa | 7.78 ± 0.08 | 12.1 % | **0.801 ± 0.008** | 1.82 ± 0.02 |
| | Herwig 7 | 10.30 ± 0.10 | 14.9 % | **1.000 ± 0.010** | 2.27 ± 0.02 |
| | Sherpa, massive BGF | 4.40 ± 0.03 | 100 % | 0.452 ± 0.003 | 1.027 ± 0.008 (default scale) |
| | Pythia 6 | 11.33 ± 0.10 | 16.6 % | 1.100 ± 0.010 | 2.50 ± 0.02 |
| `ep_27.6x820` | reference `bgf` | 8.223 | 10.1 % | 0.495 | 1 |
| | reference `zm` | 16.62 | 20.5 % | 1 | 2.02 |
| | Pythia 8 | 16.37 ± 0.15 | 20.3 % | **0.985 ± 0.009** | 1.99 ± 0.02 |
| | Sherpa | 12.97 ± 0.13 | 16.1 % | **0.780 ± 0.008** | 1.58 ± 0.02 |
| | Herwig 7 | 17.92 ± 0.16 | 20.4 % | **1.018 ± 0.009** | 2.06 ± 0.02 |
| | Sherpa, massive BGF | 7.99 ± 0.07 | 100 % | 0.480 ± 0.004 | 0.971 ± 0.008 (default scale) |
| | Pythia 6 | 19.89 ± 0.17 | 22.2 % | 1.129 ± 0.010 | 2.28 ± 0.02 |

Sherpa's massive matrix element integrated at the reference's scale, over `bgf` in the same range
(Q² > 9 GeV²): **0.9982 ± 0.0016** (10×100), **0.9984 ± 0.0017** (18×275), **1.0013 ± 0.0019**
(27.6×820).

47 of 54 checks pass in the CI selection (`ep_10x100` 22 of 27, `ep_18x275` 25 of 27), 25 of 27 for
`ep_27.6x820`; the benchmark result is **fail** by design until the items below are resolved.

| failing check | `ep_10x100` | `ep_18x275` | `ep_27.6x820` |
| --- | --- | --- | --- |
| `pythia8_cross_section` | 0.902 ± 0.011 | passes (0.961 ± 0.009) | passes |
| `pythia8_shape` | −14.7 ± 2.1 % (y < 0.15) | passes (−7 %) | passes |
| `sherpa_cross_section` | 0.871 ± 0.011 | 0.801 ± 0.008 | 0.780 ± 0.008 |
| `sherpa_shape` | −76.7 ± 1.2 % (x < 0.0076) | −91.0 ± 0.6 % (x < 0.0024) | −90.2 ± 0.6 % (x < 0.00076) |
| `herwig_shape` | −21.4 ± 2.6 % (x > 0.056) | passes (+4 %) | passes (+3 %) |

1. **The two mechanisms differ by a factor 2.0 to 2.8**, and the three inclusive generators have only
   one of them. Charm from the proton gives 8.9 % (10×100) and 15.1 % (18×275) of the inclusive
   leading-order cross section in the fiducial range, leading-order boson-gluon fusion 3.1 % and
   6.7 %. In `pythia8`, `sherpa` and `herwig` 99.4 to 99.7 % of the tagged events have a charm quark
   recorded as the proton's parton; the rest is g → c c̄ in the shower. None has a gluon-initiated
   matrix element. Comparing one of them with `sherpa_bgf` compares mechanisms, not generators.
2. **Sherpa's massive matrix element reproduces the boson-gluon-fusion reference to 0.2 %** at the
   reference's scale (three setups, numbers above). This is an independent confirmation of the
   reference's normalisation. **Its events cannot be generated at that scale:** with
   `SCALES: VAR{...}` Sherpa 3.0.5 integrates and then does not get past the first event (tried
   unweighted, weighted, and with the scale given three times; without the shower it stops on
   `Hadron_Remnant::FillBlob` errors). The events therefore have Sherpa's default scale, which
   changes the integrated cross section by +6.8 % (10×100), +2.7 % (18×275) and −1.3 % (27.6×820);
   their fiducial charm cross section is 1.069, 1.027 and 0.971 of the reference, and up to 20 %
   above it at the highest x (x > 0.04 at 10×100).
3. **Sherpa (inclusive) loses charm events at low x and replaces them.** Its charm cross section is
   0.87, 0.80 and 0.78 of the reference and 77 to 91 % low in the lowest-x group of bins. Sherpa's
   log counts 1.8 %, 3.6 % and 5.3 % of the events as momentum failures in the shower
   (`Jet_Evolution:CSS`) that it replaces with new events without changing the cross section; the
   missing charm is 1.1 %, 3.0 % and 4.5 % of all events, and the events without charm are
   1.016 ± 0.004, 1.040 ± 0.004 and 1.049 ± 0.005 of their reference, the same at all y. This
   accounts for finding 3 of the inclusive benchmark (deficit at high y): the events without charm
   have no deficit there (1.031 ± 0.009 for y > 0.4 at 18×275). That the discarded events are the
   charm-initiated ones is inferred from these numbers, not seen event by event.
4. **Pythia 8 has 10 % less charm than its PDF at 10×100 GeV** (0.902 ± 0.011, lowest at low y),
   4 % less at 18×275 GeV and 1.5 % at 27.6×820 GeV, while its events without charm are 1.000 ± 0.004
   of their reference. For events with an incoming charm quark the electron's x is on average 0.88
   to 0.89 of the recorded momentum fraction (all flavours in the inclusive benchmark: median
   0.992). A charm distribution evaluated at a momentum fraction above x, as a massive outgoing
   quark requires, would lower the cross section in this way; this is a hypothesis, it was not
   tested by changing the charm mass.
5. **Herwig 7**: total charm cross section within 4 % of its reference in all setups (0.964, 1.000,
   1.018) and within 5 % in all groups of bins except the highest x at 10×100 GeV (x > 0.056:
   −21.4 ± 2.6 %; cause not established). Its events without charm are 1.011, 1.018 and 1.020
   (± 0.004 to 0.005) of their reference. These numbers are with the inclusive benchmark's card
   without a parton distribution on the electron (its finding 4); with the earlier card (one run)
   the deviations were −31 % in that group, +10 % at 0.2 < y < 0.4 at 27.6×820 GeV, and the
   events without charm went from 0.877 at y < 0.05 to 1.124 at y > 0.4 at 10×100 GeV.
6. **Pythia 6 (ePIC campaign settings) is mostly charm from the proton too:** 82 to 83 % of its
   tagged events have an incoming charm quark, 14 to 15 % a gluon (γ* g → c c̄), 2 to 3.5 % a light
   quark. Its charm cross section is 1.09 to 1.13 of `zm` and 2.3 to 3.1 of `bgf`. The partner of
   the struck charm quark stays with the proton remnant (D⁰ at z near 0 and η near 6, a tail of
   charm-hadron pairs to masses above 60 GeV), where the other generators produce it in the
   initial-state shower.
7. **Kinds of charm hadrons** (last hadron of each chain, parts of all, 18×275 GeV; the other
   setups agree within 0.03 except Λ_c in Pythia 8, Sherpa and Herwig, which varies between 0.05
   and 0.10):

   | sample | D⁰ | D⁺ | D_s⁺ | Λ_c⁺ | Ξ_c, Ω_c | D*⁺ per hadron |
   | --- | --- | --- | --- | --- | --- | --- |
   | Pythia 8 | 0.553 | 0.284 | 0.093 | 0.060 | 0.011 | 0.191 |
   | Sherpa | 0.578 | 0.167 | 0.146 | 0.082 | 0.026 | 0.269 |
   | Herwig 7 | 0.583 | 0.260 | 0.067 | 0.082 | 0.007 | 0.224 |
   | Sherpa, massive BGF | 0.590 | 0.168 | 0.152 | 0.074 | 0.016 | 0.282 |
   | Pythia 6 | 0.524 | 0.147 | 0.075 | 0.245 | 0.008 | 0.221 |

   Statistical errors are 0.002 to 0.005. For orientation, the measured fragmentation fractions of
   a charm quark are about 0.61, 0.24, 0.08, 0.06 and, for D*⁺, 0.23 (Lisovyi, Verbytskyi, Zenaiev,
   Eur. Phys. J. C76 (2016) 397; rounded, quoted and not checked here). The table is not the same
   quantity: it includes the hadron of the partner quark, which in the charm-from-the-proton
   samples forms next to the proton remnant. Pythia 6 has a quarter of its charm in Λ_c, and Sherpa
   as much D_s as D⁺. Every hadron is of one of the six kinds, so the fractions sum to one.
8. **Conservation**: every tagged event of every sample without bottom has as many charm hadrons as
   antihadrons; every event with an incoming charm quark has charm hadrons (or charmonium); four
   momentum is conserved (Pythia 6 through eic-smear's text precision: up to 2.4·10⁻⁴ of the tagged
   cross section above 10⁻⁴ √s).
9. **H1 data** (`ep_27.6x820`, Rivet's `H1_1996_I421105`: D*± and D⁰ at 10 < Q² < 100 GeV²,
   0.01 < y < 0.7, as shipped with Rivet). Integral of the measured p_T spectrum, sample / data,
   and χ² per bin of the normalised x_D distribution (the D momentum fraction in the γ* p frame):

   | | data [nb] | Pythia 8 | Sherpa | Herwig 7 | Sherpa, massive BGF | Pythia 6 |
   | --- | --- | --- | --- | --- | --- | --- |
   | D*±, dσ/dp_T integrated | 7.3 ± 1.5 | 0.65 | 0.57 | 0.67 | 0.46 | 0.87 |
   | D⁰, dσ/dp_T integrated | 11.4 ± 1.9 | 0.65 | 0.39 | 0.55 | 0.33 | 0.71 |
   | D*±, x_D shape: χ²/bin (5 bins) | | 31 | 8.3 | 15 | 2.4 | 73 |
   | D⁰, x_D shape: χ²/bin (4 bins) | | 21 | 1.8 | 8.6 | 0.4 | 54 |

   Every sample is below the data in normalisation, leading-order boson-gluon fusion by a factor
   2 to 3. The x_D shape is described by the massive boson-gluon-fusion sample only; the samples
   with charm from the proton put the D mesons at too large x_D. The data errors are summed in
   quadrature without correlations, and the Pythia 6 numbers are those of one unseeded run.

## Usage

```bash
snakemake --cores 4 charm_dis                                        # CI selection
snakemake --cores 4 charm_dis --config CHARM_DIS_SETUPS=ep_27.6x820  # with the H1 data
snakemake --cores 4 results/charm_dis/ep_10x100/report.md            # one setup
snakemake --cores 1 charm_dis_check                                  # non-zero exit unless all checks pass
```

| option (`--config`) | default | meaning |
| --- | --- | --- |
| `CHARM_DIS_SETUPS` | `ci` | `ci`, `all`, or a comma-separated list of setups |
| `CHARM_DIS_N_EVENTS` | 20000 | events of `sherpa_bgf` |
| `INCLUSIVE_DIS_N_EVENTS` | 100000 | events of the inclusive samples and of `pythia6` |
| `CHARM_DIS_SEED` | `BENCHMARK_RNG_SEED` or 1 | random seed of `sherpa_bgf` (the inclusive samples have `INCLUSIVE_DIS_SEED`; `pythia6` cannot be seeded) |
| `CHARM_DIS_REFERENCE_POINTS` | 400 | grid points per dimension of the references |

The three setups above took 22 minutes on 4 cores from a clean tree. The inclusive samples are
generated here if the inclusive benchmark has not left them (they are temporary files of its rules),
so in CI this job repeats them.

## Outputs

| file | content |
| --- | --- |
| `results/charm_dis/summary.md` | all setups and samples on one page |
| `results/charm_dis.json` | benchmark result (collect_tests format) |
| `results/charm_dis/<setup>/report.md` | cross sections, ratios in groups of bins, origin of the charm, charm hadrons, measurements, checks |
| `results/charm_dis/<setup>/cross_sections.png` | charm cross section against Q², x, y with both references |
| `results/charm_dis/<setup>/hadrons.png` | D⁰ p_T, η, z, p_T against the photon, and the charm-hadron pair |
| `results/charm_dis/<setup>/plots/` | every histogram of the analyses (rivet-mkhtml), with data where there is any |
| `results/charm_dis/<setup>/<sample>.yoda`, `reference_<α>.json` | the inputs of the comparison |

![ep_18x275](figures/ep_18x275_cross_sections.png)

![ep_18x275 hadrons](figures/ep_18x275_hadrons.png)

## Not covered

Not run, with the reason:

- **Herwig 7 with a massive matrix element.** Matchbox accepts `e- g -> e- c cbar` with
  `c:HardProcessMass`, but needs external amplitudes; with MadGraph the build stops
  (`mg2herwig`: MadGraph 2.9.20 fails at `import model loop_sm`, `NameError: mdl_lhv`). OpenLoops
  and GoSam were not tried.
- **MadGraph** on its own: `import model sm-c_mass` fails in the container
  (`mdl_lamWS is not defined`), so no `e- g > e- c c~` sample.
- **Pythia 8 with γ* g → c c̄.** No configuration was run; its inclusive DIS process has no
  gluon-initiated matrix element.
- **Sherpa events at the reference's scale** (finding 2), and Sherpa's merged multi-jet DIS set-up.
  With Comix instead of Amegic the same integration gave 1482 ± 2 pb where Amegic gives
  1506 ± 2.5 pb (10×100 GeV, one run each, variable-flavour set); not followed up.
- **Pythia 6 with the campaign's own PDF** (CTEQ5L): one test of 20000 events at 10×100 GeV gave
  47.0 nb for Q² > 9 GeV² where the NNPDF set gives 51.1 nb; not in the workflow.
- The other H1 analyses of Rivet with charm in DIS (`H1_1999_I481112`, `H1_2007_I736052`): positron
  beams and Q² from 2 GeV², where these cards were not run.
- `ep_5x41` is defined but was not run.

Not in the benchmark:

- Higher orders: the references are leading order. APFEL++ has the massive coefficient functions to
  order α_s²; only the leading-order ones were compared. No FONLL or other general-mass
  variable-flavour calculation, which is what the data correspond to.
- F₂ᶜ or the reduced charm cross section in bins of (x, Q²): the analysis fills the cells, the
  comparison uses the projections on Q², x and y.
- Decay channels, acceptance and reconstruction of the D mesons; bottom; charged current; nuclei.

Not established:

- which events Sherpa discards (finding 3), and why its shower fails for them;
- the cause of Pythia 8's charm deficit (finding 4);
- reproducibility of the Pythia 6 sample: `pythiaeRHIC` seeds itself from the system.
