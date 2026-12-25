# Exclusive photon benchmark: EpIC vs MILOU

Compares e p → e′ p′ γ (DVCS and Bethe-Heitler) in
[EpIC](https://pawelsznajder.github.io/epic/) (1.1.8, as in the container; PARTONS) and in
[MILOU](https://gitlab.com/eic/mceg/milou) (GPD-based amplitude tables, used for the EIC Yellow
Report), with one [Rivet](https://rivet.hepforge.org) analysis for both.

For every setup six samples are generated, without radiative corrections,

| sample | how |
| --- | --- |
| `epic_bh`, `epic_dvcs`, `epic_all` | `epic` of the container; scenario of the ePIC production ([eic/EpIC_generator_MC_samples](https://github.com/eic/EpIC_generator_MC_samples): `DVCSProcessBMJ12`, GK coefficient functions from `tables_GK.root` at LO), `subprocess_type` BH, DVCS, ALL, lepton helicity 0, `DVCSRCNull`, all φ |
| `milou_bh`, `milou_dvcs`, `milou_all` | `milou`; `dvcs.steer.eic` of its repository (GPD-based amplitudes at NLO, exp(b t) with b = 5 GeV⁻²), `IPRO` 1, 2, 4, `IRAD 0`, no laboratory cuts |

and every sample goes through the Rivet analysis `MC_EIC_DVCS` (`rivet/`), normalised to the cross
section its generator integrated. All histogramming and the fiducial selection happen in Rivet;
`compare.py` reads only the YODA files.

```
setups.yml ─┬─ epic (container) ─ HepMC3 ─────────────────────────┐
            └─ milou ─ ASCII ─ milou2hepmc.py ─ HepMC3 ───────────┼─ rivet MC_EIC_DVCS ─ *.yoda ─┬─ compare.py ─ report.md, tests.json
                                                                  │                              └─ rivet-mkhtml ─ plots/
               rivet/MC_EIC_DVCS.cc ─ rivet-build ────────────────┘                                 summary.py ─ summary.md
```

## Rivet analysis

`MC_EIC_DVCS` uses the final state only: the scattered lepton, the proton, and the photon that is
hardest in the proton rest frame (further photons are allowed and enter the momentum balance).

- Q², y, x_B, W from the leptons; t = (q − q′)² from the lepton and photon side, which avoids the
  cancellation of the two proton momenta (MILOU's event record is single precision).
- φ: angle between the lepton plane and the (q, q′) plane about q in the proton rest frame (Trento
  convention with the real photon as the produced particle; φ = π − φ of Belitsky-Müller-Kirchner).
- Fiducial range from the options `Q2MIN`, `Q2MAX`, `YMIN`, `YMAX`, `XMIN`, `XMAX`, `TMIN`, `TMAX`
  (|t|) and `PHICUT`; the Snakefile passes the setup's ranges.
- Histograms in nb: dσ/dQ², dσ/dx_B, dσ/dy, dσ/dW, dσ/d|t| (also in three ranges of x_B), dσ/dφ
  (also in three ranges of |t|), and laboratory quantities (η of lepton and photon, photon energy,
  proton p_T and polar angle). Counters: fiducial cross section, and the part of it with
  |Σp_in − Σp_out| > 10⁻⁴ √s.

It runs on any HepMC3 file of the process:

```
rivet-build RivetMC_EIC_DVCS.so MC_EIC_DVCS.cc
RIVET_ANALYSIS_PATH=$PWD rivet -a MC_EIC_DVCS:YMAX=0.6:TMAX=0.3 -x <cross section in pb> events.hepmc
```

## Fiducial range

Ranges of a setup must satisfy |t|_max < Q²_min (1 − y_max); the Snakefile refuses others. On the
surface |t| = Q² (1 − y) (at small x_B) the real photon is collinear with the scattered lepton at
φ = 0. Both generators use the lepton propagators of Belitsky-Müller-Kirchner with a massless
lepton, P₁ ∝ J + 2K cos φ_BMK with J − 2K → (√(1−y) − √(|t|/Q²))², so 1/P₁ is not integrable over φ
and t there. With the range of the ePIC production (y < 0.9, |t| < 1 GeV², Q² > 1 GeV², 10×100 GeV)
and all φ:

| | Bethe-Heitler cross section |
| --- | --- |
| EpIC, all φ, FOAM with 2000 cells | 5.97 ± 1.40 nb |
| EpIC, 0.03 < φ < 2π − 0.03 (as the production) | 2.311 ± 0.007 nb |
| MILOU (integrates φ itself, no φ cut possible; BH + DVCS) | 2.8 ± 0.13 nb after 3 iterations, with `too high accuracy required` from its φ integral |

So a cross section integrated over φ in that range is not defined in either generator, and MILOU
cannot be given the φ cut that makes EpIC's finite. Within the benchmark's ranges both converge to
a few 10⁻³.

## Checks

Per setup, in the fiducial range (test names `exclusive_dvcs_<setup>_<test>`):

| test | quantity | passes when |
| --- | --- | --- |
| `bh_cross_section` | σ_BH(EpIC) / σ_BH(MILOU) | within 3 % of 1 |
| `bh_shape` | the same ratio in 5 bins of each of Q², x_B, y, \|t\| | every bin within 10 % of 1 |
| `bh_phi` | the same ratio in the 24 bins of φ | every bin within 10 % of 1 |
| `dvcs_cross_section` | σ_DVCS(EpIC) / σ_DVCS(MILOU) | 0.5–2 |
| `sum_cross_section` | σ(EpIC) / σ(MILOU), sum of the processes | 0.5–2 |
| `dvcs_t_slope` | b(EpIC) / b(MILOU), dσ_DVCS/d\|t\| ∝ exp(−b \|t\|) | 0.8–1.25 |
| `epic_process_sum`, `milou_process_sum` | (σ_sum − σ_BH − σ_DVCS) / σ_sum | within 5 % of 0 |
| `epic_momentum`, `milou_momentum` | part of the fiducial cross section violating four-momentum conservation, largest of the three samples | ≤ 10⁻³ |
| `epic_fiducial`, `milou_fiducial` | part of the generated cross section the analysis finds in the range it was generated in, smallest of the three samples | ≥ 0.99 |

Ranges are met within 2 standard errors (statistical, plus the error of each generator's integral
for integrated cross sections). Bethe-Heitler depends on QED and the proton form factors only, so
the generators must agree on it; the DVCS ranges are wide because the GPD models differ. The
interference integrated over φ is suppressed for an unpolarised target, which is what
`*_process_sum` relies on.

## Findings

Results with 50000 events per sample, seed 1, EpIC 1.1.8, MILOU commit 278a9f9 (`eic_xl:nightly`,
December 2026).

| | `ep_10x100` (Q² > 1 GeV², \|t\| < 0.3 GeV²) | | | `ep_10x100_highQ2` (Q² > 3 GeV², \|t\| < 0.8 GeV²) | | |
| --- | --- | --- | --- | --- | --- | --- |
| | EpIC | MILOU | ratio | EpIC | MILOU | ratio |
| Bethe-Heitler [nb] | 0.3962 ± 0.0019 | 0.3956 ± 0.0019 | 1.001 ± 0.007 | 0.1261 ± 0.0006 | 0.1261 ± 0.0006 | 1.000 ± 0.007 |
| DVCS [nb] | 0.4006 ± 0.0018 | 0.1947 ± 0.0009 | 2.06 ± 0.01 | 0.0541 ± 0.0002 | 0.0433 ± 0.0002 | 1.25 ± 0.01 |
| sum of the processes [nb] | 0.797 ± 0.004 | 0.472 ± 0.002 | 1.69 ± 0.01 | 0.1806 ± 0.0008 | 0.1356 ± 0.0006 | 1.33 ± 0.01 |
| (sum − BH − DVCS) / sum | 0.000 ± 0.006 | −0.251 ± 0.006 | | 0.002 ± 0.006 | −0.250 ± 0.007 | |
| DVCS t slope b [GeV⁻²] | 6.66 ± 0.06 | 4.98 ± 0.06 | 1.34 ± 0.02 | 5.83 ± 0.03 | 4.97 ± 0.03 | 1.17 ± 0.01 |
| BH dσ/dφ, largest over smallest bin | 4.66 | 1.07 | | 2.63 | 1.07 | |
| checks passed | | | 8 of 12 | | | 10 of 12 |

1. **Bethe-Heitler agrees.** Integrated to (0.1 ± 0.7) % and (0.0 ± 0.7) %, and in every bin of Q², x_B, y and |t|
   within statistics. This also validates the 64-bit build of MILOU (below), which its README
   declares broken.
2. **MILOU's φ is uniform.** It integrates the cross section over φ (`NSET 2`; φ is not among the
   three integration variables x, Q², t in this version) and gives each event a random azimuth.
   EpIC's Bethe-Heitler dσ/dφ varies by a factor of 4.7 between φ = 0 and π; MILOU's is flat
   (`bh_phi` fails). MILOU events carry no φ dependence: no beam-charge or beam-spin asymmetries,
   and wrong correlations between the photon and the scattered lepton.
3. **MILOU's sum of the processes is not BH + DVCS + interference.** `fdvcs.f` weights `IPRO 4`
   with (BH + DVCS) (1 + 0.2 e_l cos φ′), where φ′ (`calcphirb`, printed as `phibelgen`) is 0 in every
   event. For electrons that is 0.8 (BH + DVCS): measured 0.799 (`milou_process_sum` fails at −25 %).
   A physical sum is obtained from `IPRO 1` and `IPRO 2` samples, not from `IPRO 4`.
4. **DVCS differs by a factor of 2.06 for Q² > 1 GeV²** (EpIC above) and 1.25 for Q² > 3 GeV²; the
   ratio is largest at small Q², small y and x_B ≈ 10⁻². Different GPD models and orders (GK at LO from EpIC's tables against
   MILOU's NLO amplitude tables).
5. **t slope**: MILOU's is the b = 5 GeV⁻² of its card at every x_B; EpIC's (GK) is 6.7 GeV⁻² for Q² > 1 GeV²
   (falling from 7.2 at x_B < 10⁻³ to 6.3 at x_B > 10⁻²) and 5.8 GeV⁻² for Q² > 3 GeV² (`dvcs_t_slope`
   fails in the first setup only).
6. **Event records**: every event of both generators conserves four-momentum to 10⁻⁴ √s (EpIC to
   10⁻¹¹, MILOU to 10⁻⁷, single precision) and lies in the range it was generated in.

![cross sections](figures/ep_10x100_cross_sections.png)

![phi](figures/ep_10x100_phi.png)

## MILOU build

MILOU is not in `eic_xl`. The benchmark uses `milou` from the PATH if there is one (with its tables
in `../share/milou`) and builds it otherwise (`milou/build.sh`, rule `exclusive_dvcs_milou_build`):

| needs | from |
| --- | --- |
| packlib (HBOOK, FFREAD), mathlib, kernlib | nanocernlib, in the container |
| JETSET 7.4 (`libjetset74` of CERNLIB) | `pepsi/jetseten.F` of [eic/pepsi](https://github.com/eic/pepsi), without its `BLOCK DATA LUDATA` (MILOU has its own) |
| `RLU` | `milou/rlu.f` (CERNLIB's `RNDM`) |

MILOU's sources are compiled unchanged, as a 64-bit program, with the flags of its Makefile plus
`-std=legacy -fallow-argument-mismatch`. Its README says 64-bit output contains NaNs: the only ones
are two unused fields (the φ resolution in the event header, and the initial-state photon in the
HBOOK ntuple, which makes HBOOK print one error per event; the rule drops those lines from the log).

## Running

```
snakemake --cores 4 exclusive_dvcs                                    # CI selection
snakemake --cores 8 exclusive_dvcs --config EXCLUSIVE_DVCS_SETUPS=all
snakemake --cores 4 results/exclusive_dvcs/ep_10x100/report.md        # one setup
snakemake --cores 1 exclusive_dvcs_check                              # non-zero exit unless pass
```

| `--config` | default | |
| --- | --- | --- |
| `EXCLUSIVE_DVCS_SETUPS` | `ci` | `ci`, `all`, or names of `setups.yml`, comma-separated |
| `EXCLUSIVE_DVCS_N_EVENTS` | 50000 | events per sample |
| `EXCLUSIVE_DVCS_SEED` | `BENCHMARK_RNG_SEED` | seed of both generators |
| `EXCLUSIVE_DVCS_MILOU_NCALL` | 50000 | BASES sample points per iteration (5 + 5 iterations) |
| `EXCLUSIVE_DVCS_EPIC_CELLS`, `EXCLUSIVE_DVCS_EPIC_SAMPLES` | 2000, 400 | FOAM cells and samples per cell |
| `EXCLUSIVE_DVCS_MILOU_COMMIT`, `EXCLUSIVE_DVCS_PEPSI_COMMIT` | pinned | sources of the MILOU build |

One setup takes 10 to 13 minutes on 4 cores, nearly all of it MILOU's integration (an EpIC sample
takes under a minute).

Outputs in `results/exclusive_dvcs/`: `summary.md`, `versions.txt`, and per setup `report.md`,
`tests.json`, `comparison.json`, `cross_sections.png`, `phi.png`, the six `*.yoda` files with each
sample's `*.json` (generator cross section, event counts), and `plots/` (rivet-mkhtml, every
histogram). `results/exclusive_dvcs.json` is the benchmark result.

## Not covered

- Radiative corrections (EpIC `DVCSRCCollinear*`, MILOU `IRAD 1`), which the ePIC production uses.
- Polarisation and charge asymmetries: MILOU's events have no φ dependence (finding 2).
- Data: there is no Rivet analysis of the H1 and ZEUS DVCS measurements to anchor either model.
- Nuclear targets and proton dissociation (MILOU `IELAS 0`).
