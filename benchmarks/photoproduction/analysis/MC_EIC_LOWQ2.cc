// -*- C++ -*-
#include "Rivet/Analysis.hh"
#include "Rivet/Projections/ChargedFinalState.hh"
#include "Rivet/Projections/DISKinematics.hh"
#include "Rivet/Projections/DISLepton.hh"
#include "Rivet/Projections/FinalState.hh"

namespace Rivet {

  /// @brief Inclusive ep cross sections and hadron spectra from photoproduction to DIS
  ///
  /// Generator-level observables for comparing event generators at low Q2 in ep collisions:
  /// the cross section against Q2 and against y (from which sigma(gamma p) follows), split by
  /// the generator's subprocess class, and laboratory-frame particle spectra in the acceptance
  /// regions of a collider detector, separately for Q2 below and above Q2CUT.
  ///
  /// Kinematics come from the scattered lepton (DISKinematics). All histograms are cross
  /// sections in nb, so that the histograms of samples with disjoint Q2 ranges can be added.
  class MC_EIC_LOWQ2 : public Analysis {
  public:

    RIVET_DEFAULT_ANALYSIS_CTOR(MC_EIC_LOWQ2);

    /// Subprocess classes common to Pythia6 and Pythia8
    enum Class { RESOLVED = 0, ELASTIC, DIFFRACTIVE, DIRECT, DIS, OTHER, NCLASSES };

    /// Acceptance regions in laboratory pseudorapidity, with the hadron beam along +z
    static constexpr size_t NREGIONS = 3;

    void init() {
      // Fiducial range of the inclusive cross sections and of the particle spectra
      _ymin = getOption<double>("YMIN", 0.01);
      _ymax = getOption<double>("YMAX", 0.95);
      _wmin = getOption<double>("WMIN", 10.0) * GeV;
      // Boundary between the two Q2 classes of the particle spectra
      _q2cut = getOption<double>("Q2CUT", 1.0) * GeV2;
      // Upper Q2 of the quasi-real sample behind dsigma/dy, from which sigma(gamma p) is extracted
      _q2real = getOption<double>("Q2REAL", 0.01) * GeV2;

      declare(DISKinematics(), "Kinematics");
      declare(DISLepton(), "Lepton");
      declare(FinalState(), "FS");

      const vector<string> classes = {"resolved", "elastic", "diffractive", "direct", "dis", "other"};
      const vector<double> q2edges = linspace(40, -8.0, 2.0);  // log10(Q2/GeV2)
      const vector<double> yedges = linspace(30, -3.0, 0.0);   // log10(y)
      book(_h["q2"], "dsigma_dlog10q2", q2edges);
      book(_h["y_real"], "dsigma_dlog10y_real", yedges);
      book(_h["y_low"], "dsigma_dlog10y_lowq2", yedges);
      for (size_t i = 0; i < NCLASSES; ++i) {
        book(_h["q2_" + classes[i]], "dsigma_dlog10q2_" + classes[i], q2edges);
        book(_h["y_real_" + classes[i]], "dsigma_dlog10y_real_" + classes[i], yedges);
      }

      const vector<string> ranges = {"lowq2", "dis"};
      const vector<string> regions = {"backward", "barrel", "forward"};
      const vector<double> pedges = logspace(24, 0.1, 25.0);
      const vector<double> ptedges = logspace(20, 0.1, 10.0);
      for (const string& r : ranges) {
        book(_h["nch_" + r], "nch_" + r, 41, -0.5, 40.5);
        book(_h["eta_ch_" + r], "eta_charged_" + r, 40, -5.0, 5.0);
        book(_h["eta_et_" + r], "eta_et_" + r, 40, -5.0, 5.0);
        book(_h["pt_ch_" + r], "pt_charged_" + r, ptedges);
        book(_h["pt_pi_" + r], "pt_pion_" + r, ptedges);
        book(_h["pt_k_" + r], "pt_kaon_" + r, ptedges);
        book(_h["pt_p_" + r], "pt_proton_" + r, ptedges);
        for (const string& reg : regions) {
          book(_h["p_pim_" + reg + "_" + r], "p_piminus_" + reg + "_" + r, pedges);
          book(_h["p_gam_" + reg + "_" + r], "p_photon_" + reg + "_" + r, pedges);
          book(_h["p_ele_" + reg + "_" + r], "p_electron_" + reg + "_" + r, pedges);
        }
      }
      book(_c["all"], "events");
      book(_c["fiducial"], "events_fiducial");
    }

    void analyze(const Event& event) {
      _c["all"]->fill();
      const DISKinematics& kin = apply<DISKinematics>(event, "Kinematics");
      if (kin.failed()) vetoEvent;
      // The generator's own Q2 where the converter gives it: pythia6-eic writes momenta with six
      // decimals, too few for Q2 below about 1e-4 GeV2 from the four-vectors
      double q2 = kin.Q2();
      const auto generatorQ2 = event.genEvent()->attribute<RivetHepMC::DoubleAttribute>("generator_Q2");
      if (generatorQ2) q2 = generatorQ2->value() * GeV2;
      const double y = kin.y();
      const double w = sqrt(max(kin.W2(), 0.0));
      if (y < _ymin || y > _ymax || w < _wmin) vetoEvent;
      _c["fiducial"]->fill();

      static const vector<string> classes = {"resolved", "elastic", "diffractive", "direct", "dis", "other"};
      const string& cls = classes[processClass(event)];
      const double lq2 = log10(q2 / GeV2);
      const double ly = log10(y);
      _h["q2"]->fill(lq2);
      _h["q2_" + cls]->fill(lq2);
      if (q2 < _q2real) {
        _h["y_real"]->fill(ly);
        _h["y_real_" + cls]->fill(ly);
      }
      if (q2 < _q2cut) _h["y_low"]->fill(ly);

      // Laboratory frame with the hadron beam along +z
      const int orientation = kin.orientation();
      const Particle& lepton = apply<DISLepton>(event, "Lepton").out();
      const string range = (q2 < _q2cut) ? "lowq2" : "dis";
      static const vector<string> regions = {"backward", "barrel", "forward"};
      size_t nch = 0;
      for (const Particle& p : apply<FinalState>(event, "FS").particles()) {
        const double eta = orientation * p.eta();
        const int reg = (eta > -3.5 && eta < -1.7) ? 0 : (eta >= -1.7 && eta < 1.3) ? 1 : (eta >= 1.3 && eta < 3.5) ? 2 : -1;
        const bool scattered = p.genParticle() == lepton.genParticle();
        if (scattered) {
          if (reg >= 0) _h["p_ele_" + regions[reg] + "_" + range]->fill(p.p() / GeV);
          continue;
        }
        _h["eta_et_" + range]->fill(eta, p.Et() / GeV);
        if (p.pid() == PID::PHOTON && reg >= 0) _h["p_gam_" + regions[reg] + "_" + range]->fill(p.p() / GeV);
        if (p.pid() == PID::PIMINUS && reg >= 0) _h["p_pim_" + regions[reg] + "_" + range]->fill(p.p() / GeV);
        if (!p.isCharged() || p.pT() < 0.1 * GeV) continue;
        _h["eta_ch_" + range]->fill(eta);
        if (fabs(eta) > 3.5) continue;
        ++nch;
        _h["pt_ch_" + range]->fill(p.pT() / GeV);
        if (p.abspid() == PID::PIPLUS) _h["pt_pi_" + range]->fill(p.pT() / GeV);
        if (p.abspid() == PID::KPLUS) _h["pt_k_" + range]->fill(p.pT() / GeV);
        if (p.abspid() == PID::PROTON) _h["pt_p_" + range]->fill(p.pT() / GeV);
      }
      _h["nch_" + range]->fill(nch);
    }

    void finalize() {
      // Cross sections in nb per unit of the abscissa; nch is in nb per multiplicity
      scale(_h, crossSection() / nanobarn / sumOfWeights());
    }

  private:

    /// Subprocess class from the generator's process code (event attribute signal_process_id)
    size_t processClass(const Event& event) const {
      const auto attribute = event.genEvent()->attribute<RivetHepMC::IntAttribute>("signal_process_id");
      if (!attribute) return OTHER;
      const int code = attribute->value();
      // Pythia6 (ISUB): 91 elastic, 92-94 diffractive, 95 low-pT, 96 semihard, 11-68 QCD 2 -> 2 of a
      // resolved photon, 99 q gamma* -> q, 131-136 gamma* f -> f g and gamma* g -> f fbar,
      // 33 and 54 the same with a real photon, 80-84 heavy flavours
      if (code == 99) return DIS;
      if (code == 91) return ELASTIC;
      if (code >= 92 && code <= 94) return DIFFRACTIVE;
      if (code == 95 || code == 96) return RESOLVED;
      if ((code >= 131 && code <= 140) || code == 33 || code == 34 || code == 54 || code == 84) return DIRECT;
      if (code >= 11 && code <= 96) return RESOLVED;
      // Pythia8: 101 non-diffractive, 102 elastic, 103-106 diffractive, 111-124 hard QCD,
      // 211-212 f f' -> f f' with t-channel gamma*/Z0 or W, 271-284 photon-parton
      if (code == 101 || (code >= 111 && code <= 124)) return RESOLVED;
      if (code == 102) return ELASTIC;
      if (code >= 103 && code <= 106) return DIFFRACTIVE;
      if (code == 211 || code == 212) return DIS;
      if (code >= 271 && code <= 284) return DIRECT;
      return OTHER;
    }

    double _ymin = 0.01, _ymax = 0.95, _wmin = 10.0, _q2cut = 1.0, _q2real = 0.01;
    map<string, Histo1DPtr> _h;
    map<string, CounterPtr> _c;
  };

  RIVET_DECLARE_PLUGIN(MC_EIC_LOWQ2);

}
