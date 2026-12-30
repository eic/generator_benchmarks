// -*- C++ -*-
#include "Rivet/Analysis.hh"
#include "Rivet/Projections/FinalState.hh"

namespace Rivet {

  /// @brief Inclusive neutral-current DIS, e p -> e' X, at the EIC
  ///
  /// Q2, x, y and W come from the beams and the scattered lepton only (electron method): the
  /// final-state lepton of the beam's flavour without a hadron among its ancestors, the most energetic
  /// one if there are several. Cross sections are in nb. The fiducial range is set with the options
  /// Q2MIN, Q2MAX, YMIN, YMAX and W2MIN. x and Q2 are also compared with the parton momentum fraction and
  /// the scale the generator records for the hard process (GenPdfInfo). The binning is that of binning.json next to this file, which
  /// the reference calculation reads.
  class MC_EIC_DIS : public Analysis {
  public:

    RIVET_DEFAULT_ANALYSIS_CTOR(MC_EIC_DIS);

    void init() {
      declare(FinalState(), "FS");

      _q2min = getOption<double>("Q2MIN", 10.0);
      _q2max = getOption<double>("Q2MAX", 1000.0);
      _ymin = getOption<double>("YMIN", 0.01);
      _ymax = getOption<double>("YMAX", 0.95);
      _w2min = getOption<double>("W2MIN", 10.0);

      book(_c["all"], "events");                 // every event
      book(_c["lepton"], "lepton");              // with a scattered lepton
      book(_c["fiducial"], "sigma_fiducial");    // in the fiducial range: the fiducial cross section
      book(_c["unbalanced"], "unbalanced");      // fiducial events violating four-momentum conservation
      book(_c["charged"], "sum_charged");        // sum over fiducial events of the charged multiplicity
      // against the hard process the generator records (GenPdfInfo: parton momentum fraction and scale;
      // DJANGOH: event attributes)
      book(_c["recorded"], "recorded");          // fiducial events with that record
      book(_c["x_shifted"], "x_shifted");        // ... whose x differs from the recorded one by more than 2%
      book(_c["q2_shifted"], "q2_shifted");      // ... whose Q2 differs from the recorded scale^2 by more than 2%

      // binning.json
      book(_h["Q2"], "Q2", 32, 0.0, 4.0);        // log10(Q2 / GeV2)
      book(_h["x"], "x", 40, -5.0, 0.0);         // log10(x)
      book(_h["y"], "y", 20, 0.0, 1.0);
      book(_h["W"], "W", 35, 0.0, 140.0);
      book(_cells, "cells", 10, -5.0, 0.0, 8, 0.0, 4.0);   // log10(x), log10(Q2)
      // not in the reference: the final state
      book(_h["eta_e"], "eta_e", 30, -6.0, 6.0); // laboratory frame, hadron beam along +z
      book(_h["E_e"], "E_e", 30, 0.0, 60.0);
      book(_h["n_charged"], "n_charged", 30, -0.5, 59.5);
      book(_h["eta_charged"], "eta_charged", 40, -8.0, 8.0);
      // relative four-momentum imbalance |sum(in) - sum(out)| / sqrt(s), log10
      book(_h["imbalance"], "imbalance", 30, -12.0, 0.0);
      // x and Q2 of the scattered lepton over the recorded ones
      book(_h["x_ratio"], "x_ratio", 40, 0.0, 2.0);
      book(_h["q2_ratio"], "q2_ratio", 40, 0.0, 2.0);
    }

    void analyze(const Event& event) {
      _c["all"]->fill();
      const ParticlePair& bb = beams();
      const bool firstIsLepton = bb.first.isChargedLepton();
      const Particle& lbeam = firstIsLepton ? bb.first : bb.second;
      const Particle& hbeam = firstIsLepton ? bb.second : bb.first;
      if (!lbeam.isChargedLepton() || hbeam.isChargedLepton()) vetoEvent;
      const FourMomentum k = lbeam.momentum(), P = hbeam.momentum();
      const double sign = P.pz() > 0 ? 1.0 : -1.0;

      const Particles fs = apply<FinalState>(event, "FS").particles();
      const Particle *scat = nullptr, *any = nullptr;
      FourMomentum out;
      for (const Particle& p : fs) {
        out += p.momentum();
        if (p.pid() != lbeam.pid()) continue;
        if (!any || p.E() > any->E()) any = &p;
        if (!p.fromHadron() && (!scat || p.E() > scat->E())) scat = &p;
      }
      if (!scat) scat = any;
      if (!scat) vetoEvent;
      _c["lepton"]->fill();

      const FourMomentum q = k - scat->momentum();
      const double Q2 = -q.mass2();
      const double Pq = P * q;
      const double x = Q2 / (2.0 * Pq);
      const double y = Pq / (P * k);
      const double W2 = (P + q).mass2();
      if (Q2 < _q2min || Q2 > _q2max || y < _ymin || y > _ymax || W2 < _w2min) vetoEvent;
      _c["fiducial"]->fill();

      const FourMomentum d = k + P - out;
      const double imbalance = sqrt(sqr(d.E()) + sqr(d.px()) + sqr(d.py()) + sqr(d.pz())) / (k + P).mass();
      _h["imbalance"]->fill(log10(max(imbalance, 1.1e-12)));
      if (imbalance > 1e-4) _c["unbalanced"]->fill();

      // the hard process: GenPdfInfo, or the event attributes dtrueX and dtrueQ2 of DJANGOH (x and Q2 at
      // the boson vertex, which differ from the scattered lepton's when a photon is radiated)
      double xrec = -1.0, q2rec = -1.0;
      const auto record = event.genEvent()->pdf_info();
      if (record && record->scale > 0.0) {
        const int side = (abs(record->parton_id[0]) <= 6 || record->parton_id[0] == 21) ? 0 : 1;
        xrec = record->x[side];
        q2rec = sqr(record->scale);
      } else {
        const auto xa = event.genEvent()->attribute<HepMC3::DoubleAttribute>("dtrueX");
        const auto qa = event.genEvent()->attribute<HepMC3::DoubleAttribute>("dtrueQ2");
        if (xa && qa) {
          xrec = xa->value();
          q2rec = qa->value();
        }
      }
      if (xrec > 0.0 && q2rec > 0.0) {
        const double xr = x / xrec, qr = Q2 / q2rec;
        _c["recorded"]->fill();
        _h["x_ratio"]->fill(min(xr, 1.999));
        _h["q2_ratio"]->fill(min(qr, 1.999));
        if (fabs(xr - 1.0) > 0.02) _c["x_shifted"]->fill();
        if (fabs(qr - 1.0) > 0.02) _c["q2_shifted"]->fill();
      }

      _h["Q2"]->fill(log10(Q2));
      _h["x"]->fill(log10(x));
      _h["y"]->fill(y);
      _h["W"]->fill(sqrt(W2));
      _cells->fill(log10(x), log10(Q2));
      _h["eta_e"]->fill(sign * scat->eta());
      _h["E_e"]->fill(scat->E());
      int charged = 0;
      for (const Particle& p : fs) {
        if (&p == scat || !p.isCharged()) continue;
        ++charged;
        _h["eta_charged"]->fill(sign * p.eta());
      }
      _h["n_charged"]->fill(charged);
      _c["charged"]->fill(charged);
    }

    void finalize() {
      // nb per bin for the kinematic histograms (the reference is compared bin by bin)
      const double norm = crossSection() / nanobarn / sumOfWeights();
      for (const string name : {"all", "lepton", "fiducial", "unbalanced", "charged", "recorded", "x_shifted", "q2_shifted"}) scale(_c[name], norm);
      for (auto& item : _h) scale(item.second, norm);
      scale(_cells, norm);
    }

  private:
    double _q2min, _q2max, _ymin, _ymax, _w2min;
    map<string, CounterPtr> _c;
    map<string, Histo1DPtr> _h;
    Histo2DPtr _cells;
  };

  RIVET_DECLARE_PLUGIN(MC_EIC_DIS);
}
