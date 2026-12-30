// -*- C++ -*-
#include "Rivet/Analysis.hh"
#include "Rivet/Projections/FinalState.hh"
#include "Rivet/Projections/Beam.hh"

namespace Rivet {

  /// @brief Inclusive charged-current DIS, e p -> nu X, at the EIC
  ///
  /// Two sets of Q2, x, y:
  ///  * "true": from the beams and the scattered neutrino, the final-state neutrino of the beam lepton's
  ///    family without a hadron among its ancestors (the most energetic one if there are several);
  ///  * "JB" (Jacquet-Blondel): from the final-state particles a detector could see, all but neutrinos
  ///    within |eta| < ETAMAX,  y = sum(E - pz) / (E - pz of the lepton beam),  Q2 = pT^2 / (1 - y),
  ///    x = Q2 / (s y), with z along the hadron beam and pT the transverse momentum of their sum.
  /// The fiducial range (options Q2MIN, Q2MAX, YMIN, YMAX, W2MIN) is applied to each set separately.
  /// Cross sections are in pb. x and Q2 of the neutrino are also compared with the parton momentum
  /// fraction and the scale the generator records for the hard process (GenPdfInfo), and the recorded
  /// incoming parton is counted by flavour. The binning is that of binning.json next to this file,
  /// which the reference calculation reads.
  class MC_EIC_CCDIS : public Analysis {
  public:

    RIVET_DEFAULT_ANALYSIS_CTOR(MC_EIC_CCDIS);

    void init() {
      declare(FinalState(), "FS");

      _q2min = getOption<double>("Q2MIN", 100.0);
      _q2max = getOption<double>("Q2MAX", 1e5);
      _ymin = getOption<double>("YMIN", 0.01);
      _ymax = getOption<double>("YMAX", 0.9);
      _w2min = getOption<double>("W2MIN", 10.0);
      _etamax = getOption<double>("ETAMAX", 4.0);

      book(_c["all"], "events");                 // every event
      book(_c["neutrino"], "neutrino");          // with a scattered neutrino
      book(_c["fiducial"], "sigma_fiducial");    // true kinematics in the fiducial range: the fiducial cross section
      book(_c["fiducial_jb"], "sigma_fiducial_jb");  // JB kinematics in the fiducial range
      book(_c["fiducial_both"], "sigma_fiducial_both");  // both
      book(_c["fiducial_rec"], "sigma_fiducial_rec");    // recorded hard process in the fiducial range
      book(_c["unbalanced"], "unbalanced");      // fiducial events violating four-momentum conservation
      book(_c["charged"], "sum_charged");        // sum over fiducial events of the charged multiplicity
      book(_c["y_ratio"], "sum_y_ratio");        // sum over fiducial events of y(JB) / y
      book(_c["q2_ratio"], "sum_q2_ratio");      // ... of Q2(JB) / Q2
      // against the hard process the generator records (GenPdfInfo: parton momentum fraction, scale, flavour;
      // DJANGOH: event attributes)
      book(_c["recorded"], "recorded");          // fiducial events with that record
      book(_c["x_shifted"], "x_shifted");        // ... whose x differs from the recorded one by more than 2%
      book(_c["q2_shifted"], "q2_shifted");      // ... whose Q2 differs from the recorded scale^2 by more than 2%

      // binning.json
      book(_h["Q2"], "Q2", 25, 2.0, 4.5);        // log10(Q2 / GeV2)
      book(_h["x"], "x", 30, -3.0, 0.0);         // log10(x)
      book(_h["y"], "y", 20, 0.0, 1.0);
      book(_h["Q2_jb"], "Q2_jb", 25, 2.0, 4.5);
      book(_h["x_jb"], "x_jb", 30, -3.0, 0.0);
      book(_h["y_jb"], "y_jb", 20, 0.0, 1.0);
      book(_h["Q2_rec"], "Q2_rec", 25, 2.0, 4.5);     // from the recorded hard process: scale^2,
      book(_h["x_rec"], "x_rec", 30, -3.0, 0.0);      // parton momentum fraction,
      book(_h["y_rec"], "y_rec", 20, 0.0, 1.0);       // y = scale^2 / (x (s - M^2))
      book(_h["flavour"], "flavour", 13, -6.5, 6.5);   // recorded incoming parton: PDG id, gluon at 0
      // the quark line at the W vertex, found from the neutrino's production vertex
      book(_h["quark_in"], "quark_in", 13, -6.5, 6.5);
      book(_h["quark_out"], "quark_out", 13, -6.5, 6.5);
      book(_c["quark_line"], "quark_line");      // fiducial events where it is found
      book(_c["off_diagonal"], "off_diagonal");  // ... and changes generation (u-s, u-b, c-d, c-b)
      // not in the reference: the final state, laboratory frame, hadron beam along +z
      book(_h["eta_nu"], "eta_nu", 30, -6.0, 6.0);
      book(_h["pt_nu"], "pt_nu", 30, 0.0, 90.0);
      book(_h["n_charged"], "n_charged", 30, -0.5, 59.5);
      book(_h["eta_charged"], "eta_charged", 40, -8.0, 8.0);
      // relative four-momentum imbalance |sum(in) - sum(out)| / sqrt(s), log10
      book(_h["imbalance"], "imbalance", 30, -12.0, 0.0);
      // JB over true, and the neutrino's x and Q2 over the recorded ones
      book(_h["y_jb_ratio"], "y_jb_ratio", 40, 0.0, 2.0);
      book(_h["q2_jb_ratio"], "q2_jb_ratio", 40, 0.0, 2.0);
      book(_h["x_ratio"], "x_ratio", 40, 0.0, 2.0);
      book(_h["q2_ratio"], "q2_ratio", 40, 0.0, 2.0);
    }

    bool fiducial(double Q2, double y, double W2) const {
      return Q2 >= _q2min && Q2 <= _q2max && y >= _ymin && y <= _ymax && W2 >= _w2min;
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
      const int nu_pid = lbeam.pid() > 0 ? lbeam.pid() + 1 : lbeam.pid() - 1;

      const Particles fs = apply<FinalState>(event, "FS").particles();
      const Particle *scat = nullptr, *any = nullptr;
      FourMomentum out, visible;
      for (const Particle& p : fs) {
        out += p.momentum();
        if (!p.isNeutrino() && p.abseta() < _etamax) visible += p.momentum();
        if (p.pid() != nu_pid) continue;
        if (!any || p.E() > any->E()) any = &p;
        if (!p.fromHadron() && (!scat || p.E() > scat->E())) scat = &p;
      }
      if (!scat) scat = any;

      // Jacquet-Blondel
      const double s = (k + P).mass2();
      const double y_jb = (visible.E() - sign * visible.pz()) / (k.E() - sign * k.pz());
      const double Q2_jb = y_jb < 1.0 ? visible.pt2() / (1.0 - y_jb) : -1.0;
      const double x_jb = y_jb > 0.0 ? Q2_jb / (s * y_jb) : -1.0;
      const double W2_jb = P.mass2() + s * y_jb - Q2_jb;
      const bool in_jb = Q2_jb > 0.0 && fiducial(Q2_jb, y_jb, W2_jb);
      if (in_jb) {
        _c["fiducial_jb"]->fill();
        _h["Q2_jb"]->fill(log10(Q2_jb));
        _h["x_jb"]->fill(log10(x_jb));
        _h["y_jb"]->fill(y_jb);
      }

      // the hard process as the generator records it
      // (GenPdfInfo, or the event attributes dtrueX, dtrueQ2 and dstruckparton of DJANGOH: x and Q2 at the
      // boson vertex and the struck quark)
      const auto record = event.genEvent()->pdf_info();
      bool recorded = record && record->scale > 0.0, attributes = false;
      double x_rec = -1.0, Q2_rec = -1.0;
      int id_rec = 0;
      if (recorded) {
        const int side = (abs(record->parton_id[0]) <= 6 || record->parton_id[0] == 21) ? 0 : 1;
        x_rec = record->x[side];
        Q2_rec = sqr(record->scale);
        id_rec = record->parton_id[side];
      } else {
        const auto xa = event.genEvent()->attribute<HepMC3::DoubleAttribute>("dtrueX");
        const auto qa = event.genEvent()->attribute<HepMC3::DoubleAttribute>("dtrueQ2");
        const auto ia = event.genEvent()->attribute<HepMC3::IntAttribute>("dstruckparton");
        if (xa && qa && ia && xa->value() > 0.0 && qa->value() > 0.0) {
          recorded = attributes = true;
          x_rec = xa->value();
          Q2_rec = qa->value();
          id_rec = ia->value();
        }
      }
      if (recorded) {
        const double y_rec = Q2_rec / (x_rec * (s - P.mass2()));
        if (fiducial(Q2_rec, y_rec, P.mass2() + Q2_rec * (1.0 - x_rec) / x_rec)) {
          _c["fiducial_rec"]->fill();
          _h["Q2_rec"]->fill(log10(Q2_rec));
          _h["x_rec"]->fill(log10(x_rec));
          _h["y_rec"]->fill(y_rec);
        }
      }

      if (!scat) vetoEvent;
      _c["neutrino"]->fill();
      const FourMomentum q = k - scat->momentum();
      const double Q2 = -q.mass2();
      const double Pq = P * q;
      const double x = Q2 / (2.0 * Pq);
      const double y = Pq / (P * k);
      const double W2 = (P + q).mass2();
      if (!fiducial(Q2, y, W2)) vetoEvent;
      _c["fiducial"]->fill();
      if (in_jb) _c["fiducial_both"]->fill();
      _c["y_ratio"]->fill(y_jb / y);
      _c["q2_ratio"]->fill(Q2_jb / Q2);
      _h["y_jb_ratio"]->fill(min(max(y_jb / y, 0.0), 1.999));
      _h["q2_jb_ratio"]->fill(min(max(Q2_jb / Q2, 0.0), 1.999));

      const FourMomentum d = k + P - out;
      const double imbalance = sqrt(sqr(d.E()) + sqr(d.px()) + sqr(d.py()) + sqr(d.pz())) / sqrt(s);
      _h["imbalance"]->fill(log10(max(imbalance, 1.1e-12)));
      if (imbalance > 1e-4) _c["unbalanced"]->fill();

      if (recorded) {
        const double xr = x / x_rec, qr = Q2 / Q2_rec;
        _c["recorded"]->fill();
        _h["x_ratio"]->fill(min(xr, 1.999));
        _h["q2_ratio"]->fill(min(qr, 1.999));
        if (fabs(xr - 1.0) > 0.02) _c["x_shifted"]->fill();
        if (fabs(qr - 1.0) > 0.02) _c["q2_shifted"]->fill();
        _h["flavour"]->fill(id_rec == 21 ? 0 : id_rec);
      }

      // The quark line: go up the neutrino's copies to the vertex with the lepton; the quarks are there
      // (e q -> nu q') or at the end of the W drawn between the two (e -> nu W, W q -> q').
      Particle top = *scat;
      for (bool up = true; up; ) {
        up = false;
        for (const Particle& parent : top.parents()) {
          if (parent.pid() != top.pid()) continue;
          top = parent;
          up = true;
          break;
        }
      }
      int q_in = 0, q_out = 0;
      for (const Particle& parent : top.parents()) {
        if (PID::isQuark(parent.pid())) q_in = parent.pid();
        for (const Particle& child : parent.children()) {
          if (PID::isQuark(child.pid())) q_out = child.pid();
          if (child.abspid() != PID::WPLUSBOSON) continue;
          for (const Particle& w_child : child.children()) if (PID::isQuark(w_child.pid())) q_out = w_child.pid();
          for (const Particle& w_child : child.children())
            for (const Particle& partner : w_child.parents()) if (PID::isQuark(partner.pid())) q_in = partner.pid();
        }
      }
      // DJANGOH draws the W without an end; the proton's vertex has the struck quark (event attribute
      // dstruckparton) and LEPTO's partons. The outgoing quark is the nearest quark below that vertex
      // whose charge is the struck quark's minus that of the W+ the electron takes away.
      if ((q_in == 0 || q_out == 0) && attributes && PID::isQuark(id_rec)) {
        q_in = id_rec;
        q_out = 0;
        // (the beams of this event: those the analysis holds are the first event's)
        const ParticlePair own = Rivet::beams(event);
        Particles level = (own.first.isChargedLepton() ? own.second : own.first).children();
        for (int depth = 0; depth < 6 && q_out == 0 && !level.empty(); ++depth) {
          Particles next;
          for (const Particle& p : level) {
            if (q_out == 0 && PID::isQuark(p.pid()) && p.charge3() == PID::charge3(q_in) - 3) q_out = p.pid();
            for (const Particle& child : p.children()) next.push_back(child);
          }
          level = next;
        }
      }
      if (q_in != 0 && q_out != 0) {
        _c["quark_line"]->fill();
        _h["quark_in"]->fill(q_in);
        _h["quark_out"]->fill(q_out);
        if ((abs(q_in) + 1) / 2 != (abs(q_out) + 1) / 2) _c["off_diagonal"]->fill();
      }

      _h["Q2"]->fill(log10(Q2));
      _h["x"]->fill(log10(x));
      _h["y"]->fill(y);
      _h["eta_nu"]->fill(sign * scat->eta());
      _h["pt_nu"]->fill(scat->pT());
      int charged = 0;
      for (const Particle& p : fs) {
        if (!p.isCharged()) continue;
        ++charged;
        _h["eta_charged"]->fill(sign * p.eta());
      }
      _h["n_charged"]->fill(charged);
      _c["charged"]->fill(charged);
    }

    void finalize() {
      // pb per bin (the reference is compared bin by bin)
      const double norm = crossSection() / picobarn / sumOfWeights();
      for (auto& item : _c) scale(item.second, norm);
      for (auto& item : _h) scale(item.second, norm);
    }

  private:
    double _q2min, _q2max, _ymin, _ymax, _w2min, _etamax;
    map<string, CounterPtr> _c;
    map<string, Histo1DPtr> _h;
  };

  RIVET_DECLARE_PLUGIN(MC_EIC_CCDIS);
}
