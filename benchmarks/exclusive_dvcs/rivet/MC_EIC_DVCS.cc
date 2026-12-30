// -*- C++ -*-
#include "Rivet/Analysis.hh"
#include "Rivet/Projections/FinalState.hh"

namespace Rivet {

  /// @brief Exclusive photon electroproduction e p -> e' p' gamma (DVCS and Bethe-Heitler) at the EIC
  ///
  /// Kinematics come from the final state only: the scattered lepton, the proton and the hardest
  /// photon. Further photons (radiative corrections) are allowed and enter the momentum balance.
  /// Cross sections are in nb. The fiducial range is set with the options Q2MIN, Q2MAX, YMIN, YMAX,
  /// XMIN, XMAX, TMIN, TMAX (|t|) and PHICUT (phi within PHICUT of 0 or 2 pi is excluded).
  class MC_EIC_DVCS : public Analysis {
  public:

    RIVET_DEFAULT_ANALYSIS_CTOR(MC_EIC_DVCS);

    void init() {
      declare(FinalState(), "FS");

      _q2min = getOption<double>("Q2MIN", 1.0);
      _q2max = getOption<double>("Q2MAX", 100.0);
      _ymin = getOption<double>("YMIN", 0.01);
      _ymax = getOption<double>("YMAX", 0.95);
      _xmin = getOption<double>("XMIN", 1e-4);
      _xmax = getOption<double>("XMAX", 0.7);
      _tmin = getOption<double>("TMIN", 0.0);
      _tmax = getOption<double>("TMAX", 1.0);
      _phicut = getOption<double>("PHICUT", 0.0);

      book(_c["all"], "events");                 // every event
      book(_c["topology"], "topology");          // with a lepton, a proton and a photon in the final state
      book(_c["fiducial"], "sigma_fiducial");    // in the fiducial range: the fiducial cross section
      book(_c["unbalanced"], "unbalanced");      // fiducial events violating four-momentum conservation
      book(_c["sum_t"], "sum_abs_t");            // sum of |t| over fiducial events (mean |t| = this / sigma_fiducial)

      book(_h["Q2"], "Q2", logspace(20, _q2min, _q2max));
      book(_h["xB"], "xB", logspace(24, _xmin, 1.0));
      book(_h["y"], "y", 19, 0.0, 0.95);
      book(_h["W"], "W", 30, 0.0, 150.0);
      book(_h["t"], "t", 25, 0.0, _tmax);
      book(_h["t_log"], "t_log", logspace(24, 1e-3, max(_tmax, 2e-3)));
      book(_h["phi"], "phi", 24, 0.0, TWOPI);
      // |t| in three ranges of xB: the t slope against x
      const vector<double> xedges = {_xmin, 1e-3, 1e-2, _xmax};
      for (size_t i = 0; i + 1 < xedges.size(); ++i) {
        book(_h["t_x" + to_string(i)], "t_x" + to_string(i), 25, 0.0, _tmax);
        _xedges.push_back(xedges[i]);
      }
      _xedges.push_back(xedges.back());
      // phi in three ranges of |t|: the BH/DVCS interference pattern
      for (size_t i = 0; i < 3; ++i) book(_h["phi_t" + to_string(i)], "phi_t" + to_string(i), 12, 0.0, TWOPI);
      // laboratory frame, hadron beam along +z
      book(_h["eta_e"], "eta_e", 30, -5.0, 2.5);
      book(_h["eta_gamma"], "eta_gamma", 30, -5.0, 2.5);
      book(_h["E_gamma"], "E_gamma", logspace(24, 0.1, 100.0));
      book(_h["pT_p"], "pT_p", 30, 0.0, 1.5);
      book(_h["theta_p"], "theta_p", 30, 0.0, 30.0);
      // relative four-momentum imbalance |sum(in) - sum(out)| / sqrt(s), log10
      book(_h["imbalance"], "imbalance", 30, -12.0, 0.0);
      // t from the proton side minus t from the lepton-photon side
      book(_h["t_closure"], "t_closure", 40, -0.02, 0.02);
    }

    void analyze(const Event& event) {
      _c["all"]->fill();
      const ParticlePair& bb = beams();
      const bool firstIsLepton = bb.first.isChargedLepton();
      const Particle& lbeam = firstIsLepton ? bb.first : bb.second;
      const Particle& hbeam = firstIsLepton ? bb.second : bb.first;
      if (!lbeam.isChargedLepton() || hbeam.isChargedLepton()) vetoEvent;
      const FourMomentum k = lbeam.momentum(), P = hbeam.momentum();

      // scattered lepton, recoil proton, hardest photon
      const Particles fs = apply<FinalState>(event, "FS").particles();
      const Particle *lep = nullptr, *prot = nullptr, *gam = nullptr;
      FourMomentum out;
      for (const Particle& p : fs) {
        out += p.momentum();
        if (p.pid() == lbeam.pid() && (!lep || p.E() > lep->E())) lep = &p;
        else if (p.pid() == hbeam.pid() && (!prot || p.E() > prot->E())) prot = &p;
      }
      if (!lep || !prot) vetoEvent;
      // the photon of the process: hardest in the rest frame of the hadron beam
      const LorentzTransform toRest = LorentzTransform::mkFrameTransformFromBeta(P.betaVec());
      double emax = -1.0;
      for (const Particle& p : fs) {
        if (p.pid() != PID::PHOTON) continue;
        const double e = toRest.transform(p.momentum()).E();
        if (e > emax) { emax = e; gam = &p; }
      }
      if (!gam) vetoEvent;
      _c["topology"]->fill();

      const FourMomentum kp = lep->momentum(), qp = gam->momentum(), Pp = prot->momentum();
      const FourMomentum q = k - kp;
      const double Q2 = -q.mass2();
      const double Pq = P * q;
      const double y = Pq / (P * k);
      const double xB = Q2 / (2.0 * Pq);
      const double W2 = (P + q).mass2();
      // t from the lepton and the photon: the proton side cancels two large momenta
      const double t = (q - qp).mass2();
      const double abst = -t;

      // azimuth between the lepton plane and the (q, q') plane about q, in the hadron-beam rest
      // frame (Trento convention with the real photon as the produced particle)
      const Vector3 qv = toRest.transform(q).p3();
      const Vector3 kv = toRest.transform(k).p3();
      const Vector3 gv = toRest.transform(qp).p3();
      const Vector3 nl = qv.cross(kv), nh = qv.cross(gv);
      double phi = 0.0;
      if (nl.mod() > 0.0 && nh.mod() > 0.0) {
        phi = acos(max(-1.0, min(1.0, nl.dot(nh) / (nl.mod() * nh.mod()))));
        if (nl.dot(gv) < 0.0) phi = TWOPI - phi;
      }

      if (!inRange(Q2, _q2min, _q2max) || !inRange(y, _ymin, _ymax) || !inRange(xB, _xmin, _xmax)) vetoEvent;
      if (!inRange(abst, _tmin, _tmax)) vetoEvent;
      if (phi < _phicut || phi > TWOPI - _phicut) vetoEvent;

      _c["fiducial"]->fill();
      _c["sum_t"]->fill(abst);
      const double imbalance = sqrt(sqr(out.E() - k.E() - P.E()) + (out.p3() - k.p3() - P.p3()).mod2()) / sqrtS();
      _h["imbalance"]->fill(log10(max(imbalance, 1.0000001e-12)));
      if (imbalance > 1e-4) _c["unbalanced"]->fill();
      _h["t_closure"]->fill((Pp - P).mass2() - t);

      _h["Q2"]->fill(Q2);
      _h["xB"]->fill(xB);
      _h["y"]->fill(y);
      _h["W"]->fill(sqrt(max(W2, 0.0)));
      _h["t"]->fill(abst);
      _h["t_log"]->fill(abst);
      _h["phi"]->fill(phi);
      for (size_t i = 0; i + 1 < _xedges.size(); ++i) {
        if (inRange(xB, _xedges[i], _xedges[i + 1])) _h["t_x" + to_string(i)]->fill(abst);
      }
      const size_t it = abst < 0.1 ? 0 : (abst < 0.3 ? 1 : 2);
      _h["phi_t" + to_string(it)]->fill(phi);

      // laboratory frame with the hadron beam along +z
      const double sign = P.pz() > 0.0 ? 1.0 : -1.0;
      _h["eta_e"]->fill(sign * kp.eta());
      _h["eta_gamma"]->fill(sign * qp.eta());
      _h["E_gamma"]->fill(qp.E());
      _h["pT_p"]->fill(Pp.pT());
      _h["theta_p"]->fill(1e3 * (sign > 0.0 ? Pp.theta() : PI - Pp.theta()));
    }

    void finalize() {
      const double norm = crossSection() / nanobarn / sumOfWeights();
      scale(_h, norm);
      scale(_c, norm);
    }

  private:

    map<string, Histo1DPtr> _h;
    map<string, CounterPtr> _c;
    vector<double> _xedges;
    double _q2min, _q2max, _ymin, _ymax, _xmin, _xmax, _tmin, _tmax, _phicut;

  };

  RIVET_DECLARE_PLUGIN(MC_EIC_DVCS);

}
