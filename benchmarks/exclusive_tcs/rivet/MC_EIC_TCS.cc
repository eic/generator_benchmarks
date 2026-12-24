// -*- C++ -*-
#include "Rivet/Analysis.hh"
#include "Rivet/Projections/FinalState.hh"

namespace Rivet {

  /// @brief Exclusive lepton pairs e p -> e' p' l+ l- (timelike Compton scattering and Bethe-Heitler) at the EIC
  ///
  /// Kinematics come from the final state only: the scattered beam lepton, the proton and the pair
  /// (mu+ mu- if there is one, else e+ with the e- that is not the scattered one; the scattered
  /// lepton is the one with the smaller Q2). Cross sections are in nb. The fiducial range is set with
  /// the options Q2MIN, Q2MAX (virtuality of the exchanged photon), YMIN, YMAX, TMIN, TMAX (|t|),
  /// MLL2MIN, MLL2MAX (squared pair mass Q'2), THMIN, THMAX, PHIMIN, PHIMAX (angles of the l-).
  class MC_EIC_TCS : public Analysis {
  public:

    RIVET_DEFAULT_ANALYSIS_CTOR(MC_EIC_TCS);

    void init() {
      declare(FinalState(), "FS");

      _q2min = getOption<double>("Q2MIN", 1e-6);
      _q2max = getOption<double>("Q2MAX", 0.1);
      _ymin = getOption<double>("YMIN", 0.05);
      _ymax = getOption<double>("YMAX", 0.95);
      _tmin = getOption<double>("TMIN", 0.0);
      _tmax = getOption<double>("TMAX", 1.0);
      _m2min = getOption<double>("MLL2MIN", 2.0);
      _m2max = getOption<double>("MLL2MAX", 9.0);
      _thmin = getOption<double>("THMIN", 0.0);
      _thmax = getOption<double>("THMAX", PI);
      _phimin = getOption<double>("PHIMIN", 0.0);
      _phimax = getOption<double>("PHIMAX", TWOPI);

      book(_c["all"], "events");                 // every event
      book(_c["topology"], "topology");          // with a scattered lepton, a proton and a pair
      book(_c["fiducial"], "sigma_fiducial");    // in the fiducial range: the fiducial cross section
      book(_c["unbalanced"], "unbalanced");      // fiducial events violating four-momentum conservation
      book(_c["cos_phi"], "sum_cos_phi");        // sum of cos(phi): odd under exchange of l+ and l-
      book(_c["cos_phi2"], "sum_cos_phi_squared");

      book(_h["Mll2"], "Mll2", logspace(14, _m2min, _m2max));
      book(_h["Mll"], "Mll", 28, sqrt(_m2min), sqrt(_m2max));
      book(_h["t"], "t", 25, 0.0, _tmax);
      book(_h["t_log"], "t_log", logspace(20, max(_tmin, 1e-4), _tmax));
      book(_h["y"], "y", 19, 0.0, 0.95);
      book(_h["logQ2"], "logQ2", 20, log10(_q2min), log10(_q2max));
      book(_h["W"], "W", 30, 0.0, 150.0);
      book(_h["theta"], "theta", 24, 0.0, PI);
      book(_h["phi"], "phi", 24, 0.0, TWOPI);
      // phi in the two halves of theta: the TCS/Bethe-Heitler interference is odd under
      // (theta, phi) -> (pi - theta, phi + pi)
      book(_h["phi_forward"], "phi_forward", 12, 0.0, TWOPI);
      book(_h["phi_backward"], "phi_backward", 12, 0.0, TWOPI);
      // azimuth of the scattered proton about the photon, from the electron scattering plane
      book(_h["phi_eh"], "phi_eh", 12, 0.0, TWOPI);
      // laboratory frame, hadron beam along +z
      book(_h["eta_e"], "eta_e", 30, -12.0, -3.0);
      book(_h["eta_lminus"], "eta_lminus", 30, -5.0, 5.0);
      book(_h["eta_lplus"], "eta_lplus", 30, -5.0, 5.0);
      book(_h["pT_lminus"], "pT_lminus", 30, 0.0, 3.0);
      book(_h["pT_p"], "pT_p", 30, 0.0, 1.2);
      // relative four-momentum imbalance |sum(in) - sum(out)| / sqrt(s), log10
      book(_h["imbalance"], "imbalance", 30, -12.0, 0.0);
    }

    void analyze(const Event& event) {
      _c["all"]->fill();
      const ParticlePair& bb = beams();
      const bool firstIsLepton = bb.first.isChargedLepton();
      const Particle& lbeam = firstIsLepton ? bb.first : bb.second;
      const Particle& hbeam = firstIsLepton ? bb.second : bb.first;
      if (!lbeam.isChargedLepton() || hbeam.isChargedLepton()) vetoEvent;
      const FourMomentum k = lbeam.momentum(), P = hbeam.momentum();

      const Particles fs = apply<FinalState>(event, "FS").particles();
      const Particle *prot = nullptr, *lm = nullptr, *lp = nullptr, *scat = nullptr;
      vector<const Particle*> same, anti, mum, mup;
      FourMomentum out;
      for (const Particle& p : fs) {
        out += p.momentum();
        if (p.pid() == hbeam.pid() && (!prot || p.E() > prot->E())) prot = &p;
        else if (p.pid() == lbeam.pid()) same.push_back(&p);
        else if (p.pid() == -lbeam.pid()) anti.push_back(&p);
        else if (p.pid() == PID::MUON) mum.push_back(&p);
        else if (p.pid() == PID::ANTIMUON) mup.push_back(&p);
      }
      if (!prot || same.empty()) vetoEvent;
      // the scattered beam lepton: smallest Q2
      double q2best = -1.0;
      for (const Particle* p : same) {
        const double q2 = -(k - p->momentum()).mass2();
        if (!scat || q2 < q2best) { scat = p; q2best = q2; }
      }
      if (mum.size() == 1 && mup.size() == 1 && lbeam.abspid() != PID::MUON) {
        lm = mum[0]; lp = mup[0];
      } else if (same.size() == 2 && anti.size() == 1) {
        const Particle* other = same[0] == scat ? same[1] : same[0];
        lm = lbeam.pid() > 0 ? other : anti[0];
        lp = lbeam.pid() > 0 ? anti[0] : other;
      }
      if (!lm || !lp) vetoEvent;
      _c["topology"]->fill();

      const FourMomentum kp = scat->momentum(), Pp = prot->momentum();
      const FourMomentum km = lm->momentum(), kb = lp->momentum();
      const FourMomentum q = k - kp, qp = km + kb;
      const double Q2 = -q.mass2();
      const double y = (P * q) / (P * k);
      const double W2 = (P + q).mass2();
      const double mll2 = qp.mass2();
      const double abst = -(q - qp).mass2();

      // angles of the l- in the pair's rest frame: z opposite to the scattered proton, x along the
      // transverse momentum of the incoming proton (Berger, Diehl, Pire)
      const LorentzTransform toPair = LorentzTransform::mkFrameTransformFromBeta(qp.betaVec());
      const Vector3 pout = toPair.transform(Pp).p3(), pin = toPair.transform(P).p3(), kv = toPair.transform(km).p3();
      const Vector3 ez = -pout.unit();
      const Vector3 ex = (pin - ez * pin.dot(ez)).unit();
      const Vector3 ey = ez.cross(ex);
      const double theta = acos(max(-1.0, min(1.0, kv.dot(ez) / kv.mod())));
      double phi = atan2(kv.dot(ey), kv.dot(ex));
      if (phi < 0.0) phi += TWOPI;

      // azimuth of the scattered proton about the photon, from the electron scattering plane,
      // in the rest frame of the hadron beam
      const LorentzTransform toRest = LorentzTransform::mkFrameTransformFromBeta(P.betaVec());
      const Vector3 qv = toRest.transform(q).p3(), kr = toRest.transform(k).p3(), pr = toRest.transform(Pp).p3();
      const Vector3 nl = qv.cross(kr), nh = qv.cross(pr);
      double phieh = 0.0;
      if (nl.mod() > 0.0 && nh.mod() > 0.0) {
        phieh = acos(max(-1.0, min(1.0, nl.dot(nh) / (nl.mod() * nh.mod()))));
        if (nl.dot(pr) < 0.0) phieh = TWOPI - phieh;
      }

      if (!inRange(Q2, _q2min, _q2max) || !inRange(y, _ymin, _ymax) || !inRange(abst, _tmin, _tmax)) vetoEvent;
      if (!inRange(mll2, _m2min, _m2max) || !inRange(theta, _thmin, _thmax) || !inRange(phi, _phimin, _phimax)) vetoEvent;

      _c["fiducial"]->fill();
      _c["cos_phi"]->fill(cos(phi));
      _c["cos_phi2"]->fill(sqr(cos(phi)));
      const double imbalance = sqrt(sqr(out.E() - k.E() - P.E()) + (out.p3() - k.p3() - P.p3()).mod2()) / sqrtS();
      _h["imbalance"]->fill(log10(max(imbalance, 1.0000001e-12)));
      if (imbalance > 1e-4) _c["unbalanced"]->fill();

      _h["Mll2"]->fill(mll2);
      _h["Mll"]->fill(sqrt(mll2));
      _h["t"]->fill(abst);
      _h["t_log"]->fill(abst);
      _h["y"]->fill(y);
      _h["logQ2"]->fill(log10(Q2));
      _h["W"]->fill(sqrt(max(W2, 0.0)));
      _h["theta"]->fill(theta);
      _h["phi"]->fill(phi);
      _h[theta < HALFPI ? "phi_forward" : "phi_backward"]->fill(phi);
      _h["phi_eh"]->fill(phieh);

      // laboratory frame with the hadron beam along +z
      const double sign = P.pz() > 0.0 ? 1.0 : -1.0;
      _h["eta_e"]->fill(sign * kp.eta());
      _h["eta_lminus"]->fill(sign * km.eta());
      _h["eta_lplus"]->fill(sign * kb.eta());
      _h["pT_lminus"]->fill(km.pT());
      _h["pT_p"]->fill(Pp.pT());
    }

    void finalize() {
      const double norm = crossSection() / nanobarn / sumOfWeights();
      scale(_h, norm);
      scale(_c, norm);
    }

  private:

    map<string, Histo1DPtr> _h;
    map<string, CounterPtr> _c;
    double _q2min, _q2max, _ymin, _ymax, _tmin, _tmax, _m2min, _m2max, _thmin, _thmax, _phimin, _phimax;

  };

  RIVET_DECLARE_PLUGIN(MC_EIC_TCS);

}
