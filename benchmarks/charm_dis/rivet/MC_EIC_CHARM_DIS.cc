// -*- C++ -*-
#include "Rivet/Analysis.hh"
#include "Rivet/Projections/FinalState.hh"
#include "Rivet/Projections/UnstableParticles.hh"

namespace Rivet {

  /// @brief Open charm in neutral-current DIS, e p -> e' c cbar X, at the EIC
  ///
  /// Q2, x, y and W are those of MC_EIC_DIS (inclusive benchmark): from the beams and the scattered
  /// lepton only, the final-state lepton of the beam's flavour without a hadron among its ancestors,
  /// the most energetic one if there are several. The fiducial range is set with the same options.
  ///
  /// Charm tag (particle level): the event has at least one open-charm hadron, counted as the last
  /// charm hadron of each decay chain (a hadron with a net charm quantum number that has no such
  /// hadron among its children: D0, D+, Ds+, Lambda_c+, Xi_c, Omega_c and their antiparticles;
  /// excited states are counted through the state they decay to). Charmonium is not open charm.
  /// Hadrons with a bottom hadron among their ancestors are counted separately and do not tag.
  ///
  /// The parton the generator records for the hard process is read from GenPdfInfo, or from the event
  /// attribute tgtparton (Pythia 6 through eic-smear).
  ///
  /// Cross sections are in nb per bin, with the binning of rivet/binning.json of the inclusive
  /// benchmark for Q2, x, y and W.
  class MC_EIC_CHARM_DIS : public Analysis {
  public:

    RIVET_DEFAULT_ANALYSIS_CTOR(MC_EIC_CHARM_DIS);

    void init() {
      declare(FinalState(), "FS");
      declare(UnstableParticles(), "UFS");

      _q2min = getOption<double>("Q2MIN", 10.0);
      _q2max = getOption<double>("Q2MAX", 1000.0);
      _ymin = getOption<double>("YMIN", 0.01);
      _ymax = getOption<double>("YMAX", 0.95);
      _w2min = getOption<double>("W2MIN", 10.0);

      for (const string name : {
             "events",            // every event
             "sigma_fiducial",    // in the fiducial range
             "sigma_charm",       // ... with the charm tag: the charm cross section
             "unbalanced",        // tagged events violating four-momentum conservation
             "charm_odd",         // tagged events without bottom whose charm hadrons and antihadrons differ in number
             "bottom",            // fiducial events with a bottom hadron
             "charm_from_bottom", // ... of which with a charm hadron from a bottom hadron
             "charmonium",        // fiducial events with a charmonium state and no open charm
             // the proton's parton of the hard process as the generator records it (GenPdfInfo)
             "recorded", "in_charm", "in_gluon", "in_light", "in_bottom",
             "tag_in_charm", "tag_in_gluon", "tag_in_light", "tag_in_bottom",
             "lost_in_charm",     // recorded charm quark or gluon -> c cbar, but neither open charm nor charmonium
             // last charm hadrons of the tagged events, and how many are of each kind
             "hadrons", "D0", "Dplus", "Ds", "Lambda_c", "Xi_c", "Omega_c", "other",
             "Dstar",             // D*(2010)+- in tagged events
             "pairs"}) book(_c[name], name);

      // binning.json of the inclusive benchmark: every fiducial event, and the tagged ones
      book(_h["all_Q2"], "all_Q2", 32, 0.0, 4.0);
      book(_h["all_x"], "all_x", 40, -5.0, 0.0);
      book(_h["all_y"], "all_y", 20, 0.0, 1.0);
      book(_h["Q2"], "Q2", 32, 0.0, 4.0);        // log10(Q2 / GeV2)
      book(_h["x"], "x", 40, -5.0, 0.0);         // log10(x)
      book(_h["y"], "y", 20, 0.0, 1.0);
      book(_h["W"], "W", 35, 0.0, 140.0);
      book(_cells, "cells", 10, -5.0, 0.0, 8, 0.0, 4.0);   // log10(x), log10(Q2)
      // tagged events by the recorded parton
      book(_h["Q2_in_charm"], "Q2_in_charm", 32, 0.0, 4.0);
      book(_h["Q2_in_gluon"], "Q2_in_gluon", 32, 0.0, 4.0);
      book(_h["Q2_in_light"], "Q2_in_light", 32, 0.0, 4.0);

      book(_h["n_hadrons"], "n_hadrons", 7, -0.5, 6.5);      // last charm hadrons per fiducial event
      book(_h["net_charm"], "net_charm", 7, -3.5, 3.5);      // hadrons minus antihadrons, tagged events
      // D0 and D*+ with antiparticles; laboratory frame, hadron beam along +z
      for (const string meson : {"D0", "Dstar"}) {
        book(_h[meson + "_pT"], meson + "_pT", 25, 0.0, 10.0);
        book(_h[meson + "_eta"], meson + "_eta", 32, -6.0, 6.0);
        book(_h[meson + "_z"], meson + "_z", 20, 0.0, 1.0);  // z = P.p / P.q
      }
      book(_h["hadron_pTstar"], "hadron_pTstar", 25, 0.0, 10.0);   // against the photon (overflow in the last bin)
      book(_h["pair_dphi"], "pair_dphi", 18, 0.0, M_PI);     // azimuth between hadron and antihadron, laboratory
      book(_h["pair_mass"], "pair_mass", 30, 0.0, 60.0);     // the last bin has the overflow
      book(_h["imbalance"], "imbalance", 30, -12.0, 0.0);
      // x of the scattered lepton over the recorded momentum fraction of an incoming charm quark
      book(_h["x_ratio_in_charm"], "x_ratio_in_charm", 60, 0.0, 3.0);
    }

    /// charm quantum number of a hadron from its PDG code: +1, -1, or 0 (hidden or no charm)
    static int netCharm(int pid) {
      const int a = abs(pid);
      if (a < 100 || a >= 9000000) return 0;
      const int q1 = (a / 1000) % 10, q2 = (a / 100) % 10, q3 = (a / 10) % 10;
      int n = 0;
      if (q1 == 0) {
        // meson: an up-type heavier quark (D) or a charm quark next to an anti-bottom (B_c+) is c for pid > 0
        if ((q2 == 4) != (q3 == 4)) n = 1;
      } else {
        n = (q1 == 4) + (q2 == 4) + (q3 == 4);
      }
      return pid > 0 ? n : -n;
    }

    void analyze(const Event& event) {
      _c["events"]->fill();
      const ParticlePair& bb = beams();
      const bool firstIsLepton = bb.first.isChargedLepton();
      const Particle& lbeam = firstIsLepton ? bb.first : bb.second;
      const Particle& hbeam = firstIsLepton ? bb.second : bb.first;
      if (!lbeam.isChargedLepton() || hbeam.isChargedLepton()) vetoEvent;
      const FourMomentum k = lbeam.momentum(), P = hbeam.momentum();
      const double sign = P.pz() > 0 ? 1.0 : -1.0;

      // the scattered lepton and the kinematics, as MC_EIC_DIS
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
      const FourMomentum q = k - scat->momentum();
      const double Q2 = -q.mass2();
      const double Pq = P * q;
      const double x = Q2 / (2.0 * Pq);
      const double y = Pq / (P * k);
      const double W2 = (P + q).mass2();
      if (Q2 < _q2min || Q2 > _q2max || y < _ymin || y > _ymax || W2 < _w2min) vetoEvent;
      _c["sigma_fiducial"]->fill();
      _h["all_Q2"]->fill(log10(Q2));
      _h["all_x"]->fill(log10(x));
      _h["all_y"]->fill(y);

      // open-charm hadrons: the last of each chain; charm from bottom apart
      Particles charm, dstar;
      bool bottom = false, charmFromBottom = false, charmonium = false;
      for (const Particle& p : apply<UnstableParticles>(event, "UFS").particles()) {
        if (p.isHadron() && PID::hasBottom(p.pid())) bottom = true;
        if (p.isHadron() && PID::hasCharm(p.pid()) && netCharm(p.pid()) == 0 && !PID::hasBottom(p.pid())) charmonium = true;
        if (!p.isHadron() || netCharm(p.pid()) == 0 || PID::hasBottom(p.pid())) continue;
        const bool fromBottom = p.fromBottom();
        if (p.abspid() == 413 && !fromBottom) {
          // one entry per meson: generators may repeat a particle in the record
          bool copy = false;
          for (const Particle& child : p.children()) if (child.pid() == p.pid()) copy = true;
          if (!copy) dstar += p;
        }
        bool last = true;
        for (const Particle& child : p.children())
          if (child.isHadron() && netCharm(child.pid()) != 0 && !PID::hasBottom(child.pid())) last = false;
        if (!last) continue;
        if (fromBottom) charmFromBottom = true;
        else charm += p;
      }
      if (bottom) _c["bottom"]->fill();
      if (charmFromBottom) _c["charm_from_bottom"]->fill();
      if (charm.empty() && charmonium) _c["charmonium"]->fill();
      _h["n_hadrons"]->fill(charm.size());

      // the proton's parton of the hard process, as recorded: GenPdfInfo, or the event attributes
      // tgtparton and xtgtparton that eic-smear writes for Pythia 6
      string in = "";
      int id = -1;
      double xParton = 0.0;
      const auto record = event.genEvent()->pdf_info();
      if (record) {
        const int side = (abs(record->parton_id[0]) <= 6 || record->parton_id[0] == 21) ? 0 : 1;
        id = abs(record->parton_id[side]);
        xParton = record->x[side];
      } else {
        const string parton = event.genEvent()->attribute_as_string("tgtparton");
        if (!parton.empty()) {
          id = abs(stoi(parton));
          const string fraction = event.genEvent()->attribute_as_string("xtgtparton");
          if (!fraction.empty()) xParton = stod(fraction);
        }
      }
      if (id >= 0) {
        in = id == 4 ? "charm" : id == 5 ? "bottom" : (id == 21 || id == 0) ? "gluon" : id <= 3 ? "light" : "";
        if (in != "") {
          _c["recorded"]->fill();
          _c["in_" + in]->fill();
        }
        if (id == 4 && charm.empty() && !charmonium && !charmFromBottom) _c["lost_in_charm"]->fill();
        if (id == 4 && xParton > 0.0) _h["x_ratio_in_charm"]->fill(min(x / xParton, 2.999));
      }

      if (charm.empty()) vetoEvent;
      _c["sigma_charm"]->fill();
      if (in != "") {
        _c["tag_in_" + in]->fill();
        if (in != "bottom") _h["Q2_in_" + in]->fill(log10(Q2));
      }
      _h["Q2"]->fill(log10(Q2));
      _h["x"]->fill(log10(x));
      _h["y"]->fill(y);
      _h["W"]->fill(sqrt(W2));
      _cells->fill(log10(x), log10(Q2));

      const FourMomentum d = k + P - out;
      const double imbalance = sqrt(sqr(d.E()) + sqr(d.px()) + sqr(d.py()) + sqr(d.pz())) / (k + P).mass();
      _h["imbalance"]->fill(log10(max(imbalance, 1.1e-12)));
      if (imbalance > 1e-4) _c["unbalanced"]->fill();

      // transverse momentum against the photon in a frame where photon and proton are collinear:
      // p = alongP P + alongQ q + pT with pT.P = pT.q = 0
      const double M2 = P.mass2(), det = Pq * Pq + M2 * Q2;
      int net = 0;
      const Particle *hadron = nullptr, *antihadron = nullptr;
      for (const Particle& p : charm) {
        const int c = netCharm(p.pid());
        net += c;
        if (c > 0 && (!hadron || p.pT() > hadron->pT())) hadron = &p;
        if (c < 0 && (!antihadron || p.pT() > antihadron->pT())) antihadron = &p;
        _c["hadrons"]->fill();
        const int a = p.abspid();
        const string kind = a == 421 ? "D0" : a == 411 ? "Dplus" : a == 431 ? "Ds" : a == 4122 ? "Lambda_c"
          : (a == 4132 || a == 4232) ? "Xi_c" : a == 4332 ? "Omega_c" : "other";
        _c[kind]->fill();
        const double pP = p.momentum() * P, pq = p.momentum() * q;
        const double alongP = (pP * Q2 + pq * Pq) / det, alongQ = (pP * Pq - pq * M2) / det;
        const double pT2 = -(p.momentum() - alongP * P - alongQ * q).mass2();
        _h["hadron_pTstar"]->fill(min(sqrt(max(pT2, 0.0)), 9.999));
        if (a == 421) fillMeson("D0", p, P, Pq, sign);
      }
      for (const Particle& p : dstar) {
        _c["Dstar"]->fill();
        fillMeson("Dstar", p, P, Pq, sign);
      }
      _h["net_charm"]->fill(net);
      if (net != 0 && !bottom) _c["charm_odd"]->fill();
      if (hadron && antihadron) {
        _c["pairs"]->fill();
        _h["pair_dphi"]->fill(deltaPhi(*hadron, *antihadron));
        _h["pair_mass"]->fill(min((hadron->momentum() + antihadron->momentum()).mass(), 59.999));
      }
    }

    void fillMeson(const string& name, const Particle& p, const FourMomentum& P, double Pq, double sign) {
      _h[name + "_pT"]->fill(min(p.pT(), 9.999));
      _h[name + "_eta"]->fill(sign * p.eta());
      _h[name + "_z"]->fill(min((P * p.momentum()) / Pq, 0.9999));
    }

    void finalize() {
      const double norm = crossSection() / nanobarn / sumOfWeights();
      for (auto& item : _c) scale(item.second, norm);
      for (auto& item : _h) scale(item.second, norm);
      scale(_cells, norm);
    }

  private:
    double _q2min, _q2max, _ymin, _ymax, _w2min;
    map<string, CounterPtr> _c;
    map<string, Histo1DPtr> _h;
    Histo2DPtr _cells;
  };

  RIVET_DECLARE_PLUGIN(MC_EIC_CHARM_DIS);
}
