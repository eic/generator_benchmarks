BEGIN PLOT /MC_EIC_CCDIS/.*
LogY=0
YLabel=$\sigma$ per bin [pb]
RatioPlotYMin=0.8
RatioPlotYMax=1.2
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/Q2$
Title=Fiducial cross section against $Q^2$ (neutrino)
XLabel=$\log_{10}(Q^2/\mathrm{GeV}^2)$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/x$
Title=Fiducial cross section against $x$ (neutrino)
XLabel=$\log_{10} x$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/y$
Title=Fiducial cross section against $y$ (neutrino)
XLabel=$y$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/Q2_jb$
Title=Fiducial cross section against $Q^2$ (Jacquet-Blondel)
XLabel=$\log_{10}(Q^2_\mathrm{JB}/\mathrm{GeV}^2)$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/x_jb$
Title=Fiducial cross section against $x$ (Jacquet-Blondel)
XLabel=$\log_{10} x_\mathrm{JB}$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/y_jb$
Title=Fiducial cross section against $y$ (Jacquet-Blondel)
XLabel=$y_\mathrm{JB}$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/Q2_rec$
Title=Recorded hard process: scale squared
XLabel=$\log_{10}(\mu^2_\mathrm{recorded}/\mathrm{GeV}^2)$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/x_rec$
Title=Recorded hard process: parton momentum fraction
XLabel=$\log_{10} x_\mathrm{recorded}$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/y_rec$
Title=Recorded hard process: $y = \mu^2/(x s)$
XLabel=$y_\mathrm{recorded}$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/flavour$
Title=Recorded incoming parton
XLabel=PDG id (gluon at 0)
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/quark_in$
Title=Incoming quark at the $W$ vertex
XLabel=PDG id
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/quark_out$
Title=Outgoing quark at the $W$ vertex
XLabel=PDG id
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/eta_nu$
Title=Scattered neutrino (hadron beam along $+z$)
XLabel=$\eta_\nu$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/pt_nu$
Title=Scattered neutrino
XLabel=$p_{T,\nu}$ [GeV]
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/n_charged$
Title=Charged particles
XLabel=$n_\mathrm{ch}$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/eta_charged$
Title=Charged particles (hadron beam along $+z$)
XLabel=$\eta$
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/imbalance$
Title=Four-momentum imbalance
XLabel=$\log_{10}(|\sum p_\mathrm{in}-\sum p_\mathrm{out}|/\sqrt{s})$
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/y_jb_ratio$
Title=Jacquet-Blondel $y$ over the neutrino's
XLabel=$y_\mathrm{JB}/y$
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/q2_jb_ratio$
Title=Jacquet-Blondel $Q^2$ over the neutrino's
XLabel=$Q^2_\mathrm{JB}/Q^2$
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/x_ratio$
Title=$x$ of the neutrino over the recorded parton momentum fraction
XLabel=$x/x_\mathrm{recorded}$
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_CCDIS/q2_ratio$
Title=$Q^2$ of the neutrino over the recorded scale squared
XLabel=$Q^2/\mu^2_\mathrm{recorded}$
LogY=1
END PLOT
