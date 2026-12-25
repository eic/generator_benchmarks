BEGIN PLOT /MC_EIC_CHARM_DIS/.*
LogY=0
YLabel=$\sigma$ per bin [nb]
RatioPlotYMin=0.0
RatioPlotYMax=2.0
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/Q2
Title=Charm cross section against $Q^2$
XLabel=$\log_{10}(Q^2/\mathrm{GeV}^2)$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/all_Q2
Title=Fiducial cross section (all events) against $Q^2$
XLabel=$\log_{10}(Q^2/\mathrm{GeV}^2)$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/Q2_in_.*
Title=Charm cross section against $Q^2$ by the recorded parton of the proton
XLabel=$\log_{10}(Q^2/\mathrm{GeV}^2)$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/x
Title=Charm cross section against $x$
XLabel=$\log_{10} x$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/y
Title=Charm cross section against $y$
XLabel=$y$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/W
Title=Charm cross section against $W$
XLabel=$W$ [GeV]
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/cells
Title=Charm cross section in $x$ and $Q^2$
XLabel=$\log_{10} x$
YLabel=$\log_{10}(Q^2/\mathrm{GeV}^2)$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/n_hadrons
Title=Open-charm hadrons per fiducial event
XLabel=$N$
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/net_charm
Title=Charm hadrons minus antihadrons, tagged events
XLabel=$N_c - N_{\bar c}$
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/D0_pT
Title=$D^0$ and $\bar D^0$
XLabel=$p_T$ [GeV] (laboratory)
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/D0_eta
Title=$D^0$ and $\bar D^0$ (hadron beam along $+z$)
XLabel=$\eta$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/D0_z
Title=$D^0$ and $\bar D^0$
XLabel=$z = P\cdot p / P\cdot q$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/Dstar_pT
Title=$D^{*\pm}$
XLabel=$p_T$ [GeV] (laboratory)
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/Dstar_eta
Title=$D^{*\pm}$ (hadron beam along $+z$)
XLabel=$\eta$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/Dstar_z
Title=$D^{*\pm}$
XLabel=$z = P\cdot p / P\cdot q$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/hadron_pTstar
Title=Open-charm hadrons
XLabel=$p_T$ against the photon direction [GeV]
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/pair_dphi
Title=Charm hadron and antihadron (highest $p_T$ each)
XLabel=$\Delta\phi$ (laboratory)
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/pair_mass
Title=Charm hadron and antihadron (highest $p_T$ each)
XLabel=$m$ [GeV]
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/imbalance
Title=Four-momentum imbalance, tagged events
XLabel=$\log_{10}(|\Delta p|/\sqrt{s})$
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/all_x
Title=Fiducial cross section (all events) against $x$
XLabel=$\log_{10} x$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/all_y
Title=Fiducial cross section (all events) against $y$
XLabel=$y$
END PLOT
BEGIN PLOT /MC_EIC_CHARM_DIS/x_ratio_in_charm
Title=Events with a recorded incoming charm quark
XLabel=$x$ of the scattered electron / recorded momentum fraction
END PLOT
