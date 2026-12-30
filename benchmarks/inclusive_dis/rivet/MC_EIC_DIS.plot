BEGIN PLOT /MC_EIC_DIS/.*
LogY=0
YLabel=$\sigma$ per bin [nb]
RatioPlotYMin=0.8
RatioPlotYMax=1.2
END PLOT
BEGIN PLOT /MC_EIC_DIS/Q2
Title=Fiducial cross section against $Q^2$
XLabel=$\log_{10}(Q^2/\mathrm{GeV}^2)$
END PLOT
BEGIN PLOT /MC_EIC_DIS/x
Title=Fiducial cross section against $x$
XLabel=$\log_{10} x$
END PLOT
BEGIN PLOT /MC_EIC_DIS/y
Title=Fiducial cross section against $y$
XLabel=$y$
END PLOT
BEGIN PLOT /MC_EIC_DIS/W
Title=Fiducial cross section against $W$
XLabel=$W$ [GeV]
END PLOT
BEGIN PLOT /MC_EIC_DIS/cells
Title=Fiducial cross section in $x$ and $Q^2$
XLabel=$\log_{10} x$
YLabel=$\log_{10}(Q^2/\mathrm{GeV}^2)$
END PLOT
BEGIN PLOT /MC_EIC_DIS/eta_e
Title=Scattered electron (hadron beam along $+z$)
XLabel=$\eta_e$
END PLOT
BEGIN PLOT /MC_EIC_DIS/E_e
Title=Scattered electron
XLabel=$E_e$ [GeV]
END PLOT
BEGIN PLOT /MC_EIC_DIS/n_charged
Title=Charged particles besides the scattered electron
XLabel=$n_\mathrm{ch}$
END PLOT
BEGIN PLOT /MC_EIC_DIS/eta_charged
Title=Charged particles (hadron beam along $+z$)
XLabel=$\eta$
YLabel=particles $\times\,\sigma$ per bin [nb]
END PLOT
BEGIN PLOT /MC_EIC_DIS/imbalance
Title=Four-momentum imbalance
XLabel=$\log_{10}(|\sum p_\mathrm{in}-\sum p_\mathrm{out}|/\sqrt{s})$
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_DIS/x_ratio
Title=$x$ of the scattered electron over the recorded parton momentum fraction
XLabel=$x_e/x_\mathrm{recorded}$
LogY=1
END PLOT
BEGIN PLOT /MC_EIC_DIS/q2_ratio
Title=$Q^2$ of the scattered electron over the recorded scale squared
XLabel=$Q^2_e/\mu^2_\mathrm{recorded}$
LogY=1
END PLOT
