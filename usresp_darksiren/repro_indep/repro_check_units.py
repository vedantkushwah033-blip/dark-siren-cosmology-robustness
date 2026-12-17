"""Unit checks of the independent components against scipy.stats (run: python3 -I repro_indep/repro_check_units.py from usresp_darksiren/)."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, indep as I
from scipy import stats
rng=np.random.default_rng(1)
# density vs scipy truncnorm
s=64.0; H=np.linspace(55,85,7); d=np.array([60.,150.,260.])
mine=I.comp_logdens(d,0.04,H,s)
mu=I.CLIGHT*0.04/H
ref=np.array([[stats.truncnorm.logpdf(x,a=-m/s,b=np.inf,loc=m,scale=s) for m in mu] for x in d])
print('sample values',mine[0,:2],ref[0,:2])
print('density max abs diff',np.abs(mine-ref).max())
# PIT vs truncnorm cdf
th=70.0; s=64.0; x=np.abs(rng.normal(I.CLIGHT*0.02/th,s,5))
u=I.pit_values(x,th,s); ref=sum(w*stats.truncnorm.cdf(x,a=-I.CLIGHT*z/th/s,b=np.inf,loc=I.CLIGHT*z/th,scale=s) for w,z in zip(I.HOSTW,I.HOSTZ))
print('PIT max abs diff',np.abs(u-ref).max())
# KS and CvM vs scipy
u=rng.random(37); print('KS diff',abs(I.ks_stat(u)-stats.ks_1samp(u,stats.uniform.cdf).statistic),'CvM diff',abs(I.cvm_stat(u)-stats.cramervonmises(u,'uniform').statistic))
# quantile vs analytic: standard normal posterior
G=np.linspace(-6,6,4001); q=I.quantiles_from_loglik(-0.5*G**2,G,np.array([.025,.975])); print('quantile err',np.abs(q-np.array([-1.95996,1.95996])).max())
