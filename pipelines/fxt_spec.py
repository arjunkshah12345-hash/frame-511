import sys,numpy as np,warnings; warnings.filterwarnings('ignore')
sys.path.insert(0,'pipelines'); from fxt_scan import load
from astropy.io import fits; from astropy.wcs import WCS; from astropy.cosmology import Planck18 as C
from scipy.special import gammaln
d,H,sc,W=load(open('data/fxt/evt/30892.fits','rb').read(),'x'); w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[W[0],W[3]]; w.wcs.crpix=[W[1],W[4]]; w.wcs.cdelt=[W[2],W[5]]
X,Y=w.all_world2pix([[192.74227,-6.56878]],1)[0]; r=np.hypot(d['x']-X,d['y']-Y)*sc; T=d['t']-d['t'][d['ccd']==6][0]
q=(r<12)&(T>4800)&(T<6500); t=T[q];E=d['E'][q]; bk=(r>30)&(r<120)&(d['ccd']==6); bE=d['E'][bk]; ba=144/(120**2-900)*1700/T.max(); print('n',q.sum(),'bkg expected',bk.sum()*ba)
print('T5,T50,T95',np.percentile(t,[5,50,95]),'first 10 gaps',np.round(np.diff(t)[:10],1)); 
for a,b in((4800,5040),(5040,5500),(5500,6500)): m=(t>=a)&(t<b); print(a,b,m.sum(),'medE',np.median(E[m]))
from scipy.stats import ks_2samp,mannwhitneyu
print('early/late energy MWU p',mannwhitneyu(E[t<np.median(t)],E[t>=np.median(t)]).pvalue)
A=fits.open('../ext_blackhole/repo/data/raw/aciss_aimpt_cy26.arf')['SPECRESP'].data; e=(A['ENERG_LO']+A['ENERG_HI'])/2; de=A['ENERG_HI']-A['ENERG_LO']; ar=A['SPECRESP']
# FI chip: crude; use BI ARF above 1.2 keV only for the fit; absorption sigma approx
sig=lambda e: 2.3e-22*np.clip(e,.1,None)**-2.6
edges=np.array([1.2,1.6,2,2.5,3,4,5,7]); n=np.histogram(E/1e3,edges)[0]; B=np.histogram(bE/1e3,edges)[0]*ba; print('spec',n,np.round(B,2))
res=[]
for G in np.arange(-1,4.01,.05):
  for nh in [2.5e20]+list(np.linspace(1e21,3e22,30)):
    f=e**-G*np.exp(-nh*sig(e)); m=np.array([(f*ar*de)[(e>=a)&(e<b)].sum() for a,b in zip(edges[:-1],edges[1:])])
    K=max((n-B).sum()/m.sum(),1e-9); mu=K*m+B; c=2*(mu-n*np.log(mu)).sum(); band=(e>.5)&(e<7); hb=(e>2)&(e<7); res.append((c,G,nh,K*(f*e*de)[band].sum()*1.602e-9,K*(f*e*de)[hb].sum()*1.602e-9))
R=np.array(res); g=R[R[:,2]==2.5e20]; b=g[g[:,0].argmin()]; ok=g[g[:,0]<b[0]+1]; print('Gamma (Gal NH)',b[1],ok[:,1].min(),ok[:,1].max(),'fluence .5-7',b[3],'2-7',b[4]); print('best free NH',R[R[:,0].argmin()])
F=b[3]; print('mean flux over 800s',F/800/.9)
for z in(.1,.5,.96,2): print(z,'Eiso %.1e Lmean %.1e'%(4*np.pi*C.luminosity_distance(z).to('cm').value**2*F/(1+z),4*np.pi*C.luminosity_distance(z).to('cm').value**2*F/800))
