"""streak test: usage streak.py 'name:obsid:ra:dec:R' ... ; streak event = shares (ccd,expno,chipy) row, same node, with >=2 other events (rows: single frame)"""
import sys; sys.path.insert(0,'pipelines')
import numpy as np,io
from collections import Counter
from astropy.io import fits
from astropy.wcs import WCS
from scipy.stats import poisson
from fxt_scan import fetch
def run(name,o,ra,dec,R):
    raw,n=fetch(o)
    if raw is None: return print(name,o,'FETCH',n)
    h=fits.open(io.BytesIO(raw)); e=h['EVENTS']; H=e.header; q=e.data; q=q[(q['energy']>300)&(q['energy']<7000)&np.isfinite(q['x'])]
    c=[k for k in range(1,80) if H.get(f'TTYPE{k}')=='x'][0]; sc=abs(H[f'TCDLT{c}'])*3600
    w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[H[f'TCRVL{c}'],H[f'TCRVL{c+1}']]; w.wcs.crpix=[H[f'TCRPX{c}'],H[f'TCRPX{c+1}']]; w.wcs.cdelt=[H[f'TCDLT{c}'],H[f'TCDLT{c+1}']]
    X,Y=[float(v) for v in w.all_world2pix(ra,dec,1)]; r=np.hypot(q['x']-X,q['y']-Y)*sc
    key=list(zip(q['ccd_id'].tolist(),q['expno'].tolist(),q['node_id'].tolist(),q['chipy'].tolist())); C=Counter(key); S=np.array([C[k]>=3 for k in key])
    s=r<R; an=(r>2.5*R)&(r<6*R); ccd=Counter(q['ccd_id'][s].tolist()).most_common(1); a=R*R/((6*R)**2-(2.5*R)**2); k=(s&~S).sum(); mu=(an&~S).sum()*a
    k0=s.sum(); mu0=an.sum()*a
    print(f"{name} obs{o} ccd{ccd} N={k0} (bkg {mu0:.1f}) frames={len(set(q['expno'][s].tolist()))} streak={int((s&S).sum())} | destreaked N={k} bkg={mu:.1f} p={poisson.sf(k-1,mu):.1e} | chip streak frac {S[q['ccd_id']==ccd[0][0]].mean() if ccd else 0:.3f}",flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]: n,o,ra,d,R=a.split(':'); run(n,o,float(ra),float(d),float(R))
