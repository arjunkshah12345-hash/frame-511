import sys; sys.path.insert(0,'pipelines')
import numpy as np,io,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from collections import Counter
from astropy.io import fits
from astropy.wcs import WCS
from fxt_scan import fetch
J=[('XRT 161125 (Quirola-Vásquez+23), obs 19310','19310',36.71489,-1.08317,8),('XT 160625 (CuDiDi), obs 18131','18131',56.77512,-36.77710,8),('Control: XRT 170901, obs 20635','20635',356.26437,-42.64494,2)]
cols=[567,571,577,581,583,585,590,603,606,612]
fig,ax=plt.subplots(1,3,figsize=(13,4.6),layout='constrained')
for a,(n,o,ra,de,ccd) in zip(ax,J):
    raw,_=fetch(o); h=fits.open(io.BytesIO(raw)); H=h['EVENTS'].header; q=h['EVENTS'].data; q=q[(q['ccd_id']==ccd)&(q['energy']>300)&(q['energy']<7000)]
    c=[k for k in range(1,80) if H.get(f'TTYPE{k}')=='x'][0]; sc=abs(H[f'TCDLT{c}'])*3600
    w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[H[f'TCRVL{c}'],H[f'TCRVL{c+1}']]; w.wcs.crpix=[H[f'TCRPX{c}'],H[f'TCRPX{c+1}']]; w.wcs.cdelt=[H[f'TCDLT{c}'],H[f'TCDLT{c+1}']]
    X,Y=w.all_world2pix(ra,de,1); r=np.hypot(q['x']-X,q['y']-Y)*sc; s=q[r<18]; K=Counter(zip(s['expno'].tolist(),s['chipy'].tolist())); S=np.array([K[k]>=3 for k in zip(s['expno'].tolist(),s['chipy'].tolist())])
    if ccd==8:
        for v in cols: a.axvline(v,color='#d9d9d9',lw=1,zorder=0)
    a.scatter(s['chipx'][~S],s['chipy'][~S],s=26,facecolor='none',edgecolor='#444',label=f'other photons ({(~S).sum()})'); 
    if S.any(): a.scatter(s['chipx'][S],s['chipy'][S],s=30,color='#d1495b',label=f'3+ in one row of one readout ({S.sum()})')
    a.set_title(n,fontsize=10.5); a.set_xlabel('detector column'); a.legend(fontsize=8,loc='upper left'); a.margins(y=.18)
    print(n,len(s),S.sum())
ax[0].set_ylabel('detector row'); fig.suptitle('Photons within 18″ of each event. Grey lines: the same ten columns in both S4 panels',fontsize=11)
fig.savefig('streak_fig.png',dpi=130)
