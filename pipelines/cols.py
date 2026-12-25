import sys; sys.path.insert(0,'pipelines')
import numpy as np,io
from collections import Counter
from astropy.io import fits
from astropy.wcs import WCS
from fxt_scan import fetch
J=[('XRT161125','19310',36.71489,-1.08317),('XT161125','19310',36.81009,-1.00608),('XT160625','18131',56.77512,-36.77710),('XT181213b','21990',54.45010,11.06369),('XRT200515*','23022',77.8217,-67.4322)]
E={};C={}
for n,o,ra,de in J:
    if o not in E:
        raw,_=fetch(o); h=fits.open(io.BytesIO(raw)); E[o]=(h['EVENTS'].header,h['EVENTS'].data[h['EVENTS'].data['ccd_id']==8])
    H,q=E[o]; q=q[(q['energy']>300)&(q['energy']<7000)]
    c=[k for k in range(1,80) if H.get(f'TTYPE{k}')=='x'][0]; sc=abs(H[f'TCDLT{c}'])*3600
    w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[H[f'TCRVL{c}'],H[f'TCRVL{c+1}']]; w.wcs.crpix=[H[f'TCRPX{c}'],H[f'TCRPX{c+1}']]; w.wcs.cdelt=[H[f'TCDLT{c}'],H[f'TCDLT{c+1}']]
    X,Y=w.all_world2pix(ra,de,1); K=Counter(zip(q['expno'].tolist(),q['chipy'].tolist())); S=np.array([K[a]>=3 for a in zip(q['expno'].tolist(),q['chipy'].tolist())])
    r=np.hypot(q['x']-X,q['y']-Y)*sc; m=(r<18)&S; C[n]=(Counter(q['chipx'][m].tolist()),o); med=np.median(q['chipx'][r<18]); print(n,o,'median col',med,'streak cols near src',sorted(C[n][0].items()))
    P=Counter(q['chipx'][S].tolist()); T=[k for k,v in P.most_common(25)]; C[n]+=(P,)
# column recurrence test: col histograms of streak events, obs A vs B, vs shifting B by 1..15 columns
def sc_(A,B,s): return sum(v*B.get(k+s,0) for k,v in A.items())
ob={C[n][1]:C[n][2] for n in C}; ks=list(ob)
for i in range(len(ks)):
    for j in range(i+1,len(ks)):
        v=[sc_(ob[ks[i]],ob[ks[j]],s) for s in range(-30,31)]; b=np.array(v[:30]+v[31:]); print(ks[i],ks[j],'overlap at zero shift',v[30],'other shifts mean %.0f sd %.0f max %d -> %.1f sigma'%(b.mean(),b.std(),b.max(),(v[30]-b.mean())/b.std()))
