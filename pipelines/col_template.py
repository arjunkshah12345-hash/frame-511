"""Do an event's burst-frame photons fall on S4 streak columns defined by OTHER observations only?
Template: columns of row-test events (>=3 same frame/node/row) in the other obsids, whole chip. Null: shift event columns by +-1..30."""
import sys; sys.path.insert(0,'pipelines')
import io,numpy as np
from collections import Counter
from astropy.io import fits
from fxt_scan import fetch
def load(o,ccd):
    h=fits.open(io.BytesIO(fetch(o)[0])); q=h['EVENTS'].data; return q[(q['energy']>300)&(q['energy']<7000)&(q['ccd_id']==ccd)]
O=['19310','18131','21990','23022','7921']; Q={o:load(o,8) for o in O}; T={}
for o,q in Q.items():
    K=Counter(zip(q['expno'].tolist(),q['node_id'].tolist(),q['chipy'].tolist())); S=np.array([K[a]>=3 for a in zip(q['expno'].tolist(),q['node_id'].tolist(),q['chipy'].tolist())])
    T[o]=np.bincount(q['chipx'][S],minlength=1100).astype(float); print(o,'streak events',int(S.sum()),'top cols',np.argsort(-T[o])[:12])
E=[('XRT161125','19310',{235,92,1214},(565,640)),('XT160625','18131',{511},(560,595)),('XT181213b','21990',{9479},(560,595)),('XT161125','19310',{611},(385,433))]
for n,o,fr,(a,b) in E:
    q=Q[o]; m=np.isin(q['expno'],list(fr))&(q['chipx']>=a)&(q['chipx']<=b); x=q['chipx'][m].astype(int)
    t=sum(T[k]/T[k].sum() for k in O if k!=o); t/=t.sum()
    v=np.array([t[x+s].sum() for s in range(-30,31)]); z=v[30]; b0=np.delete(v,30)
    # hit = column among top-quartile-of-local template
    loc=t[a-30:b+31]; th=np.quantile(loc,.75); hit=[(t[x+s]>=th).sum() for s in range(-30,31)]
    print(n,'photons',len(x),'template score %.3f vs shifts mean %.3f max %.3f (rank %d/61)'%(z,b0.mean(),b0.max(),1+(b0>=z).sum()),'| on top-25%% columns: %d/%d, shifts mean %.1f max %d'%(hit[30],len(x),np.mean(np.delete(hit,30)),max(np.delete(hit,30))))
for o,ccd,f in (('8129',2,412),('9380',0,2566)):
    q=load(o,ccd); q=q[q['expno']==f]; print(o,'frame',f,sorted(zip(q['chipy'].tolist(),q['chipx'].tolist(),q['energy'].astype(int).tolist(),q['grade'].tolist())))
