"""Could a genuine single-frame flash fake the row test? For each event: per-frame row/col structure, frame-level context
across the rest of the chip, and Monte Carlo: same N photons per frame, positions drawn from a 2-D Gaussian matched to the observed spread."""
import sys; sys.path.insert(0,'pipelines')
import io,numpy as np
from collections import Counter
from astropy.io import fits
from astropy.wcs import WCS
from fxt_scan import fetch
J=[('XRT161125','19310',36.71489,-1.08317)]
import json
W={'XT 160625','XT 161125','XT 181213b','XT 071113','XT 080114','XT 040916','XT 150429','XT 111205a'}
seen=set()
for l in open('data/fxt/streak_golden.jsonl'):
    r=json.loads(l)
    if r.get('name') in W and r['name'] not in seen: seen.add(r['name']); J.append((r['name'],r['obsid'],float(r['ra']),float(r['dec'])))
rng=np.random.default_rng(1)
def st(f,y): return sum(v for v in Counter(zip(f,y)).values() if v>=3)
for n,o,ra,de in J:
    raw,_=fetch(o); h=fits.open(io.BytesIO(raw)); H=h['EVENTS'].header; q=h['EVENTS'].data; q=q[(q['energy']>300)&(q['energy']<7000)]
    c=[k for k in range(1,80) if H.get(f'TTYPE{k}')=='x'][0]; sc=abs(H[f'TCDLT{c}'])*3600
    w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[H[f'TCRVL{c}'],H[f'TCRVL{c+1}']]; w.wcs.crpix=[H[f'TCRPX{c}'],H[f'TCRPX{c+1}']]; w.wcs.cdelt=[H[f'TCDLT{c}'],H[f'TCDLT{c+1}']]
    X,Y=w.all_world2pix(ra,de,1); r=np.hypot(q['x']-X,q['y']-Y)*sc; s=q[r<12]; ccd=Counter(s['ccd_id'].tolist()).most_common(1)[0][0]; s=s[s['ccd_id']==ccd]; Q=q[q['ccd_id']==ccd]
    F=Counter(s['expno'].tolist()); top=F.most_common(3); print(f'\n{n} obs {o} ccd {ccd} N12={len(s)} frames {len(F)} top {top}')
    f0,k0=top[0]; m=s[s['expno']==f0]; print('  top frame rows',sorted(Counter(m['chipy'].tolist()).items()),'cols',sorted(Counter(m['chipx'].tolist()).items()),'medE',np.median(m['energy']))
    al=Q[Q['expno']==f0]; per=np.bincount(Q['expno']); per=per[per>0]; out=Counter(al['chipy'].tolist()); print('  chip total in frame',len(al),'median per frame',np.median(per),'| outside 12":',len(al)-k0)
    # MC only on multi-photon frames
    g=[f for f,v in F.items() if v>=3]
    if not g: print('  no frame with 3+'); continue
    M=[s[s['expno']==f] for f in g]; ob=sum(st(a['expno'].tolist(),a['chipy'].tolist()) for a in M); oc=sum(st(a['expno'].tolist(),a['chipx'].tolist()) for a in M)
    big=max(M,key=len); sg=max(.6,np.sqrt((np.var(big['chipx'])+np.var(big['chipy']))/2)); mc=[]
    for _ in range(5000):
        mc.append(sum(st([0]*len(a),np.rint(rng.normal(0,sg,len(a))).astype(int).tolist()) for a in M))
    mc=np.array(mc); print(f'  frames3+ {len(g)} in-row {ob} in-col {oc} sdx {np.std(big["chipx"]):.1f} sdy {np.std(big["chipy"]):.1f} px; MC in-row mean {mc.mean():.1f}, P(>=obs) {(mc>=ob).mean():.4f}')
