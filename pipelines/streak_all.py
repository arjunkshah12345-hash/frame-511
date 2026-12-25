"""Streak test on every unflagged CuDiDi candidate. out: data/fxt/streak_golden.jsonl (resumable).
Rule (fixed beforehand, same as streak.py): >=3 events in same ccd/frame/node/exact chipy row, 0.3-7 keV.
Radius from off-axis angle: 1+10*(th/10)^2 clipped to 3..12 arcsec."""
import sys,os; sys.path.insert(0,'pipelines')
import csv,json,io,numpy as np
from collections import Counter,defaultdict
from multiprocessing import Pool
from astropy.io import fits
from astropy.wcs import WCS
from scipy.stats import poisson
from fxt_scan import fetch
FL=['non_unique','snr_match','extended_fov','readout_streak','edge_affected','bkg_correlated']
def one(a):
    o,L=a
    try:
        raw,n=fetch(o)
        if raw is None: return [dict(obsid=o,err=n)]
        h=fits.open(io.BytesIO(raw)); H=h['EVENTS'].header; q=h['EVENTS'].data; q=q[(q['energy']>300)&(q['energy']<7000)&np.isfinite(q['x'])]
        if len(q)>8e6: return [dict(obsid=o,err='big')]
        c=[k for k in range(1,80) if H.get(f'TTYPE{k}')=='x'][0]; sc=abs(H[f'TCDLT{c}'])*3600
        w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[H[f'TCRVL{c}'],H[f'TCRVL{c+1}']]; w.wcs.crpix=[H[f'TCRPX{c}'],H[f'TCRPX{c+1}']]; w.wcs.cdelt=[H[f'TCDLT{c}'],H[f'TCDLT{c+1}']]
        X0,Y0=w.all_world2pix(H['RA_PNT'],H['DEC_PNT'],1); key=(q['ccd_id'].astype(np.int64)*4+q['node_id'])*1100+q['chipy']; key=key*(int(q['expno'].max())+1)+q['expno']
        _,inv,cnt=np.unique(key,return_inverse=True,return_counts=True); S=cnt[inv]>=3; out=[]
        for z in L:
            X,Y=w.all_world2pix(float(z['RA']),float(z['DEC']),1); r=np.hypot(q['x']-X,q['y']-Y)*sc; th=float(np.hypot(X-X0,Y-Y0)*sc/60); R=float(np.clip(1+10*(th/10)**2,3,12))
            s=r<R; an=(r>2.5*R)&(r<6*R); a=R*R/((6*R)**2-(2.5*R)**2); k=int((s&~S).sum()); mu=float((an&~S).sum()*a); cc=Counter(q['ccd_id'][s].tolist()).most_common(1)
            out.append(dict(name=z['CANDIDATE'],obsid=o,ra=z['RA'],dec=z['DEC'],ccd=cc[0][0] if cc else -1,th=round(th,2),R=round(R,1),N=int(s.sum()),bkg=round(float(an.sum()*a),2),frames=len(set(q['expno'][s].tolist())),streak=int((s&S).sum()),left=k,leftbkg=round(mu,2),p=float(poisson.sf(k-1,mu)),p0=float(poisson.sf(int(s.sum())-1,float(an.sum()*a))),mode=H.get('READMODE'),timedel=H.get('TIMEDEL'),medE=float(np.median(q['energy'][s])) if s.any() else 0))
        return out
    except Exception as e: return [dict(obsid=o,err='EXC '+repr(e)[:120])]
if __name__=='__main__':
    out='data/fxt/streak_golden.jsonl'; B=defaultdict(list)
    for z in csv.DictReader(open('data/fxt/zen/cat.csv')):
        if not any(z[k]=='True' for k in FL): B[z['OBSID']].append(z)
    done={json.loads(l)['obsid'] for l in open(out) if '"err"' not in l} if os.path.exists(out) else set()
    J=[(o,L) for o,L in B.items() if o not in done]; Q={o:i for i,o in enumerate(json.load(open('data/fxt/golden_order.json')))}; J.sort(key=lambda a:Q.get(a[0],9999)); print('events',sum(map(len,B.values())),'obs',len(B),'todo',len(J),flush=True)
    with Pool(6) as p, open(out,'a') as f:
        for i,r in enumerate(p.imap_unordered(one,J)):
            for x in r: f.write(json.dumps(x)+'\n')
            f.flush()
            if i%50==49: print(i+1,flush=True)
    print('done',flush=True)
