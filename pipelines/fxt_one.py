import sys,os,numpy as np; sys.path.insert(0,'pipelines')
from fxt_scan import fetch,load,sky
from astropy.wcs import WCS
ra,dec,R=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); t0,t1=float(sys.argv[4]),float(sys.argv[5]); main=sys.argv[6]
for o in sys.argv[6:]:
    f=f'data/fxt/evt/{o}.fits'
    if not os.path.exists(f): raw,n=fetch(o); open(f,'wb').write(raw)
    d,H,sc,W=load(open(f,'rb').read(),o); w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[W[0],W[3]]; w.wcs.crpix=[W[1],W[4]]; w.wcs.cdelt=[W[2],W[5]]
    X,Y=w.all_world2pix([[ra,dec]],1)[0]; dx=(d['x']-X)*sc; dy=(d['y']-Y)*sc; r=np.hypot(dx,dy); s=r<R; b=(r>2*R+3)&(r<5*R+10); a=R**2/((5*R+10)**2-(2*R+3)**2)
    th=np.hypot(*(w.all_world2pix([[H['RA_PNT'],H['DEC_PNT']]],1)[0]-np.array([X,Y])))*sc/60
    print(f"{o} {H['DATE-OBS']} exp {H['EXPOSURE']:.0f} off-axis {th:.2f}' roll {H['ROLL_PNT']:.0f} src {s.sum()} bkg {b.sum()*a:.2f} chips {np.unique(d['ccd'][s|b])}")
    if o==main:
        T=d['t']-H['TSTART']; T=d['t']-d['t'][d['ccd']==np.bincount(d['ccd'][s]).argmax()][0]; q=s&(T>=t0)&(T<=t1); ch=d['ccd']==np.bincount(d['ccd'][s]).argmax()
        print(' burst photons',q.sum(),'annulus in burst window',((b)&(T>=t0)&(T<=t1)).sum(),'expected',b.sum()*(t1-t0)/T.max())
        bins=np.arange(0,T.max()+500,500); print(' chip rate/500s (excl src)',np.histogram(T[ch&~s],bins)[0].tolist())
        near=r<60; q2=near&(T>=t0)&(T<=t1); cen=np.array([np.median(dx[q]),np.median(dy[q])]); rr=np.hypot(dx[q2]-cen[0],dy[q2]-cen[1]); print(' radii of all burst-window photons within 60":',np.round(np.sort(rr),1).tolist())
        cr=[dx[q].mean(),dy[q].mean()]; A=sky(X+cr[0]/sc,Y+cr[1]/sc,W); print(' centroid %.5f %.5f'%(A[0][0],A[1][0]),'err',np.round([dx[q].std()/q.sum()**.5,dy[q].std()/q.sum()**.5],2),'std',np.round([dx[q].std(),dy[q].std()],2))
        print(' frames: unique times',len(set(np.round(d['t'][q],2))),'of',q.sum(),'unique chip px',len(set(zip(d['cx'][q],d['cy'][q]))))
        z=(d['E'][q]); print(' counts .5-1.2,1.2-2,2-4,4-7',np.histogram(z,[500,1200,2000,4000,7000])[0])
