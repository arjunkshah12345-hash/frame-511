"""WD 1603+492: fixed ZTF-r template against TESS FFI cutouts (7 sectors). No phase/frequency fitting for the score."""
import json,glob,warnings
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from wd1603_predict import ROOT,read_band,fit,design
warnings.filterwarnings('ignore')
F0=1.24550725; RA,DE=241.15559313,49.13595903; SIG=0.85
coef=fit(read_band('r'),F0,2)[0]; coefg=fit(read_band('g'),F0,2)[0]
def tmpl(t,f,c=coef):  # fractional flux
    return -0.4*np.log(10)*(design(t,f,2)[:,1:]@c[1:])
def load(p):
    h=fits.open(p); d=h[1].data; q=d['QUALITY']==0
    t=d['TIME'][q]; fl=d['FLUX'][q].astype(float); ok=np.isfinite(t)&(np.nanmedian(fl,axis=(1,2))>0)
    t=t[ok]; fl=fl[ok]; w=WCS(h[2].header)
    x,y=w.all_world2pix(RA,DE,0)
    # BTJD is barycentric at cutout centre; HJD-2459600 (UTC)
    tt=t+2457000-2459600-69.184/86400
    sky=np.median(fl,axis=(1,2)); good=sky<np.median(sky)+3*1.4826*np.median(abs(sky-np.median(sky)))
    tt,fl=tt[good],fl[good]
    b=np.floor(tt*24); u,i,n=np.unique(b,return_inverse=True,return_counts=True)
    T=np.bincount(i,tt)/n; C=np.zeros((len(u),)+fl.shape[1:]); np.add.at(C,i,fl); C/=n[:,None,None]
    k=n>=0.5*np.median(n); return T[k],C[k],w,float(x),float(y)
def basis(T,C,x,y,npc=4,order=3):
    cols=[]; seg=np.cumsum(np.r_[0,np.diff(T)>0.75])
    for s in np.unique(seg):
        m=seg==s; 
        z=np.zeros(len(T)); z[m]=2*(T[m]-T[m].mean())/max(np.ptp(T[m]),1e-3)
        o=order if np.ptp(T[m])>6 else 1
        if m.sum()<10: o=0
        for k in range(o+1): cols.append(np.where(m,z**k,0))
    P=np.array(cols).T; yy,xx=np.mgrid[:C.shape[1],:C.shape[2]]
    far=np.hypot(xx-x,yy-y)>3
    R=C[:,far]; R=R-P@np.linalg.lstsq(P,R,rcond=None)[0]; R/=R.std(0)+1e-9
    U=np.linalg.svd(R,full_matrices=False)[0][:,:npc]
    return np.linalg.qr(np.c_[P,U])[0]
def clip(r):
    s=1.4826*np.median(abs(r-np.median(r))); return abs(r-np.median(r))<5*s
def psf(shape,x,y):
    yy,xx=np.mgrid[:shape[0],:shape[1]]; g=np.exp(-((xx-x)**2+(yy-y)**2)/2/SIG**2); return g/g.sum()
def main():
    S=[]
    for p in sorted(glob.glob(str(ROOT/'data/w16_tess/s*/*.fits'))):
        T,C,w,x,y=load(p); Q=basis(T,C,x,y); f=C.reshape(len(T),-1); r=f-Q@(Q.T@f)
        S.append(dict(name=p.split('tess-')[1][:5],T=T,Q=Q,r=r,w=w,x=x,y=y,shape=C.shape[1:]))
    def lc(s,dx=0,dy=0):
        g=psf(s['shape'],s['x']+dx,s['y']+dy).ravel(); c=(abs(np.arange(len(g))//s['shape'][1]-s['y']-dy)<3)&(abs(np.arange(len(g))%s['shape'][1]-s['x']-dx)<3)
        A=np.c_[g[c],np.ones(c.sum())]; return (np.linalg.pinv(A)@s['r'][:,c].T)[0]
    def gain(s,v,f,c=coef,dt=0):
        m=tmpl(s['T']+dt,f,c); m=m-s['Q']@(s['Q'].T@m); k=s['k']; m=m[k]; v=v[k]
        a=m@v/(m@m); e=np.std(v-a*m)/np.sqrt(m@m); return a,e
    for s in S: s['v']=lc(s); s['k']=clip(s['v'])
    def stack(f,c=coef,dt=0):
        ae=np.array([gain(s,s['v'],f,c,dt) for s in S]); W=ae[:,1]**-2; return (ae[:,0]*W).sum()/W.sum(),W.sum()**-.5,ae
    a,e,ae=stack(F0); exp=10**(-0.4*(17.768-20.44))
    out=dict(expected_flux_eps=exp,gain=a,white_err=e,white_z=a/e,ratio=a/exp,sectors={s['name']:[float(q[0]),float(q[1]),len(s['T'])] for s,q in zip(S,ae)})
    fr=np.arange(0.4,5,0.0137); fr=fr[(abs(fr-F0)>.06)&(abs(2*fr-F0)>.06)&(abs(fr-2*F0)>.06)]
    rng=np.random.default_rng(1); z=[]
    for f in fr:
        for dt in rng.uniform(0,1/f,3): q=stack(f,dt=dt); z.append(q[0]/q[1])
    z=np.array(z); lo=np.repeat(fr,3)<2.5
    out['null']=dict(n=len(z),std=z.std(),std_lowf=z[lo].std(),max=z.max(),max_abs=abs(z).max()); out['calibrated_z']=a/e/z[lo].std()
    sh=np.linspace(-.5,.5,101); zs=[stack(F0,dt=h/F0) for h in sh]; zs=[q[0]/q[1] for q in zs]; i=int(np.argmax(zs)); out['phase_diag']=dict(best_shift=sh[i],z=zs[i])
    # blind free-phase periodogram (common phase, 1 harmonic)
    g=np.arange(0.4,5,0.0004); pw=np.zeros(len(g)); 
    M=np.zeros((len(g),2,2)); B=np.zeros((len(g),2)); Ms=[]
    for s in S:
        sg=np.std(s['v'][s['k']]); t=s['T'][s['k']]; v=s['v'][s['k']]/sg; Q=s['Q'][s['k']]
        for j in range(0,len(g),500):
            ph=2*np.pi*g[j:j+500,None]*t; X=np.stack([np.cos(ph),np.sin(ph)],1); X=X-(X@Q)@Q.T; X/=sg
            M[j:j+500]+=X@X.transpose(0,2,1); B[j:j+500]+=X@v
    pw=np.einsum('ni,ni->n',B,np.linalg.solve(M,B[...,None])[...,0]); o=np.argsort(pw)[::-1]; top=[]
    for q in o:
        if all(abs(g[q]-t[0])>.03 for t in top): top.append((float(g[q]),float(pw[q])))
        if len(top)==6: break
    out['blind_top']=top; near=abs(g-F0)<.003; out['blind_near_F0']=[float(g[near][pw[near].argmax()]),float(pw[near].max())]
    # alternatives at own ZTF refit
    out['alts']={}
    for n,f in dict(half=F0/2,minus=F0-1.002738,plus=F0+1.002738,minus1=F0-1,plus1=F0+1).items():
        c=fit(read_band('r'),f,2)[0]; q=stack(f,c); out['alts'][n]=q[0]/q[1]
    # sky map
    o=np.arange(-63,64,7.); mp=np.zeros((len(o),len(o)))
    for iy,n in enumerate(o):
        for ix,ea in enumerate(o):
            num=den=0
            for s in S:
                X,Y=s['w'].all_world2pix(RA+ea/3600/np.cos(np.radians(DE)),DE+n/3600,0); aa,ee=gain(s,lc(s,X-s['x'],Y-s['y']),F0); num+=aa/ee**2; den+=1/ee**2
            mp[iy,ix]=num/den**.5
    iy,ix=np.unravel_index(mp.argmax(),mp.shape); out['map']=dict(peak_z=mp.max(),east=o[ix],north=o[iy],target=mp[9,9],grid=mp.round(1).tolist())
    json.dump(out,open(ROOT/'data/w16tess.json','w'),indent=1,default=float)
    for k,v in out.items(): 
        if k!='map': print(k,v)
    print('map',{k:v for k,v in out['map'].items() if k!='grid'}); print(mp[::-1,:].round(0).astype(int))
main()
