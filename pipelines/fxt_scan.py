"""Space-time burst scan of Chandra ACIS evt2. usage: fxt_scan.py out.jsonl obsid|@list ...
For each photon (0.5-7 keV): count photons inside the local PSF radius in windows starting at it; compare with
max(source rate outside the window, annulus background) scaled by the chip's own light curve."""
import sys,os,json,re,io,time,gzip,urllib.request,warnings,numpy as np
from multiprocessing import Pool
warnings.filterwarnings('ignore')
from astropy.io import fits
from scipy.stats import poisson
import numba as nb
WIN=np.array([30.,100.,300.,1000.,3000.,10000.,25000.])
def fetch(o):
    b=f'https://cxc.cfa.harvard.edu/cdaftp/byobsid/{o[-1]}/{o}/primary/'
    for k in range(4):
        try:
            h=urllib.request.urlopen(b,timeout=60).read().decode(); n=re.findall(r'acisf\d+(?:_\d+)?N\d+_evt2\.fits\.gz',h)
            if not n: return None,'noevt'
            return gzip.decompress(urllib.request.urlopen(b+n[0],timeout=300).read()),n[0]
        except Exception as e: err=repr(e)[:90]; time.sleep(3*(k+1))
    return None,err
@nb.njit(cache=True)
def grid(x,y,cs,nx,ny):
    n=len(x); c=np.empty(n,nb.int64)
    for i in range(n): c[i]=int(x[i]/cs)*ny+int(y[i]/cs)
    o=np.argsort(c,kind='mergesort'); st=np.zeros(nx*ny+1,nb.int64)
    for i in range(n): st[c[i]+1]+=1
    for i in range(nx*ny): st[i+1]+=st[i]
    return o,st
@nb.njit(cache=True)
def scan(x,y,t,px,r,o,st,cs,nx,ny,cum,tb0,dtb,win,minn):
    # cum: cumulative chip-normalised light curve (fraction of background) on bins dtb
    n=len(x); nw=len(win); out=np.zeros((n,5)); tot=np.zeros(n,nb.int32); bg=np.zeros(n)
    buf=np.empty(200000,nb.int64)
    def_tmax=len(cum)-1
    for i in range(n):
        R=r[i]; R1=2*R+1; R2=4*R+3; m=0; b=0; k=int(R2/cs)+1; cx=int(x[i]/cs); cy=int(y[i]/cs)
        for a in range(max(0,cx-k),min(nx,cx+k+1)):
            for c in range(st[a*ny+max(0,cy-k)],st[a*ny+min(ny-1,cy+k)+1]):
                j=o[c]; d=(x[j]-x[i])**2+(y[j]-y[i])**2
                if d<R*R:
                    if m<200000: buf[m]=j; m+=1
                elif d>R1*R1 and d<R2*R2: b+=1
        tot[i]=m; bg[i]=b*R*R/(R2*R2-R1*R1)
        if m<minn: continue
        idx=np.sort(buf[:m])  # t sorted so index order = time order
        p0=np.searchsorted(idx,i); best=0.; 
        for w in range(nw):
            e=p0
            while e<m and t[idx[e]]-t[i]<=win[w]: e+=1
            k2=e-p0
            if k2<minn: continue
            b0=min(def_tmax,max(0,int((t[i]-tb0)/dtb))); b1=min(def_tmax,max(b0+1,int((t[i]+win[w]-tb0)/dtb)+1)); f=cum[b1]-cum[b0]
            f=min(max(f,1e-9),1.0)
            mu=max(bg[i]*f,((m-k2)+0.0)*f/max(1-f,0.02)); mu=max(mu,0.01*f,1e-4)
            if f>0.7: continue
            s=k2*np.log(k2/mu)-(k2-mu) if k2>mu else 0.
            if s>best: best=s; out[i,0]=s; out[i,1]=k2; out[i,2]=mu; out[i,3]=w; out[i,4]=f
    return out,tot,bg
def load(raw,name):
    h=fits.open(io.BytesIO(raw)); e=h['EVENTS']; H=e.header; q=e.data
    c=[k for k in range(1,80) if H.get(f'TTYPE{k}')=='x'][0]; sc=abs(H[f'TCDLT{c}'])*3600
    E=np.asarray(q['energy'],float); m=(E>500)&(E<7000); 
    d=dict(x=np.asarray(q['x'],float)[m],y=np.asarray(q['y'],float)[m],t=np.asarray(q['time'],float)[m],E=E[m],ccd=np.asarray(q['ccd_id'],int)[m],cx=np.asarray(q['chipx'],int)[m],cy=np.asarray(q['chipy'],int)[m])
    s=np.argsort(d['t'],kind='stable'); d={k:v[s] for k,v in d.items()}
    W=(H[f'TCRVL{c}'],H[f'TCRPX{c}'],H[f'TCDLT{c}'],H[f'TCRVL{c+1}'],H[f'TCRPX{c+1}'],H[f'TCDLT{c+1}'])
    return d,H,sc,W
def sky(x,y,W):
    from astropy.wcs import WCS
    w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[W[0],W[3]]; w.wcs.crpix=[W[1],W[4]]; w.wcs.cdelt=[W[2],W[5]]
    return w.all_pix2world(np.atleast_1d(x),np.atleast_1d(y),1)
def search(d,H,sc,W,perm=None,thr=14.):
    """returns candidates and source list"""
    cands=[];srcs=[]; ax,ay=[(np.array([H['RA_PNT']]),np.array([H['DEC_PNT']]))][0]
    from astropy.wcs import WCS
    w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[W[0],W[3]]; w.wcs.crpix=[W[1],W[4]]; w.wcs.cdelt=[W[2],W[5]]
    X0,Y0=[float(v[0]) for v in w.all_world2pix(ax,ay,1)]
    for ccd in np.unique(d['ccd']):
        g=d['ccd']==ccd; 
        if g.sum()<30: continue
        x=d['x'][g]*sc;y=d['y'][g]*sc;t=d['t'][g].copy();E=d['E'][g];cx=d['cx'][g];cy=d['cy'][g]
        if perm is not None:
            p=np.random.default_rng(perm+ccd).permutation(len(t)); t=t[p]; s=np.argsort(t,kind='stable'); x,y,t,E,cx,cy=[v[s] for v in(x,y,t,E,cx,cy)]
        th=np.hypot(x-X0*sc,y-Y0*sc)/60; r=np.maximum(1.5,1.0+10*(th/10)**2); r=np.minimum(r,25)
        x-=x.min()-1;y-=y.min()-1; cs=4.; nx=int(x.max()/cs)+2;ny=int(y.max()/cs)+2
        o,st=grid(x,y,cs,nx,ny); dtb=50.; tb0=t[0]; nb_=int((t[-1]-tb0)/dtb)+1; lc=np.bincount(((t-tb0)/dtb).astype(int),minlength=nb_).astype(float)
        # smooth light curve a little
        lc=np.convolve(np.pad(lc,2,mode='edge'),np.ones(5)/5,'valid') if nb_>5 else lc; cum=np.r_[0,np.cumsum(lc)/lc.sum()]
        out,tot,bg=scan(x,y,t,cx,r,o,st,cs,nx,ny,cum,tb0,dtb,WIN,5)
        used=np.zeros(len(x),bool)
        for i in np.argsort(-out[:,0]):
            if out[i,0]<thr: break
            if used[i]: continue
            dd=np.hypot(x-x[i],y-y[i]); near=dd<2*r[i]+3; used|=near
            win=WIN[int(out[i,3])]; inn=(dd<r[i]); b=inn&(t>=t[i])&(t<=t[i]+win); xx,yy=x[b].mean(),y[b].mean()
            npx=len(set(zip(cx[b],cy[b]))); 
            cands.append(dict(ccd=int(ccd),x=float(np.mean(d['x'][g][0]*0)+xx),y=float(yy),s=float(out[i,0]),k=int(out[i,1]),mu=float(out[i,2]),win=float(win),f=float(out[i,4]),tot=int(tot[i]),bg=float(bg[i]),th=float(th[i]),r=float(r[i]),npix=npx,t0=float(t[i]-tb0),T=float(t[-1]-tb0),
              medE=float(np.median(E[b])),times=[round(float(v-tb0),1) for v in t[inn]][:400],en=[int(v) for v in E[inn]][:400],chipx=[int(v) for v in cx[b]][:60],chipy=[int(v) for v in cy[b]][:60],i=int(i),_x=float(xx),_y=float(yy),_g=int(ccd)))
            # recover absolute sky coordinates
            cands[-1]['_ox']=float((d['x'][g]*sc).min()-1); cands[-1]['_oy']=float((d['y'][g]*sc).min()-1)
        if perm is None:
            sg=(tot-bg)/np.sqrt(bg+1.); u=np.zeros(len(x),bool); ox=(d['x'][g]*sc).min()-1; oy=(d['y'][g]*sc).min()-1
            for i in np.argsort(-(tot-bg)/r):
                if tot[i]-bg[i]<8 or poisson.sf(tot[i]-1,bg[i]+.01)>1e-7: 
                    if tot[i]-bg[i]<5: break
                    continue
                if u[i]: continue
                dd=np.hypot(x-x[i],y-y[i]); u|=dd<2*r[i]+2; inn=dd<r[i]; xx,yy=x[inn].mean(),y[inn].mean()
                srcs.append(dict(ccd=int(ccd),_X=float((xx+ox)/sc),_Y=float((yy+oy)/sc),n=int(tot[i]),b=round(float(bg[i]),2),th=round(float(th[i]),2),hard=int((E[inn]>2000).sum()),T=round(float(t[-1]-tb0)),times=[int(v-tb0) for v in t[inn]][:1500] if tot[i]>=20 else [],cx=int(np.median(cx[inn])),cy=int(np.median(cy[inn]))))
                if len(srcs)>600: break
    for c in cands:
        X=(c.pop('_x')+c.pop('_ox'))/sc; Y=(c.pop('_y')+c.pop('_oy'))/sc; a,b=sky(X,Y,W); c['ra'],c['dec']=float(a[0]),float(b[0]); [c.pop(k,None) for k in('x','y','i','_g')]
    if srcs:
        a,b=sky([s.pop('_X') for s in srcs],[s.pop('_Y') for s in srcs],W)
        for s,p,q in zip(srcs,a,b): s['ra']=round(float(p),5); s['dec']=round(float(q),5)
    return cands,srcs
def one(o):
    try:
        raw,n=fetch(o)
        if raw is None: return dict(obsid=o,err=n)
        d,H,sc,W=load(raw,n); 
        if len(d['t'])>6e6: return dict(obsid=o,err='toobig %d'%len(d['t']))
        c,s=search(d,H,sc,W); nl,_=search(d,H,sc,W,perm=int(o)); 
        return dict(obsid=o,obj=H.get('OBJECT'),date=H['DATE-OBS'],exp=H['EXPOSURE'],mode=H.get('DATAMODE'),read=H.get('READMODE'),n=len(d['t']),cands=c,null=[{k:v for k,v in q.items() if k in('s','k','mu','win','tot','bg','th','npix')} for q in nl],srcs=s)
    except Exception as e: return dict(obsid=o,err='EXC '+repr(e)[:150])
if __name__=='__main__':
    out=sys.argv[1]; L=[]
    for a in sys.argv[2:]: L+= open(a[1:]).read().split() if a[0]=='@' else [a]
    done=set(json.loads(l)['obsid'] for l in open(out) if '"err"' not in l[:60]) if os.path.exists(out) else set(); L=[o for o in L if o not in done]; t0=time.time()
    with Pool(int(os.environ.get('NPROC','8'))) as p, open(out,'a') as f:
        for i,r in enumerate(p.imap_unordered(one,L)):
            f.write(json.dumps(r)+'\n'); f.flush()
            if (i+1)%100==0: print(i+1,len(L),round(time.time()-t0),flush=True)
    print('done',len(L),round(time.time()-t0))
