"""Independent re-derivation of the X-ray results from public Chandra level-2 files.
Shares no code with pipelines/. Needs numpy, scipy, astropy, network. Writes verify_xray.json."""
import gzip,io,json,re,time,urllib.request
from collections import Counter
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.stats import poisson
CACHE=Path(__file__).parent/'cache'; CACHE.mkdir(exist_ok=True)
def get(url,t=300):
    for k in range(5):
        try: return urllib.request.urlopen(url,timeout=t).read()
        except Exception as e:
            err=e; time.sleep(4*(k+1))
    raise err
def events(obs):
    p=CACHE/f'{obs}.fits.gz'
    if not p.exists():
        b=f'https://cxc.cfa.harvard.edu/cdaftp/byobsid/{obs[-1]}/{obs}/primary/'
        n=re.findall(r'acisf\d+(?:_\d+)?N\d+_evt2\.fits\.gz',get(b,60).decode())[0]; p.write_bytes(get(b+n))
    with fits.open(io.BytesIO(gzip.decompress(p.read_bytes()))) as h: return h['EVENTS'].header,np.array(h['EVENTS'].data)
def plane(H,ra,dec):
    """sky pixel of a position by a hand-written gnomonic projection (not astropy.wcs)"""
    c=next(k for k in range(1,99) if H.get(f'TTYPE{k}')=='x'); g=lambda s,i:H[f'{s}{c+i}']
    a0,d0,a,d=np.radians([g('TCRVL',0),g('TCRVL',1),ra,dec]); D=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
    xi=np.degrees(np.cos(d)*np.sin(a-a0)/D); et=np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/D)
    return g('TCRPX',0)+xi/g('TCDLT',0),g('TCRPX',1)+et/g('TCDLT',1),abs(g('TCDLT',0))*3600
def rad(H,q,ra,dec): x,y,s=plane(H,ra,dec); return np.hypot(q['x']-x,q['y']-y)*s
out={}
# 1. the two new transients
for name,ra,dec,main,others,win in (('XRT 250408',192.74227,-6.56878,'30892',['29664','30893','30894'],(4700,6300)),('XRT 221220',333.81887,37.12148,'25452',['27613'],(0,3300))):
    res={}
    for o in [main]+others:
        H,q=events(o); r=rad(H,q,ra,dec); e=(q['energy']>500)&(q['energy']<7000); R=12.; s=e&(r<R); b=e&(r>25)&(r<70); a=R*R/(70**2-25**2)
        ccd=Counter(q['ccd_id'][s].tolist()).most_common(1)[0][0]; b&=q['ccd_id']==ccd
        res[o]=dict(date=H['DATE-OBS'],exposure=round(H['EXPOSURE']),N=int(s.sum()),bkg=round(float(b.sum()*a),2),p=float(poisson.sf(s.sum()-1,b.sum()*a)))
        if o==main:
            T=q['time']-q['time'][q['ccd_id']==ccd].min(); w=(T>=win[0])&(T<=win[1]); k=s&w; mu=b[w].sum()*a; f=Counter(zip(q['expno'][k].tolist(),q['chipy'][k].tolist()))
            t=np.sort(T[k]); g=(q['ccd_id']==ccd)&e&(r>25); lc=np.histogram(T[g],np.arange(0,T.max(),500))[0]
            # Lomb-free variability: KS of source arrival against chip background arrival
            from scipy.stats import ks_2samp
            res['burst']=dict(ccd=ccd,window=win,N=int(k.sum()),bkg=round(float(mu),2),p=float(poisson.sf(k.sum()-1,mu)),outside=int((s&~w).sum()),T5_T95=[round(float(v)) for v in np.percentile(t,[5,95])],first=round(float(t[0])),first_utc=Time(H['MJDREF']+q['time'][k].min()/86400,format='mjd',scale='tt').utc.isot,
              frames=len(set(q['expno'][k].tolist())),pixels=len(set(zip(q['chipx'][k].tolist(),q['chipy'][k].tolist()))),same_row_max=max(f.values()),median_r=round(float(np.median(r[k])),2),median_E=round(float(np.median(q['energy'][k]))),hard_gt2keV=int((q['energy'][k]>2000).sum()),ks_p=float(ks_2samp(T[s],T[g]).pvalue),chip_per_500s=lc.tolist())
    out[name]=res; print(name,json.dumps(res),flush=True)
# 2. artifacts: structure of each burst, whole chip row
A=[('XRT 161125','19310',36.71489,-1.08317,8,12),('XT 161125','19310',36.810092,-1.0060796,8,12),('XT 160625','18131',56.7751218,-36.7771037,8,12),('XT 181213b','21990',54.450101,11.0636914,8,12),('XT 061120','7921',28.2660439,36.3396524,8,12),('XT 071113','8129',191.5667622,13.5901558,2,12),('XT 080114','9380',216.9986583,44.1748248,0,6.1),
   ('control XRT 200515','23022',77.8217,-67.4322,8,14),('control XRT 170901','20635',356.26437,-42.64494,2,12)]
for name,o,ra,dec,ccd,R in A:
    H,q=events(o); q=q[(q['energy']>300)&(q['energy']<7000)&(q['ccd_id']==ccd)]; r=rad(H,q,ra,dec)
    key=list(zip(q['expno'].tolist(),q['node_id'].tolist(),q['chipy'].tolist())); K=Counter(key); S=np.array([K[k]>=3 for k in key]); s=r<R; b=(r>2.5*R)&(r<6*R); a=1/(36-6.25)
    big=Counter(q['expno'][s].tolist()).most_common(1)[0]; fr=q[q['expno']==big[0]]
    out[name]=dict(obs=o,N=int(s.sum()),bkg=round(float(b.sum()*a),2),same_row=int((s&S).sum()),left=int((s&~S).sum()),left_bkg=round(float((b&~S).sum()*a),2),top_frame=big,top_frame_rows={int(k):v for k,v in sorted(Counter(fr['chipy'].tolist()).items())},frames=len(set(q['expno'][s].tolist())))
    print(name,json.dumps(out[name]),flush=True)
json.dump(out,open(Path(__file__).parent/'verify_xray.json','w'),indent=1,default=float)
