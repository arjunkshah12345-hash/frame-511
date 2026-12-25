"""WD 1603+492: fresh IRSA ZTF download and astropy Lomb-Scargle, no code shared with pipelines/. Writes verify_wd1603.json"""
import io,json,urllib.request
from pathlib import Path
import numpy as np
from astropy.table import Table
from astropy.timeseries import LombScargle
RA,DE=241.15559,49.13596; D=Path(__file__).parent; p=D/'cache/wd1603_ztf.csv'; p.parent.mkdir(exist_ok=True)
if not p.exists():
    u=f'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{RA}+{DE}+0.0006&BANDNAME=g,r&BAD_CATFLAGS_MASK=32768&FORMAT=csv'
    p.write_bytes(urllib.request.urlopen(u,timeout=300).read())
T=Table.read(p.read_text(),format='ascii.csv'); T=T[T['catflags']==0]; out={}; P=[]
for b in ('zg','zr'):
    q=T[T['filtercode']==b]; t=np.array(q['hjd'],float); m=np.array(q['mag'],float); e=np.array(q['magerr'],float)
    for i in set(q['oid']): k=np.array(q['oid']==i); m[k]-=np.median(m[k])
    k=abs(m)<.4; t,m,e=t[k],m[k],e[k]; P.append((t,m,e))
f=np.arange(.1,20,2e-5); pw=0
for (t,m,e),b in zip(P,('g','r')):
    L=LombScargle(t,m,np.hypot(e,.01)); z=L.power(f,normalization='psd')*2; pw=pw+z; i=z.argmax(); th=L.model_parameters(1.24550725); out[b]=dict(n=len(t),span_d=float(np.ptp(t)),peak=float(f[i]),period_h=24/float(f[i]),semiamp_mmag=float(1000*np.hypot(*th[-2:])))
i=pw.argmax(); far=abs(f-f[i])>.02; j=np.where(far)[0][pw[far].argmax()]
out['joint']=dict(freq=float(f[i]),period_h=24/float(f[i]),dchi2=float(pw[i]),next_freq=float(f[j]),next_dchi2=float(pw[j]))
# split halves
t0=np.median(P[0][0]); out['halves']=[]
for s in (0,1):
    z=0
    for t,m,e in P: k=(t<t0) if s==0 else (t>=t0); z=z+LombScargle(t[k],m[k],np.hypot(e[k],.01)).power(f,normalization='psd')*2
    out['halves'].append(24/float(f[z.argmax()]))
print(json.dumps(out,indent=1)); json.dump(out,open(D/'verify_wd1603.json','w'),indent=1)
