"""Is P=38.54 h (two unequal humps)? Test odd harmonics of F0/2 in ZTF, night-bootstrap null."""
import numpy as np
from wd1603_predict import read_band
F0=1.24550725; rng=np.random.default_rng(3)
def X(t,hs): 
    return np.column_stack([np.ones_like(t)]+[g(2*np.pi*h*F0/2*t) for h in hs for g in (np.cos,np.sin)])
for b in 'gr':
    t,m,e=read_band(b).T; e=np.hypot(e,0.01)
    def odd(f1):
        o=2*np.pi*f1*t; B=np.column_stack([X(t,(2,4)),np.cos(o),np.sin(o),np.cos(3*o),np.sin(3*o)])
        c0=np.linalg.lstsq(X(t,(2,4))/e[:,None],m/e,rcond=None)[0]; c=np.linalg.lstsq(B/e[:,None],m/e,rcond=None)[0]
        return (((m-X(t,(2,4))@c0)/e)**2).sum()-(((m-B@c)/e)**2).sum(),np.hypot(c[5],c[6])*1e3,np.hypot(c[7],c[8])*1e3
    r=odd(F0/2); null=np.array([odd(f)[0] for f in rng.uniform(.4,.9,2000)])
    print(b,'dchi2',round(r[0],1),'amp1/2 mmag',round(r[1],2),'amp3/2',round(r[2],2),'null median/95/99',np.percentile(null,[50,95,99]).round(1),'frac>=',(null>=r[0]).mean())
