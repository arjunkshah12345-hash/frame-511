import json,sys,numpy as np
C=json.load(open(sys.argv[1])); smin=float(sys.argv[2]) if len(sys.argv)>2 else 14
out=[]
for c in C:
    if c['s']<smin: continue
    t=np.array(c['times'],float); m=(t>=c['t0'])&(t<=c['t0']+c['win'])
    if m.sum()==0: m=np.ones(len(t),bool)
    x=np.array(c['chipx'],float)[:len(t)]; y=np.array(c['chipy'],float)[:len(t)]
    nfr=len(set(np.round(t[m]/3.14).astype(int))); kk=m.sum()
    c['nfr']=nfr; c['kk']=int(kk); c['sx']=float(x[m[:len(x)]].std()) if len(x) else -1; c['sy']=float(y[m[:len(y)]].std()) if len(y) else -1
    out.append(c)
art=[c for c in out if c['nfr']<0.6*c['kk']]
print('n',len(out),'few-frame artifacts',len(art),'by ccd',{k:sum(c['ccd']==k for c in art) for k in range(10)})
json.dump(out,open(sys.argv[1].replace('_c.json','_a.json'),'w'))
