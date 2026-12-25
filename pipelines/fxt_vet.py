import json,sys,numpy as np
from collections import Counter,defaultdict
R=[];err=[]
for l in open(sys.argv[1]):
    r=json.loads(l); (err if r.get('err') else R).append(r)
print('ok',len(R),'err',len(err),Counter(e['err'][:40] for e in err).most_common(5),'Ms',sum(r['exp'] for r in R)/1e6)
def lrb(k,m,f):
    f=min(max(f,1e-6),.999999); q=k/m
    if q<=f: return 0.
    return k*np.log(q/f)+((m-k)*np.log((1-q)/(1-f)) if m>k else 0.)
for r in R:
    for c in r['cands']+r['null']:
        f=c.get('f') or (c['mu']/c['bg'] if c['k']==c['tot'] and c['bg']>0 else c['mu']/max(c['mu']+c['tot']-c['k'],1e-9)); c['f']=min(f,1); c['sb']=lrb(c['k'],c['tot'],c['f']); c['s0']=c['s']; c['s']=min(c['s'],c['sb'])
def good(c): return c['npix']>=0.75*c['k'] and c['win']>=100 and c['k']>=6
for th in(8,10,12,14,16,20):
    print(th,'real',sum(good(c) and c['s']>th for r in R for c in r['cands']),'null',sum(good(c) and c['s']>th for r in R for c in r['null'] if c.setdefault('f',0)<.6))
P=defaultdict(list)
for r in R:
    for s in r['srcs']: P[(int(s['dec']*20),)].append((s['ra'],s['dec'],r['obsid'],s['n'],s['b'],r['exp'],s['th']))
out=[]
for r in R:
    for c in r['cands']:
        if not good(c) or c['s']<9: continue
        c['obsid']=r['obsid'];c['obj']=r['obj'];c['date']=r['date'][:10];c['exp']=r['exp']
        o=[]
        for k in(-1,0,1):
            for q in P.get((int(c['dec']*20)+k,),[]):
                if q[2]!=r['obsid'] and np.hypot((q[0]-c['ra'])*np.cos(np.radians(c['dec'])),q[1]-c['dec'])*3600<max(3,c['r']): o.append(q[2:])
        c['others']=o; c['same_field']=len(set(x['obsid'] for x in R if x['obsid']!=r['obsid'] and any(abs(s['dec']-c['dec'])<.1 and abs(s['ra']-c['ra'])*np.cos(np.radians(c['dec']))<.1 for s in x['srcs'])))
        out.append(c)
out.sort(key=lambda c:-c['s']); json.dump(out,open(sys.argv[2],'w')); print(len(out))
