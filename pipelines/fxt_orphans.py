# usage: fxt_orphans.py tag  -> reads data/fxt/{tag}_a.json + {tag}_m.txt + CuDiDi; prints clean, non-star orphans s>=14
import json,csv,re,sys,numpy as np
tag=sys.argv[1]; A=json.load(open(f'data/fxt/{tag}_a.json'))
Z=list(csv.DictReader(open('data/fxt/zen/cat.csv')))
M={}
for l in open(f'data/fxt/{tag}_m.txt'):
    m=re.search(r'^(\d+) .* ([0-9.]+) ([+-][0-9.]+) oth',l)
    if m: M[(m.group(1),m.group(2))]=l.rstrip()
clean=[c for c in A if c['nfr']>=0.6*c['kk'] and c['nfr']>=5]
print('s>=14',len(A),'clean',len(clean))
for c in sorted(clean,key=lambda c:-c['s']):
    k=(c['obsid'],'%.5f'%c['ra'])
    if k not in M: continue   # star-removed or not printed by matcher
    if c['others']: continue
    cz=[z['CANDIDATE'] for z in Z if np.hypot((float(z['RA'])-c['ra'])*np.cos(np.radians(c['dec'])),float(z['DEC'])-c['dec'])*3600<10]
    t=np.array(c['times'],float); h,_=np.histogram(t,np.linspace(0,c['T'],21))
    print(M[k][:230],'| CuDiDi',cz,'| LC',h.tolist())
