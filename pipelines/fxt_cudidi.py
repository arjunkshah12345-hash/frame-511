import json,csv,sys,numpy as np
Z=list(csv.DictReader(open('data/fxt/zen/cat.csv'))); zo={}
for r in Z: zo.setdefault(r['OBSID'].split('.')[0],[]).append((float(r['RA']),float(r['DEC']),r))
C=json.load(open(sys.argv[1])); done=set(json.loads(l)['obsid'] for l in open(sys.argv[2]))
zin=[(o,x) for o in done for x in zo.get(o,[])]; print('CuDiDi entries in our scanned obs:',len(zin))
def near(o,a,d,R=6):
    return [x for x in zo.get(o,[]) if np.hypot((x[0]-a)*np.cos(np.radians(d)),x[1]-d)*3600<R]
mine=set()
for c in C:
    m=near(c['obsid'],c['ra'],c['dec']); c['cud']=bool(m)
    for x in m: mine.add((c['obsid'],x[0]))
print('our candidates (s>=9):',len(C),'matched to CuDiDi:',sum(c['cud'] for c in C))
print('CuDiDi golden-ish entries we recovered:',len(mine),'of',len(zin))
json.dump(C,open(sys.argv[1],'w'))
