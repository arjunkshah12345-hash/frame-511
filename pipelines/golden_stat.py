import json,collections
pr=json.load(open('data/fxt/golden_order.json'))[:100]; R=[json.loads(l) for l in open('data/fxt/streak_golden.jsonl')]
D={r['obsid'] for r in R if 'err' not in r}; print('priority done',sum(o in D for o in pr),'/100; obs',len(D),'/845; errors',collections.Counter(r['err'][:40] for r in R if 'err' in r))
R=[r for r in R if 'err' not in r]; S={}
for r in R: S[r['name'],r['obsid']]=r
R=list(S.values()); hv=lambda r:r['streak']>=5 and r['streak']>=.35*r['N']
for c in sorted({r['ccd'] for r in R}): q=[r for r in R if r['ccd']==c]; print('ccd',c,'events',len(q),'streak-heavy',sum(map(hv,q)),'any streak',sum(r['streak']>0 for r in q))
for r in R:
    if hv(r) or r['ccd']==8: print(('*' if hv(r) else ' '),{k:r[k] for k in('name','obsid','ccd','th','R','N','bkg','frames','streak','left','leftbkg','medE')},'p %.1e'%r['p'],'p0 %.1e'%r['p0'])
