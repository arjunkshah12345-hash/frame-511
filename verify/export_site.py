"""Export the measured photons used by the website figures. Run after verify_xray.py and verify_wd1603.py."""
from pathlib import Path
src=(Path(__file__).parent/'verify_xray.py').read_text().split('out={}')[0]; exec(src)
from astropy.table import Table
D={}
def near(o,ra,de,ccd,R,lo):
    H,q=events(o); q=q[(q['energy']>lo)&(q['energy']<7000)&(q['ccd_id']==ccd)]; r=rad(H,q,ra,de); return H,q,r
# burst photons in detector coordinates: [chipx, chipy, frame, energy eV]
def lst(q): return [[int(a),int(b),int(c),int(e)] for a,b,c,e in zip(q['chipx'],q['chipy'],q['expno'],q['energy'])]
F=[('XRT 161125','19310',36.71489,-1.08317,8,{235,92,1214}),('XT 160625','18131',56.7751218,-36.7771037,8,{511}),('XT 161125','19310',36.810092,-1.0060796,8,{611}),('XT 181213b','21990',54.450101,11.0636914,8,{9479}),('XT 071113','8129',191.5667622,13.5901558,2,{412}),('XT 080114','9380',216.9986583,44.1748248,0,{2566})]
D['noise']={}
for n,o,ra,de,c,fr in F:
    H,q,r=near(o,ra,de,c,18,300); k=(r<45)&np.isin(q['expno'],list(fr)); D['noise'][n]=dict(obs=o,ccd=c,date=H['DATE-OBS'][:10],ph=lst(q[k]))
D['real']={}
for n,o,ra,de,c,w in (('XRT 250408','30892',192.74227,-6.56878,6,(4700,6300)),('XRT 221220','25452',333.81887,37.12148,2,(0,3300))):
    H,q,r=near(o,ra,de,c,12,500); T=q['time']-q['time'].min(); s=(r<12); k=(r<20)&(T>=w[0])&(T<=w[1])
    D['real'][n]=dict(obs=o,ccd=c,date=H['DATE-OBS'][:10],ph=lst(q[k]),t=[round(float(v)) for v in np.sort(T[s])],T=round(float(T.max())))
H,q,r=near('23022',77.8217,-67.4322,8,14,300); f=Counter(q['expno'][r<14].tolist()).most_common(1)[0][0]; D['control']=dict(name='XRT 200515',obs='23022',ph=lst(q[(r<25)&(q['expno']==f)]))
# S4 streak columns by observation (3+ in one row, frame, node), columns 560-660
D['cols']={}
for o in ('7921','18131','19310','21990','23022'):
    H,q=events(o); q=q[(q['energy']>300)&(q['energy']<7000)&(q['ccd_id']==8)]; key=list(zip(q['expno'].tolist(),q['node_id'].tolist(),q['chipy'].tolist())); K=Counter(key); S=np.array([K[k]>=3 for k in key])
    D['cols'][o]=dict(date=H['DATE-OBS'][:10],n=np.bincount(q['chipx'][S],minlength=1100)[560:661].tolist())
# folded white dwarf, 40 phase bins
T=Table.read((CACHE/'wd1603_ztf.csv').read_text(),format='ascii.csv'); T=T[T['catflags']==0]; D['wd']={}
for b in('zg','zr'):
    q=T[T['filtercode']==b]; m=np.array(q['mag'],float)
    for i in set(q['oid']): k=np.array(q['oid']==i); m[k]-=np.median(m[k])
    k=abs(m)<.4; ph=((np.array(q['hjd'],float)[k]-2459600)*1.24550725)%1; m=m[k]*1000; i=(ph*40).astype(int)
    D['wd'][b]=[[round((j+.5)/40,4),round(float(np.mean(m[i==j])),1),round(float(np.std(m[i==j])/np.sqrt((i==j).sum())),1)] for j in range(40)]
(Path(__file__).parent.parent/'site/assets/data.js').write_text('window.DATA='+json.dumps(D,separators=(',',':'))+';\n')
for n in D['noise']: print(n,len(D['noise'][n]['ph']),D['noise'][n]['date'])
for n in D['real']: print(n,len(D['real'][n]['ph']),len(D['real'][n]['t']),D['real'][n]['T'])
c=D['control']['ph']; print('control',len(c),'rows',len({p[1] for p in c}),'max in row',max(Counter(p[1] for p in c).values())); print(D['cols'].keys(),[ (o,v['date'],sum(v['n'])) for o,v in D['cols'].items()])
