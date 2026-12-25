import json,csv,io,urllib.request,urllib.parse,numpy as np,warnings; warnings.filterwarnings('ignore')
R={}
for l in open('data/fxt/new.jsonl'):
    if any(f'"obsid": "{o}"' in l[:40] for o in('30892','29664','30893','30894')): r=json.loads(l); R[r['obsid']]=r
def q(sql):
    u='https://datalab.noirlab.edu/query/query?'+urllib.parse.urlencode(dict(sql=sql,ofmt='csv',**{'async':'false'}))
    return list(csv.DictReader(io.StringIO(urllib.request.urlopen(urllib.request.Request(u,headers={'X-DL-AuthToken':'anonymous.0.0.anon_access','User-Agent':'python-client'}),timeout=200).read().decode())))
L=q("select ra,dec,mag_r r,mag_i i,mag_z z,type from ls_dr10.tractor where q3c_radial_query(ra,dec,192.756,-6.45,0.25) and mag_i<24.8 and mag_i>12"); P=np.array([[float(x['ra']),float(x['dec']),float(x['i'])] for x in L]); print('LS',len(P))
c=np.cos(np.radians(6.5)); n=((np.hypot((P[:,0]-192.74227)*c,P[:,1]+6.56878)*60)<2).sum()/(np.pi*4); print('density i<24.8 per arcmin2',n,'expected within 2.6":',n*np.pi*2.6**2/3600,' within 2.0":',n*np.pi*4/3600)
for o,r in R.items():
    D=[]
    for s in r['srcs']:
        if s['n']-s['b']<10: continue
        d=np.hypot((P[:,0]-s['ra'])*c,P[:,1]-s['dec'])*3600; j=np.where((d<2.5+0.2*max(s['th']-4,0))&(P[:,2]<22.5))[0]
        if len(j)==1: D.append(((s['ra']-P[j[0],0])*c*3600,(s['dec']-P[j[0],1])*3600,s['n'],round(s['th'],1),round(P[j[0],2],1)))
    D=np.array(D); print(o,len(D)); 
    if len(D): print(np.round(D,2).tolist()); print(' median offset X-LS',np.round(np.median(D[:,:2],0),2),'+-',np.round(1.25*D[:,:2].std(0)/len(D)**.5,2))
