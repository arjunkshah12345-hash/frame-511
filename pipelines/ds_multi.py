import sys,os,io,subprocess; sys.path.insert(0,'pipelines')
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.stats import poisson
from fxt_scan import fetch
B=os.getcwd(); env=dict(os.environ,MAMBA_ROOT_PREFIX=B+'/tools/mamba',PFILES=B+'/data/fxt/ds19310;'+B+'/tools/ciao/param')
J=[('XRT161125','19310',36.71489,-1.08317,12,8),('XT161125','19310',36.81009,-1.00608,12,8),('XT160625','18131',None,None,12,8),('XT181213b','21990',None,None,12,8),('XT061120','7921',None,None,12,8),('XT071113','8129',None,None,12,2),('XT170421','19437',None,None,11.2,8),('XT211119','26208',None,None,9.5,8),('XRT200515','23022',77.8217,-67.4322,14,8)]
G={}
import json
for l in open('data/fxt/streak_golden.jsonl'):
    r=json.loads(l)
    if 'err' not in r: G[r['name'].replace(' ',''),r['obsid']]=(float(r['ra']),float(r['dec']))
for n,o,ra,de,R,c8 in [j for j in J if len(sys.argv)<2 or j[1] in sys.argv[1:]]:
    if ra is None: ra,de=G[n,o]
    raw,_=fetch(o); h0=fits.open(io.BytesIO(raw)); e=h0['EVENTS']; h0['EVENTS'].data=e.data[e.data['ccd_id']==c8]; fits.HDUList([h0[0],h0['EVENTS']]).writeto('/tmp/ds_i.fits',overwrite=True)
    p=subprocess.run([B+'/tools/mm/micromamba','run','-p',B+'/tools/ciao','destreak','infile=/tmp/ds_i.fits','outfile=/tmp/ds_o.fits',f'ccd_id={c8}','filter=yes','clobber=yes','mode=h'],env=env,capture_output=True,text=True)
    if p.returncode: print(n,p.stderr[-200:]); continue
    v=[]
    for f in('/tmp/ds_i.fits','/tmp/ds_o.fits'):
        h=fits.open(f); H=h['EVENTS'].header; q=h['EVENTS'].data; c=[k for k in range(1,80) if H.get(f'TTYPE{k}')=='x'][0]; sc=abs(H[f'TCDLT{c}'])*3600
        w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[H[f'TCRVL{c}'],H[f'TCRVL{c+1}']]; w.wcs.crpix=[H[f'TCRPX{c}'],H[f'TCRPX{c+1}']]; w.wcs.cdelt=[H[f'TCDLT{c}'],H[f'TCDLT{c+1}']]
        X,Y=w.all_world2pix(ra,de,1); r=np.hypot(q['x']-X,q['y']-Y)*sc; m=(q['energy']>300)&(q['energy']<7000)&(q['ccd_id']==c8); an=(m&(r>30)&(r<90)).sum()*R*R/7200; k=(m&(r<R)).sum(); v.append('%d vs %.1f (p %.1e)'%(k,an,poisson.sf(k-1,an)))
    print(f'{n:10s} obs{o} ccd{c8} {H["DATE-OBS"][:10]} {H["OBJECT"][:16]:16s} before {v[0]} | after destreak {v[1]}',flush=True)
