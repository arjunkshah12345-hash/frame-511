import json,sys,time,urllib.request,urllib.parse,csv,io
from concurrent.futures import ThreadPoolExecutor
C=json.load(open(sys.argv[1]))
def q(sql):
    u='https://datalab.noirlab.edu/query/query?'+urllib.parse.urlencode(dict(sql=sql,ofmt='csv',**{'async':'false'}))
    for k in range(5):
        try: 
            return list(csv.DictReader(io.StringIO(urllib.request.urlopen(urllib.request.Request(u,headers={'X-DL-AuthToken':'anonymous.0.0.anon_access','User-Agent':'python-client'}),timeout=90).read().decode())))
        except Exception as e: err=str(e)[:60]; time.sleep(2+3*k)
    return 'ERR '+err
def f(c):
    if 'gaia' in c and not isinstance(c['gaia'],str) and not isinstance(c['ls'],str): return c
    R=max(3.,min(8,1+c['r']*.6))/3600; a,d=c['ra'],c['dec']
    c['gaia']=q(f"select source_id,ra,dec,phot_g_mean_mag g,bp_rp,parallax,parallax_error pe,pmra,pmdec,q3c_dist(ra,dec,{a},{d})*3600 sep from gaia_dr3.gaia_source where q3c_radial_query(ra,dec,{a},{d},{R}) order by sep limit 5")
    c['ls']=q(f"select ls_id,type,ra,dec,dered_mag_g g,dered_mag_r r,dered_mag_z z,dered_mag_w1 w1,q3c_dist(ra,dec,{a},{d})*3600 sep from ls_dr10.tractor where q3c_radial_query(ra,dec,{a},{d},{R}) order by sep limit 5")
    return c
with ThreadPoolExecutor(3) as ex: C=list(ex.map(f,C))
json.dump(C,open(sys.argv[1],'w'))
ng=0
for c in C:
    g=c['gaia']; star= not isinstance(g,str) and any(float(x['g'])<21 and (abs(float(x['parallax'] or 0))>4*float(x['pe'] or 9) or (float(x['pmra'] or 0)**2+float(x['pmdec'] or 0)**2)**.5>4) for x in g); c['star']=star
    if star: ng+=1; continue
    print(f"{c['obsid']} {c['obj'][:20]:20s} {c['date']} {c['exp']/1e3:.0f}ks s{c['s']:.0f} k{c['k']}/{c['tot']} mu{c['mu']:.2f} w{c['win']:.0f} th{c['th']:.1f} E{c['medE']/1e3:.1f} {c['ra']:.5f} {c['dec']:+.5f} oth{len(c['others'])}/{c['same_field']} G:{g if isinstance(g,str) else [(x['g'][:5],x['sep'][:4]) for x in g][:2]} LS:{c['ls'] if isinstance(c['ls'],str) else [(x['type'],x['r'][:5],x['sep'][:4]) for x in c['ls']][:2]}")
print('stars removed',ng); json.dump(C,open(sys.argv[1],'w'))
