"""Render the website's X-ray pictures from Chandra events. Colour is photon energy: gold soft, white medium, blue hard.
Uses verify_xray.py's download and projection helpers; also needs scipy and Pillow.  python verify/render_fields.py [outdir]"""
import sys
from pathlib import Path
src=(Path(__file__).parent/'verify_xray.py').read_text().split('out={}')[0]; exec(src)
from PIL import Image
from scipy.ndimage import gaussian_filter
OUT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent.parent/'site/assets'
BANDS=((500,1200,(1.,.60,.10)),(1200,2500,(1.,.93,.80)),(2500,7000,(.25,.55,1.)))
def grids(o,ra,de,half,N,t):
    H,q=events(o); x,y,s=plane(H,ra,de); T=q['time']-q['time'].min(); k=(q['energy']>500)&(q['energy']<7000)
    if t: k&=(T>=t[0])&(T<=t[1])
    q=q[k]; R=half/s
    for lo,hi,c in BANDS:
        b=q[(q['energy']>=lo)&(q['energy']<hi)]
        yield np.histogram2d(y-b['y'],b['x']-x,bins=N,range=[[-R,R]]*2)[0],np.array(c)
def save(a,name): Image.fromarray((np.clip(a,0,1)*255).astype('uint8')).save((OUT/name).with_suffix('.webp'),quality=84)
def close(o,ra,de,t,name,half=45,N=900,sig=8):
    """every photon drawn as the same spot, on one fixed brightness scale, so pictures can be compared"""
    a=np.zeros((N,N,3)); u=2*np.pi*sig**2
    for h,c in grids(o,ra,de,half,N,t): a+=((gaussian_filter(h,sig)*u*.8+gaussian_filter(h,sig*5)*u*25*.09)[...,None])*c
    save(1-np.exp(-1.5*a),name)
def wide(o,ra,de,half,N,name):
    """whole field; faint light is smoothed more than bright light"""
    a=np.zeros((N,N,3))
    for h,c in grids(o,ra,de,half,N,None):
        g=.5*gaussian_filter(h,1.3)/.09+1.*gaussian_filter(h,5)*20+1.4*gaussian_filter(h,22)*45; a+=g[...,None]*c
    save(1-np.exp(-.55*a),name)
if __name__=='__main__':
    A=('30892',192.74227,-6.56878); B=('25452',333.81887,37.12148)
    close(*A,(4700,6300),'a_on.jpg'); close(*A,(8000,9600),'a_off.jpg')
    close(*B,(0,3300),'b_on.jpg'); close(*B,(6000,9300),'b_off.jpg')
    wide('25452',333.914613,37.24,760,2000,'field.jpg')
    # the two single camera images in the quiz, in detector pixels
    D=json.loads((Path(__file__).parent.parent/'site/assets/data.js').read_text()[12:].rstrip(';\n'))
    for name,p in (('quiz_a.jpg',D['noise']['XT 160625']['ph']),('quiz_b.jpg',D['control']['ph'])):
        p=np.array(p,float); N,sig,h=900,6,40; mx,my=np.median(p[:,0]),np.median(p[:,1]); u=2*np.pi*sig**2; a=np.zeros((N,N,3))
        for lo,hi,c in BANDS:
            q=p[(p[:,3]>=(300 if lo==500 else lo))&(p[:,3]<hi)]
            g=np.histogram2d(my-q[:,1],q[:,0]-mx,bins=N,range=[[-h,h]]*2)[0]; a+=(gaussian_filter(g,sig)*u*.8+gaussian_filter(g,sig*5)*u*25*.09)[...,None]*np.array(c)
        save(1-np.exp(-1.5*a),name)
