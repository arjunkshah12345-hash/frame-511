(()=>{const D=window.DATA,N='http://www.w3.org/2000/svg',$=(s,r=document)=>r.querySelector(s);
const el=(p,t,a,x)=>{const e=document.createElementNS(N,t);for(const k in a)e.setAttribute(k,a[k]);if(x!=null)e.textContent=x;p.append(e);return e};
const med=a=>[...a].sort((x,y)=>x-y)[a.length>>1];
const xt=D.noise['XT 160625'].ph;
{const s=$('.mark');xt.forEach(p=>el(s,'circle',{cx:p[0]-563,cy:541-p[1]-.5,r:.95}))}
// quiz
const pl={noise:xt,real:D.control.ph};
document.querySelectorAll('.plate').forEach(b=>{const p=pl[b.dataset.k],s=$('svg',b),mx=med(p.map(q=>q[0])),my=med(p.map(q=>q[1]));
 if(b.dataset.k==='noise')[...new Set(p.map(q=>q[1]))].forEach(y=>el(s,'line',{x1:-60,x2:60,y1:my-y,y2:my-y}));
 p.forEach(q=>el(s,'circle',{cx:q[0]-mx,cy:my-q[1],r:1.25}));
 b.onclick=()=>{const z=$('#quiz');if(z.classList.contains('done'))return;z.classList.add('done');
  $('.verdict').textContent=(b.dataset.k==='real'?'Right. ':'It’s the other one. ')+'Plate B is XRT 200515, a real burst: 32 photons on 27 different rows. Plate A is XT 160625, published as a flash: 19 hits on only seven rows.'}});
// photon arrival dots
document.querySelectorAll('.flash').forEach(a=>{const d=D.real[a.dataset.name],s=$('svg',a),W=760,bin=200,r=5.6,X=t=>20+t/15000*(W-40),c={};
 d.t.forEach(t=>{const k=Math.floor(t/bin);c[k]=(c[k]||0)+1});const m=Math.max(...Object.values(c)),H=m*12.5+44,y0=H-32;s.setAttribute('viewBox',`0 0 ${W} ${H}`);
 for(const k in c)for(let i=0;i<c[k];i++)el(s,'circle',{cx:X((+k+.5)*bin),cy:y0-8-i*12.5,r:4.6});
 el(s,'line',{class:'ax',x1:20,x2:X(d.T),y1:y0,y2:y0});[0,1,2,3,4].forEach(h=>{const x=X(h*3600);el(s,'line',{class:'ax',x1:x,x2:x,y1:y0,y2:y0+5});el(s,'text',{x,y:y0+21,'text-anchor':h?'middle':'start'},h===0?'Start':h+(h>1?' hours':' hour'))})});
// six single-row plots, common scale
D.noise['XT 161125'].ph=D.noise['XT 161125'].ph.filter(p=>p[1]<=80);const W=112;Object.entries(D.noise).forEach(([n,d])=>{const f=document.createElement('figure'),s=el(f,'svg',{viewBox:`-${W/2} -21 ${W} 42`,role:'img','aria-label':`${n}: ${d.ph.length} photons on ${new Set(d.ph.map(p=>p[1])).size} detector rows`}),ys=d.ph.map(p=>p[1]),xs=d.ph.map(p=>p[0]),mx=(Math.min(...xs)+Math.max(...xs))/2,my=(Math.min(...ys)+Math.max(...ys))/2,h=Math.max(...ys)-Math.min(...ys),k=h>36?36/h:1;
 d.ph.forEach(p=>el(s,'circle',{cx:p[0]-mx,cy:(my-p[1])*k,r:1.15}));const c=document.createElement('figcaption');c.textContent=n;const q=document.createElement('span');const R=new Set(ys).size,F=new Set(d.ph.map(p=>p[2])).size;q.textContent=`${d.ph.length} hits, ${R} row${R>1?'s':''}, ${F>1?F+' images':'one image'}`;c.append(q);f.append(c);$('#rows').append(f)});
// barcode, columns 560-620
{const s=$('#barcode'),L=54,CW=(960-L)/61,ob=['7921','19310','21990','23022'];s.setAttribute('viewBox','0 0 960 292');
 ob.forEach((o,i)=>{const v=D.cols[o].n.slice(0,61),m=Math.max(...v),y=i*50;el(s,'text',{x:0,y:y+26},D.cols[o].date.slice(0,4));v.forEach((q,j)=>{if(q)el(s,'rect',{x:L+j*CW,y,width:CW-.8,height:42,fill:'#10253d',opacity:Math.min(1,.1+.9*Math.sqrt(q/m))})})});
 const c={};xt.forEach(p=>{const i=c[p[0]]=(c[p[0]]||0)+1;el(s,'circle',{cx:L+(p[0]-560+.5)*CW-.4,cy:210+(i-1)*13,r:5,fill:'#d0341b'})});el(s,'text',{x:0,y:215},'Event')}
// folded light curve
{const s=$('#fold'),X=p=>44+p*318,Y=m=>150+m*1.75;s.setAttribute('viewBox','0 0 700 300');
 [[-50,'5% up'],[0,'Mean'],[50,'5% down']].forEach(([m,t])=>{el(s,'line',{class:'ax',x1:62,x2:690,y1:Y(m),y2:Y(m),'stroke-dasharray':m?'2 5':''});el(s,'text',{x:0,y:Y(m)+4},t)});
 [['zg',{fill:'#10253d'}],['zr',{fill:'#dfeaf3',stroke:'#10253d','stroke-width':1.6}]].forEach(([b,a])=>[0,1].forEach(o=>D.wd[b].forEach(q=>el(s,'circle',{cx:66+(q[0]+o)*310,cy:Y(q[1]),r:4,...a}))));
 [0,1,2].forEach(k=>el(s,'text',{x:66+k*310,y:290,'text-anchor':k===2?'end':k?'middle':'start'},k?(k*19.27).toFixed(1)+' h':'0 h'))}
})();
