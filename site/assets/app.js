(()=>{const D=window.DATA,N='http://www.w3.org/2000/svg',$=(s,r=document)=>r.querySelector(s);
const el=(p,t,a,x)=>{const e=document.createElementNS(N,t);for(const k in a)e.setAttribute(k,a[k]);if(x!=null)e.textContent=x;p.append(e);return e};
const med=a=>[...a].sort((x,y)=>x-y)[a.length>>1];
const xt=D.noise['XT 160625'].ph;
document.documentElement.classList.add('js');
// quiz
{const q=$('#quiz'),s=$('.plate svg'),my=med(xt.map(p=>p[1]));
[...new Set(xt.map(p=>p[1]))].forEach(y=>el(s,'rect',{x:-40,width:80,y:my-y-.14,height:.28}));
document.querySelectorAll('.plate').forEach(b=>b.onclick=()=>{if(q.classList.contains('done'))return;q.classList.add('done');
 document.querySelectorAll('.cap').forEach(c=>c.textContent=c.dataset.after);
 const v=$('.verdict'),w=document.createElement('b');w.textContent=b.dataset.k==='real'?'You got it. ':'That’s camera noise. ';
 v.append(w,'The real burst put 32 photons on 27 different rows. The noise, published as a flash, put 19 hits on only seven rows, drawn here in gold. That was frame 511, which this site is named after.')})}
// photon arrival dots
document.querySelectorAll('.flash').forEach(a=>{const d=D.real[a.dataset.name],s=$('svg',a),W=760,bin=200,r=5.6,X=t=>20+t/15000*(W-40),c={};
 d.t.forEach(t=>{const k=Math.floor(t/bin);c[k]=(c[k]||0)+1});const m=Math.max(...Object.values(c)),H=m*12.5+52,y0=H-40;s.setAttribute('viewBox',`0 0 ${W} ${H}`);
 for(const k in c)for(let i=0;i<c[k];i++)el(s,'circle',{cx:X((+k+.5)*bin),cy:y0-8-i*12.5,r:4.6});
 el(s,'line',{class:'ax',x1:20,x2:X(d.T),y1:y0,y2:y0});[0,1,2,3,4].filter(h=>h*3600<=d.T).forEach(h=>{const x=X(h*3600);el(s,'line',{class:'ax',x1:x,x2:x,y1:y0,y2:y0+5});el(s,'text',{x,y:y0+(innerWidth<760?32:23),'text-anchor':h?'middle':'start'},h===0?'Start':h+(h>1?' hours':' hour'))})});
// six single-row plots, common scale
D.noise['XT 161125'].ph=D.noise['XT 161125'].ph.filter(p=>p[1]<=80);const W=112;Object.entries(D.noise).forEach(([n,d])=>{const f=document.createElement('figure'),s=el(f,'svg',{viewBox:`-${W/2} -21 ${W} 42`,role:'img','aria-label':`${n}: ${d.ph.length} photons on ${new Set(d.ph.map(p=>p[1])).size} detector rows`}),ys=d.ph.map(p=>p[1]),xs=d.ph.map(p=>p[0]),mx=(Math.min(...xs)+Math.max(...xs))/2,my=(Math.min(...ys)+Math.max(...ys))/2,h=Math.max(...ys)-Math.min(...ys),k=h>36?36/h:1;
 d.ph.forEach(p=>el(s,'circle',{cx:p[0]-mx,cy:(my-p[1])*k,r:1.15}));const c=document.createElement('figcaption');c.textContent=n;const q=document.createElement('span');const R=new Set(ys).size,F=new Set(d.ph.map(p=>p[2])).size;q.textContent=`${d.ph.length} hits, ${R} row${R>1?'s':''}, ${F>1?F+' images':'one image'}`;c.append(q);f.append(c);$('#rows').append(f)});
// barcode, columns 560-620
{const s=$('#barcode'),L=54,CW=(960-L)/61,ob=['7921','19310','21990','23022'];s.setAttribute('viewBox','0 0 960 292');
 ob.forEach((o,i)=>{const v=D.cols[o].n.slice(0,61),m=Math.max(...v),y=i*50;el(s,'text',{x:0,y:y+26},D.cols[o].date.slice(0,4));v.forEach((q,j)=>{if(q)el(s,'rect',{x:L+j*CW,y,width:CW-.8,height:42,fill:'#050607',opacity:Math.min(1,.1+.9*Math.sqrt(q/m))})})});
 const c={};xt.forEach(p=>{const i=c[p[0]]=(c[p[0]]||0)+1;el(s,'circle',{cx:L+(p[0]-560+.5)*CW-.4,cy:210+(i-1)*13,r:5.4,fill:'#050607'})});el(s,'text',{x:0,y:215},'Event')}
// folded light curve
{const s=$('#fold'),Y=m=>190+m*2.9;s.setAttribute('viewBox','0 0 1400 430');
 [[-50,'5% up'],[0,'Mean'],[50,'5% down']].forEach(([m,t])=>{el(s,'line',{class:'ax',x1:90,x2:1390,y1:Y(m),y2:Y(m),'stroke-dasharray':m?'2 5':''});el(s,'text',{x:0,y:Y(m)+4},t)});
 [['zr',{fill:'#ffc814',stroke:'#050607','stroke-width':1.8,r:6}],['zg',{fill:'#050607',r:6}]].forEach(([b,a])=>[0,1].forEach(o=>D.wd[b].forEach(q=>el(s,'circle',{cx:95+(q[0]+o)*645,cy:Y(q[1]),...a}))));
 [0,1,2].forEach(k=>el(s,'text',{x:95+k*645,y:424,'text-anchor':k===2?'end':k?'middle':'start'},k?(k*19.27).toFixed(1)+' h':'0 h'))}
// entrances
{const t=[];document.querySelectorAll('main section:not(.hero)').forEach(z=>z.querySelectorAll('h2,h3,.lead p,.qhead p,.plate,.flash figure,.rows figure,dl div,.code p,.code figure,.star figure,.star p,.big,.acts,.check li').forEach(e=>{e.classList.add('in');t.push(e)}));
const o=new IntersectionObserver(a=>a.filter(e=>e.isIntersecting).forEach((e,i)=>{e.target.style.transitionDelay=i*70+'ms';e.target.classList.add('on');o.unobserve(e.target);setTimeout(()=>{e.target.classList.remove('in','on');e.target.style.transitionDelay=''},1700+i*70)}),{rootMargin:'0px 0px -6% 0px'});t.forEach(e=>o.observe(e))}
})();
