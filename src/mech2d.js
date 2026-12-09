/* ---------- 2D arrow-pushing view ---------- */
const MECH=/*MECHJSON*/{};
const SUBN=n=>n<2?'':String(n).replace(/\d/g,d=>'₀₁₂₃₄₅₆₇₈₉'[d]);
function svgPanel(P,forExport){const A=P.atoms,B=P.bonds,deg=A.map(()=>[]);B.forEach(([a,b])=>{deg[a].push(b);deg[b].push(a)});
 const lab=A.map((a,i)=>a[6]||a[2]!=='C'||(deg[i].length===0));
 const u=(p,q)=>{const dx=q[0]-p[0],dy=q[1]-p[1],l=Math.hypot(dx,dy)||1;return[dx/l,dy/l]};
 const away=i=>{let x=0,y=0;deg[i].forEach(j=>{const d=u(A[i],A[j]);x-=d[0];y-=d[1]});const l=Math.hypot(x,y);return l<.2?null:[x/l,y/l]};
 let g='',minx=1e9,maxx=-1e9,miny=1e9,maxy=-1e9;const ext=(x,y)=>{minx=Math.min(minx,x);maxx=Math.max(maxx,x);miny=Math.min(miny,y);maxy=Math.max(maxy,y)};
 A.forEach(a=>ext(a[0],a[1]));
 const INK='#13233a';
 // bonds
 B.forEach(([a,b,o,st])=>{let p=[A[a][0],A[a][1]],q=[A[b][0],A[b][1]];const d=u(p,q),n=[-d[1],d[0]];
  if(lab[a])p=[p[0]+d[0]*9,p[1]+d[1]*9];if(lab[b])q=[q[0]-d[0]*9,q[1]-d[1]*9];
  const ln=(o1,x1,y1,x2,y2)=>`<line x1="${(x1+n[0]*o1).toFixed(1)}" y1="${(y1+n[1]*o1).toFixed(1)}" x2="${(x2+n[0]*o1).toFixed(1)}" y2="${(y2+n[1]*o1).toFixed(1)}"/>`;
  if(st===1){g+=`<polygon fill="${INK}" points="${p[0]},${p[1]} ${(q[0]+n[0]*3.6).toFixed(1)},${(q[1]+n[1]*3.6).toFixed(1)} ${(q[0]-n[0]*3.6).toFixed(1)},${(q[1]-n[1]*3.6).toFixed(1)}"/>`;return}
  if(st===6){for(let k=1;k<=6;k++){const t=k/6,w=3.6*t,x=p[0]+(q[0]-p[0])*t,y=p[1]+(q[1]-p[1])*t;g+=`<line x1="${(x+n[0]*w).toFixed(1)}" y1="${(y+n[1]*w).toFixed(1)}" x2="${(x-n[0]*w).toFixed(1)}" y2="${(y-n[1]*w).toFixed(1)}"/>`}return}
  if(o===2)g+=ln(2.7,...p,...q)+ln(-2.7,...p,...q);else if(o===3)g+=ln(0,...p,...q)+ln(4.4,...p,...q)+ln(-4.4,...p,...q);else g+=ln(0,...p,...q)});
 // labels
 let t='';A.forEach((a,i)=>{const[x,y,el,chg,rad,h,tx]=a;
  if(lab[i]){if(tx){t+=`<text x="${x}" y="${y+5}" text-anchor="middle" class="tx">${el}</text>`;ext(x-el.length*4.5,y);ext(x+el.length*4.5,y);return}
   const ad=away(i),hs=h?'H'+SUBN(h):'';const left=hs&&(deg[i].length?(ad&&ad[0]<-.3):el==='O'||el==='S');
   t+=`<text x="${x}" y="${y+5.5}" text-anchor="middle">${el}</text>`;
   if(hs){t+=left?`<text x="${x-7}" y="${y+5.5}" text-anchor="end">${hs}</text>`:`<text x="${x+7}" y="${y+5.5}" text-anchor="start">${hs}</text>`;ext(left?x-24:x+24,y)}}
  if(chg){const s=chg>0?(chg>1?chg+'+':'+'):'−';const ad=away(i)||[.7,-.7];const cx=lab[i]?x+(h&&!(ad&&ad[0]<-.3)?22:10):x+ad[0]*12,cy=lab[i]?y-9:y+ad[1]*12;
   t+=`<circle cx="${cx}" cy="${cy}" r="${s.length>1?7.5:6}" fill="#fff" stroke="${INK}" stroke-width="1.1"/><text x="${cx}" y="${cy+3.6}" text-anchor="middle" class="ch">${s}</text>`;ext(cx+8,cy-8)}
  if(rad){const ad=away(i)||[0,-1];const cx=x+ad[0]*(lab[i]?12:9),cy=y+ad[1]*(lab[i]?12:9);t+=`<circle cx="${cx}" cy="${cy}" r="2.3" fill="${INK}"/>`}});
 // arrows
 const pos=i=>[A[i][0],A[i][1]];let cx0=0,cy0=0;A.forEach(a=>{cx0+=a[0];cy0+=a[1]});cx0/=A.length;cy0/=A.length;
 const bonded=(a,b)=>B.some(x=>(x[0]===a&&x[1]===b)||(x[0]===b&&x[1]===a));
 let ar='';P.ar.forEach(([f,to,h,bend])=>{const tgt=Array.isArray(to)?(()=>{const p=pos(to[0]),q=pos(to[1]);return[(p[0]+q[0])/2,(p[1]+q[1])/2]})():pos(to);
  let S;if(Array.isArray(f)){const p=pos(f[0]),q=pos(f[1]);S=[(p[0]+q[0])/2,(p[1]+q[1])/2]}
  else{let d=away(f);const tw=u(pos(f),tgt);if(!d)d=tw;else{d=[d[0]*.6+tw[0]*.4,d[1]*.6+tw[1]*.4];const l=Math.hypot(...d);d=[d[0]/l,d[1]/l]}
   if(lab[f]&&A[f][5]&&!A[f][6]){const ad=away(f),hl=deg[f].length?(ad&&ad[0]<-.3):(A[f][2]==='O'||A[f][2]==='S');if((hl&&d[0]<.2)||(!hl&&d[0]>-.2)){d=[0,tgt[1]>=A[f][1]?1:-1]}}
   const r=lab[f]?12:8,lp=[A[f][0]+d[0]*r,A[f][1]+d[1]*r],np=[-d[1],d[0]];
   if(!h)ar+=`<circle cx="${(lp[0]+np[0]*3).toFixed(1)}" cy="${(lp[1]+np[1]*3).toFixed(1)}" r="1.9" fill="${INK}"/><circle cx="${(lp[0]-np[0]*3).toFixed(1)}" cy="${(lp[1]-np[1]*3).toFixed(1)}" r="1.9" fill="${INK}"/>`;
   S=[A[f][0]+d[0]*(r+5),A[f][1]+d[1]*(r+5)]}
  let E=tgt;if(!Array.isArray(to)){const d=u(S,tgt);E=[tgt[0]-d[0]*(lab[to]?13:8),tgt[1]-d[1]*(lab[to]?13:8)]}
  else if(bonded(to[0],to[1])){/* onto an existing bond: stop at its midpoint */}
  const L=Math.hypot(E[0]-S[0],E[1]-S[1]),dd=u(S,E),nn=[-dd[1],dd[0]],k=Math.max(18,L*.42),M=[(S[0]+E[0])/2,(S[1]+E[1])/2];
  let c1=[M[0]+nn[0]*k,M[1]+nn[1]*k],c2=[M[0]-nn[0]*k,M[1]-nn[1]*k];
  let C=Math.hypot(c1[0]-cx0,c1[1]-cy0)>=Math.hypot(c2[0]-cx0,c2[1]-cy0)?c1:c2;if(bend<0)C=C===c1?c2:c1;
  ext(C[0],C[1]);const col=h?'#8b3fd9':'#2f6df6';
  const td=u(C,E),tn=[-td[1],td[0]],hl=8,hw=4.2,base=[E[0]-td[0]*hl,E[1]-td[1]*hl];
  const head=h?`${E[0].toFixed(1)},${E[1].toFixed(1)} ${(base[0]+tn[0]*hw).toFixed(1)},${(base[1]+tn[1]*hw).toFixed(1)} ${base[0].toFixed(1)},${base[1].toFixed(1)}`:`${E[0].toFixed(1)},${E[1].toFixed(1)} ${(base[0]+tn[0]*hw).toFixed(1)},${(base[1]+tn[1]*hw).toFixed(1)} ${(base[0]-tn[0]*hw).toFixed(1)},${(base[1]-tn[1]*hw).toFixed(1)}`;
  ar+=`<path d="M${S[0].toFixed(1)} ${S[1].toFixed(1)} Q${C[0].toFixed(1)} ${C[1].toFixed(1)} ${base[0].toFixed(1)} ${base[1].toFixed(1)}" fill="none" stroke="${col}" stroke-width="1.8" stroke-linecap="round"/><polygon points="${head}" fill="${col}"/>`});
 P.plus.forEach(x=>{t+=`<text x="${x}" y="6" text-anchor="middle" class="pl">+</text>`});
 const pad=16,vx=minx-pad,vy=miny-pad,vw=maxx-minx+2*pad,vh=maxy-miny+2*pad;
 return{w:vw,h:vh,svg:`<svg xmlns="http://www.w3.org/2000/svg" viewBox="${vx.toFixed(1)} ${vy.toFixed(1)} ${vw.toFixed(1)} ${vh.toFixed(1)}" width="${vw.toFixed(0)}" height="${vh.toFixed(0)}" font-family="Plus Jakarta Sans, Arial, sans-serif"><style>text{font-size:15px;font-weight:600;fill:${INK}}.ch{font-size:11px;font-weight:700}.pl{font-size:20px;font-weight:500}.tx{font-size:15px;font-weight:700}</style><g stroke="${INK}" stroke-width="1.6" stroke-linecap="round">${g}</g>${ar}${t}</svg>`}}
let mode2d=false,cur2d=-1;
function mechRender(){const M=MECH[rx.id]||[];cur2d=-1;
 $('#strip').innerHTML=M.length?M.map((P,i)=>{const r=svgPanel(P),sc=1.3,sv=r.svg.replace(/width="(\d+)" height="(\d+)"/,(m,w,h)=>`width="${Math.round(w*sc)}" height="${Math.round(h*sc)}"`);return(i?'<span class="rarr" aria-hidden="true">→</span>':'')+`<button type="button" class="p2" data-p="${i}" aria-label="Step ${P.s+1}: ${esc(P.cap)}"><span class="p2n">Step ${P.s+1}</span>${sv}<span class="p2c">${esc(P.cap)}</span></button>`}).join(''):'<p class="empty">No 2D drawing yet for this reaction.</p>'}
function setMode(m){mode2d=m;$('#mech2d').hidden=!m;$('#hintRot').hidden=m;document.querySelectorAll('#viewSw button').forEach(b=>b.setAttribute('aria-pressed',(b.dataset.m==='2d')===m));cur2d=-1;try{localStorage.setItem('rl-mode',m?'2d':'3d')}catch(e){}}
$('#viewSw').addEventListener('click',e=>{const b=e.target.closest('[data-m]');if(b)setMode(b.dataset.m==='2d')});
$('#strip').addEventListener('click',e=>{const b=e.target.closest('[data-p]');if(!b)return;const P=MECH[rx.id][+b.dataset.p];const i=Math.max(0,Math.min(rx.steps.length-1,P.s));t=(rx.steps[i][0]+rx.steps[i][1])/2;playing=false});
function sync2d(){if(!mode2d)return;const M=MECH[rx.id]||[];const si=stepIdx();let k=-1;M.forEach((P,i)=>{if(P.s<=si)k=i});if(k<0)k=0;
 if(k!==cur2d){cur2d=k;document.querySelectorAll('#strip .p2').forEach((b,i)=>b.classList.toggle('on',i===k));const el=document.querySelectorAll('#strip .p2')[k];if(el)el.scrollIntoView({inline:'center',block:'nearest',behavior:RM?'auto':'smooth'})}}
$('#copy2d').onclick=async()=>{const M=MECH[rx.id]||[];if(!M.length)return;const parts=M.map(P=>svgPanel(P,true));const gap=56,H=Math.max(...parts.map(p=>p.h))+60;let x=24,body='';
 parts.forEach((p,i)=>{if(i){body+=`<text x="${x+gap/2-28}" y="${H/2+8}" font-size="28" fill="#5b6878" font-family="Arial">→</text>`;x+=gap}
  body+=`<g transform="translate(${x},${(H-30-p.h)/2})">${p.svg.replace('<svg ','<svg x="0" y="0" ')}</g><text x="${x+p.w/2}" y="${H-14}" text-anchor="middle" font-size="13" fill="#5b6878" font-family="Arial">${esc(M[i].cap)}</text>`;x+=p.w});
 const W=x+24,svg=`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H+40}"><rect width="100%" height="100%" fill="#fff"/><text x="24" y="30" font-size="18" font-weight="700" fill="#13233a" font-family="Arial">${esc(rx.name)}</text><g transform="translate(0,40)">${body}</g></svg>`;
 const img=new Image();img.onload=async()=>{const c=document.createElement('canvas');c.width=W*2;c.height=(H+40)*2;const k=c.getContext('2d');k.scale(2,2);k.drawImage(img,0,0);
  c.toBlob(async b=>{const btn=$('#copy2d'),old=btn.textContent;try{await navigator.clipboard.write([new ClipboardItem({'image/png':b})]);btn.textContent='Copied'}catch(e){try{const dl=window.claude&&window.claude.use?await window.claude.use('downloads'):null;if(dl){await dl.save({filename:rx.id+'-mechanism.png',data:b})}else{const a=document.createElement('a');a.href=URL.createObjectURL(b);a.download=rx.id+'-mechanism.png';document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),4000)}btn.textContent='Saved'}catch(e2){btn.textContent='Couldn’t copy'}}setTimeout(()=>btn.textContent=old,1800)},'image/png')};
 img.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(svg)};
