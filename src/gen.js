// Build-time: turn spec SMILES into 2D drawing data (coords in px, labels, charges, wedges) + resolved arrows.
const spec=require('./spec.js');const fs=require('fs');
const S=20; // px per RDKit unit (bond 1.5 -> 30px)
require('@rdkit/rdkit')().then(R=>{
 const out={};const problems=[];
 for(const[id,panels]of Object.entries(spec)){out[id]=panels.map((P,pi)=>{
  const atoms=[],bonds=[];let x0=0;const spX=[];const parsed=[];
  P.sp.forEach((sp,si)=>{const o=typeof sp==='string'?{m:sp}:sp;let at=[],bd=[];
   if(o.m.startsWith('!')){const [txt,map]=o.m.slice(1).split(':');at=[{x:0,y:0,el:'',lab:txt,chg:0,rad:0,h:0,map:+map||0,text:1}]}
   else{const mol=R.get_mol(o.m,JSON.stringify({removeHs:false}));if(!mol){problems.push(id+' '+o.m);return}
    const mb=mol.get_molblock().split('\n');const js=JSON.parse(mol.get_json()).molecules[0];
    const [na,nb]=[+mb[3].slice(0,3),+mb[3].slice(3,6)];
    for(let i=0;i<na;i++){const l=mb[4+i];const x=+l.slice(0,10),y=+l.slice(10,20),el=l.slice(31,34).trim();const f=l.slice(34).trim().split(/\s+/).map(Number);
     const ja=js.atoms[i]||{};at.push({x:x*S,y:-y*S,el,chg:ja.chg||0,rad:ja.nRad||0,h:ja.impHs||0,map:f[9]||0})}
    for(let i=0;i<nb;i++){const l=mb[4+na+i];bd.push([+l.slice(0,3)-1,+l.slice(3,6)-1,+l.slice(6,9),+l.slice(9,12)])}}
   parsed.push({o,at,bd})});
  // which species does each map live in
  const spOf={};parsed.forEach((q,si)=>q.at.forEach(a=>{if(a.map)spOf[a.map]=si}));
  const ends=x=>Array.isArray(x)?x:[x];
  const contacts=parsed.map(()=>[]);
  (P.ar||[]).forEach(([f,t])=>{const all=[...ends(f),...ends(t)];const sps=new Set(all.map(m=>spOf[m]));if(sps.size<2)return;
   all.forEach(m=>{const si=spOf[m];const others=[...sps].filter(x=>x!==si);if(!others.length)return;contacts[si].push([m,others[0]>si?1:-1])})});
  parsed.forEach((q,si)=>{const{o,at,bd}=q;
   let rot=(o.r||0)*Math.PI/180;
   if(o.r==null&&contacts[si].length&&at.length>1){const cx=at.reduce((s,a)=>s+a.x,0)/at.length,cy=at.reduce((s,a)=>s+a.y,0)/at.length;
    let vx=0,vy=0,side=0;contacts[si].forEach(([m,sd])=>{const a=at.find(z=>z.map===m);if(a){vx+=a.x-cx;vy+=a.y-cy;side+=sd}});
    if(Math.hypot(vx,vy)>1){const want=side>=0?0:Math.PI;rot=want-Math.atan2(vy,vx)}}
   const c=Math.cos(rot),s=Math.sin(rot);at.forEach(a=>{const x=a.x*c-a.y*s,y=a.x*s+a.y*c;a.x=o.f?-x:x;a.y=y});
   const hw=a=>a.text?a.lab.length*4.6+4:(a.el!=='C'||!bd.some(b=>at[b[0]]===a||at[b[1]]===a))?(a.h?26:12)+(a.chg?8:0):(a.chg?14:4);
   const minx=Math.min(...at.map(a=>a.x-hw(a))),maxx=Math.max(...at.map(a=>a.x+hw(a))),ys=at.map(a=>a.y),cy=(Math.min(...ys)+Math.max(...ys))/2;
   const off=atoms.length,shift=x0-minx;
   at.forEach(a=>{a.x+=shift;a.y+=-cy+(o.dy||0);a.sp=si;atoms.push(a)});bd.forEach(b=>bonds.push([b[0]+off,b[1]+off,b[2],b[3]]));
   spX.push([x0,x0+maxx-minx]);x0+=maxx-minx+40;
  });
  const byMap={};atoms.forEach((a,i)=>{if(a.map){if(byMap[a.map]!=null)problems.push(id+' dup map '+a.map);byMap[a.map]=i}});
  const ref=x=>{if(Array.isArray(x))return x.map(m=>{if(byMap[m]==null)problems.push(id+' p'+pi+' missing map '+m);return byMap[m]});if(byMap[x]==null)problems.push(id+' p'+pi+' missing map '+x);return byMap[x]};
  const ar=(P.ar||[]).map(([f,t,o])=>[ref(f),ref(t),o&&o.h?1:0,o&&o.b?o.b:1]);
  const plus=spX.slice(0,-1).map((s,i)=>(s[1]+spX[i+1][0])/2);
  return{s:P.s,cap:P.cap||'',atoms:atoms.map(a=>[+a.x.toFixed(1),+a.y.toFixed(1),a.text?a.lab:a.el,a.chg,a.rad,a.h,a.text?1:0]),bonds,ar,plus,w:x0-40}})}
 fs.writeFileSync('/tmp/rd/mech.json',JSON.stringify(out));console.log('problems',problems);console.log('bytes',JSON.stringify(out).length)});
