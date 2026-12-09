/* ---------- vector helpers ---------- */
const A=(a,b)=>[a[0]+b[0],a[1]+b[1],a[2]+b[2]],S=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]],M=(a,k)=>[a[0]*k,a[1]*k,a[2]*k],
D=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2],X=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],
L=a=>Math.hypot(a[0],a[1],a[2]),N=a=>{const l=L(a)||1;return M(a,1/l)},LP=(a,b,t)=>A(a,M(S(b,a),t));
const cl=x=>x<0?0:x>1?1:x,sm=x=>x*x*(3-2*x),sg=(t,a,b)=>sm(cl((t-a)/(b-a))),win=(t,a,b,c,d)=>sg(t,a,b)*(1-sg(t,c,d));
const T3=1/3,S3=Math.sqrt(8/9),rad=Math.PI/180;
const sl=(a,b,t)=>N(LP(a,b,t));
function umb(ax,s,ref=[0,0,1]){const a=N(ax);let u=X(a,ref);if(L(u)<.15)u=X(a,[0,1,0]);u=N(u);const w=X(a,u),r=Math.sqrt(Math.max(0,1-s*s));
  return[0,1,2].map(i=>{const p=i*2.0944;return N(A(M(a,s),A(M(u,r*Math.cos(p)),M(w,r*Math.sin(p)))))})}
function tet2(a,b){const m=M(A(a,b),-.5),n=N(X(a,b)),h=Math.sqrt(Math.max(0,1-D(m,m)));return[N(A(m,M(n,h))),N(S(m,M(n,h)))]}
function pair(P,Q){return D(P[0],Q[0])+D(P[1],Q[1])>=D(P[0],Q[1])+D(P[1],Q[0])?Q:[Q[1],Q[0]]}
const dir=(sx,phi)=>{const r=Math.sqrt(1-sx*sx);return[sx,r*Math.sin(phi*rad),r*Math.cos(phi*rad)]};
function sp2pair(u,n){const w=N(X(n,u));return[N(A(M(u,-.5),M(w,.866))),N(A(M(u,-.5),M(w,-.866)))]}

class Fr{constructor(){this.at=[];this.bd=[];this.ar=[];this.orb=[];this.ch={};this.st=null;this.m=[]}
  a(e,p){this.at.push({e,p});return this.at.length-1}
  b(i,j,o=1){this.bd.push([i,j,o])}
  h(i,d,len=1.09){const k=this.a('H',A(this.at[i].p,M(d,len)));this.b(i,k);return k}
  c(i,s){this.ch[i]=s}
  arrow(f,t,v,h){const bad=x=>x===-1||(Array.isArray(x)&&x.includes(-1));if(v>.02&&!bad(f)&&!bad(t))this.ar.push({f,t,v,h})}
  o(i,d,s,v,kind,ph=1){if(v>.02)this.orb.push({i,d,s,v,kind,ph})}
  P(i){return this.at[i].p}}
function alkyl(F,pi,d,n,ref=[1,0,0],out){const c=F.a('C',A(F.P(pi),M(d,1.54)));F.b(pi,c);const ds=umb(d,T3,ref);
  if(n>1){const k=out?ds.reduce((b,x,i)=>D(x,out)>D(ds[b],out)?i:b,0):0;alkyl(F,c,ds[k],n-1,ref,out);ds.forEach((x,i)=>{if(i!==k)F.h(c,x)})}else ds.forEach(x=>F.h(c,x));return c}

/* ---------- reaction library ---------- */
const RX=[
{id:'sn2',name:'SN2: backside attack',short:'SN2',eq:'(<i>R</i>)-2-bromobutane + Nu<sup>−</sup> (CN<sup>−</sup>, OH<sup>−</sup> or HS<sup>−</sup>) → inverted product + Br<sup>−</sup>',tag:['Inversion','Backside attack'],makes:['R–Nuc','Alcohol'],faces:['CN⁻','OH⁻','HS⁻'],faceL:'Nucleophile',
 keys:['sn2','backside','walden','inversion','cyanide','cn','nacn','kcn','iodide','azide','n3','hs','thiolate'],
 ctr:[0,0,0],r:15,view:[.25,.55,1],
 views:[['Along Nu–C–Br axis',[-1,.02,.02]],['Side',[0,.3,1]]],
 steps:[[0,.2,'The nucleophile lines up behind carbon','The nucleophile (switch between CN⁻, OH⁻ and HS⁻ above) approaches 180° from the C–Br bond. The front is blocked by Br, and the back is where the empty σ* orbital of C–Br is biggest (the blue lobe).'],
  [.2,.46,'New bond forms as the old one breaks','There is only one step and no intermediate. The bond to the nucleophile grows while C–Br stretches.'],
  [.46,.56,'Transition state','Carbon is briefly five-coordinate (trigonal bipyramidal). The H, CH₃ and ethyl lie flat in one plane, with Nu and Br half-bonded on opposite sides. Both reactants are in this step, so rate = k[RBr][Nu⁻].'],
  [.56,.8,'The umbrella flips','The three groups snap through to the other side like an umbrella in the wind. This is Walden inversion: check the R/S label below.'],
  [.8,1,'Bromide leaves','Br⁻ is a weak base, so it is a good leaving group. A tosylate (OTs) works the same way and is an even better leaving group.']],
 E:[[0,.3,'Reactants'],[.5,1,'TS ‡'],[1,.08,'Products']],
 build(t,face=0){const F=new Fr();const NU=[['C',1.47],['O',1.43],['S',1.82]][face]||['C',1.47];const p1=sg(t,.2,.5),p2=sg(t,.5,.8),s=-T3+T3*p1+T3*p2;
  const c=F.a('C',[0,0,0]);const dN=6-2.7*sg(t,0,.2)-1.3*p1-.53*p2,dBr=1.94+.46*p1+.6*p2+2.8*sg(t,.8,1);
  const br=F.a('Br',[dBr,0,0]);F.b(c,br,1-.5*p1-.5*p2);
  const cn=F.a(NU[0],[-dN-NU[1]+1.47,0,0]);F.b(c,cn,.5*p1+.5*p2);if(face===0){const n=F.a('N',[-dN-1.16,0,0]);F.b(cn,n,3)}else F.h(cn,N([-.33,.94,0]),face===1?.96:1.34);
  const h=F.h(c,dir(s,90)),me=alkyl(F,c,dir(s,210),1),et=alkyl(F,c,dir(s,330),2,[0,0,1],dir(0,330));
  if(p1<.5)F.c(cn,'−');else if(p2<.5){F.c(cn,'δ−');F.c(br,'δ−')}else F.c(br,'−');
  const v=win(t,.06,.14,.44,.5);F.arrow(cn,c,v);F.arrow([c,br],br,v);
  F.o(c,[-1,0,0],1.25,win(t,0,.04,.36,.48),'lobe',1);
  if(t<.44)F.st={c,p:[br,et,me,h]};else if(t>.56)F.st={c,p:[cn,et,me,h]};
  F.m=[['C–Br distance',[c,br]],['C–Nu distance',[c,cn]],['Nu–C–Br angle',[cn,c,br]]];return F}},

{id:'sn1',name:'SN1: carbocation first',short:'SN1',tag:['Racemization','A flat carbocation can be attacked from either face'],makes:['Alcohol','R–Nuc'],eq:'3-bromo-3-methylhexane + H<sub>2</sub>O → 3-methylhexan-3-ol + H<sub>3</sub>O<sup>+</sup> + Br<sup>−</sup>',
 keys:['sn1','e1','carbocation','racemic','racemization','solvolysis','tertiary','tert','3-bromo','3-methyl','2-methyl','water','h2o','ethanol','methanol','etoh','meoh','solvolysis'],
 ctr:[0,0,0],r:19,view:[.3,.6,1],faces:['Back face','Front face'],faceL:'Water attacks',
 views:[['Along C–Br axis',[1,.02,.02]],['Side',[0,.3,1]]],
 steps:[[0,.3,'Ionization (slow step)','C–Br breaks on its own and Br leaves with both electrons. Only the substrate is in this step, so rate = k[RBr]. Tertiary works best: three alkyl groups stabilize the cation.'],
  [.3,.42,'Flat carbocation','Carbon is now sp², trigonal planar, with an empty p orbital (white lobes) open on both faces.'],
  [.42,.6,'Water attacks','Water can add to either lobe. Switch the attack face: one face gives inversion, the other retention, so a chiral substrate gives a nearly racemic product.'],
  [.6,.85,'Deprotonation','A second water pulls the extra H⁺ off the oxonium ion.'],
  [.85,1,'Tertiary alcohol','Products: 3-methylhexan-3-ol, H₃O⁺ and Br⁻.']],
 E:[[0,.22,'Reactant'],[.16,1,'TS1 ‡'],[.36,.68,'Carbocation'],[.5,.78,'TS2 ‡'],[.64,.36,'Oxonium'],[.74,.48,'TS3 ‡'],[1,.06,'Products']],
 build(t,face){const F=new Fr();const side=face?1:-1;const p1=sg(t,.03,.3),pa=sg(t,.42,.6),pd=sg(t,.66,.82);
  const s=-T3+T3*p1+(-side*T3)*pa;
  const c=F.a('C',[0,0,0]);const dr=sg(t,.1,.35);const br=F.a('Br',[1.94+3.3*p1,3.5*dr,2.5*dr]);F.b(c,br,1-p1);
  const me=alkyl(F,c,dir(s,90),1),et=alkyl(F,c,dir(s,210),2,[1,0,0],dir(0,210)),pr=alkyl(F,c,dir(s,330),3,[1,0,0],dir(0,330));
  const ax=[side,0,0];const dW=6.5-2.5*sg(t,.3,.42)-2.5*pa;const o1=F.a('O',M(ax,dW));F.b(c,o1,pa);
  const ud=umb(ax,.41-.08*pa),hk=ud[1],o1p=F.P(o1);
  const wd=N(A(hk,M(ax,.8))),D2=6-3*sg(t,.58,.66)-.1*pd+3*sg(t,.84,1);const o2=F.a('O',A(o1p,M(wd,D2)));
  const hK=F.a('H',LP(A(o1p,M(hk,.96)),A(F.P(o2),M(wd,-.98)),pd));F.b(o1,hK,1-pd);F.b(o2,hK,pd);
  F.h(o1,ud[2],.96);const u2=umb(wd,.41-.08*pd);F.h(o2,u2[1],.96);F.h(o2,u2[2],.96);
  if(p1>.5&&pa<.5)F.c(c,'+');if(p1>.5)F.c(br,'−');if(pa>.5&&pd<.5)F.c(o1,'+');if(pd>.5)F.c(o2,'+');
  const v=win(t,0,.04,.14,.2);F.arrow([c,br],br,v);const v2=win(t,.38,.43,.5,.55);F.arrow(o1,c,v2);
  const v3=win(t,.6,.65,.72,.76);F.arrow(o2,hK,v3);F.arrow([o1,hK],o1,v3);
  F.o(c,[1,0,0],1.05,win(t,.18,.28,.46,.54),'empty');
  if(t<.1)F.st={c,p:[br,pr,et,me]};else if(t>.56)F.st={c,p:[o1,pr,et,me]};else F.st={c,p:null};
  F.m=[['C–Br distance',[c,br]],['C–O distance',[c,o1]]];return F}},

{id:'e2',name:'E2: anti-periplanar elimination',short:'E2',tag:['Zaitsev alkene','H and leaving group anti-periplanar'],makes:['Alkene'],eq:'2-bromobutane + OH<sup>−</sup> → <i>trans</i>-2-butene + H<sub>2</sub>O + Br<sup>−</sup>',
 keys:['e2','elimination','anti','periplanar','zaitsev','alkene','tbuo','tert-butoxide','kotbu','lda','ethoxide','etoneu','oet','methoxide','ome','oh','hydroxide','naoh','koh','heat','base'],
 ctr:[0,.3,0],r:15,view:[.35,.45,1],
 views:[['Newman (down C2→C3)',[-1,.02,.03]],['Side',[0,.2,1]]],
 steps:[[0,.25,'Line up anti-periplanar','The H being removed and the Br must be 180° apart (anti-periplanar). Click the Newman view: H points up, Br points down, and the two CH₃ groups are anti.'],
  [.25,.75,'One concerted step','The base pulls off H, the C–H electrons swing in to make the π bond, and Br leaves, all at once. Rate = k[RBr][base]. Watch the two p orbitals line up into the π bond.'],
  [.75,1,'trans-2-Butene','The CH₃ groups were anti in the reacting conformer, so they end up on opposite sides of the C=C: the E (trans) alkene. It is also the Zaitsev (more substituted) product.']],
 E:[[0,.3,'Reactants'],[.5,1,'TS ‡'],[1,.12,'Products']],
 build(t){const F=new Fr();const p=sg(t,.25,.75),aw=sg(t,.75,1);const Lc=1.54-.2*p,sx=-T3-(.5-T3)*p;
  const c2=F.a('C',[-Lc/2,0,0]),c3=F.a('C',[Lc/2,0,0]);F.b(c2,c3,1+p);
  const d2=ph=>dir(sx,ph),d3=ph=>{const d=dir(sx,ph);return[-d[0],d[1],d[2]]};
  const dBr=[-T3,-S3,0];const br=F.a('Br',A(F.P(c2),M(dBr,1.94+.9*p+3*aw)));F.b(c2,br,1-p);
  F.h(c2,d2(150+30*p));const c1=alkyl(F,c2,d2(30-30*p),1);
  F.h(c3,d3(330+30*p));const c4=alkyl(F,c3,d3(210-30*p),1);
  const dH=[T3,S3,0],c3p=F.P(c3),Dd=5.5-2.2*sg(t,0,.25)-.3*p+3*aw;const o=F.a('O',A(c3p,M(dH,Dd)));
  const ha=F.a('H',LP(A(c3p,M(dH,1.09)),A(F.P(o),M(dH,-.96)),p));F.b(c3,ha,1-p);F.b(o,ha,p);F.h(o,N(A(M(dH,.26),[0,0,.97])),.96);
  if(p<.5)F.c(o,'−');else F.c(br,'−');
  const v=win(t,.12,.2,.45,.55);F.arrow(o,ha,v);F.arrow([c3,ha],[c2,c3],v);F.arrow([c2,br],br,v);
  const vp=sg(t,.38,.62);F.o(c2,[0,1,0],.8,vp,'p',1);F.o(c3,[0,1,0],.8,vp,'p',1);
  F.m=[['H–C–C–Br dihedral',[ha,c3,c2,br]],['C–C bond',[c2,c3]],['CH₃–C–C–CH₃ dihedral',[c1,c2,c3,c4]]];return F}},

{id:'markovnikov',name:'Adding HBr to an alkene (Markovnikov)',short:'HBr + alkene',tag:['Markovnikov','More stable carbocation'],makes:['Alkyl halide'],eq:'propene + HBr → 2-bromopropane',
 keys:['markovnikov','hbr','hcl','hi','hx','propene','ethene','alkene','butene','electrophilic','addition','hydrohalogenation','propylene'],
 ctr:[0,.9,0],r:15,view:[.35,.35,1],
 views:[['Side',[0,.15,1]],['Down the C=C',[1,.15,.05]]],
 steps:[[0,.15,'π electrons meet the proton','The C=C π bond (blue lobes) sits above and below the plane, so it is electron-rich. H–Br is polarized Hδ+–Brδ−.'],
  [.15,.45,'Protonation (slow step)','The π bond grabs H⁺ and puts it on C1, the CH₂ end. That leaves the + on C2, a secondary carbocation, which is more stable than a primary one. That is the reason behind Markovnikov’s rule.'],
  [.45,.6,'Carbocation intermediate','C2 is flat with an empty p orbital. Br⁻ drifts over to it.'],
  [.6,.88,'Bromide attacks','Br⁻ bonds to C2. Either face works; here both faces give the same achiral product.'],
  [.88,1,'2-Bromopropane','H went to the carbon that already had more H; Br went to the more substituted carbon.']],
 E:[[0,.35,'Reactants'],[.3,1,'TS1 ‡'],[.52,.6,'Carbocation'],[.74,.7,'TS2 ‡'],[1,.05,'Product']],
 build(t){const F=new Fr();const p1=sg(t,.15,.45),m=sg(t,.45,.6),p2=sg(t,.6,.88);const Lc=1.34+.14*p1+.06*p2;
  const c1=F.a('C',[-Lc/2,0,0]),c2=F.a('C',[Lc/2,0,0]);F.b(c1,c2,2-p1);
  const hb1=N([-T3,S3,0]),hb2=N([T3,S3,0]);
  const s1=[[-.5,0,.866],[-.5,0,-.866]],t1=pair(s1,tet2([1,0,0],hb1));F.h(c1,sl(s1[0],t1[0],p1));F.h(c1,sl(s1[1],t1[1],p1));
  const s2=[[.5,0,.866],[.5,0,-.866]],t2=pair(s2,tet2([-1,0,0],hb2));const me=alkyl(F,c2,sl(s2[0],t2[0],p2),1,[0,1,0]);F.h(c2,sl(s2[1],t2[1],p2));
  const c1p=F.P(c1),dH=4.2-1.2*sg(t,0,.15)-1.91*p1;const hn=F.a('H',A(c1p,M(hb1,dH)));F.b(c1,hn,p1);
  let bp;if(t<.6){bp=LP(A(c1p,M(hb1,dH+1.41+1.6*p1)),A(F.P(c2),M(hb2,3.2)),m);bp=A(bp,[0,1.2*Math.sin(Math.PI*m),0])}
  else bp=A(F.P(c2),M(hb2,3.2-1.26*p2));
  const br=F.a('Br',bp);F.b(hn,br,1-p1);F.b(c2,br,p2);
  if(p1<.3){F.c(hn,'δ+');F.c(br,'δ−')}if(p1>.5&&p2<.5){F.c(c2,'+');F.c(br,'−')}
  const v1=win(t,.05,.12,.38,.45);F.arrow([c1,c2],hn,v1);F.arrow([hn,br],br,v1);F.arrow(br,c2,win(t,.55,.62,.8,.86));
  const vp=1-sg(t,.2,.4);F.o(c1,[0,1,0],.8,vp,'p',1);F.o(c2,[0,1,0],.8,vp,'p',1);F.o(c2,[0,1,0],.95,win(t,.4,.48,.66,.78),'empty');
  F.m=[['C1–C2 bond',[c1,c2]],['C2–Br distance',[c2,br]]];return F}}
];
/*RX2*/
RX.push(...RX2);
const byId=Object.fromEntries(RX.map(r=>[r.id,r]));

/* ---------- 3D scene ---------- */
const stage=$('#stage'),cv=$('#cv'),lab=$('#lab');
if(!window.THREE){$('#hName').textContent='The 3D engine could not load. Check your connection and reload.';return}
const R=new THREE.WebGLRenderer({canvas:cv,antialias:true,alpha:true});R.setPixelRatio(Math.min(devicePixelRatio,2));
const scene=new THREE.Scene(),cam=new THREE.PerspectiveCamera(38,1,.1,200);scene.add(cam);
scene.add(new THREE.HemisphereLight(0xffffff,0x40444c,.75));const dl=new THREE.DirectionalLight(0xffffff,.85);dl.position.set(4,6,8);cam.add(dl);
const COL={H:0xf7f8fa,C:0x5a5f68,O:0xe0342b,N:0x3b64e0,Br:0xa0401f,I:0x7b3fa0,S:0xe2b52c,B:0xe89a7c,Os:0x3f7f8c,Hg:0x8e99a8,Pt:0xa9b4c4,Pd:0xb4bccb,e:0x2f6df6},RAD={H:.24,C:.36,O:.34,N:.34,Br:.48,I:.55,S:.44,B:.34,Os:.5,Hg:.52,Pt:.62,Pd:.62,e:.15};
const sph=new THREE.SphereGeometry(1,32,20),cyl=new THREE.CylinderGeometry(1,1,1,14,1),cone=new THREE.ConeGeometry(1,1,18);
const mats={},mat=e=>mats[e]||(mats[e]=new THREE.MeshStandardMaterial({color:COL[e],roughness:e==='Pt'||e==='Pd'?.45:.38,metalness:.05,emissive:e==='e'?0x2f6df6:0,emissiveIntensity:e==='e'?.5:0}));
const dashM=new THREE.MeshStandardMaterial({color:0x8a94a3,roughness:.5,transparent:true,opacity:.8});
function pool(make){const arr=[];let n=0;return{reset(){n=0},get(){if(n>=arr.length){const m=make();arr.push(m);scene.add(m)}const m=arr[n++];m.visible=true;return m},hide(){for(let i=n;i<arr.length;i++)arr[i].visible=false}}}
const atomP=pool(()=>new THREE.Mesh(sph,mat('C'))),solidP=pool(()=>new THREE.Mesh(cyl,mat('C'))),dashP=pool(()=>new THREE.Mesh(cyl,dashM)),
 tubeP=pool(()=>new THREE.Mesh(new THREE.BufferGeometry(),new THREE.MeshBasicMaterial({color:0x2f6df6,transparent:true}))),
 headP=pool(()=>new THREE.Mesh(cone,new THREE.MeshBasicMaterial({color:0x2f6df6,transparent:true}))),
 lobeP=pool(()=>new THREE.Mesh(sph,new THREE.MeshStandardMaterial({transparent:true,depthWrite:false,roughness:.6})));
const P=[atomP,solidP,dashP,tubeP,headP,lobeP];
const UP=new THREE.Vector3(0,1,0),tv=new THREE.Vector3(),v3=a=>new THREE.Vector3(a[0],a[1],a[2]);
function rod(m,p,q,r){const d=S(q,p),l=L(d)||1e-6;m.position.set((p[0]+q[0])/2,(p[1]+q[1])/2,(p[2]+q[2])/2);tv.set(d[0]/l,d[1]/l,d[2]/l);m.quaternion.setFromUnitVectors(UP,tv);m.scale.set(r,l,r)}
let camDir=[0,0,-1];
function perp(d){let p=X(d,camDir);if(L(p)<.1)p=X(d,[0,1,0]);if(L(p)<.1)p=X(d,[1,0,0]);return N(p)}
function drawBond(F,[i,j,o]){if(o<.06)return;const p=F.P(i),q=F.P(j),pp=perp(N(S(q,p)));let n=Math.floor(o+.04),f=o-n;if(f<.08)f=0;const tot=n+(f?1:0);
  for(let k=0;k<tot;k++){const off=M(pp,(k-(tot-1)/2)*.22),a=A(p,off),b=A(q,off);
    if(k<n){const mid=LP(a,b,.5),r=tot>1?.07:.1;let m=solidP.get();m.material=mat(F.at[i].e);rod(m,a,mid,r);m=solidP.get();m.material=mat(F.at[j].e);rod(m,mid,b,r)}
    else{const r=.035+.045*f;for(let s=0;s<7;s++){const m=dashP.get();rod(m,LP(a,b,(s+.2)/7),LP(a,b,(s+.8)/7),r)}}}}
const pt=(F,x)=>Array.isArray(x)?LP(F.P(x[0]),F.P(x[1]),.5):F.P(x);
function drawArrow(F,a){let s=pt(F,a.f),e=pt(F,a.t);const u=N(S(e,s));const bd=perp(u);
  if(!Array.isArray(a.f))s=A(A(s,M(u,RAD[F.at[a.f].e]+.1)),M(bd,.28));
  if(!Array.isArray(a.t))e=S(e,M(u,RAD[F.at[a.t].e]+.2));
  const l=L(S(e,s));if(l<.05)return;const cp=A(LP(s,e,.5),M(bd,Math.max(.55,l*.42)));
  const cur=new THREE.QuadraticBezierCurve3(v3(s),v3(cp),v3(e));const m=tubeP.get();m.geometry.dispose();m.geometry=new THREE.TubeGeometry(cur,28,a.h?.035:.05,7,false);m.material.opacity=a.v;m.material.color.set(a.h?0x8b3fd9:0x2f6df6);
  const tg=cur.getTangent(1),h=headP.get();h.position.copy(v3(e)).addScaledVector(tg,.12);h.quaternion.setFromUnitVectors(UP,tg);h.scale.set(a.h?.12:.15,a.h?.3:.36,a.h?.04:.15);h.material.opacity=a.v;h.material.color.set(a.h?0x8b3fd9:0x2f6df6)}
function drawOrb(F,o){const c=F.P(o.i),d=N(o.d),s=o.s,lobes=o.kind==='lobe'?[[1,o.ph]]:[[1,o.ph],[-1,-o.ph]];
  for(const[sgn,ph]of lobes){const m=lobeP.get(),dd=M(d,sgn);m.position.set(...A(c,M(dd,.62*s)));tv.set(...dd);m.quaternion.setFromUnitVectors(UP,tv);m.scale.set(.34*s,.62*s,.34*s);
    m.material.color.set(o.kind==='empty'?0x9fb0c4:ph>0?0x3f8cff:0xf2c14e);m.material.opacity=(o.kind==='empty'?.34:.5)*o.v}}

/* camera */
const cs={th:.3,ph:1.1,r:15,T:[0,0,0]};let tw=null;
function placeCam(){const{th,ph,T}=cs,r=cs.r*Math.max(1,.95/cam.aspect)**.8;cam.position.set(T[0]+r*Math.sin(ph)*Math.sin(th),T[1]+r*Math.cos(ph),T[2]+r*Math.sin(ph)*Math.cos(th));cam.lookAt(T[0],T[1],T[2]);
  camDir=N(S(T,[cam.position.x,cam.position.y,cam.position.z]))}
const RM=matchMedia('(prefers-reduced-motion: reduce)').matches;
function setView(e,r){const d=N(e),th=Math.atan2(d[0],d[2]),ph=Math.acos(Math.max(-1,Math.min(1,d[1])));const to={th,ph,r:r||cs.r};
  let dth=to.th-cs.th;dth=((dth+Math.PI)%(2*Math.PI)+2*Math.PI)%(2*Math.PI)-Math.PI;to.th=cs.th+dth;
  if(RM){Object.assign(cs,to);return}tw={from:{th:cs.th,ph:cs.ph,r:cs.r},to,t0:performance.now()}}
const ptrs=new Map();let pinch=0;
stage.addEventListener('pointerdown',e=>{if(e.target.closest&&e.target.closest('#viewSw,#mech2d'))return;stage.setPointerCapture(e.pointerId);ptrs.set(e.pointerId,[e.clientX,e.clientY]);tw=null});
stage.addEventListener('pointermove',e=>{if(!ptrs.has(e.pointerId))return;const[px,py]=ptrs.get(e.pointerId);ptrs.set(e.pointerId,[e.clientX,e.clientY]);
  if(ptrs.size===1){cs.th-=(e.clientX-px)*.008;cs.ph=Math.max(.05,Math.min(Math.PI-.05,cs.ph-(e.clientY-py)*.008))}
  else if(ptrs.size===2){const[a,b]=[...ptrs.values()],d=Math.hypot(a[0]-b[0],a[1]-b[1]);if(pinch)cs.r=Math.max(5,Math.min(40,cs.r*pinch/d));pinch=d}});
const up=e=>{ptrs.delete(e.pointerId);if(ptrs.size<2)pinch=0};stage.addEventListener('pointerup',up);stage.addEventListener('pointercancel',up);
stage.addEventListener('wheel',e=>{if(e.target.closest&&e.target.closest('#mech2d'))return;e.preventDefault();cs.r=Math.max(5,Math.min(40,cs.r*Math.exp(e.deltaY*.001)))},{passive:false});

/* labels */
const spans=[];function span(i){if(!spans[i]){const s=document.createElement('span');lab.appendChild(s);spans[i]=s}return spans[i]}
const pv=new THREE.Vector3();

/* ---------- state ---------- */
let rx=RX[0],t=0,playing=false,speed=1,face=0,show={arr:true,orb:true,lab:false},last=performance.now(),curStep=-1,lastRead='';
const DUR=13;
function frameAt(){return rx.build(t,face)}
function render(){const W=stage.clientWidth,H=stage.clientHeight;if(cv.width!==Math.round(W*R.getPixelRatio())||cv.height!==Math.round(H*R.getPixelRatio())){R.setSize(W,H,false);cam.aspect=W/H;cam.updateProjectionMatrix()}
  placeCam();const F=frameAt();P.forEach(p=>p.reset());
  F.at.forEach(a=>{const m=atomP.get();m.material=mat(a.e);m.position.set(...a.p);const r=RAD[a.e];m.scale.set(r,r,r)});
  F.bd.forEach(b=>drawBond(F,b));if(show.arr)F.ar.forEach(a=>drawArrow(F,a));if(show.orb)F.orb.forEach(o=>drawOrb(F,o));
  P.forEach(p=>p.hide());R.render(scene,cam);
  let k=0;F.at.forEach((a,i)=>{if(a.q)return;const ch=F.ch[i],nm=show.lab||!(a.e==='C'||a.e==='H');if(!ch&&!nm)return;pv.set(...a.p).project(cam);if(pv.z>1)return;
    const s=span(k++);s.style.display='';s.innerHTML=(nm?a.e:'')+(ch?'<i>'+ch+'</i>':'');s.style.transform=`translate(${((pv.x+1)/2*W-5).toFixed(1)}px,${((1-pv.y)/2*H-8).toFixed(1)}px)`});
  for(let i=k;i<spans.length;i++)spans[i].style.display='none';
  return F}
function dihed(p0,p1,p2,p3){const b0=S(p0,p1),b1=N(S(p2,p1)),b2=S(p3,p2),v=S(b0,M(b1,D(b0,b1))),w=S(b2,M(b1,D(b2,b1)));return Math.atan2(D(X(b1,v),w),D(v,w))/rad}
function measure(F,ids){if(ids.some(i=>!(i>=0&&i<F.at.length)))return'–';const p=ids.map(i=>F.P(i));if(p.length===2)return L(S(p[1],p[0])).toFixed(2)+' Å';
  if(p.length===3){const a=N(S(p[0],p[1])),b=N(S(p[2],p[1]));return(Math.acos(Math.max(-1,Math.min(1,D(a,b))))/rad).toFixed(0)+'°'}return Math.abs(dihed(...p)).toFixed(0)+'°'}
function cip(F){if(!F.st)return null;if(!F.st.p)return'none (flat cation)';const c=F.P(F.st.c),[a,b,d]=F.st.p.slice(0,3).map(i=>S(F.P(i),c));return D(a,X(b,d))<0?'R':'S'}
