/* ---------- shared builders for the course reactions ---------- */
const Y=[0,1,0],XA=[1,0,0],ZA=[0,0,1];
const uv=(F,i,j)=>N(S(F.P(j),F.P(i)));
const flat=(a,b)=>M(N(A(a,b)),-1);
function slots(a,b,add){const[t1,t2]=tet2(a,b);return D(t1,add)>=D(t2,add)?[t1,t2]:[t2,t1]}
function match(As,Bs){const used=new Set();return As.map(a=>{let bi=0,bv=-9;Bs.forEach((b,i)=>{if(!used.has(i)&&D(a,b)>bv){bv=D(a,b);bi=i}});used.add(bi);return Bs[bi]})}
const mix=(As,Bs,p)=>match(As,Bs).map((b,i)=>sl(As[i],b,p));
const kf=(t,K)=>{if(t<=K[0][0])return K[0][1];for(let i=0;i<K.length-1;i++){const[a,va]=K[i],[b,vb]=K[i+1];if(t<=b){const u=sm(cl((t-a)/(b-a)));return Array.isArray(va)?LP(va,vb,u):va+(vb-va)*u}}return K[K.length-1][1]};
const mxv=v=>[-v[0],v[1],v[2]];
function mir(F,k){F.at.forEach(a=>{a.p=a.p.slice();a.p[k]=-a.p[k]});F.orb.forEach(o=>{o.d=o.d.slice();o.d[k]=-o.d[k]});return F}
/* cyclopentene in the xz plane: C1 (-x) = C2 (+x), ring toward -z, π along y */
const PENT=[[-.75,0,0],[.75,0,0],[1.21,0,-1.43],[0,0,-2.31],[-1.21,0,-1.43]];
function ring5(F,o=[0,0,0]){const C=PENT.map(p=>F.a('C',A(p,o)));[[1,2],[2,3],[3,4],[4,0]].forEach(([i,j])=>F.b(C[i],C[j]));
  [2,3,4].forEach(i=>tet2(uv(F,C[i],C[(i+4)%5]),uv(F,C[i],C[(i+1)%5])).forEach(d=>F.h(C[i],d)));return C}
function ringDirs(F,C){const u12=uv(F,C[0],C[1]),u15=uv(F,C[0],C[4]),u21=M(u12,-1),u23=uv(F,C[1],C[2]);
  return{h1:flat(u12,u15),h2:flat(u21,u23),s1:slots(u12,u15,Y),s2:slots(u21,u23,Y)}}/* s = [top slot, bottom slot] */
/* proton transfer: the H on atom x (pointing along d) moves to a base that comes in along d.
   p=0 H on x, p=1 H on base. Use 1-p for a protonation (H starts on the acid). */
function ptx(F,x,d,p,app,lv,el='N',nh=2,lx=1.09,lb=1.01){
  if(app<=0||lv>=1){if(p<.5)return{b:-1,h:F.h(x,d,lx)};return{b:-1,h:-1}}
  const xp=F.P(x),Dd=lx+lb+.55+3.1*(1-app)-.3*p+3*lv;const b=F.a(el,A(xp,M(d,Dd)));
  const h=F.a('H',LP(A(xp,M(d,lx)),A(F.P(b),M(d,-lb)),p));F.b(x,h,1-p);F.b(b,h,p);
  umb(d,.33,Math.abs(d[2])>.9?XA:ZA).slice(0,nh).forEach(k=>F.h(b,k,lb));return{b,h}}
function tbu(F,o,d){const c=F.a('C',A(F.P(o),M(d,1.47)));F.b(o,c);umb(d,T3).forEach(x=>alkyl(F,c,x,1));return c}
function slab(F,cx,cz,y,el){for(let i=-3;i<=3;i++)for(let k=-2;k<=2;k++){const j=F.a(el,[cx+i*1.3+(k&1)*.65,y,cz+k*1.13]);F.at[j].q=1}}
const RINGV={ctr:[0,.6,-1],r:16,view:[.55,.6,1],views:[['Edge of ring',[0,.12,1]],['Down the C–C',[1,.15,.05]],['Top',[0,1,.06]]]};

/* Br2 / Br2+H2O on cyclopentene */
function bromo(t,face,wat){const F=new Fr();const C=ring5(F),c1=C[0],c2=C[1];
  const a=sg(t,0,.15),b=sg(t,.15,.4),m=sg(t,.4,.55),q=sg(t,.55,.8),dp=wat?sg(t,.82,.94):0;
  F.b(c1,c2,2-b);const R=ringDirs(F,C);
  F.h(c1,q>0?sl(sl(R.h1,R.s1[1],.3),R.s1[0],q):sl(R.h1,R.s1[1],.3*b));F.h(c2,sl(R.h2,R.s2[1],.3*b+.7*q));
  const P1=F.P(c1),P2=F.P(c2),bI=[0,1.85,0],pre=[0,3.9-1.2*a-.85*b,0];
  const ba=F.a('Br',LP(pre,A(P2,M(R.s2[0],1.94)),q));F.b(c2,ba,b);F.b(c1,ba,b*(1-q));
  const back=N(S(P1,bI)),top=[0,pre[1]+2.28+1.2*b,0];let nu,lvB;
  if(!wat){const st=A(P1,M(back,3.6)),sn=Math.sin(Math.PI*m);
    nu=F.a('Br',m<1?A(LP(top,st,m),[-1.5*sn,0,2.2*sn]):A(P1,M(back,3.6-1.66*q)));F.b(ba,nu,1-b);F.b(c1,nu,q);lvB=nu;
    if(b>.5&&q<.5)F.c(nu,'−');
  }else{lvB=F.a('Br',A(top,M(N([.4,1,.5]),5*m)));F.b(ba,lvB,1-b);if(b>.5)F.c(lvB,'−');
    nu=F.a('O',A(P1,M(back,5.4-2.5*sg(t,.38,.55)-1.47*q)));F.b(c1,nu,q);const ud=umb(back,.33,ZA);F.h(nu,ud[1],.96);
    const r=ptx(F,nu,ud[0],dp,sg(t,.74,.82),sg(t,.94,1),'O',2,.96,.98);
    if(q>.5&&dp<.5)F.c(nu,'+');if(dp>.5)F.c(r.b,'+');const v3=win(t,.78,.83,.89,.94);F.arrow(r.b,r.h,v3);F.arrow([nu,r.h],nu,v3)}
  if(b<.35){F.c(ba,'δ+');F.c(lvB,'δ−')}if(b>.5&&q<.5)F.c(ba,'+');
  const v1=win(t,.1,.17,.33,.4);F.arrow([c1,c2],ba,v1);F.arrow([ba,lvB],lvB,v1);
  const v2=win(t,.5,.57,.72,.8);F.arrow(nu,c1,v2);F.arrow([c1,ba],ba,v2);
  const vp=1-sg(t,.2,.38);F.o(c1,Y,.8,vp,'p',1);F.o(c2,Y,.8,vp,'p',1);
  F.m=[['C1–C2 bond',[c1,c2]],[wat?'C1–O distance':'C1–Br (incoming)',[c1,nu]],[wat?'Br–C–C–O dihedral':'Br–C–C–Br dihedral',[ba,c2,c1,nu]]];
  return face?mir(F,0):F}

/* surface hydrogenation */
function hydro(t,mode){const F=new Fr();const ys=-2.1;
  if(mode==='ring'){slab(F,0,-1.1,ys,'Pt');
    const lift=3.2*(1-sg(t,.18,.4))+3*sg(t,.84,1);const C=ring5(F,[0,lift,0]),c1=C[0],c2=C[1];
    const p1=sg(t,.44,.6),p2=sg(t,.64,.8);F.b(c1,c2,2-.5*p1-.5*p2);const R=ringDirs(F,C);
    const m1=alkyl(F,c1,sl(R.h1,R.s1[0],p1),1,ZA),m2=alkyl(F,c2,sl(R.h2,R.s2[0],p2),1,ZA);
    const site=(i,s)=>A(A(PENT[i],M(s,1.09)),[0,-.4,0]);
    const s1=site(0,R.s1[1]),s2=site(1,R.s2[1]);
    const ha=F.a('H',LP(kf(t,[[0,[-.37,1.3,2.4]],[.1,[-.37,-1.3,1.3]],[.2,s1]]),A(F.P(c1),M(R.s1[1],1.09)),p1));
    const hb=F.a('H',LP(kf(t,[[0,[.37,1.3,2.4]],[.1,[.37,-1.3,1.3]],[.2,s2]]),A(F.P(c2),M(R.s2[1],1.09)),p2));
    F.b(ha,hb,1-sg(t,.1,.18));F.b(c1,ha,p1);F.b(c2,hb,p2);
    F.arrow(ha,c1,win(t,.42,.47,.55,.6));F.arrow(hb,c2,win(t,.62,.67,.75,.8));
    const vp=1-sg(t,.5,.75);F.o(c1,Y,.8,vp,'p',1);F.o(c2,Y,.8,vp,'p',1);
    F.m=[['CH₃–C1–C2–CH₃ dihedral',[m1,c1,c2,m2]],['C1–C2 bond',[c1,c2]]];return F}
  const full=mode==='full';slab(F,0,0,ys,full?'Pt':'Pd');
  const TT=full?{land:[0,.15],p:[[.18,.3],[.32,.44],[.52,.64],[.68,.8]],lift:[.85,1]}:{land:[.18,.4],p:[[.44,.6],[.64,.8]],lift:[.84,1]};
  const pp=TT.p.map(([a,b])=>sg(t,a,b)),[pa,pb]=pp,pc=pp[2]||0,pd=pp[3]||0;
  const lift=3.2*(1-sg(t,...TT.land))+3*sg(t,...TT.lift),Lc=1.2+.07*(pa+pb)+.1*(pc+pd);
  const c1=F.a('C',[-Lc/2,lift,0]),c2=F.a('C',[Lc/2,lift,0]);F.b(c1,c2,3-.5*(pa+pb+pc+pd));
  const U=umb([-1,0,0],T3,ZA);
  const m1=alkyl(F,c1,sl(sl([-1,0,0],[-.5,.866,0],pa),U[0],pc),1,ZA),m2=alkyl(F,c2,mxv(sl(sl([-1,0,0],[-.5,.866,0],pb),U[0],pd)),1,ZA);
  const dA=sl([-.5,-.866,0],U[1],pc),dB=mxv(sl([-.5,-.866,0],U[1],pd));
  const sites=[[-1.17,-1.3,0],[1.17,-1.3,0],[-1.03,-1.3,.9],[1.03,-1.3,.9]];
  const s0=full?sites[0]:kf(t,[[0,[-.37,1.3,2.6]],[.1,[-.37,-1.3,1.5]],[.2,sites[0]]]),s1=full?sites[1]:kf(t,[[0,[.37,1.3,2.6]],[.1,[.37,-1.3,1.5]],[.2,sites[1]]]);
  const ha=F.a('H',LP(s0,A(F.P(c1),M(dA,1.09)),pa)),hb=F.a('H',LP(s1,A(F.P(c2),M(dB,1.09)),pb));F.b(c1,ha,pa);F.b(c2,hb,pb);
  if(!full)F.b(ha,hb,1-sg(t,.1,.18));
  F.arrow(ha,c1,win(t,TT.p[0][0]-.03,TT.p[0][0]+.02,TT.p[0][1]-.04,TT.p[0][1]));F.arrow(hb,c2,win(t,TT.p[1][0]-.03,TT.p[1][0]+.02,TT.p[1][1]-.04,TT.p[1][1]));
  if(full){const hc=F.a('H',LP(sites[2],A(F.P(c1),M(U[2],1.09)),pc)),hd=F.a('H',LP(sites[3],A(F.P(c2),M(mxv(U[2]),1.09)),pd));F.b(c1,hc,pc);F.b(c2,hd,pd);
    F.arrow(hc,c1,win(t,.5,.54,.6,.64));F.arrow(hd,c2,win(t,.66,.7,.76,.8))}
  const vp=1-sg(t,TT.p[0][0],TT.p[1][1]);F.o(c1,Y,.75,vp,'p',1);F.o(c2,Y,.75,vp,'p',1);
  F.m=[['CH₃–C–C–CH₃ dihedral',[m1,c1,c2,m2]],['C–C bond',[c1,c2]]];return F}

const RX2=[
{id:'br2',name:'Adding Br₂ to an alkene',short:'Br₂ + alkene',eq:'cyclopentene + Br<sub>2</sub> → <i>trans</i>-1,2-dibromocyclopentane (racemic)',
 tag:['anti addition','Backside attack on bromonium ion'],makes:['1,2-Disubstituted','Alkyl halide'],
 keys:['br2','bromine','bromonium','dibromide','dibromo','cl2','halogenation','anti addition','cyclopentene'],
 ...RINGV,ctr:[0,1.1,-.8],r:17,faces:['Attack C1','Attack C2'],faceL:'Br⁻ attacks',
 steps:[[0,.15,'Br₂ meets the π bond','The electron-rich π bond (blue lobes) above and below the ring pushes on Br₂ and polarizes it, so the near Br becomes δ+.'],
  [.15,.4,'Bromonium ion forms','The π electrons attack the near Br as the Br–Br bond breaks. That Br bridges both carbons, making a three-membered bromonium ion on the top face. There is no free carbocation, so no rearrangements.'],
  [.4,.55,'Bromide goes around','The bridging Br blocks the top face, so Br⁻ has to come in from the bottom.'],
  [.55,.8,'Backside attack opens the ring','Br⁻ attacks one carbon from behind, just like SN2, and the C–Br⁺ bond on top breaks. Watch that carbon’s H flip up: it inverts.'],
  [.8,1,'trans-1,2-Dibromocyclopentane','One Br on top and one on the bottom: anti addition. Switch which carbon gets attacked to see the other enantiomer. Both form equally, so the product is racemic.']],
 E:[[0,.4,'Reactants'],[.27,1,'TS1 ‡'],[.47,.55,'Bromonium'],[.68,.78,'TS2 ‡'],[1,.05,'Product']],
 build:(t,f)=>bromo(t,f,false)},

{id:'halohydrin',name:'Br₂ in water: halohydrin',short:'Br₂ + H₂O',eq:'cyclopentene + Br<sub>2</sub>, H<sub>2</sub>O → <i>trans</i>-2-bromocyclopentanol (racemic)',
 tag:['anti addition','Backside attack on bromonium ion'],makes:['1,2-Disubstituted','Alcohol'],
 keys:['halohydrin','bromohydrin','chlorohydrin','br2 h2o','br2, h2o','br2/h2o','nbs','water'],
 ...RINGV,ctr:[0,.9,-.8],r:17,faces:['Attack C1','Attack C2'],faceL:'Water attacks',
 steps:[[0,.15,'Br₂ meets the π bond','Same start as plain Br₂: the π bond polarizes Br₂.'],
  [.15,.4,'Bromonium ion forms','The π electrons attack Br and Br⁻ leaves, giving a bromonium ion on the top face.'],
  [.4,.55,'Water outnumbers bromide','The solvent is water, so a water molecule, not Br⁻, is almost always the one that attacks. It comes from the bottom face.'],
  [.55,.8,'Water opens the ring from the back','Water attacks one carbon from behind and the C–Br⁺ bond breaks. With an unsymmetrical alkene, water goes to the more substituted carbon, which holds more of the + charge.'],
  [.8,.94,'Lose a proton','A second water takes the extra H⁺ off the oxonium ion.'],
  [.94,1,'trans-2-Bromocyclopentanol','Br on top, OH on the bottom: anti addition. Attack at the other carbon gives the enantiomer, so the product is racemic.']],
 E:[[0,.4,'Reactants'],[.27,1,'TS1 ‡'],[.47,.55,'Bromonium'],[.68,.75,'TS2 ‡'],[.82,.35,'Oxonium'],[.88,.45,'TS3 ‡'],[1,.05,'Products']],
 build:(t,f)=>bromo(t,f,true)},

{id:'mcpba',name:'Epoxidation with mCPBA',short:'mCPBA epoxide',eq:'cyclopentene + RCO<sub>3</sub>H (mCPBA) → cyclopentene oxide + RCO<sub>2</sub>H',
 tag:['syn: epoxide','One concerted O transfer to one face'],makes:['1,2-Disubstituted'],
 keys:['mcpba','peroxyacid','peracid','rco3h','epoxide','epoxidation','oxirane','peroxy'],
 ...RINGV,ctr:[0,1,-.4],r:17,
 steps:[[0,.2,'Peroxyacid lines up over the π bond','mCPBA is a peroxyacid, RCO₃H. A CH₃ stands in for its chlorophenyl ring, which doesn’t take part. The outer O is electrophilic because the weak O–O bond is right next to it.'],
  [.2,.65,'One concerted “butterfly” step','Four things happen at once: the π bond attacks the outer O, the O–O bond breaks, the C=O becomes C–OH, and the old O–H electrons form the second C–O bond. Both C–O bonds form on the same face.'],
  [.65,1,'Epoxide + carboxylic acid','Cyclopentene oxide forms with the O on one face, and the peroxyacid becomes a carboxylic acid. The alkene’s geometry is kept: cis groups stay cis.']],
 E:[[0,.4,'Reactants'],[.42,1,'TS ‡'],[1,.1,'Products']],
 build(t){const F=new Fr();const C=ring5(F),c1=C[0],c2=C[1];const a=sg(t,0,.2),p=sg(t,.2,.65),lv=sg(t,.7,1);
  F.b(c1,c2,2-p);const R=ringDirs(F,C);F.h(c1,sl(R.h1,R.s1[1],.6*p));F.h(c2,sl(R.h2,R.s2[1],.6*p));
  const y0=4.6-2.6*a+2.6*lv,z0=2.2*lv,Lq=(u,v)=>[0,y0+v,z0+u];
  const oa=F.a('O',[0,t<.2?y0:2-.78*p,0]),ob=F.a('O',Lq(.75,1.27)),cc=F.a('C',Lq(2.1,1)),od=F.a('O',Lq(2.45,-.2));
  alkyl(F,cc,N([0,.7,1.35]),1,XA);
  F.b(oa,ob,1-p);F.b(ob,cc,1+p);F.b(cc,od,2-p);F.b(c1,oa,p);F.b(c2,oa,p);
  const hs=A(F.P(oa),M(N(S(F.P(od),F.P(oa))),.97)),he=A(F.P(od),M(N([0,.2,-2.45]),.97));
  const h=F.a('H',LP(hs,he,p));F.b(oa,h,1-p);F.b(od,h,p);
  const v=win(t,.14,.24,.55,.65);F.arrow([c1,c2],oa,v);F.arrow([oa,ob],[ob,cc],v);F.arrow([cc,od],h,v);F.arrow([oa,h],c2,v);
  const vp=1-sg(t,.25,.5);F.o(c1,Y,.8,vp,'p',1);F.o(c2,Y,.8,vp,'p',1);
  F.m=[['C1–O (forming)',[c1,oa]],['O–O bond',[oa,ob]]];return F}},

{id:'anti-diol',name:'Anti dihydroxylation (epoxide opening)',short:'Anti diol',eq:'cyclopentene oxide + H<sub>3</sub>O<sup>+</sup> → <i>trans</i>-1,2-cyclopentanediol (racemic)',
 tag:['anti addition','Backside attack on epoxide ring'],makes:['1,2-Disubstituted','Alcohol'],
 keys:['anti dihydroxylation','epoxide opening','ring opening','trans diol','trans-diol','rco3h h3o','diol','glycol','h3o+'],
 ...RINGV,faces:['Attack C1','Attack C2'],faceL:'Water attacks',
 steps:[[0,.12,'Start from the epoxide','Step 1 (RCO₃H) already happened: this is the epoxide from the mCPBA model, with its O on the top face.'],
  [.12,.32,'Acid protonates the ring O','H₃O⁺ gives H⁺ to the epoxide O. Now that O is a good leaving group and the strained ring is ready to open.'],
  [.32,.72,'Water attacks from the back','The O blocks the top face, so water attacks one carbon from the bottom, SN2-style, and the C–O bond on top breaks. That carbon inverts.'],
  [.72,.92,'Lose a proton','A second water takes the extra H⁺ off the new OH₂⁺.'],
  [.92,1,'trans-1,2-Cyclopentanediol','One OH up and one OH down: anti addition. Attack at the other carbon gives the enantiomer, so the product is racemic. Compare with OsO₄, which gives the cis diol.']],
 E:[[0,.35,'Epoxide'],[.22,.6,'TS ‡'],[.32,.45,'Protonated'],[.58,.85,'TS ‡'],[.72,.3,'Oxonium'],[.82,.4,'TS ‡'],[1,.05,'Product']],
 build(t,face){const F=new Fr();const C=ring5(F),c1=C[0],c2=C[1];F.b(c1,c2);const R=ringDirs(F,C);
  const pr=sg(t,.14,.3),q=sg(t,.45,.7),dp=sg(t,.76,.9);
  F.h(c1,sl(sl(R.h1,R.s1[1],.6),R.s1[0],q));F.h(c2,sl(R.h2,R.s2[1],.6+.4*q));
  const P1=F.P(c1),P2=F.P(c2),eI=[0,1.22,0];
  const oe=F.a('O',LP(eI,A(P2,M(R.s2[0],1.43)),q));F.b(c2,oe);F.b(c1,oe,1-q);
  const r1=ptx(F,oe,sl(Y,umb(R.s2[0],.33,ZA)[0],q),1-pr,sg(t,0,.14),sg(t,.3,.45),'O',2,.96,.98);
  const back=N(S(P1,eI));const ow=F.a('O',A(P1,M(back,5.4-2.5*sg(t,.3,.45)-1.47*q)));F.b(c1,ow,q);
  const ud=umb(back,.33,ZA);F.h(ow,ud[1],.96);const r2=ptx(F,ow,ud[0],dp,sg(t,.68,.76),sg(t,.9,1),'O',2,.96,.98);
  if(pr<.5)F.c(r1.b,'+');else if(q<.5)F.c(oe,'+');if(q>.5&&dp<.5)F.c(ow,'+');if(dp>.5)F.c(r2.b,'+');
  const v1=win(t,.1,.16,.25,.3);F.arrow(oe,r1.h,v1);F.arrow([r1.h,r1.b],r1.b,v1);
  const v2=win(t,.4,.47,.62,.7);F.arrow(ow,c1,v2);F.arrow([c1,oe],oe,v2);
  const v3=win(t,.72,.78,.85,.9);F.arrow(r2.b,r2.h,v3);F.arrow([ow,r2.h],ow,v3);
  F.m=[['C1–O (new)',[c1,ow]],['C1–O (ring)',[c1,oe]],['O–C–C–O dihedral',[ow,c1,c2,oe]]];return face?mir(F,0):F}},

{id:'syn-diol',name:'Syn dihydroxylation with OsO₄',short:'OsO₄ syn diol',eq:'cyclopentene + cat. OsO<sub>4</sub>, NMO → <i>cis</i>-1,2-cyclopentanediol (meso)',
 tag:['syn addition','Concerted addition of both O atoms'],makes:['1,2-Disubstituted','Alcohol'],
 keys:['oso4','osmium','nmo','syn dihydroxylation','cis diol','cis-diol','kmno4','osmate','dihydroxylation'],
 ...RINGV,ctr:[0,1,-.6],r:17,
 steps:[[0,.2,'OsO₄ comes in over one face','Two of its O atoms point down at the two alkene carbons.'],
  [.2,.55,'Both C–O bonds form at once','A concerted [3+2] cycloaddition: two O atoms add to the two carbons in one step, from the same face. That locks in syn.'],
  [.55,.62,'Osmate ester','A five-membered ring, C–O–Os–O–C, with both O atoms on the top face.'],
  [.62,.88,'Hydrolysis frees the diol','Water breaks the O–Os bonds and each O picks up an H. NMO re-oxidizes the osmium back to OsO₄, so only a catalytic amount is needed.'],
  [.88,1,'cis-1,2-Cyclopentanediol','Both OH groups are on the same face: syn addition. This product is meso, not racemic.']],
 E:[[0,.4,'Reactants'],[.38,.9,'TS ‡'],[.58,.2,'Osmate ester'],[.75,.45,'TS ‡'],[1,.05,'Product']],
 build(t){const F=new Fr();const C=ring5(F),c1=C[0],c2=C[1];const a=sg(t,0,.2),p=sg(t,.2,.55),h=sg(t,.62,.86);
  F.b(c1,c2,2-p);const R=ringDirs(F,C);F.h(c1,sl(R.h1,R.s1[1],p));F.h(c2,sl(R.h2,R.s2[1],p));
  const P1=F.P(c1),P2=F.P(c2),oaF=A(P1,M(R.s1[0],1.43)),obF=A(P2,M(R.s2[0],1.43));
  const mid=LP(oaF,obF,.5),hh=Math.sqrt(Math.max(.1,1.9**2-(L(S(obF,oaF))/2)**2)),osF=A(mid,M(Y,hh));
  const osS=[0,3.1+1.4*(1-a),0],T4=[N([-.816,-.577,0]),N([.816,-.577,0]),N([0,.577,.816]),N([0,.577,-.816])];
  const osP=A(LP(osS,osF,p),M(N([0,1,.6]),5*h));const os=F.a('Os',osP);
  const oa=F.a('O',LP(A(osS,M(T4[0],1.71)),oaF,p)),ob=F.a('O',LP(A(osS,M(T4[1],1.71)),obF,p));
  const oc=F.a('O',A(osP,M(T4[2],1.71))),od=F.a('O',A(osP,M(T4[3],1.71)));
  const hb=1-sg(t,.62,.68);F.b(os,oa,(2-p)*hb);F.b(os,ob,(2-p)*hb);F.b(os,oc,2);F.b(os,od,2);F.b(c1,oa,p);F.b(c2,ob,p);
  if(h>.02){[[oa,R.s1[0]],[ob,R.s2[0]]].forEach(([o,s])=>{const k=F.a('H',A(F.P(o),M(umb(s,.33,ZA)[0],.96+3*(1-h))));F.b(o,k,h)})}
  const v=win(t,.14,.22,.47,.55);F.arrow([c1,c2],ob,v);F.arrow([os,ob],os,v);F.arrow(oa,c1,v);
  const vp=1-sg(t,.25,.45);F.o(c1,Y,.8,vp,'p',1);F.o(c2,Y,.8,vp,'p',1);
  F.m=[['O–C1–C2–O dihedral',[oa,c1,c2,ob]],['C1–O distance',[c1,oa]]];return F}},

{id:'h2-alkene',name:'Hydrogenation of an alkene (H₂, Pt)',short:'H₂, Pt alkene',eq:'1,2-dimethylcyclopentene + H<sub>2</sub>, Pt → <i>cis</i>-1,2-dimethylcyclopentane',
 tag:['syn addition','Catalyst delivers both H atoms to the same face'],makes:['Alkane'],
 keys:['h2','hydrogenation','pt','pd/c','pd','ni','platinum','palladium','catalytic','dimethylcyclopentene','reduce alkene'],
 ctr:[0,.2,-.8],r:18,view:[.6,.35,1],views:[['Side',[0,.12,1]],['Along the C=C',[1,.15,.05]],['From below the metal',[0,-1,.1]]],
 steps:[[0,.2,'H₂ splits on the metal','H₂ sticks to the Pt surface and the H–H bond breaks. Each H atom is now held by the metal.'],
  [.2,.42,'The alkene lies flat on the metal','The C=C binds through its π bond, so only its bottom face touches the H atoms.'],
  [.42,.62,'First H moves over','One H atom moves from the metal to C1.'],
  [.62,.82,'Second H, same face','The second H also comes up from below. Both H atoms add to the same face: syn addition.'],
  [.82,1,'cis-1,2-Dimethylcyclopentane','Both CH₃ groups got pushed up together, so they are cis. This product is meso.']],
 E:[[0,.6,'Reactants'],[.3,.35,'On the metal'],[.52,.7,'TS ‡'],[.62,.45,'Half-hydrogenated'],[.72,.62,'TS ‡'],[1,.05,'Product']],
 build:t=>hydro(t,'ring')},

{id:'hydroboration',name:'Hydroboration–oxidation of an alkene',short:'BH₃ then H₂O₂',eq:'1-methylcyclopentene + 1) BH<sub>3</sub>·THF 2) H<sub>2</sub>O<sub>2</sub>, NaOH → <i>trans</i>-2-methylcyclopentanol (racemic)',
 tag:['syn, anti-Markovnikov','Concerted addition of H and BR₂'],makes:['Alcohol'],
 keys:['bh3','borane','hydroboration','thf','h2o2','naoh','anti-markovnikov alcohol','methylcyclopentene'],
 ...RINGV,ctr:[.3,1,-.6],r:18,faces:['Top face','Bottom face'],faceL:'BH₃ adds to',
 steps:[[0,.15,'BH₃ approaches','Boron has an empty p orbital (grey), so BH₃ is looking for the π electrons.'],
  [.15,.45,'Four-center transition state','In one step the π bond bonds to B and a B–H hydrogen moves to the other carbon. B goes to the less crowded carbon (C2), H to the more substituted carbon (C1): anti-Markovnikov. Both add to the same face: syn.'],
  [.45,.62,'Peroxide attacks boron','HOO⁻ (from H₂O₂ and NaOH) adds to the empty orbital on B.'],
  [.62,.82,'Carbon moves from B to O','The C–B bond shifts onto the neighbouring O as OH⁻ leaves. The carbon keeps its configuration, so OH lands exactly where B was.'],
  [.82,1,'trans-2-Methylcyclopentanol','Hydrolysis removes boron. H and OH were added syn, so CH₃ and OH end up trans. Adding to the other face gives the enantiomer: racemic.']],
 E:[[0,.3,'Reactants'],[.3,.8,'TS ‡'],[.48,.2,'Alkylborane'],[.72,.55,'TS ‡'],[1,0,'Product']],
 build(t,face){const F=new Fr();const C=ring5(F),c1=C[0],c2=C[1];
  const a=sg(t,0,.15),p=sg(t,.15,.45),a2=sg(t,.47,.6),m=sg(t,.62,.8),hy=sg(t,.84,.96);
  F.b(c1,c2,2-p);const R=ringDirs(F,C);const me=alkyl(F,c1,sl(R.h1,R.s1[1],p),1,ZA);F.h(c2,sl(R.h2,R.s2[1],p));
  const P1=F.P(c1),P2=F.P(c2),su=R.s2[0],Bp=A(P2,M(su,1.57)),B0=[1.3,4.6-1.5*a,.3];
  const O1f=A(P2,M(su,1.43)),Bf=A(O1f,M(su,1.36));const bpos=A(LP(LP(B0,Bp,p),Bf,m),M(su,3.5*hy));
  const b=F.a('B',bpos);F.b(c2,b,p*(1-m));
  const dH0=N([-1,-.5,0]),nB=N(X(dH0,ZA)),nD=D(nB,Y)<0?nB:M(nB,-1);
  const hb=F.a('H',LP(A(LP(B0,Bp,0),M(dH0,1.19)),A(P1,M(R.s1[0],1.09)),p));F.b(b,hb,1-p);F.b(c1,hb,p);
  const wdir=N(A(M(su,.33),M(N(X(su,ZA)),.94)));let o1=-1;
  let bd=mix(sp2pair(dH0,nB),sp2pair(M(su,-1),nB),p);
  if(t>.44){const O1pre=A(Bp,M(wdir,1.5+3.5*(1-a2)));o1=F.a('O',LP(O1pre,O1f,m));F.b(b,o1,a2*(1-hy));F.b(c2,o1,m);
    const o2=F.a('O',A(F.P(o1),M(wdir,1.47+3*m)));F.b(o1,o2,1-m);F.h(o2,umb(wdir,.33,XA)[0],.96);
    bd=mix(bd,tet2(M(su,-1),N(S(F.P(o1),bpos))),a2*(1-m));
    if(hy>.02){const k=F.a('H',A(F.P(o1),M(umb(su,.33,ZA)[0],.96+3*(1-hy))));F.b(o1,k,hy)}
    if(a2<.5)F.c(o1,'−');else if(m<.5)F.c(b,'−');if(m>.5)F.c(o2,'−');
    F.arrow(o1,b,win(t,.47,.52,.56,.6));const v3=win(t,.62,.67,.74,.8);F.arrow([c2,b],o1,v3);F.arrow([o1,o2],o2,v3)}
  bd.forEach(d=>F.h(b,d,1.19));
  const v1=win(t,.1,.18,.38,.45);F.arrow([c1,c2],b,v1);F.arrow([b,hb],c1,v1);
  F.o(b,nD,.8,1-sg(t,.2,.4),'empty');const vp=1-sg(t,.2,.4);F.o(c1,Y,.8,vp,'p',1);F.o(c2,Y,.8,vp,'p',1);
  F.m=o1>=0?[['CH₃–C1–C2–O dihedral',[me,c1,c2,o1]]]:[['C2–B distance',[c2,b]]];return face?mir(F,1):F}},

{id:'acid-hydration',name:'Acid-catalyzed hydration',short:'H₃O⁺ hydration',eq:'2-methyl-1-butene + H<sub>3</sub>O<sup>+</sup> → 2-methyl-2-butanol',
 tag:['Markovnikov','More stable carbocation'],makes:['Alcohol'],
 keys:['h3o+','h2so4','hydration','acid-catalyzed','acid catalyzed','h2o, h2so4','methyl-1-butene','markovnikov alcohol'],
 ctr:[.3,.9,0],r:16,view:[.35,.35,1],views:[['Side',[0,.15,1]],['Down the C=C',[1,.15,.05]]],
 steps:[[0,.15,'π electrons meet H₃O⁺','The C=C π bond is electron-rich and H₃O⁺ is a strong acid.'],
  [.15,.45,'Protonation (slow step)','The π bond takes H⁺ and puts it on C1, the CH₂ end. That leaves a tertiary carbocation on C2, the most stable choice. That is Markovnikov’s rule.'],
  [.45,.55,'Carbocation','C2 is flat with an empty p orbital. Because a carbocation forms, rearrangements are possible with other alkenes.'],
  [.55,.78,'Water attacks','Water uses a lone pair to bond to C2.'],
  [.78,.94,'Lose a proton','Another water takes the extra H⁺, which regenerates H₃O⁺. The acid is a catalyst.'],
  [.94,1,'2-Methyl-2-butanol','OH ended up on the more substituted carbon: Markovnikov.']],
 E:[[0,.35,'Reactants'],[.3,1,'TS1 ‡'],[.5,.6,'Carbocation'],[.66,.7,'TS2 ‡'],[.8,.3,'Oxonium'],[.87,.4,'TS3 ‡'],[1,.1,'Product']],
 build(t){const F=new Fr();const a=sg(t,0,.15),p1=sg(t,.15,.42),m=sg(t,.45,.55),p2=sg(t,.55,.75),dp=sg(t,.8,.93);
  const Lc=1.34+.14*p1+.06*p2;const c1=F.a('C',[-Lc/2,0,0]),c2=F.a('C',[Lc/2,0,0]);F.b(c1,c2,2-p1);
  const hb1=N([-T3,S3,0]),hb2=N([T3,S3,0]);
  const s1=[[-.5,0,.866],[-.5,0,-.866]],t1=pair(s1,tet2([1,0,0],hb1));F.h(c1,sl(s1[0],t1[0],p1));F.h(c1,sl(s1[1],t1[1],p1));
  const s2=[[.5,0,.866],[.5,0,-.866]],t2=pair(s2,tet2([-1,0,0],hb2));alkyl(F,c2,sl(s2[0],t2[0],p2),1,Y);alkyl(F,c2,sl(s2[1],t2[1],p2),2,Y,[.5,0,-.866]);
  const r=ptx(F,c1,hb1,1-p1,a,sg(t,.42,.55),'O',2,1.09,.98);
  const ow=F.a('O',A(F.P(c2),M(hb2,5.2-2.3*m-1.47*p2)));F.b(c2,ow,p2);const ud=umb(hb2,.33,ZA);F.h(ow,ud[1],.96);
  const r2=ptx(F,ow,ud[0],dp,sg(t,.72,.8),sg(t,.93,1),'O',2,.96,.98);
  if(p1<.5)F.c(r.b,'+');else if(p2<.5)F.c(c2,'+');if(p2>.5&&dp<.5)F.c(ow,'+');if(dp>.5)F.c(r2.b,'+');
  const v1=win(t,.08,.15,.35,.42);F.arrow([c1,c2],r.h,v1);F.arrow([r.h,r.b],r.b,v1);F.arrow(ow,c2,win(t,.5,.57,.68,.75));
  const v3=win(t,.76,.81,.88,.93);F.arrow(r2.b,r2.h,v3);F.arrow([ow,r2.h],ow,v3);
  const vp=1-sg(t,.2,.4);F.o(c1,Y,.8,vp,'p',1);F.o(c2,Y,.8,vp,'p',1);F.o(c2,Y,.95,win(t,.38,.46,.6,.72),'empty');
  F.m=[['C1–C2 bond',[c1,c2]],['C2–O distance',[c2,ow]]];return F}},

{id:'hbr-roor',name:'HBr with peroxides (radical, anti-Markovnikov)',short:'HBr, ROOR',eq:'propene + HBr, ROOR → 1-bromopropane',
 tag:['anti-Markovnikov','More stable radical'],makes:['Alkyl halide'],
 keys:['roor','peroxide','peroxides','radical addition','anti-markovnikov','hbr/roor','hbr, roor','h2o2 hbr','hν hbr'],
 ctr:[0,.9,0],r:16,view:[.35,.35,1],views:[['Side',[0,.15,1]],['Down the C=C',[1,.15,.05]]],
 steps:[[0,.2,'Peroxide makes Br•','Heat or light splits ROOR into two RO• radicals, and RO• pulls H off HBr. That leaves a bromine radical, Br•, which is what adds to the alkene.'],
  [.2,.48,'Br• adds to the end carbon','Br• adds to C1 so the unpaired electron lands on C2. A secondary radical is more stable than a primary one, just like carbocations. Purple single-barbed arrows each move one electron.'],
  [.48,.8,'The radical takes H from HBr','The carbon radical pulls an H atom off another HBr. That makes the product and a new Br•, which keeps the chain going.'],
  [.8,1,'1-Bromopropane','Br is on the less substituted carbon: anti-Markovnikov. Compare with plain HBr, where H⁺ adds first and Br ends up on C2.']],
 E:[[0,.4,'Reactants'],[.32,.62,'TS1 ‡'],[.48,.35,'Radical'],[.64,.55,'TS2 ‡'],[1,.1,'Products']],
 build(t){const F=new Fr();const a=sg(t,0,.2),p1=sg(t,.2,.45),a2=sg(t,.45,.55),p2=sg(t,.55,.8),lv=sg(t,.85,1);
  const Lc=1.34+.16*p1;const c1=F.a('C',[-Lc/2,0,0]),c2=F.a('C',[Lc/2,0,0]);F.b(c1,c2,2-p1);
  const hb1=N([-T3,S3,0]),hb2=N([T3,S3,0]);
  const s1=[[-.5,0,.866],[-.5,0,-.866]],t1=pair(s1,tet2([1,0,0],hb1));F.h(c1,sl(s1[0],t1[0],p1));F.h(c1,sl(s1[1],t1[1],p1));
  const s2=[[.5,0,.866],[.5,0,-.866]],t2=pair(s2,tet2([-1,0,0],hb2));alkyl(F,c2,sl(s2[0],t2[0],p2),1,Y);F.h(c2,sl(s2[1],t2[1],p2));
  const br=F.a('Br',A(F.P(c1),M(hb1,4.2-1.2*a-1.06*p1)));F.b(c1,br,p1);
  const r=ptx(F,c2,hb2,1-p2,a2,lv,'Br',0,1.09,1.41);
  if(p1<.5)F.c(br,'•');else if(p2<.5)F.c(c2,'•');if(p2>.5)F.c(r.b,'•');
  const v1=win(t,.15,.22,.38,.45);F.arrow(br,c1,v1,1);F.arrow([c1,c2],c2,v1,1);
  const v2=win(t,.52,.58,.72,.8);F.arrow(c2,r.h,v2,1);F.arrow([r.h,r.b],r.b,v2,1);
  const vp=1-sg(t,.25,.42);F.o(c1,Y,.8,vp,'p',1);F.o(c2,Y,.8,vp,'p',1);F.o(c2,Y,.7,win(t,.4,.48,.62,.75),'lobe',1);
  F.m=[['C1–Br distance',[c1,br]],['C2–H (new)',[c2,r.h]]];return F}},

{id:'ozonolysis',name:'Ozonolysis of an alkene',short:'O₃ then DMS',eq:'propene + 1) O<sub>3</sub> 2) DMS → acetaldehyde + formaldehyde',
 tag:['C=C cut into two C=O','Ozonide, then DMS reduction'],makes:['Ketone or aldehyde'],
 keys:['o3','ozone','ozonolysis','dms','me2s','zn','ozonide','cleavage','4-methyl-1-pentene'],
 ctr:[0,1,0],r:17,view:[.25,.35,1],views:[['Front',[0,.1,1]],['Top',[0,1,.06]]],
 steps:[[0,.3,'Ozone adds across the C=C','O₃ adds to both carbons at once from one face (a 1,3-dipolar cycloaddition), making an unstable ring called the molozonide.'],
  [.3,.55,'The ring falls apart','Both the C–C bond and a weak O–O bond break. That gives an aldehyde and a carbonyl oxide. This is the step that cuts the molecule in two.'],
  [.55,.75,'They recombine into an ozonide','The two pieces add back together the other way round, giving the more stable ozonide, a five-membered ring with one O–O bond.'],
  [.75,.95,'DMS reduces the ozonide','Dimethyl sulfide takes one O atom and becomes DMSO. The ring opens into two C=O compounds.'],
  [.95,1,'Two carbonyls','Each carbon of the old C=C is now a C=O. Propene gives acetaldehyde and formaldehyde. In your notes, 4-methyl-1-pentene gives 3-methylbutanal the same way.']],
 E:[[0,.5,'Reactants'],[.15,.75,'TS ‡'],[.3,.3,'Molozonide'],[.45,.6,'TS ‡'],[.55,.4,'Pieces'],[.65,.55,'TS ‡'],[.75,.15,'Ozonide'],[.86,.4,'TS ‡'],[1,0,'Products']],
 build(t){const F=new Fr();const K=(a,b,c,d,e)=>kf(t,[[0,a],[.3,b],[.55,c],[.75,d],[.95,e]]);
  const c1=F.a('C',K([-.67,0,0],[-.77,0,0],[-2.1,.2,0],[-1.15,0,0],[-2.6,-.9,0])),c2=F.a('C',K([.67,0,0],[.77,0,0],[2,.4,0],[1.15,0,0],[2.4,.2,0]));
  const oa=F.a('O',K([-1.1,3.6,0],[-1.15,1.35,0],[-2.3,1.45,0],[-.72,1.35,0],[-1,2.3,0])),ob=F.a('O',K([0,4.3,0],[0,2.1,0],[-1.3,2.3,0],[.72,1.35,0],[2,1.35,0])),
   oc=F.a('O',K([1.1,3.6,0],[1.15,1.35,0],[1.6,-.75,0],[0,-.85,0],[-2,-1.95,0]));
  const W={c1c2:kf(t,[[0,2],[.3,1],[.5,0]]),c1oa:kf(t,[[.1,0],[.3,1],[.5,2],[.62,2],[.75,1],[.82,1],[.92,0]]),oaob:kf(t,[[0,1.5],[.3,1],[.82,1],[.92,0]]),
   oboc:kf(t,[[0,1.5],[.3,1],[.5,0]]),c2oc:kf(t,[[.1,0],[.3,1],[.5,2],[.62,2],[.75,1],[.82,1],[.92,0]]),c2ob:kf(t,[[.6,0],[.75,1],[.82,1],[.92,2]]),c1oc:kf(t,[[.6,0],[.75,1],[.82,1],[.92,2]])};
  F.b(c1,c2,W.c1c2);F.b(c1,oa,W.c1oa);F.b(oa,ob,W.oaob);F.b(ob,oc,W.oboc);F.b(c2,oc,W.c2oc);F.b(c2,ob,W.c2ob);F.b(c1,oc,W.c1oc);
  const KD=(...v)=>N(K(...v));
  F.h(c1,KD([-.5,0,.866],[-.55,-.45,.7],[.94,-.36,0],[-.55,-.18,.815],[.5,.87,0]));F.h(c1,KD([-.5,0,-.866],[-.55,-.45,-.7],[-.78,-.63,0],[-.55,-.18,-.815],[-1,0,0]));
  alkyl(F,c2,KD([.5,0,.866],[.365,-.48,.8],[.98,.18,0],[.55,-.18,.815],[.98,-.18,0]),1,ZA);F.h(c2,KD([.5,0,-.866],[.365,-.48,-.8],[-.65,.76,0],[.55,-.18,-.815],[-.65,-.76,0]));
  if(t>.6){const s=F.a('S',kf(t,[[.62,[-2.8,5.6,0]],[.8,[-1.6,4.3,0]],[.95,[-1,3.8,0]]]));F.b(s,oa,kf(t,[[.8,0],[.92,2]]));alkyl(F,s,N([-.6,.5,.62]),1,XA);alkyl(F,s,N([-.6,.5,-.62]),1,XA);
    const v=win(t,.8,.84,.9,.94);F.arrow(s,oa,v);F.arrow([oa,ob],ob,v)}
  if(t<.15){F.c(ob,'+');F.c(oa,'−')}if(t>.45&&t<.68){F.c(oa,'+');F.c(ob,'−')}
  const vA=win(t,.05,.12,.24,.3);F.arrow([c1,c2],oc,vA);F.arrow(oa,c1,vA);
  const vB=win(t,.32,.37,.48,.53);F.arrow([c1,c2],[c1,oa],vB);F.arrow([ob,oc],ob,vB);
  const vC=win(t,.58,.62,.7,.75);F.arrow(ob,c2,vC);F.arrow(oc,c1,vC);
  const vp=1-sg(t,.1,.28);F.o(c1,Y,.8,vp,'p',1);F.o(c2,Y,.8,vp,'p',1);
  F.m=[['C1–C2 distance',[c1,c2]]];return F}},
