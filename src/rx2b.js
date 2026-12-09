{id:'lindlar',name:'Lindlar hydrogenation (cis alkene)',short:'H₂, Lindlar',eq:'2-butyne + H<sub>2</sub>, Lindlar’s catalyst → <i>cis</i>-2-butene',
 tag:['cis alkene','Catalyst delivers both H atoms to the same face'],makes:['Alkene'],
 keys:['lindlar','poisoned','quinoline','cis alkene','cis-alkene','z alkene','2-butyne','partial hydrogenation'],
 ctr:[0,.2,0],r:17,view:[.4,.35,1],views:[['Side',[0,.12,1]],['End on',[1,.15,.05]],['From below the metal',[0,-1,.1]]],
 steps:[[0,.2,'H₂ splits on the catalyst','Lindlar’s catalyst is Pd poisoned with lead and quinoline. H₂ still splits into H atoms on its surface.'],
  [.2,.42,'The alkyne lies on the metal','The triple bond binds to the surface through one of its π bonds.'],
  [.42,.62,'First H adds','One H moves from the metal to a carbon, and that carbon bends from linear (sp, 180°) to 120° (sp²).'],
  [.62,.82,'Second H, same face','Both H atoms come from below: syn addition. The two CH₃ groups end up on the same side.'],
  [.82,1,'cis-2-Butene leaves','The poisoned catalyst holds the alkene too weakly to add more H₂, so it stops at the cis alkene. Compare with Na/NH₃ (trans) and H₂/Pt (all the way to the alkane).']],
 E:[[0,.7,'Reactants'],[.3,.45,'On the metal'],[.52,.75,'TS ‡'],[.62,.5,''],[.72,.65,'TS ‡'],[1,.2,'cis-Alkene']],
 build:t=>hydro(t,'lindlar')},

{id:'na-nh3',name:'Dissolving metal reduction (Na, NH₃)',short:'Na, NH₃',eq:'2-butyne + Na, NH<sub>3</sub>(l) → <i>trans</i>-2-butene',
 tag:['trans alkene','Trans radical anion intermediate'],makes:['Alkene'],
 keys:['na/nh3','na, nh3','na nh3','li/nh3','sodium','ammonia','dissolving metal','birch','trans alkene','trans-alkene','e alkene','radical anion'],
 ctr:[0,0,0],r:16,view:[.2,.3,1],views:[['Face on',[0,.05,1]],['Down the C=C',[1,.1,.05]]],
 steps:[[0,.22,'Sodium gives an electron','Na in liquid NH₃ releases a free electron. It adds to the alkyne’s π* orbital, making a radical anion. The extra electrons repel each other, so the carbons bend apart trans.'],
  [.22,.47,'NH₃ protonates the anion','The carbanion takes H⁺ from ammonia, leaving a vinyl radical that is still bent trans.'],
  [.47,.67,'A second electron','Another electron from Na turns the radical into a vinyl anion. It stays trans, which keeps the bulky groups and the lone pair apart.'],
  [.67,.9,'Second protonation','Another NH₃ gives up H⁺ to the anion.'],
  [.9,1,'trans-2-Butene','The two H atoms ended up on opposite sides, so this is the trans (E) alkene. Compare with Lindlar, which gives cis.']],
 E:[[0,.6,'Reactants'],[.2,.75,'Radical anion'],[.36,.85,'TS ‡'],[.47,.5,'Vinyl radical'],[.6,.6,'Vinyl anion'],[.78,.7,'TS ‡'],[1,.1,'Product']],
 build(t){const F=new Fr();const a=sg(t,.04,.2),b=sg(t,.27,.45),c=sg(t,.5,.64),d=sg(t,.72,.88);
  const Lc=1.2+.07*a+.07*c;const c1=F.a('C',[-Lc/2,0,0]),c2=F.a('C',[Lc/2,0,0]);F.b(c1,c2,3-.5*a-.5*c);
  const m1=alkyl(F,c1,sl([-1,0,0],[-.5,.866,0],a),1,ZA),m2=alkyl(F,c2,sl([1,0,0],[.5,-.866,0],a),1,ZA);
  const r1=ptx(F,c1,[-.5,-.866,0],1-b,sg(t,.18,.27),sg(t,.45,.55),'N',2,1.09,1.01);
  const r2=ptx(F,c2,[.5,.866,0],1-d,sg(t,.62,.72),sg(t,.88,.98),'N',2,1.09,1.01);
  if(a<.97){const e=F.a('e',LP([-2.6,3.4,2.4],[0,.35,.3],a));F.c(e,'−');F.arrow(e,[c1,c2],win(t,0,.04,.12,.18),1)}
  if(t>.4&&c<.97){const e=F.a('e',LP([2.8,-3.2,2.4],[.2,-.3,.3],c));F.c(e,'−');F.arrow(e,c2,win(t,.46,.5,.58,.63),1)}
  if(a>.5&&b<.5)F.c(c1,'−');if(a>.5&&c<.5)F.c(c2,'•');if(c>.5&&d<.5)F.c(c2,'−');if(b>.5)F.c(r1.b,'−');if(d>.5)F.c(r2.b,'−');
  F.o(c1,[-.5,-.866,0],.75,win(t,.12,.2,.3,.4),'lobe',1);F.o(c2,[.5,.866,0],.7,win(t,.12,.2,.72,.8),'lobe',1);
  const vb=win(t,.25,.3,.4,.45);F.arrow(c1,r1.h,vb);F.arrow([r1.h,r1.b],r1.b,vb);const vd=win(t,.7,.75,.84,.88);F.arrow(c2,r2.h,vd);F.arrow([r2.h,r2.b],r2.b,vd);
  F.m=[['CH₃–C–C–CH₃ dihedral',[m1,c1,c2,m2]],['C–C bond',[c1,c2]]];return F}},

{id:'alkyne-h2',name:'Full hydrogenation of an alkyne (H₂, Pt)',short:'H₂, Pt alkyne',eq:'2-butyne + 2 H<sub>2</sub>, Pt → butane',
 tag:['Alkane','Two rounds of syn addition'],makes:['Alkane'],
 keys:['h2 pt alkyne','alkyne hydrogenation','2 h2','excess h2','pt','pd/c','ni','alkane from alkyne','butane'],
 ctr:[0,.2,0],r:17,view:[.4,.35,1],views:[['Side',[0,.12,1]],['End on',[1,.15,.05]],['From below the metal',[0,-1,.1]]],
 steps:[[0,.16,'The alkyne lands on Pt','On plain Pt the H₂ has already split into H atoms on the surface.'],
  [.16,.46,'Two H add: a cis alkene','The first two H atoms add syn, giving cis-2-butene, but it stays stuck on the active metal.'],
  [.46,.82,'Two more H add','The alkene picks up two more H atoms from the surface. Each carbon goes from sp² to sp³.'],
  [.82,1,'Butane','Fully saturated. With Pt, Pd/C or Ni you can’t stop at the alkene; use Lindlar’s catalyst for that.']],
 E:[[0,.8,'Reactants'],[.16,.6,'On the metal'],[.24,.8,'TS ‡'],[.31,.55,''],[.38,.7,'TS ‡'],[.48,.35,'cis-Alkene'],[.58,.52,'TS ‡'],[.66,.25,''],[.74,.4,'TS ‡'],[1,0,'Alkane']],
 build:t=>hydro(t,'full')},

{id:'dbl-e2',name:'Making an alkyne: double E2',short:'xs NaNH₂',eq:'1,2-dibromopentane + 1) xs NaNH<sub>2</sub> 2) H<sub>2</sub>O → 1-pentyne',
 tag:['Alkyne','Two E2 eliminations'],makes:['Alkyne'],
 keys:['nanh2','xs nanh2','excess nanh2','amide','dibromide','dibromo','vicinal','geminal','dihalide','double elimination','make alkyne'],
 ctr:[.6,0,0],r:18,view:[.3,.4,1],views:[['Newman (down C1→C2)',[-1,.03,.04]],['Side',[0,.25,1]]],
 steps:[[0,.08,'Vicinal dibromide','Two Br on neighbouring carbons. Making two π bonds takes two E2 reactions, so you need a very strong base: NaNH₂.'],
  [.08,.32,'First E2','NH₂⁻ takes an H that is anti-periplanar to a Br, and that Br leaves. The result is a vinyl bromide.'],
  [.32,.6,'Second E2','Another NH₂⁻ takes the vinyl H that is anti to the remaining Br. That makes the second π bond: an alkyne.'],
  [.6,.8,'Third NH₂⁻ takes the end H','A terminal alkyne’s H is acidic enough for NH₂⁻ to remove, so a third equivalent gets used up making the acetylide. That’s why excess NaNH₂ is needed.'],
  [.8,1,'Water gives the H back','Step 2, H₂O, protonates the acetylide and gives 1-pentyne.']],
 E:[[0,.45,'Reactants'],[.2,.85,'TS ‡'],[.33,.55,'Vinyl bromide'],[.47,.95,'TS ‡'],[.6,.5,'Alkyne'],[.7,.6,'TS ‡'],[.8,.35,'Acetylide'],[.88,.45,'TS ‡'],[1,.4,'Product']],
 build(t){const F=new Fr();const p1=sg(t,.08,.3),p2=sg(t,.36,.58),p3=sg(t,.63,.78),p4=sg(t,.84,.95);
  const Lc=1.54-.2*p1-.14*p2;const c1=F.a('C',[-Lc/2,0,0]),c2=F.a('C',[Lc/2,0,0]);F.b(c1,c2,1+p1+p2);
  const sx=-T3-(.5-T3)*p1-.5*p2,d1=ph=>dir(sx,ph),d2=ph=>mxv(dir(sx,ph));
  const ra=ptx(F,c1,d1(90),p1,sg(t,0,.08),sg(t,.3,.4),'N',2);
  const br2=F.a('Br',A(F.P(c2),M(d2(270),1.94+.9*p1+3*sg(t,.3,.4))));F.b(c2,br2,1-p1);
  const br1=F.a('Br',A(F.P(c1),M(d1(210-30*p1),1.94+.9*p2+3*sg(t,.58,.66))));F.b(c1,br1,1-p2);
  const rc=ptx(F,c2,d2(30-30*p1),p2,sg(t,.3,.36),sg(t,.58,.66),'N',2);
  alkyl(F,c2,d2(150+30*p1),3,ZA,XA);
  const rb=ptx(F,c1,d1(330+30*p1),p3,sg(t,.58,.63),sg(t,.78,.84),'N',2);
  let ow=-1,hw=-1;if(t>.78){const dw=N([-.75,.66,0]),tg=A(F.P(c1),[-1.06,0,0]);ow=F.a('O',A(tg,M(dw,1.53+3.5*(1-sg(t,.78,.84))-.3*p4+3*sg(t,.95,1))));
    hw=F.a('H',LP(A(F.P(ow),M(dw,-.98)),tg,p4));F.b(ow,hw,1-p4);F.b(c1,hw,p4);F.h(ow,umb(dw,.33,ZA)[0],.98);if(p4>.5)F.c(ow,'−');
    const v=win(t,.82,.86,.91,.95);F.arrow(c1,hw,v);F.arrow([ow,hw],ow,v)}
  if(p1<.5)F.c(ra.b,'−');else F.c(br2,'−');if(p2<.5)F.c(rc.b,'−');else F.c(br1,'−');if(p3<.5)F.c(rb.b,'−');if(p3>.5&&p4<.5)F.c(c1,'−');
  const v1=win(t,.04,.1,.24,.3);F.arrow(ra.b,ra.h,v1);F.arrow([c1,ra.h],[c1,c2],v1);F.arrow([c2,br2],br2,v1);
  const v2=win(t,.33,.38,.52,.58);F.arrow(rc.b,rc.h,v2);F.arrow([c2,rc.h],[c1,c2],v2);F.arrow([c1,br1],br1,v2);
  const v3=win(t,.6,.65,.73,.78);F.arrow(rb.b,rb.h,v3);F.arrow([c1,rb.h],c1,v3);
  F.o(c1,Y,.7,win(t,.15,.3,.8,.9),'p',1);F.o(c2,Y,.7,win(t,.15,.3,.8,.9),'p',1);F.o(c1,ZA,.7,win(t,.42,.58,.8,.9),'p',1);F.o(c2,ZA,.7,win(t,.42,.58,.8,.9),'p',1);
  F.m=[['C1–C2 bond',[c1,c2]]];return F}},

{id:'alkylation',name:'Alkylating a terminal alkyne',short:'NaNH₂ then MeI',eq:'1-pentyne + 1) NaNH<sub>2</sub> 2) CH<sub>3</sub>I → 2-hexyne',
 tag:['Longer alkyne','Acetylide does SN2 on CH₃I'],makes:['Alkyne','R–Nuc'],
 keys:['acetylide','alkylation','mei','ch3i','methyl iodide','terminal alkyne','1-pentyne','nanh2 mei','alkynide','c-c bond'],
 ctr:[-1.6,0,0],r:18,view:[.3,.4,1],views:[['Side',[0,.3,1]],['Down the axis',[-1,.05,.06]]],
 steps:[[0,.08,'Terminal alkyne','An H on an sp carbon is unusually acidic (pKa ≈ 25), because the sp orbital holds its electrons close to carbon.'],
  [.08,.32,'NH₂⁻ removes the H','Amide is strong enough (NH₃ has pKa ≈ 38) to pull off that H, leaving an acetylide anion with its lone pair in an sp orbital pointing straight out.'],
  [.32,.5,'Methyl iodide lines up','The acetylide is a strong nucleophile. It lines up behind the C–I bond of CH₃I.'],
  [.5,.8,'SN2 backside attack','A new C–C bond forms as I⁻ leaves. Watch the CH₃ umbrella flip. Only methyl and primary halides work, because the acetylide is also a strong base and would cause E2 on 2° or 3° halides.'],
  [.8,1,'2-Hexyne','The chain grew by one carbon. This is how you build internal alkynes from terminal ones.']],
 E:[[0,.55,'Reactants'],[.2,.8,'TS ‡'],[.36,.45,'Acetylide'],[.65,.85,'TS ‡'],[1,.1,'Product']],
 build(t){const F=new Fr();const p1=sg(t,.08,.3),ap=sg(t,.4,.5),q=sg(t,.5,.8),lv=sg(t,.82,1);
  const c1=F.a('C',[-.6,0,0]),c2=F.a('C',[.6,0,0]);F.b(c1,c2,3);alkyl(F,c2,XA,3,ZA,XA);
  const r=ptx(F,c1,[-1,0,0],p1,sg(t,0,.08),sg(t,.3,.4),'N',2,1.06,1.01);
  const dC=1.46+(1.6+3.5*(1-ap))*(1-q);const cm=F.a('C',[-.6-dC,0,0]);const io=F.a('I',[-.6-dC-2.14-.5*q-3*lv,0,0]);
  F.b(c1,cm,q);F.b(cm,io,1-q);[90,210,330].forEach(ph=>F.h(cm,dir(T3*(1-2*q),ph)));
  if(p1<.5)F.c(r.b,'−');else if(q<.5)F.c(c1,'−');if(q>.5)F.c(io,'−');
  F.o(c1,[-1,0,0],.9,win(t,.24,.32,.55,.65),'lobe',1);F.o(cm,[1,0,0],.9,win(t,.4,.45,.55,.62),'lobe',-1);
  const v1=win(t,.04,.1,.24,.3);F.arrow(r.b,r.h,v1);F.arrow([c1,r.h],c1,v1);const v2=win(t,.46,.52,.72,.8);F.arrow(c1,cm,v2);F.arrow([cm,io],io,v2);
  F.m=[['C–CH₃ (new bond)',[c1,cm]],['C–I distance',[cm,io]]];return F}},

{id:'hgso4',name:'Hydration of an alkyne (HgSO₄)',short:'HgSO₄, H₂SO₄',eq:'propyne + H<sub>2</sub>O, H<sub>2</sub>SO<sub>4</sub>, HgSO<sub>4</sub> → acetone',
 tag:['Markovnikov ketone','The enol tautomerizes'],makes:['Ketone or aldehyde'],
 keys:['hgso4','hg2+','mercury','mercuric','oxymercuration','alkyne hydration','methyl ketone','enol','tautomer','tautomerization','propyne'],
 ctr:[0,.2,0],r:16,view:[.3,.35,1],views:[['Face on',[0,.05,1]],['Down the C–C',[1,.1,.05]]],
 steps:[[0,.25,'Hg²⁺ grabs the π bond','HgSO₄ supplies Hg²⁺, which bridges the two alkyne carbons, much like a bromonium ion.'],
  [.25,.45,'Water attacks the inner carbon','Water adds to C2, the more substituted carbon, which holds more of the + charge. It comes from the side opposite Hg. That is the Markovnikov part.'],
  [.45,.58,'Lose a proton','Another water takes the extra H⁺ off the oxygen.'],
  [.58,.76,'H⁺ replaces Hg','Acid swaps the Hg for an H. The result is an enol: an OH on a C=C.'],
  [.76,1,'Enol → ketone (tautomerization)','Enols are unstable. H⁺ adds to C1 and the O–H gives up its H, so the C=C becomes C=O. You get the methyl ketone: acetone. Your notes’ 3-methyl-1-butyne gives 3-methyl-2-butanone the same way.']],
 E:[[0,.6,'Reactants'],[.2,.5,'Mercurinium'],[.35,.75,'TS ‡'],[.5,.4,''],[.67,.55,'TS ‡'],[.76,.45,'Enol'],[.82,.62,'TS ‡'],[.88,.3,''],[1,0,'Ketone']],
 build(t){const F=new Fr();const a=sg(t,.03,.22),w=sg(t,.26,.44),dp=sg(t,.47,.57),x=sg(t,.64,.76),tp=sg(t,.78,.86),td=sg(t,.88,.96);
  const Lc=1.2+.14*w+.16*tp;const c1=F.a('C',[-Lc/2,0,0]),c2=F.a('C',[Lc/2,0,0]);F.b(c1,c2,3-w-tp);
  const U=umb([-1,0,0],T3,ZA);
  F.h(c1,sl(sl([-1,0,0],[-.5,-.866,0],w),U[1],tp));
  const rx=ptx(F,c1,sl([-.5,.866,0],U[0],tp),1-x,sg(t,.6,.66),sg(t,.76,.82),'O',2,1.09,.98);
  const hg0=LP([0,4.2,0],[0,2.15,0],a),hg1=A(F.P(c1),M([-.5,.866,0],2.05));
  if(t<.74){const hg=F.a('Hg',A(LP(hg0,hg1,w),M(N([-.2,.4,1]),3.8*sg(t,.55,.68))));F.b(c1,hg,a*.5*(1-w)+w*(1-x));F.b(c2,hg,a*.5*(1-w));F.c(hg,w<.5?'2+':'+');
    F.arrow([c1,c2],hg,win(t,0,.06,.16,.22));F.arrow([c1,hg],hg,win(t,.6,.64,.7,.75))}
  alkyl(F,c2,sl([1,0,0],[.5,.866,0],w),1,ZA);
  const dO=[.5,-.866,0],o=F.a('O',A(F.P(c2),M(dO,1.36+3.8*(1-w)-.13*tp)));F.b(c2,o,w+tp);
  const ud=umb(dO,.33,ZA);const r1=ptx(F,o,ud[0],dp,sg(t,.42,.47),sg(t,.57,.64),'O',2,.96,.98);
  const rt=ptx(F,c1,U[2],1-tp,sg(t,.72,.78),sg(t,.86,.92),'O',2,1.09,.98);
  const r2=ptx(F,o,ud[1],td,sg(t,.84,.88),sg(t,.96,1),'O',2,.96,.98);
  if(w>.5&&dp<.5)F.c(o,'+');if(dp>.5)F.c(r1.b,'+');if(x<.5)F.c(rx.b,'+');if(tp<.5)F.c(rt.b,'+');if(tp>.5&&td<.5)F.c(o,'+');if(td>.5)F.c(r2.b,'+');
  F.arrow(o,c2,win(t,.22,.28,.38,.44));const vd=win(t,.45,.49,.53,.57);F.arrow(r1.b,r1.h,vd);F.arrow([o,r1.h],o,vd);
  F.arrow(rx.h,c1,win(t,.62,.66,.7,.75));const vt=win(t,.76,.79,.83,.86);F.arrow([c1,c2],rt.h,vt);F.arrow([rt.h,rt.b],rt.b,vt);
  const vu=win(t,.86,.89,.93,.96);F.arrow(r2.b,r2.h,vu);F.arrow([o,r2.h],[o,c2],vu);
  const vp=1-sg(t,.25,.42);F.o(c1,Y,.75,vp,'p',1);F.o(c2,Y,.75,vp,'p',1);
  F.m=[['C1–C2 bond',[c1,c2]],['C2–O bond',[c2,o]]];return F}},

{id:'alkyne-hb',name:'Hydroboration of an alkyne (aldehyde)',short:'R₂BH then H₂O₂',eq:'propyne + 1) R<sub>2</sub>BH 2) H<sub>2</sub>O<sub>2</sub>, NaOH → propanal',
 tag:['anti-Markovnikov aldehyde','The enol tautomerizes'],makes:['Ketone or aldehyde'],
 keys:['r2bh','9-bbn','disiamylborane','sia2bh','alkyne hydroboration','aldehyde from alkyne','enol','tautomer'],
 ctr:[0,.6,0],r:16,view:[.3,.35,1],views:[['Face on',[0,.05,1]],['Down the C–C',[1,.1,.05]]],
 steps:[[0,.15,'R₂BH comes in','A bulky borane is used so it adds only once. Its R groups are shown as CH₃ here; in practice it’s disiamylborane or 9-BBN.'],
  [.15,.42,'Syn addition, B on the end carbon','In one four-center step, B goes to the less hindered end carbon and H to the inner carbon, both on the same face.'],
  [.42,.7,'B is swapped for OH','H₂O₂ and NaOH replace B with OH right where B was, by the same steps as alkene hydroboration. That gives an enol.'],
  [.7,.95,'Enol → aldehyde','In base, OH⁻ removes the O–H proton, and the enolate picks up H on carbon from water. The C=C becomes a C=O on the end carbon.'],
  [.95,1,'Propanal','An aldehyde: anti-Markovnikov. HgSO₄/H₂SO₄ puts the O on the inner carbon instead and gives a ketone.']],
 E:[[0,.55,'Reactants'],[.3,.9,'TS ‡'],[.45,.35,'Vinylborane'],[.6,.6,'TS ‡'],[.71,.4,'Enol'],[.77,.45,'TS ‡'],[.83,.5,'Enolate'],[.9,.55,'TS ‡'],[1,.05,'Aldehyde']],
 build(t){const F=new Fr();const a=sg(t,0,.15),p=sg(t,.15,.42),ox=sg(t,.45,.6),hy=sg(t,.6,.68),tdp=sg(t,.72,.82),tpr=sg(t,.84,.95);
  const Lc=1.2+.14*p+.16*tpr;const c1=F.a('C',[-Lc/2,0,0]),c2=F.a('C',[Lc/2,0,0]);F.b(c1,c2,3-p-.5*tdp-.5*tpr);
  F.h(c1,sl([-1,0,0],[-.5,-.866,0],p));const V=umb([1,0,0],T3,ZA);
  alkyl(F,c2,sl(sl([1,0,0],[.5,-.866,0],p),V[1],tpr),1,ZA);
  const dB=[-.5,.866,0],Bp=A(F.P(c1),M(dB,1.55)),B0=[-1.2,4.6-1.3*a,.3],bpos=A(LP(B0,Bp,p),M(dB,2.6*ox+3*hy));
  const b=F.a('B',bpos);F.b(c1,b,p*(1-ox));
  const dH0=N([1,-.45,0]),nB=N(X(dH0,ZA));
  const hb=F.a('H',LP(A(B0,M(dH0,1.19)),A(F.P(c2),M(sl([.5,.866,0],V[0],tpr),1.09)),p));F.b(b,hb,1-p);F.b(c2,hb,p);
  mix(sp2pair(dH0,nB),sp2pair(M(dB,-1),nB),p).forEach(d=>alkyl(F,b,d,1,ZA));
  F.o(b,D(nB,Y)<0?nB:M(nB,-1),.8,1-sg(t,.2,.38),'empty');
  let o=-1;if(t>.43){o=F.a('O',LP(A(F.P(c1),A(M(dB,1.36),M(ZA,4))),A(F.P(c1),M(dB,1.36)),ox));F.b(c1,o,ox+.5*tdp+.5*tpr);F.b(b,o,ox*(1-hy));
    const dOH=umb(dB,.33,ZA)[0];
    if(t<.7){if(hy>.02){const k=F.a('H',A(F.P(o),M(dOH,.96+3*(1-hy))));F.b(o,k,hy)}}
    else{const r=ptx(F,o,dOH,tdp,sg(t,.68,.72),sg(t,.84,.9),'O',1,.96,.97);if(tdp<.5)F.c(r.b,'−');else if(tpr<.5)F.c(o,'−');
      const v=win(t,.7,.74,.78,.82);F.arrow(r.b,r.h,v);F.arrow([o,r.h],[c1,o],v)}}
  const rw=ptx(F,c2,V[2],1-tpr,sg(t,.8,.84),sg(t,.95,1),'O',1,1.09,.98);if(tpr>.5)F.c(rw.b,'−');
  const v1=win(t,.1,.18,.35,.42);F.arrow([c1,c2],b,v1);F.arrow([b,hb],c2,v1);
  const v4=win(t,.82,.86,.91,.95);F.arrow([c1,c2],rw.h,v4);F.arrow([rw.h,rw.b],rw.b,v4);
  const vp=1-sg(t,.2,.38);F.o(c1,Y,.75,vp,'p',1);F.o(c2,Y,.75,vp,'p',1);
  F.m=o>=0?[['C1–O bond',[c1,o]],['C1–C2 bond',[c1,c2]]]:[['C1–B distance',[c1,b]]];return F}},

{id:'alkyne-o3',name:'Ozonolysis of an alkyne (carboxylic acid)',short:'O₃ then H₂O (alkyne)',eq:'propyne + 1) O<sub>3</sub> 2) H<sub>2</sub>O → acetic acid + formic acid (→ CO<sub>2</sub>)',
 tag:['Carboxylic acid','The triple bond is cut'],makes:['Carboxylic acid'],
 keys:['alkyne ozonolysis','o3 h2o','o3, h2o','carboxylic acid','oxidative cleavage','alkyne o3','co2'],
 ctr:[-.6,.8,0],r:18,view:[.2,.3,1],views:[['Front',[0,.1,1]],['Top',[0,1,.06]]],
 steps:[[0,.3,'Ozone adds to the triple bond','O₃ adds across one π bond of the alkyne from one face.'],
  [.3,.56,'The C≡C is cut','The C–C bond and the O–O bonds break. Each carbon is now bonded to oxygen instead of to the other carbon.'],
  [.56,.86,'Water finishes the job','Water adds to the end carbon and passes an H to the other piece, giving two carboxylic acids.'],
  [.86,1,'Acetic acid + formic acid','The inner carbon becomes a carboxylic acid, RCOOH. The terminal CH becomes formic acid, which is oxidized further to CO₂. This model is simplified: it shows where the atoms end up, not every intermediate.']],
 E:[[0,.5,'Reactants'],[.18,.8,'TS ‡'],[.3,.45,'Ozonide-like'],[.45,.7,'TS ‡'],[.58,.35,'Pieces'],[.72,.5,'TS ‡'],[1,0,'Products']],
 build(t){const F=new Fr();const K=(...v)=>kf(t,[[0,v[0]],[.12,v[1]],[.3,v[2]],[.55,v[3]]]);
  const c1=F.a('C',K([-.6,0,0],[-.6,0,0],[-.67,0,0],[-2.9,.4,0])),c2=F.a('C',K([.6,0,0],[.6,0,0],[.67,0,0],[1.2,0,0]));
  const o1=F.a('O',K([-1.1,4.2,0],[-1.1,3.2,0],[-1.1,1.3,0],[-3.5,1.45,0])),o2=F.a('O',K([0,4.9,0],[0,3.9,0],[0,2.05,0],[-.14,0,0])),o3=F.a('O',K([1.1,4.2,0],[1.1,3.2,0],[1.1,1.3,0],[1.8,1.05,0]));
  const W=(k)=>kf(t,k);
  F.b(c1,c2,W([[.12,3],[.3,2],[.48,0]]));F.b(c1,o1,W([[.12,0],[.3,1],[.5,2]]));F.b(o1,o2,W([[0,1.5],[.3,1],[.45,0]]));F.b(o2,o3,W([[0,1.5],[.3,1],[.5,0]]));
  F.b(c2,o3,W([[.12,0],[.3,1],[.5,2]]));F.b(c2,o2,W([[.35,0],[.55,1]]));
  F.h(c1,N(K([-1,0,0],[-1,0,0],[-.5,-.866,0],[-.5,-.866,0])));alkyl(F,c2,N(K([1,0,0],[1,0,0],[.5,-.866,0],[.5,-.866,0])),1,ZA);
  const owP=kf(t,[[.58,[-1.5,-3.6,0]],[.75,[-1.54,.4,0]]]),ow=F.a('O',owP);F.b(c1,ow,W([[.62,0],[.75,1]]));
  F.h(ow,N([.3,-.95,0]),.96);const hf=[-.46,-.9,0];const hw=F.a('H',LP(A(owP,M(N(S(hf,owP)),.96)),hf,sg(t,.76,.85)));
  F.b(ow,hw,1-sg(t,.76,.85));F.b(o2,hw,sg(t,.76,.85));
  if(t<.15){F.c(o2,'+');F.c(o1,'−')}if(t>.5&&t<.8)F.c(o2,'−');if(t>.7&&t<.8)F.c(ow,'+');
  const vA=win(t,.1,.16,.24,.3);F.arrow([c1,c2],o1,vA);F.arrow(o3,c2,vA);F.arrow(ow,c1,win(t,.6,.65,.71,.75));
  const vH=win(t,.75,.78,.82,.85);F.arrow(o2,hw,vH);F.arrow([ow,hw],ow,vH);
  const vp=1-sg(t,.12,.28);F.o(c1,Y,.75,vp,'p',1);F.o(c2,Y,.75,vp,'p',1);
  F.m=[['C1–C2 distance',[c1,c2]]];return F}},
