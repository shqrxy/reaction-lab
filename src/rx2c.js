{id:'hofmann',name:'E2 with a bulky base (Hofmann vs Zaitsev)',short:'E2 Hofmann',eq:'2-bromo-2-methylbutane + <i>t</i>-BuO<sup>−</sup> → 2-methyl-1-butene (EtO<sup>−</sup> gives 2-methyl-2-butene)',
 tag:['Hofmann vs Zaitsev','A bulky base takes the easiest H to reach'],makes:['Alkene'],
 keys:['hofmann','bulky','t-buok','tbuok','kotbu','t-buo','tert-butoxide','lda','dbu','dbn','et3n','zaitsev','less substituted','methylbutane'],
 ctr:[.6,.9,0],r:19,view:[.35,.45,1],faces:['Bulky t-BuO⁻','Small EtO⁻'],faceL:'Base',
 views:[['Newman (down the C–C)',[-1,.02,.03]],['Side',[0,.2,1]]],
 steps:[[0,.25,'The base picks a β-H','There are two kinds of β-H: on the CH₃ (C1) and on the CH₂ (C3). Bulky t-BuO⁻ can’t squeeze in to reach the CH₂ hydrogens, so it takes one from the exposed CH₃. Small EtO⁻ can reach the CH₂. Switch the base to compare.'],
  [.25,.75,'One concerted step','Just like any E2: the H and Br are anti-periplanar, the base pulls off H, the π bond forms, and Br⁻ leaves, all at once.'],
  [.75,1,'Hofmann or Zaitsev product','t-BuO⁻ gives 2-methyl-1-butene, the less substituted (Hofmann) alkene. EtO⁻ gives 2-methyl-2-butene, the more substituted (Zaitsev) alkene.']],
 E:[[0,.3,'Reactants'],[.5,1,'TS ‡'],[1,.15,'Products']],
 build(t,face){const F=new Fr();const p=sg(t,.25,.75),aw=sg(t,.75,1);const Lc=1.54-.2*p,sx=-T3-(.5-T3)*p;
  const c2=F.a('C',[-Lc/2,0,0]),c3=F.a('C',[Lc/2,0,0]);F.b(c2,c3,1+p);const d2=ph=>dir(sx,ph),d3=ph=>mxv(dir(sx,ph));
  const br=F.a('Br',A(F.P(c2),M([-T3,-S3,0],1.94+.9*p+3*aw)));F.b(c2,br,1-p);
  alkyl(F,c2,d2(150+30*p),1);if(face)alkyl(F,c2,d2(30-30*p),1);else alkyl(F,c2,d2(30-30*p),2,ZA,d2(30));
  F.h(c3,d3(330+30*p));if(face)alkyl(F,c3,d3(210-30*p),1);else F.h(c3,d3(210-30*p));
  const dH=[T3,S3,0],c3p=F.P(c3),Dd=5.5-2.2*sg(t,0,.25)-.3*p+3*aw,o=F.a('O',A(c3p,M(dH,Dd)));
  const ha=F.a('H',LP(A(c3p,M(dH,1.09)),A(F.P(o),M(dH,-.96)),p));F.b(c3,ha,1-p);F.b(o,ha,p);
  const gd=N(A(M(dH,.26),[0,0,.97]));if(face)alkyl(F,o,gd,2,XA,gd);else tbu(F,o,gd);
  if(p<.5)F.c(o,'−');else F.c(br,'−');
  const v=win(t,.12,.2,.45,.55);F.arrow(o,ha,v);F.arrow([c3,ha],[c2,c3],v);F.arrow([c2,br],br,v);
  const vp=sg(t,.38,.62);F.o(c2,[0,1,0],.8,vp,'p',1);F.o(c3,[0,1,0],.8,vp,'p',1);
  F.m=[['H–C–C–Br dihedral',[ha,c3,c2,br]],['C–C bond',[c2,c3]]];return F}},

{id:'e1',name:'E1: dehydrating an alcohol',short:'E1',eq:'2-methyl-2-pentanol + conc. H<sub>2</sub>SO<sub>4</sub>, heat → 2-methyl-2-pentene + H<sub>2</sub>O',
 tag:['Zaitsev alkene','Carbocation, then a weak base removes a β-H'],makes:['Alkene'],
 keys:['e1','dehydration','h2so4','conc','heat','δ','alcohol to alkene','tertiary alcohol','methyl-2-pentanol','h3po4','tsoh'],
 ctr:[.4,0,0],r:18,view:[.3,.5,1],views:[['Along C–O',[1,.03,.03]],['Side',[0,.3,1]]],
 steps:[[0,.22,'Acid protonates the OH','OH⁻ is a terrible leaving group. H₂SO₄ (shown as H₃O⁺) turns –OH into –OH₂⁺, and water is a good leaving group.'],
  [.22,.47,'Water leaves (slow step)','The C–O bond breaks on its own, leaving a tertiary carbocation. Only the substrate is in this step, so rate = k[substrate].'],
  [.47,.58,'Flat carbocation','C2 is sp² with an empty p orbital (grey). A C–H bond on the next carbon lines up with it.'],
  [.58,.86,'Water removes a β-H','A weak base takes that H, and the C–H electrons fall into the empty p orbital to make the π bond.'],
  [.86,1,'2-Methyl-2-pentene','The more substituted (Zaitsev) alkene. Heat favours E1 over SN1.']],
 E:[[0,.25,'Alcohol'],[.12,.4,'TS ‡'],[.22,.15,'Oxonium'],[.36,.95,'TS ‡'],[.5,.62,'Carbocation'],[.7,.8,'TS ‡'],[1,.2,'Alkene']],
 build:t=>tert(t,false)},

{id:'alc-hbr',name:'Alcohol + HBr (SN1)',short:'ROH + HBr',eq:'2-methyl-2-pentanol + HBr → 2-bromo-2-methylpentane + H<sub>2</sub>O',
 tag:['OH replaced by Br','Protonate OH, water leaves, Br⁻ adds (SN1)'],makes:['Alkyl halide'],
 keys:['alcohol hbr','roh hbr','hbr','hcl','alcohol to alkyl halide','methyl-2-pentanol','tertiary alcohol','ol hbr'],
 ctr:[.2,0,0],r:18,view:[.3,.5,1],views:[['Along C–O',[1,.03,.03]],['Side',[0,.3,1]]],
 steps:[[0,.22,'HBr protonates the OH','HBr is a strong acid. It turns –OH into –OH₂⁺, a good leaving group, and leaves Br⁻ behind.'],
  [.22,.47,'Water leaves (slow step)','The C–O bond breaks and a tertiary carbocation forms, just like SN1.'],
  [.47,.58,'Bromide goes around','The flat cation is open on both faces. Br⁻ comes in from the side opposite the departing water.'],
  [.58,.84,'Br⁻ attacks','Bromide bonds to the empty p orbital.'],
  [.84,1,'2-Bromo-2-methylpentane','OH has been replaced by Br. Secondary and tertiary alcohols react this way (SN1). Primary alcohols can’t form a stable cation, so they react with HBr by SN2 instead.']],
 E:[[0,.3,'Alcohol'],[.12,.45,'TS ‡'],[.22,.2,'Oxonium'],[.36,.95,'TS ‡'],[.52,.62,'Carbocation'],[.7,.72,'TS ‡'],[1,.1,'Product']],
 build:t=>tert(t,true)},

{id:'rad-br',name:'Radical bromination (Br₂, light)',short:'Br₂, hν',eq:'2-methylpentane + Br<sub>2</sub>, hν → 2-bromo-2-methylpentane + HBr',
 tag:['Br at the most substituted carbon','The most stable radical forms'],makes:['Alkyl halide'],
 keys:['hν','hv','light','uv','radical bromination','radical halogenation','br2 hv','br2, hv','nbs','alkane','free radical','methylpentane','cl2 hv'],
 ctr:[1.2,0,0],r:19,view:[.25,.45,1],views:[['Side',[0,.3,1]],['Along the C–H',[1,.03,.03]]],
 steps:[[0,.18,'Light splits Br₂','hν breaks the weak Br–Br bond evenly (homolysis): each Br keeps one electron. Purple single-barbed arrows each move one electron.'],
  [.18,.46,'Br• takes the tertiary H','Br• pulls off the H whose loss leaves the most stable radical: tertiary > secondary > primary. Bromination is very selective for this H; chlorination is much less picky.'],
  [.46,.56,'Flat tertiary radical','The carbon radical is nearly planar, with its unpaired electron in a p orbital.'],
  [.56,.85,'The radical grabs Br from Br₂','It takes one Br atom from a new Br₂. That makes the product and a new Br•, which keeps the chain going.'],
  [.85,1,'2-Bromo-2-methylpentane','Br replaced the tertiary H. If that carbon were a stereocenter, the flat radical would give a racemic mixture.']],
 E:[[0,.35,'Reactants'],[.32,.62,'TS ‡'],[.5,.45,'Radical'],[.68,.58,'TS ‡'],[1,.1,'Products']],
 build(t){const F=new Fr();const hom=sg(t,.03,.16),app=sg(t,.16,.24),ab=sg(t,.24,.44),lv=sg(t,.48,.62),ap2=sg(t,.48,.58),at=sg(t,.58,.82),lv2=sg(t,.86,1);
  const s=-T3+T3*ab+T3*at;const c=F.a('C',[0,0,0]);alkyl(F,c,dir(s,90),1);alkyl(F,c,dir(s,210),1);alkyl(F,c,dir(s,330),3,XA,dir(0,330));
  let hI;
  if(t<.16){hI=F.h(c,XA);const ba=F.a('Br',[6.15,0,0]),bb=F.a('Br',[6.15,2.28+4*hom,1.5*hom]);F.b(ba,bb,1-hom);if(hom>.5){F.c(ba,'•');F.c(bb,'•')}
    const v=win(t,0,.03,.12,.16);F.arrow([ba,bb],ba,v,1);F.arrow([ba,bb],bb,v,1)}
  else{const r=ptx(F,c,XA,ab,app,lv,'Br',0,1.09,1.41);hI=r.h;if(ab<.5)F.c(r.b,'•');
    const v=win(t,.2,.26,.38,.44);F.arrow(r.b,r.h,v,1);F.arrow([c,r.h],r.h,v,1);F.arrow([c,r.h],c,v,1);
    if(t<.3)F.c(F.a('Br',[6.15,6.28,1.5]),'•')}
  let brc=-1;if(t>.46){const dC=1.94+(.7+3.5*(1-ap2))*(1-at);brc=F.a('Br',[-dC,0,0]);const brd=F.a('Br',[-dC-2.28-.5*at-3*lv2,0,0]);F.b(brc,brd,1-at);F.b(c,brc,at);if(at>.5)F.c(brd,'•');
    const v=win(t,.54,.6,.76,.82);F.arrow(c,brc,v,1);F.arrow([brc,brd],brc,v,1);F.arrow([brc,brd],brd,v,1)}
  if(ab>.5&&at<.5)F.c(c,'•');F.o(c,XA,.9,win(t,.36,.44,.6,.72),'p',1);
  F.m=brc>=0?[['C–Br (new)',[c,brc]]]:hI>=0?[['C–H distance',[c,hI]]]:[];return F}},
