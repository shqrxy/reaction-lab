/* tertiary alcohol: E1 (hbr=false) or SN1 with HBr (hbr=true) */
function tert(t,hbr){const F=new Fr();const pr=sg(t,.06,.2),q=sg(t,.25,.45);
  const dpE=hbr?0:sg(t,.6,.84),m=hbr?sg(t,.45,.58):0,q2=hbr?sg(t,.58,.82):0,s=-T3+T3*q+T3*q2;
  const c=F.a('C',[0,0,0]);alkyl(F,c,dir(s,90),1);alkyl(F,c,dir(s,210),1);
  const d3=dir(s,330),c3=F.a('C',M(d3,1.54-.2*dpE));F.b(c,c3,1+dpE);
  const U=umb(d3,T3,XA),k=D(U[1],XA)<D(U[2],XA)?1:2,hrem=U[k],hst=U[3-k],tg=pair([U[0],hst],sp2pair(M(d3,-1),XA));
  alkyl(F,c3,sl(U[0],tg[0],dpE),2,XA,d3);F.h(c3,sl(hst,tg[1],dpE));
  let re={b:-1,h:-1};if(hbr)F.h(c3,hrem);else re=ptx(F,c3,hrem,dpE,sg(t,.5,.6),sg(t,.86,.96),'O',2,1.09,.98);
  const sd=sg(t,.32,.5),o=F.a('O',[1.43+3.2*q,1.6*sd,1.4*sd]);F.b(c,o,1-q);const ud=umb(XA,.33,ZA);F.h(o,ud[0],.96);
  let don,hp;
  if(!hbr){const r=ptx(F,o,ud[1],1-pr,sg(t,0,.06),sg(t,.2,.3),'O',2,.96,.98);don=r.b;hp=r.h;if(pr<.5)F.c(don,'+')}
  else{const Dd=.96+1.41+.55+3.1*(1-sg(t,0,.06))-.3*pr,b1=A([1.43,0,0],M(ud[1],Dd)),sn=Math.sin(Math.PI*m);
    const bp=q2>0?[-(1.94+2.46*(1-q2)),0,0]:A(LP(b1,[-4.4,0,0],m),M([0,.5,-.866],3.2*sn));
    don=F.a('Br',bp);F.b(c,don,q2);hp=F.a('H',LP(A(bp,M(ud[1],-1.41)),A(F.P(o),M(ud[1],.96)),pr));F.b(don,hp,1-pr);
    if(pr<.3){F.c(don,'δ−');F.c(hp,'δ+')}if(pr>.5&&q2<.5)F.c(don,'−');F.arrow(don,c,win(t,.54,.6,.74,.82))}
  F.b(o,hp,pr);
  if(pr>.5&&q<.5)F.c(o,'+');if(q>.5&&(hbr?q2<.5:dpE<.5))F.c(c,'+');if(dpE>.5)F.c(re.b,'+');
  const v0=win(t,.03,.08,.15,.2);F.arrow(o,hp,v0);F.arrow([hp,don],don,v0);F.arrow([c,o],o,win(t,.22,.27,.38,.45));
  if(!hbr){const v=win(t,.56,.62,.78,.84);F.arrow(re.b,re.h,v);F.arrow([c3,re.h],[c,c3],v);F.o(c3,XA,.7,win(t,.65,.8,.9,1),'p',1)}
  F.o(c,XA,.9,win(t,.35,.45,hbr?.6:.65,hbr?.74:.8),hbr?'empty':'empty');
  F.m=hbr?[['C–O distance',[c,o]],['C–Br distance',[c,don]]]:[['C–O distance',[c,o]],['C2–C3 bond',[c,c3]]];return F}
