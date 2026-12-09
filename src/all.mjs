import { chromium } from 'playwright';
const b = await chromium.launch({executablePath:'/usr/bin/google-chrome',args:['--use-gl=swiftshader','--enable-unsafe-swiftshader','--ignore-gpu-blocklist']});
const pg=await b.newPage({viewport:{width:1500,height:950}});const errs=[];pg.on('pageerror',e=>errs.push(e.message));pg.on('console',m=>{if(m.type()==='error')errs.push(m.text())});
await pg.route('**/three.min.js',r=>r.fulfill({path:'/tmp/t3/package/build/three.min.js',contentType:'application/javascript'}));
await pg.goto('file:///mnt/project-files/reaction-lab/index.html');await pg.waitForTimeout(1200);
// numeric check of every build
const bad=await pg.evaluate(()=>{const out=[];for(const r of window.__lab.RX){const nf=(r.faces||[0]).length;for(let f=0;f<nf;f++)for(let i=0;i<=100;i++){const t=i/100;try{const F=r.build(t,f);
  for(const a of F.at)if(a.p.some(x=>!isFinite(x))){out.push(r.id+' NaN t='+t+' '+a.e);break}
  // clash check: heavy atoms closer than .7 that aren't bonded
  }catch(e){out.push(r.id+' f'+f+' t='+t+' '+e.message);break}}}return out.slice(0,40)});
console.log('bad',bad);
const ids=process.argv.slice(2).length?process.argv.slice(2):await pg.evaluate(()=>window.__lab.RX.map(r=>r.id));
const fs=await import('fs');fs.mkdirSync('/tmp/ui/shots',{recursive:true});
for(const id of ids){await pg.evaluate(id=>window.__lab.loadRxId(id,false),id);await pg.waitForTimeout(300);
  for(const t of [0,.3,.55,.8,1]){await pg.evaluate(t=>window.__lab.setT(t),t);await pg.waitForTimeout(120);
    await (await pg.$('#stage')).screenshot({path:`/tmp/ui/shots/${id}-${t}.png`})}}
console.log('errs',errs.slice(0,10));await b.close();
