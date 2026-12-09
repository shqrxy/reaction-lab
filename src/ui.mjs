import { chromium } from 'playwright';
const b = await chromium.launch({executablePath:'/usr/bin/google-chrome',args:['--use-gl=swiftshader','--enable-unsafe-swiftshader','--ignore-gpu-blocklist']});
const pg=await b.newPage({viewport:{width:1500,height:950}});const errs=[];pg.on('pageerror',e=>errs.push(e.message));
await pg.route('**/three.min.js',r=>r.fulfill({path:'/tmp/t3/package/build/three.min.js',contentType:'application/javascript'}));
await pg.goto('file:///mnt/project-files/reaction-lab/index.html#hofmann');await pg.waitForTimeout(1500);await pg.evaluate(()=>window.__lab.setT(.5));await pg.waitForTimeout(300);
await pg.screenshot({path:'/tmp/ui/U1.png'});
await (await pg.$('#chart')).screenshot({path:'/tmp/ui/U2.png'});
// click a grid cell
await pg.click('#gt button[data-g="e1"]');await pg.waitForTimeout(800);console.log('loaded',await pg.textContent('#rName'));
await pg.selectOption('#mk','Alcohol');await pg.waitForTimeout(200);console.log('alcohol list',await pg.$$eval('#libList .item b',x=>x.map(y=>y.textContent)));
await pg.selectOption('#mk','');
// classify tests
const tests=['cyclopentene + Br2','cyclopentene Br2, H2O','alkene + mCPBA','OsO4, NMO','2-butyne H2 Lindlar','2-butyne Na/NH3','1-pentyne NaNH2 then MeI','propyne HgSO4, H2SO4, H2O','alkene O3 then DMS','2-methyl-2-pentanol conc H2SO4 heat','2-methylpentane Br2 hv','1-methylcyclopentene BH3 THF then H2O2 NaOH','propene HBr ROOR','2-bromo-2-methylbutane t-BuOK','2-methyl-1-butene H3O+'];
for(const q of tests){await pg.fill('#ta',q);await pg.press('#ta','Enter');await pg.waitForTimeout(250);console.log(q,'=>',await pg.textContent('#rName'))}
await pg.setViewportSize({width:1100,height:900});await pg.waitForTimeout(400);await pg.screenshot({path:'/tmp/ui/U3.png'});
console.log('errs',errs);await b.close();
