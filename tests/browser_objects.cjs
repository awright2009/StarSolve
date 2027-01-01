const {chromium}=require('playwright')
const assert=require('node:assert/strict')
const dir=process.argv[4]
;(async()=>{
const b=await chromium.launch({executablePath:process.env.BROWSER_EXE})
try{
const c=await b.newContext({viewport:{width:390,height:844}})
const p=await c.newPage()
p.setDefaultTimeout(18000)
p.on('pageerror',e=>console.log(e.message))
await p.addInitScript(()=>{window.Worker=class extends Worker{constructor(...a){super(...a);this.addEventListener('message',({data})=>window.latest=data)}}})
await p.goto(process.argv[2]||'http://127.0.0.1:18912/')
await p.waitForSelector('#offline.ok')
await p.click('#library')
await p.setInputFiles('#files',process.argv[3])
await p.waitForFunction(()=>document.querySelector('#storage').textContent.includes('Saved'))
await c.setOffline(true)
await p.reload()
await p.waitForFunction(()=>document.querySelector('#storage').textContent.includes('Saved'))
for(const [name,prior,utc,unknown] of [['now'],['now','past',false,true],['now','now'],['trail'],['venus',null,true]]){
 await p.setInputFiles('#photo',dir+'/'+name+'.png')
 await p.waitForFunction(n=>document.querySelector('#filename').textContent===n+'.png',name)
 await p.waitForTimeout(300)
 await p.setChecked('#planes',!!prior||name==='trail')
 await p.setChecked('#unknowns',!!unknown)
 if(prior)await p.setInputFiles('#previous',dir+'/'+prior+'.png')
 if(utc){if(!await p.isVisible('#utc'))await p.click('#when summary');await p.fill('#utc','2025-07-10T00:00')}
 await p.evaluate(()=>window.latest=null)
 await p.click('#solve')
 await p.waitForFunction(()=>window.latest)
 const j=await p.evaluate(()=>window.latest)
 assert.equal(j.status,'verified',j.error)
 const planes=j.objects.filter(x=>x.kind==='suspected_plane')
 if(unknown)assert(j.objects.some(x=>x.kind==='unknown'))
 if(prior==='past')assert.deepEqual(planes.map(x=>x.source_x).sort(),[200,500])
 else if(name==='trail')assert.equal(planes[0].flash_count,3)
 else if(utc){
  assert.equal(j.planet_time_source,'explicit')
  assert(j.objects.some(x=>x.name==='Venus'&&x.projection_error_px<2))
 }else assert.equal(j.objects.length,0)
 console.log(name,prior||'-',j.matches.length,'stars',j.objects.length,'annotations')
}
}finally{await b.close()}
})()
