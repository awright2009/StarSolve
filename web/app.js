const $=id=>document.getElementById(id)
const say=s=>$('status').textContent=s
const mode=()=>$('mode').value
const wide=()=>mode()==='hipparcos.bin'
const catalogs=new Map(),saved=new Set()
const chart=$('chart'),feed=$('feed'),source=document.createElement('canvas')
const pixels=source.getContext('2d',{willReadFrequently:true})
let inputPhoto,captureTime=null,priorLive
let result,worker,busy=false,live=false,stream,timer,epoch=0,started,ready=false,opening=false
const offlineError=()=>$('offline').textContent='Offline cache unavailable'
if('serviceWorker' in navigator){
 navigator.serviceWorker.register('sw.js').then(()=>navigator.serviceWorker.ready).then(()=>{
  $('offline').textContent='Offline ready'
  $('offline').className='ok'
 }).catch(offlineError)
}else offlineError()

function store(action){
 return new Promise((resolve,reject)=>{
  const req=indexedDB.open('starsolve',1)
  req.onupgradeneeded=()=>req.result.createObjectStore('catalogs')
  req.onerror=()=>reject(req.error)
  req.onsuccess=()=>{
   const db=req.result
   try{
    const tx=db.transaction('catalogs','readwrite')
    const r=action(tx.objectStore('catalogs'))
    tx.oncomplete=()=>resolve(r.result)
    tx.onabort=()=>reject(tx.error)
   }catch(e){reject(e)}
   finally{db.close()}
  }
 })
}
const state=n=>saved.has(n)?'Saved on device':catalogs.has(n)?'This session only':'No catalog loaded'
function controls(){
 $('storage').textContent=state(mode())
 $('storage').className=catalogs.has(mode())?'good':''
 $('solve').textContent=stream?(catalogs.has(mode())?'Capture & solve':'Capture'):'Solve image'
 $('objects').disabled=busy||live
 $('camera').disabled=opening
 $('solve').disabled=opening||busy||live||(!stream&&!ready)
 $('cancel').hidden=!busy||live
 $('live').hidden=!stream||!wide()||(+$('seconds').value>0&&!live)
 $('live').textContent=live?'Stop live':'Start live'
 $('cameraOptions').hidden=!stream
 $('lensRow').hidden=!wide()
 $('save').disabled=!ready||!!stream||busy
 $('json').disabled=!result?.matches||!!stream||busy
 $('mode').disabled=$('lens').disabled=busy||live
 $('camera').textContent=stream?'Stop camera':'Stack / Live'
 $('clean').hidden=!!stream||!ready||busy
 $('seconds').disabled=$('resolution').disabled=busy||live
}
function library(){
 $('catalogs').replaceChildren()
 for(const n of ['hipparcos.bin','deep.bin']){
  const row=document.createElement('div')
  row.className='catalog'
  row.innerHTML='<div>'+(n==='deep.bin'?'Deep · 393 MB':'Hipparcos · 19 MB')+'<small>'+state(n)+'</small></div><a download href="catalogs/'+n+'">Download</a>'
  if(catalogs.has(n)){
   const forget=document.createElement('button')
   forget.textContent='Forget'
   forget.onclick=async()=>{
    forget.disabled=true
    try{
     if(saved.has(n))await store(s=>s.delete(n))
     if(n===mode())reset()
     saved.delete(n);catalogs.delete(n);library()
     $('progress').textContent='Removed from this browser.'
    }catch{$('progress').textContent='Could not remove saved copy.';forget.disabled=false}
   }
   row.append(forget)
  }
  $('catalogs').append(row)
 }
 controls()
}
function manage(){
 stop()
 library()
 $('drawer').showModal()
}
$('library').onclick=$('manage').onclick=manage
$('guide').onclick=()=>{$('help').open=true;manage()}
$('import').onclick=()=>$('files').click()
$('files').onchange=async e=>{
 const files=Array.from(e.target.files)
 e.target.value=''
 $('import').disabled=true
 const messages=[]
 try{
  const manifest=await fetch('catalogs.json').then(r=>r.json())
  for(const f of files){
   const n=Object.keys(manifest).find(n=>manifest[n].size===f.size)
   if(!n){messages.push(f.name+' is not a supported catalog.');continue}
   const chunks=manifest[n].chunks,step=8388608
   let valid=true
   for(let i=0;i<chunks.length;i++){
    $('progress').textContent='Checking '+n+' · '+(i+1)+' / '+chunks.length
    const hash=await crypto.subtle.digest('SHA-256',await f.slice(i*step,(i+1)*step).arrayBuffer())
    if(Array.from(new Uint8Array(hash),v=>v.toString(16).padStart(2,'0')).join('')!==chunks[i]){valid=false;break}
   }
   if(!valid){messages.push(f.name+' failed verification.');continue}
   stop();reset()
   const blob=f.slice()
   catalogs.set(n,blob)
   if($('remember').checked&&!saved.has(n)){
    try{await store(s=>s.put(blob,n));saved.add(n)}
    catch{messages.push('Storage unavailable. Keep the file for next time.')}
   }
   $('mode').value=n
   messages.push(n+' · '+state(n))
   say('Catalog ready. Select Solve image to start.')
   library()
  }
 }catch{messages.push('Unable to read the file. Check your local copy.')}
 $('progress').textContent=messages.join(' ')
 $('import').disabled=false
}
function draw(){
 if(!ready)return
 const w=source.width,h=source.height
 if(chart.width!==w||chart.height!==h){chart.width=w;chart.height=h}
 const g=chart.getContext('2d')
 g.drawImage(source,0,0)
 $('dim').textContent=w+' × '+h
 const unit=Math.max(0.6,Math.max(w,h)/1150)
 g.save();g.scale(unit,unit);const font=chart.clientWidth<600?30:18;g.font='600 '+font+'px system-ui'
 const placed=[]
 for(const m of (result?.matches||[]).slice().sort((a,b)=>a.mag-b.mag)){
  const x=m.x/unit,y=m.y/unit,r=Math.max(4,9-m.mag*.8)
  if($('rings').checked){
   g.beginPath();g.arc(x,y,r,0,Math.PI*2);g.strokeStyle='#80e4d1';g.lineWidth=1.3;g.stroke()
  }
  if(!$('labels').checked||!m.name||placed.length>=32)continue
  const width=g.measureText(m.name).width
  const left=x+r+width+6<w/unit?x+r+4:x-r-width-4
  if(left<1||y<font||y>h/unit-10||placed.some(([a,b,c])=>Math.abs(b-y)<font+4&&a<left+width+5&&c>left-5))continue
  placed.push([left,y,left+width])
  g.lineWidth=3;g.strokeStyle='#06101a';g.fillStyle='white'
  g.strokeText(m.name,left,y+5);g.fillText(m.name,left,y+5)
 }
 for(const m of result?.objects||[]){
  const x=m.source_x/unit,y=m.source_y/unit
  const color={planet:'#439aff',suspected_plane:'#ff5353',unknown:'#aaa'}[m.kind]
  g.strokeStyle=color;g.lineWidth=m.kind==='unknown'?1.2:2.8
  g.beginPath();g.arc(x,y,Math.max(m.kind==='unknown'?5:12,m.radius/unit),0,2*Math.PI);g.stroke()
  if(m.trail_segment_px){
   const [a,b,c,d]=m.trail_segment_px
   g.beginPath();g.moveTo(a/unit,b/unit);g.lineTo(c/unit,d/unit);g.stroke()
  }
  if(m.name&&$('labels').checked){
   const left=Math.max(3,Math.min(x+14,w/unit-g.measureText(m.name).width-4)),top=Math.max(font,y-12)
   g.lineWidth=4;g.strokeStyle='#09121d';g.fillStyle=color
   g.strokeText(m.name,left,top);g.fillText(m.name,left,top)
  }
 }
 g.restore()
}
function show(r,elapsed){
 result=r
 const info=[]
 if(r?.planet_time_source==='unavailable')info.push('Planets skipped. Set the UTC capture time and solve again.')
 if(r?.objects){
  const names=r.objects.filter(m=>m.kind==='planet').map(m=>m.name)
  if(r.planet_jd)info.push((names.join(', ')||'No planet matches')+' · '+r.planet_time_source)
  for(const [kind,label] of [['suspected_plane','suspected aircraft'],['unknown','unknown']]){
   const n=r.objects.filter(m=>m.kind===kind).length
   if(n)info.push(n+' '+label)
  }
 }
 $('objectStatus').textContent=info.join(' · ')
 $('badge').textContent=r?.status||'—'
 $('timing').textContent=elapsed?Math.round(elapsed)+' ms · '+r.detected+' detections':''
 const deg=v=>v==null?'—':v.toFixed(4)+'°'
 $('stats').replaceChildren()
 for(const [label,v] of Object.entries({'Right ascension':deg(r?.ra),Declination:deg(r?.dec),Roll:deg(r?.roll),'Field of view':r?.fov?.map(f=>f.toFixed(2)+'°').join(' × '),Matches:r?.matches?.length,'RMS error':r?.rms?.toFixed(2)+' px'})){
  const div=document.createElement('div')
  div.innerHTML='<small>'+label+'</small><strong></strong>'
  div.lastChild.textContent=r?.matches?v:'—'
  $('stats').append(div)
 }
 draw();controls()
}
$('rings').onchange=$('labels').onchange=draw
function capture(img,w,h,max){
 const scale=Math.min(1,max/Math.max(w,h))
 const x=Math.round(w*scale),y=Math.round(h*scale)
 if(Math.min(x,y)<32)throw Error('Frame too small or camera not ready.')
 if(source.width!==x||source.height!==y){source.width=x;source.height=y}
 source.dataset.width=w;source.dataset.height=h
 pixels.drawImage(img,0,0,x,y)
 ready=true
}
function reset(){
 worker?.terminate();worker=null;busy=false
 clearTimeout(timer)
}
function stop(){
 opening=false
 epoch++
 if(busy){reset();show(null)}
 priorLive=null;live=false;clearTimeout(timer)
 stream?.getTracks().forEach(t=>t.stop())
 stream=null;feed.srcObject=null;feed.hidden=$('reticle').hidden=true
 feed.style.opacity=1
 controls()
}
$('mode').onchange=()=>{reset();controls();say('Select Solve to use this catalog.')}
async function photo(file){
 stop()
 const id=epoch,img=new Image(),url=file?URL.createObjectURL(file):'orion.jpg'
 try{
  img.src=url
  await img.decode()
  const solution=file?null:await fetch('orion.json').then(r=>r.json())
  if(id!==epoch)return
  inputPhoto=file;captureTime=null;$('utc').value='';$('previous').value=''
  capture(img,img.naturalWidth,img.naturalHeight,3000)
  $('filename').textContent=file?.name||'Orion · saved example'
  show(solution)
  say(file?'Photo ready. Choose a catalog and solve.':'Saved Orion example. '+(catalogs.has(mode())?'Solve again locally.':'Add a catalog to solve locally.'))
 }catch{if(id===epoch)say('Could not open photo. Try JPEG or PNG.')}
 finally{if(file)URL.revokeObjectURL(url)}
}
$('open').onclick=()=>$('photo').click()
$('photo').onchange=e=>{if(e.target.files.length)photo(e.target.files[0]);e.target.value=''}
$('demo').onclick=()=>photo()
$('seconds').onchange=()=>{
 try{localStorage.setItem('star-stack', $('seconds').value)}catch{}
 controls()
}
try{
 const savedTime=localStorage.getItem('star-stack')
 if(['0','2','5','10'].includes(savedTime))$('seconds').value=savedTime
}catch{}
$('native').onclick=()=>{stop();$('still').click()}
$('still').onchange=e=>{if(e.target.files.length)photo(e.target.files[0]);e.target.value=''}
$('clean').onclick=()=>source.toBlob(b=>download(b,'png'))
$('camera').onclick=async()=>{
 if(stream){stop();say('Camera stopped.');return}
 stop()
 const id=epoch
 opening=true;controls()
 try{
  const s=await navigator.mediaDevices.getUserMedia({audio:false,video:{facingMode:{ideal:'environment'},width:{ideal:2560},height:{ideal:1440}}})
  if(id!==epoch){s.getTracks().forEach(t=>t.stop());return}
  feed.srcObject=stream=s
  feed.hidden=$('reticle').hidden=false
  await feed.play()
  if(id!==epoch)return
  opening=false
  $('utc').value='';$('previous').value=''
  show(null);say('Hold still. Use a stack for faint stars or a single frame for live solving.')
 }catch{if(id===epoch){stop();say('Camera unavailable. Check camera permission or open a photo.')}}
}
function fail(message){
 reset();stop();show(null);say(message)
}
async function stack(seconds,id){
 // Sample distinct video frames at up to 10 Hz. Use one fixed accumulator
 // and commit only the finished image, preserving the old photo on cancel.
 const canvas=document.createElement('canvas')
 const ctx=canvas.getContext('2d',{willReadFrequently:true})
 const scale=Math.min(1,+$('resolution').value/Math.max(feed.videoWidth,feed.videoHeight))
 const w=canvas.width=Math.round(feed.videoWidth*scale),h=canvas.height=Math.round(feed.videoHeight*scale)
 if(!w||!h)throw Error('Camera is not ready.')
 const sums=new Uint16Array(w*h*3),start=performance.now()
 let count=0,last=-1
 do{
  if(id!==epoch)return
  if(feed.currentTime!==last){
   last=feed.currentTime
   ctx.drawImage(feed,0,0,w,h)
   const a=ctx.getImageData(0,0,w,h).data
   for(let i=0,j=0;i<a.length;i+=4){
    sums[j++]+=a[i];sums[j++]+=a[i+1];sums[j++]+=a[i+2]
   }
   count++
  }
  say('Hold still · '+Math.max(0,seconds-(performance.now()-start)/1000).toFixed(1)+' s · '+count+' frames')
  await new Promise(resolve=>setTimeout(resolve,100))
 }while(performance.now()-start<seconds*1000&&count<120)
 if(id!==epoch)return
 if(count<2)throw Error('Camera stalled. Try Open photo.')
 const image=ctx.createImageData(w,h),a=image.data
 for(let i=0,j=0;i<a.length;i+=4){
  a[i]=sums[j++]/count;a[i+1]=sums[j++]/count;a[i+2]=sums[j++]/count;a[i+3]=255
 }
 source.width=w;source.height=h;pixels.putImageData(image,0,0)
 ready=true
 $('filename').textContent=seconds+' s stack · '+count+' frames'
}
$('planes').onchange=()=>{$('motion').hidden=!$('planes').checked}
$('forget').onclick=()=>{$('previous').value=''}
$('objects').onchange=()=>{if(ready&&!stream){show(null);say('Solve again to update annotations.')}}

async function priorPixels(file,w,h){
 const url=URL.createObjectURL(file),img=new Image()
 try{
  img.src=url;await img.decode()
  if(img.naturalWidth!==source.dataset.width*1||img.naturalHeight!==source.dataset.height*1)throw Error('Choose an earlier photo with matching dimensions.')
  const cv=document.createElement('canvas');cv.width=w;cv.height=h
  const ctx=cv.getContext('2d');ctx.drawImage(img,0,0,w,h)
  return ctx.getImageData(0,0,w,h).data
 }finally{URL.revokeObjectURL(url)}
}
async function solve(){
 if(busy)return
 if((!stream||live)&&!catalogs.has(mode())){manage();return}
 try{
  started=performance.now()
  if(stream){
   const began=Date.now()
   const seconds=+$('seconds').value
   if(seconds&&!live){
    const id=epoch
    busy=true;controls()
    await stack(seconds,id)
    if(id!==epoch)return
    busy=false
   }else{
    capture(feed,feed.videoWidth,feed.videoHeight,+$('resolution').value)
    $('filename').textContent='Camera frame'
   }
   captureTime=(Date.now()+began)/2;inputPhoto=null
   source.dataset.width=feed.videoWidth;source.dataset.height=feed.videoHeight
   if(!live){stop();show(null)}
   if(!catalogs.has(mode())){say('Capture ready. Save the unmarked PNG or add a catalog to solve.');return}
  }
  const w=source.width,h=source.height,rgba=pixels.getImageData(0,0,w,h).data
  const file=worker?undefined:catalogs.get(mode())
  busy=true
  if(!worker){
   worker=new Worker('worker.js')
   worker.onerror=()=>fail('Solver stopped. Try a smaller frame or the wide catalog.')
   worker.onmessage=({data})=>{
    if(data.error){fail(data.error);return}
    busy=false
    if(live){feed.style.opacity=0;$('reticle').hidden=true}
    show(data,performance.now()-started)
    say((live?'Live · ':'')+(data.matches?'Verified with '+mode():data.status==='ambiguous'?'Multiple solutions. Try a different field.':'No match. Try a sharper exposure or another catalog.'))
    if(live)timer=setTimeout(solve,data.matches?0:100)
   }
  }
  if(!live||file){show(null);say(file?'Loading local index and solving…':'Solving…')}
  controls()
  const explicit=$('utc').value,time=explicit?Date.parse(explicit+'Z'):captureTime
  if(explicit&&!Number.isFinite(time))throw Error('Invalid UTC time.')
  const planes=$('planes').checked
  const flags=+$('planets').checked+2*$('unknowns').checked+4*planes+8*(time!=null)+16*(!explicit&&captureTime!=null)
  const exif=flags&1&&time==null?inputPhoto?.slice(0,8388608):undefined
  let previous
  if(planes&&live){
   if(priorLive?.w===w&&priorLive.h===h)previous=priorLive.rgba
   priorLive={w,h,rgba:rgba.slice()}
  }else if(planes&&$('previous').files.length){
   const id=epoch
   previous=await priorPixels($('previous').files[0],w,h)
   if(id!==epoch)return
  }
  worker.postMessage({file,name:mode(),rgba,w,h,lens:$('lens').checked,flags,time,exif,previous},previous?[rgba.buffer,previous.buffer]:[rgba.buffer])
 }catch(e){fail(e.message)}
}
$('solve').onclick=solve
$('live').onclick=()=>{
 if(live){stop();say('Live capture stopped.');return}
 if(!catalogs.has(mode())){manage();return}
 live=true;solve()
}
$('cancel').onclick=()=>{stop();say('Canceled.')}
document.addEventListener('visibilitychange',()=>{if(document.hidden&&stream){stop();say('Camera stopped.')}})
window.addEventListener('pagehide',stop)
function download(blob,ext){
 if(!blob)return
 const a=document.createElement('a')
 a.href=URL.createObjectURL(blob);a.download='StarSolve.'+ext
 a.click();setTimeout(()=>URL.revokeObjectURL(a.href),60000)
}
$('save').onclick=()=>chart.toBlob(b=>download(b,'png'))
$('json').onclick=()=>download(new Blob([JSON.stringify({...result,width:chart.width,height:chart.height,credit:'HYG / AT-HYG, David Nash and contributors, CC BY-SA 4.0'},null,2)],{type:'application/json'}),'json')
controls()
photo()
for(const n of ['hipparcos.bin','deep.bin']){
 try{
  const blob=await store(s=>s.get(n))
  if(blob){saved.add(n);catalogs.set(n,blob);library()}
 }catch{}
}
