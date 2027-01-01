const version='starsolve-shell-v4'
const urls=['./','index.html','style.css','app.js','worker.js','core.js','core.wasm','app.webmanifest','icon.png','icon.svg','orion.jpg','orion.json','catalogs.json','NOTICE.txt','OpenCV.txt','Astronomy.txt','SoftFloat.txt','Emscripten.txt','Eigen.txt'].map(p=>new URL(p,self.registration.scope).href)
self.oninstall=e=>e.waitUntil((async()=>{
 const cache=await caches.open(version)
 await cache.addAll(urls.map(url=>new Request(url,{cache:'reload'})))
 await self.skipWaiting()
})())
self.onactivate=e=>e.waitUntil((async()=>{
 for(const key of await caches.keys())if(key.startsWith('starsolve-shell-')&&key!==version)await caches.delete(key)
 await clients.claim()
})())
self.onfetch=e=>{
 const url=new URL(e.request.url)
 if(e.request.mode==='navigate')url.search=''
 if(e.request.method==='GET'&&urls.includes(url.href))
  e.respondWith(caches.open(version).then(c=>c.match(url.href)).then(r=>r||fetch(e.request)))
}
