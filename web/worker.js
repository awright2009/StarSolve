/** @file worker.js Runs the native solver off the browser UI thread. */
importScripts('core.js')
let core,mode
onmessage=async({data})=>{
 try{
  const {file,name,rgba,w,h,lens}=data
  if(!core){
   core=await StarSolve()
   // Coalesce libc++ small reads so FileReaderSync crosses the browser boundary once per MiB.
   let block,begin=-1
   core.WORKERFS.stream_ops.read=(stream,buf,offset,length,pos)=>{
    const src=stream.node.contents
    let n=0
    while(n<length&&pos<src.size){
     if(!block||pos<begin||pos>=begin+block.length){
      begin=pos
      block=new Uint8Array(core.WORKERFS.reader.readAsArrayBuffer(src.slice(begin,begin+1048576)))
      if(!block.length)throw Error('Catalog read interrupted.')
     }
     const count=Math.min(length-n,block.length-(pos-begin))
     buf.set(block.subarray(pos-begin,pos-begin+count),offset+n)
     pos+=count;n+=count
    }
    return n
   }
   core.FS.mkdir('/stars')
   core.FS.mount(core.WORKERFS,{blobs:[{name,data:file}]},'/stars')
   mode=name
  }
  if(mode!==name)throw Error('Catalog changed. Retry the solve.')
  const p=core._malloc(rgba.byteLength)
  if(!p)throw Error('Insufficient memory. Try a smaller image.')
  try{
   core.HEAPU8.set(rgba,p)
   const result=JSON.parse(core.UTF8ToString(core._solve_frame(p,w,h,+(name==='deep.bin'),+lens)))
   postMessage(result)
  }finally{core._free(p)}
 }catch(e){postMessage({error:e.message||'Browser memory limit reached. Try the wide catalog.'})}
}
