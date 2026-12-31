const forceGraph = (x,m,ids)=>{
 const N=x.length/3,c=2.3,L=c**(-6),shift=24*L*(1-2*L)/c
 const d=(i,j)=>[x[3*i]-x[3*j],x[3*i+1]-x[3*j+1],x[3*i+2]-x[3*j+2]]
 const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
 const dist=(i,j)=>{let r=d(i,j);return Math.sqrt(dot(r,r))}
 let accDiff={},oldgap={},results=[]
 for(let i of ids){
   let nb=Array.from({length:N},(_,j)=>j).filter(j=>i!==j).sort((a,b)=>dist(i,a)-dist(i,b))
   let close=nb.filter(j=>dist(i,j)<2.3)
   let nearestOld=nb.find(j=>j<m)
   let minGap=Math.min(...nb.map(j=>Math.abs(dist(i,j)-2.3)))
   let ninter=0,dd=[0,0,0],total=0
   for(let j of close){
     if(j<m) throw 'Direct force'
     if(!accDiff[j]){
       let a=[0,0,0],gap=Infinity
       for(let k=0;k<m;k++){
          let r=dist(j,k);gap=Math.min(gap,r)
          if(r>=c)continue
          let g=24*(2*r**(-14)-r**(-8))+shift/r
          let R=d(j,k)
          for(let u=0;u<3;u++) a[u]-=g*R[u]
       }
       accDiff[j]=a;oldgap[j]=gap
     }
     let a=accDiff[j],r=dist(i,j),R=d(i,j)
     let g=24*(2*r**(-14)-r**(-8))+shift/r
     let dg_r=24*(-28*r**(-16)+8*r**(-10))-shift/r**3
     let v=a.map((s,u)=>-(s*g+R[u]*dot(R,a)*dg_r))
     if(oldgap[j]<c)ninter++
     for(let u=0;u<3;u++)dd[u]+=v[u]
     total+=Math.sqrt(dot(v,v))
   }
   results.push({id:i,direct:dist(i,nearestOld),n12_min:Math.min(...nb.slice(0,12).map(j=>oldgap[j])),ninter,close:close.length,margin:minGap,x4norm:Math.sqrt(dot(dd,dd)),sum:total,dd})
 }
 return results
};
// Functions in this file use x = flattened y from in/tag.npz and m = len(x) in the same archive.
// IDs are original indices of the three roles before removal.
if (typeof module!=="undefined") module.exports=forceGraph
if(typeof module!=="undefined" && require.main===module) {
 const {execFileSync}=require("node:child_process"),fs=require('node:fs')
 process.chdir(__dirname)
 const read=(tag,key)=>{
    const b=execFileSync('unzip',['-p','in/'+tag+'.npz',key+'.npy'])
    const start=10+b.readUInt16LE(8)
    if(!b.toString('ascii',10,start).includes('<f8')) throw Error('need little-endian float64')
    return new Float64Array(b.buffer.slice(b.byteOffset+start,b.byteOffset+b.length))
 }
 const tags={}
 for (const row of fs.readFileSync('out/persistence.csv','utf8').trim().split('\n').slice(1)) {
    const [t,c,a,b]=row.split(',')
    if(!(t in tags))tags[t]=new Set()
    for (const k of [c,a,b])tags[t].add(+k)
 }
 const out=[]
 for(const tag of Object.keys(tags).sort()) {
    let data=forceGraph(read(tag,'y'),read(tag,'x').length/3,[...tags[tag]].sort((a,b)=>a-b))
    out.push(...data.map(p=>({tag,...p})))
 }
 fs.writeFileSync('out/force_v8.json',JSON.stringify(out,null,1)+'\n')
}
