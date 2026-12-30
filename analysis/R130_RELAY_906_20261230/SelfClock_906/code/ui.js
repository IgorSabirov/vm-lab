const node=k=>document.getElementById(k), val=k=>node(k).value;
const list=arr=>'<div class="names">'+arr.slice(0,30).join(' ')+(arr.length>30?' …':'')+'</div>';
function single(){
 let ray=val('ray'),w=val('word'),k=+val('depth'),d=+val('metric');
 function get(a){
    let x=s[a][ray].slice(0,k);
    for(let i=0;i<d;i++)x=x.slice(1).map((v,i)=>v-x[i]);
    return x
 }
 let times=get(w),opts=Object.keys(s).filter(x=>get(x).join()===times.join());
 node('out').innerHTML='<div class="clock">'+(times.length?times.map(v=>'<span>'+v+'</span>').join(''):'Для разности пока мало отметок')+'</div><strong>Совместимо '+opts.length+' из 16</strong>'+list(opts);
 return opts
}
function two(){
 let w=val('target'),ss=val('side')==='b'?['1','-1']:[val('side')],k=+val('window'),sel=val('which').split('');
 const names=['A₀B₂','A₁B₀','A₂B₁'];
 function get(x){return ss.flatMap(g=>sel.map(i=>c[x][g][i].slice(0,k)))}
 let z=get(w),opts=Object.keys(c).filter(x=>get(x).join()===z.join()),t=0;
 let text=ss.map(g=>sel.map(i=>'<div class="trace"><b>'+(g==='1'?'+ ':'− ')+names[i]+'</b>'+z[t++].split('').map(v=>'<span class="'+(v==='1'?'hit':'')+'">'+v+'</span>').join('')+'</div>').join('')).join('');
 function colors(bit){
    return [0,1,2].map(i=>{
       const d=new Set(opts.map(x=>{let m=parseInt(x[i],16)>>bit;return (m&1)+((m>>1)&2)}));
       return d.size===1?[...d][0]:'?'
    }).join('')
 }
 node('out2').innerHTML=text+'<p><strong>Совместимо '+opts.length+' из 729</strong></p>'+list(opts)+'<div class="measure">Общие цвета <b>A '+colors(0)+'</b><b>B '+colors(1)+'</b></div>';
 return opts
}
for(const i of ['word','ray','depth','metric'])node(i).addEventListener('change',single);
for(const i of ['target','side','window','which'])node(i).addEventListener('change',two);
single();two();
