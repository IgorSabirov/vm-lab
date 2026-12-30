const el=id=>document.getElementById(id),get=id=>el(id).value;
const list=Object.keys(tr).sort(),all=Object.keys(series).sort(),distinct=a=>[...new Set(a)];
const shown=a=>a.length>18?a.slice(0,18).join(' ')+' …':a.join(' ');
function stamps(w){return series[w][0].slice(0,+get('neg')).map(x=>-x-1).reverse().concat(series[w][1].slice(0,+get('pos')))}
function values(w){
 let a=stamps(w);
 for(let i=0;i<+get('diff');i++)a=a.slice(1).map((v,j)=>v-a[j]);
 return a.join('  ');
}
function drawOne(){
 let w=get('one'),data=values(w),a=stamps(w);
 let pool=get('scope')==='36'?list:all;
 let matches=pool.filter(v=>values(v)===data);
 let lim=a[a.length-1]-a[0],x=t=>35+(t-a[0])*610/lim;
 let svg='<svg viewBox="0 0 680 115" role="img" aria-label="Времена прохождений '+a.join(' ')+'"><path stroke="#8096a8" stroke-width="2" d="M20 68H660"/><path stroke="#293549" stroke-width="1.8" stroke-dasharray="5 3" d="M'+x(-0.5)+' 6V111"/>';
 a.forEach((t,i)=>{
  let p=x(t);
  svg+='<path d="M'+p+' 42V68" stroke="#1c3560" stroke-width="2"/><text x="'+p+'" y="31" text-anchor="middle">'+t+'</text>';
  svg+=t<0?'<rect x="'+(p-7)+'" y="61" width="14" height="14" fill="#b25304"/>':'<circle cx="'+p+'" cy="68" r="7.7" fill="#1d4e9c"/>';
  if(i)svg+='<text x="'+(x(a[i-1])+p)/2+'" y="102" fill="#394753" text-anchor="middle">'+(t-a[i-1])+'</text>';
 });
 el('chart').innerHTML=svg+'</svg>';
 el('summary').innerHTML='<div class="measure"><span>Показание <b>'+(data||'нет данных')+'</b></span><span>Осталось <b>'+matches.length+' из '+pool.length+'</b></span></div><p class="names">'+shown(matches)+'</p>';
 return matches;
}
function readAt(w,s,t,visible){
 let z=tr[w][s][t],key=get('read'),O=visible?z.I:z.O;
 if(key==='E2O')return z.E.split(' ').filter(x=>x==='02'||x==='10').join(' ')+' | '+O;
 if(key==='P')return z.E.split(' ').includes('22')?'22':'–';
 if(key==='O')return O;
 if(key==='EO')return (z.E||'–')+' | '+O;
 if(key==='ET')return (z.E||'–')+' | '+(z.T||'–');
 return z[key]===''?'–':z[key];
}
function matchPanel(){
 let w=get('seed'),dirs=get('sign')==='pm'?['-1','1']:[get('sign')],h=+get('h');
 const key=a=>JSON.stringify(dirs.map(s=>Array.from({length:h},(_,t)=>readAt(a,s,t,false))));
 let code=key(w),pool=list.filter(a=>key(a)===code),pis=distinct(pool.map(a=>pi[a])).sort();
 el('answer').innerHTML='<div class="measure"><span>Осталось <b>'+pool.length+' из 36</b></span><span>Возможные Π <b>'+pis.join(' · ')+'</b></span></div><p class="names">'+shown(pool)+'</p>';
 let res='<div class="scroll"><table><thead><tr><th>Шаг j</th><th>Сигнал</th><th>Цвета A / B</th></tr></thead><tbody>';
 for(let s of dirs)for(let j=0;j<h;j++){
    let t=s==='-1'?h-j-1:j;
    let a=pool.map(u=>tr[u][s][t].v);
    let cons=a[0].split('').map((v,i)=>a.every(x=>x[i]===v)?v:'?').join('');
    res+='<tr><td>'+(s==='-1'?'−':'+')+t+'</td><td>'+readAt(w,s,t,true)+'</td><td>'+cons+'</td></tr>';
 }
 el('signals').innerHTML=res+'</tbody></table></div>';
 return pool;
}
for(let id of ['one','scope','neg','pos','diff'])el(id).addEventListener('change',drawOne);
for(let id of ['seed','sign','read','h'])el(id).addEventListener('change',matchPanel);
drawOne();matchPanel();
