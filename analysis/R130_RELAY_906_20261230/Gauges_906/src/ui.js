const by=id=>document.getElementById(id), choice=id=>by(id).value;
const words=Object.keys(records).sort(), balanced=words.filter(w=>records[w][0]);
function dropdown(id,keys,initial){
 by(id).innerHTML=keys.map(k=>'<option value="'+k+'">'+k+'</option>').join('');
 by(id).value=initial;
}
function refresh(){
 const small=choice('pool')==='36',pool=small?balanced:words;
 if(!small&&choice('how')==='old')by('how').value='Z';
 const method=choice('how'),x=pool.includes(choice('word'))?choice('word'):'7BC';
 if(by('word').value!==x)by('word').value=x;
 const h=Number(choice('depth')),rays=choice('sign')==='both'?[2,3]:[choice('sign')==='+'?2:3];
 function value(r,t){
   const b=(k,j)=>(Number(r[k][t])>>j)&1;
   if(['T','F','Y'].includes(method))return [0,1,2].map(i=>b(method,i)).join('');
   if(method==='Z')return r.Z.slice(3*t,3*t+3).replace(/[012]/g,d=>['−','0','+'][d]);
   const a=[];
   if(method!=='EY')a.push(String(Number(r.D[t])-3));
   if(method!=='DY')a.push(b('E',0));
   if(method==='pure')a.push(b('E',1));
   else if(method!=='old'&&method!=='DE')a.push(b('Y',method.startsWith('mix')?Number(method[3]):2));
   return a.join('/');
 }
 function blocks(w){return rays.map(k=>Array.from({length:h},(_,i)=>value(records[w][k],i)))}
 function key(w){return (method==='old'?records[w][1]:'')+JSON.stringify(blocks(w))}
 const table=new Map();
 for(let w of pool){let k=key(w);if(!table.has(k))table.set(k,[]);table.get(k).push(w)}
 const possible=table.get(key(x)),unique=[...table.values()].filter(b=>b.length===1).length;
 let body='<div class="measure"><span>Классов <b>'+table.size+'</b></span><span>Восстановлено <b>'+unique+' из '+pool.length+'</b></span></div>';
 if(method==='old')body+='<p>Класс креплений M1 &nbsp; <b>'+records[x][1]+'</b></p>';
 blocks(x).forEach((a,i)=>body+='<div class="trace"><b>'+(rays[i]===2?'Вперёд':'Назад')+'</b>'+a.map(s=>'<span>'+s+'</span>').join('')+'</div>');
 body+='<p>Совместимых слов &nbsp; <b>'+possible.length+'</b></p><div class="names">'+possible.map(w=>'<b>'+w+'</b>').join(' ')+'</div>';
 if(possible.length===1){
    let w=possible[0];
    body+='<p><b>Восстановленная траектория</b></p><p class="hint">Показаны первые шесть полных шагов в обе стороны. Расчёт от единственного совместимого слова по закону G. Начало маски у A₀.</p><div class="scroll"><table id="signals"><thead><tr><th>Шаг</th><th>Назад</th><th>Вперёд</th></tr></thead><tbody>';
    for(let i=0;i<6;i++)body+='<tr><td>'+(i+1)+'</td><td>'+records[w][3].states[i]+'</td><td>'+records[w][2].states[i]+'</td></tr>';
    body+='</tbody></table></div>';
 }else{
    body+='<p>Следующий шаг для первых кандидатов</p><div class="names">'+possible.slice(0,6).map(w=>w+' → '+records[w][2].states[0]).join('<br>')+'</div>';
 }
 by('answer').innerHTML=body;
 return [possible,unique,table.size];
}
function reload(){
 const small=choice('pool')==='36',p=small?balanced:words;
 dropdown('word',p,p.includes(choice('word'))?choice('word'):'7BC');
 by('how').options[0].disabled=!small;
 return refresh();
}
for(const c of ['word','sign','how','depth'])by(c).addEventListener('change',refresh);
by('pool').addEventListener('change',reload);
reload();
