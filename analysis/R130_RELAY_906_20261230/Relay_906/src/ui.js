'use strict';
const by=id=>document.getElementById(id);
const series=(s,d)=>panels[s+','+d],deltas=[-2,0,2];
function draw(){
 const j=Number(by('j').value),s=Number(by('sign').value);
 const rows=deltas.map(d=>series(s,d)[j]);
 by('tick').textContent='j = '+j;
 by('prev').disabled=j===0;by('next').disabled=j===69;
 const cell=x=>'<td'+(x?' class="on"':'')+'>'+x+'</td>';
 by('data').innerHTML=rows.map((v,l)=>'<tr><th scope="row">'+deltas[l]+'</th><td>'+v.D+'</td><td>'+v.Y2+'</td>'+cell(v.q31)+cell(v.q13)+'<td><b>'+v.A3+' / '+v.B3+'</b></td><td>'+(v.actions||'·')+'</td></tr>').join('');
 const ids=keys=>new Set(deltas.map(d=>series(s,d).slice(0,j+1).map(v=>keys.map(a=>v[a]).join(',')).join('|'))).size;
 const hint=(s<0&&j===10?'Деление 3 у всех одновременно. Тройка уже переместилась, и на A сохранилось 0, 1 или 2 её носителя. ':s<0&&j===17?'Следующий исполнитель. Теперь крайние варианты поменялись местами по количеству троек. ':'');
 by('message').textContent=hint+'Различимых записей с начала по D и Y₂ — '+ids(['D','Y2'])+' из 3. С добавлением 31 — '+ids(['D','Y2','q31'])+' из 3.';
 const start=Math.max(0,Math.min(j-7,55));
 let lines='<div class="track"><b>Такт</b>'+Array.from({length:15},(_,i)=>'<i>'+String(i+start)+'</i>').join('')+'</div>';
 let raw='';
 for(const d of deltas){
   const seq=series(s,d);
   raw+='d = '+d+'    '+seq[j].masks+'\n';
   for(const c of ['31','13']){
     const k='q'+c;
     lines+='<div class="track"><b>'+d+'  ·  '+c+'</b>'+seq.slice(start,start+15).map((v,i)=>'<i class="'+(v[k]?'hot ':'')+(i+start===j?'here':'')+'">'+(v[k]?'●':'·')+'</i>').join('')+'</div>';
     raw+='  '+c+'   '+(seq.map((v,i)=>v[k]&&i<=j?String(i):'').filter(Boolean).join(' ')||'—')+'\n';
   }
   raw+='\n';
 }
 by('tracks').innerHTML=lines;
 by('values').textContent=raw;
}
by('sign').onchange=draw;
by('j').oninput=draw;
by('prev').onclick=()=>{by('j').value=Math.max(0,+by('j').value-1);draw()};
by('next').onclick=()=>{by('j').value=Math.min(69,+by('j').value+1);draw()};
by('mark').onclick=()=>{by('sign').value=-1;by('j').value=10;draw()};
by('early').onclick=()=>{by('j').value=by('sign').value<0?7:2;draw()};
draw();
