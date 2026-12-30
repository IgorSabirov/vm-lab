'use strict';
const by=id=>document.getElementById(id);
function model(k,sign,j){
  const n=13+2*k,q=sign<0?j:n-1-j;
  const rows=[1,3,5].map(x=>{
    const seq=panels[k+'-'+x], row=seq[q],w=row[8],middle=w.at(-1)+w.slice(0,2);
    const state=sign<0?row[6]:row[8];
    const tq=seq.find(r=>r[3]===1)[0];
    const mark=sign<0?tq:n-1-tq;
    return {x,y:6-x,d:row[1],b:row[2],e:row[3],a:row[4],v:row[5],middle,state,mark};
  });
  return {q,j,n,rows};
}
function draw(){
  const k=+by('k').value,s=+by('dir').value,t=by('j'),n=13+2*k;
  t.max=n-1;t.value=Math.min(+t.value,n-1);
  const j=+t.value, {q,rows}=model(k,s,j);
  by('tick').textContent='j = '+j;
  by('prev').disabled=j===0;by('next').disabled=j===n-1;
  by('caption').textContent=(s<0?'Назад от W('+k+') к W('+(k+1)+')':'Вперёд от W('+(k+1)+') к W('+k+')')+'   ·   q = '+q+'   ·   '+n+' шагов';
  const pulse=value=>'<td'+(value?' class="on"':'')+'>'+value+'</td>';
  by('grid').innerHTML=rows.map(r=>'<tr><th scope="row">'+r.x+' / '+r.y+'</th><td>'+r.d+'</td><td>'+r.b+'</td>'+pulse(r.e)+'<td>'+r.a+'</td><td>'+r.v+'</td><td>'+(q===8?'<strong>'+r.middle+'</strong>':'·')+'</td></tr>').join('');
  const marks=rows.filter(r=>r.e).map(r=>r.x);
  by('status').textContent=q===8?'У всех D = +1. Образ одной и той же перестройки в полном кольце различен для всех трёх расстановок.':
      marks.length?'Только при x = '+marks[0]+' прошла встреча M с V по линии A. У всех трёх колец D и Y равны нулю.':
      q===6?'Участник B пары V имеет три разных цвета, хотя оба первых показания совпадают.':
      q===2?'Прохождение пары V при цветах 22. От него до смешанного контакта по обратному ходу ровно x тактов.':
      q===9?'Две встречи 33 одновременно. Обе последовательности контактов пришли к общей отметке Y.':
      q===1?'Цвета пары V равны 11. Это первая часть двойного деления по обратному ходу.':
      q===10?'Пара U выполняет одиночное деление по обратному ходу.':
      'Первые два показания одинаковы. Шаги с E = 1 отмечены на шкале ромбом.';
  by('strips').innerHTML=rows.map(r=>'<div class="strip"><b>x '+r.x+'</b>'+Array.from({length:n},(_,h)=>'<i class="'+(h===r.mark?'hot ':'')+(h===j?'pointer':'')+'">'+(h===r.mark?'◆':h===j?'│':'·')+'</i>').join('')+'</div>').join('');
  by('words').textContent=rows.map(r=>'x '+r.x+'   '+r.state).join('\n');
}
by('k').onchange=()=>{by('j').value=by('dir').value<0?8:4+2*(+by('k').value);draw()};
by('dir').onchange=()=>{by('j').value=12+2*(+by('k').value)-(+by('j').value);draw()};
by('j').oninput=draw;
by('prev').onclick=()=>{by('j').value=Math.max(0,+by('j').value-1);draw()};
by('next').onclick=()=>{by('j').value=+by('j').value+1;draw()};
by('merge').onclick=()=>{by('j').value=by('dir').value<0?8:4+2*(+by('k').value);draw()};
draw();
