const e = id=>document.getElementById(id);
const ops = {'3':'3→1|2','C':'C→8|4','12':'1|2→3','84':'8|4→C'};
function rowsOf(w,s,b) {
 const data=panels[w+'/'+s], N=w.length===7 ? 4 : 3;
 const pair=(a,d)=>''+a+(d+b)%N;
 return data.map(([state,y,dl,events,acts],j)=>{
   let D=dl*(s==='+'?1:-1),Y=+events.some(([a,d,x,v])=>a===2&&x>=2&&v%2);
   let hit=events.find(([a,d])=>pair(a,d)==='02');
   let a=events.find(v=>v[0]===0);
   let activity=acts.map(([i,k,m])=>pair(i,k)+' '+ops[m]).join(' · ');
   return {D,Y,j,E:+!!hit,c:a?a[2]:0,partner:a?pair(0,a[1]):'',activity,state,y};
 });
}
function change(reset){
 const w=e('word').value,s=e('direction').value;
 const mode=w.length===7;
 e('bias').disabled=mode;
 if(mode)e('bias').value='0';
 const b=+e('bias').value,data=rowsOf(w,s,b);
 if(reset)e('when').value=w==='130320'&&s==='-'?43:mode?1:3;
 const t=+e('when').value, f=data[t],start=Math.min(87,Math.max(0,t-4));
 e('tick').textContent=t;
 e('reference').textContent='Перед I на шаге '+t+'   '+f.y;
 const body=data.slice(start,start+9).map(r=>{
  let cells=[r.j,r.D,r.Y,r.E,r.partner||'·',r.c||'·',r.activity||'—'];
  return '<tr class="'+(r.j===t?'now':'')+'">'+cells.map((v,i)=>'<td'+((i===3&&r.E)?' class="pulse"':'')+'>'+v+'</td>').join('')+'</tr>';
 }).join('');
 e('window').innerHTML=body;
 let status=f.E?'Импульс E₀₂. Цвет A₀ равен '+f.c+'. '+(f.D===+(f.c===1)&&f.Y===+(f.c===3)?'Показания D и Y₂ совпадают с кодом цвета.':'Показания D и Y₂ расходятся с кодом цвета.'):'На этом шаге E₀₂ молчит.';
 e('status').textContent=status;
}
e('word').onchange=e('direction').onchange=()=>change(true);
e('bias').onchange=e('when').oninput=()=>change(false);
for(const i of [-1,1])e(i===1?'next':'back').onclick=()=>{e('when').value=Math.min(95,Math.max(0,+e('when').value+i));change(false)};
change(true);
