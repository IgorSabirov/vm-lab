const el=id=>document.getElementById(id);
function show(){
 const c=el("case").value,s=el("sign").value,ij=el("pair").value;
 const [x,y,a,b]=examples[c],[p,q]=examples[c][s==='1'?4:5];
 const off=ij==='off',j=off?-1:results[c+s+ij];
 let html='<p><b>'+x+' &nbsp; / &nbsp; '+y+'</b></p><p>Занятость <code>'+a+'</code> и <code>'+b+'</code>. Общие строки D и Y₂ совпадают на всём луче.</p>';
 html+='<p class="outcome">'+(off?'Третье показание отключено. Остаются два варианта.':j===-1?'Эта пара никогда не различит два варианта.':'Первое различие на шаге '+j+'. Из двух вариантов остаётся один.')+'</p>';
 const col=Array.from({length:10},(_,i)=>i);
 function row(label,values,highlight){
  return '<tr><td>'+label+'</td>'+values.map((v,i)=>'<td'+(highlight&&i===j?' class="active"':'')+'>'+v+'</td>').join('')+'</tr>';
 }
 html+='<div class="scroll"><table class="signal"><thead><tr><th>Шаг</th>'+col.map(t=>'<th>'+t+'</th>').join('')+'</tr></thead><tbody>';
 html+=row('D',col.map(i=>p[i][0]),false)+row('Y₂',col.map(i=>p[i][1]),false);
 if(!off){
  const bit=4*Number(ij[0])+Number(ij[1]);
  html+=row('E · '+x,col.map(i=>p[i][2]>>bit&1),true)+row('E · '+y,col.map(i=>q[i][2]>>bit&1),true);
 }
 el("answer").innerHTML=html+'</tbody></table></div>';
 return j;
}
for(const id of ["case","sign","pair"])el(id).addEventListener('change',show);
show();
