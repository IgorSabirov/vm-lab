const el=k=>document.getElementById(k);
const light=s=>s.slice(0,-1)+'<mark>'+s.slice(-1)+'</mark>';
function clocks(){
 const k=['size','family','model'].map(x=>el(x).value).join(':');
 const m=pairs[k], keys=['00','01','10','11'];
 el('pr').innerHTML=keys.map(u=>{const [w,p,b]=m[u];return '<tr><td>'+u+'</td><td>'+w+'</td><td>'+light(p)+'</td><td>'+light(b)+'</td></tr>'}).join('');
 const [p,b]=[1,2].map(i=>keys.map(u=>m[u][i].slice(-1)).join(''));
 const name=q=>({'0110':'u ⊕ v','1001':'1 ⊕ u ⊕ v','1111':'1','0000':'0','0011':'u','1100':'1 ⊕ u'}[q]||q);
 el('px').textContent='Z⁺ = '+name(p)+'   ·   Z⁻ = '+name(b)+'   ·   Z⁺ ⊕ Z⁻ = '+name([...p].map((x,i)=>Number(x)^Number(b[i])).join(''));
}
function show(){
 const k=el('weights').value;
 const [l,p,f,l2,p2,f2,t,x,y,a,b,c,d,w,h]=laws[k];
 el('lv').textContent=k+' · '+(l2?'не менее двух законов':'единственный закон')+' · '+Number(w).toLocaleString('ru-RU')+' слов, '+Number(h).toLocaleString('ru-RU')+' классов.';
 const row=(m,p,f)=>'<tr><td><code>'+m+'</code>'+(m==='048C15D92EA6FB73'?' · G':'')+'</td><td>'+p+'</td><td>'+f+'</td></tr>';
 el('answers').innerHTML=row(l,p,f)+(l2?row(l2,p2,f2):'');
 el('g').textContent= x?'Для G есть циклическое препятствие по O. Маски '+x+' и '+y+' возвращаются за '+t+' шагов.':'Для G по O хватает '+a+' / '+b+' срезов из прошлого / будущего.';
 el('gz').textContent=Number(c)*Number(d)?'При добавлении цветов на прохождениях к O для G хватает '+c+' / '+d+' срезов.':'В окне 32 срезов профиль с цветами на прохождениях у G не снимает все неоднозначности в обоих направлениях.';
}
for(const k of ['family','size','model'])el(k).addEventListener('change',clocks);
el('weights').addEventListener('change',show);
clocks();show();
function counts(){
 const a=readings[el('slice').value+':'+el('obs').value];
 let total=0,yes=0;
 el('outcomes').innerHTML=a.map(([v,x,y])=>{
   total+=x+y;
   if(!x||!y)yes+=x+y;
   return '<tr><td>'+v+'</td><td>'+(x&&!y?'<strong>'+x+'</strong>':x)+'</td><td>'+(y&&!x?'<strong>'+y+'</strong>':y)+'</td></tr>';
 }).join('');
 el('amount').textContent='Взаимная информация '+(yes/total).toLocaleString('ru-RU')+' бит. Однозначных исходов '+yes+' из '+total+'.';
}
for (const k of ['slice','obs'])el(k).addEventListener('change',counts);
counts();
