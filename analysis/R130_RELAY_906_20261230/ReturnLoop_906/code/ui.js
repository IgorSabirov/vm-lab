const el=id=>document.getElementById(id);
const log2=n=>n?Math.log2(n):0;
function info(a,b,c){
 const n=a+b+c,h=(...z)=>z.reduce((sum,i)=>sum-(i/n)*log2(i/n),0);
 return [h(a,b+c),h(a,b,c)].map(x=>x.toFixed(3).replace('.',',')).join(' / ');
}
function plot(w,t) {
 const p=records[w][1],m=records[w][-1];
 const high=Math.max(...[...p,...m].map(r=>+r[0]));
 const X=i=>36+i*523/91,Y=v=>165-v*139/high;
 const path=(arr,clr,dash)=>'<polyline fill="none" stroke="'+clr+'" stroke-width="2.6" stroke-dasharray="'+dash+'" points="'+arr.map((r,i)=>X(i)+','+Y(+r[0])).join(' ')+'"/>';
 const labels=[0,Math.round(high/2),high].map(h=>'<path d="M36 '+Y(h)+' H559" stroke="#d8e0ef"/><text x="29" y="'+(Y(h)+5)+'" text-anchor="end">'+h+'</text>').join('');
 const axis=[0,25,50,75,91].map(i=>'<text x="'+X(i)+'" y="189" text-anchor="middle">'+i+'</text>').join('');
 const dot=(v,clr)=>'<circle cx="'+X(t)+'" cy="'+Y(v)+'" r="5" fill="'+clr+'" stroke="#fff" stroke-width="1.4"/>';
 el('plot').innerHTML='<svg viewBox="0 0 584 200" role="img" aria-label="Длина от нулевого до 91-го такта, две ветви"><g fill="#243955" font-family="system-ui" font-size="15">'+labels+axis+'</g>'+path(p,'#194c98','none')+path(m,'#b75208','7 4')+'<path d="M'+X(t)+' 14V166" stroke="#31445a" stroke-width="1.4"/>'+dot(p[t][0],'#194c98')+dot(m[t][0],'#b75208')+'</svg>';
}
function walk(){
 const w=el('seed').value,s=el('sign').value,t=Number(el('tick').value);
 const r=records[w][s][t];
 plot(w,t);
 el('stats').innerHTML=['Шаг '+t,'Длина '+r[0],'Вес '+r[1],'Изменение '+(r[10]>0?'+':'')+r[10]].map(v=>'<span>'+v+'</span>').join('');
 const a=info(...r.slice(2,5)),b=info(...r.slice(5,8));
 el('read').innerHTML='<p>Полный срез <code>'+r[8]+'</code></p><p>Перед I <code>'+r[9]+'</code></p><p>Прохождения <code>'+(r[11]||'нет')+'</code></p><p>R и J, бит &nbsp; <b>A</b> '+a+' &nbsp; <b>B</b> '+b+'</p>';
 el('back').disabled=t===0;el('next').disabled=t===91;
}
function shift(j){el('tick').value=Math.max(0,Math.min(91,Number(el('tick').value)+j));walk()}
el('back').addEventListener('click',()=>shift(-1));el('next').addEventListener('click',()=>shift(1));
el('tick').addEventListener('input',walk);
for(const v of ['seed','sign'])el(v).addEventListener('change',walk);
function compare(){
 const w=el('arrangement').value;
 let f=s=>{const [kind,k,v,t]=cases[w][s];return kind==='cycle'?'период по меткам '+k:'κ = '+v+(t==='1'?' · постоянные показания на хвосте':' · показания меняются')};
 el('compare').textContent='Вперёд — '+f(1)+'. Назад — '+f(-1)+'.';
}
el('arrangement').addEventListener('change',compare);walk();compare();
