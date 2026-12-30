const pick=document.getElementById("law");
function show(){
 const row=book[pick.value];
 const pair=row[0]+row[1];
 document.getElementById("mainline").textContent="Порты "+pair+"  ·  L = "+pick.value;
 document.getElementById("explain").textContent=row[2] ?
   "Обе отметки читаются. Перенос между слоями на обоих портах не выполняется. На 8,2222 маски "+row[2]+" и "+row[3]+" различны, но имеют одинаковый профиль на всём цикле с возвратом через восемь шагов." :
   "Обе отметки читаются. Каждый порт передаёт x в p′. На 8,2222 полная маска восстанавливается по 11 срезам из прошлого и 13 из будущего.";
}
pick.addEventListener("change",show);
show();
