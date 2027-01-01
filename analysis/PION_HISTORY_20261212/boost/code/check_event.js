const fs = require('node:fs'),vm=require('node:vm'),assert=require('node:assert');
const source=fs.readFileSync(process.argv[2]+'/PION4G.html','utf8').split('<script>')[1].split('</script>')[0]
const ui={},document={getElementById(id){if(!ui[id])ui[id]={value:'0'};return ui[id]}};
vm.runInNewContext(source,{document})
for (const event of [0,1]){
  ui.example.value=String(event);ui.example.onchange();
  assert(ui.passn.textContent==='Проходит 3 из 4'&&ui.passp.textContent==='Проходит 4 из 4')
  for(let frame=0;frame<=100;frame++){
    ui.shift.value=String(frame);ui.shift.oninput()
    for(const key of ['rows','graph','corr']) assert(!/undefined|NaN|Infinity/.test(ui[key].innerHTML))
    assert(Math.abs(parseFloat(ui.p.textContent.replace(',','.'))-2*(1-frame/100))<.0001)
  }
  ui.end.onclick();assert(ui.p.textContent==ui.n.textContent&&ui.passp.textContent===ui.passn.textContent)
  ui.start.onclick()
  console.log('Pass',event)
}
