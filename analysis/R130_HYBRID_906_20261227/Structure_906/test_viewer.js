// Exercise the embedded controller without access to a graphical browser.
const fs=require('fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync('Structure_906.html','utf8');
const code=html.split('<script>')[1].split('</script>')[0];
let dom={};
for (const item of html.matchAll(/ id="([^"]+)"/g)) {
  dom[item[1]]={value:1,stepUp(){this.value++},stepDown(){this.value--},setAttribute(k,v){this[k]=v}};
}
vm.runInNewContext(code,{document:{getElementById(id){return dom[id]}}});
const rows=fs.readFileSync('46.csv','utf8').trim().split(/\r?\n/).slice(1).map(r=>r.split(','));
assert.equal(rows.length,38);
for(const [j,r] of rows.entries()){
  dom[j<19?'forward':'backward'].onclick();dom.tick.value=j%19;dom.tick.oninput();
  assert.equal(dom.moment.textContent,r[0]+' → '+r[1]);
  assert.equal(dom.masks.textContent,r[2]+' → '+r[3]+'   ·   N '+r[4]+' → '+r[5]);
  assert.equal((dom.carriers.innerHTML.match(/class="card/g)||[]).length,3);
  assert.equal((dom.carriers.innerHTML.match(/card meet/g)||[]).length,r[9]?2:0);
  assert.equal(dom.prev.disabled,j%19===0);assert.equal(dom.next.disabled,j%19===18);
  if(j===9)assert(dom.summary.textContent.includes('У 1 и 2 распалась активная пара.'));
}
dom.prev.onclick();assert.equal(dom.tick.value,17);dom.next.onclick();assert.equal(dom.tick.value,18);
console.log("38/38 controls and transition displays verified in Node with a simulated DOM.");
