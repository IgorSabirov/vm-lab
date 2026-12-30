const fs=require("fs"),vm=require("vm"),assert=require("assert");
const html=fs.readFileSync("Join_906.html","utf8");
const ids={law:{addEventListener(e,f){this.cb=f}},mainline:{},explain:{}};
const choices=Array.from(html.matchAll(/<option value="([0-9A-F]{16})"/g),m=>m[1]);
ids.law.value=choices[8];
vm.runInNewContext(html.split("<script>")[1].split("</script>")[0],{document:{getElementById:k=>ids[k]}});
assert.equal(new Set(choices).size,9);
for(const k of choices){
 ids.law.value=k;ids.law.cb();
 assert(ids.mainline.textContent.includes(k));
 assert(ids.explain.textContent.includes(k==="048C15D92EA6FB73"?"11 срезам":"восемь шагов"));
}
console.log("9 controls passed");
