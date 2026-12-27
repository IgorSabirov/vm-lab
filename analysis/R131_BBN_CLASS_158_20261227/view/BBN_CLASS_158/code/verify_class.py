"""Check each tar member (incl. source and external tables) against Git trees."""
from pathlib import Path
import hashlib,json,tarfile,sys
commit='e85808324f51fc694d12e3ed7439552a3c3f9540'
src,tree=map(Path,sys.argv[1:])
doc=json.loads(tree.read_text())
assert not doc['truncated']
blobs={item['path']:item['sha'] for item in doc['tree'] if item['type']=='blob'}
seen=set()
with tarfile.open(src,'r:gz') as a:
    assert a.pax_headers.get('comment')==commit
    for item in a:
        if item.isdir():continue
        name=item.name.split('/',1)[1]
        data=a.extractfile(item).read() if item.isfile() else item.linkname.encode()
        git=hashlib.sha1(b'blob %d\0'%len(data)+data).hexdigest()
        assert blobs[name]==git,name
        seen.add(name)
print('CLASS: verified',len(seen),'blobs of',len(blobs),'missing',list(set(blobs)-seen)[:30])
assert not (set(blobs)-seen)
