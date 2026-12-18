"""Check the raw archive in a stream without extracting it."""
import sys,hashlib,tarfile,subprocess,csv
from pathlib import Path
table=Path(sys.argv[2]) if len(sys.argv)>2 else Path('data/raw_hashes.csv')
items={'ADD_FG_raw/'+r['block']+'/'+r['filename']:(int(r['size']),r['sha256']) for r in csv.DictReader(table.open())}
count=len(items)
with subprocess.Popen(['zstd','-dc',sys.argv[1]],stdout=subprocess.PIPE) as pipe:
    with tarfile.open(fileobj=pipe.stdout,mode='r|') as arc:
        for m in arc:
            assert m.isfile() and m.name in items,m.name
            h=hashlib.sha256()
            with arc.extractfile(m) as f:
                for buf in iter(lambda:f.read(1048576),b''):h.update(buf)
            assert items.pop(m.name)==(m.size,h.hexdigest()),m.name
    assert not any(pipe.stdout.read())
    assert pipe.wait()==0 and not items
print('Verified files',count)
