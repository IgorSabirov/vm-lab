"""Compare an unpacked source tree to the filenames and blob hashes returned by GitHub."""
import sys,os,json,hashlib
from pathlib import Path
folder=Path(sys.argv[1])
n=0
for line in Path(__file__).with_name('linx.files.jsonl').read_text().splitlines():
    filename,mode,sha,size=json.loads(line)
    p=folder/filename
    b=os.readlink(p).encode() if mode=='120000' else p.read_bytes()
    if len(b)!=size or hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()!=sha:
        raise ValueError(filename)
    n+=1
print(f'Verified {n} Git blobs in LINX bfba07c77a5fcba1cc772d42f2d9e9be8a542df8.')
