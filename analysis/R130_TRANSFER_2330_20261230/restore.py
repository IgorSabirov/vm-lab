"""Install only the known generated paths after checking the archive and every member."""
import sys,zipfile
from pathlib import Path
from rebuild import R, check, rows

def restore(archive):
    assert len(rows)==187 and rows[-1]['path']=='archive/Transfer_2330.zip'
    check(archive.read_bytes(),rows[-1])
    added=0
    with zipfile.ZipFile(archive)as z:
        assert sorted(i.filename for i in z.infolist()if not i.is_dir())==sorted(r['path'] for r in rows[:-1])
        for r in rows:
            path=Path(r['path'])
            assert not path.is_absolute() and '..' not in path.parts
            dest=R/path
            assert dest.resolve().is_relative_to(R)
            data=archive.read_bytes() if path.parts[0]=='archive' else z.read(path.as_posix())
            check(data,r)
            if dest.exists():
                check(dest.read_bytes(),r)
            else:
                assert r['stage']=='rebuild'
                dest.parent.mkdir(parents=True,exist_ok=True)
                with dest.open('xb') as f:f.write(data)
                added+=1
    print('Verified 187 objects. Added',added,'files.')
if __name__=='__main__':restore(Path(sys.argv[1]))
