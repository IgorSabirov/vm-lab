"""Sensitivity to full side lengths versus corner lever arms in the suspension."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tempfile, subprocess, csv
from ctypes import CDLL
import engine
from experiment import capture, starts
def main():
    source = (Path(engine.__file__).parent / 'dynamics.cpp').read_text()
    old = 'rho2=.5*.5+.4*.4'
    assert source.count(old)==1
    with tempfile.TemporaryDirectory() as tmp:
        base=Path(tmp); cpp=base/'dynamics.cpp'; so=base/'suspension.so'
        cpp.write_text(source.replace(old, 'rho2=.25*(.5*.5+.4*.4)'))
        subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',str(cpp),'-o',str(so)],check=True)
        other=CDLL(str(so));other.advance.argtypes=engine.lib.advance.argtypes
        engine.lib=other
        jobs=[(r/1000,i,.001,1050) for r in (70,85) for i in range(len(starts))]
        jobs.extend((r/1000,i,.001,1050) for r in (110,125,140,155,170,190) for i in (0,2,12))
        jobs.extend((r/1000,0,.00025,1050) for r in (70,85,110,125,140,155,170,190))
        with ThreadPoolExecutor(4) as pool, Path(__file__).with_name('geometry_test.csv').open('w') as f:
            writer=None
            for row in pool.map(capture,jobs):
                if writer is None: writer=csv.DictWriter(f,fieldnames=row);writer.writeheader()
                writer.writerow(row);f.flush()
if __name__=='__main__':main()
