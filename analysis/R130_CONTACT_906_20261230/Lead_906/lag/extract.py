"""Extract the matched comparator from existing Memory_906/sweep files only."""
from pathlib import Path
import sys,csv,hashlib
FIELDS='seed sign pattern start port r_bits control_r_bits word_k length_k both_length other_length'.split()
def extract(source,target):
 target.mkdir(exist_ok=True,parents=True)
 with (target/'sources.csv').open('w')as f:
  m=csv.writer(f,lineterminator='\n')
  m.writerow(['source','sha256','rate','pairs'])
  for branch,rate in [('data',1024),('fine',2048)]:
   with (target/f'sham_{rate}.csv').open('w')as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow(FIELDS)
    for seed in (90600,90601):
     for sign in (1,-1):
      p=Path(branch)/f'cases_{seed}_{sign}.csv'
      name=source/p
      count=0
      with name.open() as src:
       for row in csv.DictReader(src):
        if row['comparator']=='sham':
         assert int(row['seed'])==seed and int(row['sign'])==sign
         w.writerow([row[k] for k in FIELDS])
         count+=1
      assert count==4398
      m.writerow([p.as_posix(),hashlib.sha256(name.read_bytes()).hexdigest(),rate,count])
if __name__=='__main__':extract(Path(sys.argv[1]),Path(sys.argv[2]))
