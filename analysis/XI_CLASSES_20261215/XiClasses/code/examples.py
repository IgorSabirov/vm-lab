from query import write
from pathlib import Path
import sys
out=Path(sys.argv[1])
for name,g,e in [('n4_opposite','-0+0','-0+0'),('n4_adjacent','--00','--00'),('n4_blank','0000','0000'),('n6_opposite','0--0++','0--0++'),('n12_opposite','0-----0+++++','0-----0+++++'),('n7_same_B','--+---+','--+-0++'),('n8_same_M','-----+0+','--+---++'),('n8_same_field','-----+0+','--+--0++')]:
    with (out/(name+'.csv')).open('w',newline='') as f:write(g,e,f)
