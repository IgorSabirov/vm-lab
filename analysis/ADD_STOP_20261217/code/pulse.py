"""A one-tick global control. Build a small driver that calls the original named Ring methods."""
from pathlib import Path
import sys
d=Path(sys.argv[1])
src=Path('inputs/full.cpp').read_text()
assert src.count('int main(')==1
(d/'pulse.cpp').write_text(src[:src.index('int main(')]+r'''
#include "control.inc"
''')
