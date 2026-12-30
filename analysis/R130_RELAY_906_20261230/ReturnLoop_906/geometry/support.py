"""Compare symbolic conclusions. The integer representative of a cell may depend on libisl."""
import sys,csv
def load(p):
 with open(p)as f:return [r[:5] for r in csv.reader(f)]
assert __debug__ and load(sys.argv[1])==load(sys.argv[2])
print('PASS')
