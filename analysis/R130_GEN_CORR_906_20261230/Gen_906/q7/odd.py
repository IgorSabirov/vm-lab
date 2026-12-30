from exact import *
# Search for the first odd coefficient of the expectation of N on the full nullspace.
# For order seven only the pairs (2,5), (3,4) and adjoints can contribute.
M34=Matrix([[gram(a[3],b[4])for b in cols]for a in cols])
# H is self-adjoint, move one factor onto N H^2.
weighted=[apply({k:v*sum(k[2])for k,v in a[2].items() if sum(k[2])})for a in cols]
M25=Matrix([[sum(v*b[4].get(k,0)*math.prod(map(math.factorial,k[2])) for k,v in row.items()) for b in cols]for row in weighted])
R=M25*Q(1,2*120)-M34*Q(1,6*24)
W7=I*(R-R.T)/14**7
assert W7==W7.H
def read(z):return str(simplify((z.H*W7*z)[0]))
result={'order7':dump(W7),'zz':read(zz),'low':read(low),'high':read(high)}
print('order7',result)
json.dump(result,open(out/'odd.json','w'),indent=2)
