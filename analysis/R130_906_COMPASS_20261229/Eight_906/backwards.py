from second import check
from rank import cert
A=cert(check('joint',True,True,15))
assert A['times']==[-1,-2,-4,-5,-12,-13,-14,-15] and A['det']=='-38025/18446744073709551616'
print(A)
