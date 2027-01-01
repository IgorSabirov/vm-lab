"""A rooted a-trajectory computed with occupancy bits and vertex names only."""
from check import F, Site, child, ring

def read_record(initial,current):
    """One saved term. No particle labels, ring size or absolute step enter this test."""
    return child(current,0)==child(child(child(initial,1),1),1)

def follow(w,position=1):
    # One distinguished starting port. Occupancy is 1 or absent on every port.
    x=[Site(v.name,1 if v.bits[0] else None,1 if v.bits[1] else None) for v in ring(w)]
    x=x[position:]+x[:position]
    if not x or x[0].a is None:
        raise ValueError('the root must contain an a-particle')
    record=x[0].name
    while True:
        if x[0].a!=1:
            raise ValueError('lost a-particle path')
        yield x[0].name, x[0].bits[1], read_record(record,x[0].name)
        # I leaves the selected a on the first output site. Q takes it onto
        # the edge ending at that site. Re-root the new list on this edge.
        y=F(x)
        x=y[-1:]+y[:-1]
