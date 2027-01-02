"""Instrument controls with known input phases. No mechanical series or R130 outcomes."""
from math import sin, tau
from encode import near_boundary, observations, sector_bits, symbol

assert [sector_bits(q/4) for q in range(4)] == [0,1,3,2]
all_codes = {symbol(b/4,c/4) for b in range(4) for c in range(4)}
assert all_codes == set(range(16))
assert symbol(0,0) == 0 and symbol(1/3,-1/3) == 9 and symbol(-1/3,1/3) == 6
for deg in (40,45,50,130,140,220,230,310,320):
    assert near_boundary(deg/360), deg
for b in range(4):
    for c in range(4):
        w = symbol(b/4,c/4)
        assert (w & 1) | ((w & 4) >> 1) == sector_bits(b/4)
        assert ((w & 2) >> 1) | ((w & 8) >> 2) == sector_bits(c/4)

def trace(b, c, gap=False):
    rows = []
    for k in range(641):
        t = (k + 0.37)/80
        vals = [sin(tau*(t+phase)) for phase in (0,b,c)]
        rows.append(dict(time_s=t, theta_A_rad=vals[0],theta_B_rad=vals[1],theta_C_rad=vals[2]))
        if gap and 2.75 < t < 3.25:
            rows[-1]["theta_B_rad"] = ""
    return list(observations(rows,1,1/80))
for b in range(4):
    for c in range(4):
        records = [row for row in trace(b/4,c/4) if row[-1]=="ok"]
        assert len(records)>=5 and {row[-2] for row in records}=={format(symbol(b/4,c/4),'X')}
assert not any(row[-1]=="ok" for row in trace(1/8,0))
assert set(round(row[0]) for row in trace(0,0,True) if row[-1]=="ok").isdisjoint({3})
print("All 16 masks and synthetic track labels, boundary and gap controls passed.")
