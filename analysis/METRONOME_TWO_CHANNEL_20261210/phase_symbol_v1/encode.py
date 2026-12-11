"""Frozen offline observation map v1. Input angles are calibrated on the moving board."""
import argparse
import bisect
import csv
import math
import sys

GUARD_DEG = 5.0

def sector_bits(turns):
    quarter = math.floor(4.0 * (turns % 1.0) + 0.5) % 4
    return quarter ^ (quarter >> 1)

def symbol(turns_b, turns_c):
    b, c = sector_bits(turns_b), sector_bits(turns_c)
    return (b & 1) | ((c & 1) << 1) | ((b & 2) << 1) | ((c & 2) << 2)

def near_boundary(turns):
    angle = (turns * 360) % 90
    return abs(angle - 45) <= GUARD_DEG

def aligned(segment, period):
    """Emit a row at each observed upward A crossing in a single unbroken segment."""
    crossings = [[], [], []]
    for (t0, *angles0), (t1, *angles1) in zip(segment, segment[1:]):
        for j, (left, right) in enumerate(zip(angles0, angles1)):
            if left < 0 <= right:
                crossings[j].append(t0 + (t1-t0)*(-left)/(right-left))
    for k, tick in enumerate(crossings[0]):
        phases = []
        reason = []
        a_ticks = crossings[0]
        if k == 0 or k == len(a_ticks)-1:
            reason.append("A_unbracketed")
        elif any(not 0.75*period <= span <= 1.25*period
                 for span in (tick-a_ticks[k-1], a_ticks[k+1]-tick)):
            reason.append("A_period")
        for label, events in zip(("B","C"), crossings[1:]):
            j = bisect.bisect_right(events, tick)
            if j == 0 or j == len(events):
                reason.append(label + "_unbracketed")
                phases.append(None)
                continue
            span = events[j] - events[j-1]
            value = (tick-events[j-1])/span
            phases.append(value)
            if not 0.75*period <= span <= 1.25*period:
                reason.append(label + "_period")
            if near_boundary(value):
                reason.append(label + "_boundary")
        code = "" if reason else format(symbol(*phases), "X")
        yield [tick, *[None if u is None else 360*u for u in phases], code, "|".join(reason) or "ok"]

def observations(rows, period, frame_dt):
    if not all(math.isfinite(x) and x > 0 for x in (period, frame_dt)):
        raise ValueError("Positive finite calibration period and frame spacing required")
    segment = []
    last = None
    for row in rows:
        t = float(row["time_s"])
        if not math.isfinite(t) or (last is not None and t <= last):
            raise ValueError("Frame times must increase strictly")
        gap = last is not None and t-last > 1.5*frame_dt
        last = t
        angles = [row["theta_"+j+"_rad"] for j in "ABC"]
        values = [float(x) if x not in (None, "") else math.nan for x in angles]
        valid = all(math.isfinite(x) for x in values)
        if gap or not valid:
            yield from aligned(segment, period)
            segment = []
        if valid:
            segment.append((t,*values))
    yield from aligned(segment, period)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("track_csv")
    parser.add_argument("--period", type=float, required=True, help="Calibration period in seconds")
    parser.add_argument("--frame-dt", type=float, required=True, help="Nominal frame spacing in seconds")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout)
    writer.writerow(["t_A_s","phase_B_deg","phase_C_deg","symbol_hex","status"])
    with open(args.track_csv, newline="") as stream:
        writer.writerows(observations(csv.DictReader(stream), args.period, args.frame_dt))
