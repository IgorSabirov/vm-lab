"""Сверка точной карты возврата одной A и одной B с исходным движком.
python3 -B single.py path/to/Hybrid_906.py > single.csv
"""
import csv
import importlib.util
import sys

spec = importlib.util.spec_from_file_location("ring906", sys.argv[1])
r = importlib.util.module_from_spec(spec)
spec.loader.exec_module(r)


def I(z):
    return r.interact(z, r.EPS)


def before(z, sign):
    return z if sign == 1 else I(z)


def start(m, n):
    return r.named((m,) + (0,) * (n-1))


def reading(y):
    a, = [j for j, (_, s) in enumerate(y) if s & 5]
    b, = [j for j, (_, s) in enumerate(y) if s & 10]
    return (len(y), (a-b) % len(y), y[a][1] & 5, y[b][1] & 10)


def jump(sign, m, n):
    """Длительность, следующая маска, новая длина на сечении до I."""
    if m not in (3, 12, 15):
        # Неравные цвета. Вперёд контакт завершает перелёт, назад начинает.
        def leg(c):
            if sign < 0:
                c = (c-2) % 3 + 1
            if n % 2 == 0:
                c = {1: 2, 2: 1, 3: 3}[c]
            return c % 3 + 1 if sign > 0 else c
        def code(c):
            return (c & 1) + 4 * (c >> 1)
        a = leg((m & 1) + ((m & 4) >> 1))
        b = leg(((m & 2) >> 1) + ((m & 8) >> 2))
        return n, code(a)+2*code(b), n
    if sign == 1:
        if m == 3:
            return (n, 12, n+1) if n % 2 else (2*n-1, 12, n-1)
        if m == 12:
            return 1, 15, n+1
        return n, 3, n
    if m == 3:
        return 1, 12, n+1
    if m == 12:
        return (n, 3, n+1) if n % 2 else (2*n-1, 15, n)
    if n == 1:
        return 1, 12, 1
    return (2*n-3, 15, n-2) if n % 2 else (n, 3, n-1)


def independent(state, sign):
    n, d, a, b = state
    if d == 0 and (a, b) in ((1, 2), (4, 8)):
        d = n if a == 1 else 1
        n += 1
    elif (d, a, b) in ((n-1, 1, 2), (1, 4, 8)) and n > 1:
        n -= 1
        d = 0
    solo = {1: 4, 4: 1, 5: 5}
    if sign == 1:
        d = (d-1) % n
        f = {1: 4, 4: 5, 5: 1} if d == 0 else solo
    else:
        f = {1: 5, 4: 1, 5: 4} if d == 0 else solo
        d = (d+1) % n
    return n, d, f[a], 2*f[b//2]


def test(sign, m, n, count):
    y = start(m, n)
    z = before(y, sign)
    pred = reading(y)
    update = r.step if sign == 1 else r.undo
    times = [0]
    for j in range(count):
        dt, m, n = jump(sign, m, n)
        for t in range(1, dt+1):
            z = update(z)
            y = before(z, sign)
            pred = independent(pred, sign)
            assert reading(y) == pred
            assert (pred[1] == 0) == (t == dt)
        assert pred == (n, 0, m & 5, m & 10)
        times.append(times[-1]+dt)
    return times


if __name__ == "__main__":
    assert __debug__
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("sign,initial_mask,length,dt,next_mask,next_length,checked_steps".split(","))
    for sign in (1, -1):
        for m in (3, 12, 15, 6, 7, 9, 11, 13, 14):
            for n in range(1, 65):
                dt, v, k = jump(sign, m, n)
                times = test(sign, m, n, 1)
                out.writerow([sign, format(m, "X"), n, dt, format(v, "X"), k, times[-1]])
        for n in range(1, 17):
            times = test(sign, 3, n, 18)
            expanding = n % 2 == (sign == 1)
            for j in range(7):
                delta = times[j+12]-2*times[j+6]+times[j]
                assert delta == ((16 if sign == 1 else 18) if expanding else 0)
