"""Run as python3 -B check.py > new.csv, then cmp new.csv horizons.csv."""
import csv
import sys
import Hybrid_906 as model


def test(n, start, target):
    z = model.named(tuple(int(c, 16) for c in start))
    assert len(z) == n
    for step in range(1, target + 1):
        q = model.forward(z, model.EPS)
        full = model.layer(q, True)
        free = model.layer(q, False)
        if full != free:
            assert step == target, (n, start, step, target)
            return step
        z = free
    raise AssertionError((n, start, target))


def rows():
    for n in range(1, 65):
        k = n // 2
        ex = ('48' if n % 2 == 0 else '12') + '0' * (n - 2)
        target = k * (k + 1) - (n % 2 == 0)
        if n == 1:
            ex, target = '3', 2
        tr = test(n, ex, target)
        th = test(n, '3' + '0' * (n - 1), 2 * n if n % 2 == 0 else n + 1)
        upper = 1 + (n + 2)**2 // 4
        assert max(tr, th) <= upper
        yield n, ex, tr, th, upper


if __name__ == '__main__':
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['n', 'example', 'branch_example', 'branch_3_then_zeros', 'upper_all'])
    out.writerows(rows())
