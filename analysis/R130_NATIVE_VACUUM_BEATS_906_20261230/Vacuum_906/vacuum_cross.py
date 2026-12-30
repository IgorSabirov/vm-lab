#!/usr/bin/env python3
"""Пустое кольцо. Сверка имён, циклической ленты и формулы Q².

У обоих знаков координата i нового списка относится к стыку i и i+1.
Меняется источник битов A и B, на пустом входе все эти биты равны нулю.
Числа в именах служат пассивными метками. В динамику масок они не входят.
"""
import csv
from pathlib import Path


def left(u):
    return u[1] if u[0] == 'v' else ('l', u)


def right(u):
    return u[2] if u[0] == 'v' else ('r', u)


def join(a, b):
    if a[0] == 'l' and b[0] == 'r' and a[1] == b[1]:
        return a[1]
    return ('v', a, b)


def check(n, sign):
    # 1. Адреса изменяются через последовательные операции R,L,J.
    origin = tuple(('atom', i) for i in range(n))
    names = origin
    masks = (0,) * n
    stay, following = (10, 5) if sign > 0 else (5, 10)

    # 2. Номера половинок 2i,2i+1 означают левую, правую часть атома i.
    # Лента не использует операции над деревьями. Даже для n=1 порядок важен.
    tape = tuple(range(2 * n))
    # 3. Прямой прогноз без итераций: Q^(2k) = поворот на k,
    # Q^(2k+1) = тот же поворот стыков (R_i,L_{i+1}).
    seams = tuple(('v', ('r', a), ('l', b))
                  for a, b in zip(origin, origin[1:] + origin[:1]))
    # Независимое чтение двух чисел без таблицы ожидаемых стыков.
    def decode(i, j):
        if i % 2 == 0 and j == i + 1:
            return ('atom', i // 2)
        if i % 2 == 1 and j % 2 == 0:
            return ('v', ('r', ('atom', i // 2)), ('l', ('atom', j // 2)))
        return None
    period_mod = period_list = 0
    tape_errors = algebra_errors = mask_errors = 0
    for t in range(1, 2 * n + 1):
        names = tuple(join(right(a), left(b)) for a, b in zip(names, names[1:] + names[:1]))
        masks = tuple((a & stay) | (b & following) for a, b in zip(masks, masks[1:] + masks[:1]))
        mask_errors += int(any(masks))
        # В координатах списка любой знак выбирает стык "справа".
        tape = tape[1:] + tape[:1]
        pairs = tuple(decode(i, j)
                      for i, j in zip(tape[::2], tape[1::2]))
        tape_errors += int(pairs != names)
        k, odd = divmod(t, 2)
        base = seams if odd else origin
        algebra_errors += int(names != base[k:] + base[:k])

        # Периоды измеряются на списке имён отдельно от прогноза.
        if not period_list and names == origin:
            period_list = t
        if not period_mod and names[0][0] == 'atom':
            offset = names[0][1]
            if names == origin[offset:] + origin[:offset]:
                period_mod = t
    errors = tape_errors + algebra_errors + mask_errors + int(period_list != 2*n) + int(period_mod != 2)
    return (n, sign, 2*n, period_mod, period_list, errors, tape_errors, algebra_errors, mask_errors)


def main():
    rows = [check(n, sign) for n in range(1, 129) for sign in (1, -1)]
    with Path(__file__).with_suffix('.csv').open('w', encoding='utf-8', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(('n', 'sign', 'steps', 'period_mod_rotation', 'period_list',
                      'ошибки', 'tape_errors', 'algebra_errors', 'mask_errors'))
        out.writerows(rows)
    wrong = sum(row[5] for row in rows)
    print('rows', len(rows), 'steps', sum(row[2] for row in rows), 'errors', wrong)
    if wrong:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
