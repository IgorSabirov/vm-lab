#!/usr/bin/env python3
"""Hybrid_906. Пробная обратимая динамика переносимых пар на кольце R130.

Запуск: python3 Hybrid_906.py (стандартная библиотека, Python 3.9+).
С --quick пропускается только исчерпывающая проверка 69 904 входных слов.
Результаты печатаются в stdout. Длина кольца в ходе расчёта не ограничена.

Новая гипотеза: после штатного QI каждая пара (p,x) на портах A и B
становится (x,p XOR f(x,e)), где e означает занятость противоположного
порта. Сохранение пустоты даёт f(0,e)=0. Для изолированной пары задана
перестановка слоёв, поэтому f(1,0)=0. Нетривиальность оставляет f(1,1)=1.
Используется форма шага второго порядка Власова. Его пространственное
правило на квадратной решётке здесь заменено условием встречи.
Нумерация: s=p_A+2*p_B+4*x_A+8*x_B, цвет c=p+2*x на каждом порту.
Оба порта сохраняют признак занятости при L, поэтому e доступно при
обращении. Обратная пара (x' XOR e*p',p'). G^{-1}=I Q^{-1} L^{-1}.
Хранятся числа непустых групп A и B. Числа отдельных битов и количества
портов цвета 3 (C5, C10 исходной R130) могут меняться.

Аналитическая проверка для двух групп. Запись X_n = 3 и n-1 нулей, обе
группы имеют цвет 1. Циклические слова сравниваются с точностью до
поворота. В свободном полёте расстояние d от B до A по порядку кольца
убывает на 1 по модулю текущей длины при Q. На этих орбитах при разделении
цвета групп одинаковы и чередуются 1,2 либо остаются 3. Единственные слияния
идут по 12 (цвет 1, d=N-1) и 84 (цвет 2, d=1). Разделения: 3 -> 12,
C -> 84. При встрече после переноса каждый цвет идёт по циклу (123).
Символы слов шестнадцатеричные, сам символ 3 означает два порта цвета 1.

1. Из X_n первое I даёт 12 и N=n+1. Если n>1, через n-1 шагов d=1.
Для нечётного n>1 цвет 1, слияния нет. На шаге n обе группы в C. На шаге n+1 разделение
C, немедленная встреча и образование F при N=n+2. Цвет 3 исключает
перестройки до новой встречи через n+2 шагов. Итого X_n -> X_(n+2) за
2n+3 шага. Для n=1 сразу на первом шаге получается C при N=2.
От X_1 имеем X_(2k+1) в t=k(2k+3). Между этими моментами N вырастает на
две единицы, поэтому N(t) ~ sqrt(2t). В контроле f=0 из C при разделении
и немедленной встрече сразу получается 3. Закон времени перехода n+1,
поэтому X_(2k+1) наблюдается в t=k(k+1), N(t) ~ 2 sqrt(t).

2. Для чётного n в момент n-1 цвет 2 и пара 84. При следующем шаге
слияние, перенос и смена цвета дают соседство 12 при N=n. Второе
слияние даёт длину n-1. После n-1 переносов, включая перенос на шаге
второго слияния, группы встречаются в C в момент t=2n-1. Пока они были разделены, при
d=N-1 цвет был 2, при d=1 цвет 1, поэтому других слияний не было.
Для n=2 встреча на единственной вершине происходит сразу. В t=2n
получается F при N=n. Через n шагов на следующей встрече восстанавливается
слово X_n. Раньше оно не встречалось. Именованный период 6n проверяется
отдельно конечным перебором, общее утверждение о нём здесь не требуется.

3. Назад от X_1 сначала F, затем 84 на двух вершинах. Без связи f=0
уже первый обратный шаг даёт 84. Из 84 на чётной длине m расстояние
d=1, цвет 2. При каждом обратном шаге сначала меняются слои, затем
d возрастает на 1. До совпадения нет слияния (при d=m-1 цвет 2, если
m>2). Через m-1 шагов на совпадении получается 3, разделяемая обратным
I на 12 при N=m+1. Ещё один обратный шаг даёт C и разделение на 84
при N=m+2. Следовательно, 84 на длине 2j наблюдается в обратном времени
2+j(j-1), в контроле 1+j(j-1). В обоих случаях N(-t) ~ 2 sqrt(t).
В контроле длины от X_1 даже совпадают по тактам в обе стороны.
Это свойство данной орбиты с указанным порядком операций.

Именованный движок от def left до def backward воспроизведён из
https://github.com/IgorSabirov/vm-lab/blob/97ec605732bd26286fa81606873c7106b379de88/analysis/R130_SU3_906_20261227/SU3_906/ring/r130_reference.py
SHA-256 исходного файла 72f206c76097ba07018f632eb5b0e2c210588bf329e4eaf5ebb3c4b1fad23ef9.
"""
import argparse
from itertools import product


def left(u):
    return u[1] if u[0] == 'v' else ('l', u)


def right(u):
    return u[2] if u[0] == 'v' else ('r', u)


def join(x, y):
    if x[0] == 'l' and y[0] == 'r' and x[1] == y[1]:
        return x[1]
    return ('v', x, y)


def mirror_name(u):
    if u[0] == 'atom':
        return u
    if u[0] == 'l':
        return right(mirror_name(u[1]))
    if u[0] == 'r':
        return left(mirror_name(u[1]))
    return join(mirror_name(u[2]), mirror_name(u[1]))


def named(w):
    return tuple((('atom', i), s) for i, s in enumerate(w))


def canonical(x):
    return (frozenset(x), frozenset((x[i][0], x[(i+1) % len(x)][0])
                                   for i in range(len(x))))


def equal(x, y):
    return canonical(x) == canonical(y)


def word(x):
    return tuple(s for u, s in x)


def cyclic(w):
    return min(w[i:]+w[:i] for i in range(len(w)))


def transport(x, channels=1, inverse=False):
    a_mask = sum(1 << (2*c) for c in range(channels))
    b_mask = 2*a_mask
    return tuple((join(right(u), left(x[(i+1) % len(x)][0])),
                  ((s & a_mask) | (x[(i+1) % len(x)][1] & b_mask))
                  if inverse else
                  ((s & b_mask) | (x[(i+1) % len(x)][1] & a_mask)))
                 for i, (u, s) in enumerate(x))


def interact(x, eps=(1,)):
    split = {3 << (2*c): ((1 << (2*c), 2 << (2*c)) if e == 1
                         else (2 << (2*c), 1 << (2*c)))
             for c, e in enumerate(eps)}
    merge = {v: k for k, v in split.items()}
    n = len(x)
    starts = {i for i in range(n) if n > 1 and
              (x[i][1], x[(i+1) % n][1]) in merge}
    ends = {(i+1) % n for i in starts}
    start = next(i for i in range(n) if i not in ends)
    out, k = [], 0
    while k < n:
        i = (start+k) % n
        u, s = x[i]
        if i in starts:
            v, t = x[(i+1) % n]
            out.append((join(u, v), merge[s, t]))
            k += 2
        elif s in split:
            a, b = split[s]
            out.extend(((left(u), a), (right(u), b)))
            k += 1
        else:
            out.append((u, s))
            k += 1
    return tuple(out)


def forward(x, eps=(1,)):
    return transport(interact(x, eps), len(eps))


def backward(x, eps=(1,)):
    return interact(transport(x, len(eps), True), eps)


EPS = (1, -1)


def select_laws():
    # Таблица индексируется парой (x,e), индекс 2*x+e.
    return [f for f in product((0, 1), repeat=4)
            if f[0] == f[1] == f[2] == 0 and any(f)]


def local(s, coupling=True, inverse=False):
    # Две младшие позиции обрабатывают A и B одновременно.
    # Когда один порт пуст, его цвет при любом управляющем бите остаётся 0.
    e = int(coupling and bool(s & 5) and bool(s & 10))
    p, x = s & 3, s >> 2
    if inverse:
        return (x ^ (e * p)) | (p << 2)
    return x | ((p ^ (e * x)) << 2)


def layer(z, coupling=True, inverse=False):
    return tuple((u, local(s, coupling, inverse)) for u, s in z)


def step(z, coupling=True):
    return layer(forward(z, EPS), coupling)


def undo(z, coupling=True):
    return backward(layer(z, coupling, True), EPS)


def hx(z):
    return ''.join('%X' % s for s in word(z))


def X(n):
    return named((3,) + (0,) * (n-1))


def groups(z):
    return tuple(sum(bool(s & mask) for _, s in z) for mask in (5, 10))


def check_local():
    assert select_laws() == [(0, 0, 0, 1)]
    for coupled in (False, True):
        for s in range(16):
            q = local(s, coupled)
            assert local(q, coupled, True) == s
            assert local(local(s, coupled, True), coupled) == s
            for j in (0, 1):
                p, x = (s >> j) & 1, (s >> (2+j)) & 1
                e = int(coupled and bool(s & (5 << (1-j))))
                assert ((q >> j) & 1, (q >> (2+j)) & 1) == (x, p ^ (e*x))
                assert bool(s & (5 << j)) == bool(q & (5 << j))


def example():
    z = X(2)
    seq = []
    for t in range(7):
        seq.append(hx(z))
        if t == 3:
            q = forward(z, EPS)
            y, off = layer(q), layer(q, False)
            assert hx(q) == 'C0'
            assert [hx(y), hx(step(y)), hx(off), hx(step(off))] == ['F0', 'A5', '30', '084']
        z = step(z)
    assert seq == ['30', '084', '12', 'C', 'F0', 'A5', '30']
    print('Слова:', ' -> '.join(seq))
    print('От C через QI получается C0. Далее с XOR: F0 -> A5, без одного XOR: 30 -> 084.')


def check_even(limit=32):
    for n in range(2, limit+1, 2):
        z0 = X(n)
        for op in (step, undo):
            z = z0
            for t in range(1, 6*n+1):
                z = op(z)
                if len(z) == n and 3 in word(z):
                    mask_return = cyclic(word(z)) == cyclic(word(z0))
                else:
                    mask_return = False
                assert mask_return == (t % (3*n) == 0), (n, t, op)
                if mask_return:
                    assert equal(z, z0) == (t == 6*n)
                assert n-1 <= len(z) <= n+1
    print('Чётные n от 2 до', limit, 'в обоих направлениях: периоды слов 3n, имён с масками 6n.')


def check_odd(kmax=16):
    for coupled in (False, True):
        plus = minus = X(1)
        tf = {k*(2*k+3) if coupled else k*(k+1): 2*k+1 for k in range(kmax+1)}
        tb = {1+int(coupled)+j*(j-1): 2*j for j in range(1, kmax+2)}
        fwd_n = rev_n = 1
        for t in range(max(max(tf),max(tb))+1):
            if t in tf:
                n = tf[t]
                assert word(plus).count(3) == 1 and word(plus).count(0) == n-1 and len(plus) == n
            if t in tb:
                n = tb[t]
                assert cyclic(word(minus)) == cyclic((0,)*(n-2)+(8,4))
            assert fwd_n <= len(plus) <= fwd_n+1
            assert rev_n <= len(minus) <= rev_n+1
            fwd_n, rev_n = len(plus), len(minus)
            if not coupled:
                assert fwd_n == rev_n
            assert equal(undo(step(plus, coupled), coupled), plus)
            assert equal(step(undo(minus, coupled), coupled), minus)
            plus, minus = step(plus,coupled), undo(minus,coupled)
        print('Связь', int(coupled), 'проверены оба хода от X_1 до |t| =', t)


def exhaustive():
    total, shorter, longer = 0, 0, 0
    for n in range(1, 5):
        for w in product(range(16), repeat=n):
            x = named(w)
            q = forward(x, EPS)
            y = layer(q)
            assert equal(undo(y), x)
            assert equal(step(undo(x)), x)
            assert groups(y) == groups(x)
            # Контроль: отключаем XOR на всём кольце только на первом шаге.
            # Следующая длина уже определяется подшагом I.
            ctrl = layer(q, False)
            diff = len(interact(y,EPS)) - len(interact(ctrl,EPS))
            shorter += diff < 0
            longer += diff > 0
            total += 1
    assert total == 69904
    print('Все размеченные слова длины 1..4:', total, 'прошли обе проверки обратимости.')
    assert shorter + longer == 31875
    print('Изменение длины через два шага при отключении XOR на первом:', shorter+longer, 'из', total)
    print('Со связью короче:', shorter, 'длиннее:', longer, 'та же длина:', total-shorter-longer)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Проверки требуют запуска без -O.')
    parser = argparse.ArgumentParser(description='Проверка гибридного правила на кольцах R130')
    parser.add_argument('--quick', action='store_true', help='пропустить только полный перебор коротких слов')
    args = parser.parse_args()
    check_local()
    example()
    check_even()
    check_odd()
    if not args.quick:
        exhaustive()
