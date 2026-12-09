# Сквозная лаборатория

Статус пакета: **инструмент**. Это не научный результат, не RUN и не приёмка.
Карточка R140 остаётся OPEN. Три intake SOURCE_ONLY / PARTIAL не повышены.
Официальный мост #223 не переисполняется.

## Вопрос и ответ

Вопрос: можно ли держать в одном проверяемом месте замкнутые конечные фрагменты линии R140 ↔ #223 ↔ H6 и не смешать их с BT и K₂.

Ответ: да, как инструмент. Геометрическое I₂ = −1/64 и полевое I₂ = −1/128 — разные слои одного связанного расчёта. Общего отображения V, которое переносило бы подготовку, историю и регистрацию на дерево или на K₂, в пакете нет и число I₂ туда не переносится.

## Что считается здесь

## BT / K_theta: source audit and executable separation

The exact source was fetched by Contents API from PR #238 head commit
`028f6018a2f8dab0518fad3e54133fc14aebc16d`:

- path: `analysis/BT_20261203/БТ.txt`;
- size: **348461 bytes**;
- SHA-256: `1494497dcc93c1dcb051f6bea29f3bbd676326647c6576ced2347a429d19abcd`;
- Git blob SHA-1: `766529dfb5fe31328d92a85709dc1e04d0055dff`;
- U+2028: 609; `str.splitlines()`: 4424; `bytes.splitlines()`: 3815.

Source distinction is material. Section 4, line 1108, gives a reconstructed
conditional transition to successors; line 1122 explicitly calls it a
reconstruction, not a library law. With all four children allowed and
`theta=V=0`, it gives (1/4). Section 21.2, lines 1895–1921, separately
leaves (K_\theta) as a class of boundary Markov operators and lists six
checks. The finite executable `ktheta markov kernel` chooses an explicit
leaf realization (absorbing leaves) and implements the source's successor
formula with cylinder masses. It checks the zero-potential uniform four-child
limit and a nontrivial sigma-even sample at `theta=0.4` (`chi=1` on digits
2,3 and `V=0.2`; `chi=0` on digits 0,1 and `V=0.1`), as well as stochasticity,
sigma-commutation and an invariant leaf measure. It does **not** claim that all
six Section 21.2 boundary-operator conditions have been established.

Hashimoto is a separate object: `ktheta hashimoto nilpotent tree` checks the
non-backtracking operator on directed edges of the finite cone. The prism
factor checks are separate again: `ktheta ihara closure both sides` verifies
Ihara–Bass and the independent primitive-cycle Euler product. They are not
implementations of (K_\theta).

The binary cone and the fixed part of the four-descendant cone are isomorphic
as rooted finite graphs, but they are distinct constructions. The executable
`ktheta two-descendant loss` records the embedding/census, including the root
exception: root directions are 2 fixed + 2 exchanged; non-root internal fixed
vertices have 3 + 2; fixed leaves have 0 + 1.

## D^s, channels and pole: executed versus not closed

The finite unweighted Dirichlet-to-Neumann identity is now checked by direct
Schur complement and Haar modes at (q=4,L=4), with formula and multiplicity
census also checked for (q=2,3,5), (L=1..4). The check is named
`dtn s=1 formula`.

The channel is stored as a matrix of independent columns. The two-column
model (W=[w_{even},\epsilon w_{odd}]) has the exact finite dark-mode law
(Gamma/\epsilon^2=1). A separate one-column negative control
(W=w_{even}+\epsilon w_{odd}) has cross terms and a nonzero background
width; its measured values and the 34/51 rank-nullity split are recorded in
`h_eff single vector negative control`. These are not interchangeable
models.

The finite parity-sector test records 155 odd states inside the finite even
spectral bound. It is a truncation-feasibility result, not proof of a
continuous spectrum or protection against every channel of a full BT
continuation.

The weighted finite network at (s=0.7) is computed and its Haar spectrum is
checked, but the full Sun extension normalization (deformed normal derivative,
\(\kappa\), ghost children and boundary measure) is not yet included. Thus
`dtn s neq 1 sun weights` remains `NOT_CLOSED`.

The Kesten–McKay lead density is numerically normalized for (q=2,4,5); the
root Green function, pole equation and three log-fit windows are executed for
(q=4). The measured pole exponent tends to 2 and the asymptotic coefficient
is 0.8 for (c=1). The archived 1.9944 is retained separately as a root-weight
exponent; its provenance is not reproduced and it is not a width.


`verify.py` и `index.html` независимо проверяют одни и те же закрытые тождества. Первые 35 имён — квитанция коммита bd3de429, без переименования. Следующие строки закрывают то, что страница считала, а пакет не фиксировал:

- опорная пара A = 33322222, B = 22223332, конец №19: μ = 1/128, 1/128; когерентное объединение 0; I₂ = −1/64;
- полная запись пути той же пары: I₂ = 0, сумма диагоналей 1/64;
- C(92,2) = 4186, C(92,3) = 125580; 90 путей с этим числом пар несовместимы;
- I₃ квадратичной меры на учебной тройке амплитуд равен 0;
- срез W₊ с весом 1/√2: W₊W₊† = I₃; вес 1/2 (ошибка локального экспортёра) даёт ½I;
- на этом срезе равные знаки парных входов спускаются, разность секторов нет;
- f(h) = (1+h)/√2 на ℤ₃ даёт P(h=1) = 2/3 при хааровской 1/3;
- цилиндр: ребёнок/родитель = 1/p для p = 2, 3, 5;
- поле H6: s(c, M) = 1/2; при φ = 0 полевое I₂ = −1/128, P₁₉ = 1/64 + I₂ = 1/128; при φ = π/2 интерференция 0. Формальная подстановка геометрии 1/64 + (−1/64) даёт 0 и не является измеренной вероятностью;
- c*: s(M) = −i/2, s(M⁻¹) = i/2; φ = 0 слепой; при φ = π/2 согласованный перенос даёт −1/128, сдвиг только состояния или только динамики даёт +1/128;
- семивершинное дерево: KL обычного шага из корня равен ln 2, чётная масса 0; ленивая релаксация совпадает с p_t = π + 2^(−(t−1))(p₁−π); стационарный ток Jπ = 0. Отдельно: при t = 1…12 обычный поток равен 1/6 на каждом из шести рёбер, состояние период-2; ленивый поток процесса равен 1/4 при t = 0 и 2^(−(t−1))/12 далее, а контраст без множителя 1/2 ровно вдвое больше;
- срез W₊: полный перебор 64 знаков даёт спуск ровно у 8, критерий s0=s3, s2=s4, s1=s5 точен, утечки {0, 1/√2}. При весе 1/2 матрица WW† равна ½I₃ по всем 9 элементам, а W†W — не проектор (диагональ 1/4, парная внедиагональ 1/4). Это диагностика экспортёра, не спуск d матрицы 12×24;
- цилиндр на глубинах слайдера n = 0…15 и p = 2, 3, 5: отношение 1/p. Строка `prism depth` — это та же степень при n = 15, не спектр призмы Cₙ×K₂ и не строка из пакета #223;
- S = [[1, −1], [0, −1]], S² = I, det = −1, максимальная норма сохраняется на семи целых парах.

Локальный прогон `python3 verify.py`: 58 rows; 56 executable PASS, 0 FAIL, 2 explicitly NOT_CLOSED. Первые 35 имён совпадают с квитанцией bd3de429. Это не квитанция ВМ и не run_id. Число 36 в обзорах было счётом динамических формул страницы, а не строкой этого пакета; P₁₉ теперь имеет собственные строки, и писать «36» по-прежнему неверно.

## Технический блок

Площадка физических вычислений не выбиралась: здесь нет прогона на ВМ.
run_id нет, исходный коммит опыта нет, протокол времени не назначался.
Гейт времени: **NOT_EVALUABLE**. Недостаток не ограничивает сами тождества:
они замкнуты и проверяются `verify.py` локально. `CHECKS.json` — квитанция
этого скрипта, не приёмка ВМ и не изменение статусов R140, #119–#121 или #223.

Сьют `evidence` по-прежнему не вызывает `verify.py`: для каталога `analysis/`
он гоняет только `tools/registry_links.py` и `tools/external_sources.py validate`.
Отдельный сьют `skvoznaya` выбирается, только если diff задевает
`analysis/SKVOZNAYA_LAB_20261203/`, запускает `verify.py` и требует, чтобы
`CHECKS.json` совпал с `verify.py --json`. Зелёный Development checks на коммите,
который этот каталог не трогает, по-прежнему не свидетельствует эти строки.

## Что не считается

- 92 именованные истории и 40 имён концов. Официальный RUN #223 (46147740174) уже PASS; этот пакет его не повторяет.
- Матрица W размера 12×24. Спуск d и потеря q остаются архивным сертификатом.
- Полный граничный класс K_θ по §21.2: конечная четырёхпотомковая поглощающая реализация проверена, но шесть условий граничного класса не закрыты.
- Полная нормировка Sun Dˢ при s≠1: конечная взвешенная сеть проверена; κ, ghost children и мера границы не включены.
- Защита от всех каналов полного BT-продолжения: не установлена; проверены конкретный лид и конкретная тёмная мода.
- Физический BIC и отождествление qq̄/gg с каналами распада: не построены.
- Происхождение архивного показателя 1.9944: не воспроизведено; он не является шириной.
- ln 15 и ln 30 — другой BT-опыт, здесь NOT RUN.
- Отображение V. Страница явно оставляет образ пустым.

## Генеалогия

| | |
|---|---|
| Родители | R140; мост #223; H6 как полевой слой того же моста |
| Рядом, не отождествлены | BT-цилиндры и марковский предел; Galois-изометрия K₂ |
| Ожидалось | один инструмент без нового I₂ и без повышения статусов |
| Получено | страница плюс 58 строк проверки: 56 исполняемых PASS, 0 FAIL, 2 NOT_CLOSED; первые 35 — архив bd3de429 |
| Стало | статусы R140 и intake не изменены; V по-прежнему не построен |

## Как открыть

`index.html` самодостаточен: сеть не нужна. GitHub показывает blob как текст и скрипт не исполняет. Файл нужно открыть локально.

```sh
python3 analysis/SKVOZNAYA_LAB_20261203/verify.py
```

## Граница

Инвариантная мера, симметрия, динамика и алгебра событий могут согласовываться на разных носителях. Этот пакет держит один исполненный конечный пример, R140 / #223 / H6, и две незамкнутые ветви. Он не является доказательством общего механизма вероятности.
