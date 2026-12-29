# От портовых групп R130 к алгебре 16 масок

[Публикация и команды](README.md) · [Источники по коммитам и Git blob](SOURCES.json) · [Программа](crosscheck.py) · [Точные результаты](crosscheck.json)

## Сопоставление с R132

В [R132](https://github.com/IgorSabirov/vm-lab/blob/e49471ae3bb455ccbf8ed36044575a8a73986b20/analysis/R132_ADD_YM_CCM_20261119/REPORT.md) рассмотрены все проекторы $P_s=|s\rangle\langle s|$ на 16 масок и реверс четырёх битов $R$. В дополнение к этому набору проверим оператор $L$ из [восстановленной таблицы](Structure_906/recovered.json). Индекс столбца равен входу. Введём $U_g|s\rangle=|g(s)\rangle$.

| Генераторы сверх всех $P_s$ | Орбиты в шестнадцатеричных цифрах | Комплексная размерность алгебры |
|---|---|---:|
| $U_R$ | `0 · 18 · 24 · 3C · 5A · 6 · 7E · 9 · BD · F` | 28 |
| $U_L$ | `0 · 14 · 28 · 3CF · 5 · 6BD · 79E · A` | 38 |
| $U_R,U_L$ | `0 · 1248 · 3CF · 5A · 6BD · 79E` | 48 |

Доказательство работает во всех трёх случаях. Любое произведение сохраняет орбиты. Если слово перестановок $w$ переводит $t$ в $s$, то $P_s U_w P_t=|s\rangle\langle t|$. Все матричные единицы внутри орбиты достижимы. Поэтому её вклад в размерность равен квадрату мощности. В третьей строке получаем

$$
\operatorname{Alg}_{\mathbb C}(P_s,U_R,U_L)
\cong\mathbb C\oplus M_4(\mathbb C)\oplus M_2(\mathbb C)\oplus M_3(\mathbb C)^{\oplus3}.
$$

Таким образом, прежнее ограничение R132 остаётся точным для прежних генераторов. Здесь явно добавлена локальная операция гибрида. Проекторы и реверс рассматриваются как матричные операции анализа. Доступность каждой из них внутри кольца не постулируется.

На `3CF` оба порта имеют одинаковый цвет. Блоки `6BD` и `79E` вместе содержат ровно шесть входов с разными цветами. На этих шести входах двухгрупповые измерения длины оставляли $6!=720$ альтернатив. В [журнале 46](Structure_906/46.csv) оба направления вместе затрагивают все девять совместных входов. Покрытие само по себе не доказывает единственность. Её проверяет [полный перебор](Structure_906/recover.py) по длинам без доступа к этой трассировке.

## Коммутатор R135 и два обмена из PR #302

На тройке `3CF` в порядке цветов $1,2,3$ получены ограничения $R\mapsto\Pi=(12)$ и $L\mapsto C=(123)$. Композиции действуют справа налево. Отсюда $C\Pi=(13)$ и $\Pi C=(23)$. На тех же индексах [чувствительность по двум знакам хода](Structure_906/discovery.json) даёт $H=\operatorname{diag}(1,-1,0)$. Выбор другого порядка направлений меняет знак $H$.

Для фазовой записи $D=\exp(2\pi iH/3)$ и $\omega=\exp(2\pi i/3)$ выполняются равенства

$$DCD^{-1}C^{-1}=\omega I,\qquad DC^{-1}D^{-1}C=\omega^2 I.$$

Показатели по модулю 3 вычислены как $h_i-h_{C^{-1}(i)}$ для прямого цикла и $h_i-h_{C(i)}$ для обратного. Фаза $D$ введена в представлении. В R135 сдвиг действует на индексах слова, здесь на трёх масках. Идентификация выполнена на этом блоке.

Для сравнения с [PR #302](https://github.com/IgorSabirov/vm-lab/pull/302) применено то же отображение эрмитовой матрицы $M$ в $i(3M-\operatorname{tr}(M)I)$. Ранги вещественной линейной оболочки при последовательном добавлении коммутаторов равны $2,3,4$ для двух обменов и $3,6,8$ с добавлением $H$. В [программе](crosscheck.py) использованы целые матрицы с отдельным мнимым множителем и точное исключение над рациональными числами. Результаты совпали с [закреплённой таблицей PR #302](PR302_algebra.json).

Это замыкание до $\mathfrak{su}(3)$ в заданном представлении. Для утверждения о физической SU(3) требуется действие группы на полных состояниях, согласованное с динамикой. Для локальной версии нужны переменные связи и проверка ковариантности. Данный расчёт не устанавливает эти свойства и не меняет результатов полевых проверок ToV.

## Источники и границы переноса

### PR #301 и правило бит

| Источник | Связь и ограничение | Проверка |
|---|---|---|
| [Предшествующий опыт №19 и №24](https://github.com/IgorSabirov/vm-lab/blob/df4aadc4f6ce93d5a592c1aaf8b1d91409420679/analysis/R130_AIM_906_20261227/Aim_906_Results.md) · [PR #301](https://github.com/IgorSabirov/vm-lab/pull/301) | В №24 три последовательных отсчёта одного места достаточны при фиксированных запуске и чтении. В новом опыте число три относится к цветам палитры или к числу групп в задаче распознавания закона. | [memory.json](Structure_906/memory/memory.json) |
| [Цветовое правило бит O–M–T](https://github.com/IgorSabirov/vm-lab/blob/df4aadc4f6ce93d5a592c1aaf8b1d91409420679/analysis/R130_AIM_906_20261227/COLOR_SU3.md#omt) · [PR #301](https://github.com/IgorSabirov/vm-lab/pull/301) | Таблицы O–M–T с сохранением битового веса дают два знака H. Разность обратной и прямой чувствительностей равна их диагонали в выбранной ориентации. | [discovery.json](Structure_906/discovery.json) |
| [Программа из PR #301](https://github.com/IgorSabirov/vm-lab/blob/df4aadc4f6ce93d5a592c1aaf8b1d91409420679/analysis/R130_AIM_906_20261227/color/Color_Bit_906.py) · [PR #301](https://github.com/IgorSabirov/vm-lab/pull/301) | Условие видимости цветов проверено на предыдущем срезе без самостоятельной маски занятости. При наличии этой маски любые две карты определяют третью дополнением. | [colors.json](Structure_906/memory/colors.json) |
| [12 630 запусков и классы single](https://github.com/IgorSabirov/vm-lab/blob/df4aadc4f6ce93d5a592c1aaf8b1d91409420679/analysis/R130_AIM_906_20261227/Aim_906/Triple_906/base/inputs/single_starts.csv) · [PR #301](https://github.com/IgorSabirov/vm-lab/pull/301) | Байты 12 630 стартов и их разбиения совпадают с источником. В гибриде использован столбец Z. Классы single нужны для контроля R130 и Власова. | [single_starts.csv](Structure_906/memory/single_starts.csv) |
| [Проверка считывания Власова](https://github.com/IgorSabirov/vm-lab/blob/df4aadc4f6ce93d5a592c1aaf8b1d91409420679/analysis/R130_AIM_906_20261227/Aim_906/gate_rho/data/fixed_hits.csv) · [PR #301](https://github.com/IgorSabirov/vm-lab/pull/301) | Проверена строка id 2, mode 2, single, первый отсчёт 35. Чтение активных цветов в заданной точке проходит 334 различения. Это ограничивает вывод об обязательности датчика третьего цвета. | [check_memory.py](Structure_906/memory/check_memory.py) |

### PR #302 и именованное кольцо

| Источник | Связь и ограничение | Проверка |
|---|---|---|
| [Именованный движок R130](https://github.com/IgorSabirov/vm-lab/blob/97ec605732bd26286fa81606873c7106b379de88/analysis/R130_SU3_906_20261227/SU3_906/ring/r130_reference.py) · [PR #302](https://github.com/IgorSabirov/vm-lab/pull/302) | Сохранены функции именованного движка от left до backward включительно. В гибриде после QI добавлено локальное обновление. | [Hybrid_906.py](Hybrid_906.py) |
| [Инвариант портовой группы](https://github.com/IgorSabirov/vm-lab/blob/97ec605732bd26286fa81606873c7106b379de88/analysis/R130_SU3_906_20261227/SU3_906/ring/RING.md) · [PR #302](https://github.com/IgorSabirov/vm-lab/pull/302) | Сохранённое в R130 движение двухбитной группы задаёт способ прослеживания носителя. В гибриде её цвет изменяется. | [trajectories.py](Structure_906/trajectories.py) |
| [Два обмена и матричное замыкание](https://github.com/IgorSabirov/vm-lab/blob/97ec605732bd26286fa81606873c7106b379de88/analysis/R130_SU3_906_20261227/SU3_906/SU3_906.md) · [PR #302](https://github.com/IgorSabirov/vm-lab/pull/302) | В опыте Власова обмены получены на разных фазах фона. Здесь соответствующие перестановки появляются на трёх масках и как относительные операции двух режимов L. Управляемость при одном фиксированном фоне не установлена. | [Structure_906.md](Structure_906/Structure_906.md) |
| [Точные алгебраические результаты PR #302](https://github.com/IgorSabirov/vm-lab/blob/97ec605732bd26286fa81606873c7106b379de88/analysis/R130_SU3_906_20261227/SU3_906/algebra.json) · [PR #302](https://github.com/IgorSabirov/vm-lab/pull/302) | Локальная копия эталона сверена по Git blob. Сопоставлены обе перестановки, трёхцикл, ранги Ли и показатели фазового коммутатора. | [PR302_algebra.json](PR302_algebra.json) |

### R132 и R135

| Источник | Связь и ограничение | Проверка |
|---|---|---|
| [R132 · алгебра масок](https://github.com/IgorSabirov/vm-lab/blob/e49471ae3bb455ccbf8ed36044575a8a73986b20/analysis/R132_ADD_YM_CCM_20261119/REPORT.md) | Сравниваются комплексные алгебры в одной размерности пространства масок. Новый оператор L меняет порождающее множество. | [crosscheck.json](crosscheck.json) |
| [R135 · коммутатор и ориентация](https://github.com/IgorSabirov/vm-lab/blob/e49471ae3bb455ccbf8ed36044575a8a73986b20/analysis/R135_PHYSICAL_SECTOR_X_20261120/REPORT.md#operations) | В блоке 3CF проверены оба знака центрального коммутатора в указанной фазовой записи. Здесь индекс обозначает маску. | [crosscheck.py](crosscheck.py) |

<a id="tov"></a>

### Исследования SU(3) в ToV

| Источник | Связь и ограничение | Проверка |
|---|---|---|
| [ToV · калибровка #164](https://github.com/IgorSabirov/ToV/blob/a2541278459bc84958d0210028a9414fc3445c59/experiments/EXP-su3-d4-marker/pilot164/SU3-164-calibration-4096.md) · [PR #24](https://github.com/IgorSabirov/ToV/pull/24) | В пилоте проверялись калибровка и автокорреляции решёточных цепей. Перебор конечных автоматов не даёт дополнительной выборки этих цепей. | [Structure_906.md](Structure_906/Structure_906.md) |
| [ToV · вывод по #165](https://github.com/IgorSabirov/ToV/blob/a2541278459bc84958d0210028a9414fc3445c59/experiments/EXP-su3-d4-marker/marker165/CLOSURE.md) · [PR #24](https://github.com/IgorSabirov/ToV/pull/24) | Контраст 1/12 установлен на графе. Вопрос о полевом D₄ остаётся открытым. Появление блоков M₃ не меняет этот статус. | [crosscheck.json](crosscheck.json) |
| [ToV · протокол H₆ и D₄](https://github.com/IgorSabirov/ToV/blob/a2541278459bc84958d0210028a9414fc3445c59/experiments/EXP-su3-d4-marker/marker165/SU3-165-experiment.md) · [PR #24](https://github.com/IgorSabirov/ToV/pull/24) | Для переноса на поля в ToV заданы отдельные наблюдаемые. Длины и встречи носителей в опыте 46 не измеряют полевой D₄. | [46.csv](Structure_906/46.csv) |
| [ToV Q‑01 · электрическая SU(3)](https://github.com/IgorSabirov/ToV/blob/3a22e3f9afbafb4b6c66b5378e8f5acc85cb5d25/experiments/EXP-q01-electric-ring/RESULT.md) · [PR #61](https://github.com/IgorSabirov/ToV/pull/61) | В электрическом кольце на рёбрах заданы элементы SU(3). В гибриде эволюционируют дискретные маски и именованная геометрия. | [Hybrid_906.py](Hybrid_906.py) |
| [ToV Q‑02 · калибровочная ковариантность](https://github.com/IgorSabirov/ToV/blob/3a22e3f9afbafb4b6c66b5378e8f5acc85cb5d25/questions/Q-02.md) | Для перехода к калибровочной модели потребуются закон преобразования связей и ковариантность оператора при перестройках. Обратимость и прослеживание меток этого не доказывают. | [trajectories.py](Structure_906/trajectories.py) |
| [ToV Q‑09 · центральный поток](https://github.com/IgorSabirov/ToV/blob/d6e64dcdb2cfe3d9e9c16a106df13a3d9b49d1bc/questions/Q-09.md) · [PR #84](https://github.com/IgorSabirov/ToV/pull/84) | Локальное центральное значение коммутатора сопоставляется с вопросом о пространственном распределении потока. Ансамбль вихрей в гибридном расчёте не задавался. | [crosscheck.json](crosscheck.json) |
| [ToV Q‑01 / Q‑10 · цена цветового потока](https://github.com/IgorSabirov/ToV/blob/e1d2c297daa013501a458d69f038eac315351f47/closure/CONFINEMENT.md) · [PR #108](https://github.com/IgorSabirov/ToV/pull/108) | В электрическом опыте при одинаковой длине различались цены цветового потока. В гибридном опыте 46 проверено изменение длины после вмешательства в цвет. Энергия потока здесь не измерялась. | [counters.json](Structure_906/counters.json) |

