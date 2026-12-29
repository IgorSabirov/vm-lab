# SU3_906 · связи с корпусом

[Публикация](README.md) · [Исходная карта опыта](SU3_906/LINEAGE.md) · [Версии, отношения и Git blob](SOURCES.json) · [Происхождение входов](SU3_906/origins.json)

Исходная серия [PR #301](https://github.com/IgorSabirov/vm-lab/pull/301) связана с задачей [#297](https://github.com/IgorSabirov/vm-lab/issues/297). Для R135 сохранены ссылки на [основную задачу #155](https://github.com/IgorSabirov/vm-lab/issues/155), [ансамбли #164](https://github.com/IgorSabirov/vm-lab/issues/164) и [маркер #165](https://github.com/IgorSabirov/vm-lab/issues/165). Они служат навигацией. Научные статусы и критерии приёмки остаются прежними.

## Опыты 906 и цветовое правило бит

| Закреплённый источник | Что связывает работы | Свидетельство SU3_906 |
|---|---|---|
| [Предшествующий опыт №19 и №24](https://github.com/IgorSabirov/vm-lab/blob/df4aadc4f6ce93d5a592c1aaf8b1d91409420679/analysis/R130_AIM_906_20261227/Aim_906_Results.md) · [PR #301](https://github.com/IgorSabirov/vm-lab/pull/301) | В №19 различались действие коррекции и поздние цветовые ответы. Единое окружение проверено на полных периодах. В №24 измерены перестановки с разными выходными окружениями. | [README.md](SU3_906/causal/README.md) |
| [Цветовое правило бит O–M–T](https://github.com/IgorSabirov/vm-lab/blob/df4aadc4f6ce93d5a592c1aaf8b1d91409420679/analysis/R130_AIM_906_20261227/COLOR_SU3.md#omt) · [PR #301](https://github.com/IgorSabirov/vm-lab/pull/301) | Веса 1, 1, 2 и O–M–T задают знак H с точностью до инверсии. Из шести нумераций непустых типов две согласуют обращение слоёв. Обе сохраняют 3. | [algebra.py](SU3_906/algebra.py) |
| [Программа из PR #301](https://github.com/IgorSabirov/vm-lab/blob/df4aadc4f6ce93d5a592c1aaf8b1d91409420679/analysis/R130_AIM_906_20261227/color/Color_Bit_906.py) · [PR #301](https://github.com/IgorSabirov/vm-lab/pull/301) | Проверка прежнего бита для 334 конфликтов относится к заданным запускам. В этой серии исследуется замыкание операторов. Перенос прежнего чтения на новые фоны отдельно не доказан. | [algebra.json](SU3_906/algebra.json) |

## Граница R132 и коммутатор R135

| Закреплённый источник | Что связывает работы | Свидетельство SU3_906 |
|---|---|---|
| [R132 · алгебра масок](https://github.com/IgorSabirov/vm-lab/blob/e49471ae3bb455ccbf8ed36044575a8a73986b20/analysis/R132_ADD_YM_CCM_20261119/REPORT.md) | Проекторы 16 масок и разворот битов порождают четыре скалярных и шесть двумерных простых блоков. Здесь матрицы действуют на трёх непустых ответах одного места. Сравниваются разные представления. | [RING.md](SU3_906/ring/RING.md) |
| [R135 · коммутатор и ориентация](https://github.com/IgorSabirov/vm-lab/blob/e49471ae3bb455ccbf8ed36044575a8a73986b20/analysis/R135_PHYSICAL_SECTOR_X_20261120/REPORT.md#operations) | В переходах между фонами измерены трёхцикл и обратный трёхцикл. При фазовой записи D из H они дают центральные значения ωI и ω²I. Исполнение D внутри поля не показано. | [verified.json](SU3_906/v/verified.json) |

## Исследования SU(3) в ToV

| Закреплённый источник | Что связывает работы | Свидетельство SU3_906 |
|---|---|---|
| [ToV · калибровка #164](https://github.com/IgorSabirov/ToV/blob/a2541278459bc84958d0210028a9414fc3445c59/experiments/EXP-su3-d4-marker/pilot164/SU3-164-calibration-4096.md) · [PR #24](https://github.com/IgorSabirov/ToV/pull/24) | В пилоте после 4 096 циклов у 6 из 12 рядов оставалась неустойчивая оценка автокорреляции. Ранги матриц в этой серии не измеряют полевой D₄. | [SU3_906.md](SU3_906/SU3_906.md) |
| [ToV · вывод по #165](https://github.com/IgorSabirov/ToV/blob/a2541278459bc84958d0210028a9414fc3445c59/experiments/EXP-su3-d4-marker/marker165/CLOSURE.md) · [PR #24](https://github.com/IgorSabirov/ToV/pull/24) | Графовый контраст равен 1/12. Подтверждающие цепи не открывались. Статус переноса на поля остаётся INCONCLUSIVE. | [LINEAGE.md](SU3_906/LINEAGE.md) |
| [ToV · протокол H₆ и D₄](https://github.com/IgorSabirov/ToV/blob/a2541278459bc84958d0210028a9414fc3445c59/experiments/EXP-su3-d4-marker/marker165/SU3-165-experiment.md) · [PR #24](https://github.com/IgorSabirov/ToV/pull/24) | Знак на цикле кадров и частота одноцветных шестёрок относятся к разным наблюдаемым. Совпадение меток не заменяет зарегистрированный тест. | [full_trajectory.csv](SU3_906/v/full_trajectory.csv) |
| [ToV Q‑01 · электрическая SU(3)](https://github.com/IgorSabirov/ToV/blob/3a22e3f9afbafb4b6c66b5378e8f5acc85cb5d25/experiments/EXP-q01-electric-ring/RESULT.md) · [PR #61](https://github.com/IgorSabirov/ToV/pull/61) | В Q‑01 группы SU(3) на рёбрах заданы, узловые биты считаются синглетами. В SU3_906 измеряются перестановки значений клетки и сохраняемость портовых групп. | [RING.md](SU3_906/ring/RING.md) |
| [ToV Q‑02 · калибровочная ковариантность](https://github.com/IgorSabirov/ToV/blob/3a22e3f9afbafb4b6c66b5378e8f5acc85cb5d25/questions/Q-02.md) | Сопряжение голономии, инвариантность следа и ковариантность полного оператора при перестройках требуют отдельных проверок. Для автомата проверены все 24 однородных переименования. | [SYM.md](SU3_906/sym/SYM.md) |
| [ToV Q‑09 · центральный поток](https://github.com/IgorSabirov/ToV/blob/d6e64dcdb2cfe3d9e9c16a106df13a3d9b49d1bc/questions/Q-09.md) · [PR #84](https://github.com/IgorSabirov/ToV/pull/84) | В Q‑09 при одинаковой плотности размещение листов меняет двухклеточную петлю на 1/6. Здесь ωI — значение коммутатора в представлении. Из него не следует ансамблевая динамика SU(3). | [algebra.json](SU3_906/algebra.json) |
| [ToV Q‑01 / Q‑10 · цена цветового потока](https://github.com/IgorSabirov/ToV/blob/e1d2c297daa013501a458d69f038eac315351f47/closure/CONFINEMENT.md) · [PR #108](https://github.com/IgorSabirov/ToV/pull/108) | В модели с заданной связью при κ = h/4 переход от λ = 0 к λ = 1/2 меняет контраст до +h/6 при одинаковой длине дуги. Энергия потока в автоматах этой серии не измерялась. | [LINEAGE.md](SU3_906/LINEAGE.md) |

## Отдельное требование к гипотезе о симметрии

В обзоре [R135, §3](https://github.com/IgorSabirov/vm-lab/blob/e49471ae3bb455ccbf8ed36044575a8a73986b20/analysis/R135_PHYSICAL_SECTOR_X_20261120/REPORT.md#graph) сдвиг действует на местах слова. В этой серии три входа относятся к одной клетке, а между двумя точными возвратами меняется фон. Матричное совпадение соответствует только оговорённой идентификации индексов. Для глобальной внутренней симметрии требуются нетривиальное действие группы на полных состояниях и его совместимость с эволюцией. Для локальной калибровочной версии следует отдельно проверить преобразование связей и ковариантность. Критерии приведены в [исходном приложении](SU3_906/LINEAGE.md).
