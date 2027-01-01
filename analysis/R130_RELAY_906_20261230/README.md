# R130 · Метрономы, роли и передача третьего канала

Серия 906 объединяет 12 пакетов. Для каждого доступны исходный ZIP, текст отчёта, код, данные и инструкция по воспроизведению.

В [Relay_906](Relay_906/REPORT.md) на обратной ветви `7BC` третий канал переходит к новым носителям при обмене цветом 3. На `46980` передача выравнивает часы в обе стороны. Прямые ветви обоих примеров опровергают сохранение полноты прежнего трёхканального кода на всех растущих ветвях.

## Продолжение на тех же схемах занятости

[Gen_906](../R130_GEN_CORR_906_20261230/Gen_906/REPORT.md) сравнивает подготовки с одинаковыми распределениями любых пяти цветов. В [Corr_906](../R130_GEN_CORR_906_20261230/Corr_906/ring/REPORT.md) запущены все 729 независимых раскрасок каждой схемы в обе стороны. Обратное влияние геометрии создаёт связность шести портов. [Связь с Q7 и границы переноса](../R130_GEN_CORR_906_20261230/LINEAGE.md).

## Проверка после клонирования

Выполните из этого каталога с Python 3 и стандартной библиотекой.

```sh
python3 verify.py
```

Таблица [G_profiles.csv](Join_906/inputs/G_profiles.csv) включена в репозиторий отдельным файлом и в составе [Join_906.zip](archive/Join_906.zip). Если локальная копия таблицы отсутствует, команда `python3 verify.py --restore` восстановит её из ZIP после проверки обеих контрольных сумм. Существующий файл сохраняется без изменений.

Таблица содержит 102 015 записей и строку заголовка, занимает 16 826 737 байт. SHA-256 равен `66e60891cd1c28588e4979dda2121b06130ccec040f32303bf7c14dd1b28d8e1`.

Проверка охватывает [контрольные суммы 12 ZIP](SHA256SUMS), все 1 167 распакованных файлов и 1 155 записей внутренних манифестов. Каждый архив также можно скачать и распаковать отдельно.

## Повтор Relay

```sh
cd Relay_906
bash replay.sh
```

Сценарий повторяет расчёт во временном каталоге, проверяет 420 строк интерактивной панели и сравнивает файлы с исходными.

## Пакеты

| Пакет и инструкция | Отчёт | Исходный архив |
|---|---|---|
| [Metronomes_906](Metronomes_906/README.md) | [Метрономы и правило Власова в геометрии Арриги](Metronomes_906/REPORT.md) | [Metronomes_906.zip](archive/Metronomes_906.zip) |
| [Join_906](Join_906/README.md) | [Из двух часов к правилу Власова на кольце](Join_906/REPORT.md) | [Join_906.zip](archive/Join_906.zip) |
| [ReturnLoop_906](ReturnLoop_906/README.md) | [Может ли кольцо поддерживать собственный ритм?](ReturnLoop_906/REPORT.md) | [ReturnLoop_906.zip](archive/ReturnLoop_906.zip) |
| [ColourClock_906](ColourClock_906/README.md) | [Цвет по часам одной пары](ColourClock_906/REPORT.md) | [ColourClock_906.zip](archive/ColourClock_906.zip) |
| [SelfClock_906](SelfClock_906/README.md) | [Когда третий цвет становится слышен по времени](SelfClock_906/REPORT.md) | [SelfClock_906.zip](archive/SelfClock_906.zip) |
| [Separate_906](Separate_906/README.md) | [Чьи часы сработали в гибриде](Separate_906/REPORT.md) | [Separate_906.zip](archive/Separate_906.zip) |
| [Balance_906](Balance_906/README.md) | [Почему 2222](Balance_906/REPORT.md) | [Balance_906.zip](archive/Balance_906.zip) |
| [Gauges_906](Gauges_906/README.md) | [Один гибрид и три места измерения](Gauges_906/REPORT.md) | [Gauges_906.zip](archive/Gauges_906.zip) |
| [Endogenous_906](Endogenous_906/README.md) | [Трит в момент прохождения](Endogenous_906/REPORT.md) | [Endogenous_906.zip](archive/Endogenous_906.zip) |
| [Identity_906](Identity_906/README.md) | [Что третий канал восстанавливает сверх двух](Identity_906/REPORT.md) | [Identity_906.zip](archive/Identity_906.zip) |
| [Roles_906](Roles_906/README.md) | [Как перестройка даёт паре имя](Roles_906/REPORT.md) | [Roles_906.zip](archive/Roles_906.zip) |
| [Relay_906](Relay_906/README.md) | [Передаётся ли третий метроном вместе с ролью](Relay_906/REPORT.md) | [Relay_906.zip](archive/Relay_906.zip) |

## После передачи роли

В [Recovery, Opinion и Twin](../R130_RECOVERY_TWIN_906_20261230/README.md) исследован ответ на однократное воздействие при совпадении показаний часов. [Генеалогия](../R130_RECOVERY_TWIN_906_20261230/LINEAGE.md) прослеживает перенос исходников из Metronomes и Relay, разделяет активное различение и восстановление, показывает роль роста геометрии.
