# Реестры и связанные записи vm-lab

Этот файл отделяет источники научных записей от производной навигации, технических каталогов, архивов данных и донорского discovery.

## 1. Канонический граф связей

| Узлы | Количество | Основной источник |
|---|---:|---|
| result (R) | 135 | `analysis/NOW_RESULTS_SYNTHESIS_20261106/RESULTS_REGISTER.json` |
| construct (C) | 42 | тот же JSON |
| link (L) | 10 | тот же JSON |
| question (U) | 12 | `analysis/NOW_RESULTS_SYNTHESIS_20261106/OPEN_QUESTIONS.json` |
| premise | 66 | `analysis/FOUNDATIONS_LITERATURE_20261103/PREMISES_CURRENT.md` |
| obligation (N) | 9 | дополнительный блок в PREMises CURRENT |
| review | 16 | `RESULTS_REGISTER.json → external_reviews` |
| component | 45 | `RESULTS_REGISTER.json → architecture_components` |
| external | 18 | типизированные внешние объекты в графе |
| decision | 3 | `decisions/` (7 tracked files; 3 typed decision nodes) |
| source | 149 | исходные файлы/свидетельства |
| **Итого** | **505** | `analysis/REGISTRY_LINKS/INDEX.json` |

В графе 1 335 положительных типизированных связей и 9 отдельно записанных исключённых review-связей. Исключённая связь не входит в положительные рёбра. Счётчик источников 149 относится к source-узлам графа, а не ко всем 17 073 blob-файлам репозитория.

Производные файлы:
- `analysis/REGISTRY_LINKS/INDEX.json`
- `analysis/REGISTRY_LINKS/INDEX.md`

Генератор и проверки:
- `tools/registry_links.py`
- `tests/test_registry_links.py`
- `infra/REGISTRY_MAINTENANCE.md`

`INDEX.json/INDEX.md` — производная навигация, не самостоятельный источник научного статуса. Научные статусы читаются из исходных карточек. Проверка ссылок не является научной приёмкой.

## 2. Состав основного RESULTS_REGISTER

Массивы исходного JSON:
| Раздел | Элементов |
|---|---:|
| `results` | 135 |
| `constructs` | 42 |
| `open_links` | 10 |
| `legacy_crosswalk` | 107 |
| `revision_history` | 35 |
| `lineage_edges` | 197 |
| `historical_chains` | 2 |
| `experiment_designs` | 3 |
| `planned_experiment_edges` | 203 |
| `external_reviews` | 16 |
| `architecture_components` | 45 |

Эти массивы имеют разные роли и пересекаются ссылками; их нельзя складывать как количество уникальных научных объектов. В том же JSON находятся дополнительные синтезы и планы (NOW, U008, U010, X27, BBN, R128 и последующие ревизии). Незапущенный дизайн не становится результатом от регистрации.

## 3. Вопросы и основания

- `analysis/NOW_RESULTS_SYNTHESIS_20261106/OPEN_QUESTIONS.json`: 12 вопросов; научные статусы хранятся в исходных записях.
- `analysis/FOUNDATIONS_LITERATURE_20261103/PREMISES_CURRENT.md`: 66 предпосылок A–G и 9 дополнительных N-обязательств.
- `analysis/FOUR_CANDIDATE_INTEGRATION_20261108/SOURCE_INDEX.json`: source index соответствующей интеграционной постановки; он не означает выполнение каждого указанного источника.
- `analysis/INTEGRATED_EXPERIMENT_20261107/REGISTRY_COVERAGE.json` и `.md`: карта покрытия для конкретного интегрированного опыта; coverage не равен независимому подтверждению всех родителей.

## 4. Внешние каталоги и доноры

### Discovery-каталог GitHub

- `infra/external/catalog/REGISTRY.json`: 628 записей.
- `infra/external/catalog/COVERAGE.json`: 18 поисковых запросов, 627 уникальных репозиториев по счётчику источника.
- `complete_github_coverage=false`; последующие страницы многих поисков не дочитаны.
- Метаданные описывают публичные репозитории. Для этих записей не заявлены автоматический запуск и научная приёмка.
- Это нельзя смешивать с 18 узлами `external` в typed graph: это различные пространства регистрации.

### Донорские источники с отдельными контрактами

Файлы `infra/external/contracts/*.json`, отдельные source-карточки, `third_party/` и `analysis/*/SOURCE_INDEX.json` описывают конкретные границы происхождения и применения. Наличие URL/контракта/индексной карточки не означает, что донор собран, исполнен или принят как физическая модель.

## 5. Другие структурированные реестры и индексы

В дополнение к каноническому графу дерево содержит самостоятельные специализированные индексы:
- `analysis/VM_DATA_AND_GOALS_20261109/INVENTORY_AND_GOALS.json` — инвентаризация доступных данных и целей;
- `analysis/REGISTRY_LINKS/INDEX.json` — межреестровая типизированная навигация;
- `analysis/INTEGRATED_EXPERIMENT_20261107/REGISTRY_COVERAGE.json` — покрытие родительских записей конкретным дизайном;
- `analysis/INTEGRATED_REVISION_20261107/ARTIFACT_INDEX.json`, `ROWS_INDEX.json`, `RUNS_INDEX.json` — индексы артефактов и строк конкретного пакета;
- `analysis/NOW_RESULTS_SYNTHESIS_20261106/RESULTS_REGISTER.json` и `SOURCE_INDEX.json`-файлы соседних обзоров — научная линия и происхождение;
- `analysis/R135_PHYSICAL_SECTOR_X_20261120/full_run/software/p0_snapshot/model_register.json` — локальный реестр модели/расчётного снимка;
- `experiments/e002e/case_inventory.json` и `case_inventory_v003.json` — инвентарь случаев E002e;
- `experiments/X27_PACKAGES_20261110/v051/spec/X27_P_REGISTER.yaml` — реестр конкретного пакета X27;
- `results/**/manifest.json`, `data_manifest.json`, `case_registry.json`, `ROWS_INDEX.json` и `OUTPUT_MANIFEST.json` — реестры происхождения и состава отдельных запусков/публикаций.

Это не конкурирующие глобальные реестры: каждый имеет собственный scope. Все их файлы входят в общий Git-tree manifest; ссылки выше указывают известные текущие entry points.

## 6. Классы файлов, не являющиеся реестрами научных сущностей

- `analysis/`: 1 119 файлов в 143 пакетных папках; отчёты, обзоры, коды, таблицы, источники, реестры и результаты сверки.
- `experiments/`: 303 файла спецификаций, кода, тестов и входных данных.
- `results/`: 15 259 файлов выходных данных, снимков, манифестов, таблиц и архивов; это не 15 259 уникальных научных выводов.
- `infra/`: 198 файлов инфраструктуры, каталога и внешних подключений.
- `continuity/`: 16 файлов восстановления и сессионной преемственности.
- `tests/`, `tools/`, `.github/`: тесты, генераторы, workflows и governance.

## 7. Правило интерпретации

Одна запись может иметь несколько представлений: первичная карточка, Markdown, JSON-граф, исходный код, run manifest, snapshot и архивная копия. Их связь фиксируется путями/SHA и типизированными рёбрами там, где они уже зарегистрированы. Повторное представление не создаёт новый объект; техническое существование файла не подтверждает научную истинность; ссылка на донора не означает исполнения.

Полный файловый слой этого commit находится в соседних 32 JSONL shards. Счётчики и Git SHA каждого shard перечислены в `INDEX.json`.


## 8. Полный filename-level реестр специализированных индексов

Отдельный [SPECIALIZED_INDEX_CANDIDATES.json](SPECIALIZED_INDEX_CANDIDATES.json) автоматически перечисляет **все 266 tracked blob-файлов** в source tree, в пути которых встречается один или несколько токенов: `registry`, `register`, `manifest`, `index`, `inventory`, `coverage`, `catalog`, `crosswalk`.

Распределение по корням (классы взаимоисключающие): `analysis/` — 100; `results/` — 130; `infra/` — 17; `experiments/` — 10; `.github/` — 4; `continuity/` — 3; `tests/` — 1; `tools/` — 1. Токены могут пересекаться; счётчики по токенам не суммируются.

Каждая строка содержит путь, Git blob SHA-1, размер и все сработавшие токены. Это **полный машинный перечень filename-кандидатов**, а не утверждение, что каждый из 266 файлов — самостоятельный научный реестр. В него входят source indexes, run manifests, artifact manifests, coverage receipts, case inventories, код регистраторов и производные индексы. Семантическую роль каждого задаёт соответствующий пакет и его source contract; канонический межпакетный граф остаётся `REGISTRY_LINKS/INDEX.json`.
