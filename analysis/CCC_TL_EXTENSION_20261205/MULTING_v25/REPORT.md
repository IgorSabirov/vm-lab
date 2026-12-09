# MULTING v25 — авторский код и воспроизведение чисел статьи

Родительская карточка: [CCC+TL/CBST review](../../CCC_TL_REVIEW_20261112/REPORT.md), U006/L09. Источник: Zenodo concept record 21204954, v25. Статья: Buckholtz, *Multi-Tier Newtonian Gravity: A Cosmic-Node-Based Alternative to LCDM for the Hubble Tension*, v2 (24 Nov 2026; preprint, not peer-reviewed).

## Перенос источника

Точный пользовательский файл \`zenodo_archive_v25.zip\`: 2,250,209 bytes; SHA-256 \`fa0e5120b6df5b60eb60b233ec11c0f7f0cd4b8a09a274bb83baf05de8dd9fa2\`. Workflow скачивает тот же файл с Zenodo, проверяет SHA до распаковки, сохраняет исходный ZIP и публикует полное извлечённое дерево. Переносятся все члены ZIP, в том числе все три автора Python-скрипта, YAML, CSV, independent verification script, README, LICENSE, expected stdout, correction notes, figures/reference PDFs и 248-страничный dialogue log. Авторский код не редактируется.

Исполняемые скрипты: \`code/multing_core.py\`, \`code/generate_all_results.py\`, \`code/generate_all_figures.py\` и \`process_documentation/independent_verification/multing_fit.py\`. Для независимого скрипта, который жёстко читает \`/tmp/assumptions.yaml\`, создаётся временная байтовая копия оригинального YAML; скрипт не патчится.

## Протокол GitHub Actions

Runner: GitHub-hosted \`ubuntu-24.04\`, Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, PyYAML 6.0.3, Matplotlib 3.10.1, BLAS/OpenMP/MKL по одному потоку, предел job 6 часов.

Последовательность:
1. Скачать ZIP с Zenodo и проверить размер + SHA-256.
2. Составить SHA-256 манифест полного извлечённого дерева.
3. Выполнить независимый \`multing_fit.py\`.
4. Запустить **без изменений** \`python generate_all_results.py\` из каталога \`code\`.
5. Сравнить фактический stdout с \`results/generate_all_results_output.txt\` из того же архива; посчитать [OK]/[MISMATCH], сохранить diff.
6. Запустить **без изменений** \`python generate_all_figures.py\`; сохранить обе авторские PDF-фигуры.
7. Сохранить среду, stdout/stderr, run receipt, результаты, хеши и полный source bundle; опубликовать на ветке GitHub без force-push и без удаления файлов.

Никакой векторизации, изменения формул, подгонок, grid, optimizer, guesses или значений не вводится. Предыдущая локальная проверка векторизовала только скалярное вычисление интегранда и совпала с архивным expected stdout; она не является заменой этому запуску исходного скрипта.

## Численные ориентиры из v25

Следующие значения взяты из архивного expected output и авторской таблицы. В Actions run #2 исходный stdout совпал с этим архивным baseline побайтно; фактическая квитанция и один авторски помеченный approximate пункт приведены ниже.

| Table II конфигурация | H0 anchor | chi2(33) | Pearson r |
|---|---:|---:|---:|
| Unconstrained spotlighted | 73.22 | 15.75 | 0.9659 |
| SH0ES anchored, 0% | 73.04 | 15.78 | 0.9660 |
| 25% | 71.63 | 18.14 | 0.9660 |
| 50% | 70.22 | 24.26 | 0.9660 |
| 75% | 68.81 | 34.14 | 0.9659 |
| 90% | 67.96 | 41.87 | 0.9658 |
| Planck exact, 100% | 67.40 | 47.77 | 0.9656 |

LCDM: fixed Planck chi2=36.95 (paper rounding 36.96), r=0.9636; free-fit H0=71.83, Om=0.2724, chi2=16.31, r=0.9632; SH0ES anchored Om=0.2679, chi2=16.60, r=0.9631.

Table III force budget (spotlighted):

| z | F0 | -F1 | F2 | -Facc | Net |
|---:|---:|---:|---:|---:|---:|
| 1.965 | -0.06% | +52.99% | -46.53% | -0.42% | +5.99% |
| 1.070 | -0.06% | +53.04% | -46.54% | -0.36% | +6.09% |
| 0.500 | -0.05% | +52.14% | -47.48% | -0.32% | +4.28% |
| 0.070 | -0.05% | +49.76% | -49.89% | -0.31% | -0.49% |

Другие цели v25: q(0)≈-1.42; turning points H(z) около z=0.10, 10.31, 16.95; 10%/20% расхождение с fixed Planck LCDM около z=3.088/3.945; минимум H около z=0.09889, tBB=12.53 Gyr, lookback≈1.27 Gyr. Равенство |F2/F1|=1 при z≈0.0777446 не совпадает с нулём total net force при z≈0.0988938.

## Аудит спецификации: не скрывать при совпадении stdout

- **Result 11 approximate.** Авторский скрипт прямо пишет, что не выполняет точную реконструкцию значения H0-anchor≈11: три интерполяции v12(r) дают около 12.5–18.7 km/s/Mpc. Точное совпадение требует чтения Fig.3 Cen et al. 1994. Скрипт добавляет этот пункт в flagged items. Он не должен быть переклассифицирован в обычный PASS.
- **Eq.17 versus code.** Статья задаёт \(\dot m_X=1.1H(z)m_X(z)\). Фактический \`multing_core.py\` использует \`Hlcdm_si(z)\)=fixed Planck \(H_0E(z)\) в \`m_dot(z)\`, а не fitted MULTING H(z). Самосогласованный цикл из кода не следует.
- **Kinematic bridge.** Текст §§2.2–2.3 Eq.7–9 сопоставляет \(\ddot s/s\) и \(\ddot a/a\). Кодовый \`addot_over_a\` документирован как \(-\dot H\). §4.15 статьи позже различает их: \(\dot H=\ddot s/s-H^2\). Это существенный вопрос вывода интегранда, не косметическое расхождение.
- **YAML not sole runtime source.** Некоторые константы, Planck-параметры и fit anchors жёстко заданы в Python. Изменение YAML не заменяет все runtime значениями из одного источника.
- **Result 12 mapping.** В коде интегрируются H²(z), H(z), dt/dz, five-lens-time table и минимум H(z). Выполняемой интеграции траекторий s(t), sdot(t), sddot(t), заявленной README mapping, в переданном наборе скриптов не обнаружено.

## Научная граница

MULTING подгоняет 31 cosmic-chronometer datum вместе с SH0ES и DESI в 33-point ensemble. Полное исполнение программы подтверждает воспроизводимость именно этой реализации и её встроенных target checks; оно не даёт независимого анализа исходных likelihood/covariance, не доказывает силу физического закона, не закрывает вопросы extrapolation или круговой зависимости. Статья v2 помечена как не прошедшая peer review. Это расширение CCC+TL карточки на уровне внешнего донора и численной воспроизводимости; оно не объединяет MULTING с CCC+TL, не закрывает U006/L09 и не повышает научный статус проекта.

Канонический Actions run #2 завершён и опубликован; фактическая квитанция, хеши, stdout/stderr, независимая проверка и две сгенерированные фигуры находятся в `runs/47446475661/`, а указатель на него — в `LATEST.json`.


## Фактическое воспроизведение: GitHub Actions run #2

**Статус: `COMPLETED_WITH_AUTHOR_FLAGGED_APPROXIMATION`.** [GitHub Actions run #2](https://github.com/IgorSabirov/vm-lab/actions/runs/47446475661) завершился `success`; основной авторский расчёт и шаг публикации также завершились успешно.

- Исходный commit запуска: `8d320830ba70e9963a5079a4dacce05194f3001e`; публикационный commit: `cebe3efbad380eaddca1b675cc3119bfc12749cd`.
- Zenodo concept DOI `10.5281/zenodo.21204954` разрешён к version record `24448265`, DOI `10.5281/zenodo.24448265`, publication date `2026-11-22`. Поле версии в Zenodo metadata не заполнено; идентификация именно v25 подтверждена именем файла и проверяемыми хешами.
- ZIP: 2,250,209 bytes; SHA-256 `fa0e5120b6df5b60eb60b233ec11c0f7f0cd4b8a09a274bb83baf05de8dd9fa2`; MD5 `6e4b181560e94e7aefbca3846c3267f2`. Файл побайтно совпал с исходным загруженным архивом. Ветка содержит исходный ZIP и полное распакованное дерево; manifest охватывает 21 файл.
- Среда: GitHub-hosted `ubuntu-24.04`, Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, PyYAML 6.0.3, Matplotlib 3.10.1; BLAS/OpenMP/MKL ограничены одним потоком.
- Неизменённый `generate_all_results.py`: exit code 0, 195.480 s, 101 `[OK]`, 0 `[MISMATCH]`. Фактический stdout идентичен архивному baseline; SHA-256 обеих копий: `58a9a632ecf141fdd8459cea3dba222cd9b7fcd0f1068deeedf1f74376f109bb`.
- Неизменённый `generate_all_figures.py`: exit code 0; обе PDF-фигуры созданы. Их фактические SHA-256 приведены в `runs/47446475661/RESULTS.json`.
- Независимый архивный `multing_fit.py`: exit code 0; временная копия `assumptions.yaml` побайтно идентична источнику. Получены `beta_1=1.433479e10`, `beta_2=7.806760e17`, `H0_anchor=73.2160`, `chi2_33=15.7515`, `r_33=0.9659`.
- Publisher добавил 38 файлов, не удалив файлов; source archive, vendor tree, receipt, manifest, environment, stdout/stderr, результаты и фигуры доступны в ветке.

### Обязательная оговорка к статусу

101 встроенная численная проверка и точное совпадение stdout не отменяют авторский флаг Result 11. Авторский код сам указывает, что значение `H0_anchor≈11 km/s/Mpc` реконструировано приближённо: три допустимые интерполяции дают диапазон 12.5–18.7 km/s/Mpc. Поэтому `SUCCESS` относится к исполнению, а численный итог остаётся `COMPLETED_WITH_AUTHOR_FLAGGED_APPROXIMATION`, не безусловный pass всех утверждений статьи.

Успешный прогон подтверждает воспроизводимость данной версии кода и её archived output; он не является независимым likelihood/covariance-анализом и не доказывает физическую состоятельность MULTING. Научная приёмка остаётся `OWNER_ONLY`; U006/L09 и научные статусы не повышены.
