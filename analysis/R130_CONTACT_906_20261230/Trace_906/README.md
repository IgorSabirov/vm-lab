# Trace_906

Сначала откройте Trace_906.html или REPORT.md. Исходный план новой проверки сохранён в DESIGN.md. Всю проверку можно выполнить на локальной копии. Исходные версии доступны в md/requirements.txt, хеши колёс LAMMPS и mpich в md/WHEELS.sha256.

Проверка архива и пересчёт счётчиков на готовых траекториях из распакованного каталога требуют только стандартной библиотеки Python 3.12.

```sh
python3 -B check_manifest.py verify .
sha256sum -c FIXED.sha256
python3 -B assess.py
```

Полный повтор для Linux с Bash, GNU xargs и Python API LAMMPS проводится в рабочей копии. Подготовьте окружение, если оно отсутствует.

```sh
python3 -m venv ../trace-venv
source ../trace-venv/bin/activate
python3 -m pip install -r md/requirements.txt
export LD_LIBRARY_PATH="$VIRTUAL_ENV/lib:${LD_LIBRARY_PATH:-}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self
python3 -B blind/reproduce.py
JOBS=6 bash trial.sh
python3 -B assess.py
```

Профиль воспроизведения не использует внешние сетевые сервисы после установки зависимостей. Программы создают заново файлы выходных данных. Для сборки автономной страницы служат render.py, head.html и Pandoc.

- В loop и md помещены копии ранних правил из Elastic_906.zip, SHA-256 исходного архива 4e8a8b7cd7fc5d074c900ced9dfb97cb623f96c94c52246465fa5cb90da1195e.
- В old/data и old/fine исходные таблицы двух сеток. Перечни old/DESIGN.sha256 и old/FROZEN.sha256 с планом old/PROTOCOL.md относятся к предыдущему архиву Lead_906.zip, SHA-256 fec5c097c64ab79df9f6b64cef12cf5b52fa93141558ea157b3f59887c912e1c. Они нужны для проверки происхождения оператора, пути в них относительны к корню предыдущего архива.
- blind/reproduce.py отдельно запускает получение конечных состояний, возврат и сверку. blind/slices.csv содержит по строке на срез, blind/summary.csv даёт суммы. Таблица echo_archive.csv пересчитана по прежним файлам.
- В trials/1024 и trials/2048 каждое имя без префикса обозначает seed. В файле paths соответствующей подготовки номер k растёт от 1 до 16 в обеих ориентациях. future_read=0 отключает чтение на последующих шагах, keep=0 отменяет единственное отражение после общей мгновенной процедуры. В таблицах first_word и first_length пустое значение означает отсутствие различия до 16-го такта. В строках отрицательного направления контакт происходит в начале такта, слово считывается в конце.
- Величины common_word и common_swap фиксируются в самой точке разделения. Поэтому при отрицательном направлении common_word соответствует кольцу сразу после R,W до перестройки на этом такте. max_dp — максимальная покомпонентная разница импульса, abs_dK — абсолютная разница кинетической энергии. Сводка new_summary.csv исключает 90602.
