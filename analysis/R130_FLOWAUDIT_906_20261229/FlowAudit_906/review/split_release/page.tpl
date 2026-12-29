<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Геометрия и показания часов пары · 906</title>
<style>
*{box-sizing:border-box}html{background:#f5f6f8;color:#15263e;font:17px/1.57 system-ui,Arial,sans-serif}body{margin:0 auto;max-width:870px;padding:0 18px 28px}header{padding:32px 0 12px;border-top:7px solid #174ea1}h1,h2,h3{line-height:1.15;letter-spacing:-.03em;text-wrap:balance}h1{font-size:clamp(2rem,6vw,3.2rem);margin:.35em 0 .42em}h2{font-size:1.65rem;margin:1.5em 0 .6em}h3{font-size:1.15em;margin:1.2em 0 .6em}p{margin:.75em 0}a{color:#154d98}small,.note,footer{color:#465874;font-size:.88em}b,strong{font-weight:700}.kicker{color:#154d98;letter-spacing:.09em;font-weight:700;font-size:.76em;text-transform:uppercase}.headline{font-size:1.13rem}code,.num,td,th{font-variant-numeric:tabular-nums}code{color:#113f77;font-family:ui-monospace,monospace;font-size:.98em}table{border-collapse:collapse;text-align:right;width:100%;font-size:.93em;background:white;line-height:1.35}td,th{padding:10px 9px;border-bottom:1px solid #d8dfeb;vertical-align:middle}th{font-weight:620;background:#e6edf8;color:#1c3c66}th:first-child,td:first-child{text-align:left}td:last-child{font-weight:650}caption{text-align:left;margin-bottom:.5em;font-weight:650}tr.hot td{background:#fff2dc;color:#7c3100}.pane{overflow:auto;border-radius:7px}.card{padding:18px 22px;background:white;border:1px solid #d8dfeb;border-radius:14px;margin:1.2em 0}.card h3:first-child{margin-top:0}.math{font-size:1.18em;font-family:Cambria,Georgia,serif;text-align:center;padding:.8em .3em;background:#e8effb;color:#133c7e;border-radius:8px}.result{padding:.72em 1em;background:#fff1dd;border-left:4px solid #b64c00;margin:1em 0}.controls{display:flex;gap:10px;flex-wrap:wrap;margin:.75em 0}.controls label{flex:1;min-width:110px;color:#485773;font-size:.84em;font-weight:650}select{width:100%;min-height:45px;font:inherit;font-size:1rem;color:#15263e;background:#f7f9fd;border:1px solid #7793b7;border-radius:6px;padding:6px;margin-top:3px}.blue{color:#164fba}.orange{color:#994000}svg{display:block;width:100%;height:auto}hr{border:none;border-top:1px solid #c6d1de;margin:2em 0}.legend{display:flex;justify-content:space-between;flex-wrap:wrap;gap:5px;font-size:.9em}.line{padding:.6em .05em .75em;border-bottom:1px solid #dee6f1;font-variant-numeric:tabular-nums;font-size:.95em}.line b{display:block}.line span{display:block}summary{cursor:pointer;color:#174e96;font-weight:650}details{margin:1em 0}sup,sub{font-size:.75em}footer{margin-top:2em}section{margin:1em 0}
@media(max-width:580px){html{font-size:16px}body{padding:0 13px 20px}.card{padding:13px 11px}td,th{padding:8px 5px;font-size:.89em}h2{font-size:1.46rem}.matrix td,.matrix th{font-size:.83em;padding:8px 3px}.math{font-size:1.09em}}
@media print{body{max-width:100%;padding:0}html{background:#fff;font-size:11pt}.card,table,.math,.result{break-inside:avoid}h2,h3{break-after:avoid}.controls{display:none}details>*{display:block!important}}
</style>
<header><div class="kicker">Серия 906 · 29 декабря 2026</div>
<h1>Что меняет кольцо и что измеряет пара</h1>
<p class="headline">Цветовой закон меняет ход расширения. Часы пары извлекают его коэффициент из локальных событий. Одни и те же три отметки могут означать <b>κ = 4</b> или <b>κ = 16</b>. Разницу обнаруживает слияние между отметками.</p>
<div class="math">κ<sub>±</sub> = lim<sub>t→∞</sub> u(±t)² / (2t) &nbsp; · &nbsp; t ≥ 0</div>
<p class="note">Здесь u — число вершин. При положительном конечном κ на доказанных ветвях u(±t) = √(2κt) + O(1). Отдельно отмечены периодические и линейные режимы.</p></header>
<section><div class="kicker">01 / Меняем правило</div>
<h2 style="margin-top:.35em">Одинаковый состав, разные результаты</h2>
<p>У <code>2330</code> и <code>2303</code> четыре вершины, два носителя A и три B. Для прямого хода в пяти контрольных правилах ведущие члены роста совпали между этими словами. Их различил полный гибрид G.</p>
<div class="pane"><table><thead><tr><th>Карта</th><th>Один порт</th><th>Оба порта</th><th>2330 +</th><th>2303 +</th></tr></thead>
<tbody><tr><td>F</td><td>покой</td><td>покой</td><td>6</td><td>6</td></tr>
<tr><td>Y</td><td>покой</td><td>обмен</td><td>12</td><td>12</td></tr>
<tr><td>V</td><td>покой</td><td>цикл</td><td>14/5</td><td>14/5</td></tr>
<tr><td>X</td><td>обмен</td><td>покой</td><td>v = 1</td><td>v = 1</td></tr>
<tr><td>S</td><td>обмен</td><td>обмен</td><td>4/3</td><td>4/3</td></tr>
<tr class="hot"><td>G</td><td>обмен</td><td>цикл</td><td>18/7</td><td>3/4</td></tr></tbody></table></div>
<p class="note">Покой означает сохранение цвета, обмен переставляет 1 и 2, цикл переводит 1 → 2 → 3 → 1. При v = 1 длина растёт линейно. V — вспомогательная карта на кольце. Буквы относятся к этому опыту.</p>
<p>От S к G меняется только действие на двух занятых портах. При одинаковом правиле на одиночных носителях это даёт</p>
<div class="math">2330 &nbsp; 18/7 − 4/3 = <b>+26/21</b><br>2303 &nbsp; 3/4 − 4/3 = <b>−7/12</b></div>
<p>Разница двух эффектов равна <b>51/28</b>. При сохранении цвета на одиночных переход Y → V одинаков для обоих слов. Здесь чувствительность κ к расстановке возникает при совместном действии обмена на одиночных и цикла на встрече.</p>
<p>Назад при S получаем 12 и 4/3, при G получаем 21/20 и 36/43 соответственно. У классического F назад на этих стартах линейные скорости 2 и 1. Вывод о роли сочетания двух операций относится к прямой ветви этой пары слов.</p>
<div class="card" id="compare"><h3>Два правила на одном кольце</h3><div class="controls">
<label>Слово<select id="word"><option>2330</option><option>2303</option><option>3</option><option>33</option><option>906</option><option>906834</option><option>23302330</option></select></label>
<label>Ветвь<select id="sign"><option value="1">Вперёд</option><option value="-1">Назад</option></select></label>
<label>Синяя линия<select id="la"><option>S</option><option>F</option><option>Y</option><option>V</option><option>X</option><option>G</option></select></label>
<label>Штриховая<select id="lb"><option>G</option><option>F</option><option>Y</option><option>V</option><option>X</option><option>S</option></select></label></div>
<div class="legend" aria-live="polite"><strong class="blue" id="lhs"></strong><strong class="orange" id="rhs"></strong></div>
<svg id="curve" viewBox="0 0 570 257" role="img" aria-label="Число вершин за первые 256 тактов"></svg>
<p class="note">Ось по горизонтали показывает число тактов, вертикальная ось показывает число вершин. Линии построены по каждому такту, коэффициенты получены независимо по правилам продолжения. P в обозначении периода относится к возврату масок с метками до поворота.</p>
</div>
<details><summary>Как устроены шаг, обратный ход и доказательство роста</summary>
<p>В шестнадцатеричной маске биты 1 и 4 кодируют порт A, 2 и 8 кодируют B. Цвет равен младшему биту порта плюс удвоенный старший. Каждый непустой порт несёт одну метку. Перестройка I действует только на полных масках 3 ↔ 1|2 и C ↔ 8|4. Полусдвиг Q перемещает A на одно место влево относительно B.</p>
<p>При G = LQI для двух битов (p,x) порта действует (p,x) → (x, p ⊕ e·x), где e равно 1 при занятости противоположного порта на входе L. В S член e·x отключён на всех шагах. G⁻¹ = I Q⁻¹ L⁻¹. На каждой ветви наблюдаем вход фактически исполняемого I. У первой обратной операции индекс 0. В F слова из 0…3 реализуют C₁, на 906 и 906834 действуют оба слоя.</p>
<p>Проверено 7 слов × 2 направления × 6 правил. В каждом расширяющемся режиме найден блок k с длиной на входе u₀ + gk и длительностью b + dk. Код проверяет все сравнения и возврат к следующему блоку на линейных выражениях для каждого целого k ≥ 0. Сумма длительностей первых k блоков равна bk + dk(k−1)/2. Внутри блока число перестроек ограничено. При d &gt; 0 это даёт κ = g²/d, при d = 0 скорость v = g/b. Для ограниченных режимов проверен возврат размеченного слова с точностью до вращения.</p></details></section>
<section><div class="kicker">02 / Фиксируем динамику</div>
<h2 style="margin-top:.35em">Фаза появляется уже при простом обмене</h2>
<p>На слове <code>3</code> одна пара, n<sub>A</sub>n<sub>B</sub> = 1. Под действием S в обе стороны нет слияний, третий цвет отсутствует. Совмещения и прохождения дают две записи одной траектории.</p>
<div class="pane"><table><tr><th>Что записано</th><th>Первые такты</th><th>Вторые разности</th></tr>
<tr><td>Совмещения T</td><td>0, 1, 2, 5, 6, 11</td><td>0, 2, −2, 4</td></tr>
<tr><td>Прохождения E</td><td>0, 2, 6, 12, 20, 30</td><td>2, 2, 2, 2</td></tr></table></div>
<p>Здесь E<sub>k</sub> = k(k+1), κ = 2. Условный трёхцикл для срыва классического равенства не требуется. Пример с отдельным контролем Y даёт общий прямой закон Δ²E = 2n<sub>A</sub>n<sub>B</sub> на нижнем слое без начальной комбинации 12. Все 578 160 проверенных троек его подтвердили. Доказательства вынесены в архив.</p>
<p>Стирание меток π и шаг удовлетворяют равенству πG̃ = Gπ, где G̃ переносит метки вместе с портами. Удаление счётчиков оставило неизменными все маски на <b>68 201 472</b> шагах основного опыта и на <b>10 692 864</b> шагах контроля. Воздействие физического прибора на кольцо в этой модели отсутствует.</p>
<h3>Откуда берётся делитель</h3>
<p><b>T</b> отмечает общую вершину перед I. <b>E</b> отмечает прохождение данной пары. Деление навстречу задерживает проход на такт. Входящее слияние, наоборот, проводит пару через границу без предшествующей общей вершины на этом срезе. Прохождение регистрируем один раз.</p>
<p>Пусть за воспроизводимый блок длина прибавляет g, длительность блока при каждом повторе увеличивается на D. Пусть за блок у пары h прохождений. На проверенных растущих ветвях D = gh. Тогда для трёх отметок одной фазы</p>
<div class="math">D = T<sub>i+2m</sub> − 2T<sub>i+m</sub> + T<sub>i</sub><br>κ = g²/D = D/h²</div>
<p>Величина m считает совмещения. У <code>2330</code> для A₀ и B₁ вперёд m = 9, h = 7. Отметки 102, 330, 684 дают D = 126. Деление на 7² даёт 18/7. Деление на 9² даёт ошибочные 14/9. Назад m = 42, h = 40, D = 1680, откуда κ = 21/20.</p>
<p>Если сразу вести журнал E, в формуле для D используются E и лаг h. Для длинной записи есть и предельный способ без поиска фазы. При положительном законе u(t) ∼ √(2κt) из E<sub>j+1</sub> − E<sub>j</sub> = u(E<sub>j</sub>) + O<sub>X</sub>(1) следует</p>
<div class="math">κ = lim<sub>j→∞</sub> 2E<sub>j</sub> / j².</div>
<p class="note">Разность соседних √E<sub>j</sub> стремится к √(κ/2). Формула условна по существованию указанного роста. При регистрации всех B одной частицей A без распознавания партнёров тот же предел даёт κ / n<sub>B</sub>², поскольку последовательности n<sub>B</sub> партнёров чередуются по порядку.</p></section>
<section><div class="kicker">03 / Предел измерения</div>
<h2 style="margin-top:.35em">Одинаковый бесконечный журнал при двух разных κ</h2>
<p>Обратная ветвь G. Повторим слово <code>906</code> четыре и восемь раз. На обоих кольцах берём A₀ и B₆. Индексы нумеруются с нуля отдельно по каждому потоку слева направо. У каждой общей вершины одна и та же шестнадцатеричная маска <code>0xE</code>.</p>
<div class="math">T<sub>k</sub> = 8k² + 58k + 17 &nbsp; &nbsp; k ≥ 0</div>
<div class="card"><h3>Что произошло между 17 и 165</h3>
<svg viewBox="0 0 478 164" role="img" aria-label="Моменты 17, 83 и 165 одинаковы. У короткого кольца дополнительные прохождения в 52 и 126.">
<g fill="#192c4f" font-family="system-ui,sans-serif" font-size="17" text-anchor="middle"><text x="40" y="53">×4</text><text x="40" y="128">×8</text><text x="90" y="22">17</text><text x="244" y="22">83</text><text x="434" y="22">165</text><text x="172" y="87" fill="#984200">52</text><text x="344" y="87" fill="#984200">126</text></g>
<path d="M75 47 H451 M75 122 H451" stroke="#8291a9" stroke-width="2"/>
<path d="M90 29 V141 M244 29 V141 M434 29 V141" stroke="#adbacb" stroke-dasharray="4 4"/>
<g fill="#164fba"><circle cx="90" cy="47" r="7"/><circle cx="244" cy="47" r="7"/><circle cx="434" cy="47" r="7"/><circle cx="90" cy="122" r="7"/><circle cx="244" cy="122" r="7"/><circle cx="434" cy="122" r="7"/></g>
<path fill="#b34d00" d="M172 37 l10 10 -10 10 -10 -10z M344 37 l10 10 -10 10 -10 -10z"/></svg>
<div class="legend"><b class="blue">● Совмещение пары</b><b class="orange">◆ Проход пары при слиянии</b></div>
<p>Такты 17, 83, 165 дают D = 16. За каждый интервал от одной отметки до следующей, включая только правую границу, на коротком кольце два прохождения, на длинном одно.</p>
<div class="math">×4 &nbsp; κ = 16/2² = 4<br>×8 &nbsp; κ = 16/1² = 16</div></div>
<p>При t = 52 с A₀ сливается B₆ на первом кольце, B₁₄ на втором. Увидеть сам факт слияния A₀ мало. Нужно узнать участника. В этом примере один дополнительный ответ о личности партнёра уже различает два варианта.</p>
<details><summary>Почему совпадение продолжается всегда</summary>
<p>Карты сохраняют периодическое повторение исходного слова. При d копиях длина в каждый момент равна d базовым длинам, поэтому κ<sub>d</sub> = d²κ₁. Для 906 назад κ₁ = 1/4. Нумеруем с нуля последовательные прохождения A₀ через копии базового B₀. На прохождении r встречается партнёр 2((r+1) mod d). При d = 4 индекс B₆ соответствует r ≡ 2,6 по модулю 8, при d = 8 только r ≡ 2.</p>
<p>Прямое исполнение до t = 62 и затем точное продолжение блока длительности 78 + 16j показывают, что все r ≡ 6 идут через входящее слияние, все r ≡ 2 дают общую вершину. Первые имеют времена 8k² + 66k + 52, вторые дают T<sub>k</sub>. Подробный вывод и проверка находятся в ident/raw.md.</p></details>
<h3>Проверка по одним временам</h3>
<p>Для списка U ищем минимальный лаг r с постоянной второй разностью D на последней половине записи. Обозначим Δ<sub>i</sub> = U<sub>i+1</sub> − U<sub>i</sub> и Γ = НОД(Δ<sub>i+r</sub> − Δ<sub>i</sub>) по периоду. Для T проверяем Γ²/D, для E проверяем D/r². В этом расчёте r ≤ N/8 при N отметках и все проверяемые приросты интервалов неотрицательны. При D = 0 на ограниченных ветвях записываем 0. При отсутствии подходящего лага воздерживаемся от оценки.</p>
<p>На исследованных 122 журналах G каждый прирост интервала совмещений за полный блок кратен g и хотя бы один равен g. Тогда Γ = g. Если все кратности имеют общий делитель c &gt; 1, оценка по T завышена в c² раз. Ошибка возможна даже при точном прогнозе всех будущих совмещений.</p>
<div class="card"><h3>Показания пары и проверка по геометрии</h3>
<div class="controls"><label>Слово, ветвь, метки, закон<select id="example"></select></label></div>
<div id="records" aria-live="polite"></div><p class="note">Показано начало каждого журнала. Оценка использует 512 записей без длины, цвета и разметки фаз. После выбора лага проверены следующие 256 событий. Распознавание пары и вида события выполняется при записи.</p></div>
</section>
<section><div class="kicker">04 / Проверки</div>
<h2 style="margin-top:.35em">Что именно проверили</h2>
<p>В первом опыте взят один представитель каждого из 22 201 классов вращений нижних слов длины от 1 до 9 с обоими потоками и без циклической пары 12. Все шесть правил прогнаны в обе стороны от каждого старта. В таблице приведены средние размеры после 256 полных шагов. Последний столбец считает тройки совмещений со второй разностью n<sub>A</sub>n<sub>B</sub> на прямой ветви.</p>
<div class="pane"><table class="matrix"><tr><th>Закон</th><th>u(+256)</th><th>u(−256)</th><th>Совпало / всего</th></tr>
<tr><td>F</td><td>98,332</td><td>702,422</td><td>1 162 666 / 1 162 666</td></tr>
<tr><td>S</td><td>92,383</td><td>87,500</td><td>33 032 / 2 299 565</td></tr>
<tr><td>G</td><td>31,870</td><td>33,789</td><td>31 127 / 3 955 297</td></tr></table></div>
<p>Уже при S каждый старт дал хотя бы одно нарушение вперёд. На горизонте +256 при G кольцо короче, чем при S, на 19 727 стартах, длиннее на 2 370 и той же длины на 104. На −256 соответствующие числа равны 19 231, 2 725 и 245. Средние на фиксированном горизонте характеризуют только этот опыт.</p>
<p>Во втором опыте у каждой меченой пары сравниваем оценку κ с независимо проверенным законом длины. Единица учёта — одна пара на одной ветви данного начального слова. Пары на одном кольце статистически зависимы.</p>
<div class="pane"><table class="matrix"><tr><th>Набор G</th><th>Пар</th><th>Верно по T</th><th>Ошибки T</th><th>Мало T¹</th><th>Верно по E</th></tr>
<tr><td>7 слов</td><td>122</td><td>122</td><td>0</td><td>0</td><td>122</td></tr>
<tr><td>78 слов</td><td>656</td><td>654</td><td>1</td><td>1</td><td>656</td></tr>
<tr><td>×4 и ×8</td><td>320</td><td>236</td><td>28</td><td>56</td><td>320</td></tr></table></div>
<p class="note">¹ Недостаточно совмещений до остановки записи. Для основных семи слов и двух повторённых колец использованы 512 отметок. Для дополнительных 78 слов из нижнего слоя длиной до 4 использованы 1024 отметки. На ветвях 1333+ и 2333+ окно затем увеличено до 8192. У этих 24 пар найдено h = 569, κ = 480/569. На исходных 1024 отметках по E было 632 верных ответа, 24 отказа и ни одной ошибочной оценки.</p>
<p>На 122 основных парах G первая тройка T дала точное κ в 3 случаях. Формула D/m² по совмещениям дала 19 совпадений. При использовании НОД правильных оценок было 64, 92 и 122 на префиксах из 128, 256 и 512 отметок. Способ выбран по этим орбитам. В контрольном S на тех же 122 парах при 512 отметках по T верны 104 оценки, 14 ошибочны и 4 отсутствуют. По E верны все 122.</p>
<p>У <code>132</code> назад, A₁ и B₀, метод НОД дал 4 при истинном κ = 1 с точным прогнозом следующих 256 совмещений. У <code>1323</code> назад A₂ и B₂ совмещаются в такты 7, 8, 20. В дальнейшем проходят друг друга только через слияния. Для них журнал E продолжает работать.</p>
<div class="result"><b>Граница результата.</b> Измеритель по прохождениям выдержал все перечисленные проверки. Доказательства существования повторяющегося блока на произвольном кольце нет. Для чтения E нужны знание вида перестройки и распознавание партнёра. Результат относится к пассивным часам без обратного действия.</div>
<details><summary>Воспроизведение, происхождение правил и границы атрибуции</summary>
<p>В архиве команда <code>bash reproduce.sh</code> повторяет расчёты и сравнивает результаты с эталонными файлами. Координатный расчёт часов и отдельная потактовая реализация на 191 траектории совпали на 48 800 совмещениях и 46 028 прохождениях. Прогноз строится по найденной второй разности без подстройки в течение 256 событий.</p>
<p><a href="https://arxiv.org/html/2306.07121v2">Arrighi, Dowek, Durbec, теорема 1</a> устанавливает для прямого C₁ порядок Θ(√t). Точный коэффициент и регистрация пары взяты из нашего прежнего расчёта. <a href="https://arxiv.org/abs/1311.4297">Власов, обратимые клеточные автоматы второго порядка</a> даёт общий контекст памяти. Выбор e по встречному порту и совмещение с перестройками кольца относятся к используемой реализации гибрида. Эксперимент сравнивает математические операции. Он не устанавливает исторический приоритет.</p></details>
</section><footer>ClockSplit_906 · Автономный отчёт. Данные графиков и журналов встроены. Числа и доказательства доступны в одноимённом архиве.</footer>
<noscript>Для переключения примеров включите JavaScript. Все выводы и таблицы доступны без него.</noscript>
<script>
const curves=@@CURVES@@, examples=@@CASES@@;
const el=id=>document.getElementById(id);
function render(){
 let obj=curves[el('word').value+'/'+el('sign').value], left=el('la').value,right=el('lb').value, A=obj[left],B=obj[right];
 const top=Math.max(...A.y,...B.y);
 const xx=i=>60+480*i/256, yy=u=>211-184*u/top;
 const line=(y,c,dash)=>'<polyline fill="none" stroke="'+c+'" stroke-width="3" stroke-linejoin="round" stroke-dasharray="'+dash+'" points="'+y.map((u,i)=>xx(i)+','+yy(u).toFixed(2)).join(' ')+'"/>';
 let s='<g font-family="system-ui,sans-serif" font-size="18" fill="#44566e">';
 for(const v of [0,Math.floor(top/2),top])s+='<path d="M60 '+yy(v)+' H540" stroke="#cbd4e2"/><text x="51" y="'+(yy(v)+6)+'" text-anchor="end">'+v+'</text>';
 for(let i=0;i<=256;i+=64)s+='<text x="'+xx(i)+'" y="241" text-anchor="middle">'+i+'</text>';
 el('curve').innerHTML=s+'</g>'+line(A.y,'#164fba','none')+line(B.y,'#b44a00','8 6');
 const label=(l,D)=>l+'  ·  '+(D.regime.includes('=')?D.regime.replace('T=','P='):'κ = '+D.regime)+'  ·  u(256) = '+D.y[256];
 el('lhs').textContent=label(left,A);el('rhs').textContent=label(right,B);
}
function show(){
 const d=examples[+el('example').value];
 el('records').innerHTML=['T','E'].map(t=>{
  let row=d[t], v=t==='T'?row.k_gcd:row.k_index;
  const summary=v?'Лаг '+row.lag+' · D = '+row.D+(t==='T'?' · Γ = '+row.gcd:'')+' · <strong class="'+(v===d.truth?'blue':'orange')+'">κ = '+v+'</strong> · прогноз '+row.correct_next256+'/256':'Слишком мало отметок для оценки';
  return '<div class="line"><b>'+(t==='T'?'Совмещения T':'Прохождения E')+'</b><span>'+row.times.join(', ')+(row.times.length===14?' …':'')+'</span><span>'+summary+'</span></div>';
 }).join('')+'<p><b>Из геометрии &nbsp; κ = '+d.truth+'</b></p>';
}
el('example').innerHTML=examples.map((v,i)=>'<option value="'+i+'">'+v.name+'</option>').join('');
for(let id of ['word','sign','la','lb'])el(id).onchange=render;
el('example').onchange=show;
render();show();
</script></html>
