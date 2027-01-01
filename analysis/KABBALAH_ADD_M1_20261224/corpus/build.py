#!/usr/bin/env python3
"""Offline index of published inputs. Reads only, never imports archived programs."""
from pathlib import Path
from collections import defaultdict, Counter
from itertools import combinations
from urllib.parse import quote
import csv, hashlib, json, re, sys, zipfile

D=Path(__file__).resolve().parent
P=Path(sys.argv[1]).resolve()
sha=lambda b: hashlib.sha256(b).hexdigest()
def read(name):
    with (P/name).open(encoding='utf-8-sig') as f: return list(csv.DictReader(f))
def write(name,fields,items):
    with (D/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields.split());w.writerows(items)
def check(cond,reason):
    if not cond: raise ValueError(reason)
def kind(name):
    ext=Path(name).suffix.lower()
    if ext in {'.py','.cpp','.cc','.h','.hpp','.inc','.sh','.js','.tpl','.template'}: return 'code'
    if ext in {'.md','.htm','.html'}:return 'text'
    if ext=='.zip':return 'zip'
    if ext in {'.csv','.tsv','.npz','.npy','.gz','.bin'}:return 'data'
    if ext in {'.txt','.log','.sha256','.sha','.json',''}: return 'aux'
    return 'other'
def link(name):return '['+name+'](../package/inputs/'+quote(name+'.zip')+')'
def distinct(items):return sorted(set(items))
def join(items):return ', '.join(items) or 'нет'
catalog={Path(x['archive']).stem:x for x in read('catalog.csv')}
paths=sorted((P/'inputs').glob('*.zip'))
check([p.stem for p in paths]==sorted(catalog),'catalog files differ')
digest={sha(p.read_bytes()):p.stem for p in paths}
check(len(digest)==len(catalog),'duplicate zip')
for h,k in digest.items():
    check(h==catalog[k]['sha256'],k+' sha256')
aliases={re.sub(r'\(1\)$','',k):k for k in catalog}
aliases.update({k:k for k in catalog})
# Exact identifiers, including case and any suffix that distinguishes versions.
identifier=re.compile(rb'(?<![0-9A-Za-z_])(?:ADD|M1)_[A-Za-z0-9_]+(?:\(\d+\))?')
private=re.compile(r'libfile[_-]|file_[a-f0-9]{20,}|[\w.+-]+@[\w.-]+\.[a-zA-Z]{2,}|account_id=',re.I)
files=[];hfiles=defaultdict(list); mentions=[]; foreign=[]; zips=[]; pmentions=[]; samepackage=[]
occurrences=Counter()
def scan(source,name,b,k,main=False,internal=True):
    # No source text is copied. Keep line number, matched identifier and count.
    if b'ADD_' not in b and b'M1_' not in b: return
    lineno=1;last=0; hits={}
    for m in identifier.finditer(b):
        lineno+=b.count(b'\n',last,m.start());last=m.start()
        token=m.group().decode('ascii')
        if private.search(token):continue
        target=aliases.get(token)
        if target==source:continue
        if token not in hits:hits[token]=[lineno,0]
        hits[token][1]+=1
    for token,(line,n) in sorted(hits.items()):
        target=aliases.get(token)
        if internal and target:
            mentions.append((source,target,'main' if main else k,name,line,token,n))
        elif internal and not target:
            foreign.append((source,name,line,token,n))
        elif target:
            pmentions.append((target,name,line,token,n))
for p in paths:
    a=p.stem;row=catalog[a]
    count=0
    with zipfile.ZipFile(p) as z:
        for obj in z.infolist():
            if obj.is_dir():continue
            name=obj.filename
            check(not private.search(name),a+' private path')
            b=z.read(obj); h=sha(b);k=kind(name); count+=1
            files.append((a,name,k,len(b),h))
            if b:hfiles[h].append((a,name,k,len(b)))
            if k=='zip':
                if h in digest:
                    check((P/'inputs'/(digest[h]+'.zip')).read_bytes()==b,'embedded bytes differ')
                zips.append((a,digest.get(h,''),name,len(b),h))
            elif k in {'code','text','aux'} or name.lower().endswith(('.csv','.tsv')):
                scan(a,name,b,k,name==row['document'])
        check(int(row['members'])==count and row['document'] in z.namelist(),a+' index')
for p in sorted(P.rglob('*')):
    if not p.is_file():continue
    name=p.relative_to(P).as_posix()
    if name.startswith('inputs/'):continue
    if private.search(name):continue
    b=p.read_bytes(); h=sha(b)
    if h in hfiles:
        for a,n,k,size in hfiles[h]:
            samepackage.append((a,n,name,k,size,h))
    if name in ['REPORT.md','README.md','claims.csv','map.csv','reproduce.sh','plan.json'] or name.startswith(('code/','ringcheck/','notes/','ghpack/','ghphase/')) and kind(name) in ['code','text']:
        scan('',name,b,kind(name),internal=False)
write('members.tsv','archive member kind bytes sha256',sorted(files))
write('references.tsv','source target layer member first_line identifier occurrences',sorted(mentions))
write('unresolved.tsv','source member first_line identifier occurrences',sorted(foreign))
write('embedded.tsv','source target member bytes sha256',sorted(zips))
write('package_mentions.tsv','archive package_path first_line identifier occurrences',sorted(pmentions))
write('package_matches.tsv','archive member package_path kind bytes sha256',sorted(samepackage))
edges=defaultdict(Counter);groups=[]; peers=defaultdict(set);data=defaultdict(set)
for h,seen in sorted(hfiles.items()):
    archives=distinct(a for a,_,_,_ in seen)
    if len(archives)<2:continue
    kinds=sorted(set(k for _,_,k,_ in seen))
    groups.append((h,seen[0][-1],','.join(kinds),len(archives),len(seen),','.join(archives)))
    for i,j in combinations(archives,2):
        edges[i,j]['any']+=1
        peers[i].add(j);peers[j].add(i)
        for k in kinds:edges[i,j][k]+=1
        if 'data' in kinds:data[i].add(j);data[j].add(i)
write('shared.tsv','sha256 bytes kinds archives files list',sorted(groups,key=lambda x:(-x[3],x[0])))
write('pairs.tsv','archive_a archive_b shared_hashes code data text aux zip other',[(i,j)+tuple(v[k] for k in ('any','code','data','text','aux','zip','other')) for (i,j),v in sorted(edges.items())])
direct=defaultdict(Counter);src=defaultdict(set);dst=defaultdict(set)
for i,j,k,*_ in mentions:direct[i,j][k]+=1
for i,j,*_ in zips:
    if j:direct[i,j]['embedded']+=1
for i,j in direct:src[i].add(j);dst[j].add(i)
write('directed.tsv','source target main text code data aux embedded',[(i,j)+tuple(e[k] for k in ('main','text','code','data','aux','embedded')) for (i,j),e in sorted(direct.items())])
nodes=[]
for a,r in sorted(catalog.items()):
    nodes.append((a,r['topic'],r['document'],r['check'],r['members'],r['bytes'],r['sha256'],len(src[a]),len(dst[a]),len(peers[a]),len(data[a])))
write('nodes.tsv','archive topic document check members bytes sha256 outgoing incoming peers data_peers',nodes)
stats={'archives':len(catalog),'members':len(files),'directed_pairs':len(direct),'mention_rows':len(mentions),'embedded_zips':len(zips),'embedded_matches':sum(bool(r[1]) for r in zips),'pairs_sharing_nonempty_files':len(edges),'pairs_sharing_code':sum(bool(c['code']) for c in edges.values()),'pairs_sharing_data':sum(bool(c['data']) for c in edges.values()),'cross_archive_digests':len(groups),'package_matches':len(samepackage),'package_mentions':len(pmentions),'unresolved_rows':len(foreign)}
print(json.dumps(stats,ensure_ascii=False,indent=2))
(D/'summary.json').write_text(json.dumps(stats,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def index(a):return '['+a+'](#'+a.lower().replace('(','').replace(')','')+')'
def refs(l):return join(map(index,sorted(l)))
lines=['# Указатель по архивам','','[К легенде](README.md) · [Таблица узлов](nodes.tsv) · [Где упомянуто](references.tsv) · [Сводная таблица связей](directed.tsv)','',
'По каждому архиву приведены имена из документов, кода, таблиц или описаний, а также точные вложения. Список совпадений данных отделён от упоминаний. Имена в связях ведут к карточкам ниже. Ссылка на ZIP открывает сам файл в основном пакете. В ссылках на файлы пакета указана первая строка с именем архива. Для просмотра номеров строк в GitHub выберите Code.','']
for a,r in sorted(catalog.items()):
    places=['['+x+' · '+str(i)+'](../package/'+quote(x)+'#L'+str(i)+')' for key,x,i,token,n in sorted(pmentions) if key==a]
    title=r['topic']+('' if r['topic'].endswith(('?','!','.')) else '.')
    lines.extend(['## '+a,'',title+' [ZIP](../package/inputs/'+quote(a+'.zip')+') · Основной текст внутри архива — `'+r['document']+'`.','',
      '- Исходящие связи — '+refs(src[a]),'- Входящие связи — '+refs(dst[a]),'- Те же данные по SHA-256 — '+refs(data[a]),
      '- Проверка — '+r['check']+'.']+(['- В основном пакете — '+join(places)] if places else [])+[''])
(D/'INDEX.md').write_text('\n'.join(lines),encoding='utf-8')
rows=['| '+index(a).replace('](#','](INDEX.md#')+' | '+r['topic'].replace('|','&#124;')+' | '+str(len(src[a]))+' | '+str(len(dst[a]))+' | '+str(len(data[a]))+' |' for a,r in sorted(catalog.items())]
graph=['    '+re.sub('[()]','_',a)+'["'+a+'"] --> '+re.sub('[()]','_',b)+'["'+b+'"]' for a,b,*_ in sorted(zips) if b]
md=f"""# Связи между исходными архивами

[Сводный отчёт](../package/REPORT.md) · [Карта](../package/map.csv) · [Выводы и свидетельства](../package/claims.csv) · [Указатель связей](INDEX.md)

В корпус входят **{len(catalog)} архивов** и **{format(len(files),',').replace(',',' ')} файловых записей** внутри них. Каждый архив сверен с SHA-256 из каталога. При чтении ZIP проверена контрольная сумма каждой записи. Нашлось {len(direct)} направленных пар по упоминаниям и точным вложениям. У {len(edges)} неупорядоченных пар есть хотя бы один одинаковый непустой файл, в том числе у {stats['pairs_sharing_data']} пар совпали данные по расширениям, перечисленным ниже. Например, одна версия r130_reference.py присутствует в 43 архивах, а одна версия check_manifest.py в 34. Их совпадения сами по себе не свидетельствуют об общих результатах.

## Маршруты чтения

| Вопрос | Архивы и расчёты |
|---|---|
| Две тройки и встреча | [ADD_Hexagram](INDEX.md#add_hexagram), [ADD_C3](INDEX.md#add_c3), [ADD_6plus1](INDEX.md#add_6plus1) |
| Неизменная маска и период имён | [ADD_Restart](INDEX.md#add_restart), [ADD_Hidden](INDEX.md#add_hidden), [независимый расчёт](../package/ringcheck/README.md) |
| Переход от групп на кольце к M1 | [ADD_Common](INDEX.md#add_common), [ADD_Nash](INDEX.md#add_nash), [таблица отклика](../package/runs/independent/bridge64.csv) |
| Восстановление времени по фазовым символам | [M1_R130](INDEX.md#m1_r130), [сверка](../package/runs/independent/phase_comparison.csv) |
| Ослабление общего движения | [M1_Rhythm](INDEX.md#m1_rhythm), [механическая модель](../package/ghpack/README.md), [энергии](../package/runs/independent/energy.csv) |

Маршруты составлены по темам отчёта. Граф ниже построен по содержимому файлов.

## Вложения со строгим совпадением

Стрелка A → B означает, что внутри A найден файл, побайтно совпадающий с целым архивом B. Из {len(zips)} вложенных ZIP так установлены {stats['embedded_matches']}. Остальные перечислены в [embedded.tsv](embedded.tsv) с пустым полем цели. Более глубокие связи можно проследить последовательно.

```mermaid
flowchart LR
{chr(10).join(graph)}
```

## Как читать связи

- [Упоминания](references.tsv) перечисляют архив-источник, цель, тип файла, путь, первую строку, распознанный идентификатор и число совпадений в каждом файле. Колонка main в [directed.tsv](directed.tsv) относится к основному документу из каталога. Остальные колонки показывают число строк указателя по типам файлов и количество точных ZIP-вложений. Копии прежних отчётов и служебные описи тоже могут содержать названия.
- [Общие файлы](shared.tsv) группируют непустые записи с одинаковым SHA-256. Для поиска точных путей соедините эту таблицу с [members.tsv](members.tsv) по sha256. В [pairs.tsv](pairs.tsv) каждая пара приведена один раз. Счётчик равен числу различных общих хешей. Категории пересекаются, если один набор байтов хранится с разными расширениями. Совпадение не задаёт направления заимствования.
- [Упоминания в основном пакете](package_mentions.tsv) связывают архивы с отчётом, картой, реестром утверждений, планом, кодом, приложениями и материалами GitHub. [Совпадения с пакетом](package_matches.tsv) указывают точные пары файлов внутри и снаружи архивов, включая результаты повторных запусков. Байты могут совпасть и после повторного расчёта. Уточняйте происхождение таблиц по журналам запусков.
- [Имена без однозначного совпадения](unresolved.tsv) сохранены для ручного разбора. Список включает переменные программ и названия работ за пределами каталога.

Сканируются идентификаторы с префиксами ADD_ и M1_ в исходном регистре. Допускается опускание конечного суффикса (1) в имени файла из каталога. Например, ADD_Generator и ADD_generator указывают на разные архивы. Самоссылки исключены. Учитываются прямые записи каждого ZIP. Внутренние ZIP, массивы и сжатые потоки сравниваются целиком. Рекурсивное чтение и распознавание названий по смыслу не выполняются. Упоминание само по себе не подтверждает использование результата, необходимую зависимость или независимость проверки.

Тип data объединяет CSV, TSV, NPZ, NPY, GZ и BIN. Тип code включает программы и шаблоны. Тип text включает Markdown и HTML. Логи, JSON, TXT и описи относятся к aux. Поиск имён сделан в коде, текстах, служебных файлах, CSV и TSV. Расширение файла лишь приблизительно описывает его роль.

## Переход к каждому архиву

По ссылке в первом столбце открывается карточка с исходящими и входящими связями, совпадениями данных и маршрутом к исходному ZIP. Последние три столбца считают соседние архивы.

| Архив | Тема | Из него | К нему | Общие данные |
|---|---|---:|---:|---:|
{chr(10).join(rows)}

## Воспроизведение

Из каталога публикации при наличии папок corpus и package выполните следующую команду. Нужен только Python 3.10+ со стандартной библиотекой. Скрипт заново запишет указатели в собственной папке и не меняет научный пакет.

```bash
python3 corpus/build.py package
```

[Сводные счётчики](summary.json) · [Полный реестр архивов](nodes.tsv) · [Исходный каталог](../package/catalog.csv)
"""
(D/'README.md').write_text(md,encoding='utf-8')
