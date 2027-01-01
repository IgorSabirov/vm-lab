"""Automatic publication index, independent of scientific admission."""
import argparse
import csv
import html
import io
import json
import os
import re
import tempfile
from collections import Counter
from pathlib import Path

from inventory import VM, Trees, pages, scan, require, PRIO
from work_publish import REPOS, api, head, publish, read_file


def encode(data):
    return (json.dumps(data, sort_keys=True, indent=2, ensure_ascii=False)+'\n').encode()


def md(value):
    return re.sub(r'([\\|*_<>\[\]~`])',r'\\\1',html.escape(' '.join(str(value).split())))


def cell(value):
    value=str(value)
    return "'"+value if value.lstrip().startswith(('=','+','-','@')) else value


def link(w):
    return '['+md(w['path'])+']('+w['url']+')'


def render(data, sources):
    repo=data['repository']
    items=data['works']
    main=[w for w in items if w['state']=='main']
    counts=Counter(w['state'] for w in items)
    cats=Counter(w['category'] for w in main)
    pulls=sources['pulls']
    base=f'https://github.com/{repo}'
    peer='ToV' if repo==VM else 'vm-lab'
    title=f'# {repo.split("/")[-1]} · Регистрация работ'
    top=[title,'',f'[Основная ветка {data["main"][:10]}]({base}/tree/{data["main"]}) · '
        f'[Проверка охвата](COVERAGE.md) · [CSV](WORKS.csv) · [Карточки](WORKS.json) · '
        f'[Ветки и PR](SOURCES.json) · [{peer}](https://github.com/IgorSabirov/{peer}/tree/work-register)','',
        'Единица учёта — путь в репозитории. Пакеты, отдельные материалы, запуски и источники учитываются раздельно. '
        'Появление записи не присваивает научный статус. Генератор не строит генеалогию.','',
        '| Раздел | Число путей |','|---|---:|']
    labels={'main':'Основная ветка','open':'В открытых PR вне main',
            'branch':'На боковых ветках вне main и открытых PR','closed':'Закрытые PR без слияния',
            'history':'Только в истории main','archived':'Из прежних снимков'}
    top.extend(f'| {labels[k]} | {counts[k]} |' for k in PRIO)
    top.extend(['','### Состав основной ветки','', ' · '.join(f'{k} — {v}' for k,v in sorted(cats.items()))])
    details=['# Сверка охвата','',f'[Автоматический реестр](README.md) · [Все источники](SOURCES.json) · [Снимок main]({base}/tree/{data["main"]})','',
             f'Проверено веток без служебной work-register — {len(sources["branches"])}. '
             f'PR — {len(pulls)}, открытых — {sum(p["state"]=="open" for p in pulls.values())}. '
             f'Коммитов по первому родителю main — {sources["main_commits"]}.','']
    if repo==VM:
        packages=[w for w in main if w['path'].startswith('analysis/')]
        missing=[w for w in packages if not w['direct_R']]
        stats=dict(analysis=len(packages),direct_R=len(packages)-len(missing),
                   without_direct_R=len(missing),without_direct_R_906=sum('906' in w['path'] for w in missing))
        details.extend(['## Пакеты analysis без прямого указания в карточке R','',
           f'Всего {len(packages)}. Прямой источник R найден для {stats["direct_R"]}. '
           f'Без прямой ссылки — {len(missing)}, из них с 906 в пути — {stats["without_direct_R_906"]}.','',
           'Проверены только поля sources и managed_sources в RESULTS_REGISTER.json на main. '
           'Строка, не встречающаяся в этих полях, может упоминаться в тексте или служить навигацией. '
           'Ни один новый R-номер автоматически не назначен.',''])
    else:
        runs=[w for w in main if w['category']=='run']
        exps=[w for w in main if w['category']=='experiment']
        missing=[w for w in runs if not w.get('listed')]
        no_run=[w for w in exps if not w.get('runs')]
        stats=dict(experiments=len(exps),protocols=sum(bool(w.get('protocol')) for w in exps),
                   manifests=sum('recorded_status' in w for w in runs),unlisted_runs=len(missing),
                   without_run=len(no_run))
        details.extend(['## Опыты без привязанного паспорта в results','',
          f'Каталогов — {len(exps)}, протоколов — {stats["protocols"]}, паспортов — {stats["manifests"]}. '
          f'Без паспорта — {len(no_run)}. План или отдельный отчёт не равнозначны оформленному RUN.',''])
        details.extend('- '+link(w) for w in no_run)
        details.extend(['','## Запуски без ссылки в experiments/RESULTS.md','',
                        f'Количество — {len(missing)}. Сверка по точному пути каталога запуска.',''])
    details.extend('- '+link(w) for w in missing)
    details.extend(['','## Открытые PR','',
        'Число изменённых путей считается относительно общей базы с main. Служебные PR тоже видны. '
        'Стек PR может несколько раз менять одну работу.','',
        '| PR | Изменено путей учёта | Заголовок |','|---:|---:|---|'])
    for n,p in sorted(pulls.items(),reverse=True):
        if p['state']=='open':
            details.append(f'| [#{n}]({base}/pull/{n}) | {len(p["paths"])} | {md(p["title"])} |')
    retired=[str(k) for k,v in pulls.items() if v.get('missing_ref')]
    if retired:
        details.extend(['','Для закрытых PR недоступна точная вершина — '+', '.join(retired)+'.'])
    output=io.StringIO(newline='')
    writer=csv.writer(output,lineterminator='\n')
    fields=['id','category','state','path','sha','object','url','entry','prs','direct_R',
            'experiment_id','recorded_status','listed','protocol','runs','components','branch']
    writer.writerow(fields)
    for w in items:
        writer.writerow([cell(' '.join(map(str,x)) if isinstance(x,list) else x)
                         for x in (w.get(k,'') for k in fields)])
    for k in ('open','main','branch','closed','history','archived'):
        rows=[w for w in items if w['state']==k]
        if not rows:
            continue
        top.extend(['','## '+labels[k],'','| Путь | Тип | PR и учёт |','|---|---|---|'])
        for w in rows:
            refs=[f'[#{n}]({base}/pull/{n})' for n in w.get('prs',[])]
            refs.extend(w.get('direct_R',[]))
            if w.get('runs'):
                refs.append('RUN × '+str(len(w['runs'])))
            if 'recorded_status' in w:
                refs.append(md(w['recorded_status']))
            if w.get('components'):
                refs.append('вложений '+str(len(w['components'])))
            top.append('| '+link(w)+' | '+w['category']+' | '+(' · '.join(refs) or '—')+' |')
    summary=dict(repo=repo,main=data['main'],records=len(items),states=dict(counts),
                 categories_main=dict(cats),coverage=stats,branches=len(sources['branches']),
                 pr=len(pulls),open_pr=sum(p['state']=='open' for p in pulls.values()),
                 retired_refs=len(retired),main_revisions=sources['main_commits'])
    data['summary']=summary
    return {'README.md':('\n'.join(top)+'\n').encode(),'COVERAGE.md':('\n'.join(details)+'\n').encode(),
            'WORKS.json':encode(data),'SOURCES.json':encode(sources),'WORKS.csv':output.getvalue().encode()}


def run(repo, write=False):
    require(repo in REPOS,'Wrong repository')
    expected=head(repo)
    prior=json.loads(read_file(repo,expected,'WORKS.json')) if expected else None
    with tempfile.TemporaryDirectory() as folder:
        g=Trees(folder)
        heads,refs=g.fetch(repo)
        pulls=pages(repo)
        data,sources=scan(repo,g,heads,refs,pulls,prior)
    files=render(data,sources)
    print('REGISTER_SUMMARY '+json.dumps(data['summary'],sort_keys=True),flush=True)
    require(api(repo,'git/ref/heads/main')['object']['sha']==heads['main'],'main moved, retry')
    if write:
        require(os.environ['GITHUB_SHA']==heads['main'],'Stale publishing workflow')
        new=publish(repo,files,expected)
        print('REGISTER_COMMIT',new,'unchanged' if new==expected else 'published')
    else:
        print('Read-only preview')
    if 'GITHUB_STEP_SUMMARY' in os.environ:
        with open(os.environ['GITHUB_STEP_SUMMARY'],'a',encoding='utf-8') as fp:
            fp.write('## Work register\n\n```json\n'+encode(data['summary']).decode()+'```\n')
            if write:
                fp.write(f'\n[Verified revision](https://github.com/{repo}/tree/{new})\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--publish',action='store_true')
    parser.add_argument('--repo',default=os.getenv('GITHUB_REPOSITORY'))
    args=parser.parse_args()
    run(args.repo,args.publish)
