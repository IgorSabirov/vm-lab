"""Build the Russian viewer from the event tables. Requires the final dataset."""
from pathlib import Path
import csv,json,html
from observe import ROOT,tags
def load(f):return json.loads((ROOT/f).read_text())
def read(f):
    with (ROOT/f).open()as s:return list(csv.DictReader(s))
def table(headers,rows):
    def tr(row,tag):return '<tr>'+''.join('<'+tag+'>'+html.escape(str(x))+'</'+tag+'>' for x in row)+'</tr>'
    return '<div class="tbl"><table><thead>'+tr(headers.split('|'),'th')+'</thead><tbody>'+''.join(tr(row,'td')for row in rows)+'</tbody></table></div>'
def fmt(x,d=2):
    if x is None or x=='':return '—'
    return f'{float(x):.{d}f}'.replace('.',',').replace('-','−')
def pct(x):return fmt(float(x)*100,1)+'%'
def word(geom,s):return ('Свободно'if geom.startswith('free')else 'Куб')+(' +'if s=='p'else ' −')
def mark(tag):
    g,k,s=tag.split('_')
    return word(g,s)+' · '+k
def gen():
    groups=[('free','p'),('free','m'),('box','p'),('box','m')]
    full={t:load('analyzed/'+t+'.json')for t in tags()}
    records=[v['res'] for v in full.values()]
    Z={t:{k:v[k]for k in ('res','ts')}for t,v in full.items()}
    pool={(g,s):[r for r in records if (r['group'],r['sign'])==(g,s)]for g,s in groups}
    val=read('tables/validation.csv')
    assert all(len(b)==16 for b in pool.values())and len(val)==68 and all(v['status']=='OK'for v in val)
    assert len(records)==68
    info={'JSON':json.dumps(Z,separators=(',',':'),allow_nan=False)}
    overview=[];gr=[]
    for g,s in groups:
        a=pool[g,s];n=len(a);k=word(g,s)
        overview.append([k,n,sum(not r['D']for r in a),sum(r['D']>0 for r in a),sum(r['G']>0 for r in a),sum(r['found']for r in a),sum(r['found_druse']for r in a)])
        gr.append([k,sum(r['never_lost']for r in a),sum(r['held']for r in a),sum(r['held_druse']for r in a),sum(r['stable_druse']for r in a),sum(r['stable_found']for r in a)])
    info['OUTCOMES']=table('Ход|Тел|Без раскола|Раскол|Собрались|Удержали|Друза',overview)
    def seq(group):return [r for r in records if r['group']==group]
    free=seq('free');box=seq('box')
    def count(a,key):return sum(bool(r[key])for r in a)
    info['LEAD']=('В свободном пространстве после раскола ни одна пара крупных осколков не образовала новое целое.' if not count(free,'G')else 'В свободном пространстве обнаружена повторная сборка после разделения.')+' Проверены 16 исходных тел в обе стороны времени. Число завершённых циклов в этих 32 ветвях — '+str(sum(r['G']for r in free))+'.'
    info['FINDING']=('В свободном пространстве число ветвей с двумя устойчивыми по атомному составу ядрами в конце составило <b>'+str(count(free,'stable_druse'))+' из 32</b>. После подтверждённого раскола к такому состоянию пришли '+str(count(free,'stable_found'))+'. Для периодического куба соответствующие числа равны '+str(count(box,'stable_druse'))+' и '+str(count(box,'stable_found'))+'.')
    info['STRUCTURE']=table('Ход|Всегда ≥95%|Всё окно ≥95%¹|Друза|Те же ядра|Из осколков²',gr)+'''<p class="note">¹ Последние 38,4. После раскола также проверяется присутствие материала обоих осколков. ² Строгий результат с теми же ядрами в конце после зарегистрированной повторной сборки. Первые четыре колонки включают и тела без раскола.</p>'''
    twin=read('tables/both.csv')
    assert len(twin)==16
    complete=[r for r in twin if r['unbroken_plus']==r['unbroken_minus']=='1']
    def good(r,k):return int(r[k+'_2'])>=12
    c1=sum(good(r,'p_late')and good(r,'m_late') for r in complete)
    c2=sum(good(r,'ends')for r in complete)
    c3=sum(good(r,'both_all')for r in complete)
    info['BOTH']=f'<p>В свободном пространстве в обе стороны удержались целыми <b>{len(complete)} из 16</b> тел. На каждом конце в отдельности два устойчивых ядра найдены у {c1} из этих тел. При требовании совпадения атомных номеров сразу на обоих концах их осталось {c2}. Число тел с той же парой ядер на всех 65 срезах от −153,6 до +153,6 составило {c3}.</p>'
    info['BOTH']+='<details><summary>Размер меньшего ядра по числу общих ГЦК-центров</summary>'+table('Тело|Назад|Вперёд|Оба конца|С центром|Все 65',
        [[r['body']]+[r[k+'_2']for k in ('m_late','p_late','ends','ends_base','both_all')] for r in complete])+'</details>'
    detail=[]
    for g,s in groups:
        for r in pool[g,s]:
            detail.append([mark(r['tag']),r['D'],r['G'],fmt(r['first_D']),fmt(r['first_G']),r['final1'],r['final2'],str(r['late_multi'])+'/9',str(r['core1'])+' / '+str(r['core2'])])
    info['ALL']=table('Система|Расколы¹|Циклы|Первый раскол|Первая сборка|N₁ в конце|N₂|≥2 ориентаций|Ядра',detail)+'<p class="note">¹ Новый раскол засчитывается после завершённой сборки. Указан модуль времени от центрального среза.</p>'
    meet=read('tables/meetings.csv')
    assert len(meet)==sum(r['D']for r in records)
    info['MEET']=table('Система|Время раскола|Осколки|Вместе, максимум|Расстояние|Пар через границу¹',
         [[mark(r['tag']),fmt(r['start']),r['mass1']+' + '+r['mass2'],pct(r['peak_overlap']),fmt(r['final_dist'],1),r['peak_image']or'—']for r in meet])+'<p class="note">¹ Максимум пар из разных исходных осколков, которые взаимодействовали за счёт периодичности, на одном из сохранённых срезов.</p>'
    seam=read('tables/seam.csv')
    def sc(q):
        return ('Основной' if q['series']=='paths' else 'Шаг 0,002')+' · '+mark(q['tag'])
    segment=[q for q in seam if q['series']=='paths']
    assert len(segment)==sum(a['G']for a in records)
    info['LEAD']+=' В периодическом кубе на тех же стартах зафиксировано завершённых циклов — '+str(sum(r['G']for r in box))+'.'
    info['SEAM']=table('Опыт|Распад|Объединение|Пар в начале|В конце|Из них новых|Устойчивые новые',
         [[sc(r),fmt(r['first_D']),fmt(r['first_G']),r['initial_pairs'],r['final_pairs'],r['final_new'],r['persistent_new']]for r in seam])
    info['SEAM']+='<p>Рассмотрены пары с одним атомом из первого осколка и другим из второго. Между ними в момент распада нет контакта. Соседние пары на расстоянии до 1,35σ считаются новыми, если их не было на центральном срезе до разлёта. Последний столбец показывает, сколько из них наблюдалось на всех срезах позднего окна после встречи.</p>'
    extra=[]
    for r in segment:
        a=Z[r['tag']]['res'];band=next(q for q in full[r['tag']]['sweep']if q['radius']==1.48 and q['threshold']==.95)
        extra.append([mark(r['tag']),fmt(a['first_G']),fmt(band['first_G']),fmt(a['retained_time']),a['final1'],str(a['core1'])+' / '+str(a['core2']),r['late_order_not_before']])
    info['SEAM']+=table('Опыт|Связь при 2,30|При 1,48|Вместе, время¹|Атомов|Ядра|Новый порядок²',extra)
    info['SEAM']+='<p class="note">¹ Длительность непрерывной связности по 2,30σ на заключительном участке. ² Число атомов с локальной упаковкой ГЦК или ГПУ на всех поздних срезах после встречи, для которых такой упаковки не было на последнем сохранённом срезе до слияния. Это классификация окружения, нагрев влияет на распознавание.</p>'
    ref=read('tables_refine/cases.csv')
    assert set(a['tag']for a in ref)==set(a['tag']for a in box if a['D'])
    info['SEAM']+='<details><summary>Повтор всех распадов в кубе с половинным шагом</summary>'+table('Ветвь|Расколы / циклы, 0,004|При 0,002|Удержали, 0,002|Ядра, 0,002',
        [[mark(a['tag']),str(Z[a['tag']]['res']['D'])+' / '+str(Z[a['tag']]['res']['G']),a['D']+' / '+a['G'],'да'if int(a['found'])else 'нет',a['core1']+' / '+a['core2']]for a in ref])+'<p>Дополнительная проверка проведена после наблюдения первого слияния. Все ветви с распадом на исходном шаге повторены от того же начального состояния независимо от исхода. Они не добавлены к основному счёту.</p></details>'
    echo=load('echo/summary.json');er=[]
    for length in ['short','long']:
        for sign in 'pm':
            e=echo['3m000_'+sign+'_'+length];r=e['returned']
            er.append([('+'if sign=='p'else'−')+fmt(e['steps']*.004,1),('{:.3g}'.format(r['rms_x'])).replace('.',','),str(r['matched_contacts_t0'])+' / '+str(r['contacts_t0']),pct(r['retained_t0']),r['largest_230']])
    info['ECHO']=table('Начало|Ошибка, σ|Исходные пары|Доля|Вместе',er)
    half=read('tables_half/cases.csv')
    assert len(half)==4
    hrows=[]
    for a in half:
        r=Z[a['tag']]['res']
        hrows.append([mark(a['tag']),str(r['D'])+' / '+str(r['G']),a['D']+' / '+a['G'],r['final1'],a['final1'],str(r['end_orient'])+' / '+a['end_orient']])
    back=read('tables/returning.csv')
    assert set(a['tag']for a in back)==set(a['tag']for a in records if a['G'])
    info['ECHO']+='<h3>Обращение после слияния</h3><p>Все исходные ветви с завершённым циклом отдельно обращены от конечного среза на 153,6 без исправлений. Показаны время первого измеренного расхождения свыше 0,1σ, ошибка в конце относительно центрального среза и доля восстановленных исходных пар. В кубе при измерении ошибки учитывался ближайший образ каждого атома.</p>'
    info['ECHO']+=table('Ветвь|Расколы на возврате|Сборки|Минимум N₁|Ошибка > 0,1σ|Ошибка, σ|Контакты',
        [[mark(r['tag']),r['D'],r['G'],r['min1'],fmt(r['first_over']),fmt(r['end_rms'],3),pct(r['end_retained'])]for r in back])
    controls=[r for r in records if r['group'].endswith('0')]
    sweep=read('tables/sweep.csv');sr=[]
    for g in ['free','box']:
        for rc in [2.3,1.48]:
            for mass in [.90,.95,.99]:
                a=[r for r in sweep if r['group']==g and float(r['radius'])==rc and float(r['threshold'])==mass]
                assert len(a)==32
                sr.append(['Свободно' if g=='free'else 'Куб',fmt(rc),str(round(100*mass))+'%',sum(int(r['D'])>0 for r in a),sum(int(r['G'])for r in a),sum(int(r['found'])for r in a)])
    info['CHECKS']='<p>В четырёх контрольных ветвях 3m000 без толчка зарегистрировано крупных расколов — '+str(sum(r['D'] for r in controls))+'. На 68 траекториях при основном шаге максимальный наблюдаемый дрейф энергии на атом составил '+fmt(max(float(r['dE_N_max'])for r in val),7)+' ε. Энергии и связность на концах проверены независимым расчётом.</p>'
    info['CHECKS']+='<p>У семи траекторий в кубе счётчик переноса и число атомов за гранью по координатам расходились у самой границы. Для этих ветвей выполнен повтор. Все 35 сохранённых состояний каждой ветви совпали побитно. Наблюдавшееся смещение за гранью до переноса не превышало '+fmt(max(float(r['max_overshoot'])for r in val)+0.0001,4)+'σ. Связность вычислена по геометрическим расстояниям между ближайшими образами.</p>'
    info['CHECKS']+='<details><summary>Чувствительность к радиусу и порогу массы</summary>'+table('Геометрия|Радиус|Одно тело|Ветвей с расколом|Циклов|Удержали',sr)+'<p>В каждой строке 32 ветви двух знаков. При 99% дополнительно требовалось меньше 40 атомов во второй компоненте. Сравниваются те же траектории.</p></details>'
    info['CHECKS']+='<details><summary>Шаг 0,004 и контрольный шаг 0,002</summary>'+table('Система|Расколы / циклы, 0,004|При 0,002|N₁, 0,004|N₁, 0,002|Ориентации, 0,004 / 0,002',hrows)+'<p>В контроле начальные состояния совпадают, число шагов в два раза больше. Числа ориентаций указаны на последнем срезе.</p></details>'
    out=(ROOT/'code/view.in').read_text()
    for k,v in info.items():out=out.replace('@@'+k+'@@',v)
    assert '@@'not in out
    (ROOT/'Druse_Stop_906.html').write_text(out)
if __name__=='__main__':gen()
