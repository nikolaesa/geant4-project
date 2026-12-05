from __future__ import annotations

import copy
import csv
import math
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
from docx import Document
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.shared import Cm, Pt
from docx.text.paragraph import Paragraph

HERE = Path(__file__).resolve().parent
OLD = Path('/home/nikolaesa/Документы/Adhikari_Sb2S3_2026-12-01.Vhz0gs3v')
TEMPLATE = OLD / 'Статья_Sb2S3_протонное_облучение.docx'
OUT = HERE / 'Статья_Sb2S3_Geant4_итог.docx'
if OUT.exists():
    raise FileExistsError(OUT)
with (OLD / 'experimental_derived.csv').open(encoding='utf-8', newline='') as f:
    data = list(csv.DictReader(f))
assert len(data) == 8

# Two-dimensional presentation of measured ratios, with new Geant4-based x coordinates.
im = Image.new('RGB', (1800, 1450), 'white')
dr = ImageDraw.Draw(im)
font_path = '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'
bold_path = '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'
font = ImageFont.truetype(font_path, 26)
small = ImageFont.truetype(font_path, 23)
bold = ImageFont.truetype(bold_path, 29)
colours = {0.1:'#215e9b', 0.3:'#b15c12'}
panels = [('КПД', 'pce_ratio_of_means'), ('Плотность тока короткого замыкания', 'jsc_ratio_of_means'),
          ('Напряжение холостого хода', 'voc_ratio_of_means'), ('Фактор заполнения', 'ff_ratio_of_means')]
for idx,(title,key) in enumerate(panels):
    x0 = 95 + (idx % 2)*865
    y0 = 80 + (idx // 2)*650
    left, top, width, height = x0+105, y0+75, 670, 465
    dr.text((x0+105,y0+16), title, font=bold, fill='black')
    for j in range(6):
        y = top + height - (j*.2/1.1)*height
        dr.line((left,y,left+width,y),fill='#dddddd',width=2)
        dr.text((left-60,y-15), f'{j*.2:.1f}',font=small,fill='black')
    for j in range(5):
        x = left + j*width/4
        dr.line((x,top,x,top+height),fill='#dddddd',width=2)
        dr.text((x-25,top+height+13), f'10{str(10+j).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))}',font=small,fill='black')
    dr.rectangle((left,top,left+width,top+height),outline='#333333',width=3)
    for row in data:
        e=float(row['energy_MeV'])
        dose=float(row['fluence_cm2'])*({0.1:0.350638838427,0.3:0.141111509929}[e])
        x=left+(math.log10(dose)-10)*width/4
        y=top+height*(1-float(row[key])/1.1)
        if e == 0.1: dr.ellipse((x-10,y-10,x+10,y+10),fill=colours[e])
        else: dr.rectangle((x-9,y-9,x+9,y+9),fill=colours[e])
    dr.text((left+115, top+height+48),'DDD Geant4, МэВ/г',font=font,fill='black')
    dr.text((x0+3,top+height/2-12),'R',font=font,fill='black')
dr.ellipse((540,1380,560,1400),fill=colours[0.1]); dr.text((570,1375),'100 кэВ',font=font,fill='black')
dr.rectangle((940,1380,960,1400),fill=colours[0.3]); dr.text((970,1375),'300 кэВ',font=font,fill='black')
plot=HERE/'experimental_vs_ddd_geant4.png'
im.save(plot)

doc=Document(TEMPLATE)
ps=doc.paragraphs
replacements={
 10:'Аннотация. Рассмотрено протонное облучение солнечного элемента с поглотителем Sb₂S₃ по условиям работы Adhikari и соавторов. Для протонов с энергиями 100 и 300 кэВ рассчитан коэффициент неионизирующих потерь на основе кулоновского сечения Geant4 и оценена доза повреждения смещением. Результаты сопоставлены с коэффициентами SR-NIEL, опубликованными авторами. Сравнение на кремнии при энергиях 0,1–100 МэВ показало расхождение 0,69–4,98 %. Построены зависимости четырёх экспериментальных электрических характеристик от рассчитанной дозы. Отдельно рассмотрен транспорт в пятислойной структуре.',
 11:'Ключевые слова: солнечные элементы, сульфид сурьмы, протонное облучение, Geant4, неионизирующие потери энергии, доза повреждения смещением.',
 18:'Abstract. Proton irradiation of an Sb₂S₃ solar cell is considered using the experimental conditions reported by Adhikari et al. The non-ionizing energy-loss coefficient is calculated for 100 and 300 keV protons using the Geant4 Coulomb cross section, and the displacement damage dose is evaluated. The results are compared with the published SR-NIEL coefficients. A silicon comparison over 0.1–100 MeV gives differences of 0.69–4.98%. Four published photovoltaic characteristics are plotted against the calculated dose. Proton transport in a five-layer structure is discussed separately.',
 19:'Keywords: antimony sulfide, solar cells, proton irradiation, Geant4, non-ionizing energy loss, displacement damage dose.'}
for i, value in replacements.items():
    assert len(ps[i].runs)==1
    ps[i].runs[0].text=value
prototypes={'body':copy.deepcopy(ps[21]._p), 'heading':copy.deepcopy(ps[24]._p),
            'sub':copy.deepcopy(ps[25]._p), 'caption':copy.deepcopy(ps[28]._p),
            'formula':copy.deepcopy(ps[34]._p), 'reference':copy.deepcopy(ps[-1]._p)}
body=doc._element.body
child=ps[20]._p.getnext()
while child is not None and child.tag!='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}sectPr':
    nxt=child.getnext();body.remove(child);child=nxt

def para(text='',kind='body'):
    el=copy.deepcopy(prototypes[kind]); p=Paragraph(el,doc._body)
    # Formula prototypes contain an old equation: remove it when used as a canvas.
    for eq in p._p.xpath('./m:oMath | ./m:oMathPara'):
        eq.getparent().remove(eq)
    for run in list(p.runs)[1:]:run._element.getparent().remove(run._element)
    if p.runs:p.runs[0].text=text
    else:p.add_run(text)
    if kind in ('heading','sub'):p.paragraph_format.keep_with_next=True
    if kind=='caption':p.paragraph_format.keep_with_next=text.startswith('Таблица')
    body.insert(len(body)-1,el)
    return p

def table(headers, rows, font_size=9.5):
    t=doc.add_table(rows=1,cols=len(headers)); t.style='Table Grid';t.alignment=WD_TABLE_ALIGNMENT.CENTER
    for i,v in enumerate(headers):t.rows[0].cells[i].text=str(v)
    for row in rows:
        cells=t.add_row().cells
        for i,v in enumerate(row):cells[i].text=str(v)
    hdr=t.rows[0]._tr.get_or_add_trPr();hdr.append(OxmlElement('w:tblHeader'))
    for ri,row in enumerate(t.rows):
        row._tr.get_or_add_trPr().append(OxmlElement('w:cantSplit'))
        for cell in row.cells:
            cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
            for p in cell.paragraphs:
                p.alignment=WD_ALIGN_PARAGRAPH.CENTER;p.paragraph_format.line_spacing=1.0
                p.paragraph_format.space_before=Pt(0);p.paragraph_format.space_after=Pt(0)
                p.paragraph_format.first_line_indent=Cm(0)
                for r in p.runs:r.font.name='Times New Roman';r.font.size=Pt(font_size);r.bold=ri==0
    return t

def fig(file, caption, width):
    p=para('',kind='caption');p.paragraph_format.keep_with_next=True;p.alignment=WD_ALIGN_PARAGRAPH.CENTER
    p.runs[0].add_picture(str(file),width=Cm(width));para(caption,'caption')

def mr(value):
    el=OxmlElement('m:r');t=OxmlElement('m:t');t.text=value;el.append(t);return el
def sub(base,index):
    el=OxmlElement('m:sSub');a=OxmlElement('m:e');a.append(mr(base));b=OxmlElement('m:sub');b.append(mr(index));el.append(a);el.append(b);return el
def frac(num,den):
    el=OxmlElement('m:f');a=OxmlElement('m:num');b=OxmlElement('m:den');a.append(num);b.append(den);el.append(a);el.append(b);return el
def group(elements):
    el=OxmlElement('m:box');a=OxmlElement('m:e')
    for item in elements:a.append(item)
    el.append(a);return el
def nary(symbol, low, high, content):
    el=OxmlElement('m:nary');pr=OxmlElement('m:naryPr');ch=OxmlElement('m:chr')
    ns='{http://schemas.openxmlformats.org/officeDocument/2006/math}'
    ch.set(ns+'val',symbol);pr.append(ch)
    if not high:
        hide=OxmlElement('m:supHide');hide.set(ns+'val','1');pr.append(hide)
    el.append(pr)
    a=OxmlElement('m:sub');a.append(mr(low));b=OxmlElement('m:sup');b.append(mr(high));c=OxmlElement('m:e')
    for item in content:c.append(item)
    el.append(a);el.append(b);el.append(c);return el
def eq(elements,num):
    p=para('','formula');p.alignment=WD_ALIGN_PARAGRAPH.CENTER;math_el=OxmlElement('m:oMath')
    for e in elements:math_el.append(e)
    p._p.append(math_el);p.add_run('       ('+str(num)+')')

para('Радиационные воздействия изменяют характеристики материалов солнечных элементов и влияют на работу фотоэлектрических устройств в космосе. Протонное облучение приводит к передаче энергии атомам материала, часть которой расходуется на смещение атомов из их положений. Для количественного описания такого воздействия применяют неионизирующие потери энергии и дозу повреждения смещением [1–3].')
para('Adhikari и соавторы [1] исследовали солнечные элементы на основе сульфида сурьмы Sb₂S₃ при облучении протонами с энергиями 100 и 300 кэВ. Авторы измерили электрические характеристики до и после облучения, исследовали взаимодействие протонов с устройством с помощью SRIM и использовали SR-NIEL для расчёта дозы повреждения смещением.')
para('Цель настоящей работы — рассчитать с помощью Geant4 кулоновский вклад в дозу повреждения для Sb₂S₃ и сопоставить его с опубликованными значениями, а также представить экспериментальные характеристики устройства в зависимости от рассчитанной дозы. Отдельно проверяется согласование вычислительного подхода с SR-NIEL на кремнии.')

para('Материалы и методы','heading');para('Исходные данные','sub')
para('В исследовании [1] устройство включало слои FTO, CdS, Sb₂S₃, Spiro-OMeTAD и Au, изготовленные на стеклянной подложке; облучение выполнялось со стороны плёнки. Для Sb₂S₃ указана толщина 500 нм, для CdS — около 50 нм, для Au — 80 нм. Плотности конкретных плёнок и толщины Spiro-OMeTAD и FTO в статье не приведены.')
para('При отдельном транспортном расчёте проекта использована пятислойная структура в порядке падения протонов: Au / Spiro-OMeTAD / Sb₂S₃ / CdS / FTO; отдельные слои стекла и SnO₂ в ней не задавались. Параметры этого расчёта представлены в табл. 1. Толщины Spiro-OMeTAD и FTO и значения плотностей являются принятыми параметрами модели, а не измерениями образцов [1].')
para('Таблица 1. Параметры пятислойной транспортной модели','caption')
table(['Слой','Толщина, нм','Плотность, г/см³','Источник толщины'],[['Au','80','19,32','[1]'],['Spiro-OMeTAD','120','1,02','допущение'],['Sb₂S₃','500','4,64','[1]'],['CdS','50','4,82','[1]'],['FTO','500','6,95','допущение']])
para('Для каждой энергии в транспортном расчёте использованы пять независимых прогонов по 100 000 протонов, Geant4 11.4.2 и QGSP_BIC_AllHP; максимальный шаг и параметр образования вторичных частиц составляли 1 нм. Исследованные в [1] поверхностные плотности облучения Φ равны 10¹¹, 10¹², 10¹³ и 10¹⁴ протонов/см²; Φ показывает число частиц, падающих на единицу площади.')

para('Расчёт дозы повреждения смещением','sub')
para('Расчёт коэффициента NIEL для сопоставления с [1] выполнен отдельно от транспортного расчёта. Для заданной энергии протона сечение упругого кулоновского рассеяния на ядрах Sb и S получено с помощью класса G4IonCoulombCrossSection. Для энергии атома отдачи использована двухчастичная кинематика, а доля энергии, приходящаяся на смещения, оценена отдельной аппроксимацией Линдхарда [2, 3].')
para('Массовый коэффициент неионизирующих потерь S(E) для состава Sb₂S₃ рассчитан по выражению:')
integrand=[mr('T '),sub('L','i'),mr('(T) '),frac(group([sub('dσ','i'),mr('(E,T)')]),mr('dT')),mr(' dT')]
integral=nary('∫','Ed,i','Tmax,i',integrand)
summation=nary('∑','i = Sb,S','',[sub('n','i'),integral])
denominator=group([mr('2'),sub('A','Sb'),mr(' + 3'),sub('A','S')])
eq([mr('S(E) = '),frac(sub('N','A'),denominator),summation],1)
para('Здесь E — энергия протона; Nₐ — постоянная Авогадро; Aᵢ — молярная масса элемента i; nᵢ — число атомов элемента в формульной единице (nSb = 2, nS = 3); T — энергия атома отдачи; Tₘₐₓ,ᵢ — максимально возможная энергия отдачи; E_d,i — принятый порог смещения; Lᵢ(T) — доля энергии отдачи, отнесённая к смещениям; dσᵢ/dT — дифференциальное сечение передачи энергии. Размерность S — МэВ·см²/г.')
para('Для обоих элементов в основном сравнении условно принят порог смещения 20 эВ; это расчётное допущение, а не измеренный порог плёнки и не подтверждённая настройка авторов [1]. Массовый коэффициент для соединения получен суммированием вкладов элементов. Интегрирование выполнялось при фиксированной энергии; толщины и плотности слоёв в формулу (1) не входят.')
para('Доза повреждения смещением D определяется через коэффициент S и поверхностную плотность облучения Φ:')
eq([mr('D = Φ · S(E)')],2)
para('Здесь D выражена в МэВ/г, Φ — в протонах/см². Для одной и той же энергии линейный пересчёт задаёт дозу при выбранной Φ. В [1] опубликованы коэффициенты 0,315 и 0,134 МэВ·см²/г при 100 и 300 кэВ соответственно. При сопоставлении экспериментальные значения характеристик взяты из работы [1], а не рассчитаны Geant4.')

para('Контрольный расчёт для кремния','sub')
para('Сопоставление на кремнии выполнено для протонов с энергиями 0,1–100 МэВ при пороге 21 эВ. В SR-NIEL выбран режим только кулоновского взаимодействия [2], аналогично отдельному расчёту на сечении Geant4. Сравниваются коэффициенты при фиксированной энергии, без моделирования прохождения частицы через слой. Одинаковая физическая основа двух подходов позволяет проверить их согласованность, но не делает сравнение независимым экспериментальным измерением.')

para('Результаты','heading');para('Сравнение с SR-NIEL для кремния','sub')
para('Результаты контрольного расчёта приведены в табл. 2. Разница рассчитана относительно значений SR-NIEL: положительный знак означает большее значение Geant4. Из двух численных методов интегрирования получены согласующиеся результаты; их близость характеризует вычисление интеграла, а не полную физическую погрешность.')
para('Таблица 2. Кулоновский коэффициент NIEL для протонов в кремнии при пороге 21 эВ','caption')
table(['Энергия, МэВ','SR-NIEL, МэВ·см²/г','Geant4, МэВ·см²/г','Разница, %'],[
['0,1','0,47980','0,50369','+4,98'],['0,3','0,19036','0,19168','+0,69'],['1','0,06344','0,06391','+0,73'],['5','0,01383','0,01394','+0,77'],['10','0,007090','0,007146','+0,79'],['50','0,001534','0,001546','+0,82'],['100','0,0008271','0,0008340','+0,83']])
para('При 0,3–100 МэВ значения отличаются на 0,69–0,83 %, при 0,1 МэВ — на 4,98 %. Сравнение относится только к кулоновскому вкладу; это не оценка полной дозы от всех процессов при высоких энергиях.')

para('Коэффициент и доза для Sb₂S₃','sub')
para('Для Sb₂S₃ на рис. 1 приведены настройки калькулятора SR-NIEL: протоны, режим только кулоновского взаимодействия, состав Sb₂S₃ и условные пороги 20 эВ. На рис. 2 показана полученная зависимость коэффициента от энергии. Точки диапазона существенно ниже 50 кэВ приведены как вывод калькулятора и в основном сравнении не используются.')
fig(Path('/tmp/codex-clipboard-996c68d1-0753-4048-96ab-4561e8dfa73f.png'),'Рис. 1. Параметры расчёта Sb₂S₃ в калькуляторе SR-NIEL [2].',10.0)
fig(Path('/tmp/codex-clipboard-23b21d44-569b-4ac9-8d3c-94955354158b.png'),'Рис. 2. Зависимость коэффициента NIEL для Sb₂S₃ от энергии протона, полученная в SR-NIEL [2].',14.2)
para('При выбранном пороге расчёт на Geant4 даёт 0,35064 и 0,14111 МэВ·см²/г для 100 и 300 кэВ. Таблица 3 сопоставляет эти значения с опубликованными коэффициентами [1] и показывает пересчёт на Φ = 10¹² протонов/см².')
para('Таблица 3. Сравнение расчётной DDD и опубликованных значений для Sb₂S₃','caption')
table(['Энергия, кэВ','S авторов, МэВ·см²/г','S Geant4, МэВ·см²/г','DDD авторов, МэВ/г','DDD Geant4, МэВ/г','Разница, %'],[
['100','0,315','0,35064','3,150·10¹¹','3,506·10¹¹','+11,31'],['300','0,134','0,14111','1,340·10¹¹','1,411·10¹¹','+5,31']],8.6)
para('При одинаковой Φ расчётная разница составляет 11,31 % и 5,31 % относительно округлённых коэффициентов [1]. Эти величины описывают расхождение выбранных расчётных подходов, а не погрешность относительно измеренной дозы. Для иллюстрации влияния порога при 100 кэВ значения S при 10, 20 и 40 эВ составляют соответственно 0,38818; 0,35064 и 0,30879 МэВ·см²/г.')
para('Отдельное моделирование пятислойной структуры дало для Sb₂S₃ средний транспортный показатель 2,17451 и 0,28965 МэВ·см²/г при 100 и 300 кэВ соответственно. Он рассчитан из энергии, зарегистрированной в поглотителе на траекториях частиц, и не равен автоматически пороговому коэффициенту S из формулы (1): геометрия, изменение энергии частиц и определение учитываемой энергии различаются.')

para('Экспериментальные электрические характеристики','sub')
para('Для сопоставления с экспериментом рассчитано отношение Rₓ среднего значения характеристики после облучения к среднему значению до облучения:')
eq([sub('R','X'),mr(' = '),frac(sub('X','после'),sub('X','до'))],3)
para('Здесь X — КПД, плотность тока короткого замыкания, напряжение холостого хода или фактор заполнения. Исходные средние значения получены из таблиц S1 и S2 работы [1]. Отношение средних не обязательно совпадает со средним отдельных отношений устройств.')
para('Таблица 4. Опубликованные средние КПД и отношение после/до [1]','caption')
def dec(x,n=3):return f'{float(x):.{n}f}'.replace('.',',')
fl={1e11:'10¹¹',1e12:'10¹²',1e13:'10¹³',1e14:'10¹⁴'}
table(['Энергия, кэВ','Φ, протонов/см²','КПД до, %','КПД после, %','Отношение'],[[str(round(float(r['energy_MeV'])*1000)),fl[float(r['fluence_cm2'])],dec(r['pce_before'],2),dec(r['pce_after'],2),dec(r['pce_ratio_of_means'])] for r in data])
fig(plot,'Рис. 3. Отношения опубликованных средних электрических характеристик [1] в зависимости от дозы, рассчитанной по формуле (2) с коэффициентом Geant4.',15.2)
para('По вертикали на рис. 3 использованы опубликованные экспериментальные данные, а горизонтальная координата пересчитана с применением коэффициентов Geant4. Например, при 100 кэВ и Φ = 10¹⁴ протонов/см² отношение средних КПД составляет 0,078; при 300 кэВ и той же плотности облучения — 0,302. Geant4 в данном расчёте не вычислял электрические характеристики устройства.')

para('Обсуждение результатов','heading')
para('Полученные результаты показывают возможность применения кулоновского сечения Geant4 для оценки коэффициента NIEL и сопоставления с опубликованными данными. Согласие на кремнии служит проверкой согласованности расчётных подходов, однако не устанавливает их абсолютную точность для Sb₂S₃. Для последнего заметно влияние выбранного порога смещения и модели распределения энергии атома отдачи.')
para('В пересчёте по формуле (2) энергия протона считается фиксированной: влияние верхних слоёв устройства на энергию в поглотителе не входит в эту оценку. При транспортном моделировании такое изменение энергии учитывается, но зарегистрированное неионизирующее энерговыделение не следует отождествлять с DDD только на основании совпадения единиц. Для более полного сопоставления представляют интерес уточнение параметров плёнок, сравнение физических моделей и привлечение дополнительных экспериментальных зависимостей [1].')
para('При 300 кэВ опубликованные отношения средних характеристик при разных плотностях облучения немонотонны. Авторы [1] обсуждают вклад разброса образцов и возможного восстановления. Совместное использование расчётной дозы и измеренных характеристик позволяет исследовать их связь, но представленные точки не являются самостоятельным доказательством универсальной зависимости КПД от DDD.')

para('Заключение','heading')
para('Выполнен расчёт кулоновского коэффициента неионизирующих потерь и дозы повреждения смещением для Sb₂S₃ при энергиях протонов 100 и 300 кэВ. При условном пороге 20 эВ получены коэффициенты 0,35064 и 0,14111 МэВ·см²/г; отличия от опубликованных значений составили 11,31 и 5,31 %.')
para('Контрольное сравнение с SR-NIEL для кремния при 0,1–100 МэВ дало расхождение от 0,69 до 4,98 %. Опубликованные характеристики КПД, тока, напряжения и фактора заполнения представлены в зависимости от рассчитанной дозы, что позволяет сопоставить расчётную характеристику воздействия с результатами протонных испытаний.')
para('Список литературы','heading')
for ref in [
 '[1] Adhikari A., Karade V. C., Lambright S. et al. Assessing Proton Radiation Hardness of Antimony Chalcogenide Solar Cells. Solar RRL. 2025. DOI: 10.1002/solr.202500699. Основная статья и дополнительные материалы, табл. S1, S2.',
 '[2] SR-NIEL. Protons & Ions NIEL Calculator. Версия 12.0. https://www.sr-niel.org/index.php/sr-niel-web-calculators/niel-calculator-for-electrons-protons-and-ions/protons-ions-niel-calculator (дата обращения: 03.12.2026).',
 '[3] Geant4 Collaboration. Physics Reference Manual. Single Scattering, Screened Coulomb Potential and NIEL. https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/electromagnetic/elastic_scattering/ion_coulomb.html (дата обращения: 03.12.2026).',
 '[4] Agostinelli S. et al. Geant4 — a simulation toolkit. Nuclear Instruments and Methods in Physics Research A. 2003. Vol. 506. P. 250–303. DOI: 10.1016/S0168-9002(03)01368-8.'
]:para(ref,'reference')
doc.core_properties.title='Моделирование протонного облучения солнечного элемента на основе Sb₂S₃'
doc.save(OUT)
print(OUT)
