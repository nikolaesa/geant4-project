from pathlib import Path
from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.shared import Cm, Pt, RGBColor

HERE = Path(__file__).resolve().parent
OUT = HERE / 'Отчёт_сравнение_Geant4_SR-NIEL.docx'
if OUT.exists():
    raise FileExistsError(OUT)
doc=Document()
sec=doc.sections[0]
sec.page_width=Cm(21);sec.page_height=Cm(29.7)
sec.left_margin=Cm(2.2);sec.right_margin=Cm(2);sec.top_margin=Cm(2);sec.bottom_margin=Cm(2)
for name in ['Normal','Title','Heading 1']:
    style=doc.styles[name];style.font.name='Times New Roman';style.font.color.rgb=RGBColor.from_string('000000')
    style._element.get_or_add_rPr().get_or_add_rFonts().set(qn('w:eastAsia'),'Times New Roman')
normal=doc.styles['Normal'];normal.font.size=Pt(12)
normal.paragraph_format.line_spacing=1.1;normal.paragraph_format.space_after=Pt(6)
title=doc.styles['Title'];title.font.size=Pt(17);title.font.bold=True
title.paragraph_format.space_after=Pt(8)
heading=doc.styles['Heading 1'];heading.font.size=Pt(14);heading.font.bold=True
heading.paragraph_format.space_before=Pt(10);heading.paragraph_format.space_after=Pt(4)
for border in title.element.xpath('./w:pPr/w:pBdr/w:bottom'):
    border.set(qn('w:val'),'nil')

def link(p,label,url):
    h=OxmlElement('w:hyperlink');h.set(qn('r:id'),p.part.relate_to(url,RT.HYPERLINK,is_external=True))
    r=OxmlElement('w:r');rp=OxmlElement('w:rPr')
    c=OxmlElement('w:color');c.set(qn('w:val'),'195A9D');rp.append(c)
    u=OxmlElement('w:u');u.set(qn('w:val'),'single');rp.append(u)
    r.append(rp);t=OxmlElement('w:t');t.text=label;r.append(t);h.append(r);p._p.append(h)

def table(head,rows,widths):
    t=doc.add_table(rows=1,cols=len(head));t.style='Table Grid';t.alignment=WD_TABLE_ALIGNMENT.CENTER;t.autofit=False
    for cell,width in zip(t.columns,widths):cell.width=Cm(width)
    for j,value in enumerate(head):t.rows[0].cells[j].text=value
    for row in rows:
        cells=t.add_row().cells
        for j,value in enumerate(row):cells[j].text=value
    t.rows[0]._tr.get_or_add_trPr().append(OxmlElement('w:tblHeader'))
    for ix,row in enumerate(t.rows):
        row._tr.get_or_add_trPr().append(OxmlElement('w:cantSplit'))
        for cell,width in zip(row.cells,widths):
            cell.width=Cm(width);cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
            for p in cell.paragraphs:
                p.alignment=WD_ALIGN_PARAGRAPH.CENTER;p.paragraph_format.space_after=Pt(1);p.paragraph_format.space_before=Pt(1)
                p.paragraph_format.line_spacing=1.0
                for run in p.runs:run.font.name='Times New Roman';run.font.size=Pt(10.5);run.bold=ix==0
    doc.add_paragraph().paragraph_format.space_after=Pt(0)

def picture(path, caption, width):
    p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER;p.paragraph_format.keep_with_next=True
    p.add_run().add_picture(str(path),width=Cm(width))
    p=doc.add_paragraph(caption);p.alignment=WD_ALIGN_PARAGRAPH.CENTER
    for run in p.runs:run.italic=True;run.font.size=Pt(10)

doc.add_paragraph('Отчёт о сравнении расчётов Geant4 и SR-NIEL',style='Title')
p=doc.add_paragraph('Для сравнения была выбрана статья ')
link(p,'«Assessing Proton Radiation Hardness of Antimony Chalcogenide Solar Cells»','https://doi.org/10.1002/solr.202500699')
p.add_run(', посвящённая протонному облучению солнечных элементов на основе халькогенидов сурьмы.')
doc.add_paragraph('В статье исследуются элементы с поглотителями Sb₂S₃ и Sb₂(S,Se)₃. Для нашей работы выбран Sb₂S₃: для него приведены значения неионизирующих потерь энергии и результаты измерения электрических характеристик.')
doc.add_paragraph('Облучение проводилось протонами с энергиями 100 и 300 кэВ. До и после облучения измерялись КПД, плотность тока, напряжение и фактор заполнения солнечного элемента. Для описания воздействия использовалась доза повреждения смещением — DDD.')

doc.add_heading('Что мы рассчитали',level=1)
doc.add_paragraph('Для сравнения со статьёй мы получили коэффициент неионизирующих потерь энергии на основе кулоновского сечения Geant4. Затем рассчитали дозу повреждения:')
p=doc.add_paragraph('DDD = Φ × S(E)');p.alignment=WD_ALIGN_PARAGRAPH.CENTER
doc.add_paragraph('Здесь Φ — количество протонов, падающих на единицу площади, протонов/см²; S(E) — коэффициент неионизирующих потерь при энергии протона E, МэВ·см²/г; DDD — расчётная доза повреждения смещением, МэВ/г.')
doc.add_paragraph('В этом расчёте энергия протонов задавалась фиксированной. Для атомов сурьмы и серы принят одинаковый порог смещения 20 эВ. Это условное значение: статья не подтверждает, что для её расчёта использовался именно такой порог.')

doc.add_heading('Сравнение для Sb₂S₃',level=1)
doc.add_paragraph('В статье приведены коэффициенты SR-NIEL для протонов с энергиями 100 и 300 кэВ. Мы сравнили их с нашими значениями, полученными на основе Geant4.')
table(['Энергия протона','Статья, МэВ·см²/г','Geant4, МэВ·см²/г','Разница'],[['100 кэВ','0,315','0,35064','+11,31%'],['300 кэВ','0,134','0,14111','+5,31%']],[3.6,4.4,4.4,2.4])
doc.add_paragraph('Наши значения выше опубликованных. Для примера при плотности облучения 10¹² протонов/см² получаются следующие дозы:')
table(['Энергия протона','DDD по статье, МэВ/г','DDD по Geant4, МэВ/г'],[['100 кэВ','3,150·10¹¹','3,506·10¹¹'],['300 кэВ','1,340·10¹¹','1,411·10¹¹']],[3.6,5.6,5.6])
doc.add_paragraph('Разница в процентах остаётся той же, поскольку оба коэффициента умножаются на одинаковую плотность облучения.')

doc.add_heading('Сравнение для кремния',level=1)
p=doc.add_paragraph('На ');link(p,'сайте SR-NIEL','https://www.sr-niel.org/index.php/sr-niel-for-gras-geant4-mulassis-spenvis/sr-niel-and-geant4-for-protons-and-ions')
p.add_run(' также представлено сравнение SR-NIEL и Geant4 для протонов в кремнии. Это сравнение расчётных моделей, а не отдельный лабораторный эксперимент.')
doc.add_paragraph('Мы выполнили собственное сравнение для кремния. В обоих подходах рассматривался только кулоновский вклад, а порог смещения составлял 21 эВ.')
table(['Энергия протона','SR-NIEL, МэВ·см²/г','Geant4, МэВ·см²/г','Разница'],[
['0,1 МэВ','0,47980','0,50369','+4,98%'],['0,3 МэВ','0,19036','0,19168','+0,69%'],['1 МэВ','0,06344','0,06391','+0,73%'],['5 МэВ','0,01383','0,01394','+0,77%'],['10 МэВ','0,007090','0,007146','+0,79%'],['50 МэВ','0,001534','0,001546','+0,82%'],['100 МэВ','0,0008271','0,0008340','+0,83%']],[3.6,4.4,4.4,2.4])
doc.add_paragraph('Для выбранных точек от 0,3 до 100 МэВ разница составила менее 1%. При 0,1 МэВ она составила около 5%.')
doc.add_paragraph('На сайте SR-NIEL сравнивали в том числе прохождение протонов через слой кремния. Наша таблица получена иначе: мы сравнили коэффициенты при фиксированной энергии, без моделирования пролёта через слой. Поэтому её нельзя называть точным повторением транспортного расчёта на сайте.')

doc.add_heading('Отдельно о расчёте слоёв',level=1)
doc.add_paragraph('Ранее мы также моделировали прохождение протонов через структуру Au → Spiro-OMeTAD → Sb₂S₃ → CdS → FTO. В этом расчёте учитывалось изменение энергии частиц при прохождении через слои.')
doc.add_paragraph('Для поглотителя Sb₂S₃ получен средний транспортный показатель 2,17451 МэВ·см²/г при 100 кэВ и 0,28965 МэВ·см²/г при 300 кэВ. Эти значения нельзя напрямую подставлять в таблицу DDD выше: они получены по зарегистрированному энерговыделению в многослойной структуре, тогда как коэффициенты DDD рассчитывались при фиксированной энергии протона.')

doc.add_heading('Вывод',level=1)
doc.add_paragraph('Расчёт на основе сечения Geant4 дал для Sb₂S₃ значения, отличающиеся от приведённых в статье на 11,31% при 100 кэВ и 5,31% при 300 кэВ. Проверка на кремнии показала близкое согласование с SR-NIEL для выбранных энергий, особенно от 0,3 МэВ и выше.')
doc.add_paragraph('Это показывает, что наш подход можно использовать для сопоставления расчётных коэффициентов. При этом согласие на кремнии само по себе не доказывает точность результата для Sb₂S₃: для него остаётся важным выбранный порог смещения. Электрические характеристики в статье являются измерениями, а не результатами расчёта Geant4.')

doc.add_heading('Скриншоты SR-NIEL',level=1)
doc.add_paragraph('Ниже приведены настройки калькулятора и полученная зависимость для Sb₂S₃. Режим — только кулоновское взаимодействие, порог для Sb и S — 20 эВ. На графике присутствует и область существенно ниже 50 кэВ, которая в основном сравнении выше не использовалась.')
picture(Path('/tmp/codex-clipboard-996c68d1-0753-4048-96ab-4561e8dfa73f.png'),'Параметры расчёта Sb₂S₃ в калькуляторе SR-NIEL.',9.8)
picture(Path('/tmp/codex-clipboard-23b21d44-569b-4ac9-8d3c-94955354158b.png'),'Зависимость коэффициента NIEL от энергии протона в SR-NIEL.',13.5)
doc.core_properties.author=''
doc.core_properties.title='Отчёт о сравнении расчётов Geant4 и SR-NIEL'
doc.save(OUT)
print(OUT)
