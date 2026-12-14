from docx import Document
from docx.shared import Pt,Inches,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from pathlib import Path
import re
root=Path("docs/resultados-2025/stage12e")
d=Document()
section=d.sections[0]
section.page_height=Inches(11)
section.page_width=Inches(8.5)
section.top_margin=section.bottom_margin=section.left_margin=section.right_margin=Inches(1)
for name,size in [('Normal',12),('Heading 1',15),('Heading 2',13),('Title',18),('Footer',10)]:
 s=d.styles[name]
 s.font.name='Times New Roman'
 s.font.size=Pt(size)
 s.font.bold=name in ('Heading 1','Heading 2','Title')
 s.font.color.rgb=RGBColor(0,0,0)
 for k in ['asciiTheme','hAnsiTheme','cstheme','eastAsiaTheme']:
  s.element.rPr.rFonts.attrib.pop(qn('w:'+k),None)
 for b in s.element.xpath('./w:pPr/w:pBdr'):
  b.getparent().remove(b)
 fmt=s.paragraph_format
 fmt.space_before=Pt(8 if name.startswith('Heading') else 0)
 fmt.space_after=Pt(6)
 fmt.line_spacing=1.1
p=section.footer.paragraphs[0]
p.alignment=1
field=OxmlElement('w:fldSimple')
field.set(qn('w:instr'),'PAGE')
p._p.append(field)
def text(p,v,size=None,italic=False,bold=False):
 r=p.add_run(v)
 if size:r.font.size=Pt(size)
 r.italic=italic
 r.bold=bold
 return p
start=refs=False
for line in (root/'article_06.md').read_text(encoding='utf8').splitlines():
 if not line:continue
 if line.startswith('<!--'):
  start=True
 elif line.startswith('#'):
  name,v=line.split(' ',1)
  p=d.add_paragraph(v,style={'#':'Title','##':'Heading 1','###':'Heading 2'}[name])
  if start:
   p.paragraph_format.page_break_before=True
   start=False
  refs=v.startswith('References')
 elif line.startswith('!'):
  p=d.add_paragraph()
  p.paragraph_format.keep_with_next=True
  p.alignment=1
  p.add_run().add_picture(str(root/re.search(r'\((.*?)\)',line)[1]),width=Inches(6.42))
 elif line.startswith('|'):
  if '---' in line:continue
  if '2025 sector' in line:
   tbl=d.add_table(0,5)
   tbl.autofit=False
   widths=[1.13,1.12,1.,1.67,1.58]
   for col,w in zip(tbl.columns,widths):col.width=Inches(w)
  row=tbl.add_row()
  first=len(tbl.rows)==1
  if first:row._tr.get_or_add_trPr().append(OxmlElement('w:tblHeader'))
  for j,(cell,v,w) in enumerate(zip(row.cells,line.strip('|').split('|'),widths)):
   cell.width=Inches(w)
   p=cell.paragraphs[0]
   p.alignment=2 if j else 0
   p.paragraph_format.space_before=Pt(3)
   p.paragraph_format.space_after=Pt(3)
   p.paragraph_format.keep_with_next=True
   text(p,v.strip(),10,bold=first)
   bg=OxmlElement('w:shd')
   bg.set(qn('w:fill'),'D6E3E7' if first else ('F1F5F6' if len(tbl.rows)==2 else 'FAFAFA'))
   cell._tc.get_or_add_tcPr().append(bg)
 elif line.startswith('*'):
  text(d.add_paragraph(),line.strip('*'),10.5,True)
 else:
  p=text(d.add_paragraph(),line,10 if refs else 12)
  if refs:
   p.paragraph_format.space_after=Pt(4)
   p.paragraph_format.line_spacing=1
   p.paragraph_format.keep_together=True
d.core_properties.author=''
d.core_properties.last_modified_by=''
d.core_properties.title='Greenness and daytime surface temperature in Maputo, Mozambique'
d.core_properties.comments=''
d.save(root/'article_06.docx')
