#!/usr/bin/env python3
"""Build the author working documents from the reviewed Markdown sources.

Requires python-docx. This is a formatter; it does not perform new analyses.
"""
from pathlib import Path
import re

from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT

ROOT=Path(__file__).resolve().parents[1]

def normalise(s):
    return s.replace('\u2011','-').replace('\u2013','-').replace('\u2014','-')

def make_doc(label):
    d=Document()
    sec=d.sections[0]
    sec.page_width=Inches(8.5);sec.page_height=Inches(11)
    sec.top_margin=sec.bottom_margin=sec.left_margin=sec.right_margin=Inches(1)
    sec.header_distance=sec.footer_distance=Inches(.45)
    for name in ['Normal','Title','Heading 1','Heading 2','Heading 3','List Bullet','List Number','Footer','Header','Caption']:
        st=d.styles[name];st.font.name='Times New Roman';st.font.color.rgb=RGBColor(0,0,0)
        rpr=st.element.get_or_add_rPr();rf=rpr.find(qn('w:rFonts'))
        if rf is not None:
            for key in ['asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme']:
                rf.attrib.pop(qn('w:'+key),None)
            for key in ['ascii','hAnsi','eastAsia','cs']:rf.set(qn('w:'+key),'Times New Roman')
    st=d.styles['Normal'];st.font.size=Pt(12)
    st.paragraph_format.line_spacing=1.1;st.paragraph_format.space_after=Pt(6)
    st.paragraph_format.widow_control=True
    for name,size in [('Title',18),('Heading 1',15),('Heading 2',12),('Heading 3',12)]:
        st=d.styles[name];st.font.size=Pt(size);st.font.bold=name!='Title'
        st.paragraph_format.space_before=Pt(12 if name=='Heading 1' else 6)
        st.paragraph_format.space_after=Pt(6);st.paragraph_format.keep_with_next=True
    for b in d.styles['Title'].element.xpath('./w:pPr/w:pBdr/w:bottom'):b.set(qn('w:val'),'nil')
    for name in ['Footer','Header']:d.styles[name].font.size=Pt(9)
    p=sec.footer.paragraphs[0]
    p.add_run(label+'   ')
    tab=OxmlElement('w:ptab')
    for k,v in [('alignment','right'),('relativeTo','margin'),('leader','none')]:tab.set(qn('w:'+k),v)
    p.add_run()._r.append(tab)
    fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');p._p.append(fld)
    d.core_properties.author='Amit Pande'
    d.core_properties.subject='Author working revision of the Sleeping Beauty PIP manuscript'
    return d

def hyperlink(p,label,url):
    rid=p.part.relate_to(url,RT.HYPERLINK,is_external=True)
    h=OxmlElement('w:hyperlink');h.set(qn('r:id'),rid)
    r=OxmlElement('w:r');rp=OxmlElement('w:rPr')
    f=OxmlElement('w:rFonts');f.set(qn('w:ascii'),'Times New Roman');f.set(qn('w:hAnsi'),'Times New Roman');rp.append(f)
    c=OxmlElement('w:color');c.set(qn('w:val'),'1F4E79');rp.append(c)
    u=OxmlElement('w:u');u.set(qn('w:val'),'single');rp.append(u)
    r.append(rp);t=OxmlElement('w:t');t.text=label;r.append(t);h.append(r);p._p.append(h)

def inline(p,text):
    text=normalise(text)
    pattern=re.compile(r'(\*\*[^*]+\*\*|`[^`]+`|\[[^\]]+\]\(https?://[^)]+\))')
    for part in pattern.split(text):
        if not part:continue
        if part.startswith('**') and part.endswith('**'):p.add_run(part[2:-2]).bold=True
        elif part.startswith('`') and part.endswith('`'):p.add_run(part[1:-1])
        elif re.fullmatch(r'\[[^\]]+\]\(https?://[^)]+\)',part):
            m=re.match(r'\[([^\]]+)\]\((.+)\)',part);hyperlink(p,m[1],m[2])
        else:p.add_run(part)

def from_markdown(src,dst,label):
    d=make_doc(label)
    blocks=re.split(r'\n\s*\n',(ROOT/src).read_text().strip())
    for block in blocks:
        lines=block.splitlines()
        if lines[0].startswith('# '):
            p=d.add_paragraph(style='Title');inline(p,lines[0][2:]);d.core_properties.title=lines[0][2:]
        elif lines[0].startswith('## '):
            p=d.add_paragraph(style='Heading 1');inline(p,lines[0][3:])
        elif lines[0].startswith('### '):
            p=d.add_paragraph(style='Heading 2');inline(p,lines[0][4:])
        elif re.match(r'^\d+\. ',lines[0]) or lines[0].startswith('- '):
            for line in lines:
                if not line.strip():continue
                numbered=bool(re.match(r'^\d+\. ',line))
                p=d.add_paragraph(style='List Number' if numbered else 'List Bullet')
                inline(p,re.sub(r'^(?:\d+\.|-)\s+','',line))
        else:
            p=d.add_paragraph();inline(p,' '.join(lines))
            if block.startswith('Evidence:') or re.match(r'^\[\d+\]',block):
                p.paragraph_format.line_spacing=1.0
                for r in p.runs:r.font.size=Pt(10)
    d.save(ROOT/dst)

from_markdown('rebuttal_working_revision.md','SB_PIP_Rebuttal_Working_Revision_2026-12-09.docx','SB PIP working rebuttal - 9 December 2026')
from_markdown('evidence_reconciliation.md','SB_PIP_Evidence_Reconciliation_2026-12-09.docx','SB PIP evidence reconciliation - 9 December 2026')

# A five-page visual companion with full source-qualified legends.
d=make_doc('SB PIP checked figures - 9 December 2026')
legend=(ROOT/'Figure_legends_checked.md').read_text()
sections=re.split(r'^## ',legend,flags=re.M)[1:]
titles=['Predicted interface-energy summary','Prediction-confidence summaries','Annotation overlap','Descriptive alignment columns','Exploratory binding-energy association']
for i,section in enumerate(sections):
    if i:d.add_page_break()
    lines=section.strip().splitlines();stem=lines[0].strip();caption=' '.join(x for x in lines[1:] if x.strip())
    p=d.add_paragraph(style='Title');inline(p,f'{i+1}. {titles[i]}')
    if i==0:
        p=d.add_paragraph('Figures reconstructed from the supplied summaries. Source provenance and outstanding checks are documented in the accompanying author notes.')
        for r in p.runs:r.font.size=Pt(10)
    d.add_picture(str(ROOT/'figures'/(stem+'.png')),width=Inches(6.5))
    p=d.add_paragraph();inline(p,caption)
    for r in p.runs:r.font.size=Pt(11)
    p.paragraph_format.line_spacing=1.05
d.save(ROOT/'SB_PIP_Checked_Figures_2026-12-09.docx')
print('Created three editable documents.')
