"""Render every page for visual review and check PDF text, tags, and page counts."""
from pathlib import Path
import os,re
from PIL import Image
import fitz
from physics import ROOT, write
path=Path(os.environ['D234_TEMP'])/'proofs'
path.mkdir(exist_ok=True)
rows=[]
for name,n in [('direction2',11),('direction3',14),('direction4',14),('SYNTHESIS',4)]:
    base=ROOT if name=='SYNTHESIS' else ROOT/name
    src=(base/(name+'.md')).read_text()
    sections=src.split('<!-- page -->')
    tags=list(map(int,re.findall(r'\\tag\{(\d+)\}',src)))
    assert tags==list(range(1,len(tags)+1))
    doc=fitz.open(base/(name+'.pdf'))
    assert len(doc)==n==len(sections)
    sheet=Image.new('RGB',(4*303,433*((n+3)//4)),(192,203,210))
    for j,page in enumerate(doc):
        full=page.get_text()
        assert len(full)>460 and 'MAUVE' in full and '\ufffd' not in full
        words=page.get_text('words')
        assert min(w[0] for w in words)>20 and max(w[2] for w in words)<page.rect.width-20
        body=[w for w in words if 51<w[1]<795]
        tags=re.findall(r'\\tag\{(\d+)\}',sections[j])
        missing=[t for t in tags if '('+t+')' not in re.sub(r'\s','',full)]
        assert not missing,(name,j,missing)
        pix=page.get_pixmap(matrix=fitz.Matrix(1.55,1.55),alpha=False)
        img=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
        img.save(path/f'{name}-{j+1}.png')
        img.thumbnail((297,426),Image.Resampling.LANCZOS)
        sheet.paste(img,(3+303*(j%4),3+433*(j//4)))
        rows.append(dict(document=name,page=j+1,characters=len(full),display_tags=len(tags),
          uri_links=sum('uri' in l for l in page.get_links()),last_y_points=round(max(w[3] for w in body),2)))
    sheet.save(path/f'{name}.png')
write('pdf_check',rows)
status=dict(re.findall(r'\*\*([ECPNO])\*\* means ([A-Z ]+)\.',src))
targets=[]
for code,description,kind,result in re.findall(
        r'^\| (\d\.\d) ([^|]+) \| ([ECPNO]) \| (.*?) \|$',src,re.M):
    targets.append(dict(target='D'+code,question=description,status=status[kind],evidence=result))
assert len(targets)==13 and len(status)==5
write('assessment',targets)
print(len(rows),'pages rendered and checked in',path)
