"""Check the local Figure 6 source tables, export geometry and labels."""
from pathlib import Path
import zipfile,json,hashlib,re,xml.etree.ElementTree as ET
import pymupdf as pdf
from PIL import Image
import numpy as np
import pandas as pd
from data import METHODS
ROOT=Path(__file__).resolve().parent
src=ROOT/"source_data"
qa=ROOT/"qa"
def load(s):return pd.read_csv(src/(s+'.csv'))
q=load("A_within_minus_across")
assert len(q)==64 and np.allclose(q.within_ari-q.mean_cross_ari,q.within_minus_cross)
f=load("B_method_reference")
assert f.query('method=="scGate" and n_output_patterns==1').dataset.tolist()==['BATCH','IFNB','MARROW','PANCREAS']
m=load("D_separation")
assert m.separated.tolist()==[193476,190590,194446,89910,189159,0,195030,235,151112]
e=load("D_output_counts")
assert e.groupby('method').cells.sum().eq(1082).all()
assert e.query('method=="AICellType" and display_state=="DC" and reference=="CD14 Mono"').cells.iloc[0]==427
with zipfile.ZipFile(src/'SourceData_Fig6.zip') as z:
    assert not z.testzip() and all(z.read(f.name)==f.read_bytes() for f in src.glob('*.csv'))
report={'source_tables':len(list(src.glob('*.csv')))}
with pdf.open(ROOT/'Figure_6.pdf') as doc:
    p=doc[0]
    report['page_mm']=[round(x*25.4/72,4) for x in (p.rect.width,p.rect.height)]
    assert abs(report['page_mm'][0]-172)<.001
    report['font_resources']=[x[3] for x in p.get_fonts()]
    report['raster_images_in_pdf']=len(p.get_images())
    assert report['raster_images_in_pdf']==0
    txt=p.get_text()
    assert all(label in txt for label in METHODS)
    assert all(label in txt for label in ['a1','a2','b1','b2','c1','c2','c3','d1','d2','d3'])
    assert all(s in txt for s in ('95.03%','75.92%','38,047'))
data=ET.parse(ROOT/'Figure_6.svg')
report['editable_svg_texts']=len(data.findall('.//{http://www.w3.org/2000/svg}text'))
assert report['editable_svg_texts']>500
with Image.open(ROOT/'Figure_6.png') as img:
    report['png']=[img.size,img.info.get('dpi'),img.mode]
    assert min(img.info['dpi'])>599
    if img.mode=='RGBA':assert img.getextrema()[-1]==(255,255)
report['sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [*ROOT.glob('Figure_6.*'),src/'SourceData_Fig6.zip',ROOT/'data'/'cells.csv.gz']}
print(report)
(qa/'geometry.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf8')
