"""Independent archive comparisons and export dimensions. Run after draw.py."""
from pathlib import Path
import csv, hashlib, sys,json,xml.etree.ElementTree as ET
import pandas as pd, numpy as np
from PIL import Image
import matplotlib
import fitz
from zipfile import ZipFile
base=Path(__file__).resolve().parent
source=base/'source_data'
d=base/'data'
a=pd.read_csv(source/'A45_types.csv')
archive=pd.read_csv(d/'archive_per_class_metrics.csv')
for m,name in enumerate(['AUCell','scGate']):
    q=archive[archive.method.eq(name)].merge(a,left_on=['dataset','class'],right_on=['dataset','label'],validate='one_to_one')
    assert len(q)==79
    assert q['support'].eq(q.n).all() and q.tp.eq(q[f'tp{m}']).all() and q.single_label_calls.eq(q[f'call{m}']).all()
    assert np.allclose(q.true_in_active_set_n,q.n*q[f'i{m}'])
check=pd.read_csv(d/'archive_containment.csv')
cases=pd.read_csv(d/'paired_candidate_sets.csv.gz',keep_default_na=False)
assert len(check)==18
for row in check.itertuples():
    z=cases[cases.dataset==row.dataset]
    sets=z[row.method.lower()].map(lambda s:s.split(';') if s else [])
    inside=np.array([t in s for t,s in zip(z.truth,sets)])
    assert len(z)==row.n and inside.sum()==row.contained_n
    assert (inside & sets.map(len).eq(1)).sum()==row.unique_correct_n
    assert (sets.map(len)==row.K).sum()==row.all_classes_n
    assert abs(row.mean_size-sets.map(len).mean())<1e-7
files=[base/f'Figure_4.{ext}' for ext in ['pdf','svg','png']]
doc=fitz.open(files[0]);page=doc[0]
w,h=np.array([page.rect.width,page.rect.height])*25.4/72
assert abs(w-172)<.01 and abs(h-190)<.01
spans=[i for b in page.get_text('dict')['blocks'] for l in b.get('lines',[]) for i in l['spans']]
small=min(v['size'] for v in spans);assert small>=5.5
assert all(page.rect.contains(fitz.Rect(v['bbox'])) for v in spans)
assert not page.get_images()
assert len(ET.parse(files[1]).findall('.//{http://www.w3.org/2000/svg}text'))>350
im=Image.open(files[2])
assert np.allclose(im.info['dpi'],(600,600),atol=.1)
assert np.allclose(im.size,[172*600/25.4,190*600/25.4],atol=1)
with ZipFile(source/'SourceData_Fig4.zip') as fh:
    assert fh.testzip() is None
    for path in source.glob('*.csv'):assert path.read_bytes()==fh.read(path.name)
meta=pd.read_csv(base/'metadata/claim_to_evidence_matrix.tsv',sep='\t')
assert meta.shape==(19,85) and not meta.isna().any().any()
for name in meta.plot_data_path:assert (base/name).is_file()
r={'matched_method_by_type_rows':len(archive),'matched_dataset_method_rows':len(check),'matched_cells':len(cases),
   'paired_workflow_records':2*len(cases),'panels':len(meta),'distinct_evidence_entries':int(meta.counts_toward_evidence_panel_target.eq('yes').sum()),
   'source_data_tables':len(list(source.glob('*.csv'))),'mm':[round(w,2),round(h,2)],'minimum_pt':round(small,3),
   'png_px':im.size,'dpi':im.info['dpi'],'software':dict(Python=sys.version.split()[0],NumPy=np.__version__,pandas=pd.__version__,Matplotlib=matplotlib.__version__,PyMuPDF=fitz.VersionBind, Pillow=Image.__version__),
   'sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}}
print(json.dumps(r,indent=2))
(base/'qa/checks.json').write_text(json.dumps(r,indent=2))
