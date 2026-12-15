"""Reposition the existing conceptual Figure 1. No data or graphic regeneration.
Run this module via render_v49.py.
Dependencies: pymupdf and lxml. The original vector groups and editable objects are retained.
"""
from pathlib import Path
import pymupdf as fitz
import zipfile, math,json,hashlib,re
from lxml import etree as e
import os
root = Path(os.environ['V49_PLOT_DIR'])
src=Path(os.environ['V49_MASTERS'])
qa=root/'qa'/'one'
output=root/'figures'
qa.mkdir(exist_ok=True,parents=True)
output.mkdir(exist_ok=True,parents=True)
s=e.parse(str(src/'Figure_1.svg')).getroot()
pd=fitz.open(src/'Figure_1.pdf')
p=pd[0]
z=zipfile.ZipFile(src/'Figure_1.vsdx')
v=e.fromstring(z.read('visio/pages/page1.xml'))
pags=e.fromstring(z.read('visio/pages/pages.xml'))
def attrs(u):return {q.get('N'):q.get('V') for q in u.findall('{*}Cell')}
def chars(p):return [t[0]for q in p.get_texttrace()for t in q['chars']]
before=chars(p); n_paths=len(p.get_drawings());texts=tuple(v.iter('{*}Text'))
assert len(s[2:])==len(v.find('{*}Shapes'))==35
assert sum(map(len,s[2:]))==810 and n_paths==423
W,H=618,553
MM=178; unit=MM*72/(W*25.4)
# A and B are complementary conceptual panels. Only the frames and separators
# can grow. A and B spans are intentionally different, with equal B gutters.
def layout(i,j,t):
    dx=dy=dw=dh=0.
    if i==1:
        if j==0:dh=67
        elif j<=2:dy=3
        elif j<=5:dy=8
        elif j<=61:dy=14
        elif j==62:dy=20
        elif j==63:dy=26
        elif j<=66:dy=32
        else:
            tile=j-67 if j<=70 else 0 if j<85 else 1 if j<101 else 2 if j<111 else 3
            dy=40+8*tile
    elif i==2:
        dx=6
        if j==0:dh=67
        elif j==1:dy=3
        elif j<=7:dy=7
        elif j==8:dx=0;dw=6;dy=27.7
        elif j==9:dy=27.7
        else:dy=12
    elif i==3:
        dx,dy=6,18
        if j>=76:dy+=1
    elif i==4:
        dx,dy=6,27
        if j==1:dy=30;dh=12
        elif j>=2:dy=32 if j<15 else 34 if j==15 else 36 if j<29 else 38 if j==29 else 40
    elif i==5:
        dx,dy=6,50
        if j:dy=55 if j<39 else 62
    elif i==6:dx,dy=18,2
    elif i<=22:
        card,part=divmod(i-7,4)
        dx,dy=18,6+17*card
        if part==0:
            if j==0:dh=10
            elif j==1:dx=6;dw=12;dy+=5
            elif j==2:dx=12;dy+=5
            else:dy+=1.8
        elif part==3:
            if j==0:dy+=6
            elif float(t.get('y'))>float(s[i+1][1].get('y'))+4:dy+=8.4
            else:dy+=7
        else:dy+=4
    elif i==23:
        dy=79
        if j==0:dw,dh=18,24
        else:dx=9 if j==1 else 18;dy+=1
    else:
        col,part=divmod(i-24,3)
        dx=6*col
        if part==0:
            dy=83
            if j==0 and col:dx-=3;dh=18
            elif j==len(s[i+1])-1:dy=93
        elif part==1:dy=88
        else:dy=99
    ax=ay=1.
    if abs(dw)+abs(dh):
        assert t.tag.endswith(('polygon','polyline'))
        xp,yp=zip(*(map(float,q.split(','))for q in t.get('points').split()))
        if dw:ax=1+dw/(max(xp)-min(xp));dx+=(1-ax)*min(xp)
        if dh:ay=1+dh/(max(yp)-min(yp));dy+=(1-ay)*min(yp)
    return ax,ay,dx,dy
objects={(i,j):q for i,g in enumerate(s[2:],1) for j,q in enumerate(g)}
T={k:layout(*k,q)for k,q in objects.items()}
for k,t in objects.items():
    ax,ay,dx,dy=T[k]
    if t.tag.endswith('text'):assert ax==ay==1
    t.set('transform',f'matrix({ax:.12g} 0 0 {ay:.12g} {dx:.12g} {dy:.12g})')
s.set('viewBox',f'0 0 {W} {H}');s.set('width',str(MM)+'mm');s.set('height',f'{MM*H/W:.7f}mm')
e.ElementTree(s).write(str(output/'Figure_1.svg'),encoding='UTF-8',xml_declaration=True)
# Preserve every original PDF paint operator, including the joint math run for theta-hat.
lines=p.read_contents().splitlines(); assert lines[4]==b'n 0 0 600 450 re f*'
prefix=[lines[0],f'{unit:.11f} 0 0 {unit:.11f} 0 0 cm'.encode(),lines[2],lines[3],f'n 0 0 {W} {H} re f*'.encode()]
keys=iter(k for k in objects if k!=(9,10))
for line in lines[5:]:
    if line.startswith((b'BT ',b'n ')) or line==b'n':
        k=next(keys);a=objects[k]
        assert line.startswith(b'BT ') == a.tag.endswith('text')
        if a.tag.endswith('text'):
            assert abs(float(line.split()[5])-float(a.get('x')))<.005,(k,line)
            assert abs(450-float(line.split()[6])-float(a.get('y')))<.005,(k,line)
        ax,ay,dx,dy=T[k]
        prefix.append(f'q {ax:.11f} 0 0 {ay:.11f} {dx:.11f} {H-ay*450-dy:.11f} cm'.encode())
    prefix.append(line)
    if line.split() and line.split()[-1] in (b'ET',b'B*',b'S',b'f*'):prefix.append(b'Q')
assert next(keys,None) is None
p.set_mediabox(fitz.Rect(0,0,W*unit,H*unit))
assert len(p.get_contents())==1
pd.update_stream(p.get_contents()[0],b'\n'.join(prefix)+b'\n')
pd.save(output/'Figure_1.pdf',garbage=3,deflate=True)
pd.close()
rd=fitz.open(output/'Figure_1.pdf');newpage=rd[0]
assert before==chars(newpage)
assert n_paths==len(newpage.get_drawings())
assert min(t['size']for t in newpage.get_texttrace())>=5.
newpage.get_pixmap(dpi=500).save(output/'Figure_1.png')
newpage.get_pixmap(dpi=198).save(qa/'proof.png')


# Recompute the ShapeSheet bounding boxes in points. All group memberships,
# internal geometry paths, and text runs stay in the original Visio document.
def decimals(n):return '0' if abs(n)<1e-12 else format(n,'.15g')
def setval(obj,key,value,parent=None):
    c=obj.find("{*}Cell[@N='%s']"%key)
    c.set('V',decimals(value/72))
    if parent and 'Sheet.' in c.get('F',''):
        idx,sw,sh=parent
        dim=0 if key[-1]=='X' or key=='Width' else 1
        c.set('F',f'Sheet.{idx}!'+('Height'if dim else 'Width')+'*'+decimals(value/(sh if dim else sw)))
def getcoords(obj):
    a=attrs(obj)
    return {k:float(a[k])*72 for k in ('PinX','PinY','Width','Height','LocPinX','LocPinY','BeginX','BeginY','EndX','EndY') if k in a}
vis_groups=v.find('{*}Shapes')
for i,gr in enumerate(vis_groups,1):
    children=gr.find('{*}Shapes')
    assert len(children)==len(s[1+i])
    m=getcoords(gr); fx,fy=m['PinX']-m['LocPinX'],m['PinY']-m['LocPinY']
    records=[];xx=[];yy=[]
    for j,obj in enumerate(children):
        c=getcoords(obj)
        ax,ay,dx,dy=T[i,j]
        def tx(x):return ax*(fx+x)+dx
        def ty(y):return H-ay*(450-(fy+y))-dy
        hit={'PinX':tx(c['PinX']),'PinY':ty(c['PinY'])}
        if 'BeginX' in c:
            for k in ['Begin','End']:
                hit[k+'X']=tx(c[k+'X']);hit[k+'Y']=ty(c[k+'Y'])
                xx.append(hit[k+'X']);yy.append(hit[k+'Y'])
            hit['Width']=math.hypot(hit['EndX']-hit['BeginX'],hit['EndY']-hit['BeginY'])
            hit['Height']=0.
        else:
            hit['Width']=c['Width']*ax;hit['Height']=c['Height']*ay
            xx.extend((hit['PinX']-.5*hit['Width'],hit['PinX']+.5*hit['Width']))
            yy.extend((hit['PinY']-.5*hit['Height'],hit['PinY']+.5*hit['Height']))
        hit['LocPinX']=hit['Width']*.5;hit['LocPinY']=hit['Height']*.5
        # Visio reads cached endpoints on load, before recalculating ShapeSheet formulas.
        if ax!=1 or ay!=1:
            for cell in obj.findall('{*}Section[@N="Geometry"]/{*}Row/{*}Cell'):
                match=re.fullmatch(r'(Height|Width)\*([-+0-9.eE]+)',cell.get('F',''))
                if match:
                    cell.set('V',decimals(float(match[2])*hit[match[1]]/72))
        records.append((obj,hit))
    x,y=min(xx),min(yy);sw,sh=max(xx)-x,max(yy)-y
    assert sw>0 and sh>0
    for k,t in dict(PinX=x+sw*.5,PinY=y+sh*.5,LocPinX=sw*.5,LocPinY=sh*.5,Width=sw,Height=sh).items():
        setval(gr,k,t)
    for obj,hit in records:
        for key,val in hit.items():
            if key.startswith(('Begin','End','Pin')):
                val-=x if key[-1]=='X'else y
            setval(obj,key,val,(gr.get('ID'),sw,sh))
sheet=pags.find('.//{*}PageSheet')
setval(sheet,'PageWidth',W);setval(sheet,'PageHeight',H)
pg=pags.find('{*}Page');pg.set('ViewCenterX',decimals(W/144));pg.set('ViewCenterY',decimals(H/144))
import copy
mods={'visio/pages/pages.xml':pags,'visio/pages/page1.xml':v}
with zipfile.ZipFile(output/'Figure_1.vsdx','w')as dest:
    for f in z.infolist():
        dest.writestr(copy.copy(f),e.tostring(mods[f.filename],encoding='UTF-8',xml_declaration=True,standalone=True)if f.filename in mods else z.read(f.filename))
with zipfile.ZipFile(output/'Figure_1.vsdx')as test:
    assert test.testzip()is None
    new=e.fromstring(test.read('visio/pages/page1.xml'))
    orig=e.fromstring(z.read('visio/pages/page1.xml'))
    assert len(new.findall('.//{*}Shape'))==len(orig.findall('.//{*}Shape'))==845
    assert [e.tostring(q)for q in new.iter('{*}Text')]==[e.tostring(q)for q in orig.iter('{*}Text')]
    assert [q.get('ID')for q in new.iter('{*}Shape')]==[q.get('ID')for q in orig.iter('{*}Shape')]
z.close()
# Verify final rendered frames. The shorter second card carries three names
# instead of two lines, retaining the source's intentionally unequal heights.
paths=newpage.get_drawings()
boxes=[q['rect'] for q in paths if abs(q['rect'].width-218.2*unit)<.15 and q['rect'].height>50]
assert len(boxes)==4
gaps=[q.y0-b.y1 for b,q in zip(boxes,boxes[1:])]
assert max(gaps)-min(gaps)<.1 and min(gaps)>8.
cols=[q['rect']for q in paths if abs(q['rect'].width-133*unit)<.12 and q['rect'].height<.1 and q['rect'].y0>425*unit]
assert len(cols)==8
for strip in [cols[::2],cols[1::2]]:
    assert max(r.y0 for r in strip)-min(r.y0 for r in strip)<.1
    dx=[v.x0-u.x1 for u,v in zip(strip,strip[1:])]
    assert max(dx)-min(dx)<.1
rec={'artwork':'Conceptual only. Original diagrams, colours, fonts, text, and symbols retained.','units':'pt','width_mm':MM,'height_mm':MM*H/W,'min_pt':min(t['size']for t in newpage.get_texttrace()),'native_editable_visio_groups':35,'visio_items':810,'pdf_paths':n_paths,'glyphs':len(before),'cards':[list(b) for b in boxes],'card_gutters':gaps,'column_rules':[list(r)for r in cols],'column_gutters':dx,'source_sha256':{ext:hashlib.sha256((src/('Figure_1.'+ext)).read_bytes()).hexdigest()for ext in ['pdf','svg','vsdx']}}
(qa/'geometry.json').write_text(json.dumps(rec,indent=2),encoding='utf-8')
print('Verified:',MM,MM*H/W,'mm. Min font',rec['min_pt'],'pt. Gaps:',gaps,dx)


# Backend-neutral panel geometry manifest, using true rendered PDF page coordinates.
# Compare the four top-to-bottom structure cards and four bottom method columns.
col_lines=[r['rect']for r in paths if 79<r['rect'].height<100 and r['rect'].width<.05 and r['rect'].y0>420*unit]
assert len(col_lines)==3
def box(label,x0,y0,x1,y1):
    return dict(id=label,bbox_pt=[x0,newpage.rect.height-y1,x1,newpage.rect.height-y0])
manifest=dict(schema_version=1,backend='python-pymupdf',
    figure=dict(width_pt=newpage.rect.width,height_pt=newpage.rect.height),
    panels=[box(f'structure{i}',*bb)for i,bb in enumerate(boxes)]+
    [box(f'methods{i}',r.x0,col_lines[0].y0,r.x1,col_lines[0].y1)for i,r in enumerate(cols[::2])],
    column_groups=[dict(id='structures',panels=[f'structure{i}'for i in range(4)])],
    row_groups=[dict(id='pairs',panels=[f'methods{i}'for i in range(4)])])
(qa/'layout.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')

# Confirm the actual output with the native PDF, SVG and PNG APIs. No Matplotlib
# figure is instantiated, so rcParams and a Matplotlib DPI declaration do not
# control the original embedded font streams or the final raster dimensions.
fontinfo=[x for x in newpage.get_fonts() if x[1]=='ttf']
assert len(fontinfo)==6 and all(rd.extract_font(x[0])[3] for x in fontinfo)
png=fitz.Pixmap(output/'Figure_1.png')
assert png.xres==png.yres==500
assert abs(png.width-500*MM/25.4)<1 and abs(png.height-500*MM*H/(25.4*W))<1
assert len(e.parse(str(output/'Figure_1.svg')).findall('.//{*}text'))==388
(qa/'render_metadata.json').write_text(json.dumps(dict(fonts=[x[3]for x in fontinfo],
    png_width=png.width,png_height=png.height,dpi=png.xres,
    pdf_text_objects_verified=True,preserved_layers=35,svg_text_objects=388),indent=2),encoding='utf8')

