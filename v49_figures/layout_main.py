"""Reposition complete published plot regions. Python / PyMuPDF only.
Use the original author-approved vector master PDFs.
The coordinates below use the original page width as 1000 units.
Only right-hand section summaries duplicated in the caption move out of the graphic.
"""
from pathlib import Path
import fitz, itertools, re, json, hashlib, sys
from collections import Counter
import numpy as np
import os
R = Path(os.environ['V49_PLOT_DIR'])
base=Path(os.environ['V49_MASTERS'])
stage=R/'qa/panels'
stage.mkdir(exist_ok=True,parents=True)
out=R/'figures'
fitz.TOOLS.set_small_glyph_heights(True)
# Each row is (name, lower edge, x cuts, added leading). Titles and legends separate.
spec={
2:[('A',27,[],6),('a1 a2',207,[516],7),('a3 a4 a5',427,[358,717],11),('keyA',450,[],4),
('B',481,[],22),('b1 b2 b3',643,[243,440],7),('b4 b5 b6',830,[466,730],12),
('C',864,[],20),('c1 c2 c3',1080,[266,578],7),('keyC',None,[],4)],
3:[('A',29,[],6),('a1 a2',214,[555],8),('a3 a4 a5',373,[389,651],16),
('B',405,[],21),('b1 b2 b3',569,[331,668],8),('b4 b5',708,[523],12),
('C',743,[],16),('c1 c2 c3 c4 c5',908,[189,389,589,789],8),('keyC',930,[],3),
('c6 c7 c8',None,[310,656],13)],
4:[('A',28,[],6),('a1 a2',191,[311],9),('a3 a4 a5',359.4,[391,695],18),
('B',385,[],26),('b1 b2',613,[498],9),('b3 b3-beta b3-gamma',711,[329.3,661.4],18),('b4 b5',832,[493],13),
('C',859,[],26),('c1 c2 c3 c4 c5 c6',992,[166,332,498,664,830],9),('c7 c8 c9',None,[280,560],17)],
5:[('A',29,[],6),('a1 a2 a3',232,[316,601],8),('a4 a5',366,[616],14),
('B',396,[],22),('b1 b2 b3',635,[377,778],8),('b4 b4-IFNB',732,[433],15),
('C',762,[],25),('c1 c2',975,[700],7),('c3 c4',None,[557],13)],
6:[('A',26.6,[],5),('a1 a2',235.5,[528.2],9),('keyA',254,[],8),
('B',280.6,[],19),('b1 b2',482,[777.8],10),('C',508,[],20),
('c1 c2',759,[415],10),('D',786.6,[],18),
('d1 d2',1015.8,[404.9],10),('d3',1079,[],13),('keyD',None,[],6)]
}
def keytxt(t):return ''.join(chr(e[0])for e in t['chars'])
def center(t):return ((t['bbox'][0]+t['bbox'][2])/2,(t['bbox'][1]+t['bbox'][3])/2)
def do(i):
    src=base/f'Figure_{i}.pdf'
    raw=src.read_bytes()
    d=fitz.open(stream=raw,filetype='pdf')
    p=d[0];scale=p.rect.width/1000;H=p.rect.height/scale
    txt=p.get_texttrace()
    ss=p.read_contents()
    cull=paint_filter(p,ss) if i in (2,3) else None
    marks=list(re.finditer(rb'(?ms)\bBT\n.*?\nET\b',ss)); assert len(marks)==len(txt)
    origin=[tuple(a/scale for a in center(tt))for tt in txt]
    layout=[];used=Counter();omb=[];records=[]
    # Slightly wider than the original to preserve type size and fit ample inner gutters.
    ext={2:36,3:33,4:48,5:38,6:27}[i]; W=1000+ext
    Y=0;prev=0
    parts=spec[i]
    for labels,y1,splits,lead in parts:
        y1=y1 or H
        Y+=lead
        xx=[0]+splits+[1000]
        names=labels.split(' ')
        for j,label in enumerate(names):
            x0=xx[j];x1=xx[j+1]
            items=[h for h,(x,y) in enumerate(origin) if x0<=x<x1 and prev<=y<y1]
            if label.isupper() and len(label)==1 and (i!=6 or label in ('A','D')):
                hide=[h for h in items if origin[h][0]>570]
                assert len(hide)==1,(i,label,[(keytxt(txt[h]),origin[h])for h in hide])
                omb.append((label,keytxt(txt[hide[0]])));items.remove(hide[0])
            dx=ext*j/len(splits) if splits else ext/2
            if label in ('A','B','C','D'):dx=0
            # Preserve visual centre for headers, but carry rules across full width.
            if i==5 and label=='a2':dx=7
            if i==3 and label=='c7':dx=8
            if i==4 and label=='a4':dx=21
            if i==6 and label=='c1':dy=6
            else:dy=0
            layout.append([label,[x0,prev,x1,y1],dx,Y+dy,items])
        if i==6 and labels=='c1 c2':
            # Split between the two right-hand flow panels only.
            h,reg,dx,dy,items=layout.pop()
            line=631.0
            layout.extend([['c2',[reg[0],prev,reg[2],line],dx,dy,[k for k in items if origin[k][1]<line]],['c3',[reg[0],line,reg[2],y1],dx,dy+12,[k for k in items if origin[k][1]>=line]]])
            Y+=12
        prev=y1
    HH=H+Y+6
    # No artwork is stretched. Place section-heading rules in their own boxes.
    boxes=[]
    for label,(x0,y0,x1,y1),dx,dy,items in layout:
        if label in ('A','B','C','D'):
            rule={2:[22.6,475.8,859.4],3:[24.6,400,738.4],4:[25.4,381.9,855.7],5:[24.8,392.4,757.4],6:[23.1,277.2,504.7,783.4]}[i][ord(label)-65]
            boxes.append((label,[x0,y0,x1,rule-1.5],dx,dy,items))
            boxes.append((label+'-rule',[x0,rule-1.5,x1,y1],0,dy,[]))
        else:
            boxes.append((label,[x0,y0,x1,y1],dx,dy,items))
    z=fitz.open()
    ratio=178/25.4*72/W
    page=z.new_page(width=W*ratio,height=HH*ratio)
    # Identify every whitespace cut at high resolution in the original artwork.
    a=4
    pm=p.get_pixmap(matrix=fitz.Matrix(a/scale,a/scale),colorspace=fitz.csGRAY)
    ink=np.frombuffer(pm.samples,dtype=np.uint8).reshape(pm.height,pm.width)<245
    warnings=[]
    # Native PDF imposition with exact original paths. Cull out-of-region text
    # before placing a panel so text stays searchable exactly once.
    for label,reg,dx,dy,items in boxes:
        x0,y0,x1,y1=reg
        # Keep row dividers in their original groups; omit only stand-alone dividing rules
        # in the space separating Fig. 6 b1/b2, c1/c2 and d1/d2.
        if i==6 and label in ('b2','c2','c3'): x0={'b2':781,'c2':424,'c3':424}[label]
        if i==6 and label=='d1':x1=401.5
        if i==6 and label in ('d1','d2'):y1=1012.55
        if i==6 and label=='a1': x1=531.5
        if i==6 and label=='a2': x0=524.5
        if i==6 and label=='d2': x0=408.0
        if i==6 and label=='c2':y1=630
        if i==6 and label=='c3':y0=635.8
        if i==4 and label=='b3-beta':x0=335
        if i==4 and label=='b3-gamma':x0=667
        if i==6 and label=='d3':dx=0
        if label.startswith('key'):dx=0
        ids=set(items)
        for j in ids: used[j]+=1
        va=round(y0*a);vb=round(y1*a);ha=round(x0*a);hb=round(x1*a)
        for edge,arr in [('x0',ink[va:vb,ha]),('x1',ink[va:vb,hb-1]),('y0',ink[va,ha:hb]),('y1',ink[vb-1,ha:hb])]:
            if arr.any() and not (edge=='y1' and abs(y1-H)<0.1):
                warnings.append((label,edge,round(arr.sum()/a,1)))
        # Make a temporary single-page PDF, clipping placed content at source.
        sdoc=fitz.open(stream=raw,filetype='pdf');source=sdoc[0]
        xx=[];offset=0
        for h,ob in enumerate(marks):
            if h not in ids:
                xx.append(ss[offset:ob.start()]);offset=ob.end()
        xx.append(ss[offset:])
        cl=fitz.Rect([t*scale for t in [x0,y0,x1,y1]])
        sdoc.update_stream(source.get_contents()[0],cull(cl,ids) if cull else b''.join(xx))
        if not cull:source.clip_to_rect(cl)
        dest=fitz.Rect((x0+dx)*ratio,(y0+dy)*ratio,(x1+dx)*ratio,(y1+dy)*ratio)
        if label.endswith('-rule'):
            dest.x1=W*ratio
        page.show_pdf_page(dest,sdoc,0,clip=cl,keep_proportion=False)
        sdoc.close()
        records.append({'id':label,'source_coords':[x0,y0,x1,y1],'rect_pt':list(dest),'text_items':len(ids)})
    assert all(v==1 for v in used.values())and len(used)+len(omb)==len(txt)
    z.set_metadata({'title':f'Figure {i}','subject':'Repositioned original vector panels. Counts and sampling details in the caption.'})
    dest=out/f'Figure_{i}.pdf'
    z.save(dest,garbage=4,deflate=True);z.close()
    result=fitz.open(dest)
    page=result[0]
    pm=page.get_pixmap(dpi=500)
    pm.save(out/f'Figure_{i}.png')
    page.get_pixmap(matrix=fitz.Matrix(1000/page.rect.width,1000/page.rect.width)).save(stage/f'layout{i}.png')
    counter=lambda s: Counter(t for t in s if not t.isspace())
    text_source=counter(''.join(keytxt(txt[j])for j in used))
    text_out=counter(''.join(keytxt(tt)for tt in page.get_texttrace()))
    report=dict(original_hash=hashlib.sha256(raw).hexdigest(),size_mm=[178,HH/W*178],header_details_in_legend=omb,regions=records,cut_checks=warnings,text_missing=dict(text_source-text_out),text_extra=dict(text_out-text_source))
    (R/f'metadata/fig{i}_layout.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),'utf8')
    print(i,'size',round(HH/W*178,1),'kb',dest.stat().st_size//1000,'cut checks',warnings,'text diff',sum((text_source-text_out).values()),sum((text_out-text_source).values()),flush=True)
# For these two Matplotlib originals only, retain vector paint operations
# with visible extents, without reinterpreting their CTMs or text.
def paint_filter(p,ss):
    log=p.get_bboxlog()
    d=p.parent
    paint={b'f':['fill-path'],b'S':['stroke-path'],b'B':['fill-path','stroke-path']}
    ops={n.encode():d.xref_stream(x).split()[-1]for x,n,_,bb in p.get_xobjects()}
    events=re.finditer(rb'(?ms)^BT\n.*?\nET$|^[-.\d]+ [-.\d]+ m\n.+?\n\n?[fSB]$|^1 0 0 1 [-.\d]+ [-.\d]+ cm /[PM]\d+ Do$',ss)
    plans=[];idx=0;tid=0
    for ob in events:
        a,b=ob.span()
        raw=ob.group()
        if raw.startswith(b'BT'):
            assert log[idx][0]=='fill-text'
            plans.append((a,b,None,tid));idx+=1;tid+=1
            continue
        if raw.endswith(b'Do'):
            tag=raw.split()[-2][1:]; op=ops[tag]
            typ=raw.index(b'/')
        else:op=raw[-1:];typ=0
        kinds=paint[op]
        assert [x[0]for x in log[idx:idx+len(kinds)]]==kinds
        bbox=log[idx+len(kinds)-1][1]
        plans.append((a,b,bbox,typ))
        idx+=len(kinds)
    assert idx==len(log)
    # A run of markers is encoded in relative translations. Keep all
    # translations up to the last included marker. A trailing sequence
    # of translations immediately before Q has no effect.
    def filtered(rect,ids):
        seg=[];pos=0
        x0,y0,x1,y1=rect
        for a,b,bb,j in plans:
            if bb is None:
                if j in ids:continue
            else:
                u,v,w,h=bb
                if w>=x0-.06 and u<=x1+.06 and h>=y0-.06 and v<=y1+.06:continue
                a+=j
            seg.append(ss[pos:a]);pos=b
        seg.append(ss[pos:])
        b=b''.join(seg)
        parts=b.splitlines()
        out=[]
        while parts:
            r=parts.pop()
            out.append(r)
            if r.startswith(b'Q'):
                while parts and parts[-1].endswith(b' cm ') and parts[-1].startswith(b'1 0 0 1 '):parts.pop()
        return b'\n'.join(reversed(out))+b'\n'
    return filtered



if __name__=='__main__':
    for n in (map(int,sys.argv[1:])if len(sys.argv)>1 else range(2,7)):do(n)



