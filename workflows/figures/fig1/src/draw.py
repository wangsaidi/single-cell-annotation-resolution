from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from math import sin,cos,pi,hypot
import csv,os,json,re,html,fitz
root=Path(__file__).resolve().parents[1]
(root/'temp').mkdir(exist_ok=True)
fonts={'AR':'arial.ttf','AB':'arialbd.ttf','AI':'ariali.ttf','SR':'cambria.ttc','SI':'cambriai.ttf'}
for key,f in fonts.items():pdfmetrics.registerFont(TTFont(key,str(Path(os.environ['WINDIR'])/'Fonts'/f)))
W=518.64
H=644.16
items=[]
navy='#172939';ink='#17232D';mid='#3D5364';rule='#ADBFCA'
blue='#1478AB';orange='#C76522';pale='#EAF3F7';cream='#FBEEE2'
groupcols=['#225A8C','#764787','#08746B','#A4501C']
def layer(s):
 global group
 group=s
def obj(kind,**k):items.append(dict(type=kind,group=group,**k))
def rect(x,y,w,h,fill=None,stroke=None,lw=.6):obj('rect',x=x,y=y,w=w,h=h,fill=fill,stroke=stroke,lw=lw)
def circ(x,y,r,fill,stroke=None,lw=.6):obj('oval',x=x-r,y=y-r,w=2*r,h=2*r,fill=fill,stroke=stroke,lw=lw)
def polygon(points,f,s=None,lw=.5):obj('path',points=points,closed=True,stroke=s,fill=f,lw=lw)
def path(points,s,lw=.7):obj('path',points=points,closed=False,stroke=s,fill=None,lw=lw)
def line(x,y,x1,y1,col=rule,lw=.55):path([(x,y),(x1,y1)],col,lw)
def arrow(x,y,x1,y1,col=mid,lw=.9,head=4):
 d=hypot(x1-x,y1-y);dx,dy=(x1-x)/d,(y1-y)/d
 a=x1-dx*head;b=y1-dy*head
 line(x,y,a+dx*.35,b+dy*.35,col,lw)
 polygon([(a-dy*head*.45,b+dx*head*.45),(x1,y1),(a+dy*head*.45,b-dx*head*.45)],col)
def width(s,sz,font='AR'):return pdfmetrics.stringWidth(s,font,sz)
def txt(x,y,v,sz=7,ft='AR',color=ink,align='l'):
 # Whitespace is represented by a physical offset, not invisible Visio shapes.
 d=width(v,sz,ft);x-=d*{'c':.5,'r':1,'l':0}[align]
 clean=v.strip()
 if clean:
  x+=width(v[:len(v)-len(v.lstrip())],sz,ft)
  obj('text',x=x,y=y,value=clean,ttf=ft,font='Arial' if ft[0]=='A' else 'Cambria',size=sz,color=color,bold=ft[-1]=='B',italic=ft[-1]=='I',width=width(clean,sz,ft))
 return d
def maths(x, y, tok, sz=9.8, align='c'):
    """Place editable math runs; attach both scripts to the same base atom."""
    cursor = 0.0
    script_anchor = None
    seen_scripts = set()
    runs = []
    for term in tok.split('|'):
        script = term[:1] if term.startswith(('_','^')) else ''
        if script:
            term = term[1:]
        upright = term.startswith('~')
        value = term[1:] if upright else term
        face = 'SR' if upright else 'SI'
        size = sz*.74 if script else sz
        advance = width(value, size, face) + (.14 if not upright else 0.)
        offset_y = 0.
        if script:
            if script_anchor is None or script in seen_scripts:
                script_anchor = cursor
                seen_scripts.clear()
            seen_scripts.add(script)
            offset_x = script_anchor
            offset_y = sz*(.225 if script=='_' else -.42)
            cursor = max(cursor, offset_x+advance)
        else:
            script_anchor = None
            seen_scripts.clear()
            offset_x = cursor
            cursor += advance
        runs.append((offset_x, offset_y, value, size, face))
    origin = x - cursor*{'c':.5,'l':0.,'r':1.}[align]
    for dx,dy,value,size,face in runs:
        txt(origin+dx,y+dy,value,size,face,ink)


# illustration

ink='#172535';navy='#142442';mid='#415367';faint='#BAC8D4';white='#FFFFFF'
b='#0068AD';o='#AD4804';b0='#D6ECFA';o0='#FFE6C7';aqua='#188BD4';peach='#F19A35'
col=['#233E90','#76245F','#00645C','#AA351D']
fades=['#E8F1FB','#F1ECFA','#E2F3EF','#FCEDDF']
sub=['#F7FAFE','#FBF9FE','#F7FCFB','#FFFAF6']
crimson='#972045'
def ct(x,y,s,sz=7.4,ft='AR',c=ink):txt(x,y,s,sz,ft,c,'c')
def arc(x,y,r,t1,t2,n=5):
 return [(x+r*cos(t*pi/180),y+r*sin(t*pi/180)) for t in [t1+j*(t2-t1)/n for j in range(n+1)]]
def roundpts(x,y,w,h,r=4):
 r=min(r,h*.499,w*.499)
 return arc(x+r,y+r,r,180,270)+arc(x+w-r,y+r,r,270,360)+arc(x+w-r,y+h-r,r,0,90)+arc(x+r,y+h-r,r,90,180)
def box(x,y,w,h,r,fill,st=None,lw=.7):polygon(roundpts(x,y,w,h,r),fill,st,lw)
def ellipse(x,y,a,beta,ang,fill,st=None,lw=.6):
 a0=ang*pi/180; pts=[]
 for j in range(40):
  t=j*pi/20
  pts.append((x+cos(t)*a*cos(a0)-sin(t)*beta*sin(a0),y+cos(t)*a*sin(a0)+sin(t)*beta*cos(a0)))
 polygon(pts,fill,st,lw)
def curve(coords):
 # Piecewise cubic Bezier path, lowered to native vector polygons.
 x,y=coords[0];pts=[(x,y)]
 for k in range(1,len(coords),3):
  (u,v),(p,q),(r,s)=coords[k:k+3]
  for j in range(1,12):
   t=j/11;f=1-t
   pts.append((x*f**3+3*u*t*f*f+3*p*t*t*f+r*t**3,y*f**3+3*v*t*f*f+3*q*t*t*f+s*t**3))
  x,y=r,s
 return pts
def mark(x,y,k,s=3.4):
 if k==0:
  pts=[]
  for j in range(10):
   a=j*pi/5-pi/2;v=s*(1.48 if j%2==0 else .70)
   pts.append((x+cos(a)*v,y+sin(a)*v))
  polygon(pts,navy,white,.43)
 if k==1:
  circ(x,y,s,aqua,b,.60)
 if k==2:
  r=s*1.18
  polygon([(x,y-r),(x+r,y),(x,y+r),(x-r,y)],peach,o,.60)
def cell(x,y,r,shade=0):
 # A schematic membrane, nucleus and vesicles.
 bg,edge,body=[('#CCEEF6','#2487AB','#4094BA'),('#EBE0F9','#755CA2','#9B81C1'),('#DEF1EE','#208777','#55A993')][shade]
 pts=[(x+r*(1+.045*cos(3*a)+.047*sin(5*a))*cos(a),y+r*(1+.045*cos(3*a)+.047*sin(5*a))*sin(a)) for a in [j*pi/23 for j in range(46)]]
 polygon(pts,bg,edge,.7)
 ellipse(x-r*.19,y+r*.14,r*.46,r*.35,-36,body,edge,.42)
 for i,j in [(0.46,.34),(.60,-.04),(.14,-.55)]:circ(x+i*r,y+j*r,r*.075,edge)
def closeDot(x,y):  # separate mismatch badge to keep both type and status visible
 circ(x,y,3.4,crimson,white,.42)
 for a in [-1,1]: line(x-1.35,y-a*1.35,x+1.35,y+a*1.35,white,.8)
def check(x,y,c='#117858'):
 path([(x-3,y),(x-1,y+2.05),(x+3.5,y-2.9)],c,1.25)
def hdr(letter,y,t):
 txt(5,y,letter,12,'AB',navy);txt(20,y,t,9,'AB',ink)
def flow(x,y,z): arrow(x,y,z,y,'#536C81',1.12,4.6)
def plus(x,y):line(x-3.6,y,x+3.6,y,mid,1.5);line(x,y-3.6,x,y+3.6,mid,1.5)
def hm(x,y,m,palette,sw,sh):
 for i,row in enumerate(m):
  for j,s in enumerate(row):rect(x+sw*j,y+sh*i,sw-.65,sh-.7,palette[s])
def key(x,y,n):
 mark(x,y,n,3.25);txt(x+8,y+2.35,{1:'Type 1',2:'Type 2',0:'Query'}[n],7,'AR',ink)
def note(x,y,tag,fill):
 box(x,y,22,26,2,white,mid,.7)
 rect(x+.8,y+.7,20.4,4.2,fill)
 for j,t in enumerate([13,10,12,6]):line(x+5,y+9+j*4,x+5+t,y+9+j*4,'#738A9D',.77)
def section(x,y,w,h,k,s,n):
 j='ABCD'.index(k);e=col[j]
 box(x,y,w,h,5.5,sub[j],faint,.6)
 polygon(arc(x+5.5,y+5.5,5.5,180,270)+arc(x+w-5.5,y+5.5,5.5,270,360)+[(x+w,y+22),(x,y+22)],fades[j])
 circ(x+13,y+11,7.7,e)
 ct(x+13,y+14,k,8.65,'AB',white)
 txt(x+26,y+14,s,8.6,'AB',ink)
 txt(x+w-9,y+14,'('+str(n)+')',8.2,'AB',e,'r')
def axis(x,y,w,h):
 path([(x,y),(x,y+h),(x+w,y+h)],'#7893A6',.7)
def mini(x,y,t):ct(x,y,t,7.5,'AB',navy)
def call(x,y,s):
 box(x-10.5,y-8.6,21,17.2,4.2,white,faint,.78);mark(x,y,s,4.15)
def curl(x,y,side):
 pts=curve([(x+3*side,y-7),(x-.4*side,y-7),(x+2*side,y-1),(x,y),
 (x+2*side,y+1),(x-.4*side,y+7),(x+3*side,y+7)])
 path(pts,navy,.92)
def labelledBars(x,y,lengths,best,sz=36):
 for j,r in enumerate(lengths):
  yy=y+j*18
  mark(x-8,yy,j+1,3.05)
  rect(x,yy-3,sz,6,'#DEE6ED')
  rect(x,yy-3,r*sz,6,[b,o][j])
  if j==best:check(x+sz+6.4,yy)
 line(x,y-6,x,y+24,mid,.65)
def miniature_chart(x,y,w,h,mode):
 for p,q in enumerate(mode):rect(x+p*w/len(mode),y+h*(1-q),.78*w/len(mode),q*h,'#6983A0')
# Bioworkflow

def organ(x,y,s=1):
 def cv(arr):return [(x+s*a,y+s*v) for a,v in curve(arr)]
 # Pancreatic head, lobulated body, narrow tail and schematic duct.
 contour=[(0,18),(-5,14),(-3,4),(1,1),(4,-4),(11,-3),(14,-1),
 (24,-3),(29,-8),(35,-8),(39,-10),(44,-11),(49,-12),(52,-11),(52,-8),(49,-6),
 (45,-2),(41,-1),(36,1),(31,5),(26,4),(23,7),(18,10),(14,6),(12,11),
 (11,17),(9,22),(5,21),(3,22),(1,20),(0,18)]
 polygon(cv(contour),'#F4CAA7','#A85E43',.78)
 for pp in [[(4,14),(7,7),(10,3),(17,3),(27,1),(38,-6),(47,-8)],[(14,4),(13,2),(13,0),(11,-1)],[(23,2),(24,-1),(25,-3),(26,-3)],[(32,-1),(34,0),(35,0),(36,-.4)]]:
  path(cv(pp),'#B27354',.7)
 for xx,yy,rr in [(4,5,1.6),(7,16,1.1),(9,2,1.35),(13,5,1.0),(20,1,1.4),(30,-4,.95),(35,-6,1.2),(40,-6,.8),(17,1,.75)]:
  circ(x+s*xx,y+s*yy,rr*s,'#DB9B79')
def droplet(x,y,s=1):
 def cv(p):return [(x+s*i,y+s*j) for i,j in curve(p)]
 polygon(cv([(0,-14),(-2,-9),(-10,-1),(-10,5),(-10,12),(-5,16),(0,16),(7,16),(11,12),(11,5),(11,-1),(4,-8),(0,-14)]),'#F5C6D2','#8D4866',.82)
 for dx,dy,r0 in [(-3.6,6,2.8),(4.2,4.2,2.1),(2.4,10.8,1.7)]:
  ellipse(x+s*dx,y+s*dy,r0*s,r0*s*.65,-24,'#D77B93','#A7536F',.45)
def monocyte(x,y,s=1):
 ellipse(x,y,7.3*s,7.0*s,-12,'#DBE8F2','#6385A1',.67)
 coords=[(-3.5,-1.6),(-2.8,-4.8),(2.7,-4.6),(3.5,-1.5),(4.1,1.0),(2.4,3.3),(.4,3.8),(-.4,3.8),(-.5,2.6),(.6,1.4),(1.2,-.1),(.4,-1.4),(-1.0,-.6),(-2.0,.1),(-3.8,.2),(-3.5,-1.6)]
 polygon([(x+s*i,y+s*j) for i,j in curve(coords)],'#8982B3','#625F8C',.48)
 for a,v in [(-4.2,2.8),(4.7,1.7),(3.7,-3.6)]:circ(x+a*s,y+v*s,.45*s,'#7C9BB0')
def islet(x,y,s=1):
 # Schematic endocrine cells around a capillary. Positions are not observations.
 ellipse(x,y,19.2*s,16.8*s,-13,'#FCF5EB','#BDA790',.62)
 positions=[(-12,0,0),(-10,-7,1),(-3,-11,0),(5,-11,1),(12,-7,0),(14,0,1),(10,7,0),(4,11,0),(-4,11,1),(-11,7,0),(-5,-3,0),(2,-4,1),(5,3,1),(-3,4,0)]
 for i,j,k in positions:
  r0=s*(3.2 if k else 3.55)
  ellipse(x+i*s,y+j*s,r0*1.1,r0,-30,(b0,o0)[k],(b,o)[k],.4)
  circ(x+i*s-.45*s,y+j*s+.2*s,.92*s,(b,o)[k])




# Directional mechanisms in the four right-hand rows. All glyphs are native
# vector objects. Bars, profiles and cell positions are schematic.
# Each row occupies 208 x 38 pt.
def sr_divider(x,y,h):
    line(x,y+3,x,y+h-3,'#BACAD4',.48)

def sr_record(x,y,w,h,lengths,c):
    path([(x+1.8,y),(x,y),(x,y+h),(x+1.8,y+h)],c,.71)
    path([(x+w-1.8,y),(x+w,y),(x+w,y+h),(x+w-1.8,y+h)],c,.71)
    for j,f in enumerate(lengths):
        yy=y+h*(j+1)/(len(lengths)+1)
        line(x+3.0,yy,x+3.0+(w-6.0)*f,yy,c,.88)

# Four family-level mechanisms for the right-hand part of panel b.
# Glyphs, contours, marker hits, text, formulas and axes are native elements.
# Coordinates are in points within the 208 x 38 pt mechanism strip.
def row_a(x, y, w, h):
    layer('A Fit a reference boundary and score the query cell')
    px,py=x+3.8,y+3.
    edge=curve([(px+24,py),(px+24,py+6),(px+12,py+12),(px+11.5,py+21.)])
    polygon([(px,py)]+edge+[(px,py+21)],'#DAEDF8')
    polygon(edge+[(px+36.,py+21),(px+36.,py)],'#FAE6CF')
    path([(px,py),(px,py+21),(px+36.,py+21)],'#7690A0',.58)
    path(edge,navy,.96)
    for dx,dy,k in [(4,4,1),(10.7,6.0,1),(4.3,16.0,1),
                    (28,6.0,2),(25.2,15.1,2),(18.8,17.3,2)]:
        mark(px+dx,py+dy,k,1.66)
    mark(px+12.3,py+11.7,0,2.75)
    arrow(x+42.6,y+13.7,x+53.4,y+13.7,mid,.87,3.15)
    for j,(length,colour,tint) in enumerate([(21.4,b,'#D8E9F3'),(8.0,o,'#F2E2D0')]):
        yy=y+8.2+j*10.5
        mark(x+60.1,yy,j+1,2.0)
        rect(x+65.7,yy-2.05,25.5,4.1,tint)
        rect(x+65.7,yy-2.05,length,4.1,colour)
    line(x+65.7,y+4.6,x+65.7,y+22.65,'#687F90',.58)
    # Point to the selected class without implying agreement with a true label.
    arrow(x+99.4,y+8.2,x+92.3,y+8.2,navy,.78,2.9)
    ct(x+22.6,y+33.3,'Fit boundary',6.92,'AB',navy)
    ct(x+77.8,y+33.3,'Top score',6.92,'AB',navy)
    layer('A Class score and decision')
    sr_divider(x+103.8,y,36)
    xc = x+(w+104)/2
    maths(xc,y+12.8,'s|_ik|~ = |f|_θ,k|~(|z|_i|~)',10.0)
    theta = next(g for g in reversed(items) if g.get('value') == 'θ,k')
    cx = theta['x']+width('θ',theta['size'],'SI')*.53
    hat_y = theta['y']-theta['size']*.73
    path([(cx-1.05,hat_y),(cx,hat_y-.83),(cx+1.05,hat_y)],ink,.48)
    maths(xc,y+28.2,'ŷ|_i|~ ∈ arg max|_k|~  |s|_ik',9.72)

def row_b(x, y, w, h):
    layer('B Compare class profiles template residuals or latent probabilities')
    # Each row is a gene profile. Using one scale makes the comparison visible.
    tones=['#E4EDF2','#BECFDD','#7596AE','#32637F']
    for j,(symbol,values) in enumerate([(0,(3,1,2,0)),(1,(3,0,2,0)),(2,(0,3,1,2))]):
        yy=y+3.3+7.15*j
        mark(x+4.25,yy+2.65,symbol,1.75 if symbol else 2.0)
        for gene,value in enumerate(values):
            rect(x+9.0+4.6*gene,yy,4.0,5.3,tones[value],'#CDD8DE',.26)
    # Two levels for a marker template and the query's distance to each.
    xx=x+35.6
    for v in (4.65,21.25):
        line(xx,y+v,xx+23.6,y+v,'#64839B',.72)
    qy=y+10.8
    mark(xx+5.5,qy,0,2.3)
    line(xx+8.5,qy,xx+22.5,qy,'#B0BCC7',.48)
    for u,v,tone in [(13.6,4.65,col[1]),(20.25,21.25,'#91A6B6')]:
        line(xx+u,qy,xx+u,y+v,tone,.94)
        line(xx+u-1.6,qy,xx+u+1.6,qy,tone,.79)
        line(xx+u-1.6,y+v,xx+u+1.6,y+v,tone,.79)
    # One inferred query lies in the diagram of two modelled classes.
    ellipse(x+79.6,y+15.7,12.1,6.35,-32,'#DDECF5',b,.74)
    ellipse(x+90.4,y+9.8,10.3,5.65,-32,'#F7E7D5',o,.74)
    mark(x+73.6,y+18.0,1,1.55)
    mark(x+92.5,y+8.5,2,1.59)
    mark(x+80.2,y+15.0,0,2.4)
    for dx,label in [(14.9,'Profiles'),(47.,'Fit cost'),(82.6,'Latent class')]:
        ct(x+dx,y+33.3,label,6.91,'AB',navy)
    layer('B Profile score template cost and conditional class probability')
    sr_divider(x+103.8,y,36)
    xc = x+(w+104)/2
    maths(xc,y+12.8,'~⟨|h|~(|x|_i|~), log |π|_k|~⟩',9.82)
    maths(xc,y+28.2,'~−|E|_ik|~,    |q|_φ|~(|η|_i|~ = |k|~ ∣ |z|_i|~)',9.13)

def row_c(x, y, w, h):
    layer('C Transfer weighted labels or recover marker evidence')
    # Relative line weights show how strongly each reference contributes to the query.
    for dx,dy,k,wt in [(3.8,4.4,1,1.24),(4.6,21.5,2,.60),(23.7,3.8,1,.88)]:
        ex,ey=x+18.0,y+15.8
        dd=hypot(18.0-dx,15.8-dy)
        arrow(x+dx,y+dy,ex-(18.0-dx)*3.15/dd,ey-(15.8-dy)*3.15/dd,b if k==1 else o,wt,2.55)
        mark(x+dx,y+dy,k,1.77)
    mark(x+18.0,y+15.8,0,2.7)
    # The shaded area accumulates only to the illustrated rank cutoff.
    xx=x+35.5
    stairs=[(0,15),(4,15),(4,11),(9,11),(9,7),(15.6,7),(15.6,3.1),(21.8,3.1)]
    stair=[(xx+a,y+2.5+v) for a,v in stairs]
    polygon(stair+[(xx+21.8,y+17.5)],'#9CCDB8')
    path([(xx,y+3.5),(xx,y+17.5),(xx+27.2,y+17.5)],'#7E948B',.58)
    path(stair+[(xx+24.,y+5.6),(xx+24.,y+3.0),(xx+26.9,y+3.0)],col[2],.91)
    for v0,v1 in [(2.8,5.1),(7.2,10.2),(12.4,15.6)]:
        line(xx+21.8,y+v0,xx+21.8,y+v1,'#456D5C',.55)
    for pos in (4,9,15.6,24):
        line(xx+pos,y+20.,xx+pos,y+23.0,col[2],.70)
    # Genes in the shared lens belong to both the observed and curated marker sets.
    a,bx,cy,r=x+79.6,x+87.6,y+13.3,8.
    circ(a,cy,r,'#EFF3F5','#718592',.65)
    circ(bx,cy,r,None,col[2],.72)
    polygon(arc(a,cy,r,-60,60,14)+arc(bx,cy,r,120,240,14),'#65AF92')
    for dx,label in [(14.3,'Transfer'),(49.7,'Rank AUC'),(84.8,'Gene hits')]:
        ct(x+dx,y+33.3,label,6.85,'AB',navy)
    layer('C Linear evidence transfer and thresholded active set')
    sr_divider(x+103.8,y,36)
    xc = x+(w+104)/2
    maths(xc,y+12.8,'S|~ = |W|B',10.02)
    maths(xc,y+28.2,'A|_i|~ = {|k|~ ∈ 𝒞|_m|~ : |s|_ik|~ > |τ|_k|~}',9.5)

def naming_example():
    """Obtain the example from the staged cluster audit, preserving input order."""
    data=root.parent/'fig5'/'data'
    with (data/'paired_marker_audit.csv').open(encoding='utf-8-sig',newline='') as stream:
        markers,=[r['aic_marker_genes'] for r in csv.DictReader(stream)
                  if r['dataset_id']=='D039' and r['aic_cluster']=='0']
    with (data/'cluster_bounds.csv').open(encoding='utf-8-sig',newline='') as stream:
        name,=[r['raw_emitted_name'] for r in csv.DictReader(stream)
               if r['dataset_id']=='D039' and r['method']=='AICellType' and r['cluster']=='0']
    return markers.split('|')[:3],name


def row_d(x, y, w, h):
    layer('D Cluster markers and question yield a cell type name')
    # AICellType, IFNB cluster 0: leading three of ten prompt markers, exact raw name.
    for j,gene in enumerate(naming_example()[0]):
        txt(x+3.3,y+8.2+j*7.25,gene,6.8,'AI',navy)
    arrow(x+30.5,y+13.6,x+36.5,y+13.6,mid,.84,2.6)
    # Plain-language summary of the prompt, rather than a verbatim quotation.
    sx,sy=x+39.6,y+2.45
    polygon([(sx,sy),(sx+15.4,sy),(sx+20.2,sy+4.8),
             (sx+20.2,sy+21.2),(sx,sy+21.2)],white,col[3],.67)
    path([(sx+15.35,sy+.2),(sx+15.35,sy+4.85),(sx+19.9,sy+4.85)],col[3],.44)
    ct(sx+9.6,sy+9.4,'Cell',6.15,'AR',navy)
    ct(sx+10.1,sy+17.1,'type?',6.65,'AR',navy)
    arrow(x+61.6,y+13.6,x+67.05,y+13.6,mid,.84,2.6)
    px,py=x+69.15,y+6.3
    polygon([(px,py),(x+102.2,py),(x+102.2,py+13.5),
             (px+8.45,py+13.5),(px+4.1,py+17.25),
             (px+4.1,py+13.5),(px,py+13.5)],'#FFFDFC','#A06748',.66)
    ct(x+85.65,py+9.3,naming_example()[1],6.36,'AR',navy)
    for dx,label in [(15.,'Markers'),(49.8,'Prompt'),(85.3,'Cell name')]:
        ct(x+dx,y+33.3,label,6.89,'AB',navy)
    layer('D Conditional generation and extraction by cluster')
    sr_divider(x+103.8,y,36)
    xc = x+(w+104)/2
    maths(xc,y+12.8,'t|_b|~ ∼ |p|_θ|~(· ∣ |q|_b|~)',10.02)
    maths(xc,y+28.2,'r|_u|~ = Parse(|t|_b|~, |j|_b|~(|u|~))',9.72)


# Method-specific schematic operators, designed for a 244 x 79 pt interior.
# Inputs, bar lengths, graph positions and profiles are illustrative geometry.
# Source records A01, A02, B02 and B03 in both local mathematical record files.
# A01 ACTINN code/official/actinn_predict.py#L111-L148 and #L229-L264.
# A02 CellTypist code/package/celltypist/models.py#L133-L175 and
#     code/package/celltypist/classifier.py#L480-L500.
# B02 scANVI code/registered_implementation/upstream_HarmonizationSCANVI/scvi/models/scanvi.py#L154-L193
#     and code/scANVI_benchmark_20261025_v1/run_fold.py#L147-L178.
# B03 scSorter code/method/R/cost_calc.R#L11-L34, update_C.R#L19-L46,
#     and update_func.R#L75-L147 for subsequent undecided/unknown processing.

def draw_actinn(x,y,w,h):
    sx,sy=w/244.0,h/79.0
    X=lambda u:x+u*sx
    Y=lambda v:y+v*sy
    S=min(sx,sy)
    layer('ACTINN Aligned reference and query expression')
    ct(X(34.5),Y(8.0),'Aligned expression',7.2,'AB')
    for j,(kind,vals) in enumerate([(1,[.82,.61,.21,.13,.75]),
                                   (2,[.19,.27,.85,.72,.20]),
                                   (0,[.71,.46,.24,.32,.78])]):
        yy=20.0+j*11.0
        mark(X(8.8),Y(yy+2.9),kind,(2.5 if kind else 2.7)*S)
        miniature_chart(X(18.0),Y(yy),41.0*sx,6.3*sy,vals)
    ct(X(34.5),Y(60.0),'Reference + query',7.2,'AR',mid)
    arrow(X(66.0),Y(33.0),X(79.5),Y(33.0),mid,.8*S,3.5*S)

    layer('ACTINN Learned rectified network')
    ct(X(124.0),Y(8.0),'Learned ReLU layers',7.2,'AB')
    cols=[]
    for j,n in enumerate((4,3,3,2)):
        cols.append([(X(87.0+j*21.7),Y(33+(q-(n-1)/2)*8.2)) for q in range(n)])
    for aa,bb in zip(cols,cols[1:]):
        for p in aa:
            for q in bb:line(p[0],p[1],q[0],q[1],'#9FB8CE',.43*S)
    for j,cc in enumerate(cols):
        for px,py in cc:circ(px,py,2.3*S,col[0] if j<3 else b,white,.25*S)
    ct(X(124.0),Y(60.0),'100 → 50 → 25',7.2,'AR',mid)
    arrow(X(159.5),Y(33.0),X(170.0),Y(33.0),mid,.8*S,3.4*S)

    layer('ACTINN Candidate-normalized softmax and top label')
    ct(X(207.5),Y(8.0),'Softmax',7.2,'AB')
    for yy,kind,frac in [(24.3,1,.76),(40.3,2,.24)]:
        mark(X(176.6),Y(yy),kind,2.5*S)
        rect(X(183.4),Y(yy-2.6),31.0*sx,5.2*sy,'#E3EAF0')
        rect(X(183.4),Y(yy-2.6),31.0*frac*sx,5.2*sy,b if kind==1 else o)
    arrow(X(218.5),Y(32.5),X(226.7),Y(32.5),mid,.72*S,2.8*S)
    mark(X(235.3),Y(32.5),1,4.1*S)
    ct(X(207.5),Y(60.0),'Top probability',7.2,'AB')
    layer('ACTINN Principal probability formula')
    maths(X(122.0),Y(75.0),'p|_i|~ = softmax(|s|_i|~)',10.2)


def draw_celltypist(x,y,w,h):
    sx,sy=w/244.0,h/79.0
    X=lambda u:x+u*sx
    Y=lambda v:y+v*sy
    S=min(sx,sy)
    layer('CellTypist Scaled query features')
    ct(X(35.0),Y(8.0),'Scaled expression',7.2,'AB')
    mark(X(8.7),Y(32.5),0,3.5*S)
    miniature_chart(X(20.0),Y(20.7),39.0*sx,24.0*sy,[.78,.51,.19,.67,.37])
    ct(X(35.0),Y(60.0),'Aligned model genes',7.2,'AR',mid)
    arrow(X(66.0),Y(32.5),X(80.1),Y(32.5),mid,.8*S,3.5*S)

    layer('CellTypist Fitted class-specific linear coefficients')
    ct(X(122.0),Y(8.0),'Linear class scores',7.2,'AB')
    # Two coefficient rows with positive and negative signed displacements.
    for yy,kind,values in [(23.3,1,(-.45,.90,.30,-.65,.55)),
                            (40.5,2,(.70,-.30,.85,.20,-.60))]:
        mark(X(87.9),Y(yy),kind,2.4*S)
        line(X(97.0),Y(yy),X(145.0),Y(yy),'#9CAEBB',.55*S)
        for j,value in enumerate(values):
            xx=98.5+j*9.4
            hh=abs(value)*7.7
            rect(X(xx),Y(yy-hh if value>0 else yy),5.4*sx,hh*sy,
                 b if kind==1 else o)
    ct(X(122.0),Y(60.0),'Learned weights + bias',7.2,'AR',mid)
    arrow(X(154.8),Y(32.5),X(168.9),Y(32.5),mid,.8*S,3.5*S)

    layer('CellTypist Independent sigmoid outputs and cell-level decision')
    ct(X(205.3),Y(8.0),'Independent sigmoids',7.2,'AB')
    for yy,kind,frac in [(24.3,1,.82),(40.3,2,.47)]:
        mark(X(175.7),Y(yy),kind,2.5*S)
        rect(X(182.5),Y(yy-2.6),31.0*sx,5.2*sy,'#E3EAF0')
        rect(X(182.5),Y(yy-2.6),31.0*frac*sx,5.2*sy,b if kind==1 else o)
    arrow(X(217.8),Y(32.5),X(226.5),Y(32.5),mid,.72*S,2.8*S)
    mark(X(235.2),Y(32.5),1,4.1*S)
    ct(X(205.9),Y(60.0),'Cell-level top label',7.2,'AB')
    layer('CellTypist Principal logistic score formula')
    maths(X(122.0),Y(75.0),'p|_ik|~ = |σ|~(|s|_ik|~) = |σ|~(|w|_k|^~T|z|_i|~ + |b|_k|~)',9.8)
    # Optional overcluster majority voting is intentionally not depicted here.


def draw_scanvi(x,y,w,h):
    sx,sy=w/244.0,h/79.0
    X=lambda u:x+u*sx
    Y=lambda v:y+v*sy
    S=min(sx,sy)
    layer('scANVI Observed query counts')
    ct(X(33.5),Y(8.0),'RNA counts',7.2,'AB')
    mark(X(8.5),Y(34.1),0,3.4*S)
    miniature_chart(X(20.0),Y(22.1),32.0*sx,24.0*sy,[.81,.13,.64,.30,.49])
    ct(X(33.5),Y(60.0),'Observed counts',7.2,'AR',mid)

    layer('scANVI Generative class and residual variation')
    ct(X(119.5),Y(8.0),'Latent count model',7.2,'AB')
    for xx,yy,sym in [(98.8,20.5,'η'),(138.0,20.5,'v'),(118.5,40.0,'z')]:
        circ(X(xx),Y(yy),6.3*S,white,'#9B7CAF',.7*S)
        ct(X(xx),Y(yy+2.85),sym,9.6,'SI',col[1])
    arrow(X(103.7),Y(25.2),X(112.4),Y(33.5),col[1],.8*S,3.1*S)
    arrow(X(133.2),Y(25.3),X(124.6),Y(33.5),col[1],.8*S,3.1*S)
    # The count-generating arrow points from latent expression back to counts.
    arrow(X(111.8),Y(37.0),X(58.3),Y(28.4),col[1],.8*S,3.1*S)
    maths(X(78.0),Y(23.3),'p|_θ',9.3)

    layer('scANVI Approximate inference and posterior mean')
    # A separate dashed forward route maps the observed counts to latent z.
    for xx0,xx1 in [(58.2,65.8),(69.8,77.4),(81.4,89.0),(93.0,100.6)]:
        line(X(xx0),Y(48.7),X(xx1),Y(48.7),b,.8*S)
    arrow(X(103.1),Y(48.7),X(112.9),Y(44.8),b,.8*S,3.1*S)
    maths(X(78.0),Y(61.0),'q|_φ',9.3)
    ct(X(127.4),Y(60.0),'Posterior mean',7.2,'AR',mid)
    arrow(X(127.4),Y(39.5),X(164.5),Y(32.5),mid,.8*S,3.4*S)

    layer('scANVI Latent class probabilities and native label')
    ct(X(207.6),Y(8.0),'Classifier',7.2,'AB')
    for yy,kind,frac in [(24.3,1,.77),(40.3,2,.23)]:
        mark(X(174.7),Y(yy),kind,2.5*S)
        rect(X(181.5),Y(yy-2.6),31.0*sx,5.2*sy,'#E3EAF0')
        rect(X(181.5),Y(yy-2.6),31.0*frac*sx,5.2*sy,b if kind==1 else o)
    arrow(X(216.5),Y(32.5),X(226.2),Y(32.5),mid,.72*S,2.8*S)
    mark(X(235.0),Y(32.5),1,4.1*S)
    ct(X(207.6),Y(60.0),'Top inferred class',7.2,'AB')
    layer('scANVI Principal posterior-mean prediction formula')
    maths(X(122.0),Y(75.0),'p|_ik|~ = |q|_φ|~(|η|_i|~ = |k|~ ∣ 𝔼[|z|_i|~ ∣ |x|_i|~])',9.7)


def draw_scsorter(x,y,w,h):
    sx,sy=w/244.0,h/79.0
    X=lambda u:x+u*sx
    Y=lambda v:y+v*sy
    S=min(sx,sy)
    layer('scSorter Marker and additional-gene expression')
    ct(X(41.5),Y(8.0),'Marker + other genes',7.2,'AB')
    mark(X(8.4),Y(33.0),0,3.4*S)
    vals=(.76,.29,.62,.45,.21)
    for j,val in enumerate(vals):
        rect(X(21.0+j*7.1),Y(45.0-23.0*val),5.0*sx,23.0*val*sy,
             col[1] if j<2 else '#8DA3B3')
    ct(X(41.5),Y(60.0),'Weighted expression',7.2,'AR',mid)
    arrow(X(66.2),Y(33.0),X(79.5),Y(33.0),mid,.8*S,3.5*S)

    layer('scSorter Flexible fitted marker residuals')
    ct(X(123.0),Y(8.0),'Fitted templates',7.2,'AB')
    line(X(85.5),Y(44.6),X(138.0),Y(44.6),'#A2B0BB',.55*S)
    line(X(87.0),Y(40.4),X(133.2),Y(40.4),col[1],.85*S)
    line(X(87.0),Y(20.5),X(133.2),Y(20.5),col[1],.85*S)
    mark(X(104.0),Y(31.9),0,3.2*S)
    for xx0,xx1 in [(109.2,114.2),(117.2,122.2),(125.2,130.2)]:
        line(X(xx0),Y(31.9),X(xx1),Y(31.9),'#A2B0BB',.55*S)
    # Two possible residuals for this marker, followed by the smaller one.
    for xx,yy0,yy1,edge,weight in [(123.0,20.5,31.9,'#9EADB8',.65),
                                  (132.3,31.9,40.4,col[1],1.15)]:
        line(X(xx),Y(yy0),X(xx),Y(yy1),edge,weight*S)
        line(X(xx-2.2),Y(yy0),X(xx+2.2),Y(yy0),edge,.65*S)
        line(X(xx-2.2),Y(yy1),X(xx+2.2),Y(yy1),edge,.65*S)
    ct(X(150.4),Y(38.0),'Σ',14.5,'SR',col[1])
    ct(X(123.0),Y(60.0),'Smaller marker residual',7.2,'AR',mid)
    arrow(X(157.7),Y(33.0),X(168.5),Y(33.0),mid,.8*S,3.2*S)

    layer('scSorter Minimum total cost and subsequent unknown check')
    ct(X(207.5),Y(8.0),'Lowest total cost',7.2,'AB')
    for yy,kind,frac in [(24.2,1,.28),(40.2,2,.82)]:
        mark(X(175.1),Y(yy),kind,2.5*S)
        rect(X(181.9),Y(yy-2.6),30.2*sx,5.2*sy,'#E3EAF0')
        rect(X(181.9),Y(yy-2.6),30.2*frac*sx,5.2*sy,b if kind==1 else o)
    arrow(X(216.0),Y(32.5),X(226.0),Y(32.5),mid,.72*S,2.8*S)
    mark(X(235.0),Y(32.5),1,4.1*S)
    arrow(X(235.0),Y(39.4),X(235.0),Y(48.0),mid,.68*S,2.7*S)
    ct(X(205.5),Y(60.0),'Then unknown check',7.2,'AB')
    layer('scSorter Principal minimum-cost decision formula')
    maths(X(122.0),Y(75.0),'ŷ|_i|~ ∈ arg min|_k| E|_ik',10.2)


# Four matched-benchmark method interiors, nominally 244 x 79 PDF points.
# Only shared V7 native primitives are used. Parent supplies names/headers,
# current layer, and the semantic colours b/o plus col[2] and col[3].
# Rank r_ig is distinct from the raw emitted name r_u.
# The response t_b is shared by all clusters in request b.
# j_b(u) is the one-based position of cluster u in this request.

_V8_CD_SOURCE_IDS = {
    'draw_aucell': ('C04', 'code/method/R/02_calcAUC.R#L249-L281',
                   'code/shared93/run_dataset.R#L108-L152'),
    'draw_scgate': ('C05', 'code/method/R/utils.R#L150-L213',
                   'code/method/R/main.R#L911-L959'),
    'draw_aicelltype': ('D01', 'code/benchmark/prepare_native.R#L157-L162', 'code/AICellType/R/GetCellType.r#L25-L53',
                      'code/AICellType/R/GetCellType.r#L69-L108'),
    'draw_gptcelltype': ('D05', 'code/GPTCelltype/R/gptcelltype.R#L28-L66',
                       'code/benchmark/run_native.R#L147-L176')
}
_V8_CD_PRINCIPAL_FORMULAS = {
    'C04': r'A_i=\{k:s_{ik}>\tau_k\}',
    'C05': r'A_i=\{k:a_{ik}=1\}',
    'D01': r'r_u=\operatorname{Name}(\operatorname{ParseJSON}(t_b)[j_b(u)])',
    'D05': r'r_u=\operatorname{ParseRow}(t_b,j_b(u))'
}
# Prompt provenance for both D diagrams is
# q_b=Prompt((M_v)_{v in b},c), as in note_records D01/D05.
# AICellType retains names plus explanations, matching integer JSON keys.
# GPTCelltype checks the reply line count and matches input row positions.
# scGate's matched default99 panel used ONE POSITIVE gate per model. Thus the
# rendered branch is UCell -> smoothing -> positive gate -> passing model set.
# The method's optional signed/multilevel gates belong in the caption rather
# than being depicted as operations executed by this matched positive panel.


def _v8cd_frame(x,y,w,h):
    sx,sy=w/244.0,h/79.0
    def P(a,b):return x+a*sx,y+b*sy
    def T(a,b,s,size=7.1,font='AR',colour=None,align='c'):
        xx,yy=P(a,b)
        txt(xx,yy,s,max(7.0,size),font,ink if colour is None else colour,align)
    def M(a,b,s,size=9.8):
        xx,yy=P(a,b);maths(xx,yy,s,max(9.3,size))
    def L(a,b,c,d,colour=mid,lw=.7):
        aa,bb=P(a,b);cc,dd=P(c,d);line(aa,bb,cc,dd,colour,lw)
    def R(a,b,c,d,fill,stroke=None,lw=.6):
        aa,bb=P(a,b);rect(aa,bb,c*sx,d*sy,fill,stroke,lw)
    def C(a,b,r,fill,stroke=None,lw=.6):
        aa,bb=P(a,b);circ(aa,bb,r*min(sx,sy),fill,stroke,lw)
    def A(a,b,c,d,colour=mid,lw=.8,head=3.):
        aa,bb=P(a,b);cc,dd=P(c,d)
        arrow(aa,bb,cc,dd,colour,lw,head*min(sx,sy))
    return P,T,M,L,R,C,A


def _v8cd_prompt(P,T,M,L,R,colour):
    # One batch-level prompt, with its supplied context c.
    R(76,7,31,35,None,colour,.65)
    M(91.5,28,'q|_b',11)
    L(82,34,101,34,'#CBAF9E',.58)


def _v8cd_markers(T,L,R):
    # Two illustrative marker rows in the ordered batch b.
    for row,(key,lengths) in enumerate([('1',[15,11,8]),('2',[11,16,7])]):
        yy=12+row*20
        T(11,yy+6,key,7.2,'AR',mid,'l')
        for j,length in enumerate(lengths):
            R(23,yy+j*4.2,length,2.4,'#6A879E')


def draw_aucell(x,y,w,h):
    """C04. Rank-recovery AUC, separate cutoffs, native set-valued activation."""
    layer('AUCell Rank recovery and separate native cutoffs')
    P,T,M,L,R,C,A=_v8cd_frame(x,y,w,h)
    M(29,13,'r|_ig',9.5)
    for j,length in enumerate([24,18,12]):
        R(17,20+j*7,length,3.5,[b,'#6D9DB6','#B7CBD8'][j])
    T(29,53,'Gene ranks')
    A(48,25,60,25)

    L(67,8,67,39);L(67,39,108,39)
    points=[(67,38),(74,38),(74,29),(89,29),(89,19),(98,19),(98,10),(107,10)]
    for a,c in zip(points,points[1:]):L(*a,*c,b,1.15)
    T(87,53,'Recovery AUC')
    A(113,25,124,25)

    for j,(length,cutoff,colour) in enumerate([(39,23,b),(31,17,o)]):
        yy=14+j*19
        R(133,yy-2,42,5,'#DEE6EC');R(133,yy-2,length,5,colour)
        L(133+cutoff,yy-7,133+cutoff,yy+8,navy,.9)
    T(153,53,'Separate cutoffs')
    A(179,25,190,25)

    for yy,sets in [(12,'~∅'),(26,'~{1}'),(40,'~{1,2}')]:
        M(216,yy,sets,9.5)
    T(216,53,'Active set',7.1,'AB',col[2])
    M(122,74,'A|_i|~ = {|k|~ ∈ 𝒞|_m|~ : |s|_ik|~ > |τ|_k|~}',10.2)


def draw_scgate(x,y,w,h):
    """C05. Executed positive-only gate models after UCell smoothing."""
    layer('scGate Matched positive gating after UCell smoothing')
    P,T,M,L,R,C,A=_v8cd_frame(x,y,w,h)
    T(26,14,'UCell',7.6,'AB',col[2])
    for j,length in enumerate([24,15,20]):R(14,21+j*7,length,3.5,col[2])
    T(27,53,'Rank scores')
    A(47,25,58,25)

    for xx,yy in [(67,13),(86,15),(66,36),(87,36)]:
        L(77,26,xx,yy,'#8AAFA6',.7)
        C(xx,yy,3.1,'#D3E8E1',col[2],.55)
    C(77,26,4.0,col[2]);C(77,26,1.25,white)
    T(77,53,'Smooth scores')
    A(96,25,108,25)

    # One positive gate per separately specified reference-class model.
    R(122,8,38,32,None,col[2],.75)
    T(141,21,'+',11.0,'AB',col[2])
    L(129,28,153,28,col[2],.85)
    T(141,38,'Pure',7.0,'AB',col[2])
    T(141,53,'Positive gate')
    A(166,25,180,25)

    for yy,sets in [(12,'~∅'),(26,'~{1}'),(40,'~{1,2}')]:
        M(213,yy,sets,9.5)
    T(213,53,'Passing models',7.0,'AB',col[2])
    M(122,74,'A|_i|~ = {|k|~ ∈ 𝒞|_m|~ : |a|_ik|~ = 1}',10.2)


def draw_aicelltype(x,y,w,h):
    """D01. Parse JSON by one-based input row and retain the name field."""
    layer('AICellType Batch reply parsed by JSON row key')
    P,T,M,L,R,C,A=_v8cd_frame(x,y,w,h)
    _v8cd_markers(T,L,R)
    T(29,53,'Marker batch')
    A(48,25,65,25,col[3])
    _v8cd_prompt(P,T,M,L,R,col[3])
    T(91.5,53,'Batch + context')
    A(114,25,128,25,col[3])

    # Deliberately reversed displayed reply-key order demonstrates key matching.
    # 1 and 2 index rows in the illustrative request.
    M(153,10,'t|_b',9.5)
    T(135,24,'{"2":"…",',7.3,'SR',col[3],'l')
    T(140,40,'"1":"…"}',7.3,'SR',col[3],'l')
    T(153,53,'JSON reply')
    A(174,21,207,35,col[3],.65,2.6)
    A(174,37,207,18,col[3],.65,2.6)
    T(216,21,'1',7.6,'AR',col[3]);L(224,18,237,18,'#6A879E',1.1)
    T(216,38,'2',7.6,'AR',col[3]);L(224,35,237,35,'#6A879E',1.1)
    T(214,53,'Match row keys',7.0,'AB',col[3])
    M(122,74,'r|_u|~ = Name(ParseJSON(|t|_b|~)[|j|_b|~(|u|~)])',10.0)


def draw_gptcelltype(x,y,w,h):
    """D05. Check batch reply line count, then match ordered input rows."""
    layer('GPTCelltype Batch reply matched to ordered input rows')
    P,T,M,L,R,C,A=_v8cd_frame(x,y,w,h)
    for row,lengths in enumerate([[15,11,8],[11,16,7]]):
        yy=12+row*20
        T(11,yy+6,str(row+1),7.2,'AR',mid,'l')
        for j,length in enumerate(lengths):R(23,yy+j*4.2,length,2.4,'#6A879E')
    T(29,53,'Ordered markers',7.0)
    A(48,25,65,25,col[3])
    _v8cd_prompt(P,T,M,L,R,col[3])
    T(91.5,53,'Batch + context')
    A(114,25,128,25,col[3])

    M(153,10,'t|_b',9.5)
    for yy in [20,37]:
        L(136,yy,168,yy,'#6A879E',1.05)
        L(136,yy+4,158,yy+4,'#B3C4D0',.6)
    T(153,53,'Reply lines')
    for row,yy in enumerate([20,37]):
        A(175,yy,202,yy,col[3],.65,2.6)
        T(216,yy+2.5,str(row+1),7.6,'AR',col[3])
        L(224,yy,237,yy,'#6A879E',1.1)
    T(213,53,'Count + order',7.1,'AB',col[3])
    M(122,74,'r|_u|~ = ParseRow(|t|_b|~, |j|_b|~(|u|~))',10.0)


# Shared typography and palette for the overview and the enlarged method diagrams.
from reportlab.pdfbase.ttfonts import TTFont
pdfmetrics.registerFont(TTFont('SB',str(Path(os.environ['WINDIR'])/'Fonts'/'cambriab.ttf')))
W,H=600.,450.
col=['#71418A','#175DA8','#087449','#A4480D']
fades=['#F6F0F8','#EFF5FB','#EDF7F0','#FFF5EA']
ink='#182A38';navy='#152C40';mid='#465D6E';white='#FFFFFF'
b='#096EAF';o='#BA530A';aqua='#68B9E7';peach='#F1A45D'
METHOD_PAIRS=[('A01','ACTINN','A02','CellTypist'),('B02','scANVI','B03','scSorter'),('C04','AUCell','C05','scGate'),('D01','AICellType','D05','GPTCelltype')]
FAMILIES=['Learned discriminant functions','Class profiles and latent models','Evidence aggregation and propagation','Conditional text generation']
COUNTS=[10,3,8,6]
def label_at(x,y,value,size=8,colour=navy):
    txt(x,y,value,size,'AB',colour)
def small_frame(x,y,w,h,fill,edge):
    box(x,y,w,h,5.0,fill,edge,.63)
def matrixmini(x,y,grid,size,tones):
    hm(x,y,grid,tones,size,size)
def mr(x,y,toks,size=10):
    maths(x,y,toks,size)
def curve_profile(x,y,vals,scale=1.0):
    path([(x+i*3.0*scale,y-v*scale) for i,v in enumerate(vals)],mid,.64)
def graphmini(x,y):
    pts=[(1,8),(11,1),(18,14),(27,6),(34,16),(20,25)]
    for a0,b1 in ((0,1),(0,2),(1,2),(1,3),(2,3),(2,4),(3,4),(2,5),(4,5)):
        p,q=pts[a0],pts[b1];line(x+p[0],y+p[1],x+q[0],y+q[1],'#95AABD',.66)
    for n,(u,v) in enumerate(pts):circ(x+u,y+v,1.95,('#78ACBC','#477EA4','#A1BDC6')[n%3],'#3F657D',.45)
def matrix_profile(x,y):
    matrixmini(x,y,[[3,1,0,1,2,4],[4,2,0,0,1,2],[0,1,4,3,1,0],[0,2,3,4,2,1],[3,3,0,1,1,3]],4.5,['#E7EFF7','#CEE2F1','#A1C8E7','#639BCD','#326EAA'])
def mtextleft(x,y,toks,size=9):maths(x,y,toks,size,'l')
def stack_record(x,y,wd,edge):
    path([(x+2,y),(x,y),(x,y+10),(x+2,y+10)],edge,.6)
    path([(x+wd-2,y),(x+wd,y),(x+wd,y+10),(x+wd-2,y+10)],edge,.6)
    for j,f in enumerate((.85,.58)):line(x+3,y+3.5+j*3.3,x+3+(wd-6)*f,y+3.5+j*3.3,edge,.65)

def draw_family_structure(draw, x, y):
    # Family prototypes use a 208-point strip. The two columns scale about
    # their own origins to keep paths isotropic and the formula scripts aligned.
    start = len(items)
    draw(0., 0., 208., 36.)
    block = items[start:]
    icon_group = block[0]['group']
    for item in block:
        is_icon = item['group'] == icon_group
        scale = 1.07 if is_icon else 1.055
        left = x if is_icon else x+159.4-156.*scale
        kind = item['type']
        if kind == 'path' and not is_icon:
            points = item['points']
            if len(points)==2 and all(abs(px-103.8)<.001 for px,py in points):
                item['points'] = [(x+110.7,y+2.7),(x+110.7,y+37.1)]
                continue
        # Only the second equation receives the added interline clearance.
        first_y = item['points'][0][1] if kind=='path' else item['y']
        top = y if is_icon else y+.3+(2.15 if first_y>20.0 else 0.)
        if kind == 'path':
            item['points'] = [(left+px*scale,top+py*scale) for px,py in item['points']]
        else:
            item['x'] = left+item['x']*scale
            item['y'] = top+item['y']*scale
            if kind == 'text':
                item['size'] *= scale
                item['width'] *= scale
            else:
                item['w'] *= scale
                item['h'] *= scale
        if kind!='text':
            item['lw'] *= scale


# One marked cell is traced through the illustrative score-based branch.
EXAMPLE_EXPRESSION = [
    [2,3,1,0,0,1,4,1], [3,4,1,0,1,2,3,1],
    [1,1,0,3,4,2,1,0], [0,1,2,4,3,1,0,1],
    [0,1,3,4,2,2,0,1], [2,3,0,1,1,0,4,2],
]
EXPRESSION_TONES = ['#EDF3F9','#CCDFEF','#A5C9E9','#6BA4D4','#3877B6']
def example_expression(x,y,side,star_x,star_size):
    matrixmini(x,y,EXAMPLE_EXPRESSION,side,EXPRESSION_TONES)
    row_y=y+2*side
    rect(x-.45,row_y-.24,8*side-.05,side-.05,None,'#203E52',.7)
    mark(star_x,row_y+(side-.5)/2,0,star_size)

def cell_neighbours(x,y):
    # The centres and edges are shared between query and reference neighbours.
    neighbours=[(-14,-5),(-10,7),(5,-8),(15,5)]
    for dx,dy in neighbours:line(x,y,x+dx,y+dy,'#77929E',.88)
    for dx,dy in neighbours:circ(x+dx,y+dy,2.0,'#C0D3DC','#527485',.65)
    mark(x,y,0,2.9)

def input_material():
    layer('a Input data and available information')
    small_frame(5,13,114,313,white,'#A2ACB5')
    txt(11,28,'a',12,'AB',navy)
    ct(62,32,'Input data',13.0,'SB',ink)
    ct(62,54,'Query expression',8.8,'AB',navy)
    mr(62,69,'X|^~Q',12)
    ct(62,83,'Genes',7.45,'AR',mid)
    arrow(32,88.2,92,88.2,navy,.67,3.1)
    example_expression(32,93,7.5,22,2.65)
    # A single, neutral cell glyph attaches to the row traced throughout the figure.
    line(92.3,111.5,98.3,111.5,'#77929E',.8)
    ellipse(104.8,111.5,5.9,4.7,-18,'#E4EFF2','#537C8B',.75)
    ellipse(104.0,111.8,2.6,1.85,-26,'#779AAB','#496F80',.49)
    ct(62,151.0,'One row per cell',7.8,'AR',mid)
    line(12,161.7,112,161.7,'#D2DCE3',.48)
    ct(61,177.4,'Information for method m',8.1,'AB',navy)
    mr(61,191.9,'~𝒦|_m',11.75)
    for top in (199,230,261,292):
        small_frame(11.5,top,100.5,25.5,'#F8FAFB','#D6DFE5')

    txt(16,210,'Labelled',7.6,'AB',ink)
    txt(16,219.1,'reference',7.6,'AB',ink)
    for yy,kind,values in [(206.1,1,[.78,.95,.22,.40]),(217,2,[.21,.38,.90,.78])]:
        tone=(b,o)[kind-1]
        mark(68.5,yy,kind,2.35)
        line(75,yy+3.3,103,yy+3.3,'#AABAC2',.43)
        for j,val in enumerate(values):
            rect(76+j*7,yy+3.1-val*7,4.1,val*7,tone)

    txt(16,241,'Marker',7.6,'AB',ink)
    txt(16,250.1,'sets',7.6,'AB',ink)
    for x,g in [(78,'g|_1'),(88,'g|_2'),(98,'g|_3')]:mr(x,237.4,g,7.1)
    for yy,kind,entries in [(242.5,1,[1,0,1]),(250.1,2,[0,1,1])]:
        mark(68.5,yy,kind,2.1)
        for j,belongs in enumerate(entries):
            tone=(b,o)[kind-1]
            rect(75.4+10*j,yy-2.3,5.2,4.6,tone if belongs else white,
                 tone if belongs else '#B9C8CF',.51)

    txt(16,276.3,'Neighbours',7.6,'AB',ink)
    cell_neighbours(85,274)
    txt(16,307.3,'Tissue context',7.6,'AB',ink)
    # A compact metadata field makes the kind of contextual information explicit.
    box(74,298.8,31,12.5,2.0,white,'#8DA8B5',.67)
    ct(89.5,307.4,'Blood',7.4,'AR',navy)

def worked_example():
    layer('a Worked example using class scores')
    # The same matrix and selected row appear in the input panel.
    example_expression(150.0,89.2,3.8,145.3,1.74)
    arrow(182.8,101.3,203.0,101.3,mid,.84,3.5)
    mr(193,94.7,'T|_m',9)
    box(205.7,81.8,83.0,34.8,3.0,white,'#B9CBD8',.57)
    for xx,yy,cat in [(215.6,93.7,1),(221.7,88.8,1),(222.2,103.5,1),(230,108.9,1),
                       (234.6,91.8,1),(259.5,103.6,2),(266.9,109.2,2),(266.1,96.1,2),
                       (278.7,100.1,2),(273.7,89.6,2)]:
        mark(xx,yy,cat,1.95)
    mark(231.6,99.1,0,3.05)
    arrow(292.0,101.3,312.0,101.3,mid,.84,3.5)
    mr(302.1,94.7,'I|_m',9)
    for yy,cat,fraction in [(92.8,1,.82),(106.1,2,.31)]:
        mark(318.5,yy,cat,2.55)
        rect(325.2,yy-2.4,22.8,4.8,'#E0E7EA')
        rect(325.2,yy-2.4,22.8*fraction,4.8,(b,o)[cat-1])
    ct(166,124.2,'Same query cell',7.15,'AR',mid)
    ct(247.5,124.2,'Feature space',7.15,'AR',mid)
    ct(332.5,124.2,'Class scores',7.15,'AR',mid)

def report_objects():
    layer('a Reporting units')
    ct(249,244,'What can the method report?',9.3,'SB','#214E75')
    for x in (193.5,248,303):line(x,251,x,303,'#CFDAE4',.45)
    # A single query receives one class symbol or, separately, a set of active types.
    mark(151.6,267,0,3.15)
    arrow(157.2,267,168,267,mid,.74,3)
    mark(175.1,267,1,4.05)
    ct(164,286,'Cell label',7.55,'AB',ink);mr(164,301,'ŷ|_i',10.3)
    mr(206.5,271.0,'~{',15.8)
    mark(215.7,266.8,1,2.8);mark(227.5,266.8,2,2.65)
    mr(237.0,271.0,'~}',15.8)
    ct(221.5,286,'Active set',7.55,'AB',ink);mr(221.5,301,'A|_i',10.3)
    # A single tile indexes one group from each study, as in a cross-study AUROC matrix.
    ct(284.5,257.1,'Study 2',6.75,'AR',mid)
    txt(251.4,270.9,'Study 1',6.75,'AR',mid)
    matrixmini(277.5,259.8,[[1,4],[3,2]],7.8,['#EFF1F6','#DAE6EF','#BED2E2','#8DAAC0','#587C9B'])
    rect(284.9,259.4,7.75,7.8,None,navy,.85)
    ct(275,286,'Group pair',7.55,'AB',ink);ct(275,301,'AUROC',7.65,'AR',ink)
    # One name belongs to the bracketed cluster as a whole.
    for dx,dy in ((0,0),(3.7,-4.3),(6,1),(1.5,4.9)):
        circ(308.8+dx,266.6+dy,1.60,'#7896A6','#486879',.44)
    path([(316.4,259.5),(318.2,259.5),(318.2,273.4),(316.4,273.4)],mid,.6)
    arrow(319.3,266.5,323.4,266.5,mid,.70,2.4)
    box(324.2,260.7,36.5,11.7,1.6,white,'#B27954',.65)
    ct(342.4,268.6,naming_example()[1],7.0,'AR',navy)
    ct(331,286,'Cluster name',7.55,'AB',ink);mr(331,301,'r|_u',10.3)


def intro_page():
    input_material()

    layer('a Unified annotation framework')
    small_frame(135,13,229,313,'#F5F8FC','#2965A0')
    ct(249.5,32,'Unified annotation framework',13.0,'SB',ink)
    for place,kind in ((178,1),(233,2),(287,0)):key(place,43.4,kind)
    arrow(120,160,133.8,160,'#7B8895',1.03,4.1)
    ct(166.5,60,'Expression',8.2,'AB',navy);ct(249,60,'Representation',8.2,'AB',navy);ct(332,60,'Native output',8.2,'AB',navy)
    mr(166.4,75,'X|^~Q',10.9);mr(249,75,'Z|_m',10.9);mr(332,75,'O|_m',10.9)
    worked_example()
    layer('a Transformation inference and reporting')

    ct(249,139,'Transformation, inference and reporting',9.5,'SB','#214E75')
    box(145.5,148,208,76.7,3.5,white,'#8CABB8',.71)
    lines=[('Transform','Z|_m|~ = |T|_m|~(|X|^~Q|~, |~𝒦|_m|~)'),('Infer','O|_m|~ = |I|_m|~(|Z|_m|~, |~𝒦|_m|~)'),('Report','R|_m|~ = |D|_m|~(|O|_m|~)')]
    for j,(lab,formula) in enumerate(lines):
        yy=166+j*23.4
        txt(153,yy,lab,7.3,'AB',mid)
        mtextleft(202,yy+1,formula,11.5)
        if j<2:line(151,yy+8,347.5,yy+8,'#E0E8ED',.45)
    report_objects()

    line(148,311,351,311,'#D1DCE4',.44)
    ct(249.5,320,'i  cell     g  gene     k  candidate type     u  cluster',6.9,'AR',mid)

    layer('b Four mathematical structures')
    txt(377,13,'b',12,'AB',navy)
    txt(390,13,'Four structures across 27 methods',10.1,'SB',navy)
    rdraw=[row_a,row_b,row_c,row_d]

    family_lines = [(('ACTINN', 'CellTypist', 'Garnett', 'SingleCellNet', 'scAnnotatR'), ('scDeepSort', 'scFTAT', 'scGAA', 'scIMGCN', 'scPML')), (('SciBet', 'scANVI', 'scSorter'),), (('Azimuth', 'Seurat', 'MetaNeighbor', 'AUCell'), ('scGate', 'scType', 'scCATCH', 'SCSA')), (('AICellType', 'AnnDictionary', 'CASSIA'), ('DeepCellSeek', 'GPTCelltype', 'scExtract'))]
    benchmarked = {pair[i] for pair in METHOD_PAIRS for i in (1,3)}
    family_heights = (76.9,67.3,76.9,76.9)
    roster_size = 7.85
    y=18.7
    for j,(kind,draw,lines,card_h) in enumerate(zip('ABCD',rdraw,family_lines,family_heights)):
        x=377.
        layer('b '+kind+' Classification')
        small_frame(x,y,218.2,card_h,fades[j],col[j])
        branch=y+card_h/2
        line(364.2,branch,x,branch,col[j],.83)
        circ(370.8,branch,1.65,col[j])
        txt(x+6.3,y+11.45,kind,10.1,'AB',col[j])
        txt(x+17,y+11.45,FAMILIES[j],9.55,'SB',col[j])
        txt(x+211,y+11.45,str(COUNTS[j]),8.6,'AB',col[j],'r')
        draw_family_structure(draw,x+4.8,y+13.8)
        layer('b '+kind+' Reviewed methods')
        line(x+5.8,y+54.5,x+212.2,y+54.5,col[j],.45)
        for n,method_line in enumerate(lines):
            pos=x+7
            baseline=y+63.85+8.35*n
            for i,name in enumerate(method_line):
                face='AB' if name in benchmarked else 'AR'
                pos+=txt(pos,baseline,name,roster_size,face,ink if name in benchmarked else '#415465')
                if i+1<len(method_line):
                    pos+=txt(pos,baseline,', ',roster_size,'AR',mid)
                elif n+1<len(lines):
                    pos+=txt(pos,baseline,',',roster_size,'AR',mid)
            assert pos <= x+211.5, (kind,method_line,pos-x)
        y+=card_h+3.1


    draw_benchmark_examples()


def tiny_method_icon(i, x, y):
    """Draw the benchmark mechanism in a 54 by 16 point native-vector strip."""
    def points(offsets):
        return [(x + u, y + v) for u, v in offsets]

    def link(u0, u1, v=.8):
        arrow(x+u0, y+v, x+u1, y+v, mid, .78, 2.95)

    def category_bars(rates, bar_x=35.0, length=17.0):
        # A common baseline makes the two classes directly comparable.
        for kind, v, rate in [(1,-3.55,rates[0]),(2,5.15,rates[1])]:
            mark(x+bar_x-4.6,y+v,kind,1.84)
            rect(x+bar_x,y+v-1.65,length,3.3,'#DCE4EA')
            rect(x+bar_x,y+v-1.65,length*rate,3.3,(b,o)[kind-1])

    if i == 0:
        # The classifier couples its two illustrated class probabilities in one bar.
        layers = [[(1.6,-3.5),(1.6,5.3)],[(10.2,-5.6),(10.2,.6),(10.2,6.8)],
                  [(19.0,-3.5),(19.0,5.3)]]
        for source,target in zip(layers,layers[1:]):
            for u,v in source:
                for a,h in target:
                    line(x+u,y+v,x+a,y+h,'#A799B1',.52)
        for u,v in layers[0]:
            circ(x+u,y+v,1.48,white,col[0],.65)
        for u,v in layers[1]:
            circ(x+u,y+v,1.36,col[0])
        for kind,(u,v) in enumerate(layers[2],start=1):
            mark(x+u,y+v,kind,1.77)
        link(23.6,29.8)
        bar_x,bar_w=32.2,20.0
        split=bar_w*.67
        rect(x+bar_x,y+.8,split,4.9,b)
        rect(x+bar_x+split,y+.8,bar_w-split,4.9,o)
        line(x+bar_x+split,y+.8,x+bar_x+split,y+5.7,white,.66)
        mark(x+bar_x+split/2,y-3.35,1,1.63)
        mark(x+bar_x+(bar_w+split)/2,y-3.35,2,1.63)

    elif i == 1:
        # Every one-vs-rest classifier has its own sigmoid and probability scale.
        for v,kind,fraction in [(-3.55,1,.73),(5.15,2,.51)]:
            off = v-2.9
            mark(x+1.35,y+v,kind,1.69)
            sigmoid=curve(points([(5.3,off+5.9),(11.7,off+5.9),(10.0,off),(16.5,off)]))
            path(sigmoid,col[0],.98)
            link(19.2,28.65,v)
            rect(x+31.4,y+v-1.62,20.8,3.24,'#DCE4EA')
            rect(x+31.4,y+v-1.62,20.8*fraction,3.24,(b,o)[kind-1])

    elif i == 2:
        # Use the mean of the illustrative posterior density for the class readout.
        density=curve(points([(0,6.25),(6.4,6.25),(7.6,-5.7),(12,-5.7),
                              (16.4,-5.7),(17.6,6.25),(24,6.25)]))
        polygon(density+[(x+24,y+6.65),(x,y+6.65)],'#D6EAF7')
        path(density,col[1],.92)
        line(x,y+6.65,x+24,y+6.65,'#778B9C',.58)
        line(x+12,y-5.4,x+12,y+6.65,col[1],.96)
        link(25.8,30.65)
        category_bars((.74,.26),bar_x=38.2,length=14.)

    elif i == 3:
        # The star is a query marker value. Fitted class costs are minimised.
        for level in [-5.05,6.25]:
            line(x,y+level,x+20.0,y+level,'#809CAF',.79)
        mark(x+6.7,y-1.3,0,2.22)
        line(x+10.5,y-1.3,x+17.3,y-1.3,'#82929D',.53)
        for u,level,tone in [(13.0,-5.05,col[1]),(16.8,6.25,'#70899C')]:
            line(x+u,y-1.3,x+u,y+level,tone,.88)
            line(x+u-1.05,y+level,x+u+1.05,y+level,tone,.80)
        link(23.0,29.3)
        category_bars((.28,.84),bar_x=36.8,length=15.4)

    elif i == 4:
        # All three encodings share the rank axis: rug, recovery curve and truncated area.
        hits=[6.7,15.9,24.0,44.0]
        cutoff=36.0
        levels=[5.35,2.65,-.05,-2.75,-5.45]
        steps=[(1.0,levels[0])]
        for n,hit in enumerate(hits):
            steps.extend([(hit,levels[n]),(hit,levels[n+1])])
        steps.append((52.0,levels[-1]))
        shaded=steps[:7]+[(cutoff,levels[3]),(cutoff,levels[0])]
        polygon(points(shaded),'#AED8C5')
        path(points([(1.0,-6.3),(1.0,5.35),(52,5.35)]),'#708494',.60)
        path(points(steps),col[2],1.07)
        for hit in hits:
            line(x+hit,y+5.5,x+hit,y+8.0,col[2],1.02)
        for v0,v1 in [(-6.0,-4.8),(-3.65,-2.45),(-1.3,-.1),(1.05,2.25),(3.4,5.25)]:
            line(x+cutoff,y+v0,x+cutoff,y+v1,'#516774',.69)

    elif i == 5:
        # Neighbour scores contribute to the smoothed score subjected to a positive gate.
        nodes=[(1.75,-4.45,'#98C8B3'),(2.7,5.9,'#509E80'),(17.3,-4.9,'#438F72'),
               (17.9,6.0,'#AFD1C2')]
        for u,v,tone in nodes:
            line(x+u,y+v,x+9.5,y+.9,'#75958A',.80)
        for u,v,tone in nodes:
            circ(x+u,y+v,1.72,tone,'#4F806D',.57)
        circ(x+9.5,y+.9,2.65,'#2D886B','#245F4E',.64)
        link(22.0,29.15)
        rect(x+31.6,y+1.8,9.8,3.8,'#DCE4E7')
        rect(x+41.4,y+1.8,10.8,3.8,'#AFD9C3')
        line(x+41.4,y-.9,x+41.4,y+7.7,'#355F50',.95)
        polygon(points([(44.9,-5.3),(50.1,-5.3),(47.5,-.8)]),col[2])
        circ(x+47.5,y+3.7,1.5,col[2],white,.39)

    else:
        # Numbers index request rows in both diagrams. JSON entries may arrive out of order.
        rows=(-3.4,5.15)
        keyed=(i==6)
        left_order=(2,1) if keyed else (1,2)
        lengths={1:6.2,2:9.0}
        if keyed:
            for u,sign in [(0,1),(22,-1)]:
                outline=curve(points([(u+2.7*sign,-6.3),(u+.65*sign,-6.3),
                    (u+1.3*sign,-1.1),(u,.8),(u+1.3*sign,2.0),
                    (u+.65*sign,7.65),(u+2.7*sign,7.65)]))
                path(outline,col[3],.74)
        else:
            path(points([(2.35,-6.25),(.1,-6.25),(.1,7.8),(2.35,7.8)]),mid,.70)
        for n,v in zip(left_order,rows):
            if keyed:
                txt(x+4.2,y+v+2.22,str(n),7.2,'AB',col[3])
                rect(x+11,y+v-.65,lengths[n],1.3,'#718695')
            else:
                rect(x+4.5,y+v-.83,lengths[n]+7.2,1.66,'#718695')
        for idx,n in enumerate(left_order):
            v0=rows[idx]
            v1=rows[n-1]
            tone=col[3] if n==1 else '#596F80'
            arrow(x+24.1,y+v0,x+37.15,y+v1,tone,.82,2.72)
        for n,v in enumerate(rows,start=1):
            txt(x+39.1,y+v+2.22,str(n),7.2,'AB',col[3])
            rect(x+45.85,y+v-.76,lengths[n]*.70,1.52,'#718695')


def draw_benchmark_examples():
    layer('b Eight benchmarked methods')
    small_frame(5,331.5,590,113.5,white,'#A4AFB8')
    ct(300,345.0,'Eight benchmarked methods',11.2,'SB',navy)
    txt(586,344.5,'Shown in bold in the four lists above',7.7,'AR',mid,'r')
    headings = ('Discriminants', 'Class models', 'Evidence aggregation', 'Text generation')
    methods = (
        ('Joint normalisation', 'p|_i|~ = softmax(|s|_i|~)'),
        ('Separate sigmoids', 'p|_ik|~ = |σ|~(|w|_k|^~T|z|_i|~ + |b|_k|~)'),
        ('Classify latent mean', 'p|_ik|~ = |q|_φ|~(|η|_i|~ = |k|~ ∣ 𝔼[|z|_i|~ ∣ |x|_i|~])'),
        ('Minimise fit cost', 'ŷ|_i|~ ∈ arg min|_k| E|_ik'),
        ('Area to rank cutoff', 'A|_i|~ = {|k|~ ∈ 𝒞|_m|~ : |s|_ik|~ > |τ|_k|~}'),
        ('Smooth, then gate', 'A|_i|~ = {|k|~ ∈ 𝒞|_m|~ : |a|_ik|~ = 1}'),
        ('Match JSON row keys', 'r|_u|~ = Name(ParseJSON(|t|_b|~)[|j|_b|~(|u|~)])'),
        ('Match by row order', 'r|_u|~ = ParseRow(|t|_b|~, |j|_b|~(|u|~))'),
    )
    for j, (_, first, _, second) in enumerate(METHOD_PAIRS):
        left = 11.0 + 147.05 * j
        layer('b Benchmarked group ' + 'ABCD'[j])
        if j:
            line(left-4.5,350,left-4.5,440,'#CAD5DE',.54)
        txt(left+4,359.5,'ABCD'[j],9.5,'AB',col[j])
        txt(left+18,359.5,headings[j],8.6,'SB',col[j])
        line(left+4,363.0,left+137,363.0,col[j],.61)
        line(left+4,402.1,left+137,402.1,'#D8E1E6',.42)
        for row, name in enumerate((first,second)):
            index = 2*j+row
            top = 365.4 + 39.0*row
            caption, formula = methods[index]
            layer('b Benchmark ' + name)
            tiny_method_icon(index,left+5.2,top+10.6)
            txt(left+65,top+9.1,name,8.8,'AB',ink)
            txt(left+65,top+18.8,caption,7.38 if index==6 else 7.55,'AR',mid)
            maths(left+69.7,top+32.3,formula,9.40 if index==6 else 10.15)

def detail_page():
    layer('b Eight selected methods and notation')
    txt(7,19,'Inference steps of the eight benchmarked methods',14.5,'SB',navy)
    txt(7.1,33,'Two methods per structure',8.1,'AR',mid)
    for x,n in ((365,1),(418,2),(473,0)):key(x,29.75,n)
    line(6,39,594,39,'#A4B3BF',.65)
    functions=[(draw_actinn,draw_celltypist),(draw_scanvi,draw_scsorter),(draw_aucell,draw_scgate),(draw_aicelltype,draw_gptcelltype)]
    slabel=[['Learned','discriminant','functions'],['Class profiles','and latent','models'],['Evidence','aggregation','and propagation'],['Conditional','text','generation']]
    for j,(spec,pair) in enumerate(zip(METHOD_PAIRS,functions)):
        y=44+j*97
        layer('b Method pair '+str(j+1))
        box(6,y,588,93,3.7,white,'#BFCBD3',.55)
        rect(6.4,y+.35,68.0,92.3,fades[j])
        rect(6.4,y+.35,2.0,92.3,col[j])
        txt(14,y+23,'ABCD'[j],17,'SB',col[j])
        for a,l in enumerate(slabel[j]):txt(14,y+37.2+10.4*a,l,7.4,'AB',ink)
        line(331,y+5.5,331,y+87.5,'#D6E0E5',.53)
        for jj,(id,name,draw) in enumerate(zip((spec[0],spec[2]),(spec[1],spec[3]),pair)):
            x=80 if jj==0 else 342
            layer('b Method heading '+name)
            txt(x+2,y+12,id,7.1,'AB',col[j]);txt(x+24.0,y+12,name,9.6,'SB',navy)
            draw(x,y+14,244,79)
    layer('b Method units')
    ct(253,444.4,'i  query cell       g  gene       k  candidate type       u  cluster       b  ordered batch',7.2,'AR',mid)
    maths(395,444.4,'j|_b|~(|u|~)',8.2)
    txt(405.4,444.4,'one-based input row',7.2,'AR',mid)

def render(name, title):
 scene=dict(w=W,h=H,items=items)
 (root/'temp'/(name+'_scene.json')).write_text(json.dumps(scene,ensure_ascii=False),encoding='utf8')
 c=Canvas(str(root/(name+'.pdf')),pagesize=(W,H),invariant=True)
 c.setTitle(title)
 c.setAuthor('');c.setLineJoin(1)
 svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W*25.4/72}mm" height="{H*25.4/72}mm" viewBox="0 0 {W} {H}"><title>{html.escape(title)}</title>']
 last=None
 for k in items:
  if k['group']!=last:
   if last:svg.append('</g>')
   last=k['group'];svg.append('<g id="'+last.replace(' ','_')+'">')
  tag=k['type'];x=k.get('x');y=k.get('y')
  if tag=='text':
   col=k['color'];font=k['ttf'];fs=k['size'];v=k['value']
   c.setFillColor(HexColor(col));c.setFont(font,fs);c.drawString(x,H-y,v)
   style=(' font-style="italic"' if k['italic'] else '')+(' font-weight="bold"' if k['bold'] else '')
   svg.append(f'<text x="{x}" y="{y}" xml:space="preserve" font-family="{k["font"]}" font-size="{fs}" fill="{col}"{style}>{html.escape(v)}</text>')
  else:
   stroke=k['stroke'];fill=k['fill'];lw=k['lw']
   if stroke:c.setLineWidth(lw);c.setStrokeColor(HexColor(stroke))
   if fill:c.setFillColor(HexColor(fill))
   style=f'stroke="{stroke or "none"}" fill="{fill or "none"}" stroke-width="{lw}" stroke-linejoin="round"'
   kw=dict(fill=int(bool(fill)),stroke=int(bool(stroke)))
   if tag=='path':
    a=c.beginPath();pts=k['points']
    a.moveTo(pts[0][0],H-pts[0][1])
    for b,d in pts[1:]:a.lineTo(b,H-d)
    if k['closed']:a.close()
    c.drawPath(a,**kw)
    nv='polygon' if k['closed'] else 'polyline';s=' '.join('%g,%g'%tuple(v) for v in pts)
    svg.append(f'<{nv} points="{s}" {style}/>')
   else:
    w,h=k['w'],k['h']
    if tag=='rect':
     c.rect(x,H-y-h,w,h,**kw)
     svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" {style}/>')
    else:
     c.ellipse(x,H-y-h,x+w,H-y,**kw)
     svg.append(f'<ellipse cx="{x+w/2}" cy="{y+h/2}" rx="{w/2}" ry="{h/2}" {style}/>')
 c.showPage();c.save();svg += ['</g>','</svg>']
 (root/(name+'.svg')).write_text('\n'.join(svg),encoding='utf8')
 doc=fitz.open(root/(name+'.pdf'))
 # Correct non-BMP ToUnicode encoding in older ReportLab versions.
 for dx in range(1,doc.xref_length()):
  if not doc.xref_is_stream(dx):continue
  st=doc.xref_stream(dx)
  if b'begincmap' in st:
   updated=re.sub(rb'<([0-9A-Fa-f]{5,6})>',lambda m:b'\x3c'+chr(int(m.group(1),16)).encode('utf-16-be').hex().upper().encode()+b'\x3e',st)
   if updated!=st: doc.update_stream(dx,updated)
 doc.saveIncr();doc.close()
 doc=fitz.open(root/(name+'.pdf'))
 assert len(doc[0].get_text())>200
 doc[0].get_pixmap(dpi=600).save(root/(name+'.png'))
 doc[0].get_pixmap(dpi=170).save(root/'temp'/(name+'_preview.png'))
 print(len(items),'elements',len([q for q in items if q['type']=='text']),'text items')

if __name__=='__main__':
 intro_page()
 render('Figure_1', 'Four mathematical structures for single-cell annotation')
 items.clear()
 detail_page()
 render('Supplementary_method_detail', 'Inference steps of the eight benchmarked methods')
