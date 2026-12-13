"""Export a point-coordinate scene to native editable Visio and a native PDF.

Usage
    python visio_export.py scene.json out.vsdx proof.pdf

Coordinates are points, with a top-left origin. A text item's y is its actual
typographic baseline, not the top of its bounding box. Each text item is one
unwrapped native text shape. Contiguous items sharing group become one native
editable group, in scene order. No artwork is imported or rasterised.

Requirements are Windows Python, pywin32 and PyMuPDF. Visio must be registered.
The exporter creates an isolated invisible COM instance, calibrates the requested
font/style/size baselines on a temporary synthetic page, draws the scene, saves
VSDX, reopens it natively and exports the reopened document as PDF. A PDF audit
sidecar records baseline errors, fonts, groups and timings.
"""
from __future__ import annotations

import argparse
from collections import OrderedDict
import gc
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import tempfile
import time
import unicodedata
import zipfile
import xml.etree.ElementTree as ET

import pythoncom
import win32com.client
import pymupdf


FONTS = {'Arial': 'Arial', 'Cambria': 'Cambria', 'Cambria Math': 'Cambria Math'}
PT = 72.0


def number(v, name, positive=False, nonnegative=False):
    v = float(v)
    if not math.isfinite(v) or (positive and v <= 0) or (nonnegative and v < 0):
        raise ValueError(f'{name} must be finite' + (' and positive' if positive else ''))
    return v


def colour(v):
    if v is None:
        return None
    if not isinstance(v, str) or not re.fullmatch(r'#[0-9A-Fa-f]{6}', v):
        raise ValueError(f'Expected #RRGGBB or null, got {v!r}')
    return 'RGB(%d,%d,%d)' % tuple(int(v[i:i+2], 16) for i in (1, 3, 5))


def style_key(item):
    return (item['font'], float(item['size']), bool(item.get('bold', False)),
            bool(item.get('italic', False)))


def validate(scene):
    if not isinstance(scene, dict) or not isinstance(scene.get('items'), list):
        raise ValueError('Scene must contain w, h and an items array')
    scene['w'] = number(scene['w'], 'scene.w', positive=True)
    scene['h'] = number(scene['h'], 'scene.h', positive=True)
    groups_seen = set()
    current = None
    for index, item in enumerate(scene['items']):
        kind = item.get('type')
        if kind not in ('text', 'rect', 'oval', 'path'):
            raise ValueError(f'Item {index} has unsupported primitive type {kind!r}')
        if not isinstance(item.get('group'), str):
            raise ValueError(f'Item {index} needs a group string')
        if item['group'] != current:
            if item['group'] in groups_seen:
                raise ValueError(f'Group {item["group"]!r} is not contiguous')
            groups_seen.add(item['group'])
            current = item['group']
        if kind == 'path':
            pts = item.get('points')
            if not isinstance(pts, list) or len(pts) < 2:
                raise ValueError(f'Path {index} needs at least two points')
            item['points'] = [[number(p[0], 'path.x'), number(p[1], 'path.y')] for p in pts]
            if len({tuple(p) for p in item['points']}) < 2:
                raise ValueError(f'Path {index} has no nonzero segment')
            item['closed'] = bool(item.get('closed', False))
        else:
            item['x'] = number(item['x'], f'item {index}.x')
            item['y'] = number(item['y'], f'item {index}.y')
        if kind in ('rect', 'oval'):
            item['w'] = number(item['w'], 'shape.w', positive=True)
            item['h'] = number(item['h'], 'shape.h', positive=True)
        if kind == 'text':
            if not isinstance(item.get('value'), str) or '\n' in item['value'] or '\r' in item['value']:
                raise ValueError(f'Text {index} must be a single string without line breaks')
            if item.get('font') not in FONTS:
                raise ValueError(f'Text {index} font must be Arial, Cambria or Cambria Math')
            item['size'] = number(item['size'], 'text.size', positive=True)
            item['width'] = number(item['width'], 'text.width', nonnegative=True)
            colour(item.get('color', '#000000'))
        else:
            colour(item.get('fill'))
            colour(item.get('stroke'))
            item['lw'] = number(item.get('lw', 1), 'line width', nonnegative=True)
    return scene


class CellWriter:
    """Cache native cell SRC indices and set a shape's format in one COM call."""
    def __init__(self):
        self.src = {}
        self.kept_cells = []
        self.batches = 0

    def set(self, shape, values):
        stream = []
        formulas = []
        for name, formula in values.items():
            if name not in self.src:
                cell = shape.CellsU(name)
                self.src[name] = (cell.Section, cell.Row, cell.Column)
                self.kept_cells.append(cell)
            stream.extend(self.src[name])
            formulas.append(str(formula))
        if not stream:
            return
        # Visio's type library specifies SAFEARRAY(short) and SAFEARRAY(variant).
        # With type-information dispatch pywin32 must receive plain sequences,
        # rather than nesting explicit VARIANT wrappers inside typed arrays.
        shape.SetFormulas(tuple(stream), tuple(formulas), 10)
        self.batches += 1


def appearance(item):
    fill = colour(item.get('fill'))
    stroke = colour(item.get('stroke'))
    result = {'FillPattern': '1' if fill else '0', 'LinePattern': '1' if stroke else '0',
              'BeginArrow': '0', 'EndArrow': '0', 'LineWeight': f'{item.get("lw", 1):.12g} pt'}
    if fill:
        result['FillForegnd'] = fill
    if stroke:
        result['LineColor'] = stroke
    return result


def text_shape(page, writer, item, height_pt, correction=(0., 0.)):
    """Position the native text using a calibrated single-line baseline."""
    size = float(item['size'])
    dx, dy = correction
    left = float(item['x']) - dx
    top = float(item['y']) - size - dy
    width = max(float(item['width']), .1)
    box_h = max(2*size + 2, 4)
    sh = page.DrawRectangle(left/PT, (height_pt-top-box_h)/PT,
                            (left+width)/PT, (height_pt-top)/PT)
    sh.Text = item['value']
    fmt = {
        'LinePattern': '0', 'FillPattern': '0',
        'LeftMargin': '0 pt', 'RightMargin': '0 pt', 'TopMargin': '0 pt', 'BottomMargin': '0 pt',
        'Para.HorzAlign': '0', 'Para.SpBefore': '0 pt', 'Para.SpAfter': '0 pt',
        'Para.IndFirst': '0 pt', 'Para.IndLeft': '0 pt', 'Para.IndRight': '0 pt',
        'VerticalAlign': '0', 'Char.Font': f'FONT("{item["font"]}")',
        'Char.AsianFont': f'FONT("{item["font"]}")',
        'Char.ComplexScriptFont': f'FONT("{item["font"]}")',
        'Char.LangID': '1033', 'Char.Pos': '0',
        'Char.Size': f'{size:.12g} pt',
        'Char.Style': str(int(bool(item.get('bold')))+2*int(bool(item.get('italic')))),
        'Char.Color': colour(item.get('color', '#000000')) or 'RGB(0,0,0)',
        'HideText': 'TRUE' if item.get('color', '#000000') is None else 'FALSE',
        # A small invisible guard plus TEXTWIDTH prevents a wrapping edge case
        # when native Office metrics differ from the caller's ReportLab width.
        'Width': f'MAX({width:.12g} pt,TEXTWIDTH(TheText))+2 pt',
        'Height': f'{box_h:.12g} pt', 'LocPinX': 'Width/2', 'LocPinY': 'Height/2',
        'PinX': f'{left:.12g} pt+Width/2',
        'PinY': f'{height_pt-top:.12g} pt-Height/2',
        'TxtWidth': 'Width', 'TxtHeight': 'Height',
        'TxtPinX': 'Width/2', 'TxtPinY': 'Height/2',
        'TxtLocPinX': 'TxtWidth/2', 'TxtLocPinY': 'TxtHeight/2'}
    writer.set(sh, fmt)
    return sh


def set_page(page, w, h):
    page.NameU = 'Editable_scene'
    page.PageSheet.CellsU('PageWidth').FormulaU = f'{w:.12g} pt'
    page.PageSheet.CellsU('PageHeight').FormulaU = f'{h:.12g} pt'
    page.PageSheet.CellsU('PageScale').FormulaU = '1 in'
    page.PageSheet.CellsU('DrawingScale').FormulaU = '1 in'


def pdf_chars(path):
    """Return normalised Unicode and an origin/font record for every character."""
    doc = pymupdf.open(path)
    if len(doc) != 1:
        raise RuntimeError(f'Expected one drawing page in native PDF, got {len(doc)}')
    page = doc[0]
    chars = []
    refs = []
    for span in page.get_texttrace():
        for code, glyph, origin, bbox in span['chars']:
            value = chr(code) if 0 <= code <= 0x10ffff else '\ufffd'
            normalized = unicodedata.normalize('NFKC', value)
            for c in normalized:
                chars.append(c)
                refs.append({'x': float(origin[0]), 'y': float(origin[1]),
                             'font': span['font'], 'size': float(span['size']),
                             'char': value, 'glyph': int(glyph), 'bbox': list(bbox)})
    size = (float(page.rect.width), float(page.rect.height))
    doc.close()
    return ''.join(chars), refs, size


def calibrate(app, styles, directory):
    """Export an independent synthetic page to measure Office's font baselines."""
    if not styles:
        return {}, []
    doc = app.Documents.AddEx('', 0, 64 | 128)
    page = doc.Pages.Item(1)
    row_h = max(32., max(k[1] for k in styles)*2.8)
    w = max(720., max(k[1] for k in styles)*30 + 60)
    h = max(100., row_h*len(styles)+40)
    # Visio prints page extents on a 0.24-point grid.
    w, h = (round(value / .24) * .24 for value in (w, h))
    set_page(page, w, h)
    writer = CellWriter()
    rows=[]
    for i, key in enumerate(styles):
        font, size, bold, italic = key
        prefix=f'VCal{i:04d}'
        baseline=20+row_h*i+size
        item={'type':'text','group':'Calibration','x':20.,'y':baseline,
              'value':prefix+' AgpqM0123','font':font,'size':size,'bold':bold,'italic':italic,
              'width':w-40,'color':'#000000'}
        text_shape(page,writer,item,h)
        rows.append((key,prefix,baseline))
    app.DeferRecalc = False
    path=Path(directory)/'font_baselines.pdf'
    doc.ExportAsFixedFormat(1,str(path),1,0)
    text,refs,pagesize=pdf_chars(path)
    if abs(pagesize[0]-w)>.05 or abs(pagesize[1]-h)>.05:
        raise RuntimeError(f'Native PDF changed point scale on calibration page {pagesize} vs {(w,h)}')
    correction={};audit=[]
    for key,prefix,baseline in rows:
        pos=text.find(prefix)
        if pos<0:
            raise RuntimeError(f'Cannot find calibration text for {key}')
        r=refs[pos]
        correction[key]=(r['x']-20,r['y']-baseline)
        audit.append({'font':key[0],'size':key[1],'bold':key[2],'italic':key[3],
                      'x_offset_pt':correction[key][0],'baseline_offset_pt':correction[key][1],
                      'pdf_font':r['font']})
    writer.kept_cells.clear()
    page=None
    doc.Saved=True
    doc.Close()
    return correction,audit


def safe_group(name, index):
    s=re.sub(r'[^A-Za-z0-9_]+','_',name).strip('_') or 'Scene'
    return f'G{index:03d}_{s[:100]}'


def group_shapes(page, shapes, label, index):
    selection=page.CreateSelection(0)
    for shape in shapes:
        selection.Select(shape,2)
    group=selection.Group()
    group.NameU=safe_group(label,index)
    return {'name':label,'native_name':group.NameU,'shape_id':int(group.ID),
            'primitive_n':len(shapes),'native_children_n':int(group.Shapes.Count)}


def export_scene(scene, out_vsdx, proof_pdf):
    start=time.perf_counter()
    pythoncom.CoInitialize()
    app=None;doc=None;writer=None
    timing={};groups=[];baselines=[];native_text=[]
    out_vsdx=Path(out_vsdx).resolve();proof_pdf=Path(proof_pdf).resolve()
    out_vsdx.parent.mkdir(parents=True,exist_ok=True)
    proof_pdf.parent.mkdir(parents=True,exist_ok=True)
    try:
        app=win32com.client.DispatchEx('Visio.Application')
        app.Visible=False
        app.AlertResponse=6
        for name,value in [('EventsEnabled',False),('ScreenUpdating',False),('UndoEnabled',False)]:
            try:setattr(app,name,value)
            except pythoncom.com_error:pass
        timing['isolated_com_startup']=time.perf_counter()-start
        t=time.perf_counter()
        styles=list(OrderedDict((style_key(i),None) for i in scene['items'] if i['type']=='text'))
        with tempfile.TemporaryDirectory(prefix='visio_calibration_',dir=proof_pdf.parent) as td:
            corrections,baselines=calibrate(app,styles,td)
        timing['synthetic_font_calibration']=time.perf_counter()-t
        t=time.perf_counter()
        doc=app.Documents.AddEx('',0,64 | 128)
        page=doc.Pages.Item(1)
        set_page(page,scene['w'],scene['h'])
        writer=CellWriter()
        app.DeferRecalc=True
        active_group=None;children=[]
        for index,item in enumerate(scene['items']):
            if active_group is not None and item['group']!=active_group:
                groups.append(group_shapes(page,children,active_group,len(groups)+1))
                children=[]
            active_group=item['group']
            kind=item['type']
            if kind=='text':
                sh=text_shape(page,writer,item,scene['h'],corrections.get(style_key(item),(0,0)))
                native_text.append({'item_index':index,'value':item['value'],'font':item['font'],
                                    'size':item['size'],'font_cell_id':int(sh.CellsU('Char.Font').ResultIU),
                                    'native_width_pt':sh.CellsU('Width').ResultIU*PT,
                                    'provided_width_pt':item['width']})
            elif kind in ('rect','oval'):
                args=(item['x']/PT,(scene['h']-item['y']-item['h'])/PT,
                      (item['x']+item['w'])/PT,(scene['h']-item['y'])/PT)
                sh=page.DrawRectangle(*args) if kind=='rect' else page.DrawOval(*args)
                writer.set(sh,appearance(item))
            else:
                pts=item['points'][:]
                if item['closed'] and pts[0]!=pts[-1]:pts=pts+[pts[0]]
                if len(pts)==2:
                    sh=page.DrawLine(pts[0][0]/PT,(scene['h']-pts[0][1])/PT,
                                     pts[1][0]/PT,(scene['h']-pts[1][1])/PT)
                else:
                    stream=tuple(v for xy in pts for v in (xy[0]/PT,(scene['h']-xy[1])/PT))
                    sh=page.DrawPolyline(stream,0)
                writer.set(sh,appearance(item))
            sh.NameU=f'I{index+1:05d}_{kind}'
            children.append(sh)
            if index and index%100==0:print(f'Created {index+1} native primitives',file=sys.stderr,flush=True)
        if children:
            groups.append(group_shapes(page,children,active_group,len(groups)+1))
        app.DeferRecalc=False
        timing['native_drawing_and_grouping']=time.perf_counter()-t
        t=time.perf_counter()
        doc.SaveAs(str(out_vsdx))
        writer.kept_cells.clear()
        children=[];sh=None;page=None
        doc.Close();doc=None
        timing['native_save']=time.perf_counter()-t
        t=time.perf_counter()
        # This verifies that Visio itself can reopen the VSDX before proof export.
        doc=app.Documents.OpenEx(str(out_vsdx),64 | 128 | 8 | 2 | 256)
        page=doc.Pages.Item(1)
        reopened_groups=int(page.Shapes.Count)
        doc.ExportAsFixedFormat(1,str(proof_pdf),1,0)
        doc.Close();doc=None;page=None
        timing['native_reopen_and_pdf_export']=time.perf_counter()-t
        app.Quit();app=None
    finally:
        if writer is not None:writer.kept_cells.clear()
        if doc is not None:
            try:doc.Saved=True;doc.Close()
            except Exception:pass
        if app is not None:
            try:app.DeferRecalc=False;app.Quit()
            except Exception:pass
        gc.collect()
        pythoncom.CoUninitialize()
    timing['total_com_seconds']=time.perf_counter()-start
    report=package_and_pdf_audit(scene,out_vsdx,proof_pdf)
    report.update({'timing_seconds':timing,'groups':groups,'reopened_top_level_group_n':reopened_groups,
                   'font_baseline_calibration':baselines,'native_text_shapes':native_text,
                   'set_formulas_batch_calls':writer.batches if writer else 0,
                   'width_policy':'MAX(provided width, native TEXTWIDTH) + 2 pt, zero text margins',
                   'stacking_policy':'scene order, native grouping immediately after each contiguous group'})
    sidecar=proof_pdf.with_suffix('.audit.json')
    sidecar.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    summary={k:report[k] for k in ['native_group_n','native_primitive_n','raster_media_n','pdf_pages',
                                  'expected_text_n','matched_text_n','max_baseline_error_pt','max_x_error_pt',
                                  'wrapped_text_n','missing_or_substituted_glyph_n','timing_seconds']}
    summary.update({'vsdx':str(out_vsdx),'pdf':str(proof_pdf),'audit':str(sidecar)})
    return summary


def package_and_pdf_audit(scene, vsdx, pdf):
    ns={'v':'http://schemas.microsoft.com/office/visio/2012/main'}
    with zipfile.ZipFile(vsdx) as z:
        media=[n for n in z.namelist() if n.startswith('visio/media/') and not n.endswith('/')]
        page_xml=ET.fromstring(z.read('visio/pages/page1.xml'))
        shapes=page_xml.findall('.//v:Shape',ns)
        groups=[s for s in shapes if s.attrib.get('Type')=='Group']
        primitives=[s for s in shapes if s.attrib.get('Type')!='Group']
    text,chars,size=pdf_chars(pdf)
    rows=[];missing=0;wrapped=0
    for index,item in enumerate(scene['items']):
        if item['type']!='text' or not item['value'] or item.get('color','#000000') is None:
            continue
        needle=unicodedata.normalize('NFKC',item['value'])
        found=[];pos=text.find(needle)
        while pos>=0:
            first=chars[pos]
            found.append((math.hypot(first['x']-item['x'],first['y']-item['y']),pos))
            pos=text.find(needle,pos+1)
        if not found:
            rows.append({'item_index':index,'text':item['value'],'matched':False})
            missing+=1
            continue
        _,pos=min(found)
        span=chars[pos:pos+len(needle)]
        first=span[0]
        line_range=max(c['y'] for c in span)-min(c['y'] for c in span)
        iswrapped=line_range>max(.1,item['size']*.1)
        wrapped+=int(iswrapped)
        rows.append({'item_index':index,'text':item['value'],'matched':True,
                     'baseline_error_pt':first['y']-item['y'],'x_error_pt':first['x']-item['x'],
                     'baseline_range_within_text_pt':line_range,'wrapped':iswrapped,
                     'pdf_fonts':sorted({c['font'] for c in span}),
                     'requested_font':item['font'],'requested_size':item['size']})
    baseline=max((abs(r['baseline_error_pt']) for r in rows if r['matched']),default=0.)
    xerr=max((abs(r['x_error_pt']) for r in rows if r['matched']),default=0.)
    replacement=sum(c['char'] in ('\ufffd','\x00') or
                    (c['glyph']==0 and not c['char'].isspace()) for c in chars)
    report={'canvas_width_pt':scene['w'],'canvas_height_pt':scene['h'],'native_group_n':len(groups),
            'native_primitive_n':len(primitives),'raster_media_n':len(media),'raster_media_members':media,
            'pdf_pages':1,'pdf_width_pt':size[0],'pdf_height_pt':size[1],
            'pdf_canvas_size_matches':abs(size[0]-scene['w'])<.05 and abs(size[1]-scene['h'])<.05,
            'expected_text_n':len(rows),'matched_text_n':len(rows)-missing,
            'max_baseline_error_pt':baseline,'max_x_error_pt':xerr,'wrapped_text_n':wrapped,
            'missing_or_substituted_glyph_n':missing+replacement,'text_pdf_audit':rows,
            'vsdx_sha256':hashlib.sha256(Path(vsdx).read_bytes()).hexdigest(),
            'pdf_sha256':hashlib.sha256(Path(pdf).read_bytes()).hexdigest()}
    if len(primitives)!=len(scene['items']):
        raise RuntimeError(f'Native primitive count changed {len(primitives)} vs {len(scene["items"])}')
    if media:
        raise RuntimeError('Unexpected imported or raster media in a native-only scene')
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scene',type=Path)
    parser.add_argument('out_vsdx',type=Path)
    parser.add_argument('proof_pdf',type=Path)
    args=parser.parse_args()
    scene=validate(json.loads(args.scene.read_text(encoding='utf-8-sig')))
    summary=export_scene(scene,args.out_vsdx,args.proof_pdf)
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
