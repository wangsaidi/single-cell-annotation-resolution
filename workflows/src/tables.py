from pathlib import Path
import csv
import hashlib
import json
import re
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
from xml.sax.saxutils import escape
import xml.etree.ElementTree as ET

def typed(s,field):
    if s=='': return None
    if field in ('ari_lower_fraction','ari_upper_fraction','balanced_exact'): return s
    if s in ('True','False'): return s=='True'
    try:
        n=float(s)
    except ValueError:
        return s
    return int(n) if n.is_integer() else n

def data_rows(item,root):
    with (root/item['src']).open(encoding='utf-8-sig', newline='') as inp:
        read=csv.reader(inp)
        fields=next(read)
        assert fields==item['fields'], item['src']
        body=[[typed(s,k) for k,s in zip(fields,row,strict=True)] for row in read]
    assert len(body)==item['rows']
    assert hashlib.sha256(json.dumps(body,ensure_ascii=False).encode()).hexdigest()==item['data_sha256'], item['src']
    for r,row in enumerate(body,5):
        yield f'<x:row r="{r}" ht="22" customHeight="1">'
        for j,(v,style) in enumerate(zip(row,item['style'],strict=True)):
            c=f'<x:c r="{chr(65+j)}{r}" s="{style}"'
            if v is None:
                yield c+' />'
                continue
            if type(v)==bool:
                kind='b'
                v=int(v)
            elif type(v)==str:
                kind='str'
                v=escape(v)
            else:
                kind='n'
            yield c+f' t="{kind}"><x:v>{v}</x:v></x:c>'
        yield '</x:row>'


def build(dest,root):
    with ZipFile(root/'templates/tables_layout.zip') as layout,ZipFile(dest,'w',compression=ZIP_DEFLATED) as target:
        sources=json.loads(layout.read('sources.json'))
        for k in sorted(layout.namelist()):
            if k.endswith('.json'):continue
            xml=layout.read(k)
            if b'@@ROWS@@' in xml:
                ix=int(re.search(r'sheet([0-9]+)',k)[1])-22
                xml=xml.replace(b'@@ROWS@@',''.join(data_rows(sources[ix],root)).encode())
            ET.fromstring(xml)
            target.writestr(ZipInfo(k,(2026,12,13,0,0,0)),xml,compress_type=ZIP_DEFLATED)
    print('Rebuilt 36 numbered tables and two navigation sheets.')
