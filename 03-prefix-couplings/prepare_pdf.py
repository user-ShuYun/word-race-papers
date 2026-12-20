"""Add an explicit Unicode map for GB1 fonts when needed for text extraction.

Usage: python prepare_pdf.py prefix-zh.pdf manuscript.pdf
Requires pypdf and pdfminer.six. No drawings or page geometry are changed.
"""
import logging
from pathlib import Path
import re
import sys
from pdfminer.cmapdb import CMapDB
from pypdf import PdfReader, PdfWriter
from pypdf.generic import DecodedStreamObject, NameObject


def populate(reader):
    ids, fonts = set(), {}
    for page in reader.pages:
        names = set()
        for name, ref in page['/Resources']['/Font'].items():
            font = ref.get_object()
            if font.get('/Encoding') != '/Identity-H' or '/ToUnicode' in font:
                continue
            cid = font['/DescendantFonts'][0].get_object()
            info = cid['/CIDSystemInfo']
            if info.get('/Registry') == 'Adobe' and info.get('/Ordering') == 'GB1':
                names.add(str(name))
                fonts[id(font)] = font
        current = ''
        for args, op in page.get_contents().operations:
            if op == b'Tf':
                current = str(args[0])
            if current in names and op in {b'Tj', b'TJ'}:
                for s in (args[0] if op == b'TJ' else args):
                    if not isinstance(s, (bytes, str)):
                        continue
                    data = s.original_bytes if isinstance(s, str) else bytes(s)
                    assert len(data) % 2 == 0
                    ids.update(int.from_bytes(data[i:i+2], 'big') for i in range(0,len(data),2))
    return ids, list(fonts.values())


def unicode_map(ids):
    table = CMapDB.get_unicode_map('Adobe-GB1').cid2unichr
    body = [
        '/CIDInit /ProcSet findresource begin', '12 dict begin', 'begincmap',
        '/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def',
        '/CMapName /GB1UsedToUCS def', '/CMapType 2 def',
        '1 begincodespacerange', '<0000> <FFFF>', 'endcodespacerange']
    ids = sorted(ids)
    for i in range(0, len(ids), 80):
        subset = ids[i:i+80]
        body.append(f'{len(subset)} beginbfchar')
        for cid in subset:
            code = table[cid].encode('utf-16-be').hex().upper()
            body.append(f'<{cid:04X}> <{code}>')
        body.append('endbfchar')
    body.extend(['endcmap', 'CMapName currentdict /CMap defineresource pop', 'end', 'end', ''])
    obj = DecodedStreamObject()
    obj.set_data('\n'.join(body).encode('ascii'))
    return obj.flate_encode()


def build(source, dest):
    if source.resolve() == dest.resolve():
        raise ValueError('provide a separate output path')
    logging.getLogger('pypdf').setLevel(logging.ERROR)
    reader = PdfReader(source)
    ids, fonts = populate(reader)
    if fonts:
        stream = unicode_map(ids)
        for font in fonts:
            font[NameObject('/ToUnicode')] = stream
    writer = PdfWriter(clone_from=reader)
    writer.write(dest)
    final = PdfReader(dest)
    assert len(reader.pages) == len(final.pages)
    for a, b in zip(reader.pages, final.pages):
        assert a.get_contents().get_data() == b.get_contents().get_data()
    full = re.sub(r'\s+', '', ''.join(pg.extract_text() for pg in final.pages))
    for phrase in ['有限状态伯努利工厂最优前缀耦合的三分律', '双向排名算法',
                   '多项式位时间', '用随机游走独立核对', '复现方法与结论边界']:
        assert phrase in full, phrase
    print(f'{len(final.pages)} pages, {len(fonts)} GB1 fonts, {len(ids)} CIDs. Text checks passed.')


if __name__ == '__main__':
    build(Path(sys.argv[1]), Path(sys.argv[2]))

