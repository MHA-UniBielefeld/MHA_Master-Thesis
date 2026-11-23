"""Losslessly rewrite large figure PDFs, verifying decoded image bytes and rendering."""
from pathlib import Path
import hashlib
import json
import shutil
import zlib
from pypdf import PdfReader, PdfWriter
from pypdf.generic import NameObject
import pypdfium2 as pdfium

backup = Path('build/overleaf_size/original_figures')
backup.mkdir(parents=True, exist_ok=True)
report = []
for path in sorted(Path('figures').rglob('*.pdf')):
    if path.stat().st_size < 1_000_000:
        continue
    original = backup / path.relative_to('figures')
    original.parent.mkdir(parents=True, exist_ok=True)
    if original.exists():
        raise RuntimeError(f'Backup already exists: {original}')
    shutil.copy2(path, original)
    reader = PdfReader(path)
    writer = PdfWriter()
    writer.clone_document_from_reader(reader)
    modified = 0
    for obj in writer._objects:
        if not hasattr(obj, 'get') or obj.get('/Subtype') != '/Image':
            continue
        filters = obj.get('/Filter')
        if filters is None or 'DCTDecode' in str(filters) or 'JPXDecode' in str(filters):
            continue
        raw = obj.get_data()
        encoded = zlib.compress(raw, 9)
        if len(encoded) >= len(obj._data):
            continue
        obj._data = encoded
        obj[NameObject('/Filter')] = NameObject('/FlateDecode')
        obj.pop('/DecodeParms', None)
        if obj.get_data() != raw:
            raise RuntimeError(f'Image bytes changed: {path}')
        modified += 1
    temporary = path.with_suffix('.optimized.pdf')
    writer.write(temporary)
    before, after = path.stat().st_size, temporary.stat().st_size
    if after < before:
        a, b = pdfium.PdfDocument(str(path)), pdfium.PdfDocument(str(temporary))
        if len(a) != len(b):
            raise RuntimeError('Page count changed')
        for i in range(len(a)):
            pa, pb = a[i], b[i]
            ba, bb = pa.render(scale=1), pb.render(scale=1)
            if ba.to_pil().tobytes() != bb.to_pil().tobytes():
                raise RuntimeError(f'Render changed: {path}, page {i+1}')
            ba.close(); bb.close(); pa.close(); pb.close()
        a.close(); b.close()
        temporary.replace(path)
    else:
        temporary.unlink()
        after = before
    report.append({'file': str(path), 'before': before, 'after': after,
                   'rewritten_images': modified, 'render_identical': True,
                   'original_sha256': hashlib.sha256(original.read_bytes()).hexdigest()})
    print(f'{path}: {before} -> {after}', flush=True)
Path('build/overleaf_size/compression_report.json').write_text(json.dumps(report, indent=2))
