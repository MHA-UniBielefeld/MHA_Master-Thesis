from pathlib import Path
import pypdfium2 as pdfium
from pypdf import PdfReader
from PIL import Image, ImageDraw

out=Path('build/introduction_review')
for name in ['einleitung','main']:
    doc=pdfium.PdfDocument(str(out/(name+'.pdf')))
    reader=PdfReader(out/(name+'.pdf'))
    print(name,len(doc),'pages')
    for start in range(0,len(doc),12):
        sheet=Image.new('RGB',(1500,2200),'#dddddd')
        draw=ImageDraw.Draw(sheet)
        for i in range(start,min(start+12,len(doc))):
            page=doc[i]
            im=page.render(scale=.8).to_pil().convert('RGB')
            im.thumbnail((480,520))
            x=(i-start)%3*500+(500-im.width)//2
            y=(i-start)//3*550+24
            sheet.paste(im,(x,y));draw.text((x,y-18),str(i+1),fill='black')
            if name=='einleitung':
                page.render(scale=1.4).to_pil().save(out/f'intro_page_{i+1:02}.png')
        sheet.save(out/f'{name}_contact_{start//12}.png')
    for i,p in enumerate(reader.pages):
        t=p.extract_text() or ''
        if '??' in t: print('UNRESOLVED',name,i+1)
        if name=='einleitung': print(i+1,len(t),t[:85].replace('\n',' '))
