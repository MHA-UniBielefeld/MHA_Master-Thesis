"""Fetch DOI metadata for the references used in the LC-MS chapter.
Claim support is audited separately in CITATION_AUDIT.md.
"""
import json, urllib.request, urllib.parse, concurrent.futures, re, time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
keys='Yoshida2016 Palm2019 Beech2022 Hwang2023 Thomsen2023 Sasoh2006 Fukuhara2008 Erickson2022 AmbroseDempster2023 Heinks2025 Djapovic2023 Schuer2019 Nash2024 Tian2023'.split()
records=json.loads((ROOT/'analysis/ms_figures/literature_review/sources.json').read_text(encoding='utf-8'))
selected=[r for r in records if r['key'] in keys]
cache=ROOT/'analysis/ms_figures/literature_review/crossref';cache.mkdir(exist_ok=True)
def fetch(r):
 if (cache/(r['key']+'.json')).exists():return r['key'],json.loads((cache/(r['key']+'.json')).read_text(encoding='utf-8'))
 doi=r['url'].split('doi.org/')[-1]
 req=urllib.request.Request('https://api.crossref.org/works/'+urllib.parse.quote(doi,safe=''),headers={'User-Agent':'ThesisReferenceAudit/1.0'})
 for attempt in range(4):
  try:
   with urllib.request.urlopen(req,timeout=25) as res:d=json.load(res)['message']
   break
  except Exception:
   if attempt==3:raise
   time.sleep(3*(attempt+1))
 (cache/(r['key']+'.json')).write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
 return r['key'],d
data={}
for r in selected:
 k,d=fetch(r);data[k]=d;time.sleep(.7)
def esc(t):
 t=re.sub(r'<i>(.*?)</i>', r'ITALICSTART\1ITALICEND', str(t), flags=re.S);t=re.sub('<[^>]+>','',t).replace('‐','-');t=' '.join(t.split());t=t.replace('ITALICSTART', r'\textit{').replace('ITALICEND','}');return t.replace('&',r'\&').replace('%',r'\%').replace('_',r'\_')
lines=['% DOI metadata retrieved from Crossref; claim support audited in CITATION_AUDIT.md.']
for key in keys:
 d=data[key];year=d.get('published-print',d.get('published',d.get('issued')))['date-parts'][0][0]
 if key=='Heinks2025':year=2025
 if key=='Erickson2022':year=2022
 authors=' and '.join(esc(a.get('family',''))+', '+esc(a.get('given','')) for a in d['author'])
 if key=='Fukuhara2008':authors=' and '.join(a['family'].title()+', '+a['given'] for a in d['author'])
 fields={'author':authors,'title':'{'+esc(d['title'][0])+'}','journaltitle':esc(d.get('short-container-title',[])[0] if d.get('short-container-title') else d['container-title'][0]),'year':year,'volume':d.get('volume',''),'number':d.get('issue',''),'pages':d.get('page',''),'doi':d['DOI']}
 journals={'Palm2019':'Nat. Commun.','Hwang2023':'Int. J. Mol. Sci.','Sasoh2006':'Appl. Environ. Microbiol.','Fukuhara2008':'Biosci. Biotechnol. Biochem.','Schuer2019':'Environ. Toxicol. Chem.','Tian2023':'Sci. Total Environ.'}
 if key in journals:fields['journaltitle']=journals[key]
 if key=='Fukuhara2008':fields['title']=r'{Enzymatic Properties of Terephthalate 1,2-Dioxygenase of \textit{Comamonas} sp. Strain E6}'
 if key=='Palm2019':fields['title']=r'{Structure of the plastic-degrading \textit{Ideonella sakaiensis} MHETase bound to a substrate}'
 if key in ('Hwang2023','Djapovic2023','Tian2023'):fields['eid']=fields.pop('pages')
 if not fields.get('pages') and d.get('article-number'):fields['eid']=d['article-number']
 lines.append('@article{'+key+',\n'+',\n'.join('  '+k+' = {'+str(v)+'}' for k,v in fields.items() if v)+'\n}\n')
lines.append(r'''@article{Hase1980,
 author = {Hase, Akira},
 title = {{Effects of ethanol on spore germination and cell growth of \textit{Dictyostelium discoideum}}},
 journaltitle = {J. Fac. Sci. Hokkaido Univ., Ser. V, Bot.},
 year = {1980}, volume = {12}, number = {2}, pages = {123--128},
 url = {https://hdl.handle.net/2115/26375}
}
''')
(ROOT/'references.bib').write_text('\n'.join(lines),encoding='utf-8')
for k,d in data.items():print(k,d['DOI'])
