from pathlib import Path
import html
import pandas as pd
import numpy as np
from PIL import Image, ImageOps, ImageDraw

base = Path(__file__).resolve().parent / 'extended'
items = [
('01_initial_products','Exploratives Screening','Kernbefund',
'The exploratory experiment showed an early increase followed by a pronounced decrease in the TPA-compatible signal in BHET cultures. The MHET-compatible signal was already abundant at the first sampling point and subsequently declined, whereas PET cultures showed no comparable accumulation pattern. These observations are compatible with BHET-related transformation, but unnormalised peak areas cannot distinguish chemical turnover from changes in extraction recovery or ionisation. The late between-flask variability also limits a simple monotonic interpretation.'),
('02_TPA_endpoint','TPA-Endpunkt nach fünf Tagen','Kernbefund',
'The TPA-compatible signal was lower in wild-type cultures than in the cell-free condition after five days. This supports a cell-associated reduction in the recoverable analyte signal. The endpoint alone does not distinguish degradation from uptake, adsorption or differences in recovery, and therefore does not establish mineralisation.'),
('03_april_BHET_conversion','BHET-Umsetzung im April','Kernbefund',
'The decrease in the BHET-formate candidate was accompanied by transient accumulation of the early MHET candidate in wild-type cultures. The cell-free comparator did not show the same combination of changes, supporting a cell-associated transformation hypothesis. Nevertheless, the assignments remain tentative, and different response factors prevent conversion of the two signals into a substrate-product balance.'),
('04_initial_BHET_ions','BHET-kompatible Ionen im ersten Experiment','Ergänzend / analytische Einordnung',
'The ions compatible with deprotonated BHET and a BHET-formate adduct did not provide fully concordant time courses. Their divergence cautions against treating either feature as a calibrated measure of substrate concentration. Sparse observations further limit interpretation of the formate-compatible feature, and the proposed relationship between the ions requires chromatographic and spectral confirmation.'),
('05_initial_organic_acids','Organische Säuren im ersten Experiment','Ergänzend',
'Several organic-acid candidates showed early increases in both BHET and HL5 cultures, with a different pattern in PET cultures. The shared response in the substrate-free medium condition weakens a specific connection to BHET-derived carbon. The two citrate-mass features are shown separately because their different retention times do not establish two independently identified metabolites; overlapping integration regions also remain possible.'),
('06_initial_amino_acids_purine','Aminosäuren und Purinkandidat','Eher Anhang',
'The amino-acid candidates and the xanthine-compatible feature broaden the evidence for changes in sample composition during cultivation. These changes could reflect medium utilisation, cellular release or analytical matrix effects. Their occurrence outside the BHET condition makes them unsuitable as specific markers of aromatic-substrate degradation.'),
('07_initial_PET_associated','PET-assoziierte Signale','Diskussion / Anhang',
'The two features were already elevated in PET samples at the first sampling point and decreased during cultivation. This pattern is compatible with changes in particle-associated constituents or background compounds, rather than uniquely indicating newly formed degradation products. Similar masses were also present in later experiments without PET and in methanol samples; sparse peak-detection support in the initial export further limits their interpretation.'),
('08_april_same_mass_peaks','Zwei Peaks bei MHET-Masse','Analytisch besonders interessant',
'The two features at m/z 209.0455 showed different temporal behaviour despite their essentially identical masses. The early feature accumulated transiently, whereas the later feature declined over the course of cultivation relative to the cell-free comparator. Their different retention times require separate treatment: the later signal could represent an isomeric compound or a fragment associated with a later-eluting precursor, but neither explanation is established by the feature tables.'),
('09_april_TPA_mass_peaks','Zwei Peaks bei TPA-Masse','Ergänzend / analytische Einordnung',
'The early and late features at the TPA-compatible mass did not behave as interchangeable measurements of one analyte. The late signal declined in wild-type cultures while remaining higher in the cell-free condition at later time points. Its retention time differs from that of the early TPA candidate, so it cannot be used as independent evidence for free TPA turnover without resolving its chemical origin.'),
('10_april_TA_timecourse','TPA-Zeitreihe im April','Ergänzend; hohe Streuung',
'The TA condition showed a strong early maximum followed by a marked decline in the TPA-compatible signal. However, the large between-flask variability and the initial increase are inconsistent with a simple uniformly decreasing substrate pool. The series supports further investigation of changing TPA recovery but does not justify fitting a degradation rate without additional information on substrate availability and analytical recovery.'),
('11_may_BHET_timecourse','BHET-Zeitreihe im Mai','Ergänzendes Experiment',
'The early MHET candidate increased in the BHET condition across the first three measured days and remained elevated at the final time point. This provides a second experiment with accumulation of an MHET-compatible signal. In contrast to the April series, the BHET-formate candidate remained comparatively stable, so the data do not reproduce the same substrate-depletion pattern. The low WT signals help establish an association with substrate addition but do not substitute for a cell-free BHET control.'),
('12_may_TA_timecourse','TPA-Zeitreihe im Mai','Eher Anhang / widersprüchlicher Verlauf',
'The TPA-compatible signal in the TA condition peaked at day 1, declined at day 2 and subsequently showed a variable increase. This non-monotonic pattern provides limited support for sustained depletion. The low initial signal and later variability indicate that substrate availability, sample preparation and analytical response must be considered before assigning the trajectory to biological consumption.'),
('13_BHET_endpoint','BHET-Endpunkt nach fünf Tagen','Ergänzender Kernbefund',
'The BHET-formate candidate and the later MHET-mass feature were lower in wild-type cultures than in the cell-free comparator. The early MHET-mass feature did not show the same endpoint separation. This distinction is compatible with different temporal behaviour or different chemical origins of the two 209.0455 features, and reinforces the need to interpret retention-time-resolved signals rather than summing all features of the same mass.'),
('14_aromatic_candidate_endpoint','Protocatechuat-Massenkandidat','Diskussion; kein positiver Abbaunachweis',
'The feature at m/z 153.01936, tentatively compatible with protocatechuate, was also present in the HL5 condition and was not selectively enriched in TAWT. It therefore does not provide convincing evidence for a downstream aromatic-degradation intermediate in this experiment. Conversely, failure to observe selective accumulation does not exclude rapid turnover or a pathway outside the coverage of the exported feature list.'),
('15_april_medium_changes','Veränderungen der Mediumkandidaten im April','Ergänzend',
'The citrate- and malate-compatible signals showed pronounced temporal changes that differed among WT, TA and BW cultures. Their broad responses indicate that the matrix changed substantially over the cultivation period, providing context for the substrate-related signals. Without carbon tracing, these features cannot establish transfer of BHET- or TA-derived carbon into central metabolism.'),
]

md = ['# LC–MS figure review and discussion drafts','',
      'English working text for figure selection; not yet inserted into the thesis. All plots show arithmetic means and sample standard deviations. Chemical names denote candidates. BW = BHET + wild type; TAWT = TA + wild type. In paired BHET/BW and TA/TAWT comparisons, BHET and TA are cell-free. Missing observations are not replaced by zero.','']
cards=[]
for stem,title,priority,discussion in items:
    md += [f'## {stem[:2]}. {title}',f'**Einordnung:** {priority}', '',f'![{title}]({stem}.png)','',discussion,'']
    cards.append(f'<section id="f{stem[:2]}"><h2>{stem[:2]}. {html.escape(title)}</h2><p class="tag">{html.escape(priority)}</p><a href="{stem}.png"><img src="{stem}.png" alt="{html.escape(title)}"></a><p lang="en">{html.escape(discussion)}</p><nav><a href="{stem}.pdf">PDF</a> · <a href="{stem}.svg">SVG</a> · <a href="{stem}_summary.csv">Mittelwerte und SD</a></nav></section>')
(base/'DISCUSSION_DRAFTS.md').write_text('\n'.join(md),encoding='utf-8')
(base/'index.html').write_text('''<!doctype html><html lang="de"><meta charset="utf-8"><title>LC–MS · Abbildungen und Diskussion</title><style>body{font:17px/1.65 Arial,sans-serif;color:#262626;background:#f5f5f3;margin:0}main{max-width:1100px;margin:auto;padding:40px 28px}section{background:white;padding:25px 32px;margin:28px 0;border-radius:6px}h1{font-size:30px}h2{font-size:23px}img{max-width:100%;max-height:720px;display:block;margin:auto}.tag,nav{font-size:14px;color:#666}a{color:#147b60}p[lang]{max-width:900px}@media print{section{break-inside:avoid;page-break-before:always}body{background:white}nav{display:none}}</style><main><h1>LC–MS: Abbildungen und Diskussion</h1><p>15 Abbildungen · Mittelwert ± Standardabweichung · ggplot2 / Dark2</p><p>Englische Diskussionsentwürfe zur Auswahl. BW = BHET + Wildtyp; TAWT = TA + Wildtyp. Stoffzuordnungen bleiben Kandidaten.</p><a href="all_figures.pdf">Alle Abbildungen als PDF</a> · <a href="DISCUSSION_DRAFTS.md">Diskussionsentwürfe</a>'''+''.join(cards)+'</main></html>',encoding='utf-8')

# Independent verification of exported summaries against individual observations.
checked=0
for stem,*_ in items:
    d=pd.read_csv(base/f'{stem}_individual.csv'); s=pd.read_csv(base/f'{stem}_summary.csv')
    assert np.allclose(d.value,d.original*d.factor,equal_nan=True)
    for _,r in s.iterrows():
        v=d.loc[d.id.eq(r.id)&d.group.eq(r['group'])&d.day.eq(r.day),'value']
        assert v.count()==r.n
        assert np.isclose(v.mean(),r['mean'],equal_nan=True)
        assert np.isclose(v.std(ddof=1),r.sd,equal_nan=True)
        checked+=1
(base/'validation.txt').write_text(f'{checked} group means and sample SDs verified against individual-value exports.\n',encoding='utf-8')
for start in range(0,len(items),5):
    canvas=Image.new('RGB',(1200,5*510),'white'); draw=ImageDraw.Draw(canvas)
    for row,(stem,title,*_) in enumerate(items[start:start+5]):
        im=Image.open(base/f'{stem}.png').convert('RGB'); im.thumbnail((1170,470))
        canvas.paste(im,((1200-im.width)//2,row*510+30));draw.text((12,row*510+5),stem,fill='black')
    canvas.save(base/f'contact_{start//5+1}.jpg')
print(f'Gallery and discussion drafts saved; validated {checked} summaries.')
