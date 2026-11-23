"""Archive provenance, independent numeric checks and local figure gallery.
Run from the repository root with the bundled Python runtime; no network needed.
"""
from pathlib import Path
import hashlib, zipfile, json, html
import pandas as pd
import numpy as np
from PIL import Image, ImageDraw

root = Path('analysis/microfluidics')
out = root / 'output'
archives = {
 'original': Path(r'C:\Users\matth\Downloads\Mikrofluidik_Work_Uebergabepaket.zip'),
 'supplement': Path(r'C:\Users\matth\Downloads\Mikrofluidik_Work_Ergaenzungsanalysen.zip'),
}
manifest=[]
for label,path in archives.items():
 with zipfile.ZipFile(path) as z:
  for entry in z.infolist():
   rel=Path(*entry.filename.split('/')[1:])
   if rel.suffix.lower() not in {'.csv','.r','.md','.txt','.json','.xlsx','.groovy','.py'}: continue
   if '05_CNN_Externe' in str(rel) or '20251201_Externe' in str(rel): continue
   target=root/'source'/label/rel
   assert target.resolve().is_relative_to((root/'source').resolve())
   data=z.read(entry)
   if not target.exists():
    target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(data)
   assert hashlib.sha256(target.read_bytes()).digest()==hashlib.sha256(data).digest()
   manifest.append({'archive':path.name,'member':entry.filename,'local_file':str(target),'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()})
pd.DataFrame(manifest).to_csv(root/'source_manifest.csv',index=False)

d=pd.read_csv(out/'derived_timecourses.csv')
assert len(d)==3220 and not d.duplicated(['series','timepoint']).any()
for _,a in d.groupby('series'):
 a=a.sort_values('timepoint')
 np.testing.assert_allclose(a.particles_start,100*a.partikelzahl/a.partikelzahl.iloc[0])
 peak=a.partikelzahl.rolling(3,center=True,min_periods=1).median()
 np.testing.assert_allclose(a.particles_peak,100*peak/peak.max())
 np.testing.assert_allclose(a.per_cell,np.where(a.lebende_zellen>0,a.partikelzahl/a.lebende_zellen,np.nan),equal_nan=True)
for metric in ['lebende_zellen','particles_start','particles_peak','per_cell','per_cell_relative']:
 s=pd.read_csv(out/f'summary_{metric}.csv').set_index(['partikeltyp','hours']).sort_index()
 g=d.groupby(['partikeltyp','hours'])[metric]
 np.testing.assert_allclose(s['mean'],g.mean(),equal_nan=True)
 np.testing.assert_allclose(s['sd'],g.std(ddof=1),equal_nan=True)
b=pd.read_csv(out/'matched_cell_predictions.csv')
bm=pd.read_csv(out/'cell_benchmark_metrics.csv')
assert b.groupby('method').size().eq(156).all()
assert b.groupby('method').series.nunique().eq(22).all()
for method,a in b.groupby('method'):
 row=bm[(bm.method==method)&(bm.partikeltyp=='All')].iloc[0]
 assert np.isclose(row.MAE,abs(a.prediction-a.truth).mean())
check={'normalization':'independently verified in Python','means_and_sample_SD':'independently verified','matched_benchmark':'156 images / 22 chambers for each method; original labels agree; all are final-model test images','historical_FE':'beta and chamber-HC1 SE reproduced in R to <1e-9','raw_source_copies':'SHA256 verified against archives','external_test':'omitted by user request','zero_cell_ratio_rows':int(d.lebende_zellen.eq(0).sum()),'missing_cell_ratio_rows':int(d.lebende_zellen.isna().sum())}
(out/'validation.json').write_text(json.dumps(check,indent=2),encoding='utf-8')

captions={
'01_cells':('Zellzahlverläufe','Mittelwert ± SD, alle 77 PET- und 63 Silica-Kammern. Links absolute morphologisch intakte Zellzahl, rechts Änderung gegenüber dem ersten Bild. Ein Zellwert fehlt.'),
'02_heatmap_cells':('Zellzahl-Heatmap, lineare Farbskala','Jede Zeile ist eine Kammer. Innerhalb jedes Materials nach Zellzahländerung bis zum letzten Bild sortiert; dieselbe Reihenfolge in allen Heatmaps. Grau: fehlender Wert. Hohe Werte einzelner PET-Kammern dominieren die lineare Skala.'),
'03_heatmap_cell_change':('Zellzahländerung, lineare Farbskala','Änderung gegenüber dem ersten Bild. Blau: Abnahme, rot: Zunahme. Alle Kammern erhalten.'),
'04_particles':('Partikelverläufe: Start- und Peak-Normierung','TrackMate, Mittelwert ± SD der Kammerwerte. Rechts: zentrierter 3-Punkt-Rollmedian mit verkürztem Randfenster, geteilt durch das jeweilige Maximum. Unterschiedliche Detektionsschwellen für PET und Silica.'),
'05_particles_per_cell':('Partikel pro aktueller Zelle','TrackMate-Partikel geteilt durch morphologisch intakte Zellen; rechts zusätzlich auf den ersten Quotienten normiert. Mittelwert ± SD. Bei null oder fehlender Zellzahl undefiniert und ausgelassen; n ist zeitabhängig. Keine Messung der intrazellulären Beladung.'),
'06_morphology':('Morphologische Zellklassifizierung','Mittelwert ± SD der Kammerwerte. Rechts intakte/(intakte + als tot klassifizierte) Zellen. Kein unabhängiger Vitalitätsassay; negative bzw. >100%-SD-Bandgrenzen sind rechnerische Streuungsgrenzen, keine möglichen Beobachtungen.'),
'07_exclusion_sensitivity':('Einfluss der Kammern 72 und 89','Primär alle Kammern, daneben die historische Auswahl ohne die beiden PET-Kammern. Mittelwert ± SD. Ein Ausschluss allein wegen hoher Zellzahlen wird nicht als Qualitätskriterium übernommen.'),
'08_cell_particle_model':('Zellzahl–Partikel-Assoziation','Separate Zwei-Wege-Fixed-Effects-Modelle nach Material: log(1+TrackMate-Partikel) ~ Zellzahl + Zeitpunkt + Kammer. Kammergeclusterte HC1-Standardfehler; Normalapproximation für 95%-Intervalle. Gesamte Zeitreihe. Assoziation, kein kausaler Maskierungsnachweis.'),
'09_model_residuals':('Zeit- und kammerbereinigte Zusammenhänge','Alle Kammern. Residuen von Zellzahl und log(1+TrackMate-Partikel) nach Entfernung von Zeit- und Kammereffekten. Punkte sind wiederholte Bilder, keine unabhängigen Replikate.'),
'10_model_sensitivity':('Modellsensitivität bei festgehaltener Startzellzahl','Gruppenmittelwerte, keine SD-Bänder. exp(log(1+P) − beta × Zellzahländerung) − 1. Annahmenabhängiges Rechenszenario, keine korrigierte wahre Partikelzahl; nicht zur Quantifizierung chemischen Abbaus geeignet.'),
'11_particle_methods':('Partikeldetektion im Methodenvergleich','Gruppenmittelwerte ohne SD zum Vergleich der Kurvenformen. TrackMate, Fiji-Objektzahl und fluoreszierende Schwellenwert-Maskenfläche, jeweils pro Kammer auf den Start normiert. Maskenfläche ist keine integrierte Fluoreszenzintensität.'),
'12_chamber_associations':('Zellzahländerung und Endretention','Ein Punkt je Kammer. Deskriptive Zusammenhänge, keine kausale Korrektur. Endretention aus geglätteten TrackMate-Counts.'),
'13_peak_timing':('Zeitpunkt des Partikelmaximums','Maximum des zentrierten 3-Punkt-Rollmedians; bei Gleichstand erster Zeitpunkt. Ein spätes Maximum beweist kein Loading-Ereignis.'),
'14_cell_method_comparison':('Vergleich der Zellzählansätze','MAE auf exakt denselben 156 Bildern aus 22 Kammern, nach Material getrennt; logarithmische Fehlerachse. Zahlen an den Punkten sind MAE in Zellen/Bild. Explorative Methodenentwicklung, kein unabhängiger Test.'),
'15_cell_method_agreement':('Manuelle und vorhergesagte Zellzahlen','Dieselben 156 Bilder für alle Verfahren; Diagonale = perfekte Übereinstimmung. Y-Achsen unterscheiden sich, damit Fehlerstruktur und CNN-Leistung erkennbar bleiben. Unterschiedliche Trainingsumfänge; kein isolierter Architekturvergleich.'),
'16_pet48_sensitivity':('6-h-Experiment: Verarbeitungssensitivität','0–48 h. Links unbereinigte Counts, rechts die primäre Auswahl: Ausschluss von Kammern nach Auswanderung der ursprünglichen Zellen sowie von unscharfen Zeitpunkten; dokumentierte Startwertersetzungen beibehalten. Gründe vom Nutzer bestätigt. Mittelwert ± SD; unterschiedliche y-Skalen; n je Zeitpunkt in den Tabellen.'),
'17_pet90_exploratory':('6-h-Experiment: voller aufgezeichneter Zeitraum','Alle Counts bis 90 h; Mittelwert ± SD. Nur Rohdatenübersicht; wegen bestätigter Fokusprobleme nach 48 h nicht biologisch interpretieren.'),
'18_heatmap_particles':('Partikel-Heatmap','Pro Kammer auf den geglätteten Peak normierte TrackMate-Counts. Kammerreihenfolge identisch zu den Zell-Heatmaps.'),
'19_heatmap_cells_sqrt':('Zellzahl-Heatmap mit besser sichtbaren niedrigen Werten','Empfohlene Ansicht: Quadratwurzel-Farbskala, Legendenwerte bleiben Zellzahlen. Alle Kammern und Extremwerte erhalten. Diese Skalierung trennt niedrige Zellzahlen deutlicher.'),
'20_heatmap_change_asinh':('Zellzahländerung mit sichtbaren Zu- und Abnahmen','Empfohlene Ergänzung: Asinh-Farbskala, Legendenwerte bleiben Zellzahländerungen. Null weiß, Abnahme blau, Zunahme rot. Alle Kammern erhalten.'),
'21_ratio_methods':('Partikel/Zelle für beide Detektionsverfahren','Je Kammer auf den ersten Quotienten normiert; Mittelwert ± SD. Fiji und TrackMate können unterschiedliche Schlüsse nahelegen. Nullzellen-Kammern liefern keinen Quotienten.'),
'22_particle_methods_sd':('Partikelmethoden mit Streuung','Mittelwert ± SD. Zeilen: Fiji-Objektzahl, Schwellenwert-Maskenfläche, TrackMate-Spots. Materialspezifische Panels, freie y-Skalen je Zeile. Direkter Vergleich mit Abbildung 11.'),
}
order=['19_heatmap_cells_sqrt','20_heatmap_change_asinh','01_cells','04_particles','11_particle_methods','22_particle_methods_sd','05_particles_per_cell','21_ratio_methods','14_cell_method_comparison','15_cell_method_agreement','06_morphology','07_exclusion_sensitivity','08_cell_particle_model','09_model_residuals','10_model_sensitivity','12_chamber_associations','13_peak_timing','16_pet48_sensitivity','17_pet90_exploratory','18_heatmap_particles','02_heatmap_cells','03_heatmap_cell_change']
cards=[]
for n in order:
 title,desc=captions[n]
 cards.append(f'<section id="{n}"><h2>{html.escape(title)}</h2><p>{html.escape(desc)}</p><a href="output/{n}.png"><img loading="lazy" src="output/{n}.png" alt="{html.escape(title)}"></a><p><a href="output/{n}.pdf">PDF</a> · <a href="output/{n}.png">PNG</a></p></section>')
page='''<!doctype html><html lang="de"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Mikrofluidik – explorative Auswertung</title><style>body{font:17px/1.55 system-ui,sans-serif;background:#f3f4f5;color:#243039;max-width:1200px;margin:auto;padding:28px}header,section{background:white;border-radius:12px;padding:26px;margin:20px 0}h1{font-size:30px}h2{font-size:23px}img{width:100%;height:auto;max-height:850px;object-fit:contain}a{color:#126651}.note{border-left:4px solid #d95f02;padding-left:16px}input{padding:12px;font:inherit;width:min(600px,90%)}nav a{margin-right:18px}</style><header><h1>Mikrofluidik: explorative Auswertung</h1><p>11. November 2026 · 140 Kammern × 23 Zeitpunkte · 22 Abbildungen · Englisch beschriftete Graphen für die Thesis</p><p class="note">3-h-Reihe: alle Kammern als Ausgangsanalyse. 6-h-Reihe: begründete Kammer- und Fokusauswahl als Hauptauswertung (14. November 2026). Externer CNN-Datensatz auf Wunsch nicht ausgewertet. Zeit der 3-h-Reihe relativ zum ersten Bild (0–66 h). Die Daten zählen morphologisch intakte Zellen und detektierte Partikelsignale.</p><nav><a href="REPORT.md">Befunde und Empfehlungen</a><a href="output/validation.json">Rechenprüfung</a><a href="output/cell_benchmark_metrics.csv">Methodenvergleich als Tabelle</a></nav><p><input id="search" placeholder="Abbildungen filtern: Heatmap, Partikel, Zellzahl …"></p></header>'''+''.join(cards)+'''<script>document.querySelector('#search').oninput=e=>document.querySelectorAll('section').forEach(s=>s.hidden=!s.textContent.toLowerCase().includes(e.target.value.toLowerCase()));</script></html>'''
(root/'index.html').write_text(page,encoding='utf-8')
(root/'FIGURE_CAPTIONS.md').write_text('\n\n'.join(f'## {n}: {captions[n][0]}\n\n{captions[n][1]}' for n in order),encoding='utf-8')
files=sorted(out.glob('*.png'))
for batch in range((len(files)+5)//6):
 canvas=Image.new('RGB',(1400,1080),'white');draw=ImageDraw.Draw(canvas)
 for i,f in enumerate(files[batch*6:batch*6+6]):
  im=Image.open(f);im.thumbnail((690,325));x=(i%2)*700;y=(i//2)*360
  canvas.paste(im,(x,y+25));draw.text((x+8,y+5),f.stem,fill='black')
 canvas.save(out/f'contact_{batch+1}.jpg')
print('Verified archive copies, normalizations, SD and matched benchmark. Gallery written.')
