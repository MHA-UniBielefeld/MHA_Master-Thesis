from pathlib import Path
import json, html

out=Path(__file__).resolve().parent/'literature_review'
out.mkdir(exist_ok=True)
# Source-specific claims checked on publisher, PubMed or institutional records on 2026-11-04.
# Access describes the evidence actually inspected; no claim of full-text review for all articles.
rows=[]
def add(key,ref,title,url,theme,figures,finding,use,limit,access='Abstract / gezielte Textstellen'):
    rows.append(dict(key=key,reference=ref,title=title,url=url,theme=theme,figures=figures,finding=finding,use=use,limit=limit,access=access))
add('Yoshida2016','Yoshida et al. (2016), Science 351, 1196–1199',
'A bacterium that degrades and assimilates poly(ethylene terephthalate)',
'https://doi.org/10.1126/science.aad6359','BHET / PET','1, 3, 11, 13',
'Ideonella sakaiensis nutzt PET als wesentliche Kohlenstoff- und Energiequelle; PETase und MHETase ermöglichen die Hydrolyse bis TPA und Ethylenglykol.',
'Referenz für die Plausibilität MHET-/TPA-kompatibler Produkte. Deine zeitliche Produktakkumulation passt qualitativ zu einer mehrstufigen Umsetzung.',
'Bakterium mit charakterisierten Enzymen, kein Dictyostelium-Nachweis. Keine Abbaugeschwindigkeiten mit unkalibrierten Peakflächen vergleichen.')
add('Palm2019','Palm et al. (2019), Nature Communications 10, 1717',
'Structure of the plastic-degrading Ideonella sakaiensis MHETase bound to a substrate',
'https://doi.org/10.1038/s41467-019-09326-3','BHET / PET','3, 8, 11',
'Struktur, Mutagenese und Aktivitätstests charakterisieren die MHETase und ihre Substratspezifität; die Studie verändert auch die Spezifität in Richtung BHET.',
'BHET-Spaltung und MHET-Verbrauch sind unterscheidbare enzymatische Fähigkeiten. MHET-Akkumulation kann zu ungleichen Bildungs- und Verbrauchsraten passen.',
'Daraus folgt weder eine MHETase in Dicty noch die Identität der 209er-Peaks.')
add('Beech2022','Beech et al. (2022), RSC Advances 12, 8119–8130',
'A flexible kinetic assay efficiently sorts prospective biocatalysts for PET plastic subunit hydrolysis',
'https://doi.org/10.1039/D2RA00612J','BHET / PET','3, 8, 11',
'Das Enzymscreening unterscheidet BHET-bevorzugende Aktivitäten von Enzymen, die sowohl BHET als auch MHET hydrolysieren.',
'Sehr passender Vergleich für einen MHET-Anstieg trotz fehlender vollständiger Umsetzung bis TPA. Ein Modellsubstratbefund allein reicht nicht für eine Polymerabbauaussage.',
'Isolierte Enzyme und definierte Assays statt lebender Kolbenkulturen; Produktidentitäten dort chromatographisch geprüft.')
add('Hwang2023','Hwang et al. (2023), International Journal of Molecular Sciences 24, 12022',
'Structural and Biochemical Insights into Bis(2-hydroxyethyl) Terephthalate Degrading Carboxylesterase Isolated from Psychrotrophic Bacterium Exiguobacterium antarcticum',
'https://doi.org/10.3390/ijms241512022','BHET / PET','3, 4, 11',
'EaEst2 ist eine BHET-spaltende Carboxylesterase; ein Produktpeak wird als MHET eingeordnet. Die biochemische Charakterisierung zeigt starke Abhängigkeit von Reaktionsbedingungen.',
'Ein BHET-Befund muss nicht auf eine spezialisierte PETase zurückgehen; breitere Esteraseaktivität ist eine alternative Enzymhypothese.',
'Kein Enzymnachweis in Dicty. Die berichtete Aktivierung durch 10–30 % Ethanol stammt aus der allgemeinen Enzymcharakterisierung und ist kein Effektbeleg für 0,25 % EtOH in deiner BHET-Kultur.')
add('Knott2020','Knott et al. (2020), PNAS',
'Characterization and engineering of a two-enzyme system for plastics depolymerization',
'https://pmc.ncbi.nlm.nih.gov/articles/PMC7568301/','BHET / PET','3, 11, 13',
'PETase und MHETase wurden als kombiniertes System untersucht und durch Proteinengineering verändert.',
'Diskussionsrahmen: Die beobachtete Menge eines Zwischenprodukts hängt auch von dessen Weiterverarbeitung ab, nicht nur von der ersten Hydrolysestufe.',
'Keine Zuordnung unbekannter Dicty-Enzyme. Ein MHET-Maximum allein beweist keine Produkthemmung.')
add('Thomsen2023','Thomsen et al. (2023), ChemSusChem 16, e202300291',
'Rate Response of Poly(Ethylene Terephthalate)-Hydrolases to Substrate Crystallinity: Basis for Understanding the Lag Phase',
'https://doi.org/10.1002/cssc.202300291','BHET / PET','1',
'Sechs thermostabile PET-Hydrolasen zeigten eine von der Kristallinität abhängige Verzögerung und Unterschiede in der Produktfreisetzung.',
'Ein BHET-positiver, PET-schwacher Befund ist kein zwingender Widerspruch: Polymerzugänglichkeit ist eine zusätzliche Hürde.',
'Kristallinität deiner fluoreszierenden Partikel wurde nicht bestimmt. Sie darf nicht nachträglich als hoch behauptet werden; Enzym-/Temperaturbedingungen unterscheiden sich.')
add('Sasoh2006','Sasoh et al. (2006), Applied and Environmental Microbiology 72, 1825–1832',
'Characterization of the Terephthalate Degradation Genes of Comamonas sp. Strain E6',
'https://doi.org/10.1128/AEM.72.3.1825-1832.2006','TPA / Folgeprodukte','2, 10, 14',
'Comamonas E6 nutzt TPA als alleinige Kohlenstoff- und Energiequelle über Protocatechuat. Genetische Eingriffe stützen die Funktion der TPA-Abbaugene.',
'Begründet, warum ein Protocatechuat-Massenkandidat gesucht wurde. Zeigt zugleich, welche zusätzliche Evidenz einen nachgewiesenen TPA-Katabolismus trägt.',
'Der bakterielle Weg ist für Dicty nicht nachgewiesen. Der unspezifische 153er-Peak und sinkendes TPA reichen nicht für die Übertragung.')
add('Fukuhara2008','Fukuhara et al. (2008), Bioscience, Biotechnology, and Biochemistry 72, 2335–2341',
'Enzymatic properties of terephthalate 1,2-dioxygenase of Comamonas sp. strain E6',
'https://doi.org/10.1271/bbb.80236','TPA / Folgeprodukte','2, 14',
'TPA-Dioxygenase wurde aus gereinigten Komponenten rekonstituiert; Cofaktor- und Substratabhängigkeit wurden untersucht.',
'Tieferer mechanistischer Vergleich: Ringabbau ist eine eigenständige, enzymatisch anspruchsvolle Stufe nach Esterhydrolyse.',
'Keine entsprechende Aktivität oder Genfunktion wurde in deinen Versuchen bestimmt.')
add('Hase1980','Hase (1980), Journal of the Faculty of Science, Hokkaido University, Series V (Botany) 12, 123–128',
'Effects of ethanol on spore germination and cell growth of Dictyostelium discoideum',
'https://eprints.lib.hokudai.ac.jp/dspace/bitstream/2115/26375/1/12%282%29_P123-128.pdf','Lösungsmittel','1, 3, 5, 6, 11, 15',
'Direkte Tests einschließlich 0,25 % EtOH. NC4-Generationszeiten: 6 h ohne und 7 h mit 0,25 %. Axenische A3-Zellen in HL5 zeigten unter 1 % nach einer konzentrationsabhängigen Anlaufphase annähernd normale Wachstumsraten.',
'Die gleiche niedrige EtOH-Konzentration ist nicht automatisch biologisch neutral. Zeitlich verschobenes Wachstum ist eine plausible Alternative zu veränderter substratspezifischer Aktivität.',
'Stamm- und Kultivierungsunterschiede beachten. Kein Beleg, dass in deinen Kolben eine bestimmte Wachstumshemmung eingetreten ist. Historischer Originalartikel, keine moderne Replikation.',
'Volltext, insbesondere S. 124–127')
add('Erickson2022','Erickson et al. (2022), ChemSusChem 15, e202101932',
'Comparative Performance of PETase as a Function of Reaction Conditions, Substrate Properties, and Product Accumulation',
'https://doi.org/10.1002/cssc.202101932','Lösungsmittel','1, 3, 11',
'Ein systematischer Vergleich bei 30/40 °C untersucht 10 % DMSO und Schütteln; DMSO fördert die Umsetzung amorpher PET-Folie.',
'Positiver Gegenpol zu Studien ohne DMSO-Nutzen: Lösungsmittelwirkungen hängen von Substrat und Reaktionssystem ab.',
'10 % DMSO in Enzymansätzen, nicht 0,25 % EtOH in lebenden Kulturen. DMSO-Konzentration deiner Ansätze bleibt offen. Nicht versehentlich den separat publizierten Front-Cover-DOI zitieren.',
'Akzeptiertes Manuskript im DOE-Repositorium, gezielte Ergebnis-/Methodenabschnitte')
add('AmbroseDempster2023','Ambrose-Dempster et al. (2023), RSC Advances 13, 9954–9962',
'Mechanoenzymatic reactions for the hydrolysis of PET',
'https://doi.org/10.1039/D3RA01708G','Lösungsmittel','3, 4, 11',
'BHET-Assays zeigen unterschiedliche Produktprofile. In PET-Pulver-Assays bringt 10 % DMSO drei getesteten Enzymen keinen Vorteil; eine IsPETase-Doppelmutante erscheint gehemmt. Bei 70 °C tritt vollständige BHET-Hydrolyse auch ohne Enzym auf.',
'Stützt die Diskussion, dass Lösungsmittelwechsel und abiotische Kontrollen wichtig sind. Widerspricht einer universellen Aussage „DMSO verbessert den Abbau“.',
'Der DMSO-Vergleich betrifft PET-Pulver, nicht deine Kultur. Die abiotische Hydrolyse bei 70 °C darf nicht auf milde Kultivierungstemperaturen übertragen werden.')
add('Heinks2025','Heinks et al. (2025; online 2024), ChemSusChem 18, e202401759',
'Selective Modification of the Product Profile of Biocatalytic Hydrolyzed PET via Product-Specific Medium Engineering',
'https://doi.org/10.1002/cssc.202401759','Lösungsmittel','3, 10, 11, 12',
'Medium Engineering verändert die Verteilung von TPA, MHET und BHET. Untersucht werden zunächst 3PET, danach Nano-PET, unter anderem mit 10–50 % DMSO und bei verschiedenen pH-Werten. 10–25 % DMSO können die TPA-Bildung zugunsten eines höheren MHET/TPA-Verhältnisses vermindern.',
'Besonders passend für die Mai-Serie: Zwischenproduktakkumulation muss nicht mit einer proportionalen TPA-Akkumulation einhergehen.',
'Viel höhere Cosolventanteile und typischerweise 60 °C; keine quantitative Übertragung. pH, Löslichkeit und Enzymwirkung werden nicht durch deine Daten getrennt.',
'Verlagsvolltext: Medium Engineering, Nano-PET und Methoden')
add('Siracusa2025','Siracusa et al. (2025), ACS Sustainable Resource Management 2, 334–342',
'There and Back Again: Recovery of Terephthalic Acid from Enzymatically Hydrolyzed Polyesters for Resynthesis',
'https://doi.org/10.1021/acssusresmgt.4c00430','Lösungsmittel','2, 10, 12',
'Die Wiedergewinnung von TPA aus Polyesterhydrolysaten hängt von der Aufarbeitung ab. DMSO löst in diesem Zusammenhang TPA, BHET und kurze Oligomere, nicht jedoch PET.',
'Unterstützt Löslichkeit/Wiederfindung als Alternativen bei heterogenen TPA-Werten.',
'Keine Erklärung für eine konkrete aberrante Probe ohne deren Aufarbeitungsdaten. Industrielle Hydrolysate unterscheiden sich von HL5-Kulturen.')
add('Robinson2026','Robinson et al. (2026), ACS Sustainable Chemistry & Engineering 14, 9741–9754',
'Inactivation of PETase at Interfaces Inhibits PET Plastic Depolymerization',
'https://doi.org/10.1021/acssuschemeng.5c13215','Lösungsmittel','1, 3, 11',
'FAST-PETase verliert bei Durchmischung mit Luft-Wasser-Grenzfläche Aktivität; auch PET-Oberflächen beeinflussen die Stabilität. 10 % DMSO kann anfänglich schützen, ohne langfristig dieselbe Stabilisierung wie bestimmte Tenside zu liefern.',
'Aktueller alternativer Mechanismus für Plateauphasen: Zugänglichkeit und Enzymstabilität an Grenzflächen statt ausschließlich Substratverbrauch.',
'Freies rekombinantes Enzym, kein Nachweis entsprechender sekretierter Hydrolasen in Dicty. Niedrige Priorität gegenüber direkter BHET-/Cosolvent-Literatur.')
add('Djapovic2023','Djapovic et al. (2023), Polymers 15, 4703',
'Characterization of Nanoprecipitated PET Nanoplastics by 1H NMR and Impact of Residual Ionic Surfactant on Viability of Human Primary Mononuclear Cells and Hemolysis of Erythrocytes',
'https://doi.org/10.3390/polym15244703','Partikel / Begleitstoffe','7',
'SDS-Reste in hergestellten PET-Nanopartikeln werden direkt per NMR charakterisiert. Biologische Effekte hängen auch vom umgebenden Medium ab.',
'Konkreter Literaturvergleich für eine Tensid-/Partikelpräparationshypothese zu m/z 265,1479 und einem möglichen Homologen.',
'Andere Partikelherstellung, andere Zellen. Beweist weder SDS in deinem Produkt noch die Identität von 293,1785. Nicht behaupten, dass deine Blue-PET-Partikel nach derselben Methode hergestellt wurden.',
'Verlagsvolltext: Abstract, Herstellung, NMR und Medienvergleich')
add('Schuer2019','Schür et al. (2019), Environmental Toxicology and Chemistry 38, 1495–1503',
'When Fluorescence Is not a Particle: The Tissue Translocation of Microplastics in Daphnia magna Seems an Artifact',
'https://doi.org/10.1002/etc.4436','Partikel / Begleitstoffe','7; Verbindung zur Partikelmikroskopie',
'Farbstofffreisetzung aus fluoreszierenden Partikeln kann die Interpretation von Fluoreszenz als Partikellokalisation verfälschen.',
'Begründet, warum unbekannter Farbstoff und Partikelbegleitstoffe getrennt vom Polymer diskutiert werden sollten.',
'Keine Identifizierung deiner 265er-/293er-Massen als Farbstoff. Daphnia und andere Partikelsysteme statt Dicty/PET.')
add('Zhang2022','Zhang et al. (2022), Environmental Science & Technology 56, 4936–4949',
'Complex Bilateral Interactions Determine the Fate of Polystyrene Micro- and Nanoplastics and Soil Protists: Implications from a Soil Amoeba',
'https://doi.org/10.1021/acs.est.1c06178','Dicty / weitere Massen','5, 6, 7, 15',
'Polystyrol-Mikro-/Nanoplastikexposition verändert bei D. discoideum Nährstoff-/Energiestoffwechsel sowie Gene mit Bezug zu Morphogenese und Phagozytose.',
'Konkrete biologische Alternative für vom HL5-Verlauf abweichende PET-Proben: eine Reaktion auf Partikelexposition statt Nutzung von Polymer-Kohlenstoff.',
'Polystyrol statt PET; überwiegend andere Endpunkte. Belegt nicht die Richtung deiner einzelnen Metabolitverläufe.',
'PubMed-Abstract und Publikationsmetadaten')
add('Kelleher1979','Kelleher, Kelly & Wright (1979), Journal of Bacteriology 138, 467–474',
'Amino Acid Catabolism and Malic Enzyme in Differentiating Dictyostelium discoideum',
'https://doi.org/10.1128/jb.138.2.467-474.1979','Dicty / weitere Massen','5, 6, 15',
'14C-Aminosäuremarkierung untersucht die Verbindung zwischen Aminosäurekatabolismus, Malat und Citrat; Malic-Enzyme-Aktivität steigt beim Differenzierungsbeginn.',
'Biologisch fundierte Verbindung zwischen deinen Glutamat-/Aspartat- und Citrat-/Malat-Kandidaten.',
'Differenzierende Zellen und intrazelluläre Flüsse, nicht unfraktionierte HL5-Proben. Kein Nachweis von Hunger oder TPA-Kohlenstoffnutzung in deinen Kulturen.')
add('Kelly1979','Kelly, Kelleher & Wright (1979), Biochemical Journal 184, 581–588',
'The tricarboxylic acid cycle in Dictyostelium discoideum: metabolite concentrations, oxygen uptake and 14C-labelled amino acid labelling patterns',
'https://doi.org/10.1042/bj1840581','Dicty / weitere Massen','5, 6, 15',
'TCA-Metabolitkonzentrationen, Sauerstoffverbrauch und Aminosäuremarkierung werden während Differenzierung/Alterung gemeinsam untersucht.',
'Zeigt, warum Poolgrößen, Stofffluss und physiologischer Zustand getrennt betrachtet werden müssen.',
'Eine größere Citrat-Peakfläche beweist weder höheren TCA-Fluss noch Biomassezuwachs.')
add('Ellingson1984','Ellingson & Dischinger (1984), Biochimica et Biophysica Acta 796, 155–162',
'Comparison of the hydrolysis of phosphatidylethanolamine and phosphatidyl(N-acyl)ethanolamine in Dictyostelium discoideum amoebae',
'https://doi.org/10.1016/0005-2760(84)90343-6','Dicty / weitere Massen','LPE-/LPC-Kandidaten, bisher ohne Hauptabbildung',
'Dicty-Homogenate hydrolysieren Phosphatidylethanolamin zu Lysophosphatidylethanolamin und weiter zu wasserlöslichen Komponenten.',
'Direkter biologischer Hintergrund für LPE-Kandidaten: Membranumsatz ist plausibel, kein Plastikprodukt erforderlich.',
'Homogenatversuch; erlaubt weder die genaue Acylkettenzuordnung noch die Unterscheidung von Zellumsatz und Aufarbeitungsartefakten. PE bedeutet hier Phosphatidylethanolamin, nicht Polyethylen.')
add('Ehrenman2004','Ehrenman et al. (2004), Journal of Biological Chemistry 279, 837–847',
'Disruption of Aldehyde Reductase Increases Group Size in Dictyostelium',
'https://doi.org/10.1074/jbc.M310539200','Dicty / weitere Massen','6; Hexose-/Nukleosid-Kandidaten',
'GC-MS erfasst ein breites Dicty-Metabolitspektrum einschließlich Xanthin und organischer Säuren; alrA-Disruption verändert mehrere Stoffwechselmerkmale und die Gruppengröße.',
'Für Xanthin/Hexosen/Nukleoside ein organismusspezifischer Vergleich; viele Signale können zum allgemeinen Dicty-Stoffwechsel gehören.',
'alrA ist nicht das in deinem anderen Projektteil genannte aldA. Mutantenbefunde nicht auf WT übertragen; GC-MS-Zuordnungen bestätigen keine LC-MS-Featureidentität.',
'PubMed-Abstract und Metabolitliste im Original-PDF')
add('Nash2024','Nash et al. (2024), Analytical Chemistry 96, 10935–10942',
'Characterization of Electrospray Ionization Complexity in Untargeted Metabolomic Studies',
'https://doi.org/10.1021/acs.analchem.4c00966','Analytik','4, 8, 9',
'Die Auswertung unterschiedlicher LC-MS-Datensätze zeigt zahlreiche Addukt- und Fragmentbeziehungen zwischen Features.',
'Begründet die getrennte Behandlung chromatographischer Peaks und die Vorsicht, jedes Feature als unabhängigen Metaboliten zu zählen.',
'Keine konkrete Bestätigung des BHET-Formiat-Addukts oder der späten 209er-Zuordnung.')
add('Tian2023','Tian et al. (2023), Science of the Total Environment, 159209',
'Quantification of polyethylene terephthalate micro- and nanoplastics in domestic wastewater using a simple three-step method',
'https://doi.org/10.1016/j.scitotenv.2022.159209','Analytik','8, 9',
'Die BHET-Quantifizierung verwendet negative APCI-MRM und Ionen bei m/z 209 und 165.',
'Konkreter Beleg, dass BHET in einer massenspektrometrischen Methode diese Ionen liefern kann; unterstützt eine Fragmentalternative.',
'APCI bei 600 °C und gezielte MRM sind nicht deine ungezielte Messung. Produkt-Ionenbeobachtung beweist keine In-source-Fragmentierung in deinen MS1-Features.',
'Original-PDF, Methodenabschnitt 2.3')
add('DMSO_ESI2001','Originalstudie (2001), PMID 11746912',
'Electrospray mass spectrometry of hydrophobic compounds using dimethyl sulfoxide and dimethylformamide as solvents',
'https://pubmed.ncbi.nlm.nih.gov/11746912/','Analytik','4, 11',
'DMSO/DMF ändern die Ionenbildung hydrophober Stoffe. Methansulfonsäure-Verunreinigung in DMSO erklärt dort negative Addukte mit Massenzuwachs etwa 95.',
'Belegt mögliche analytische Cosolventeffekte als Alternative zu rein biologischen Erklärungen.',
'Das dortige DMSO-bezogene Addukt ist kein Formiat-Addukt. Keine daraus ableitbare quantitative Korrektur deiner Peakflächen.')
add('AnionicAdduct2002','Originalstudie (2002), Analytical Chemistry; PMID 11925001',
'Stabilization of anionic adducts in negative ion electrospray mass spectrometry',
'https://doi.org/10.1021/ac0108818','Analytik','4',
'Die Anlagerung kleiner Anionen an neutrale Analyten wird experimentell und thermodynamisch untersucht.',
'Grundlage für [BHET+HCOO]− als Messhypothese statt biologischem Formiat-Metaboliten.',
'Die Formiatquelle deiner Messmethode und die Coelution der BHET-Ionen müssen separat geklärt werden.')
add('Fields2022','Fields (2022 im Repositorium; Titelblatt Dezember 2021), MScRes, University of Kent',
'Developing Dictyostelium Discoideum as a Bioremediation Tool for Polyethylene-Terephthalate (PET) Microplastic',
'https://doi.org/10.22024/UniKent/01.02.94038','Direkter Projektkontext','Einleitung / Diskussion',
'Untersucht Dicty als mögliches PETase-Expressionssystem und Wachstum bei PET-Exposition; PET hemmte Wachstum nicht generell. Ein Wachstumseffekt wird auch über Oberfläche/Begleitchemie diskutiert.',
'Sehr naher Projektkontext, der die Unterscheidung von Partikelverträglichkeit, Wachstum und Polymerabbau unterstreicht.',
'Abschlussarbeit, keine begutachtete Zeitschriftenpublikation. Kein Ersatz für einen Nachweis nativen PET-/TPA-Abbaus durch Wildtyp.',
'Repositoriumsmetadaten und Abstract im Original-PDF, S. VIII–IX')

intro='''# Literaturvergleich zur LC–MS-Diskussion

Stand: 4. November 2026. Gezielte breite Recherche, keine systematische Vollständigkeitsgarantie. Schwerpunkt: experimentelle Primärarbeiten; eine thematisch sehr nahe Abschlussarbeit ist ausdrücklich separat eingeordnet. Aussagen wurden an Verlagsseiten, Original-PDFs, PubMed-Abstracts oder institutionellen Repositorien geprüft. Nicht alle Arbeiten konnten vollständig gelesen werden; der Zugang ist pro Eintrag angegeben. Bibliographische Angaben wurden nicht aus fremden Thesis-Bibliographien übernommen. Manuskript und zentrale Bibliographie bleiben unverändert.

## Wichtigste neue Diskussionspunkte

1. **Ethanol ist ein konkreter Confounder:** Hase untersucht genau 0,25 %; stammspezifische Wachstumseffekte machen Lösungsmittelkontrollen relevant. Das ist kein nachträglicher Beweis für eine Hemmung in deinen Ansätzen.
2. **DMSO kann Produktprofile verändern:** Erickson, Ambrose-Dempster und Heinks liefern positive, neutrale und negative Effekte in unterschiedlichen Systemen. Eine pauschale DMSO-Erklärung wäre deshalb unangemessen.
3. **BHET-Umsetzung ist nicht gleich Polymerabbau:** Beech, Hwang und Thomsen unterstützen die Trennung zwischen Esteraseaktivität an kleinen Substraten und Zugang zum PET-Polymer.
4. **Die PET-assoziierten Massen haben eine sinnvolle Begleitstoffdiskussion:** Djapovic zeigt SDS an PET-Nanopartikeln, Schür Farbstofffreisetzung in anderen Partikelsystemen. Keine dieser Arbeiten identifiziert deine Peaks.
5. **Citrat/Malat/Aminosäuren haben einen direkten Dicty-Bezug:** Kelleher und Kelly liefern Isotopenexperimente. Ihre Befunde erlauben eine Interpretation als allgemeiner Stoffwechselkontext, nicht als Aufnahme von TPA-Kohlenstoff.
6. **Der fehlende spezifische Protocatechuat-Anstieg begrenzt die Wegzuordnung:** Sasoh/Fukuhara charakterisieren einen bakteriellen TPA-Weg; die gleiche Route ist bei dir nicht belegt.

## Zuordnung der Massen und Abbildungen

| Eigener Befund | Literaturvergleich | Tragfähiger Diskussionspunkt | Nicht daraus ableiten |
|---|---|---|---|
| Frühes 209,0455, transient/akkumulierend | Beech; Palm; Heinks | Bildung und Weiterverbrauch können unterschiedlich schnell sein | Bestätigte MHETase oder identifizierter Stoff allein aus Masse |
| Spätes 209,0455 und spätes 165,01935 | Tian; Nash | Fragment-/Adduktkomplexität; RT-Peaks getrennt behandeln | Zweites freies MHET/TPA ohne Chromatogrammprüfung |
| 253,0717 und 299,0773 | Nash; Anionenaddukt-Studie | Zwei mögliche Ionenformen eines Analyten | Formiatbildung in der Kultur |
| TPA-Signalverlust, Endpunkt | Sasoh; Fukuhara; Siracusa | Zellassoziierter Verlust, möglicher Umsatz; Wiederfindung als Alternative | Mineralisierung oder gesicherter Ringabbau |
| 265,1479 / 293,1785 | Djapovic; Schür; Massenspektrenreferenz unten | Partikelpräparations-/Hintergrundstoffe | PE-Abbau oder Farbstoffidentität |
| 191,0198 / 133,0144 / 117,0193 | Kelleher; Kelly | Zentraler Stoffwechsel, physiologischer Zustand, Matrix | Eintritt von PET-Kohlenstoff in den TCA-Zyklus |
| 132,0303 / 146,0459 | Kelleher; Kelly | Aminosäure- und TCA-Stoffwechsel hängen zusammen | Gesicherte hungerinduzierte Differenzierung in Schüttelkultur |
| 151,0262, Hexosen, Nukleoside | Ehrenman | Allgemeine Dicty-Metabolite, kein spezifischer Plastikmarker | Enzymfunktion aus einer Bibliotheksannotation |
| LPE-/LPC-Kandidaten | Ellingson; ergänzende Lipidarbeit unten | Membranumsatz oder Aufarbeitungsprozesse | Polyethylenabbau; PE-Lipid und PE-Polymer sind verschieden |
| 271,2279, Hydroxy-C16-Kandidat | Keine ausreichend spezifische Verbindung in dieser Recherche | Unspezifischer Lipid-/Oxidationskandidat | Ein definierter PE-Abbauweg oder exakte Hydroxylposition |

## Priorität für den Text

**Haupttext:** 1–3 und der BHET-Formiat-Endpunkt aus 13. Als Vergleichsliteratur vor allem Beech, Palm, Hwang, Sasoh und Thomsen. **Ergänzender experimentübergreifender Vergleich:** 11 mit Hase, Erickson, Ambrose-Dempster und Heinks. **Analytische Diskussion/Anhang:** 4 und 8 mit Nash/Tian. **Partikelbegleitstoffe:** 7 mit Djapovic/Schür. **5/6/15:** nur bei einer eigenen Frage nach physiologischem Zustand bzw. Partikelreaktion; Literatur allein macht sie nicht zum Hauptbefund. 9, 10, 12 und 14 bleiben ohne weitere Klärung eher Grenzen/Anhang.

Die Zuordnung „erstes Screening und 01.04. EtOH, 27.04. und 15.05. DMSO“ ist die vorläufige Interpretation der Nutzererinnerung. DMSO-Dosis und passende Lösungsmittelkontrollen fehlen. Aus dieser Zuordnung wird keine Kausalität abgeleitet.

## Vergleichsmatrix der Publikationen
'''
md=[intro]
for i,r in enumerate(rows,1):
    md += [f'### {i}. {r["reference"]}',f'[{r["title"]}]({r["url"]})','',
           f'**Thema / Abbildungen:** {r["theme"]} / {r["figures"]}',
           f'**Publizierter Befund:** {r["finding"]}',f'**Bezug zu deinen Daten:** {r["use"]}',
           f'**Vergleichsgrenze:** {r["limit"]}',f'**Geprüfter Zugang:** {r["access"]}','']
md+=['''## Zusätzliche Referenzen und offene Punkte

- [MassBank-/NIST-Spektren für Dodecylsulfat, über PubChem](https://pubchem.ncbi.nlm.nih.gov/compound/Dodecyl-sulfate): negatives Vorläuferion 265,1479; Spektrenreferenz, keine Veröffentlichung über deine Partikel. Der C14-Alkylsulfat-Kandidat hat rechnerisch ungefähr 293,1792, während der ursprüngliche Export 293,17850 nennt (etwa −2,4 ppm bei dieser Rundung). Identität und Homologenbeziehung müssen über MS/MS geprüft werden.
- [Q-Exactive-Kalibrationsprotokoll](https://fbilabqsd.fbi.gov/file-repository/instruments/ioss-726-05-q-exactive-lc-ms-performance-monitoring-and-maintenance.pdf): 265,1479 wird auch als SDS-Kalibrationsion verwendet. Das eröffnet eine instrumentelle Hintergrundalternative, beweist aber keine entsprechende Kontamination in deinem Lauf.
- [Phospholipids containing ether-bound hydrocarbon-chains are essential for efficient phagocytosis and neutral lipids of the ester-type perturb development in Dictyostelium (2020)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7375469/): ergänzender direkter Zusammenhang zwischen Lipidzusammensetzung, Phagozytose und Entwicklung. Kein Beleg für die molekulare Identität deiner LPE/LPC-Features.
- Für die genaue Identität des blauen Fluoreszenzfarbstoffs, die PE-Verunreinigung und einen bestimmten Ursprung des 293er-Signals wurde keine produktspezifische Quelle gefunden.
- In dieser Recherche wurde keine belastbare begutachtete Primärarbeit gefunden, die einen nativen PET-/TPA-Abbau durch Dicty-Wildtyp unter deinen Bedingungen nachweist. Das ist keine erschöpfende Abwesenheits- oder Neuheitsbehauptung.
- Für vermeintliche pharmakologische Bibliothekstreffer wie Vidarabin und den chimerisch annotierten Meglutol-Kandidaten ergibt sich keine tragfähige biologische Zuordnung. Diese Namen sollten nicht durch nachträgliche Literaturgeschichten zu gesicherten Stoffen werden.

## Formulierungsentwürfe für die englische Diskussion

**Substrate scope.** The contrasting responses to BHET and PET are compatible with a distinction between hydrolysis of accessible small ester substrates and attack on a polymer surface. Enzyme screens have demonstrated different capacities for BHET and MHET hydrolysis, while PET crystallinity can substantially affect product release. The present data therefore support further investigation of BHET-associated turnover without establishing comparable activity against the fluorescent PET particles. (Beech et al., 2022; Thomsen et al., 2023.)

**Cosolvent dependence.** The change from ethanol to DMSO introduces an additional difference between experiments. Published PET-hydrolase studies report beneficial, negligible and inhibitory effects of DMSO, and medium engineering can alter the distribution of hydrolysis products. These comparisons support solvent-dependent substrate availability or enzyme behaviour as possible contributors to the different trajectories, but the concentrations and reaction systems differ substantially from the present cultures. (Erickson et al., 2022; Ambrose-Dempster et al., 2023; Heinks et al., 2025.)

**Particle-associated signals.** The high initial abundance of the two PET-associated features is compatible with compounds introduced with the particle preparation. Residual SDS has been demonstrated in experimentally prepared PET nanoparticles, providing a precedent for considering particle-associated surfactants. However, neither the exact identities nor the source of the present features can be established from mass agreement alone. (Djapovic et al., 2023.)

**Broader metabolism.** The accompanying amino-acid and organic-acid signals may reflect broader changes in cellular or medium composition. Isotope-labelling studies in differentiating Dictyostelium have linked amino-acid catabolism to central metabolism, providing a physiological context for these candidates. Because the present measurements do not resolve carbon origin or intracellular flux, these features cannot demonstrate incorporation of BHET- or TPA-derived carbon. (Kelleher et al., 1979; Kelly et al., 1979.)
''']
(out/'LITERATURE_DISCUSSION.md').write_text('\n\n'.join(md),encoding='utf-8')
(out/'sources.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')
cards=[]
for i,r in enumerate(rows,1):
    body=''.join(f'<p><b>{label}:</b> {html.escape(r[key])}</p>' for label,key in [('Befund','finding'),('Bezug zu deinen Daten','use'),('Grenze','limit'),('Geprüfter Zugang','access')])
    cards.append(f'<article data-search="{html.escape(" ".join(str(v) for v in r.values()),quote=True)}"><small>{html.escape(r["theme"])} · Abbildungen {html.escape(r["figures"])}</small><h2>{i}. {html.escape(r["reference"])}</h2><a href="{html.escape(r["url"])}">{html.escape(r["title"])}</a>{body}</article>')
(out/'index.html').write_text('''<!doctype html><html lang="de"><meta charset="utf-8"><title>Literaturvergleich LC–MS</title><style>body{font:16px/1.6 Arial,sans-serif;background:#f4f5f2;color:#26332e;margin:0}main{max-width:1000px;margin:auto;padding:35px}article{background:white;padding:25px;margin:20px 0;border-left:4px solid #1b9e77}h2{font-size:21px}small{color:#65716a}a{color:#14755b}input{width:90%;padding:14px;font-size:17px;border:1px solid #aaa;border-radius:4px}header{position:sticky;top:0;background:#f4f5f2;padding:10px 0}b{font-weight:600}</style><main><h1>Literaturvergleich für die LC–MS-Diskussion</h1><p>Recherche vom 4. November 2026 · 26 ausgewählte Arbeiten · Primärliteratur mit einer separat gekennzeichneten Abschlussarbeit.</p><p><a href="LITERATURE_DISCUSSION.md">Gesamtauswertung mit Massenübersicht und englischen Textentwürfen</a></p><header><input id="q" placeholder="Suchen: DMSO, MHET, Citrat, Abbildung …" aria-label="Literatur filtern"></header>'''+''.join(cards)+'''</main><script>document.querySelector('#q').addEventListener('input',e=>{const q=e.target.value.toLowerCase();document.querySelectorAll('article').forEach(a=>a.hidden=!a.dataset.search.toLowerCase().includes(q))})</script></html>''',encoding='utf-8')
print(f'Wrote {len(rows)} literature records and discussion review.')
