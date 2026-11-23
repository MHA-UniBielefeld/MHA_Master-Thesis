from pathlib import Path
import shutil

root=Path(__file__).resolve().parents[2]
for source,target in [('Klonierschema_final.pdf','cloning_author.pdf'),('Expressionskassette_Westernblot.pdf','cassette_blot_author.pdf')]:
    shutil.copy2(root/'output/pdf'/source,root/'figures/eg'/target)
p=root/'chapters/eg_results.tex';s=p.read_text(encoding='utf-8')
s=s.replace(r'\includegraphics[width=\textwidth]{eg/cloning_placeholder.pdf}',r'\includegraphics[width=\textwidth,height=0.84\textheight,keepaspectratio]{eg/cloning_author.pdf}')
start=s.index(r'\caption[Assembly of pDM310-AFT]');end=s.index(r'\label{fig:eg-cloning}',start)
s=s[:start]+r'''\caption[Assembly of pDM310-AFT]{Assembly of pDM310-AFT. (A) Individual insertion of \textit{aldA} and \textit{fucO} into pV2AT and assembly of pV2AT-aldA-fucO. (B) Addition of the TEV protease coding sequence and transfer of the AFT cassette to pDM310. Hatched regions indicate incomplete features at the respective assembly stage; red ellipses identify homologous regions used for seamless cloning. Colours identify the features listed in the legend. Plasmids, fragments and features are schematic and not drawn to scale.}'''+s[end:]
start=s.index('% Retain the cassette artwork');end=s.index(r'\label{fig:eg-molecular}',start)
s=s[:start]+r'''\includegraphics[width=\textwidth]{eg/cassette_blot_author.pdf}
\caption[Expression cassette and anti-2A immunoblot]{Expression cassette and anti-2A immunoblot. (A) Schematic organisation of the 4,878-bp expression cassette, not drawn to scale. Brown segments denote 2A sequences, yellow segments labelled TEV denote TEV cleavage sites, and pink denotes the TEV protease coding sequence. The complete cassette matched the supplied final sequencing consensus. (B) Anti-2A immunoblot with lanes containing marker, non-transformed wild type (WT), doxycycline-induced pDM310-AFT (+Dox) and non-induced pDM310-AFT ($-$Dox). Detection used anti-2A ABS31 and alkaline-phosphatase-conjugated goat anti-rabbit IgG A3687, each at 1:5,000. Marker labels indicate molecular mass in kDa. The marked induced signal regions are compatible with AldA--2A, FucO--2A and VenusN--2A/TEV--2A. Predicted masses after 2A-mediated separation, including retained linkers and before TEV-mediated removal of extensions, are 55.8, 44.0, 29.0 and 31.1~kDa, respectively. These are candidate assignments based on migration and predicted mass; VenusN--2A and TEV--2A may contribute to the same lower signal region. The author-supplied labelled blot is reproduced without intensity adjustment or lane splicing; the original photograph is provided in Figure~\ref{fig:eg-blot-original}.}'''+s[end:]
p.write_text(s,encoding='utf-8')
p=root/'chapters/eg_discussion.tex';s=p.read_text(encoding='utf-8')
needle='The antibody used here recognises'
assert needle in s
paragraph=r'''A closely related implementation was reported by \textcite{Reimer2022}, who expressed a polycistronic cassette in \dicty{} and detected 2A-tagged products using the same ABS31 primary and A3687 secondary antibodies. Their anti-2A blot (Fig.~4c) shows additional bands in the non-induced control as well as the assigned induction-associated products. This provides a precedent for target-associated signals occurring alongside background reactivity and supports interpreting the present blot through the comparison with wild-type and non-induced controls. The comparison is mechanistically qualified: their blot used the TEV-free pChR1 construct, whereas the present AFT cassette includes TEV protease.

'''
s=s.replace(needle,paragraph+needle,1);p.write_text(s,encoding='utf-8')
p=root/'references.bib';s=p.read_text(encoding='utf-8');assert '@article{Reimer2022,' not in s
s+=r'''

% Publisher PDF, Fig. 4b-c and Methods; metadata verified against PubMed 34992245.
@article{Reimer2022,
  author = {Reimer, Christin and Kufs, Johann E. and Rautschek, Julia and Regestein, Lars and Valiante, Vito and Hillmann, Falk},
  title = {Engineering the amoeba {\textit{Dictyostelium discoideum}} for biosynthesis of a cannabinoid precursor and other polyketides},
  journaltitle = {Nat. Biotechnol.}, year = {2022}, volume = {40}, number = {5}, pages = {751--758},
  doi = {10.1038/s41587-021-01143-8}
}
''';p.write_text(s,encoding='utf-8')
