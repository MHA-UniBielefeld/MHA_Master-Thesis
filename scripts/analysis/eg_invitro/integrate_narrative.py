from pathlib import Path
repo=Path(__file__).resolve().parents[2]
def edit(name,fn):
 p=repo/name;s=p.read_text(encoding='utf-8');p.write_text(fn(s),encoding='utf-8')
def pipeline(s):
 s=s.replace('group=c(1:9,17,18,13,14,15,16,11,10,12)','group=c(1:9,17,18,15,13,16,14,11,10,12)')
 s=s.replace("h<-annotate(h)","h<-annotate(h)\nh$replicate_scope<-ifelse(h$time_h==120,'Endpoint pair index; longitudinal flask identity not established','Longitudinal culture identifier')")
 s=s.replace('pct_change_24_120_provisional=100*(e$EG_pct_provisional/a$EG_pct_provisional-1)','pct_change_24_120_provisional=NA_real_')
 return s
edit('analysis/eg_project/analyze.R',pipeline)
def results(s):
 a=s.index('The endpoint assignment was checked');b=s.index('\n\nRepeated measurement',a)
 s=s[:a]+r'''The original endpoint assignment was confirmed: IDs~37/39 belonged to induced AFT and IDs~36/38 to non-induced AFT at 1\% EG. Mean endpoint peak areas were $26{,}718\pm182$ and $27{,}474\pm247$, respectively; the induced mean was 2.75\% lower. This modest endpoint difference did not establish greater consumption from an equal starting concentration, because the induced cultures already had lower signals at the first available sampling time.''' +s[b:]
 s+='\n\\input{chapters/eg_invitro_results}\n'
 return s
edit('chapters/eg_results.tex',results)
def appendix(s):
 a=s.index('\\section{Endpoint assignment sensitivity}');b=s.index('\\section{Calibration and complete HPLC profiles}',a)
 s=s[:a]+s[b:]
 a=s.index('The complete profiles retain');b=s.index('The complete EG and glucose',a)
 s=s[:a]+'The complete profiles use the confirmed original endpoint assignment: induced AFT IDs~37/39 and non-induced AFT IDs~36/38. Day-specific concentrations remain provisional sensitivity estimates. '+s[b:]
 return s
edit('backmatter/eg_appendix.tex',appendix)
def methods(s):
 s=s.replace('The original endpoint script and ordered input defined scenario~A (+Dox IDs~37/39; $-$Dox IDs~36/38), compared descriptively with the previous reconstruction, scenario~B.','The original endpoint assignment was confirmed by the experimenter and applied throughout: +Dox IDs~37/39 and $-$Dox IDs~36/38.')
 s+='\n\\input{chapters/eg_invitro_methods}\n'
 return s
edit('chapters/eg_methods.tex',methods)
def discussion(s):
 a=s.index('The EG experiments established');b=s.index('\n\n\\subsection',a)
 s=s[:a]+r'''The EG experiments established an expression construct with a sequence-matched AldA--FucO--TEV cassette and an induction-associated anti-2A immunoblot pattern. The culture assay did not demonstrate convincing additional EG depletion, although cell-number trajectories showed transient differences. In the complementary lysate assay, induced AFT with added NAD$^+$ gave a lower EG signal than the other conditions. Together, these observations provide tentative indications that the module may support EG conversion, while the unstable HPLC response prevents a firm quantitative conclusion.''' +s[b:]
 s=s.replace('The unimplemented codon-adapted design remains an option for later optimisation, but the current blot gives no basis for attributing the result to a complete failure of translation.',r'''Codon usage could limit expression even when protein is detectable. \textcite{Vervoort2000} increased heterologous hCG expression in \dicty{} by adapting codons near the start of the coding sequence, whereas further downstream changes had little additional effect in that construct. This supports evaluating the unrealised codon-adapted design as an optimisation strategy, rather than treating non-adapted coding sequences as evidence of failed translation. The magnitude and location of the reported effects cannot be transferred directly to the present 2A-linked cassette: the bacterial inserts occupy internal positions within a longer coding sequence, rather than equivalent independent translation-initiation sites.''')
 s=s.replace('The absence of an empty-vector control and a wild-type plus doxycycline control prevents these contributions from being separated. ','')
 a=s.index('The original endpoint assignment gave');b=s.index('\n\nWith two parallel',a)
 s=s[:a]+r'''The confirmed endpoint comparison gave a 2.75\% lower induced AFT mean than the non-induced comparator. This modest difference does not demonstrate greater consumption, because the induced cultures already had lower signals at the first available sampling time. The chemical interpretation is consequently strongest for the within-day 24--96-h comparison, where no consistent induction-associated increase in EG loss emerged. An exported missing peak is not evidence of complete substrate consumption. The incomplete 0.5\% endpoint and its provisional transcription correction make that condition less informative than the complete 1\% comparison.''' +s[b:]
 a=s.index('With two parallel')
 s=s[:a]+r'''With two parallel flasks from one preculture, the culture experiment describes one preparation rather than reproducibility across independent biological preparations. The transient cell-number differences and the absence of a resolved chemical effect should therefore be considered together, without treating either as a definitive test of EG utilisation.

\subsection{Tentative activity in lysates and its relation to culture behaviour}
The lysate pattern was qualitatively consistent with induction- and cofactor-associated conversion: added NAD$^+$ accompanied a lower EG signal in induced AFT, but not in non-induced AFT. Nevertheless, the same analytical concern applies here. Standard responses increased by 5.7--6.4\% across the sequence, and the putative effect was defined by an endpoint signal rather than an identified product. The approximately 10.3\% difference remaining under a linear-drift scenario shows that one smooth drift model does not eliminate the pattern; it does not validate that correction or exclude sample-specific changes in peak integration and recovery. With one supplied observation per condition, the result is a tentative functional indication requiring substantially more investigation.

If the lysate difference reflects real conversion, its greater apparent magnitude than in cultures is biologically plausible. Disruption changes substrate access and the environment around the enzymes; the assay also supplies NAD$^+$ and fixes the buffer at pH~7.5. Incubation at 37~$^\circ$C and rapid mixing differ from the planned culture conditions of 22~$^\circ$C and orbital shaking. These differences could alter catalytic rates, cofactor availability or substrate exposure. They are candidate explanations, not identified causes. Conversely, differences in sample matrix and processing could also make the lysate signal appear more favourable without a corresponding difference in turnover. The available measurements do not establish that conversion was quantitatively greater in vitro.

Expression in \dicty{} need not reproduce the catalytic environment of \textit{E.~coli}. The balance between oxygen supply and oxidised cofactors discussed by \textcite{Pandit2021}, the oxidative sensitivity addressed by \textcite{Lu1998}, and differences in temperature and intracellular conditions provide specific hypotheses to test. Expression level, protein processing and codon usage could further limit the amount of active enzyme. These mechanisms should be evaluated against independent activity measurements before attributing the culture result to one particular limitation.

\subsection{Analytical routes to a more decisive functional test}
The immediate analytical objective is to connect EG loss with formation of a defined oxidation product. A more selective substrate measurement alone would improve quantification, but paired EG and glycolate measurements would also test the proposed reaction sequence. \textcite{Hlozek2015} validated simultaneous EG and glycolic-acid determination by GC--MS after derivatisation in serum and urine. This establishes a methodological precedent for a substrate--product assay; adaptation to culture medium and glycerol-containing lysates would still require matrix-specific verification.

Targeted LC--MS/MS is another option. \textcite{Imbert2014} quantified EG and other glycols in serum after benzoyl-chloride derivatisation, using chromatographic separation and tandem-mass-spectrometric detection. Such an approach would provide more specific identification than an assigned peak area alone. Its use here would require testing recovery, matrix effects and dilution behaviour in the actual samples rather than transferring the published performance figures. A suitably validated targeted assay for glycolate could complement the EG measurement.

Enzyme assays that follow NADH absorbance at 340~nm would provide a complementary readout of catalytic competence. \textcite{Li2021Cascade} used this principle to assay FucO in the reductive direction in an in-vitro EG-production system. For the oxidative steps proposed here, NADH formation would need to be measured with the corresponding substrates and appropriate background accounting. In a whole-cell lysate, NADH formation is not uniquely attributable to EG oxidation; this approach is therefore most useful alongside chemically specific substrate and product measurements. It could help distinguish inadequate enzyme activity under the assay conditions from insufficient analytical resolution in the HPLC experiment.

The combined evidence supports a cautious conclusion: there are indications of possible EG conversion, but neither reproducible culture-level utilisation nor a quantitatively established lysate activity has yet been demonstrated. Improved analytical specificity and repeated functional measurements are the necessary next steps before optimising cultivation or the expression cassette on the assumption of a confirmed metabolic effect.
'''
 return s
edit('chapters/eg_discussion.tex',discussion)
edit('frontmatter/abstract.tex',lambda s:s.replace('The culture assay did not demonstrate increased EG depletion.','The culture assay did not demonstrate increased EG depletion. A lower EG signal in induced lysate supplemented with NAD$^+$ provided a tentative functional indication, limited by unstable analytical response.'))
edit('chapters/04_discussion.tex',lambda s:s.replace('with increased EG depletion still to be demonstrated.','with culture-level EG depletion still to be demonstrated and a tentative induction- and NAD$^+$-associated signal difference in lysates.').replace('A matched repeat with independent precultures and appropriate vector, induction and cell-free controls would then quantify the culture-level effect.','Repeated measurements with independent preparations and validated substrate--product quantification would then establish whether the tentative lysate result extends to cultures.'))
