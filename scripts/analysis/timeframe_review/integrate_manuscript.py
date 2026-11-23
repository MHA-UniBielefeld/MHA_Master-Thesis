from pathlib import Path
import shutil
root=Path('.')
fig=root/'figures/microfluidics'
for src,dst in [('timeframe_main.pdf','silica_timelapse_1.pdf'),('timeframe2_main.pdf','silica_timelapse_2.pdf'),('timeframe3_main.pdf','pet_timelapse.pdf'),('timeframe_appendix.pdf','silica_timelapse_1_full.pdf'),('timeframe2_appendix.pdf','silica_timelapse_2_full.pdf'),('timeframe3_appendix.pdf','pet_timelapse_full.pdf')]:
 shutil.copyfile(root/'output/pdf'/src,fig/dst)
p=root/'chapters/microfluidics_results.tex';s=p.read_text(encoding='utf-8')
a=s.index('In the exploratory 5-min recordings');b=s.index('\\subsection{Long-term PET trajectories',a)
s=s[:a]+r'''\begin{figure}[!htbp]
\centering
\includegraphics[width=\textwidth]{microfluidics/flask_overlays.pdf}
\caption[Initial microscopic observations of PET-associated signals]{Initial microscopic observations of PET-associated signals in \dicty. Phase-contrast/fluorescence overlays of samples from the flask experiment after (A)~1~h and (B)~4~d, with PET suspension added at 1\% (v/v). Scale bars: 20~$\mu$m, retained from the supplied images. These fields illustrate cell-associated signals and do not quantify population growth.}\label{fig:micro-flask}
\end{figure}

\subsection{Silica uptake and release contrasted with PET handling}
The 5-min recordings showed particle uptake followed by release in two silica examples, with release observed approximately 45--90~min after uptake (Figure~\ref{fig:micro-silica-timelapse}). No comparable PET-release event was observed in the inspected PET recordings. The selected PET example illustrates this difference over a continuous 155-min observation window, from $t=40$ to $195$~min (Figure~\ref{fig:micro-pet-timelapse}). The complete supplied sequences are shown in Appendix~\ref{sec:micro-full-timelapses}.
% The approximate silica uptake-to-release range (45--90 min) is supplied by the experimenter,
% not a newly computed distribution. The excerpts span 75--135 and 20--90 min;
% do not equate excerpt duration with the residence time of each individual particle.
% PET 155 min is the recording window, not 155 min measured from completed uptake.

\begin{figure}[p]
\centering
{\raggedright\textbf{A}\par}
\includegraphics[width=\textwidth]{microfluidics/silica_timelapse_1.pdf}
\par\vspace{2mm}
{\raggedright\textbf{B}\par}
\includegraphics[width=\textwidth]{microfluidics/silica_timelapse_2.pdf}
\caption[Two examples of silica uptake and subsequent release]{Two examples of silica-particle uptake and subsequent release by \dicty. Selected phase-contrast/fluorescence overlays from recordings acquired at 5-min intervals. (A)~First example, shown at 85, 90, 120, 125, 130 and 135~min. (B)~Second example, shown at 20, 25, 30, 35, 65, 75, 85 and 90~min. Orange arrows indicate particle-associated features selected for visual tracking. Times are relative to timepoint~1 of each recording ($t=0$), rather than to the uptake event. Original scale bars: (A)~10~$\mu$m; (B)~20~$\mu$m. Complete sequences: Figures~\ref{fig:micro-silica-full-1} and~\ref{fig:micro-silica-full-2}.}\label{fig:micro-silica-timelapse}
\end{figure}

\begin{figure}[!htbp]
\centering
\includegraphics[width=\textwidth]{microfluidics/pet_timelapse.pdf}
\caption[PET uptake without observed release during a 155-min recording]{PET uptake without an observed release event during a 155-min observation window. Selected phase-contrast/fluorescence overlays show $t=40$, 50, 55, 105, 110 and 195~min from a recording acquired at 5-min intervals. Orange arrows indicate particle-associated features selected for visual tracking. Timepoint~1 defines $t=0$; the supplied sequence starts at timepoint~9 ($t=40$~min). Original scale bars: 10~$\mu$m. The complete 32-frame sequence is shown in Figures~\ref{fig:micro-pet-full-1} and~\ref{fig:micro-pet-full-2}.}\label{fig:micro-pet-timelapse}
\end{figure}

'''+s[b:];p.write_text(s,encoding='utf-8')
p=root/'chapters/microfluidics_discussion.tex';s=p.read_text(encoding='utf-8');a=s.index('Artificial particles are established probes');b=s.index('A closer material-related comparison',a)
s=s[:a]+r'''The contrast between silica and PET is informative in the context of normal phagosome maturation. Indigestible material is ordinarily returned to the extracellular space by exocytosis after passage through the endolysosomal pathway. \textcite{Rauchenberger1997} described release of indigestible remnants after approximately 60--90~min, while \textcite{Carnell2011} established the role of WASH-dependent actin assembly in V-ATPase retrieval, postlysosomal neutralisation and exocytosis. The two silica examples, with uptake followed by release within approximately 45--90~min, agree with this expected behaviour (Figure~\ref{fig:micro-silica-timelapse}). In contrast, no comparable release was observed throughout the 155-min PET example (Figure~\ref{fig:micro-pet-timelapse}).

This contrast strengthens the hypothesis of intracellular PET degradation: silica demonstrates that uptake can be followed by visible particle release under the experimental conditions, whereas PET did not follow this observed uptake--release pattern. Together with the cell-associated decline in detectable PET particles in the longer recordings, it provides a coherent argument for investigating degradative processing of PET. The distinction is nevertheless mechanistic: absent release alone cannot distinguish degradation from prolonged retention or altered endocytic trafficking, so chemical evidence is required to establish polymer cleavage.

'''+s[b:];p.write_text(s,encoding='utf-8')
p=root/'chapters/microfluidics_methods.tex';s=p.read_text(encoding='utf-8');needle='Their display intensities were not used for quantitative analysis.';assert needle in s;s=s.replace(needle,needle+' For the three selected 5-min time-lapse examples, timepoint~1 was assigned to $t=0$ and subsequent times were calculated in 5-min increments. The supplied excerpts began at timepoints~16 and~5 for silica and timepoint~9 for PET. Original arrow annotations were retained, and time labels were added outside the microscopy image boundaries.');p.write_text(s,encoding='utf-8')
p=root/'backmatter/microfluidics_appendix.tex';s=p.read_text(encoding='utf-8');needle='\\section{Chamber mounting and acquisition documentation}';assert needle in s
block=r'''\section{Complete particle uptake and release sequences}\label{sec:micro-full-timelapses}
The complete supplied sequences corresponding to Figures~\ref{fig:micro-silica-timelapse} and~\ref{fig:micro-pet-timelapse} are reproduced below. Images are ordered from left to right and then from top to bottom. Consecutive images are separated by 5~min; timepoint~1 of each recording defines $t=0$. Original image content, scale bars and arrow annotations were retained.

\begin{figure}[p]
\centering
\includegraphics[width=\textwidth,height=0.78\textheight,keepaspectratio]{microfluidics/silica_timelapse_1_full.pdf}
\caption[Complete first silica time series]{Complete first silica example: 13 images from $t=75$ to $135$~min, acquired at 5-min intervals. Selected frames are shown in Figure~\ref{fig:micro-silica-timelapse}A. Orange arrows guide visual tracking of particle-associated features. Scale bars: 10~$\mu$m.}\label{fig:micro-silica-full-1}
\end{figure}
\clearpage
\begin{figure}[p]
\centering
\includegraphics[width=\textwidth,height=0.78\textheight,keepaspectratio]{microfluidics/silica_timelapse_2_full.pdf}
\caption[Complete second silica time series]{Complete second silica example: 15 images from $t=20$ to $90$~min, acquired at 5-min intervals. Selected frames are shown in Figure~\ref{fig:micro-silica-timelapse}B. Orange arrows guide visual tracking of particle-associated features. Scale bars: 20~$\mu$m.}\label{fig:micro-silica-full-2}
\end{figure}
\clearpage
\begin{figure}[p]
\centering
\includegraphics[page=1,width=\textwidth,height=0.78\textheight,keepaspectratio]{microfluidics/pet_timelapse_full.pdf}
\caption[Complete PET time series, first half]{Complete PET example, first half: 16 consecutive images from $t=40$ to $115$~min at 5-min intervals. The recording continues in Figure~\ref{fig:micro-pet-full-2}; selected frames are shown in Figure~\ref{fig:micro-pet-timelapse}. Orange arrows guide visual tracking of particle-associated features. Scale bars: 10~$\mu$m.}\label{fig:micro-pet-full-1}
\end{figure}
\clearpage
\begin{figure}[p]
\centering
\includegraphics[page=2,width=\textwidth,height=0.78\textheight,keepaspectratio]{microfluidics/pet_timelapse_full.pdf}
\caption[Complete PET time series, second half]{Complete PET example, second half: 16 consecutive images from $t=120$ to $195$~min at 5-min intervals, continuing Figure~\ref{fig:micro-pet-full-1}. Together, both parts cover 155~min without an observed PET-release event. Scale bars: 10~$\mu$m.}\label{fig:micro-pet-full-2}
\end{figure}
\clearpage
'''
s=s.replace(needle,block+'\n'+needle,1);p.write_text(s,encoding='utf-8')
p=root/'references.bib';s=p.read_text(encoding='utf-8');assert '@article{Rauchenberger1997,' not in s;s+=r'''

% Verified against PubMed 9276759 and the publisher-indexed abstract, 2026-11-14.
@article{Rauchenberger1997,
 author = {Rauchenberger, R. and Hacker, U. and Murphy, J. and Niewöhner, J. and Maniak, M.},
 title = {Coronin and vacuolin identify consecutive stages of a late, actin-coated endocytic compartment in \textit{Dictyostelium}},
 journaltitle = {Curr. Biol.}, year = {1997}, volume = {7}, number = {3}, pages = {215--218},
 doi = {10.1016/S0960-9822(97)70093-9}
}
''';p.write_text(s,encoding='utf-8')
