# Exploratory reanalysis of the first experiment; not a reconstruction of MZmine settings.
args <- commandArgs(FALSE)
root <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', args, value=TRUE))))
.libPaths(c(file.path(root,'r_lib'), .libPaths()))
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
out <- file.path(root,'exploratory'); dir.create(out,showWarnings=FALSE)
f <- read.csv(file.path(root,'..','ms_pks13','input','mzwizard_PKS13_neg_full_feature_table.csv'),check.names=FALSE)
cn <- grep('^datafile:.*:area$',names(f),value=TRUE)
sn <- sub(':area$','',sub('^datafile:','',cn))
use <- sn!='B_4_1.raw'; cn<-cn[use];sn<-sn[use]
m <- data.frame(sample=sn,group=unname(c(B='BHET',H='HL5',P='PET')[substr(sn,1,1)]),
 day=as.integer(sub('^[BHP]_([0-9]+)_.*','\\1',sn)),
 flask=as.integer(sub('.*_([0-9]+).raw','\\1',sn)))
X <- t(as.matrix(f[,cn])); colnames(X)<-f$id; rownames(X)<-sn
observed<-is.finite(X)&X>0
# Retain features observed in >=80% of at least one condition, allowing group-specific features.
coverage<-sapply(c('BHET','PET','HL5'),function(g) colMeans(observed[m$group==g,,drop=FALSE]))
keep<-apply(coverage,1,max)>=.8
replacement<-apply(X,2,function(z) min(z[is.finite(z)&z>0])/2)
Z<-X
for(j in seq_len(ncol(Z))) Z[!observed[,j],j]<-replacement[j]
L<-log2(Z[,keep,drop=FALSE])
pca<-prcomp(L,center=TRUE,scale.=TRUE)
ve<-100*pca$sdev^2/sum(pca$sdev^2)
scores<-cbind(m,pca$x)
loadings<-cbind(f[match(colnames(L),f$id),c('id','mz','rt')],pca$rotation)
loadings$contribution_PC12<-rowSums(pca$rotation[,1:2,drop=FALSE]^2)/2*100
filter_table<-data.frame(id=f$id,mz=f$mz,rt=f$rt,coverage,retained=keep,replacement=replacement)
write.csv(filter_table,file.path(out,'feature_preprocessing.csv'),row.names=FALSE)
write.csv(scores,file.path(out,'PCA_scores.csv'),row.names=FALSE)
write.csv(loadings,file.path(out,'PCA_loadings.csv'),row.names=FALSE)
write.csv(data.frame(PC=seq_along(ve),variance_percent=ve),file.path(out,'PCA_variance.csv'),row.names=FALSE)
pal<-c(BHET='#1B9E77',PET='#D95F02',HL5='#7570B3')
theme_set(theme_classic(base_size=10,base_family='sans')+theme(
 axis.text=element_text(colour='#353535'),axis.line=element_line(linewidth=.35),
 axis.ticks=element_line(linewidth=.3),legend.position='top',legend.title=element_blank(),
 plot.title=element_text(size=11,face='bold'),strip.background=element_blank(),
 strip.text=element_text(size=11,face='bold'),plot.margin=margin(10,15,10,10)))
plots<-list()
saveplot<-function(p,name,w=8,h=4){
 plots[[name]]<<-p
 ggsave(file.path(out,paste0(name,'.png')),p,width=w,height=h,dpi=220,bg='white',type='cairo')
 ggsave(file.path(out,paste0(name,'.pdf')),p,width=w,height=h,device=cairo_pdf,bg='white')
 ggsave(file.path(out,paste0(name,'.svg')),p,width=w,height=h,device=svglite::svglite,bg='white')
}
summary_pc<-function(a,b){
 do.call(rbind,lapply(split(scores,interaction(scores$group,scores$day,drop=TRUE)),function(d)
 data.frame(group=d$group[1],day=d$day[1],n=nrow(d),x=mean(d[[a]]),y=mean(d[[b]]),sx=sd(d[[a]]),sy=sd(d[[b]]))))
}
pcplot<-function(a=1,b=2,facets=FALSE){
 d<-summary_pc(paste0('PC',a),paste0('PC',b))
 d<-d[order(d$group,d$day),]
 p<-ggplot(d,aes(x,y,colour=group))+geom_hline(yintercept=0,colour='#e6e6e6',linewidth=.3)+
 geom_vline(xintercept=0,colour='#e6e6e6',linewidth=.3)+
 geom_segment(aes(x=x-sx,xend=x+sx,yend=y),linewidth=.45,alpha=.65)+
 geom_segment(aes(y=y-sy,yend=y+sy,xend=x),linewidth=.45,alpha=.65)+
 geom_path(aes(group=group),linewidth=.65)+geom_point(size=2.2)+
 geom_text(aes(label=day),nudge_y=.65,size=3,show.legend=FALSE,check_overlap=FALSE)+
 scale_colour_manual(values=pal)+
 labs(x=sprintf('PC%d (%.1f%%)',a,ve[a]),y=sprintf('PC%d (%.1f%%)',b,ve[b]))
 if(facets)p<-p+facet_wrap(~group,nrow=1)+theme(legend.position='none')
 p
}
saveplot(pcplot(), '01_PCA_overview',6.6,4.8)
saveplot(pcplot(facets=TRUE),'02_PCA_by_condition',10,3.8)
saveplot(pcplot(2,3,TRUE),'03_PCA_PC2_PC3',10,3.8)
saveplot(pcplot(1,3),'08_PCA_PC1_PC3',6.6,4.8)
# Ranked contributions without selecting features based on the desired pathway.
top<-head(loadings[order(-loadings$contribution_PC12),],14)
top$label<-sprintf('%.5f | %.2f min',top$mz,top$rt)
top$label<-factor(top$label,levels=rev(top$label))
top$core<-ifelse(top$id %in% c(77,88,96,97),'Selected pathway features','Other features')
p<-ggplot(top,aes(contribution_PC12,label,fill=core))+geom_col(width=.65)+
 scale_fill_manual(values=c('Selected pathway features'='#1B9E77','Other features'='#808080'))+
 labs(x='Contribution to PC1 + PC2 (%)',y='m/z | RT')+theme(legend.position='bottom')
saveplot(p,'04_PCA_feature_contributions',6.8,5.2)
top3<-loadings[order(-loadings$PC3^2),][1:14,]
top3$label<-factor(sprintf('%.5f | %.2f min',top3$mz,top3$rt),
 levels=rev(sprintf('%.5f | %.2f min',top3$mz,top3$rt)))
top3$core<-ifelse(top3$id %in% c(77,88,96,97),'Selected pathway features','Other features')
p3<-ggplot(top3,aes(PC3^2*100,label,fill=core))+geom_col(width=.65)+
 scale_fill_manual(values=c('Selected pathway features'='#1B9E77','Other features'='#808080'))+
 labs(x='Contribution to PC3 (%)',y='m/z | RT')+theme(legend.position='bottom')
saveplot(p3,'09_PC3_feature_contributions',6.8,5.2)
coreids<-c(77,88,96,97,122,141)
# Volcanoes use observed areas only. No PCA imputation enters inference.
# Overall contrasts average log2 abundance within each flask (>=4 days), then Welch test.
test_safe<-function(a,b,paired=FALSE){
 tryCatch({if(paired){ok<-is.finite(a)&is.finite(b);a<-a[ok];b<-b[ok]}
 else {a<-a[is.finite(a)];b<-b[is.finite(b)]}
 if(length(a)<3||length(b)<3)return(NA_real_)
 t.test(a,b,paired=paired)$p.value},error=function(e)NA_real_)
}
obslog<-log2(X);obslog[!observed]<-NA_real_
flaskmean<-function(z,g,days=0:5,min_days=4){
 sapply(1:3,function(r){v<-z[m$group==g&m$flask==r&m$day%in%days];
 if(sum(is.finite(v))<min_days)NA_real_ else mean(v,na.rm=TRUE)})
}
make_contrast<-function(label,g1,g0,temporal=FALSE){
 d<-do.call(rbind,lapply(which(keep),function(j){
 if(temporal){a<-flaskmean(obslog[,j],g1,3:5,2);b<-flaskmean(obslog[,j],g1,0:1,2)}
 else {a<-flaskmean(obslog[,j],g1);b<-flaskmean(obslog[,j],g0)}
 p<-test_safe(a,b,temporal)
 effect<-if(temporal)mean(a-b,na.rm=TRUE)else mean(a,na.rm=TRUE)-mean(b,na.rm=TRUE)
 data.frame(id=f$id[j],mz=f$mz[j],rt=f$rt[j],contrast=label,log2FC=effect,p=p,
 n1=sum(is.finite(a)),n0=sum(is.finite(b)))
 }))
 d$q<-p.adjust(d$p,method='BH');d
}
vol<-rbind(make_contrast('BHET / PET','BHET','PET'),make_contrast('BHET / HL5','BHET','HL5'),
 make_contrast('PET / HL5','PET','HL5'),
 make_contrast('BHET: late / early','BHET',NULL,TRUE),
 make_contrast('PET: late / early','PET',NULL,TRUE),
 make_contrast('HL5: late / early','HL5',NULL,TRUE))
write.csv(vol,file.path(out,'volcano_statistics.csv'),row.names=FALSE)
vol$category<-ifelse(vol$q<.05&abs(vol$log2FC)>=1,ifelse(vol$log2FC>0,'Higher','Lower'),'Other')
vol$category[is.na(vol$category)]<-'Other'
vp<-function(d,adjusted=TRUE){
 d<-d[is.finite(d$p)&is.finite(d$log2FC),]
 d$y<--log10(pmax(if(adjusted)d$q else d$p,.Machine$double.xmin))
 # Numbered keys avoid overlapping five-decimal labels in a crowded volcano.
 d$key<-match(d$id,coreids)
 lab<-d[!is.na(d$key),];lab$ly<-lab$y
 dx<-diff(range(d$log2FC))*.08;dy<-max(d$y)*.075
 for(cc in unique(lab$contrast)){
  ix<-which(lab$contrast==cc);ix<-ix[order(lab$y[ix])]
  placed<-integer()
  for(i in ix){
   while(length(placed)&&any(abs(lab$log2FC[i]-lab$log2FC[placed])<dx & abs(lab$ly[i]-lab$ly[placed])<dy)) lab$ly[i]<-lab$ly[i]+dy
   placed<-c(placed,i)
  }
 }
 p<-ggplot(d,aes(log2FC,y))+geom_hline(yintercept=-log10(.05),linetype=2,colour='#999999',linewidth=.35)+
 geom_vline(xintercept=c(-1,1),linetype=2,colour='#cccccc',linewidth=.35)+
 geom_point(aes(colour=category),size=1.7,alpha=.85)+
 geom_segment(data=lab,aes(xend=log2FC,yend=ly),colour='#444444',linewidth=.35)+
 geom_point(data=lab,shape=21,fill='white',size=2.3,stroke=.5)+
 geom_label(data=lab,aes(y=ly,label=key),size=2.5,label.padding=grid::unit(.12,'lines'),fill='white',linewidth=.3)+
 scale_colour_manual(values=c(Higher='#1B9E77',Lower='#D95F02',Other='#bcbcbc'))+
 facet_wrap(~contrast,nrow=1)+labs(x='log2 fold change',y=if(adjusted)expression(-log[10](q))else expression(-log[10](p)),
 caption='m/z:  1  165.01936     2  209.04550     3  299.07729     4  253.07174     5  265.14792     6  293.17850')+
 theme(legend.position='none',plot.caption=element_text(size=8,hjust=.5,margin=margin(t=12)))
 p
}
overall<-vol[!grepl(':',vol$contrast),];temporal<-vol[grepl(':',vol$contrast),]
saveplot(vp(overall),'05_volcano_conditions_FDR',10,3.8)
saveplot(vp(temporal),'06_volcano_time_FDR',10,3.8)
saveplot(vp(temporal,FALSE),'07_volcano_time_p',10,3.8)
key<-f[match(coreids,f$id),c('id','mz','rt')];key$key<-seq_len(nrow(key))
write.csv(key,file.path(out,'volcano_feature_key.csv'),row.names=FALSE)
# Independent robustness check: median-centred sample profiles, same features and scaling.
Lc<-sweep(L,1,apply(L,1,median),'-');pca2<-prcomp(Lc,center=TRUE,scale.=TRUE)
write.csv(cbind(m,pca2$x),file.path(out,'PCA_median_centered_scores.csv'),row.names=FALSE)
rv<-cor(as.vector(dist(pca$x[,1:3])),as.vector(dist(pca2$x[,1:3])),method='spearman')
report<-c('# Explorative Neu-Auswertung: erstes Experiment','',
 sprintf('%d Proben, %d von %d Features für die PCA.',nrow(L),ncol(L),nrow(f)),
 sprintf('PC1 %.2f %%; PC2 %.2f %%; PC3 %.2f %%.',ve[1],ve[2],ve[3]),
 '', '## Verarbeitung',
 'Peakflächen; kein interner Standard und keine Totalflächen-Normalisierung. B_4_1 gemäß aktueller Entscheidung nicht enthalten.',
 'Featurefilter: positive endliche Fläche in mindestens 80 % der Proben mindestens einer Bedingung. Für PCA fehlende Werte mit halbem featurebezogenem positivem Minimum ersetzt, anschließend log2, Zentrierung und Skalierung auf Standardabweichung 1.',
 'PCA wird auf Einzelproben berechnet; dargestellt sind Mittelwerte pro Bedingung und Tag mit SD entlang beider PC-Achsen. Ziffern bezeichnen Tage, Linien verbinden Tagesmittel. Keine Konfidenzintervalle. Die Scores sind abhängig über wiederholt beprobte Kolben; PCA bleibt deskriptiv.',
 'Loadings: mittlerer prozentualer Beitrag zu PC1 und PC2; Top 14 objektiv nach Beitrag ausgewählt. Features sind nicht zwingend unabhängige Verbindungen (Addukte/Fragmente).',
 '', '## Volcano-Plots',
 'Keine Imputation für Tests. Bedingungen: je Kolben Mittelwert der beobachteten log2-Flächen über mindestens vier Tage; Welch-t-Test auf drei Kolben je Gruppe. Effekt = Differenz dieser Mittelwerte, entsprechend Verhältnis geometrischer Mittel.',
 'Zeitvergleich: früh = Tage 0–1, spät = Tage 3–5. Pro Kolben mindestens zwei beobachtete Werte je Fenster; gepaarter t-Test der drei Kolbenmittel auf log2-Skala. Fenster sind für diese Reanalyse festgelegt und nicht als historische MZmine-Einstellungen behauptet.',
 'Nur Tests mit drei verfügbaren Kolben je Seite (bei Zeitvergleich drei vollständige Paare). BH-FDR getrennt je Kontrast über alle berechenbaren Tests; Farben q < 0.05 und |log2FC| >= 1. p-Ansicht ergänzend explorativ; Farben bleiben FDR-basiert. Feature-Punkte sind keine Einzelproben; SD gehört nicht an diese abgeleiteten Testkoordinaten.',
 'Nicht getestete Features sind fehlend, nicht p=1. Sehr gruppenspezifische Features können wegen fehlender beobachteter Werte nicht getestet werden; die Volcano-Plots bilden deshalb nicht alle biologisch interessanten Features ab.',
 '', '## Robustheit',
 sprintf('Spearman-Korrelation der paarweisen Abstände in PC1–3 mit/ohne zusätzliche probenweise Medianzentrierung: %.3f. Sensitivitäts-Scores exportiert; dies validiert keine bestimmte Normalisierung.',rv),
 '', '## Nummernschlüssel der Volcano-Plots',
 paste(sprintf('%d: m/z %.5f, RT %.3f min (Feature %d)',key$key,key$mz,key$rt,key$id),collapse='\n'),
 '', '## Dateien', 'PNG, PDF und SVG je Grafik; PCA-Scores/Loadings, Featurefilter und vollständige Testtabellen als CSV. Keine identische Wiederherstellung der historischen MZmine-Plots.',
 '',capture.output(sessionInfo()))
writeLines(report,file.path(out,'METHODS_AND_RESULTS.md'))
html<-c('<!doctype html><html lang="de"><meta charset="utf-8"><title>Exploratives Screening</title>',
 '<style>body{font:16px Arial;margin:40px auto;max-width:1150px;color:#292929}img{width:100%;height:auto}section{margin:50px 0}a{color:#167b63}p{line-height:1.5}</style>',
 '<h1>Erstes Experiment · explorative Übersicht</h1><p>PCA: Tagesmittel ± SD. Volcano-Plots: Features, keine Einzelproben. Nummernschlüssel unter den Abbildungen.</p><a href="METHODS_AND_RESULTS.md">Auswertung und Methodik</a>')
for(n in names(plots))html<-c(html,sprintf('<section><h2>%s</h2><a href="%s.pdf">PDF</a> · <a href="%s.svg">SVG</a><img src="%s.png"></section>',n,n,n,n))
html<-c(html,'<h2>Volcano-Schlüssel</h2>',paste(sprintf('<p>%d: m/z %.5f · RT %.3f min</p>',key$key,key$mz,key$rt),collapse=''),'</html>')
writeLines(html,file.path(out,'index.html'))
cat(paste(report[1:5],collapse='\n'),'\n')
cat('Distance robustness:',rv,'\n');print(with(vol,table(contrast,q<.05,useNA='ifany')))
