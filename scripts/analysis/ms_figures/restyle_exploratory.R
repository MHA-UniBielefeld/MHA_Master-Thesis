# Presentation-only revision. Reads fixed scores and statistics; no new analysis.
args<-commandArgs(FALSE)
root<-dirname(normalizePath(sub('^--file=','',grep('^--file=',args,value=TRUE))))
.libPaths(c(file.path(root,'r_lib'),.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
src<-file.path(root,'exploratory');out<-file.path(src,'redesign');dir.create(out,showWarnings=FALSE)
s<-read.csv(file.path(src,'PCA_scores.csv'));v<-read.csv(file.path(src,'PCA_variance.csv'))
l<-read.csv(file.path(src,'PCA_loadings.csv'));vs<-read.csv(file.path(src,'volcano_statistics.csv'))
pal<-c(BHET='#1B9E77',PET='#D95F02',HL5='#7570B3')
s$group<-factor(s$group,levels=names(pal))
theme_set(theme_classic(base_size=9,base_family='sans')+theme(
 axis.line=element_line(colour='#999999',linewidth=.25),axis.ticks=element_line(colour='#999999',linewidth=.25),
 axis.text=element_text(colour='#626262',size=8),axis.title=element_text(size=9,colour='#333333'),
 axis.title.x=element_text(margin=margin(t=7)),axis.title.y=element_text(margin=margin(r=7)),
 legend.title=element_blank(),legend.position='top',legend.text=element_text(size=9),
 legend.key.width=grid::unit(13,'pt'),legend.margin=margin(0,0,7,0),
 strip.background=element_blank(),strip.text=element_text(face='bold',size=10,hjust=0),
 plot.title=element_text(size=10,face='bold',margin=margin(b=12)),
 plot.tag=element_text(size=11,face='bold'),plot.margin=margin(8,12,8,8),
 panel.spacing=grid::unit(18,'pt')))
plots<-list();dims<-list()
savep<-function(p,name,w,h){
 plots[[name]]<<-p;dims[[name]]<<-c(w,h)
 for(ext in c('png','pdf','svg')){
  if(ext=='png')ggsave(file.path(out,paste0(name,'.png')),p,width=w,height=h,dpi=250,bg='white',type='cairo')
  if(ext=='pdf')ggsave(file.path(out,paste0(name,'.pdf')),p,width=w,height=h,device=cairo_pdf,bg='white')
  if(ext=='svg')ggsave(file.path(out,paste0(name,'.svg')),p,width=w,height=h,device=svglite::svglite,bg='white')
 }
}
d<-do.call(rbind,lapply(split(s,interaction(s$group,s$day,drop=TRUE)),function(z)
 do.call(rbind,lapply(1:3,function(k)data.frame(group=z$group[1],day=z$day[1],pc=k,
 mean=mean(z[[paste0('PC',k)]]),sd=sd(z[[paste0('PC',k)]]))))))
d$group<-factor(d$group,levels=names(pal));d<-d[order(d$group,d$pc,d$day),]
# PCA trajectory panels: numbered centres, no floating annotations or overlaid conditions.
phase<-function(k){
 a<-d[d$pc==1,];b<-d[d$pc==k,];stopifnot(all(a$day==b$day),all(a$group==b$group))
 z<-data.frame(group=a$group,day=a$day,x=a$mean,sx=a$sd,y=b$mean,sy=b$sd)
 z$tx<-z$x;z$ty<-z$y
 if(k==3){
  z$ty<-z$y+.8
  z$tx[z$group=='HL5'&z$day==0]<-z$x[z$group=='HL5'&z$day==0]-1.2
  z$ty[z$group=='HL5'&z$day==4]<-z$y[z$group=='HL5'&z$day==4]-.8
  z$tx[z$group=='HL5'&z$day%in%c(3,4)]<-z$x[z$group=='HL5'&z$day%in%c(3,4)]-1.4
  z$ty[z$group=='HL5'&z$day==3]<- -2
  z$ty[z$group=='HL5'&z$day==4]<- -4.3
  z$tx[z$group=='PET'&z$day==2]<-z$x[z$group=='PET'&z$day==2]+1
  z$ty[z$group=='PET'&z$day==3]<-z$y[z$group=='PET'&z$day==3]-.9
 }
 p<-ggplot(z,aes(x,y,colour=group))+
 geom_hline(yintercept=0,colour='#ededed',linewidth=.25)+geom_vline(xintercept=0,colour='#ededed',linewidth=.25)+
 geom_segment(aes(x=x-sx,xend=x+sx,yend=y),linewidth=.35,alpha=.3)+
 geom_segment(aes(y=y-sy,yend=y+sy,xend=x),linewidth=.35,alpha=.3)+
 geom_path(aes(group=group),linewidth=.4,alpha=.65)+
 facet_wrap(~group,nrow=1)+scale_colour_manual(values=pal)+
 scale_x_continuous(breaks=c(-10,0,10),expand=expansion(mult=.10))+
 scale_y_continuous(breaks=c(-10,-5,0,5),expand=expansion(mult=.12))+
 labs(x=sprintf('PC1 (%.1f%%)',v$variance_percent[1]),y=sprintf('PC%d (%.1f%%)',k,v$variance_percent[k]))+
 theme(legend.position='none')
 if(k==2)p<-p+geom_point(shape=21,fill='white',size=4.1,stroke=.55)+geom_text(aes(label=day),size=2.25)
 else p<-p+geom_point(shape=21,fill='white',size=1.8,stroke=.55)+geom_text(aes(x=tx,y=ty,label=day),size=2.4)
 p
}
savep(phase(2),'01_PCA_trajectories',8.2,3.1)
savep(phase(3),'02_PCA_PC1_PC3',8.2,3.1)
# Most legible time representation of the same fixed PC scores. SD is a ribbon.
timepanels<-lapply(1:3,function(k){
 z<-d[d$pc==k,]
 ggplot(z,aes(day,mean,colour=group,fill=group))+
 geom_hline(yintercept=0,colour='#e5e5e5',linewidth=.25)+
 geom_ribbon(aes(ymin=mean-sd,ymax=mean+sd),alpha=.10,colour=NA)+
 geom_line(linewidth=.65)+geom_point(shape=21,fill='white',size=1.7,stroke=.65)+
 scale_colour_manual(values=pal)+scale_fill_manual(values=pal)+
 scale_x_continuous(breaks=0:5,expand=expansion(mult=c(.04,.06)))+
 labs(x='Cultivation time (d)',y='Score',title=sprintf('PC%d (%.1f%%)',k,v$variance_percent[k]))
})
p<-wrap_plots(timepanels,nrow=1,guides='collect')&theme(legend.position='bottom')
savep(p,'03_PCA_scores_over_time',8.4,3.05)
# Lollipop contribution charts: less visual weight than fourteen full bars.
loadingplot<-function(k){
 z<-l;z$contribution<-if(k==3)z$PC3^2*100 else z$contribution_PC12
 z<-head(z[order(-z$contribution),],14)
 z$mass<-sprintf('%.5f',z$mz)
 # Distinguish same-mass RT peaks without adding RT to every row.
 dup<-duplicated(z$mass)|duplicated(z$mass,fromLast=TRUE)
 z$mass[dup]<-sprintf('%s · %.2f min',z$mass[dup],z$rt[dup])
 z$mass<-factor(z$mass,levels=rev(z$mass));z$col<-ifelse(z$id%in%c(77,88,96,97),'#1B9E77','#9da4a6')
 ggplot(z,aes(contribution,mass))+
 geom_segment(aes(x=0,xend=contribution,yend=mass),colour='#e1e4e4',linewidth=.6)+
 geom_point(aes(colour=col),size=2.4)+scale_colour_identity()+
 scale_x_continuous(expand=expansion(mult=c(0,.08)))+
 labs(x=if(k==3)'Contribution to PC3 (%)'else'Mean contribution to PC1 and PC2 (%)',y='m/z')+
 theme(axis.ticks.y=element_blank(),axis.line.y=element_blank(),axis.text.y=element_text(size=9))
}
savep(loadingplot(3),'04_PC3_contributions',5.1,4.1)
savep(loadingplot(2),'05_PC1_PC2_contributions',5.1,4.1)
# Mass labels placed in a reserved upper band; anchor dots always remain at true coordinates.
volcano<-function(contrast,ids){
 z<-vs[vs$contrast==contrast&is.finite(vs$p)&is.finite(vs$log2FC),]
 z$y<--log10(pmax(z$q,.Machine$double.xmin))
 z$hit<-ifelse(z$q<.05&abs(z$log2FC)>=1,ifelse(z$log2FC>0,'higher','lower'),'other')
 lab<-z[z$id%in%ids,];lab<-lab[order(lab$log2FC),]
 xr<-range(c(z$log2FC,-1,1));yr<-max(c(z$y,1.4))
 if(nrow(lab)){
 lab$lx<-lab$log2FC+c(-1.8,1.5)[seq_len(nrow(lab))]
 lab$lx<-pmin(lab$lx,if(grepl(':',contrast))6.5 else 12)
 lab$ly<-lab$y+c(.45,.8)[seq_len(nrow(lab))]*if(grepl(':',contrast)).65 else 1
 lab$mass<-sprintf('%.5f',lab$mz)
 }
 p<-ggplot(z,aes(log2FC,y))+
 geom_hline(yintercept=-log10(.05),colour='#a9a9a9',linewidth=.3,linetype='dashed')+
 geom_vline(xintercept=c(-1,1),colour='#e0e0e0',linewidth=.25,linetype='dashed')+
 geom_point(aes(colour=hit),size=1.55,alpha=.8)+
 scale_colour_manual(values=c(higher='#1B9E77',lower='#D95F02',other='#c9cccd'))+
 scale_x_continuous(limits=if(grepl(':',contrast))c(-10,9)else c(-15,16),breaks=if(grepl(':',contrast))c(-8,-4,0,4,8)else c(-10,0,10),expand=expansion(mult=.02))+
 scale_y_continuous(limits=c(0,if(grepl(':',contrast))1.9 else 5),expand=expansion(mult=c(.01,0)))+
 labs(x=expression(log[2]*' fold change'),y=expression(-log[10]*q),title=contrast)+
 theme(legend.position='none')
 if(nrow(lab))p<-p+geom_segment(data=lab,aes(xend=lx,yend=ly-.05),colour='#a8aeaf',linewidth=.3)+
 geom_point(data=lab,shape=21,fill='white',colour='#343a3a',size=2,stroke=.55)+
 geom_text(data=lab,aes(x=lx,y=ly,label=mass),size=2.5,colour='#343a3a')
 p
}
p<-volcano('BHET / HL5',c(77,88))+volcano('BHET / PET',c(77,88))+volcano('PET / HL5',c(122,141))
savep(p,'06_volcano_conditions',9,3.35)
p<-volcano('BHET: late / early',c(77,88))+volcano('PET: late / early',c(77,88))+volcano('HL5: late / early',c(77,88))
savep(p,'07_volcano_time',9,3.35)
writeLines(c('# Design revision',
 'Presentation only; underlying PCA scores, feature contributions, tests and q-values unchanged.',
 'PCA phase plots: labelled day means, marginal SD in both directions, thin connecting lines. No individual samples.',
 'PCA time plots: same mean scores; shaded band = mean +/- sample SD, not confidence interval.',
 'Contributions: same top 14 features; green denotes previously selected BHET/MHET/TPA features. Retention times retained only to distinguish duplicate rounded masses; full information remains in original CSV.',
 'Volcanoes: selected direct mass annotations replace numbered boxes. Annotation leaders connect to the true coordinates. Only TPA/MHET candidates labelled in BHET contrasts, PET-associated masses in PET/HL5. All tested features and statistics remain present. Green/orange = q < 0.05 and absolute log2 fold change >= 1; grey = other.',
 'Recommended design: PCA scores over time for readability; phase-space panels when a conventional PCA view is required.'),file.path(out,'DESIGN_NOTES.md'))
titles<-c('01_PCA_trajectories'='PCA · PC1 / PC2','02_PCA_PC1_PC3'='PCA · PC1 / PC3',
 '03_PCA_scores_over_time'='PCA · zeitliche Entwicklung','04_PC3_contributions'='Featurebeiträge · PC3',
 '05_PC1_PC2_contributions'='Featurebeiträge · PC1 / PC2','06_volcano_conditions'='Volcano · Bedingungen','07_volcano_time'='Volcano · Zeitvergleich')
html<-c('<!doctype html><html lang="de"><meta charset="utf-8"><title>LC–MS · Designentwürfe</title>',
 '<style>body{font:15px Arial;color:#303636;max-width:1100px;margin:60px auto;padding:0 25px}h1{font-size:28px;font-weight:500}h2{font-size:18px;font-weight:500}section{margin:55px 0}img{width:100%;height:auto}a{color:#167c60}small{color:#777}</style>',
 '<h1>Exploratives Screening</h1><p>Überarbeitete Gestaltung · unveränderte Auswertung</p><p>Die PCA zeigt Mittelwerte ± SD. In der Zeitdarstellung entspricht die transparente Fläche der SD.</p>')
for(n in names(plots))html<-c(html,sprintf('<section><h2>%s</h2><small><a href="%s.pdf">PDF</a> · <a href="%s.svg">SVG</a></small><br><img src="%s.png"></section>',titles[n],n,n,n))
writeLines(c(html,'</html>'),file.path(out,'index.html'))
cat('Saved',length(plots),'redesigned figures.\n')
