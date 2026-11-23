# Manuscript appendix: original peak-area summaries, without calibration panels.
args<-commandArgs(FALSE)
root<-dirname(normalizePath(sub('^--file=','',grep('^--file=',args,value=TRUE))))
.libPaths(c(file.path(root,'../ms_figures/r_lib'),.libPaths()))
suppressPackageStartupMessages(library(ggplot2))
d<-read.csv(file.path(root,'output/hplc_annotated.csv'))
d<-d[grepl('EG',d$medium) & d$EG_peak,]
d<-do.call(rbind,lapply(split(d,interaction(d$strain,d$medium,d$time_h,drop=TRUE)),function(z){
 data.frame(strain=z$strain[1],medium=z$medium[1],time_h=z$time_h[1],
 EG_Area=mean(z$EG_Area),EG_Area_sd=sd(z$EG_Area))
}))
p<-ggplot(d,aes(time_h,EG_Area,colour=strain,group=strain))+
 geom_errorbar(aes(ymin=EG_Area-EG_Area_sd,ymax=EG_Area+EG_Area_sd),width=2,linewidth=.4,na.rm=TRUE)+
 geom_line(linewidth=.55)+geom_point(size=1.8)+facet_wrap(~medium,ncol=2)+
 geom_vline(xintercept=108,linetype=3,colour='grey55')+
 scale_colour_manual(labels=function(x)gsub('WT|Wild type','AX2',x),values=c('WT'='#7570B3','AFT +Dox'='#E7298A','AFT -Dox'='#A6761D'))+
 scale_x_continuous(breaks=c(24,48,72,96,120))+
 labs(x='Nominal sampling time (h)',y='EG peak area (a.u.)',colour=NULL)+
 theme_classic(base_size=13,base_family='Arial')+
 theme(axis.title=element_text(face='bold'),axis.text=element_text(colour='black'),
 panel.grid.major.y=element_line(colour='#EEEEEE',linewidth=.25),
 strip.background=element_blank(),strip.text=element_text(face='bold'),legend.position='bottom')
ggsave(file.path(root,'../../figures/eg/hplc_raw.pdf'),p,width=8.6,height=3.8,device=cairo_pdf)
ggsave(file.path(root,'output/hplc_raw.png'),p,width=8.6,height=3.8,dpi=180,type='cairo',bg='white')
