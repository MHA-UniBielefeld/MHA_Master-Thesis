args <- commandArgs(FALSE)
root <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', args, value=TRUE))))
.libPaths(c(file.path(root,'..','ms_figures','r_lib'),.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
out <- file.path(root,'output')
conditions <- c('WT +Glc','WT -Glc','WT 1% EG','WT 0.5% EG','AFT +Glc +Dox','AFT -Glc +Dox','AFT 1% EG +Dox','AFT 1% EG -Dox','AFT 0.5% EG +Dox')
annotate <- function(d) {
 d$condition <- conditions[ceiling(d$group/2)]; d$replicate <- 1+(d$group-1)%%2
 d$strain <- ifelse(d$group<=8,'WT',ifelse(d$group %in% 15:16,'AFT -Dox','AFT +Dox'))
 d$medium <- ifelse(d$group %in% c(1,2,9,10),'+Glucose',ifelse(d$group %in% c(3,4,11,12),'-Glucose',ifelse(d$group %in% c(7,8,17,18),'0.5% EG','1% EG')))
 d
}
x1<-read.csv(file.path(root,'input','EC1.0_1.txt'),header=FALSE,col.names=c('HPLC_ID','Glc_Area','EG_Area'))
x2<-read.csv(file.path(root,'input','EC1.0_2.txt'),header=FALSE,col.names=names(x1))
x1$source<-'EC1.0_1.txt';x2$source<-'EC1.0_2.txt';x1$source_row<-1:nrow(x1);x2$source_row<-1:nrow(x2)
h<-rbind(transform(x2[4:75,],time_h=rep(c(24,48,72,96),each=18),group=rep(1:18,4)),transform(x1[7:24,],time_h=120,group=c(1:9,17,18,15,13,16,14,11,10,12)))
h$group[h$time_h==24 & h$HPLC_ID==17]<-3;h$group[h$time_h==24 & h$HPLC_ID==19]<-1
h<-annotate(h)
h$replicate_scope<-ifelse(h$time_h==120,'Endpoint pair index; longitudinal flask identity not established','Longitudinal culture identifier')
h$EG_Area_original<-h$EG_Area
h$correction_note<-''
i<-which(h$source=='EC1.0_2.txt' & h$source_row==74 & h$HPLC_ID==87)
stopifnot(length(i)==1,h$EG_Area[i]==19312,h$group[i]==17,h$time_h[i]==96)
h$EG_Area[i]<-13912
h$correction_note[i]<-'User-confirmed peak area 13912; original imported value retained in source data'
fit1<-lm(c(2,1,.5,.25,.125)~x1$EG_Area[2:6]);fit2<-lm(c(.125,2)~x2$EG_Area[2:3])
h$EG_pct_provisional<-ifelse(h$source=='EC1.0_1.txt',coef(fit1)[1]+coef(fit1)[2]*h$EG_Area,coef(fit2)[1]+coef(fit2)[2]*h$EG_Area)
h$EG_peak<-h$EG_Area>0;h$EG_pct_provisional[!h$EG_peak]<-NA
h$Glc_gL_provisional<-h$Glc_Area/ifelse(h$source=='EC1.0_1.txt',82907,103504)*20
h$Glc_gL_provisional[h$Glc_Area==0]<-NA
h$mapping_status<-'User-confirmed sequence, 2026-11-07; nominal times from handover'
stopifnot(nrow(h)==90,!anyDuplicated(h[c('time_h','group')]))
write.csv(h,file.path(out,'hplc_annotated.csv'),row.names=FALSE)
write.csv(rbind(x1[-(7:24),],x2[-(4:75),]),file.path(out,'hplc_standards_and_other_rows.csv'),row.names=FALSE)
bytes<-readBin(file.path(root,'input','EC1.0.csv'),'raw',n=1e6);bytes[as.integer(bytes)>127]<-as.raw(32)
casy<-read.csv(text=rawToChar(bytes),check.names=FALSE)
casy$source_row<-1:nrow(casy)+1;casy$group<-suppressWarnings(as.integer(casy$Group))
casy$date<-as.Date(sub('.*(2025-[0-9]{2}-[0-9]{2}).*','\\1',casy$Name))
casy$assignment_note<-''
i<-which(casy$Name=='AMOEBA-10UL 2025-05-18 10-54');stopifnot(length(i)==1)
casy$group[i]<-8;casy$assignment_note[i]<-'User-authorised time-order assignment: between group 7 at 10:51 and group 9 at 10:58'
casy$included<-!is.na(casy$group)&casy$group %in% 1:18
write.csv(casy,file.path(out,'casy_all_rows.csv'),row.names=FALSE)
c<-annotate(casy[casy$included,]);c$day<-as.integer(c$date-min(c$date));c$count<-c[['Counts / ml (Viable cells)']]/1e6;c$viability<-as.numeric(sub(' .*','',c[['% Counts (Viable cells)']]))
write.csv(c,file.path(out,'casy_annotated.csv'),row.names=FALSE)
# Repeated measurements of one labelled flask are averaged first, never counted as extra cultures.
c<-aggregate(c[c('count','viability')],c[c('group','condition','replicate','strain','medium','day','date')],mean)
stopifnot(!anyDuplicated(c[c('date','group')]))
summarise<-function(d,keys,vars) do.call(rbind,lapply(split(d,interaction(d[keys],drop=TRUE)),function(x){r<-x[1,keys,drop=FALSE];for(v in vars){z<-x[[v]];r[[v]]<-if(all(is.na(z))) NA_real_ else mean(z,na.rm=TRUE);r[[paste0(v,'_sd')]]<-sd(z,na.rm=TRUE);r[[paste0(v,'_n')]]<-sum(!is.na(z))};r}))
hs<-summarise(h,c('condition','strain','medium','time_h'),c('EG_Area','Glc_Area','EG_pct_provisional','Glc_gL_provisional'))
cs<-summarise(c,c('condition','strain','medium','day'),c('count','viability'))
write.csv(hs,file.path(out,'hplc_summary.csv'),row.names=FALSE);write.csv(cs,file.path(out,'casy_summary.csv'),row.names=FALSE)
pal<-c('WT'='#7570B3','AFT +Dox'='#E7298A','AFT -Dox'='#A6761D')
theme_set(theme_classic(base_size=13,base_family='Arial')+theme(axis.title=element_text(face='bold'),axis.text=element_text(colour='black'),panel.grid.major.y=element_line(colour='#EEEEEE',linewidth=.25),axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.35),strip.background=element_blank(),strip.text=element_text(face='bold'),legend.position='bottom',legend.title=element_blank(),panel.spacing=grid::unit(1.1,'lines')))
plot_summary<-function(d,x,y,label,facet,ncol=2){
 ggplot(d,aes(x=.data[[x]],y=.data[[y]],colour=strain,group=strain))+geom_errorbar(aes(ymin=.data[[y]]-.data[[paste0(y,'_sd')]],ymax=.data[[y]]+.data[[paste0(y,'_sd')]]),width=if(x=='time_h')2 else .08,linewidth=.4,na.rm=TRUE)+geom_line(linewidth=.55,na.rm=TRUE)+geom_point(size=1.8,na.rm=TRUE)+facet_wrap(as.formula(paste('~',facet)),ncol=ncol)+scale_colour_manual(labels=function(x)gsub('WT|Wild type','AX2',x),values=pal)+scale_x_continuous(breaks=if(x=='time_h')c(24,48,72,96,120) else 0:4)+labs(x=if(x=='time_h')'Nominal sampling time (h)' else 'Time from first cell measurement (d)',y=label)
}
saveplot<-function(p,name,w,h){ggsave(file.path(out,paste0(name,'.png')),p,width=w,height=h,dpi=220,bg='white',type='cairo');ggsave(file.path(out,paste0(name,'.pdf')),p,width=w,height=h,device=cairo_pdf)}
eg<-hs[grepl('EG',hs$medium),]
p1<-plot_summary(eg,'time_h','EG_Area','EG peak area (a.u.)','medium')+geom_vline(xintercept=108,linetype=3,colour='grey55')
p2<-plot_summary(eg,'time_h','EG_pct_provisional','EG (%, v/v; provisional calibration)','medium')+geom_vline(xintercept=108,linetype=3,colour='grey55')
saveplot(p1/p2+plot_layout(guides='collect')+plot_annotation(tag_levels='A'),'01_hplc_eg',8.6,6.5)
saveplot(plot_summary(hs,'time_h','Glc_Area','Glucose peak area (a.u.)','medium'),'02_hplc_glucose',8.6,6)
source(file.path(root,'plot_growth.R'))
# Within-flask change, with no pooling of time points as independent replicates.
egraw<-h[grepl('EG',h$medium),];initial<-egraw[egraw$time_h==24,c('group','EG_Area','EG_pct_provisional')];names(initial)[2:3]<-c('initial_area','initial_pct')
egraw<-merge(egraw,initial,by='group');egraw$relative_area<-100*egraw$EG_Area/egraw$initial_area;egraw$relative_area[!egraw$EG_peak]<-NA
rs<-summarise(egraw,c('condition','strain','medium','time_h'),c('relative_area'))
saveplot(plot_summary(rs[rs$time_h<=96,],'time_h','relative_area','EG area relative to 24 h (%)','medium'),'04_eg_within_run',8.6,3.8)
effects<-do.call(rbind,lapply(split(egraw,egraw$group),function(z){a<-z[z$time_h==24,];b<-z[z$time_h==96,];e<-z[z$time_h==120,];data.frame(group=z$group[1],condition=z$condition[1],replicate=z$replicate[1],pct_change_24_96=if(b$EG_peak)100*(b$EG_Area/a$EG_Area-1) else NA,pct_change_24_120_provisional=NA_real_)}))
write.csv(effects,file.path(out,'flask_changes.csv'),row.names=FALSE)
# Conditional exact randomisation: enumerate the six allocations of four flasks.
# Descriptive sensitivity only: technical duplicates from one preculture, no population inference.
tests<-list();pairs<-list(c('AFT 1% EG +Dox','AFT 1% EG -Dox'),c('AFT 1% EG +Dox','WT 1% EG'),c('AFT 0.5% EG +Dox','WT 0.5% EG'))
for(metric in c('pct_change_24_96','pct_change_24_120_provisional'))for(pair in pairs){a<-effects[effects$condition==pair[1],metric];b<-effects[effects$condition==pair[2],metric];obs<-mean(a)-mean(b);p<-NA_real_;if(all(is.finite(c(a,b)))){v<-c(a,b);null<-apply(combn(4,2),2,function(i)mean(v[i])-mean(v[-i]));p<-mean(abs(null)>=abs(obs)-1e-10)};tests[[length(tests)+1]]<-data.frame(metric=metric,comparison=paste(pair,collapse=' vs '),difference_percentage_points=obs,exact_two_sided_p=p)}
write.csv(do.call(rbind,tests),file.path(out,'exploratory_contrasts.csv'),row.names=FALSE)
capture.output(list(calibration1=summary(fit1),calibration2=coef(fit2),CASY_rows=nrow(casy),CASY_used=nrow(c),CASY_dates=table(c$date),CASY_n=table(cs$count_n),effects=effects,tests=do.call(rbind,tests)),file=file.path(out,'analysis_checks.txt'))
print(effects);print(do.call(rbind,tests));print(table(c$date));print(casy[!casy$included,c('source_row','Group','Name')])
