args<-commandArgs(FALSE)
root<-dirname(normalizePath(sub('^--file=','',grep('^--file=',args,value=TRUE))))
.libPaths(c(file.path(root,'../ms_figures/r_lib'),.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
out<-file.path(root,'output')
std<-data.frame(injection=c(1:4,11:14),concentration=rep(c(1,.5,.25,.125),2),area=c(15279,7600,3767,1809,16150,8048,4008,1922),run=rep(c('Before samples','After samples'),each=4))
d<-data.frame(injection=5:10,sample=c('AFT induced +NAD','AFT induced -NAD','AFT non-induced +NAD','AFT non-induced -NAD','WT','Water control'),area=c(4751,5338,5421,5391,5485,5506))
f0<-lm(area~concentration,std[1:4,]);f1<-lm(area~concentration,std[5:8,]);fm<-lm(area~concentration,std)
fits<-list(before=f0,after=f1,pooled=fm)
ft<-do.call(rbind,lapply(names(fits),function(n){f<-fits[[n]];data.frame(model=n,intercept=coef(f)[1],slope=coef(f)[2],R2=summary(f)$r.squared,residual_sd=summary(f)$sigma,n=length(residuals(f)))}))
d$c_before<-(d$area-coef(f0)[1])/coef(f0)[2]
d$c_after<-(d$area-coef(f1)[1])/coef(f1)[2]
d$c_pooled<-(d$area-coef(fm)[1])/coef(fm)[2]
# Conditional drift scenario: equally spaced injections, calibration anchored to
# mean injection positions of each standard block (2.5 and 12.5).
d$weight<-(d$injection-2.5)/10
d$c_drift<-(d$area-((1-d$weight)*coef(f0)[1]+d$weight*coef(f1)[1]))/((1-d$weight)*coef(f0)[2]+d$weight*coef(f1)[2])
for(n in c('before','after','pooled','drift'))d[[paste0('assay_',n)]]<-3*d[[paste0('c_',n)]]
d$nominal_initial_assay_pct<-1
d$nominal_initial_vial_pct<-1/3
d$apparent_change_from_nominal_percent<-100*(d$assay_pooled-1)
d$raw_relative_water<-100*d$area/d$area[6]
d$pooled_relative_water<-100*d$c_pooled/d$c_pooled[6]
d$drift_relative_water<-100*d$c_drift/d$c_drift[6]
sr<-merge(std[1:4,],std[5:8,],by='concentration',suffixes=c('_before','_after'))
sr$response_change_percent<-100*(sr$area_after/sr$area_before-1)
std$fitted<-c(fitted(f0),fitted(f1));std$residual<-std$area-std$fitted;std$backcalculated<-c((std$area[1:4]-coef(f0)[1])/coef(f0)[2],(std$area[5:8]-coef(f1)[1])/coef(f1)[2]);std$recovery_percent<-100*std$backcalculated/std$concentration
pairs<-list(c(1,2),c(3,4),c(1,3),c(2,4),c(1,5),c(1,6),c(5,6))
ct<-do.call(rbind,lapply(c('area','c_before','c_after','c_pooled','c_drift'),function(v)do.call(rbind,lapply(pairs,function(z)data.frame(metric=v,numerator=d$sample[z[1]],reference=d$sample[z[2]],difference=d[[v]][z[1]]-d[[v]][z[2]],percent_difference=100*(d[[v]][z[1]]/d[[v]][z[2]]-1))))))
interaction<-data.frame(metric=c('area','c_before','c_after','c_pooled','c_drift'))
interaction$NAD_by_induction_contrast<-vapply(interaction$metric,function(v)(d[[v]][1]-d[[v]][2])-(d[[v]][3]-d[[v]][4]),numeric(1))
for(n in c('std','d','ft','sr','ct','interaction'))write.csv(get(n),file.path(out,paste0(n,'.csv')),row.names=FALSE)
theme_set(theme_classic(base_size=12,base_family='Arial')+theme(axis.title=element_text(face='bold'),axis.text=element_text(colour='black'),plot.title=element_text(face='bold'),legend.position='bottom',legend.title=element_blank()))
std$run<-factor(std$run,levels=c('Before samples','After samples'))
pal<-c('Before samples'='#386CB0','After samples'='#E6AB02')
pcal<-ggplot(std,aes(concentration,area,colour=run,shape=run))+geom_smooth(method='lm',formula=y~x,se=FALSE,linewidth=.7)+geom_point(size=2.6)+scale_colour_manual(values=pal)+scale_shape_manual(values=c(16,17))+labs(x='EG standard (%, v/v)',y='EG peak area (a.u.)',title='A   Standards before and after samples')+scale_y_continuous(limits=c(0,17500),breaks=seq(0,15000,5000))
pdr<-ggplot(sr,aes(factor(concentration),response_change_percent))+geom_col(width=.55,fill='#386CB0')+geom_text(aes(label=sprintf('%.2f%%',response_change_percent)),vjust=-.6,size=3.5)+scale_y_continuous(limits=c(0,8),breaks=seq(0,8,2))+labs(x='EG standard (%, v/v)',y='Peak-area increase (%)',title='B   Standard response change')
pres<-ggplot(std,aes(concentration,residual,colour=run,shape=run))+geom_hline(yintercept=0,colour='grey60',linetype=2)+geom_point(size=2.6)+scale_colour_manual(values=pal)+scale_shape_manual(values=c(16,17))+labs(x='EG standard (%, v/v)',y='Regression residual (a.u.)',title='C   Residuals of separate linear fits')+theme(legend.position='none')
savep<-function(p,n,w,h){ggsave(file.path(out,paste0(n,'.pdf')),p,width=w,height=h,device=cairo_pdf);ggsave(file.path(out,paste0(n,'.png')),p,width=w,height=h,dpi=160,bg='white',type='cairo')}
savep((pcal/(pdr+pres))+plot_layout(heights=c(1.1,1),guides='collect'),'01_calibration',10,8)
labs<-c('AFT induced\n+NAD','AFT induced\n-NAD','AFT non-induced\n+NAD','AFT non-induced\n-NAD','WT','Water\ncontrol')
d$label<-factor(d$sample,levels=d$sample,labels=labs)
d$colour<-c(rep('Induced AFT',2),rep('Non-induced AFT',2),'WT','Water control')
spal<-c('Induced AFT'='#E7298A','Non-induced AFT'='#A6761D','WT'='#7570B3','Water control'='#666666')
ps<-ggplot(d,aes(label,area,colour=colour))+geom_point(size=3.3)+geom_text(aes(label=area),vjust=-1,size=3.5)+scale_colour_manual(values=spal)+scale_y_continuous(limits=c(0,6500),breaks=seq(0,6000,1500))+labs(x=NULL,y='EG peak area (a.u.)',title='A   Individual endpoint measurements')+theme(legend.position='none',axis.text.x=element_text(size=10))
pn<-ggplot(d,aes(label,pooled_relative_water,colour=colour))+geom_hline(yintercept=100,linetype=2,colour='grey60')+geom_point(size=3.3)+geom_text(aes(label=sprintf('%.1f%%',pooled_relative_water)),vjust=-1,size=3.5)+scale_colour_manual(values=spal)+scale_y_continuous(limits=c(0,115),breaks=seq(0,100,25))+labs(x=NULL,y='EG estimate relative to water control (%)',title='B   Common-calibration comparison')+theme(legend.position='none',axis.text.x=element_text(size=10))
savep(ps/pn,'02_samples',9,7)
di<-d[1:4,];di$induction<-rep(c('Induced AFT','Non-induced AFT'),each=2);di$NAD<-factor(rep(c('+NAD','-NAD'),2),levels=c('-NAD','+NAD'))
pi<-ggplot(di,aes(NAD,c_pooled,colour=induction,group=induction))+geom_hline(yintercept=1/3,linetype=2,colour='grey60')+geom_line(linewidth=.7)+geom_point(size=3)+scale_colour_manual(values=spal)+scale_y_continuous(limits=c(0,.40),breaks=seq(0,.4,.1))+labs(x='Added NAD+',y='EG in HPLC vial (%, v/v)',title='A   Induction and NAD comparison',subtitle='Dashed line: nominal initial EG after threefold dilution')
sens<-do.call(rbind,lapply(c('before','after','pooled','drift'),function(n)data.frame(sample=d$sample,label=d$label,method=n,concentration=d[[paste0('c_',n)]])))
sens$method<-factor(sens$method,levels=c('before','after','pooled','drift'),labels=c('Standards before','Standards after','Pooled standards','Linear drift scenario'))
pp<-ggplot(sens,aes(label,concentration,colour=method,shape=method))+geom_point(position=position_dodge(width=.5),size=2.3)+scale_colour_brewer(palette='Dark2')+labs(x=NULL,y='EG in HPLC vial (%, v/v)',title='B   Calibration sensitivity (not replicate uncertainty)')+scale_y_continuous(limits=c(0,.4),breaks=seq(0,.4,.1))+theme(axis.text.x=element_text(size=9),legend.text=element_text(size=10))
savep(pi/pp,'03_contrasts',9,8)
cairo_pdf(file.path(out,'EG_invitro_figures.pdf'),width=10,height=8);print((pcal/(pdr+pres))+plot_layout(guides='collect')+plot_annotation(caption='Four standards per block; no replicate injections. Residual scatter is not assay repeatability.'));print(ps/pn+plot_annotation(caption='One supplied value per condition. All assays initially 1% EG; WT/water control without added NAD+. One part sample + two parts water.'));print(pi/pp+plot_annotation(caption='NAD+ added at 1 mM; 4 h incubation at 37 C. Calibration scenarios are not confidence intervals.'));dev.off()
print(ft);print(d[,c('sample','area','c_before','c_after','c_pooled','c_drift')]);print(ct[ct$metric %in% c('area','c_drift'),]);print(interaction)
