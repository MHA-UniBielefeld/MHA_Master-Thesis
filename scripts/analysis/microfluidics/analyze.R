#!/usr/bin/env Rscript
# Reproducible descriptive exploration. Run from repository root.
.libPaths(c('analysis/ms_figures/r_lib', .libPaths()))
library(ggplot2)
library(patchwork)
root <- 'analysis/microfluidics'
out <- file.path(root,'output'); dir.create(out,recursive=TRUE,showWarnings=FALSE)
orig <- file.path(root,'source/original'); sup <- file.path(root,'source/supplement')
read <- function(p) read.csv(p,check.names=FALSE,fileEncoding='UTF-8-BOM',na.strings=c('NA','NaN',''))
write <- function(x,n) write.csv(x,file.path(out,paste0(n,'.csv')),row.names=FALSE,na='')
pal <- c(PET='#D95F02',Silica='#66A61E',`PET only`='#777777',`PET + cells`='#D95F02')
theme_set(theme_classic(base_size=12,base_family='Arial')+theme(axis.title=element_text(face='bold'),axis.text=element_text(colour='black'),axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.35),legend.position='top',legend.title=element_blank(),plot.title=element_text(face='bold',size=13),strip.background=element_blank(),strip.text=element_text(face='bold')))
plots <- list()
save <- function(p,n,w=9,h=5.7) {
  ggsave(file.path(out,paste0(n,'.png')),p,width=w,height=h,dpi=170,bg='white',type='cairo')
  ggsave(file.path(out,paste0(n,'.pdf')),p,width=w,height=h,device=cairo_pdf,bg='white')
  plots[[n]] <<- p
}
summ <- function(d,cols,value) {
  k <- interaction(d[cols],drop=TRUE,lex.order=TRUE)
  do.call(rbind,lapply(split(d,k),function(a) {
    x<-a[[value]]; x<-x[is.finite(x)]
    cbind(a[1,cols,drop=FALSE],data.frame(n=length(x),mean=if(length(x))mean(x) else NA,sd=if(length(x)>1)sd(x) else NA,median=if(length(x))median(x) else NA,q25=if(length(x))unname(quantile(x,.25)) else NA,q75=if(length(x))unname(quantile(x,.75)) else NA))
  }))
}
lineplot <- function(d,value,label,title='',facet=NULL) {
  cols<-c('partikeltyp','hours',facet); s<-summ(d,cols,value)
  p<-ggplot(s,aes(hours,mean,colour=partikeltyp,fill=partikeltyp))+geom_ribbon(aes(ymin=mean-sd,ymax=mean+sd),alpha=.14,colour=NA)+geom_line(linewidth=.7)+scale_colour_manual(values=pal)+scale_fill_manual(values=pal)+labs(x='Time from first image (h)',y=label,title=title)
  if(!is.null(facet))p<-p+facet_wrap(as.formula(paste('~',facet)),scales='free_y')
  p
}
d<-read(file.path(sup,'01_Neue_Datengrundlage/TrackMate/results_trackmate.csv'))
f<-read(file.path(sup,'01_Neue_Datengrundlage/Fiji_QC/fiji_particle_counts_series_1_to_end.csv'))
m<-read(file.path(orig,'01_Rohdaten/20260519_Silica_PET/manuelle_zaehlungen_results.csv'))
d<-d[order(d$series,d$timepoint),]; d$hours<-(d$timepoint-1)*3
stopifnot(nrow(d)==3220,!anyDuplicated(d[c('series','timepoint')]),all(d$partikelzahl==d$partikelzahl_trackmate))
key<-function(x)paste(x$series,x$timepoint,sep='_')
fi<-match(key(d),key(f)); mi<-match(key(d),key(m))
stopifnot(!anyNA(fi),!anyNA(mi))
d$fiji<-f$count[fi]; d$white_fraction<-f$white_fraction_after_ws[fi]
audit<-data.frame(check=c('rows','chambers','missing_live','zero_live','negative_counts','old_particle_equals_Fiji','old_particle_equals_first_package','live_equals_first_package','actual_time_deviation_from_nominal_max_h','TrackMate_radius_um','TrackMate_threshold_PET','TrackMate_threshold_Silica'),value=c(nrow(d),length(unique(d$series)),sum(is.na(d$lebende_zellen)),sum(d$lebende_zellen==0,na.rm=TRUE),sum(d$partikelzahl<0|d$lebende_zellen<0,na.rm=TRUE),sum(d$partikelzahl_alt==d$fiji,na.rm=TRUE),sum(d$partikelzahl_alt==m$partikelzahl[mi],na.rm=TRUE),sum(d$lebende_zellen==m$lebende_zellen[mi],na.rm=TRUE),max(abs(d$trackmate_time_h-d$hours),na.rm=TRUE),paste(unique(d$trackmate_radius_um),collapse=';'),paste(unique(d$trackmate_threshold[d$partikeltyp=='PET']),collapse=';'),paste(unique(d$trackmate_threshold[d$partikeltyp=='Silica']),collapse=';')))
write(audit,'audit')
write(f[!is.na(f$qc_reason)&f$qc_reason!='',],'fiji_qc_flags')
roll3<-function(x)sapply(seq_along(x),function(i)median(x[max(1,i-1):min(length(x),i+1)],na.rm=TRUE))
safe<-function(a,b){b<-rep(b,length.out=length(a));ifelse(is.finite(b)&b>0,a/b,NA_real_)}
stopifnot(identical(safe(c(2,4),2),c(1,2)),all(is.na(safe(1:2,0))))
d<-do.call(rbind,lapply(split(d,d$series),function(a){
  a$live_change<-a$lebende_zellen-a$lebende_zellen[1]
  a$live_relative<-safe(a$lebende_zellen,a$lebende_zellen[1])
  a$intact_percent<-100*safe(a$lebende_zellen,a$lebende_zellen+a$tote_zellen)
  a$particles_start<-100*safe(a$partikelzahl,a$partikelzahl[1])
  a$fiji_start<-100*safe(a$fiji,a$fiji[1])
  a$smoothed<-roll3(a$partikelzahl)
  a$particles_peak<-100*safe(a$smoothed,max(a$smoothed))
  a$per_cell<-safe(a$partikelzahl,a$lebende_zellen)
  a$per_cell_relative<-100*safe(a$per_cell,a$per_cell[1])
  a$fiji_per_cell<-safe(a$fiji,a$lebende_zellen)
  a$fiji_per_cell_relative<-100*safe(a$fiji_per_cell,a$fiji_per_cell[1])
  a$white_start<-100*safe(a$white_fraction,a$white_fraction[1]);a
}))
write(d,'derived_timecourses')
for(v in c('lebende_zellen','live_change','live_relative','tote_zellen','intact_percent','particles_start','particles_peak','per_cell','per_cell_relative','white_start'))write(summ(d,c('partikeltyp','hours'),v),paste0('summary_',v))
save(lineplot(d,'lebende_zellen','Intact cells per chamber','A  Cell counts')+lineplot(d,'live_change','Change from first image (cells)','B  Change in cell counts')+plot_layout(ncol=2,guides='collect'),'01_cells',11,5)
# Same ordering for all heatmaps; ordered by endpoint change within material.
ep<-do.call(rbind,lapply(split(d,d$series),function(a){
  b<-a[nrow(a),];data.frame(series=b$series,partikeltyp=b$partikeltyp,start_cells=a$lebende_zellen[1],end_cells=b$lebende_zellen,delta_cells=b$live_change,peak_cells=max(a$lebende_zellen,na.rm=TRUE),peak_cells_h=a$hours[which.max(a$lebende_zellen)],retention_start=b$particles_start,retention_peak=b$particles_peak,peak_particles_h=a$hours[which.max(a$smoothed)],cell_hours=sum(diff(a$hours)*(head(a$lebende_zellen,-1)+tail(a$lebende_zellen,-1))/2),intact_end=b$intact_percent,ratio_end=b$per_cell)
}))
write(ep,'chamber_endpoints')
levels_order<-ep$series[order(ep$partikeltyp,ep$delta_cells)]
d$chamber<-factor(d$series,levels=levels_order)
heat<-function(v,label,diverging=FALSE){
 p<-ggplot(d,aes(hours,chamber,fill=.data[[v]]))+geom_tile()+facet_grid(partikeltyp~.,scales='free_y',space='free_y')+labs(x='Time from first image (h)',y='Chambers',fill=label)+theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),legend.position='right')
 if(diverging)p+scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',midpoint=0,na.value='grey60') else p+scale_fill_viridis_c(option='C',na.value='grey60')
}
save(heat('lebende_zellen','Intact cells')+labs(title='Cell counts across individual chambers'),'02_heatmap_cells',8,8)
save(heat('live_change','Change\n(cells)',TRUE)+labs(title='Change in cell counts from the first image'),'03_heatmap_cell_change',8,8)
save(lineplot(d,'particles_start','Detected particles (% of initial)','A  Initial-count normalization')+lineplot(d,'particles_peak','Detected particles (% of smoothed peak)','B  Peak normalization')+plot_layout(ncol=2,guides='collect'),'04_particles',11,5)
save(lineplot(d,'per_cell','Detected particles per intact cell','A  Particle-to-cell ratio')+lineplot(d,'per_cell_relative','Ratio (% of initial ratio)','B  Initial-ratio normalization')+plot_layout(ncol=2,guides='collect'),'05_particles_per_cell',11,5)
save(lineplot(d,'tote_zellen','Cells classified as dead','A  Morphological classification')+lineplot(d,'intact_percent','Morphologically intact fraction (%)','B  Fraction among counted cells')+plot_layout(ncol=2,guides='collect'),'06_morphology',11,5)
ratio_n<-summ(d,c('partikeltyp','hours'),'per_cell');write(ratio_n,'ratio_valid_denominators')
# All series primary, historical omission purely sensitivity.
ds<-rbind(transform(d,selection='All chambers'),transform(d[!d$series%in%c(72,89),],selection='Without chambers 72 and 89'))
save(lineplot(ds,'lebende_zellen','Intact cells per chamber',facet='selection'),'07_exclusion_sensitivity',10,5)
write(summ(ds,c('partikeltyp','hours','selection'),'lebende_zellen'),'exclusion_cell_summary')
# Fixed effects with chamber-cluster HC1 SE, same definition as sandwich::vcovCL.
fe<-function(a,source='partikelzahl',selection='All chambers'){
 a<-a[is.finite(a$lebende_zellen)&is.finite(a[[source]]),];a$y<-log1p(a[[source]])
 fit<-lm(y~lebende_zellen+factor(timepoint)+factor(series),data=a)
 X<-model.matrix(fit); e<-resid(fit); n<-nrow(X); k<-ncol(X); G<-length(unique(a$series))
 bread<-solve(crossprod(X)); scores<-rowsum(X*e,a$series)
 V<-bread%*%crossprod(scores)%*%bread*(n-1)/(n-k)*G/(G-1)
 b<-coef(fit)['lebende_zellen'];se<-sqrt(V['lebende_zellen','lebende_zellen'])
 a$resid_cells<-resid(lm(lebende_zellen~factor(timepoint)+factor(series),data=a));a$resid_particles<-resid(lm(y~factor(timepoint)+factor(series),data=a))
 list(table=data.frame(partikeltyp=a$partikeltyp[1],source=source,selection=selection,beta=unname(b),se=se,low=unname(b-1.96*se),high=unname(b+1.96*se),p=2*pnorm(abs(b/se),lower.tail=FALSE),n=n,chambers=G,percent=100*expm1(b)),residuals=a)
}
models<-list(); residuals<-list()
for(g in c('PET','Silica'))for(src in c('partikelzahl','fiji'))for(sel in c('All chambers','Without chambers 72 and 89')){
 a<-d[d$partikeltyp==g,];if(sel!='All chambers')a<-a[!a$series%in%c(72,89),]
 z<-fe(a,src,sel);models[[length(models)+1]]<-z$table
 if(src=='partikelzahl'&&sel=='All chambers')residuals[[g]]<-z$residuals
}
coef<-do.call(rbind,models);write(coef,'fixed_effect_models')
historic<-read(file.path(sup,'02_Zellzahlmodell_Gesamte_Zeitreihe/Vorliegende_Ergebnisse/within_time_cell_effect_coefficients.csv'))
rep<-coef[coef$source=='partikelzahl'&coef$selection!='All chambers',];h<-match(rep$partikeltyp,historic$partikeltyp)
stopifnot(max(abs(rep$beta-historic$beta_cells[h]))<1e-9,max(abs(rep$se-historic$cluster_se[h]))<1e-9)
write(data.frame(partikeltyp=rep$partikeltyp,beta_difference=rep$beta-historic$beta_cells[h],se_difference=rep$se-historic$cluster_se[h]),'historical_model_reproduction')
cf<-coef[coef$source=='partikelzahl',]
save(ggplot(cf,aes(beta,selection,colour=partikeltyp))+geom_vline(xintercept=0,colour='grey70',linetype=2)+geom_errorbar(aes(xmin=low,xmax=high),orientation='y',width=.15)+geom_point(size=2.5)+facet_wrap(~partikeltyp)+scale_colour_manual(values=pal)+labs(x='Cell-count coefficient on log(1 + particles), 95% CI',y=NULL),'08_cell_particle_model',10,4.5)
rr<-do.call(rbind,residuals)
save(ggplot(rr,aes(resid_cells,resid_particles,colour=partikeltyp))+geom_point(alpha=.18,size=.7)+geom_smooth(method='lm',se=FALSE,linewidth=.7)+facet_wrap(~partikeltyp,scales='free')+scale_colour_manual(values=pal)+labs(x='Cell-count residual (time and chamber adjusted)',y='log(1 + particles) residual'),'09_model_residuals',10,5)
# Model-based sensitivity; never interpreted as corrected true particle count.
adj<-do.call(rbind,lapply(split(d,d$partikeltyp),function(a){
 b<-coef$beta[coef$partikeltyp==a$partikeltyp[1]&coef$source=='partikelzahl'&coef$selection=='All chambers']
 a$adjusted<-expm1(log1p(a$partikelzahl)-b*a$live_change)
 do.call(rbind,lapply(split(a,a$series),function(x){x$adjusted_pct<-100*safe(x$adjusted,x$adjusted[1]);x}))
}))
asens<-rbind(transform(adj,curve='Observed',val=particles_start),transform(adj,curve='Model sensitivity',val=adjusted_pct))
ss<-summ(asens,c('partikeltyp','hours','curve'),'val');write(ss,'model_sensitivity_summary')
save(ggplot(ss,aes(hours,mean,colour=partikeltyp,linetype=curve))+geom_line(linewidth=.8)+facet_wrap(~partikeltyp,scales='free_y')+scale_colour_manual(values=pal)+labs(x='Time from first image (h)',y='Particles (% of initial)',linetype=NULL),'10_model_sensitivity',10,5)
# Separate automatic particle detection methods, not a manual ground truth.
md<-rbind(transform(d,method='TrackMate',value=particles_start),transform(d,method='Fiji',value=fiji_start),transform(d,method='Fluorescent mask area',value=white_start))
ms<-summ(md,c('partikeltyp','hours','method'),'value');write(ms,'particle_method_summary')
save(ggplot(ms,aes(hours,mean,colour=partikeltyp,linetype=method))+geom_line(linewidth=.75)+facet_wrap(~partikeltyp,scales='free_y')+scale_colour_manual(values=pal)+labs(x='Time from first image (h)',y='Measurement (% of initial)',linetype=NULL),'11_particle_methods',10,5)
save(ggplot(ep,aes(delta_cells,retention_peak,colour=partikeltyp))+geom_point(alpha=.65,size=1.7)+facet_wrap(~partikeltyp)+scale_colour_manual(values=pal)+labs(x='Change in intact cells (first to last image)',y='End particles (% of smoothed peak)'),'12_chamber_associations',10,5)
cors<-do.call(rbind,lapply(split(ep,ep$partikeltyp),function(a)do.call(rbind,lapply(c('delta_cells','cell_hours','start_cells','peak_cells'),function(v){ok<-complete.cases(a[c(v,'retention_peak')]);data.frame(partikeltyp=a$partikeltyp[1],x=v,n=sum(ok),rho=cor(a[[v]][ok],a$retention_peak[ok],method='spearman'))}))))
write(cors,'chamber_correlations')
save(ggplot(ep,aes(peak_particles_h,fill=partikeltyp))+geom_histogram(binwidth=3,boundary=-1.5,colour='white')+facet_wrap(~partikeltyp)+scale_fill_manual(values=pal)+labs(x='Time of smoothed particle maximum (h)',y='Chambers'),'13_peak_timing',10,4.5)
# Cell counting benchmarks on matched images, no external dataset.
early<-read(file.path(orig,'06_Methodenentwicklung_1000Bilder/ergebnisse_test.csv'))
final<-read(file.path(orig,'04_CNN_Zellzaehlung_Final/Ergebnisse_und_Parameter/vorhersagen_alle_3219.csv'))
stopifnot('id'%in%names(early),'id'%in%names(final))
idx<-match(early$id,final$id);stopifnot(length(idx)==156,!anyNA(idx),all(final$split[idx]=='test'),all(early$lebende_zellen==final$lebende_zellen[idx]))
bench<-early
for(v in c('Finetuning_16Tiles_Std','frozen_Mittelwert','frozen_Mittelwert_Std'))bench[[v]]<-final[[v]][idx]
methods<-c(klassik_vorhersage='Classical',cellpose_vorhersage='Cellpose',korrektur_vorhersage='Cellpose + RF',frozen_Mittelwert='Frozen CNN',frozen_Mittelwert_Std='Frozen CNN + SD',Finetuning_16Tiles_Std='Fine-tuned CNN')
bl<-do.call(rbind,lapply(names(methods),function(v)data.frame(id=bench$id,series=bench$series,partikeltyp=bench$partikeltyp,truth=bench$lebende_zellen,prediction=bench[[v]],method=methods[[v]])))
bl$error<-bl$prediction-bl$truth;bl$absolute_error<-abs(bl$error);write(bl,'matched_cell_predictions')
metric<-function(a)data.frame(n=nrow(a),chambers=length(unique(a$series)),MAE=mean(abs(a$error)),RMSE=sqrt(mean(a$error^2)),bias=mean(a$error),median_absolute_error=median(abs(a$error)))
bm<-do.call(rbind,lapply(split(bl,interaction(bl$method,bl$partikeltyp)),function(a)cbind(a[1,c('method','partikeltyp')],metric(a))))
ba<-do.call(rbind,lapply(split(bl,bl$method),function(a)cbind(data.frame(method=a$method[1],partikeltyp='All'),metric(a))))
write(rbind(bm,ba),'cell_benchmark_metrics')
bm$method<-factor(bm$method,levels=unname(methods))
save(ggplot(bm,aes(MAE,method,colour=partikeltyp))+geom_point(size=3)+geom_text(aes(label=sprintf('%.2f',MAE)),nudge_y=.25,size=3,show.legend=FALSE)+facet_wrap(~partikeltyp)+scale_colour_manual(values=pal)+scale_x_log10()+labs(x='Mean absolute error (cells/image; log scale)',y=NULL),'14_cell_method_comparison',10,5.3)
save(ggplot(bl,aes(truth,prediction,colour=partikeltyp))+geom_abline(slope=1,intercept=0,colour='grey50')+geom_point(alpha=.5,size=1)+facet_wrap(~method,ncol=3)+scale_colour_manual(values=pal)+labs(x='Manual intact-cell count',y='Predicted cell count'),'15_cell_method_agreement',11,7)
# Matched-chamber bootstrap MAE differences: shared-image comparison, no new validation.
set.seed(20261111);ids<-unique(bl$series);boots<-replicate(1500,{
 s<-sample(ids,length(ids),replace=TRUE); a<-do.call(rbind,lapply(s,function(i)bl[bl$series==i,]));tapply(a$absolute_error,a$method,mean)
})
diffs<-boots-sweep(boots,2,boots['Fine-tuned CNN',],FUN=function(x,y)y)
bd<-data.frame(method=rownames(boots),MAE_low=apply(boots,1,quantile,.025),MAE_high=apply(boots,1,quantile,.975),difference_vs_finetuned_low=apply(diffs,1,quantile,.025),difference_vs_finetuned_high=apply(diffs,1,quantile,.975));write(bd,'cell_benchmark_bootstrap')
# 6 h experiment: primary selection confirmed by experimenter, 2026-11-14.
# Chambers 42/54/58/60: original cells left the chambers.
# Frame exclusions and 48 h cutoff: focal-plane problems.
# Preserve documented baseline substitutions; raw input remains unchanged.
p<-read(file.path(orig,'01_Rohdaten/48h_PET/counts.long.csv'));p<-p[order(p$series,p$t_hours),]
p$partikeltyp<-ifelse(gsub(' ','',p$group)=='WT+PET','PET + cells','PET only');p$hours<-p$t_hours
norm48<-function(a)do.call(rbind,lapply(split(a,a$series),function(x){x$relative<-100*safe(x$count,x$count[1]);x}))
raw<-norm48(p)
hist<-p[p$hours<=48,]
for(i in c(42,44)){ii<-which(hist$series==i);hist$count[ii[1]]<-hist$count[ii[2]]}
hist<-hist[!(hist$series==54&hist$hours==6|hist$series==47&hist$hours==48|hist$series==46&hist$hours>=30|hist$series==44&hist$hours==42),]
hist<-norm48(hist);hist<-hist[!hist$series%in%c(42,54,58,60),]
ps<-rbind(transform(raw[raw$hours<=48,],selection='All available counts'),transform(hist,selection='Selected chambers and frames'))
write(hist,'pet48_primary_timecourses')
write(summ(ps,c('partikeltyp','hours','selection'),'relative'),'pet48_summary')
save(lineplot(ps,'relative','Detected particles (% of initial)',facet='selection'),'16_pet48_sensitivity',10,5)
save(lineplot(raw,'relative','Detected particles (% of initial)','Full recorded duration; focus quality not re-evaluated'),'17_pet90_exploratory',9,5)
write(summ(raw,c('partikeltyp','hours'),'relative'),'pet90_summary')
save(heat('particles_peak','Particles\n(% of peak)')+labs(title='Within-chamber particle trajectories'),'18_heatmap_particles',8,8)
save(heat('lebende_zellen','Intact cells')+scale_fill_viridis_c(option='C',transform='sqrt',breaks=c(0,5,10,20,40,80,128),na.value='grey60')+labs(title='Cell counts across individual chambers',subtitle='Square-root colour scale; all chambers retained'),'19_heatmap_cells_sqrt',8,8)
save(heat('live_change','Change\n(cells)',TRUE)+scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',midpoint=0,transform='asinh',breaks=c(-10,-5,0,5,10,30,100),na.value='grey60')+labs(title='Change in cell counts from the first image',subtitle='Asinh colour scale; all chambers retained'),'20_heatmap_change_asinh',8,8)
rat<-rbind(transform(d,method='TrackMate',value=per_cell_relative),transform(d,method='Fiji',value=fiji_per_cell_relative))
rs<-summ(rat,c('partikeltyp','hours','method'),'value');write(rs,'ratio_method_summary')
save(ggplot(rs,aes(hours,mean,colour=partikeltyp,fill=partikeltyp))+geom_ribbon(aes(ymin=mean-sd,ymax=mean+sd),alpha=.15,colour=NA)+geom_line()+facet_wrap(~method)+scale_colour_manual(values=pal)+scale_fill_manual(values=pal)+labs(x='Time from first image (h)',y='Particle-to-cell ratio (% of initial ratio)'),'21_ratio_methods',10,5)
save(ggplot(ms,aes(hours,mean,colour=partikeltyp,fill=partikeltyp))+geom_ribbon(aes(ymin=mean-sd,ymax=mean+sd),alpha=.15,colour=NA)+geom_line()+facet_grid(method~partikeltyp,scales='free_y')+scale_colour_manual(values=pal)+scale_fill_manual(values=pal)+labs(x='Time from first image (h)',y='Measurement (% of initial)'),'22_particle_methods_sd',10,8)
stopifnot(all(abs(d$particles_start[d$timepoint==1]-100)<1e-10),all(d$particles_peak<=100+1e-10),sum(is.na(d$per_cell))==sum(is.na(d$lebende_zellen)|d$lebende_zellen==0))
write(summ(ep,c('partikeltyp'),'retention_peak'),'endpoint_retention_summary')
write(summ(ep,c('partikeltyp'),'peak_particles_h'),'peak_timing_summary')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
cat('Completed',length(plots),'figures. Historical coefficients and SE reproduced within 1e-9.\n')
print(audit);print(ba);print(coef);print(cors)
