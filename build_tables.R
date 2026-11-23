# Export final figure data. Run from the thesis repository root with Rscript.
# Base R only; source measurements and manuscript files are never overwritten.
options(stringsAsFactors=FALSE)
dest <- 'publication/data'
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
read <- function(p) read.csv(p,check.names=FALSE,na.strings=c('NA','NaN',''),fileEncoding='UTF-8-BOM')
catalog <- list()
write <- function(d,folder,name,description,unit='See column names',figure='') {
  stopifnot(nrow(d)>0,!anyDuplicated(names(d)),all(grepl('^[a-z][a-z0-9_]*$',names(d))))
  p<-file.path(dest,folder,paste0(name,'.csv'));dir.create(dirname(p),recursive=TRUE,showWarnings=FALSE)
  write.csv(d,p,row.names=FALSE,na='',fileEncoding='UTF-8')
  catalog[[length(catalog)+1]]<<-data.frame(file=paste0(folder,'/',name,'.csv'),rows=nrow(d),observation=description,units=unit,figure=figure)
}
rename <- function(d) {
 names(d)<-tolower(gsub('[^A-Za-z0-9_]+','_',names(d)))
 map<-c(partikeltyp='particle_type',series='chamber_id',timepoint='frame_index',hours='time_h',lebende_zellen='intact_cells',tote_zellen='dead_cells',truth='manual_count',prediction='predicted_count')
 for(k in intersect(names(map),names(d)))names(d)[names(d)==k]<-map[[k]]
 d
}
summary_check <- function(d,s) {
 for(i in seq_len(nrow(s))) {
  z<-d$value[d$id==s$id[i]&d$group==s$group[i]&d$day==s$day[i]];z<-z[is.finite(z)]
  stopifnot(length(z)==s$n[i],isTRUE(all.equal(mean(z),s$mean[i],tolerance=1e-10)),isTRUE(all.equal(sd(z),s$sd[i],tolerance=1e-10)))
 }
}
# LC-MS: one sample and feature per row, only final values.
lc<-c('01_initial_products'='screening_products','02_TPA_endpoint'='tpa_endpoint','03_april_BHET_conversion'='bhet_timecourse','04_initial_BHET_ions'='screening_bhet_ions','07_initial_PET_associated'='pet_associated','08_april_same_mass_peaks'='retention_peaks','11_may_BHET_timecourse'='may_timecourse','13_BHET_endpoint'='bhet_endpoint')
mass<-list(initial=c('77'=165.01936,'88'=209.04550,'96'=299.07729,'97'=253.07174,'122'=265.14792,'141'=293.17850),'20260401'=c('996'=299.07732,'949'=209.04552,'1016'=209.04553),'20260427'=c('696'=165.01937,'904'=299.07764,'804'=209.04553,'913'=209.04556),'20260515'=c('614'=299.07727,'516'=209.04552))
for(n in names(lc)) {
 d<-read(paste0('analysis/ms_figures/extended/',n,'_individual.csv'));s<-read(paste0('analysis/ms_figures/extended/',n,'_summary.csv'));summary_check(d,s)
 exp<-as.character(unique(d$experiment));stopifnot(length(exp)==1)
 folder<-paste0('lcms_',switch(exp,initial='screening','20260401'='bhet_timecourse','20260427'='endpoint','20260515'='later_timecourse'))
 unit<-if(exp=='initial')'peak_area_au' else 'peak_area_to_internal_standard_ratio'
 a<-d[c('experiment','sample','id','group','day','value')];names(a)<-c('experiment_id','sample_id','feature_id','condition','time_d','value')
 a$mz<-unname(mass[[exp]][as.character(a$feature_id)]);a$unit<-unit
 # Endpoint metadata encode a group index, not elapsed time. The endpoint is day 5.
 if(exp=='20260427')a$time_d<-5
 b<-s;names(b)<-c('feature_id','condition','time_d','n','mean','sd');if(exp=='20260427')b$time_d<-5
 b$mz<-unname(mass[[exp]][as.character(b$feature_id)]);b$unit<-unit
 stopifnot(!anyNA(a$mz),!anyNA(b$mz))
 write(a,folder,paste0(lc[[n]],'_observations'),'One sample and LC-MS feature',unit,paste0('lcms/',lc[[n]],'.pdf'))
 write(b,folder,paste0(lc[[n]],'_summary'),'One condition, time and LC-MS feature',unit,paste0('lcms/',lc[[n]],'.pdf'))
}
p<-read('analysis/ms_figures/exploratory/PCA_scores.csv')
pcs<-grep('^PC[0-9]+$',names(p),value=TRUE)
z<-do.call(rbind,lapply(pcs,function(k)data.frame(sample_id=p$sample,condition=p$group,time_d=p$day,flask_id=p$flask,component=k,score=p[[k]])))
write(z,'lcms_screening','pca_scores','One sample and principal component','dimensionless','lcms/pca_plane.pdf;lcms/pca_time.pdf')
v<-read('analysis/ms_figures/exploratory/PCA_variance.csv');names(v)<-c('component','variance_percent');write(v,'lcms_screening','pca_variance','One principal component','percent','lcms/pca_plane.pdf;lcms/pca_time.pdf')
# CASY experiments corresponding to the LC-MS cultivation series.
d<-read('analysis/casy_growth/output/measurements_with_provenance.csv');d<-d[d$included & !(d$series=='TA1'&d$group=='BHET'),]
for(e in unique(d$series)) {
 a<-d[d$series==e,];out<-do.call(rbind,lapply(c('count','viable_pct'),function(m)data.frame(experiment_id=e,condition=a$group,replicate=a$replicate,time_d=a$day,measurement=if(m=='count')'viable_cell_concentration' else 'viability',value=a[[m]],unit=if(m=='count')'cells_per_ml' else 'percent')))
 write(out,paste0('casy_',tolower(e)),'observations','One flask, time and measurement','cells_per_ml or percent','casy/growth_viability.pdf')
}
# EG culture: final HPLC values, no original-value or modification columns.
h<-read('analysis/eg_project/output/hplc_annotated.csv')
hl<-do.call(rbind,lapply(c('EG_Area','Glc_Area'),function(m)data.frame(sample_id=h$HPLC_ID,condition=h$condition,replicate=h$replicate,replicate_scope=h$replicate_scope,time_h=h$time_h,analyte=if(m=='EG_Area')'ethylene_glycol' else 'glucose',peak_area_au=h[[m]])))
write(hl,'eg_culture','hplc_peak_areas','One sample and analyte','peak area, arbitrary units','eg/hplc_raw.pdf;eg/glucose_complete.pdf')
e<-h[grepl('EG',h$medium)&h$time_h<=96,];base<-h[h$time_h==24,c('group','EG_Area')];names(base)[2]<-'initial_area';e<-merge(e,base,by='group')
a<-data.frame(condition=e$condition,replicate=e$replicate,time_h=e$time_h,relative_peak_area_percent=ifelse(e$EG_peak,100*e$EG_Area/e$initial_area,NA))
write(a,'eg_culture','eg_relative','One flask and time','percent of 24 h peak area','eg/eg_relative.pdf')
c<-read('analysis/eg_project/output/casy_annotated.csv')
c<-aggregate(c[c('count','viability')],c[c('condition','replicate','day')],mean)
a<-do.call(rbind,lapply(c('count','viability'),function(m)data.frame(condition=c$condition,replicate=c$replicate,time_h=24*(c$day+1),measurement=if(m=='count')'viable_cell_concentration' else 'viability',value=c[[m]]*if(m=='count')1e6 else 1,unit=if(m=='count')'cells_per_ml' else 'percent')))
write(a,'eg_culture','cell_measurements','One flask, time and measurement (repeat readings averaged)','cells_per_ml or percent','eg/growth_viability.pdf;eg/growth_focus.pdf')
x<-read.csv('analysis/eg_project/input/EC1.0_1.txt',header=FALSE);y<-read.csv('analysis/eg_project/input/EC1.0_2.txt',header=FALSE)
a<-data.frame(measurement=c(rep('first',5),rep('repeat',2)),eg_percent_vv=c(2,1,.5,.25,.125,.125,2),peak_area_au=c(x[2:6,3],y[2:3,3]))
write(a,'eg_culture','standards','One standard vial measurement','percent v/v; peak area arbitrary units','eg/standard_first.pdf;eg/standard_repeat.pdf')
d<-read('analysis/eg_invitro/output/d.csv');a<-d[c('injection','sample','area')];names(a)<-c('injection_order','condition','peak_area_au');a$incubation_h<-4
write(a,'eg_lysate','endpoints','One condition, one measured endpoint','peak area arbitrary units','eg/invitro_main.pdf')
s<-read('analysis/eg_invitro/output/std.csv');a<-s[c('injection','run','concentration','area','fitted','residual')];names(a)<-c('injection_order','measurement_block','eg_percent_vv','peak_area_au','fitted_peak_area_au','residual_peak_area_au')
write(a,'eg_lysate','standards','One standard injection','percent v/v; peak area arbitrary units','eg/invitro_main.pdf;eg/invitro_calibration.pdf')
s<-read('analysis/eg_invitro/output/sr.csv');a<-s[c('concentration','response_change_percent')];names(a)<-c('eg_percent_vv','response_change_percent');write(a,'eg_lysate','standard_response_change','One standard concentration','percent','eg/invitro_calibration.pdf')
# Microfluidics: different experiments and observational levels kept separate.
d<-read('analysis/microfluidics/output/derived_timecourses.csv')
measures<-c(lebende_zellen='intact_cells',tote_zellen='dead_cells',partikelzahl='trackmate_particles',fiji='fiji_particles',white_fraction='fluorescent_mask_fraction',live_change='intact_cell_change',intact_percent='intact_cell_percent',particles_start='trackmate_percent_initial',fiji_start='fiji_percent_initial',white_start='mask_percent_initial',particles_peak='trackmate_percent_smoothed_peak',per_cell='particles_per_intact_cell')
a<-do.call(rbind,lapply(names(measures),function(m)data.frame(chamber_id=d$series,frame_index=d$timepoint,time_h=d$hours,particle_type=d$partikeltyp,measurement=measures[[m]],value=d[[m]])))
write(a,'microfluidics_silica_pet','observations','One chamber, frame and measurement','Defined by measurement; see README','microfluidics/cells_particles.pdf;microfluidics/cell_heatmap.pdf;microfluidics/06_morphology.pdf;microfluidics/11_particle_methods.pdf')
order<-read('analysis/microfluidics/output/heatmap_order_review/final_row_order.csv');names(order)<-c('bottom_to_top','chamber_id');write(order,'microfluidics_silica_pet','heatmap_order','One chamber','row rank','microfluidics/cell_heatmap.pdf')
for(n in c('summary_lebende_zellen','summary_particles_start','summary_tote_zellen','summary_intact_percent','particle_method_summary','exclusion_cell_summary','pet48_summary','pet48_primary_timecourses','matched_cell_predictions')) {
 a<-rename(read(paste0('analysis/microfluidics/output/',n,'.csv')))
 if(n=='pet48_primary_timecourses')a<-a[c('chamber_id','particle_type','time_h','count','relative')]
 folder<-if(grepl('pet48',n))'microfluidics_pet_48h' else if(n=='matched_cell_predictions')'cell_counting_benchmark' else 'microfluidics_silica_pet'
 write(a,folder,sub('lebende_zellen','intact_cells',sub('tote_zellen','dead_cells',n)),'Observation or grouped summary at the identifiers in the table','Counts or percentages as specified in README',switch(n,pet48_summary='microfluidics/pet48_main.pdf;microfluidics/16_pet48_sensitivity.pdf',pet48_primary_timecourses='microfluidics/pet48_main.pdf',matched_cell_predictions='microfluidics/15_cell_method_agreement.pdf',''))
}
b<-rename(read('analysis/microfluidics/output/cell_benchmark_metrics.csv'))
a<-do.call(rbind,lapply(c('mae','rmse','bias','median_absolute_error'),function(m)data.frame(method=b$method,particle_type=b$particle_type,n_images=b$n,n_chambers=b$chambers,metric=m,value=b[[m]])))
write(a,'cell_counting_benchmark','metrics','One method, particle type and error metric','cells per image','microfluidics/benchmark.pdf')
f<-read('analysis/microfluidics/source/original/04_CNN_Zellzaehlung_Final/Ergebnisse_und_Parameter/vorhersagen_alle_3219.csv')
methods<-c(Finetuning_16Tiles_Std='fine_tuned_cnn',frozen_Mittelwert='frozen_cnn_mean',frozen_Mittelwert_Std='frozen_cnn_mean_sd')
a<-do.call(rbind,lapply(names(methods),function(m)data.frame(image_id=f$id,chamber_id=f$series,frame_index=f$timepoint,particle_type=f$partikeltyp,split=f$split,manual_count=f$lebende_zellen,method=methods[[m]],predicted_count=f[[m]])))
write(a,'neural_network','predictions','One image and counting model','cells per image')
write.csv(do.call(rbind,catalog),'publication/data_catalog.csv',row.names=FALSE,na='',fileEncoding='UTF-8')
cat('PASS: exported',length(catalog),'tables; LC-MS observations reproduce all selected summary means and SDs.\n')
