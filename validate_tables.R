# Run with Rscript publication/validate_tables.R from the thesis root,
# or Rscript validate_tables.R from the publication package root.
root <- if(dir.exists('publication/data')) 'publication' else '.'
read <- function(p) read.csv(file.path(root,p),stringsAsFactors=FALSE,check.names=FALSE,na.strings=c('','NA'))
catalog<-read('data_catalog.csv')
for(i in seq_len(nrow(catalog))) {
 d<-read(paste0('data/',catalog$file[i]))
 stopifnot(nrow(d)==catalog$rows[i],!anyDuplicated(names(d)),all(grepl('^[a-z][a-z0-9_]*$',names(d))))
 stopifnot(!any(grepl('original|correction|provenance|factor',names(d))))
}
o<-read('data/microfluidics_silica_pet/observations.csv')
stopifnot(!anyDuplicated(o[c('chamber_id','frame_index','measurement')]))
for(pair in list(c('intact_cells','summary_intact_cells'),c('trackmate_percent_initial','summary_particles_start'),c('dead_cells','summary_dead_cells'),c('intact_cell_percent','summary_intact_percent'))) {
 d<-o[o$measurement==pair[1],];s<-read(paste0('data/microfluidics_silica_pet/',pair[2],'.csv'))
 for(i in seq_len(nrow(s))) {
  x<-d$value[d$particle_type==s$particle_type[i]&d$time_h==s$time_h[i]];x<-x[is.finite(x)]
  stopifnot(length(x)==s$n[i],isTRUE(all.equal(mean(x),s$mean[i],tolerance=1e-10)),isTRUE(all.equal(sd(x),s$sd[i],tolerance=1e-10)))
 }
}
p<-read('data/microfluidics_pet_48h/pet48_primary_timecourses.csv');s<-read('data/microfluidics_pet_48h/pet48_summary.csv');s<-s[s$selection=='Selected chambers and frames',]
stopifnot(!anyDuplicated(p[c('chamber_id','time_h')]));for(i in seq_len(nrow(s))) {
 x<-p$relative[p$particle_type==s$particle_type[i]&p$time_h==s$time_h[i]];x<-x[is.finite(x)]
 stopifnot(length(x)==s$n[i],isTRUE(all.equal(mean(x),s$mean[i],tolerance=1e-10)),isTRUE(all.equal(sd(x),s$sd[i],tolerance=1e-10)))
}
n<-read('data/neural_network/predictions.csv');u<-unique(n[c('image_id','chamber_id','split')]);stopifnot(nrow(u)==3219,!anyDuplicated(n[c('image_id','method')]))
stopifnot(all(tapply(u$split,u$chamber_id,function(x)length(unique(x)))==1))
stopifnot(sum(u$split=='train')==2208,sum(u$split=='validation')==506,sum(u$split=='test')==505)
b<-read('data/cell_counting_benchmark/matched_cell_predictions.csv');m<-read('data/cell_counting_benchmark/metrics.csv')
for(i in seq_len(nrow(m))) {
 x<-b[b$method==m$method[i] & (m$particle_type[i]=='All' | b$particle_type==m$particle_type[i]),]
 err<-x$predicted_count-x$manual_count
 expected<-switch(m$metric[i],mae=mean(abs(err)),rmse=sqrt(mean(err^2)),bias=mean(err),median_absolute_error=median(abs(err)))
 stopifnot(length(err)==m$n_images[i],isTRUE(all.equal(expected,m$value[i],tolerance=1e-10)))
}
fig<-read('figure_data_index.csv');for(p in unlist(strsplit(na.omit(fig$data_tables),';',fixed=TRUE)))stopifnot(file.exists(file.path(root,'data',p)))
cat('PASS: schemas, catalog, figure links, microfluidics and PET summary reconstruction, benchmark metrics and chamber-disjoint neural-network splits.\n')
