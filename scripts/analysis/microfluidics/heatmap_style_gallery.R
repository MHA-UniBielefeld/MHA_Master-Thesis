.libPaths(c('analysis/ms_figures/r_lib',.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
dest <- 'analysis/microfluidics/output/heatmap_order_review'
d <- read.csv('analysis/microfluidics/output/derived_timecourses.csv')
o <- read.csv(file.path(dest,'row_orders.csv'))
d$chamber <- factor(d$series,levels=o$trajectory_order)
d$partikeltyp <- factor(d$partikeltyp,levels=c('Silica','PET'))
lim <- range(d$live_change,na.rm=TRUE)
stopifnot(nrow(d)==3220,length(unique(d$series))==140,sum(is.na(d$live_change))==1)
soft <- scales::new_transform('asinh5',function(x)asinh(x/5),function(x)5*sinh(x))
root <- scales::new_transform('signed_sqrt',function(x)sign(x)*sqrt(abs(x)),function(x)sign(x)*x^2)
spec <- list(
 list('A','Indigo / teal','Gentle compression','#6455B5','#087F8C',soft),
 list('B','Blue / coral','Gentle compression','#2465AD','#D04A55',soft),
 list('C','Violet / amber','Gentle compression','#6553B3','#C78316',soft),
 list('D','Indigo / teal','Linear scale','#6455B5','#087F8C','identity'),
 list('E','Indigo / teal','Square-root scale','#6455B5','#087F8C',root),
 list('F','Indigo / teal','Strong compression (previous scale)','#6455B5','#087F8C','asinh'))
plots <- lapply(spec,function(s) {
 ggplot(d,aes(hours,chamber,fill=live_change))+geom_tile(width=3,height=1)+
 facet_grid(partikeltyp~.,scales='free_y',space='free_y')+
 scale_x_continuous(breaks=c(0,24,48,66),expand=c(0,0))+
 scale_y_discrete(expand=c(0,0))+
 scale_fill_gradient2(low=s[[4]],mid='#F6F7F9',high=s[[5]],midpoint=0,
   limits=lim,transform=s[[6]],breaks=if(s[[1]]=='D')c(0,40,80,120) else c(-5,0,10,30,100),na.value='#727A85')+
 labs(title=paste0(s[[1]],'   ',s[[2]]),subtitle=s[[3]],x='Time (h)',y=NULL,fill='Change\n(cells)')+
 theme_minimal(base_family='Arial',base_size=11)+
 theme(panel.grid=element_blank(),axis.text.y=element_blank(),
 axis.text.x=element_text(colour='#253046'),axis.title=element_text(face='bold'),
 plot.title=element_text(face='bold',size=14,colour='#182337'),
 plot.subtitle=element_text(size=10,colour='#657080',margin=margin(b=10)),
 strip.background=element_rect(fill='#EEF1F5',colour=NA),
 strip.text.y=element_text(face='bold',size=11,colour='#253046'),
 panel.spacing.y=grid::unit(.1,'in'),legend.title=element_text(size=9),
 legend.text=element_text(size=9),legend.key.height=grid::unit(.65,'cm'),
 legend.key.width=grid::unit(.27,'cm'),plot.margin=margin(10,10,10,10))
})
for(i in seq_along(plots)) {
 name <- paste0('variant_',spec[[i]][[1]])
 ggsave(file.path(dest,paste0(name,'.png')),plots[[i]],width=6.5,height=6.2,dpi=200,bg='white',type='cairo')
 ggsave(file.path(dest,paste0(name,'.svg')),plots[[i]],width=6.5,height=6.2,bg='white')
}
gallery <- wrap_plots(plots,ncol=3)
ggsave(file.path(dest,'style_gallery.png'),gallery,width=16,height=10.8,dpi=170,bg='white',type='cairo')
writeLines(c('All panels display identical baseline changes, row ordering, 140 chambers and full data range.',
 paste('Observed range:',paste(lim,collapse=' to ')),
 'A/B/C: same asinh(x/5) transform, different diverging palettes. D: linear. E: signed sqrt. F: asinh(x).',
 'D/E/F use A palette. Zero is pale neutral in every panel. No saturation, clipping, row standardisation or imputation.',
 'Legend labels always show actual change in cell counts. A/B/C reduce near-zero amplification compared with F.',
 'Review alternatives only; manuscript unchanged.'),file.path(dest,'style_gallery_notes.txt'))
cat('Six variants exported; data/ordering/full range unchanged:',lim,'\n')
