# Baseline changes in the user's reference style, with approved trajectory ordering.
.libPaths(c('analysis/ms_figures/r_lib', .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
dest <- 'analysis/microfluidics/output/heatmap_order_review'
d <- read.csv('analysis/microfluidics/output/derived_timecourses.csv')
orders <- read.csv(file.path(dest,'row_orders.csv'))
d$chamber <- factor(d$series,levels=orders$trajectory_order)
d$partikeltyp <- factor(d$partikeltyp,levels=c('Silica','PET'))
stopifnot(nrow(d)==3220, length(unique(d$series))==140,
          sum(is.na(d$lebende_zellen))==1, max(d$lebende_zellen,na.rm=TRUE)==128)
p <- ggplot(d,aes(hours,chamber,fill=live_change))+
 geom_tile(width=3,height=1)+
 facet_grid(partikeltyp~.,scales='free_y',space='free_y')+
 scale_x_continuous(breaks=c(0,12,24,36,48,60,66),expand=c(0,0))+
 scale_y_discrete(expand=c(0,0))+
 scale_fill_viridis_c(option='C',limits=range(d$live_change,na.rm=TRUE),
   transform='asinh',breaks=c(-5,0,5,10,30,100),na.value='grey90')+
 labs(title='Change in intact-cell count',x='Time (h)',y='Chambers',fill='Change\n(cells)')+
 theme_minimal(base_size=14,base_family='Arial')+
 theme(panel.grid=element_blank(),axis.text.y=element_blank(),
 axis.text.x=element_text(colour='black'),axis.title=element_text(face='bold'),
 plot.title=element_text(face='bold',size=21,margin=margin(b=12)),
 strip.background=element_rect(fill='grey94',colour='grey50',linewidth=.5),
 strip.text.y=element_text(face='bold',size=17,margin=margin(8,8,8,8)),
 panel.spacing.y=grid::unit(.10,'in'),legend.title=element_text(size=13),
 legend.key.height=grid::unit(1.0,'cm'),legend.key.width=grid::unit(.45,'cm'),
 plot.margin=margin(12,12,8,8))
ggsave(file.path(dest,'change_reference_style.png'),p,width=9,height=7.3,dpi=200,bg='white',type='cairo')
ggsave(file.path(dest,'change_reference_style.svg'),p,width=9,height=7.3,bg='white')
writeLines(c('Change in morphologically intact cell counts from initial image; all 140 chambers retained.',
 'Plasma palette; existing asinh transformation and full change range retained; no clipping; one missing count light grey.',
 'Silica above PET, layout inspired by user-supplied 01_lebende_zellen_heatmap.png.',
 'Row ordering unchanged from trajectory_order in row_orders.csv (based on baseline-change trajectories).',
 'Only styling differs from the approved trajectory-ordered baseline-change heatmap; manuscript unchanged.'),
 file.path(dest,'change_reference_style_notes.txt'))

# Quieter alternative: neutral zero, muted violet/orange; same data and transform.
muted <- p
muted$scales$scales <- Filter(function(s) !('fill' %in% s$aesthetics), muted$scales$scales)
muted <- muted + scale_fill_gradient2(low='#81749B',mid='#FAF9F6',high='#CD955E',
 midpoint=0,limits=range(d$live_change,na.rm=TRUE),transform='asinh',
 breaks=c(-5,0,5,10,30,100),na.value='#B5B5B5')
ggsave(file.path(dest,'change_muted.png'),muted,width=9,height=7.3,dpi=200,bg='white',type='cairo')
ggsave(file.path(dest,'change_muted.svg'),muted,width=9,height=7.3,bg='white')
writeLines(c('Muted violet / off-white zero / warm orange alternative.',
 'Same baseline-change values, trajectory ordering, full limits and asinh transformation as change_reference_style.',
 'One missing observation is grey. No manuscript figure replaced.'),file.path(dest,'change_muted_notes.txt'))
