# Standalone figure refresh from the audited summary; no reassignment of measurements.
args <- commandArgs(FALSE)
root <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', args, value=TRUE))))
.libPaths(c(file.path(root,'..','ms_figures','r_lib'),.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
cs <- read.csv(file.path(root,'output','casy_summary.csv'))
cs$time_h <- 24 * (cs$day + 1)
cs$count <- cs$count / 10
cs$count_sd <- cs$count_sd / 10
pal <- c('WT'='#7570B3','AFT +Dox'='#E7298A','AFT -Dox'='#A6761D')
media <- c('+Glucose','-Glucose','0.5% EG','1% EG')
titles <- c('1% glucose; no EG','No added glucose; no EG',
            'No added glucose; 0.5% EG','No added glucose; 1% EG')
panels <- list()
for (i in seq_along(media)) {
  d <- cs[cs$medium == media[i],]
  d$strain <- factor(d$strain, levels=names(pal))
  for (j in 1:2) {
    measure <- c('count','viability')[j]
    p <- ggplot(d,aes(x=time_h,y=.data[[measure]],colour=strain,shape=strain,group=strain)) +
      geom_errorbar(aes(ymin=.data[[measure]]-.data[[paste0(measure,'_sd')]],
                        ymax=.data[[measure]]+.data[[paste0(measure,'_sd')]]),
                    width=2.4,linewidth=.45) +
      geom_line(linewidth=.7) + geom_point(size=2.2) +
      scale_colour_manual(labels=function(x)gsub('WT|Wild type','AX2',x),values=pal,drop=TRUE) +
      scale_shape_manual(labels=function(x)gsub('WT|Wild type','AX2',x),values=c('WT'=16,'AFT +Dox'=17,'AFT -Dox'=15),drop=TRUE) +
      scale_x_continuous(breaks=seq(24,120,24),expand=expansion(mult=c(.04,.04))) +
      labs(title=paste0(LETTERS[(i-1)*2+j],'   ',titles[i]),
           x='Cultivation time (h)',
           y=if(j==1) expression(bold(atop('Cell concentration',paste('(',10^7,' cells mL'^{-1},')')))) else 'CASY viability (%)',
           colour=NULL,shape=NULL) +
      theme_classic(base_size=12,base_family='Arial') +
      theme(plot.title=element_text(face='bold',size=12,margin=margin(b=9)),
            axis.title=element_text(face='bold'),axis.text=element_text(colour='black'),
            axis.line=element_line(linewidth=.4),axis.ticks=element_line(linewidth=.4),
            panel.grid.major.y=element_line(colour='#ECECEC',linewidth=.25),
            legend.position='bottom',legend.text=element_text(size=11),
            legend.key.width=grid::unit(1.1,'lines'),legend.spacing.x=grid::unit(.15,'cm'),
            plot.margin=margin(8,14,5,8))
    if(j==1) p <- p + scale_y_continuous(limits=c(0,if(i==1)4.2 else 1.6),
                  breaks=if(i==1)0:4 else seq(0,1.6,.4),expand=expansion(mult=c(0,.02)))
    if(j==2) p <- p + scale_y_continuous(limits=range(c(0,100,cs$viability-cs$viability_sd,cs$viability+cs$viability_sd),na.rm=TRUE),breaks=seq(0,100,25),
                                      expand=expansion(mult=c(0,.03)))
    panels[[length(panels)+1]] <- p
  }
}
p <- wrap_plots(panels,ncol=2,guides='keep')
ggsave(file.path(root,'output','03_growth_viability.pdf'),p,width=10.6,height=12,device=cairo_pdf)
ggsave(file.path(root,'output','03_growth_viability.png'),p,width=10.6,height=12,dpi=160,bg='white',type='cairo')
file.copy(file.path(root,'output','03_growth_viability.pdf'),file.path(root,'../../figures/eg/growth_viability.pdf'),overwrite=TRUE)
