# Review-only ordering comparison. Run from repository root.
.libPaths(c('analysis/ms_figures/r_lib', .libPaths()))
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
src <- 'analysis/microfluidics/output'
dest <- file.path(src, 'heatmap_order_review')
dir.create(dest, recursive=TRUE, showWarnings=FALSE)
d <- read.csv(file.path(src, 'derived_timecourses.csv'))
ep <- read.csv(file.path(src, 'chamber_endpoints.csv'))
stopifnot(nrow(d)==3220, length(unique(d$series))==140,
          sum(is.na(d$live_change))==1)
original <- ep$series[order(ep$partikeltyp, ep$delta_cells)]
clustered <- unlist(lapply(c('PET','Silica'), function(material) {
  x <- d[d$partikeltyp==material,]
  ids <- sort(unique(x$series))
  mat <- t(vapply(ids, function(id) {
    a <- x[x$series==id,]; a$live_change[order(a$hours)]
  }, numeric(23)))
  rownames(mat) <- ids
  # Match the existing visual transformation; no per-row standardisation.
  # dist uses available paired observations and scales for the missing timepoint.
  hc <- hclust(dist(asinh(mat)), method='average')
  # Orient branches by average change without changing cluster topology.
  den <- reorder(as.dendrogram(hc), rowMeans(asinh(mat), na.rm=TRUE), agglo.FUN=mean)
  as.integer(labels(den))
}))
stopifnot(setequal(original, clustered), !anyDuplicated(clustered))
theme_set(theme_classic(base_size=12, base_family='Arial') +
  theme(axis.title=element_text(face='bold'), axis.text=element_text(colour='black'),
        strip.background=element_blank(), strip.text=element_text(face='bold'),
        plot.title=element_text(face='bold',size=13)))
make <- function(ordering, title) {
  x <- d; x$chamber <- factor(x$series, levels=ordering)
  ggplot(x,aes(hours,chamber,fill=live_change))+geom_tile()+
    facet_grid(partikeltyp~.,scales='free_y',space='free_y')+
    scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',midpoint=0,
      transform='asinh',breaks=c(-5,0,5,10,30,100),na.value='grey60',
      limits=range(d$live_change,na.rm=TRUE))+
    labs(title=title,x='Time from first image (h)',y='Chambers',fill='Change\n(cells)')+
    theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),legend.position='right')
}
p1 <- make(original,'A  Ordered by final change')
p2 <- make(clustered,'B  Ordered by complete trajectory')
p <- (p1+p2)+plot_layout(guides='collect')
ggsave(file.path(dest,'comparison.png'),p,width=12,height=7,dpi=180,bg='white',type='cairo')
ggsave(file.path(dest,'trajectory_order.png'),p2,width=6.5,height=6.2,dpi=220,bg='white',type='cairo')
write.csv(data.frame(bottom_to_top=seq_along(original),endpoint_order=original,
                     trajectory_order=clustered),file.path(dest,'row_orders.csv'),row.names=FALSE)
writeLines(c('Review alternative; manuscript figure unchanged.',
 'Input: unchanged derived_timecourses.csv, 140 chambers, 23 timepoints, one missing cell count.',
 'Separate PET/Silica hierarchical ordering: Euclidean distance on asinh(change from initial count), average linkage.',
 'No row standardisation. Single missing value stays grey; distance uses paired available observations scaled to 23 timepoints.',
 'Branches oriented by mean transformed change; no clusters cut or biological classes assigned.',
 'Both plots have identical values, colour limits, asinh colour transformation and material separation.',
 'row_orders.csv gives bottom-to-top factor levels.'),file.path(dest,'README.txt'))
cat('Verified: 3220 observations, 140 unique chambers; identical displayed values and colour limits.\n')
