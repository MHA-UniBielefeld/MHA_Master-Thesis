# Selected variant A; unchanged cell counts, complete-trajectory ordering.
.libPaths(c('analysis/ms_figures/r_lib',.libPaths()))
suppressPackageStartupMessages(library(ggplot2))
d <- read.csv('analysis/microfluidics/output/derived_timecourses.csv')
stopifnot(nrow(d)==3220,length(unique(d$series))==140,sum(is.na(d$live_change))==1)
ordering <- unlist(lapply(c('PET','Silica'),function(material) {
 x<-d[d$partikeltyp==material,];ids<-sort(unique(x$series))
 mat<-t(vapply(ids,function(id){a<-x[x$series==id,];a$live_change[order(a$hours)]},numeric(23)))
 rownames(mat)<-ids
 hc<-hclust(dist(asinh(mat)),method='average')
 as.integer(labels(reorder(as.dendrogram(hc),rowMeans(asinh(mat),na.rm=TRUE),agglo.FUN=mean)))
}))
stopifnot(setequal(ordering,unique(d$series)),!anyDuplicated(ordering))
d$chamber<-factor(d$series,levels=ordering)
d$partikeltyp<-factor(d$partikeltyp,levels=c('Silica','PET'))
soft<-scales::new_transform('asinh5',function(x)asinh(x/5),function(x)5*sinh(x))
p<-ggplot(d,aes(hours,chamber,fill=live_change))+geom_tile(width=3,height=1)+
 facet_grid(partikeltyp~.,scales='free_y',space='free_y')+
 scale_x_continuous(breaks=c(0,24,48,66),expand=c(0,0))+scale_y_discrete(expand=c(0,0))+
 scale_fill_gradient2(low='#6455B5',mid='#F6F7F9',high='#087F8C',midpoint=0,
 limits=range(d$live_change,na.rm=TRUE),transform=soft,breaks=c(-5,0,10,30,100),na.value='#727A85')+
 labs(x='Time (h)',y='Chambers',fill='Change\n(cells)')+
 theme_minimal(base_family='Arial',base_size=11)+
 theme(panel.grid=element_blank(),axis.text.y=element_blank(),axis.text.x=element_text(colour='#253046'),
 axis.title=element_text(face='bold'),strip.background=element_rect(fill='#EEF1F5',colour=NA),
 strip.text.y=element_text(face='bold',size=11,colour='#253046'),panel.spacing.y=grid::unit(.1,'in'),
 legend.title=element_text(size=9),legend.text=element_text(size=9),legend.key.height=grid::unit(.65,'cm'),
 legend.key.width=grid::unit(.27,'cm'),plot.margin=margin(10,10,10,10))
ggsave('figures/microfluidics/cell_heatmap.pdf',p,width=6.5,height=6.2,device=cairo_pdf,bg='white')
ggsave('analysis/microfluidics/output/heatmap_order_review/final_heatmap.png',p,width=6.5,height=6.2,dpi=200,type='cairo',bg='white')
write.csv(data.frame(bottom_to_top=seq_along(ordering),series=ordering),
 'analysis/microfluidics/output/heatmap_order_review/final_row_order.csv',row.names=FALSE)
cat('PASS: 140 chambers; 3220 observations; one missing count; full range retained.\n')
