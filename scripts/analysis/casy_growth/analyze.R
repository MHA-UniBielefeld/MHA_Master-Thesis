args <- commandArgs(FALSE)
root <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', args, value=TRUE))))
.libPaths(c(file.path(root, '..', 'ms_figures', 'r_lib'), .libPaths()))
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
out <- file.path(root, 'output'); dir.create(out, showWarnings=FALSE)
files <- c('BHET3','TA1','TA2')
d <- do.call(rbind, lapply(files, function(f) {
 path <- file.path(root,'input',paste0(f,'.csv'))
 bytes <- readBin(path,'raw',n=file.info(path)$size)
 # Non-ASCII bytes occur in the micrometre unit only; numeric fields remain unchanged.
 bytes[as.integer(bytes)>127] <- as.raw(32)
 x <- read.csv(text=rawToChar(bytes), check.names=FALSE)
 data.frame(series=f, source_row=seq_len(nrow(x))+1, name=x$Name, original_group=x$Group,
 group_id=x$Group, date=as.Date(substr(sub('^AMOEBA-[0-9]+UL ', '',x$Name),1,10)),
 time=sub('^.* ([0-9]{2}-[0-9]{2})$', '\\1', x$Name),
 count=x[['Counts / ml (Viable cells)']], diameter=as.numeric(sub(' .*','',x[['Mean Diameter (Viable cells)']])),
 viable_pct=as.numeric(sub(' .*','',x[['% Counts (Viable cells)']])), included=TRUE, note='')
}))
fix <- function(series,date,time,new) {
 i <- which(d$series==series & d$date==date & d$time==time)
 stopifnot(length(i)==1)
 d$group_id[i] <<- new; d$note[i] <<- 'User-approved label hypothesis based on measurement order'
}
fix('TA1','2026-03-23','15-00','BW3')
fix('TA2','2026-05-03','12-09','TA3')
i <- which(d$series=='TA2' & d$date=='2026-04-30' & d$time=='12-10')
stopifnot(length(i)==1); d$included[i] <- FALSE; d$note[i] <- 'Earlier presumed repeat; user selected 12:12 measurement'
d$group <- sub('[0-9]+$','',d$group_id)
jan <- d$series=='BHET3'; d$group[jan] <- c(B='BHET',H='HL5',P='PET')[d$group[jan]]
d$replicate <- as.integer(sub('^.*?([0-9]+)$','\\1',d$group_id))
d$day <- ave(as.numeric(d$date),d$series,FUN=function(x) x-min(x))
write.csv(d,file.path(out,'measurements_with_provenance.csv'),row.names=FALSE)
z <- d[d$included,]
stopifnot(nrow(z)==162, !anyDuplicated(z[c('series','group','replicate','day')]), all(is.finite(z$count)),all(z$count>0))
s <- do.call(rbind,lapply(split(z,interaction(z$series,z$group,z$day,drop=TRUE)),function(x) {
 r <- data.frame(series=x$series[1],group=x$group[1],day=x$day[1],date=x$date[1],n=nrow(x))
 for (m in c('count','diameter','viable_pct')) {r[[m]]<-mean(x[[m]]);r[[paste0(m,'_sd')]]<-sd(x[[m]])}
 r
}))
stopifnot(all(s$n==3)); s <- s[order(s$series,s$group,s$day),]
write.csv(s,file.path(out,'daily_summary.csv'),row.names=FALSE)
metrics <- do.call(rbind,lapply(split(s,interaction(s$series,s$group,drop=TRUE)),function(x) {
 x<-x[order(x$day),]; peak<-which.max(x$count)
 data.frame(series=x$series[1],group=x$group[1],initial=x$count[1],final=tail(x$count,1),
 peak=x$count[peak],peak_day=x$day[peak],final_over_initial=tail(x$count,1)/x$count[1],
 final_vs_peak_pct=100*(tail(x$count,1)/x$count[peak]-1),initial_viable_pct=x$viable_pct[1],final_viable_pct=tail(x$viable_pct,1))
}))
write.csv(metrics,file.path(out,'growth_metrics.csv'),row.names=FALSE)
# Match the existing MS figures: BHET/BW green, WT/HL5 purple,
# PET orange and TA mustard, matching the central semantic palette.
# Unresolved March BHET is a separate grey series, not conflated with BW.
pal <- c('WT / HL5'='#7570B3','BHET + WT'='#1B9E77',PET='#D95F02',TA='#E6AB02')
titles <- c(BHET3='PET comparison',TA1='First TPA comparison',TA2='Second TPA comparison')
theme_set(theme_classic(base_size=12,base_family='Arial')+theme(axis.title=element_text(face='bold'),panel.grid.major.y=element_line(colour='#EEEEEE',linewidth=.25),
 axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.35),
 legend.title=element_blank(),legend.position='top',plot.title=element_text(face='plain',size=11),
 axis.text=element_text(colour='black'),plot.margin=margin(7,12,7,7),
 legend.key.width=grid::unit(15,'pt'),plot.tag=element_text(face='bold',size=12)))
panel <- function(f,metric,log=FALSE) {
 # Cell-free controls are retained in the source/audit tables, not growth/viability figures.
 x<-s[s$series==f & !(s$series=='TA1' & s$group=='BHET'),]; x$mean<-x[[metric]];x$sd<-x[[paste0(metric,'_sd')]]
 x$condition<-ifelse(x$group %in% c('WT','HL5'),'WT / HL5',
 ifelse(x$group=='BW' | (x$group=='BHET' & f!='TA1'),'BHET + WT',
 ifelse(x$group=='BHET','BHET',x$group)))
 x$condition<-factor(x$condition,levels=names(pal))
 if(metric=='count' & !log){x$mean<-x$mean/1e7;x$sd<-x$sd/1e7}
 ylab<-switch(metric,count=if(log)expression(bold('Cell concentration (mL'^-1*')')) else expression(bold(atop('Cell concentration',paste('(',10^7,' cells mL'^-1,')')))),viable_pct='Viability (%)')
 x$lower<-x$mean-x$sd; x$upper<-x$mean+x$sd
 if(log) x$lower[x$lower<=0]<-NA_real_
 p<-ggplot(x,aes(day,mean,colour=condition,group=condition))+geom_errorbar(aes(ymin=lower,ymax=upper),width=.09,linewidth=.35,na.rm=TRUE,show.legend=FALSE)+
 geom_line(linewidth=.65,show.legend=TRUE)+geom_point(size=1.4,show.legend=TRUE)+scale_colour_manual(labels=function(x)gsub('WT|Wild type','AX2',x),values=pal,limits=names(pal),drop=FALSE)+scale_x_continuous(breaks=0:max(x$day))+
 labs(title=titles[[f]],x='Time from first cell measurement (d)',y=ylab)
 if(log) p<-p+scale_y_log10(labels=scales::label_scientific()) else if(metric=='count') p<-p+scale_y_continuous(breaks=seq(0,4,1))+coord_cartesian(ylim=c(-.1,3.6)) else p<-p+scale_y_continuous(breaks=seq(0,100,25))
 p
}
save <- function(p,name,w,h) {
 ggsave(file.path(out,paste0(name,'.png')),p,width=w,height=h,dpi=200,bg='white',type='cairo')
 ggsave(file.path(out,paste0(name,'.pdf')),p,width=w,height=h,device=cairo_pdf,bg='white')
}
growth<-wrap_plots(lapply(files,panel,metric='count'),ncol=1,guides='collect') & theme(legend.position='bottom')
logs<-wrap_plots(lapply(files,panel,metric='count',log=TRUE),ncol=1,guides='collect') & theme(legend.position='bottom')
viability<-wrap_plots(lapply(files,panel,metric='viable_pct'),ncol=1,guides='collect') & theme(legend.position='bottom')
combined<-wrap_plots(unlist(lapply(files,function(f) list(panel(f,'count'),panel(f,'viable_pct'))),recursive=FALSE),ncol=2,guides='collect')+
 plot_annotation(tag_levels='A') & theme(legend.position='bottom')
save(growth,'01_growth',7.2,9);save(logs,'02_growth_log',7.2,9);save(viability,'03_viability',7.2,9)
save(combined,'04_growth_viability',7.2,7.8)
cairo_pdf(file.path(out,'all_figures.pdf'),width=7.2,height=7.8);print(combined);dev.off()
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
writeLines('PASS: 163 source rows; 162 retained; 54 group/day cells; n=3 throughout; no duplicate culture/day keys; positive finite counts.',file.path(out,'validation.txt'))
print(metrics); print(s[,c('series','group','day','count','count_sd','viable_pct','diameter')],row.names=FALSE)
