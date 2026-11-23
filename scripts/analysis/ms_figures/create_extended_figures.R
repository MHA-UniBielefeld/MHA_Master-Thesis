# Complete review set. Processing provenance is exported with individual values.
args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', args, value = TRUE))))
source(file.path(here, 'create_thesis_figures.R'))
out <- file.path(here, 'extended'); dir.create(out, showWarnings = FALSE)
plots <- list(); records <- list(); summaries <- list()
pal <- c(BHET='#1B9E77', PET='#D95F02', HL5='#7570B3', WT='#7570B3',
  TA='#D95F02', BW='#1B9E77', TAWT='#E7298A', 'Cell-free'='#7570B3', 'Wild type'='#1B9E77')
get_data <- function(exp, ids, groups) {
  if (exp == 'initial') {
    cols <- grep('^datafile:.*:area$', names(f), value=TRUE)
    sn <- sub(':area$', '', sub('^datafile:', '', cols))
    keep <- sn != 'B_4_1.raw'; cols <- cols[keep]; sn <- sn[keep]
    meta <- data.frame(sample=sn, group=c(B='BHET',H='HL5',P='PET')[substr(sn,1,1)],
      day=as.integer(sub('^[BHP]_([0-9]+)_.*$', '\\1',sn)))
    mat <- f; names(mat)[match(cols,names(mat))] <- sn
  } else {
    base <- file.path(here,'..','ms_followup',exp,'output')
    mat <- read.csv(file.path(base,'areas_IS_ratio.csv'),check.names=FALSE)
    m <- read.csv(file.path(base,'sample_qc.csv'))
    meta <- data.frame(sample=m$filename,group=m$Medium,day=m$Timepoint)
  }
  meta <- meta[meta$group %in% groups,]
  d <- do.call(rbind,lapply(ids,function(id) {
    v <- as.numeric(unlist(mat[mat$id==id,meta$sample],use.names=FALSE))
    factor <- rep(1,nrow(meta))
    if(exp=='20260401') factor[meta$sample=='48.raw'] <- .5
    if(exp=='20260427') factor[meta$sample=='TA1.raw'] <- 2
    data.frame(experiment=exp,id=id,meta,original=v,factor=factor,value=v*factor)
  }))
  d
}
summarise <- function(d) do.call(rbind,lapply(split(d,interaction(d$id,d$group,d$day,drop=TRUE)),function(x)
  data.frame(id=x$id[1],group=x$group[1],day=x$day[1],n=sum(is.finite(x$value)),
    mean=if(any(is.finite(x$value))) mean(x$value,na.rm=TRUE) else NA_real_,sd=sd(x$value,na.rm=TRUE))))
make <- function(name,exp,ids,titles,groups,endpoint=FALSE,relabel=NULL) {
  d <- get_data(exp,ids,groups); s <- summarise(d)
  records[[name]] <<- d; summaries[[name]] <<- s
  write.csv(d,file.path(out,paste0(name,'_individual.csv')),row.names=FALSE)
  write.csv(s,file.path(out,paste0(name,'_summary.csv')),row.names=FALSE)
  if(!is.null(relabel)) s$group <- unname(relabel[s$group])
  order <- if(is.null(relabel)) groups else unname(relabel[groups])
  colors <- pal[order]
  if(endpoint && length(order)>2) colors <- setNames(c('#7570B3','#D95F02','#1B9E77','#E7298A','#66A61E')[seq_along(order)],order)
  ylab <- 'Peak area / internal standard'
  if(exp=='initial') { s$mean <- s$mean/1e6; s$sd <- s$sd/1e6; ylab <- expression('Peak area ('*10^6*')') }
  ps <- lapply(seq_along(ids),function(k) {
    a <- s[s$id==ids[k],]; a$group <- factor(a$group,levels=order)
    if(endpoint) {
      ggplot(a,aes(group,mean,fill=group)) + geom_col(width=.5,show.legend=FALSE) +
        geom_errorbar(aes(ymin=mean-sd,ymax=mean+sd),width=.14,linewidth=.5,na.rm=TRUE) +
        scale_fill_manual(values=colors) + scale_y_continuous(labels=scales::label_number(),expand=expansion(mult=c(.02,.1))) +
        labs(x=NULL,y=ylab,title=titles[k])
    } else line_panel(a,titles[k],ylab,colors) + scale_x_continuous(breaks=sort(unique(a$day)),expand=expansion(mult=c(.025,.035)))
  })
  nc <- if(length(ids)==1) 1 else 2
  if(length(ids)==3) nc <- 3
  p <- wrap_plots(ps,ncol=nc,guides='collect') & theme(legend.position='top')
  w <- if(nc==1) 4.2 else if(nc==3) 10.5 else 7.8
  h <- if(length(ids)>nc) 6.4 else 3.7
  save_figure(p,name,w,h); plots[[name]] <<- p
}
pair <- c(BHET='Cell-free',BW='Wild type')
make('01_initial_products','initial',c(77,88),c('TPA candidate','MHET candidate'),c('BHET','PET','HL5'))
make('02_TPA_endpoint','20260427',696,'TPA candidate',c('TA','TAWT'),TRUE,c(TA='Cell-free',TAWT='Wild type'))
make('03_april_BHET_conversion','20260401',c(996,949),c('BHET formate candidate','MHET candidate'),c('BHET','BW'),relabel=pair)
make('04_initial_BHET_ions','initial',c(97,96),c('m/z 253.07174','m/z 299.07729'),c('BHET','PET','HL5'))
make('05_initial_organic_acids','initial',c(29,51,67,54),c('Citrate candidate | RT 1.113','Malate candidate','Succinate candidate','Citrate candidate | RT 1.254'),c('BHET','PET','HL5'))
make('06_initial_amino_acids_purine','initial',c(14,17,53),c('Aspartate candidate','Glutamate candidate','Xanthine candidate'),c('BHET','PET','HL5'))
make('07_initial_PET_associated','initial',c(122,141),c('m/z 265.14792','m/z 293.17850'),c('BHET','PET','HL5'))
make('08_april_same_mass_peaks','20260401',c(949,1016),c('m/z 209.04552 | RT 6.434','m/z 209.04553 | RT 6.821'),c('BHET','BW'),relabel=pair)
make('09_april_TPA_mass_peaks','20260401',c(859,1030),c('m/z 165.01935 | RT 5.504','m/z 165.01935 | RT 6.932'),c('BHET','BW'),relabel=pair)
make('10_april_TA_timecourse','20260401',859,'TPA candidate',c('TA','WT'))
make('11_may_BHET_timecourse','20260515',c(516,614),c('MHET candidate','BHET formate candidate'),c('BHET','WT'))
make('12_may_TA_timecourse','20260515',452,'TPA candidate',c('TA','WT'))
make('13_BHET_endpoint','20260427',c(904,804,913),c('BHET formate candidate','m/z 209.0455 | RT 6.464','m/z 209.0455 | RT 6.703'),c('BHET','BW'),TRUE,pair)
make('14_aromatic_candidate_endpoint','20260427',677,'m/z 153.01936',c('HL5','BHET','BW','TA','TAWT'),TRUE)
make('15_april_medium_changes','20260401',c(298,322),c('Citrate candidate','Malate candidate'),c('WT','TA','BW'))
pdf(file.path(out,'all_figures.pdf'),width=10.5,height=7.2,onefile=TRUE)
for(p in plots) print(p)
dev.off()
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
cat('Extended review set:',length(plots),'figures\n')
