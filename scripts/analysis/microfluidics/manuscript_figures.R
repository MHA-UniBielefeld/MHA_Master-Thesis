.libPaths(c('analysis/ms_figures/r_lib',.libPaths()))
library(ggplot2);library(patchwork)
src<-'analysis/microfluidics/output';dest<-'figures/microfluidics'
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
r<-function(n)read.csv(file.path(src,paste0(n,'.csv')))
pal<-c(PET='#D95F02',Silica='#66A61E',`PET only`='#777777',`PET + cells`='#D95F02')
theme_set(theme_classic(base_size=11,base_family='Arial')+theme(axis.title=element_text(face='bold'),axis.text=element_text(colour='black'),axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.35),legend.position='top',legend.title=element_blank(),strip.background=element_blank(),strip.text=element_text(face='bold'),plot.title=element_text(size=12,face='bold')))
save<-function(p,n,w,h)ggsave(file.path(dest,paste0(n,'.pdf')),p,width=w,height=h,device=cairo_pdf)
line<-function(d,y,title=NULL,dense=FALSE){ggplot(d,aes(hours,mean,colour=partikeltyp,fill=partikeltyp))+(if(dense) geom_ribbon(aes(ymin=mean-sd,ymax=mean+sd),alpha=.14,colour=NA) else geom_errorbar(aes(ymin=mean-sd,ymax=mean+sd),width=.7,linewidth=.3,alpha=.6))+geom_line(linewidth=.65)+geom_point(size=1.2)+scale_colour_manual(values=pal)+scale_fill_manual(values=pal)+labs(x='Time from first image (h)',y=y,title=title)}
p<-r('pet48_summary');p<-p[p$selection=='Selected chambers and frames',]
save(line(p,'Detected particles (% of initial)','E'),'pet48_main',6.8,3.1)
s<-r('summary_lebende_zellen');q<-r('summary_particles_start')
save(line(s,'Intact cells per chamber','E',TRUE)+line(q,'Detected particles (% of initial)','F',TRUE)+plot_layout(guides='collect'),'cells_particles',7.2,3.5)
d<-r('derived_timecourses');ep<-r('chamber_endpoints');d$chamber<-factor(d$series,levels=ep$series[order(ep$partikeltyp,ep$delta_cells)])
h<-ggplot(d,aes(hours,chamber,fill=live_change))+geom_tile()+facet_grid(partikeltyp~.,scales='free_y',space='free_y')+scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',midpoint=0,transform='asinh',breaks=c(-5,0,5,10,30,100),na.value='grey60')+labs(x='Time from first image (h)',y='Chambers',fill='Change\n(cells)')+theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),legend.position='right',legend.title=element_text(size=10))
save(h,'cell_heatmap',6.5,6.2)
b<-r('cell_benchmark_metrics');b<-b[b$partikeltyp!='All',];b$method[b$method=='Cellpose']<-'Cellpose-SAM';b$method[b$method=='Cellpose + RF']<-'Cellpose-SAM + RF'
b$method<-factor(b$method,levels=c('Classical','Cellpose-SAM','Cellpose-SAM + RF','Frozen CNN','Frozen CNN + SD','Fine-tuned CNN'))
save(ggplot(b,aes(MAE,method,colour=partikeltyp))+geom_col(aes(fill=partikeltyp),width=.65,show.legend=FALSE)+scale_fill_manual(values=pal)+geom_text(aes(label=sprintf('%.2f',MAE)),hjust=-.15,size=2.7,show.legend=FALSE)+facet_wrap(~partikeltyp)+scale_colour_manual(values=pal)+scale_x_continuous(expand=expansion(mult=c(0,.15)))+labs(x='Mean absolute error (cells/image)',y=NULL),'benchmark',7.2,3.8)
for(n in c('05_particles_per_cell','07_exclusion_sensitivity','08_cell_particle_model','11_particle_methods','15_cell_method_agreement','16_pet48_sensitivity','21_ratio_methods','06_morphology'))file.copy(file.path(src,paste0(n,'.pdf')),file.path(dest,paste0(n,'.pdf')),overwrite=TRUE)
