suppressPackageStartupMessages({library(Seurat);library(ggplot2);library(patchwork);library(Matrix)})
d<-"tables"; out<-"figures"; font<-"Helvetica"
theme_set(theme_minimal(base_size=8,base_family=font)+theme(panel.grid=element_blank(),axis.title=element_text(size=8.5),axis.text=element_text(size=7.5,colour="#24272a"),plot.title=element_text(face="bold",size=9.5),plot.tag=element_text(face="bold",size=12),legend.title=element_text(size=8.5),legend.text=element_text(size=7.5),legend.position="bottom",plot.margin=margin(5,4,5,5)))
focal<-c("E14 End bud","E14 Cldn10+","E16 Bpifa2+","E16 Smgc+","P1 Bpifa2+","P1 Smgc+")
ref4<-c("Crabp2","Rbp1","Rdh10","Aldh1a1","Aldh1a2","Aldh1a3","Dhrs3","Rara","Rarb","Rarg","Rxra","Tgfb2")
side<-list("Smgc-side"=c("Fgfr1","Smgc","Gstt1","Ramp1","Cdkn1c","Tesc","Lman1"),"Bpifa2-side"=c("Fgfr2","Bpifa2","Mucl2","Lpo","Dcpp1","Car6","Prol1","Elf5"),"Shared"=c("Aqp5","Bhlha15","Cldn10"))
summary_expr<-function(obj,groups,panels){
 genes<-unique(unlist(panels))
 x<-LayerData(obj,assay="RNA",layer="counts")[genes,names(groups),drop=FALSE]
 y<-LayerData(obj,assay="RNA",layer="data")[genes,names(groups),drop=FALSE]
 linear<-y; linear@x<-expm1(linear@x)
 tab<-do.call(rbind,lapply(levels(groups),function(g){i<-which(groups==g);stopifnot(length(i)>0);data.frame(group=g,gene=genes,n=length(i),k=rowSums(x[,i,drop=FALSE]>0),detected_pct=100*rowMeans(x[,i,drop=FALSE]>0),mean_log1p_RNA=rowMeans(y[,i,drop=FALSE]),log1p_mean_normalized=log1p(rowMeans(linear[,i,drop=FALSE])))}))
 tab$z<-ave(tab$log1p_mean_normalized,tab$gene,FUN=function(v)if(sd(v)==0)rep(0,length(v)) else as.numeric(scale(v)))
 tab$gene<-factor(tab$gene,levels=genes); tab$group<-factor(tab$group,levels=rev(levels(groups)))
 tab$panel<-factor(rep(names(panels),lengths(panels))[match(tab$gene,unlist(panels))],levels=names(panels));tab
}
dot<-function(t,title,fac=FALSE,rows=NULL){
 p<-ggplot(t,aes(gene,group,size=detected_pct,fill=pmax(-2,pmin(2,z))))+geom_point(shape=21,colour="#777b81",stroke=0.15)+scale_size_area(name="Detected (%)",limits=c(0,100),breaks=c(10,50,100),max_size=3.15)+scale_fill_gradient2(name="Gene-wise z-score",low="#2066a3",mid="white",high="#bc451c",limits=c(-2,2),breaks=c(-2,0,2))+guides(fill=guide_colourbar(order=1,barwidth=unit(29,"mm"),barheight=unit(2.8,"mm")),size=guide_legend(order=2,override.aes=list(fill="#66686b")))+labs(x=NULL,y=NULL,title=title)+theme(axis.text.x=element_text(angle=54,hjust=1,face="italic"),strip.text=element_text(face="bold",size=7.2),strip.background=element_rect(fill="#f3f5f7",colour=NA),panel.spacing=unit(1.5,"mm"))
 if(fac){ ff<-vars(panel);if(is.null(rows))p<-p+facet_grid(cols=ff,scales="free_x",space="free_x") else p<-p+facet_grid(rows=vars(block),cols=ff,scales="free",space="free",switch="y")+theme(strip.text.y.left=element_text(angle=0,size=6.7),strip.placement="outside") };p
}
savefig<-function(p,n,h){p<-p+plot_annotation(tag_levels="A");ggsave(file.path(out,paste0(n,".pdf")),p,width=180,height=h,units="mm",device=cairo_pdf,bg="white");ggsave(file.path(out,paste0(n,".png")),p,width=180,height=h,units="mm",device=ragg::agg_png,dpi=600,bg="white");message(n," saved.")}
setgroups<-function(o,v,lev){i<-!is.na(v)&v%in%lev;setNames(factor(v[i],levels=lev),colnames(o)[i])}
xy<-read.csv(file.path(d,"Fig4A_RPCA_UMAP_coordinates.csv"))
org<-readRDS("work/fig4_RNA_normalized.rds")
o<-JoinLayers(Reduce(function(a,b) merge(a,b,merge.data=TRUE),org))
v<-with(o[[]],paste(stage,state)); v<-sub(" (Proacinar|End bud)$","",v);v[v=="E14"]<-"E14 End bud"
g<-setgroups(o,v,focal);stopifnot(all(as.integer(table(g))==c(1386,363,91,155,747,1176)))
t4<-summary_expr(o,g,list("Retinoid/TGF-beta"=ref4));write.csv(t4,file.path(d,"Fig4B_dotplot.csv"),row.names=FALSE)
c4<-read.csv(file.path(d,"Fig4C_codetection.csv"))
c4$group<-paste(c4$stage,ifelse(grepl("^Smgc",c4$state),"Smgc+","Bpifa2+"))
c4$group<-factor(c4$group,levels=focal[3:6])
cc<-reshape(c4[,c("group","n","both","aldh_only","dhrs_only","neither")],varying=list(c("both","aldh_only","dhrs_only","neither")),times=c("Both","Aldh1a1 only","Dhrs3 only","Neither"),idvar="group",v.names="k",timevar="pattern",direction="long")
cc$pattern<-factor(cc$pattern,levels=c("Neither","Dhrs3 only","Aldh1a1 only","Both"))
p4a<-ggplot(xy,aes(umap_1,umap_2,colour=state))+geom_point(size=.38)+scale_color_manual(values=setNames(c("#5b6474","#087c91","#2061a0","#c39120","#78983c","#956ca6","#dc9b60","#c75237"),sort(unique(xy$state))),breaks=c("End bud","Cldn10+ End bud","Bpifa2+ End bud","Smgc+ End bud","Bpifa2+ Proacinar","Smgc+ Proacinar","Krt19+ duct","Basal duct"))+guides(colour=guide_legend(ncol=2,override.aes=list(size=2)))+labs(x="UMAP 1",y="UMAP 2",colour=NULL,title="Developmental epithelial states",subtitle="E14: 2,192   |   E16: 484   |   P1: 2,552 cells")+theme(legend.position="right",axis.text=element_blank(),axis.line=element_line(linewidth=.25))
p4c<-ggplot(cc,aes(group,100*k/n,fill=pattern))+geom_col(width=.66,colour="white",linewidth=.12)+geom_text(data=c4,aes(group,106,label=sprintf("%d/%s (%.1f%%)",both,format(n,big.mark=",",trim=TRUE),100*both/n)),inherit.aes=FALSE,size=2.45)+scale_fill_manual(NULL,values=setNames(c("#e0e3e6","#92c1ce","#b696bd","#674278"),c("Neither","Dhrs3 only","Aldh1a1 only","Both")),breaks=rev(levels(cc$pattern)))+scale_y_continuous(breaks=c(0,25,50,75,100),limits=c(0,114))+labs(x=NULL,y="Cells (%)",title="Aldh1a1 / Dhrs3 co-detection")
savefig(p4a/dot(t4,"Retinoid-handling and signaling genes")/p4c+plot_layout(heights=c(1,1.14,.85)),"Fig_4_Developmental_Atlas",196)
id<-list("Epithelial identity"=c("Krt14","Krt7","Krt19","Krt5","Trp63","Cldn10","Aqp5","Bhlha15","Bpifa2","Smgc"),"TGF-beta / p38 context"=c("Tgfbr1","Tgfbr2","Mapk14","Mapk11","Atf2"))
t2<-summary_expr(o,g,id);write.csv(t2,file.path(d,"FigS2A_dotplot.csv"),row.names=FALSE)
a<-readRDS(file.path(Sys.getenv("FCDB_DATA_DIR", unset="data"),"Embryonic SMG Integrated.rds"))
m<-a[[]]
epi<-c("Myoepithelial","Smgc+ End bud","Krt19+ duct","Basal duct","Bpifa2+ End bud","Proliferative End bud","Proliferative Myoepithelial","Proliferative Basal duct","End bud","Cldn10+ End bud","Proliferative Krt19+ duct")
anchor<-rownames(m)[m$stage=="E16"&m$subpopulations%in%epi];stopifnot(length(anchor)==841L)
gs<-c("E14 End bud","E14 cycling end bud","E14 Cldn10+","E16 Smgc+","E16 Bpifa2+","E16 myoepithelial")
states<-c("E14 End bud","E14 Proliferative End bud","E14 Cldn10+ End bud","E16 Smgc+ End bud","E16 Bpifa2+ End bud","E16 Myoepithelial")
v<-gs[match(paste(m$stage,m$subpopulations),states)]
aa<-CreateSeuratObject(LayerData(a,assay="RNA",layer="counts")[,unique(c(rownames(m)[!is.na(v)],anchor)),drop=FALSE])
aa<-NormalizeData(aa,normalization.method="LogNormalize",scale.factor=1e4,verbose=FALSE)
ga<-setgroups(aa,v[match(colnames(aa),rownames(m))],gs)
tar<-as.matrix(LayerData(aa,assay="RNA",layer="data")[unlist(side[1:2]),,drop=FALSE])
ref<-tar[,anchor,drop=FALSE];sig<-apply(ref,1,sd);stopifnot(all(sig>0))
z<-sweep(sweep(tar,1,rowMeans(ref),"-"),1,sig,"/")
e14<-names(ga)[ga%in%gs[1:3]]
contrast<-data.frame(cell=e14,state=factor(ga[e14],levels=gs[1:3]),score=colMeans(z[1:7,e14,drop=FALSE])-colMeans(z[8:15,e14,drop=FALSE]))
stopifnot(all(as.integer(table(contrast$state))==c(1386,505,363)))
write.csv(contrast,file.path(d,"FigS2B_cell_scores.csv"),row.names=FALSE)
p2b<-ggplot(contrast,aes(state,score,fill=state))+geom_hline(yintercept=0,linetype=2,colour="#5a626a",linewidth=.3)+geom_violin(trim=TRUE,linewidth=0)+stat_summary(fun=median,fun.min=function(z)quantile(z,.25),fun.max=function(z)quantile(z,.75),geom="pointrange",size=.25)+scale_fill_manual(values=c("#a7bb87","#809d8f","#ead182"),guide="none")+scale_x_discrete(labels=c("End bud\n(n=1,386)","Cycling\n(n=505)","Cldn10+\n(n=363)"))+labs(x=NULL,y="Module contrast (z-score)",title="E14 program contrast")+theme(axis.line.y=element_line(linewidth=.25),axis.text.x=element_text(size=6.8))
t2c<-summary_expr(aa,ga,side);t2c$block<-factor(ifelse(grepl("^E14",t2c$group),"E14","E16"),levels=c("E14","E16"));write.csv(t2c,file.path(d,"FigS2C_dotplot.csv"),row.names=FALSE)
p2c<-dot(t2c,"Published marker programs",TRUE,TRUE)+theme(axis.text.x=element_text(angle=70,hjust=1,size=6,face="italic"),axis.text.y=element_text(size=6.25),legend.box="vertical")
savefig(dot(t2,"Identity and receptor context",TRUE)/(p2b+p2c+plot_layout(widths=c(.36,.64)))+plot_layout(heights=c(.88,1)),"Fig_S2_Developmental_Context",145)
