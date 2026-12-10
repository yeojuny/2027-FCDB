suppressPackageStartupMessages({library(hdf5r);library(Matrix);library(Seurat);library(ggplot2);library(patchwork)})
txt<-readLines("scripts/01_polish_Fig4_S2.R");eval(parse(text=txt[seq_len(grep("^xy<-",txt)[1]-1)]))
h<-H5File$new(file.path(Sys.getenv("FCDB_DATA_DIR", unset="data"),"cSGO-Epithelial.h5ad"),mode="r")
col_h5<-function(obj){
 if(inherits(obj,"H5D"))return(obj$read())
 a<-obj[["codes"]]$read(); b<-obj[["categories"]]$read()
 ifelse(a>=0,b[ifelse(a>=0,a+1L,1L)],NA)
}
ob<-h[["obs"]]; cid<-as.character(col_h5(ob[[h5attr(ob,"_index")]]))
get<-function(x)col_h5(ob[[x]])
state<-as.character(get("cell_type_v1"));sample<-as.character(get("sample"))
levels_found<-sort(unique(sample));stopifnot(identical(levels_found,sort(c("M-G-","M-G+","M+G-"))))
print(with(data.frame(sample,state),table(sample,state)))
lots<-c("M-G-"="nSGO without added growth factors","M-G+"="nSGO with added growth factors","M+G-"="untreated chimeric SGO","M+G-D+"="dexamethasone-treated chimeric SGO")
all<-as.data.frame(table(factor(sample,levels=names(lots)),state));names(all)<-c("sample","state","n");all$condition<-unname(lots[as.character(all$sample)]);all$retained<-all$sample=="M-G-"
write.csv(all,"tables/FigS3_condition_cluster_counts.csv",row.names=FALSE)
i<-which(sample=="M-G-");stopifnot(length(i)>0L,!anyNA(state[i]),!any(grepl("Fibroblast|Endothelial|Mural|Immune|Glia|Neuron",state[i],ignore.case=TRUE)))
g<-h[["layers/counts"]];vg<-h[["var"]];features<-as.character(col_h5(vg[[h5attr(vg,"_index")]]));dims<-h5attr(g,"shape")
stopifnot(as.character(h5attr(g,"encoding-type"))=="csr_matrix",all(dims==c(length(cid),length(features))))
ptr<-g[["indptr"]]$read();s<-min(i);e<-max(i); lo<-ptr[s]; hi<-ptr[e+1L]
nzidx<-seq.int(lo+1L,hi)
dat<-g[["data"]]$read(args=list(nzidx)); ind<-g[["indices"]]$read(args=list(nzidx))
stopifnot(all(is.finite(dat)&dat>=0&dat==round(dat)),!anyDuplicated(cid),!anyDuplicated(features))
z<-new("dgCMatrix",i=as.integer(ind),p=as.integer(ptr[s:(e+1L)]-lo),x=as.double(dat),Dim=as.integer(c(length(features),e-s+1L)),Dimnames=list(features,cid[s:e]))
z<-z[,i-s+1L,drop=FALSE];stopifnot(all(colSums(z)>0))
um<-h[["obsm/X_umap"]]$read(); if(nrow(um)==2L)um<-t(um)
stopifnot(nrow(um)==length(cid),ncol(um)==2L)
h$close_all()
o<-CreateSeuratObject(z,meta.data=data.frame(author_state=state[i],sample=sample[i],row.names=cid[i]))
o<-NormalizeData(o,normalization.method="LogNormalize",scale.factor=1e4,verbose=FALSE)
lev<-c("Proacinar","Acinar","Mature Acinar","Intercalated Duct","Krt19+ Duct","Striated Duct","Basal Duct","Keratinized Duct","Squamous","Cycling","Myoepithelial")
lev<-unique(c(intersect(lev,state[i]),sort(unique(state[i]))))
grp<-setNames(factor(state[i],levels=lev),cid[i])
ns<-table(grp); print(ns)
write.csv(data.frame(state=names(ns),n=as.integer(ns)),"tables/FigS3A_control_state_counts.csv",row.names=FALSE)
xy<-data.frame(umap_1=um[i,1],umap_2=um[i,2],group=grp,cell=cid[i]);write.csv(xy,"tables/FigS3A_control_author_UMAP.csv",row.names=FALSE)
labs_grp<-setNames(paste0(names(ns)," (",format(as.integer(ns),big.mark=",",trim=TRUE),")"),names(ns))
pal<-setNames(c("#c75237","#d58d5b","#ac734c","#6979a9","#208bac","#40867a","#775e81","#a28356","#abab69","#6789a6","#2b6c50")[seq_along(lev)],lev)
a<-ggplot(xy,aes(umap_1,umap_2,colour=group))+geom_point(size=.5)+scale_colour_manual(values=pal,labels=labs_grp)+guides(colour=guide_legend(ncol=1,override.aes=list(size=1.9)))+labs(x="UMAP 1",y="UMAP 2",colour=NULL,title="P1-derived organoid epithelial states",subtitle=sprintf("Unperturbed baseline organoid epithelium (%s cells)",format(length(i),big.mark=",")))+theme(legend.position="right",axis.line=element_line(linewidth=.25),axis.text=element_blank())
suppressPackageStartupMessages(library(CellChat))
future::plan(future::sequential)
major <- c("Proacinar","Intercalated Duct","Striated Duct","Basal Duct","Keratinized Duct","Myoepithelial")
stopifnot(sum(ns)==4522L,all(unname(ns[major])==c(577,470,588,2534,127,142)),sum(ns[major])==4438L)
ga<-droplevels(grp[grp %in% major])
stopifnot(identical(levels(ga),major))
x<-LayerData(o,assay="RNA",layer="data")[,names(ga),drop=FALSE]
db<-CellChatDB.mouse
db$interaction<-subset(db$interaction,pathway_name=="TGFb")
stopifnot(nrow(db$interaction)>0)
target<-rownames(subset(db$interaction,ligand=="Tgfb2" & receptor=="TGFbR1_R2"))
if(length(target)!=1L) {print(db$interaction[,c("ligand","receptor")]);stop("Target interaction not uniquely identified")}
print(db$interaction[target,c("ligand","receptor","pathway_name","co_A_receptor","co_I_receptor")]);print(db$complex["TGFbR1_R2",,drop=FALSE])
ch<-createCellChat(object=x,meta=data.frame(state=ga,row.names=names(ga)),group.by="state")
ch@DB<-db
ch<-subsetData(ch)
lr<-ch@DB$interaction
subunits<-function(s){
 if(s %in% rownames(ch@DB$complex)) {v<-as.character(unlist(ch@DB$complex[s,,drop=FALSE],use.names=FALSE));v[!is.na(v)&v!=""]}
 else s
}
lr<-lr[vapply(seq_len(nrow(lr)),function(j)all(c(subunits(lr$ligand[j]),subunits(lr$receptor[j])) %in% rownames(ch@data.signaling)),logical(1)),,drop=FALSE]
stopifnot(target %in% rownames(lr), setequal(subunits("TGFbR1_R2"),c("Tgfbr1","Tgfbr2")))
# Candidate pathway is a priori; do not eliminate its prespecified edge with
# a separate variable-expression screen before CellChat scores it.
ch@LR$LRsig<-lr
cat("Tested curated TGFb pairs:",nrow(lr),"\n")
do_model<-function(type) {
 m<-computeCommunProb(ch,type=type,trim=0.1,raw.use=TRUE,population.size=FALSE,nboot=500,seed.use=42)
 m<-filterCommunication(m,min.cells=25)
 m<-tryCatch(computeCommunProbPathway(m,thresh=.05),error=function(e) {
  # CellChat 2.2.0.9001 simplifies the one-pathway array before aperm.
  # Preserve its own threshold and sum over the original inferred pairs.
  stopifnot(identical(unique(lr$pathway_name),"TGFb"),grepl("perm.*wrong length",conditionMessage(e)))
  p<-m@net$prob; p[m@net$pval>.05]<-0
  z<-apply(p,c(1,2),sum)
  m@netP$pathways<-"TGFb"
  m@netP$prob<-array(z,dim=c(dim(z),1),dimnames=c(dimnames(z),list("TGFb")))
  m@net$LRs<-dimnames(p)[[3]][apply(p,3,sum)!=0]
  message("Single-pathway CellChat dimension fallback: same P <= 0.05 and sum")
  m
 })
 P<-m@net$prob; Q<-m@net$pval
 t<-as.data.frame.table(P,responseName="probability",stringsAsFactors=FALSE)
 names(t)[1:3]<-c("sender","receiver","interaction")
 t$p_permutation<-as.vector(Q)
 t$q_BH_within_model<-p.adjust(ifelse(t$probability>0,(500*t$p_permutation+1)/501,1),"BH")
 t$passes_p_lt_0.05<-t$p_permutation<.05 & t$probability>0
 t$model<-type
 t$sender_n<-as.integer(ns[t$sender]);t$receiver_n<-as.integer(ns[t$receiver])
 t$ligand<-lr[t$interaction,"ligand"]; t$receptor_complex<-lr[t$interaction,"receptor"]
 e<-P[,,target]
 # Weighted out/in-strength are directed sender/receiver centralities.
 s<-e; s[Q[,,target]>=.05]<-0
 pe<-m@netP$prob
 pf<-if(length(pe)&&"TGFb" %in% dimnames(pe)[[3]]) pe[,,"TGFb"] else e*0
 roles<-data.frame(state=rownames(e),n=as.integer(ns[rownames(e)]),model=type,
  pair_out_all=rowSums(e),pair_in_all=colSums(e),pair_out_p_lt_0.05=rowSums(s),pair_in_p_lt_0.05=colSums(s),
  pathway_out_p_le_0.05=rowSums(pf),pathway_in_p_le_0.05=colSums(pf))
 cat("\n",type,": exact Tgfb2 pair (all directed combinations)\n")
 print(t[t$interaction==target,],row.names=FALSE,digits=10)
 cat("Weighted sender/receiver centralities\n"); print(roles,row.names=FALSE,digits=10)
 list(edges=t,roles=roles)
}
models<-lapply(c("triMean","truncatedMean"),do_model)
edges<-do.call(rbind,lapply(models,`[[`,"edges")); roles<-do.call(rbind,lapply(models,`[[`,"roles"))
write.csv(edges,"tables/Table_S_Organoid_CellChat_TGFb.csv",row.names=FALSE)
write.csv(roles,"tables/Table_S_Organoid_CellChat_TGFb_Centrality.csv",row.names=FALSE)
writeLines(capture.output(sessionInfo(),packageDescription("CellChat")[c("Version","RemoteSha")]),"logs/sessionInfo_CellChat.txt")
keep<-data.frame(state=major,n=as.integer(ns[major]))
kfun<-function(k){q<-z[,names(ga)[ga==k],drop=FALSE]>0; a<-as.logical(q["Aldh1a1",]); d<-as.logical(q["Dhrs3",]); r1<-as.logical(q["Tgfbr1",]);r2<-as.logical(q["Tgfbr2",]);data.frame(state=k,n=ncol(q),both=sum(a&d),aldh_only=sum(a&!d),dhrs_only=sum(!a&d),neither=sum(!a&!d),Tgfb2=sum(q["Tgfb2",]),Tgfbr1=sum(r1),Tgfbr2=sum(r2),both_receptor_subunits=sum(r1&r2),Smgc=sum(q["Smgc",]))}
ct<-do.call(rbind,lapply(major,kfun));print(ct,row.names=FALSE)
stopifnot(ct$both[1]==183L,ct$Tgfbr1[1]==349L,ct$Smgc[1]==577L,rowSums(ct[,3:6])==ct$n)
write.csv(ct,"tables/Table_S_Organoid_Codetection.csv",row.names=FALSE)

short<-setNames(c("Proacinar","Intercalated","Striated","Basal","Keratinized","Myoepithelial"),major)
a <- a+coord_fixed()+labs(title="Organoid epithelial states",subtitle="Unperturbed organoid epithelium, 4,522 cells")+guides(colour=guide_legend(ncol=2,byrow=TRUE,override.aes=list(size=1.7)))+theme(legend.position="bottom",legend.text=element_text(size=6.5),legend.key.height=unit(2.8,"mm"),legend.key.width=unit(3.0,"mm"),plot.subtitle=element_text(size=7))
genes<-list(Lineage=c("Smgc","Bpifa2","Aqp5","Krt7","Krt19","Krt5","Trp63"),"Retinoid / TGF-β2"=c("Aldh1a1","Dhrs3","Tgfb2","Tgfbr1","Tgfbr2"))
tb<-summary_expr(o,ga,genes)
write.csv(tb,"tables/FigS3B_organoid_dotplot.csv",row.names=FALSE)
pB<-dot(tb,"Identity and signaling transcripts",TRUE)+scale_y_discrete(labels=short)+guides(fill=guide_colourbar(order=1,barwidth=unit(23,"mm"),barheight=unit(2.4,"mm")))+theme(legend.title=element_text(size=7),legend.text=element_text(size=7),axis.text.x=element_text(angle=65,hjust=1,size=7),axis.text.y=element_text(size=7),legend.box="vertical",legend.spacing.y=unit(0.5,"mm"),panel.spacing=unit(1.6,"mm"),strip.text=element_text(size=7))
ct$state<-factor(ct$state,levels=major)
cc<-reshape(ct[,c("state","n","both","aldh_only","dhrs_only","neither")],varying=list(c("both","aldh_only","dhrs_only","neither")),times=c("Both","Aldh1a1 only","Dhrs3 only","Neither"),idvar="state",v.names="k",timevar="pattern",direction="long")
cc$pattern<-factor(cc$pattern,levels=c("Neither","Dhrs3 only","Aldh1a1 only","Both"))
pC<-ggplot(cc,aes(state,100*k/n,fill=pattern))+geom_col(width=.66,colour="white",linewidth=.12)+
 geom_text(data=ct,aes(state,106,label=sprintf("%s/%s\n%.1f%%",formatC(both,big.mark=",",format="d"),formatC(n,big.mark=",",format="d"),100*both/n)),inherit.aes=FALSE,size=2.0,lineheight=.93)+
 scale_fill_manual(NULL,values=setNames(c("#e0e3e6","#92c1ce","#b696bd","#674278"),levels(cc$pattern)),breaks=rev(levels(cc$pattern)))+
 scale_x_discrete(labels=short)+scale_y_continuous(breaks=c(0,25,50,75,100),limits=c(0,115))+
 labs(x=NULL,y="Cells (%)",title=expression(italic(Aldh1a1)~"/"~italic(Dhrs3)~"co-detection"))+
 guides(fill=guide_legend(nrow=2,byrow=TRUE))+
 theme(axis.text.x=element_text(angle=46,hjust=1,size=7),legend.key.width=unit(3,"mm"),legend.text=element_text(size=7))
# Use primary triMean whenever it gives nonzero scores. Otherwise explicitly
# label the sensitivity result, and preserve the null primary in the table.
model_plot<-if(any(with(edges,interaction==target & model=="triMean" & probability>0)))"triMean" else "truncatedMean"
edge<-subset(edges,interaction==target & model==model_plot)
edge$y<-match(edge$sender,rev(major));edge$x<-match(edge$receiver,major)
bar<-subset(roles,model==model_plot)
bar$x<-match(bar$state,major)
bar$h<-bar$pair_in_p_lt_0.05/max(c(bar$pair_in_p_lt_0.05,.Machine$double.eps))
pD<-ggplot(edge,aes(x,y))+geom_tile(aes(fill=1000*probability),width=.99,height=.99,linewidth=.4,colour="white")+
 geom_point(data=subset(edge,passes_p_lt_0.05),shape=21,fill="white",colour="#31323b",stroke=.2,size=1.25)+
 geom_segment(data=bar,aes(x=x,xend=x,y=6.76,yend=6.76+.9*h),inherit.aes=FALSE,colour="#583274",linewidth=1.8,lineend="butt")+
 scale_fill_gradient(low="#f2f0f4",high="#583274",name="CellChat score × 10³")+
 scale_x_continuous(breaks=1:6,labels=unname(short),limits=c(.5,6.5),expand=c(0,0))+
 scale_y_continuous(breaks=c(1:6,7.10),labels=c(rev(unname(short)),"Incoming"),limits=c(.5,7.85),expand=c(0,0))+
 guides(fill=guide_colourbar(barwidth=unit(22,"mm"),barheight=unit(2.5,"mm")))+
 labs(x="Receiver",y="Sender",title=expression(italic(Tgfb2)~"to"~italic(Tgfbr1/Tgfbr2)),subtitle=paste0("CellChat prediction (",if(model_plot=="triMean")"trimean" else "10% trimmed mean","); dot: P < 0.05"))+
 theme(axis.text.x=element_text(angle=46,hjust=1,size=7),axis.text.y=element_text(size=7),plot.subtitle=element_text(size=6.5),legend.text=element_text(size=7))
savefig(a+pB+pC+pD+plot_layout(ncol=2,widths=c(1,1),heights=c(1,1.02)),"Fig_S3_Organoid_Epithelial_Context",165)
