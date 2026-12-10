suppressPackageStartupMessages({library(hdf5r);library(Matrix)})
f<-H5File$new(file.path(Sys.getenv("FCDB_DATA_DIR", unset="data"),"cSGO-Epithelial.h5ad"), mode="r")
get_col<-function(obj){
 if(inherits(obj,"H5D")) return(obj$read())
 if(all(c("codes","categories") %in% names(obj))){c<-obj[["codes"]]$read();l<-obj[["categories"]]$read();return(ifelse(c>=0,l[ifelse(c>=0,c+1L,1L)],NA))}
 if(all(c("values","mask") %in% names(obj))){z<-obj[["values"]]$read();z[as.logical(obj[["mask"]]$read())]<-NA;return(z)}
 stop("Unsupported metadata column")
}
read_df<-function(g){
 h<-h5attr(g,"_index"); fields<-setdiff(names(g),h)
 dd<-as.data.frame(setNames(lapply(fields,function(k)get_col(g[[k]])),fields),check.names=FALSE)
 rownames(dd)<-as.character(get_col(g[[h]])); dd
}
obs<-read_df(f[["obs"]]);print(dim(obs)); print(names(obs))
for(n in names(obs)) if(length(unique(obs[[n]]))<=100L){cat("\n",n,"\n"); print(sort(table(obs[[n]],useNA="ifany"),decreasing=TRUE))}
write.csv(obs,"work/csgo_obs.csv")
for(k in c("X","raw/X","layers/counts","layers/raw_counts","obsm","var","raw/var")) if(f$exists(k)){
 o<-f[[k]];cat(k,class(o), "\n");print(h5attr_names(o));if(inherits(o,"H5Group"))print(names(o))
 if(inherits(o,"H5Group")&&"data"%in%names(o)) {
  h<-o[["data"]];n<-h$dims; idx<-unique(round(seq(1,n,length.out=min(50000,n))))
  x<-h$read(args=list(idx)); cat("noninteger sample:",sum(x!=round(x)),"range:",range(x),"sample n:",length(x),"\n")
  if("shape"%in%h5attr_names(o))print(h5attr(o,"shape"))
 }
}
f$close_all()
