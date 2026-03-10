#!/bin/Rscript

### Script to merge the chunks from the batch adjustment ("3.methylation_adjust.chunked.R")

library(data.table)

inoutdir<-"/path/to/analysis/reports/"

nchunks<-5

d<-NULL
for( chunk in 1:nchunks ){
    ds<-fread(paste0(inoutdir,"B.adjusted.regression.saliva.",chunk,".txt"),header=T)
    db<-fread(paste0(inoutdir,"B.adjusted.regression.blood.",chunk,".txt"),header=T)

    ### Check if the last column is empty, and if so, remove it
    if( length( grep("V",colnames(ds)) >0 ) ){
        check.col<-colnames(ds)[grep("V",colnames(ds))]
        if( all(is.na(ds[,..check.col])) ) {
            ds<-ds[,-(..check.col)]
        } else {
            cat("ds missing some column names that are NOT empty.\nExiting now.\n")
        }
    }
    
    if( length( grep("V",colnames(db)) >0 ) ){
        check.col<-colnames(db)[grep("V",colnames(db))]
        if( all(is.na(db[,..check.col])) ) {
            db<-db[,-(..check.col)]
        } else {
            cat("db missing some column names that are NOT empty.\nExiting now.\n")
        }
    }

    ### MERGE THE BLOOD AND SALIVA SAMPLES
    if( all(ds[,1]==db[,1]) ) {
        d.tmp<-cbind(db,ds[,-1])
    }else{
        d.tmp<-merge(ds,db)
    }
    if(is.null(d)) {
        d<-rbind(d,d.tmp)
    } else {
        if(all( colnames(d) == colnames(d.tmp) )) {
            d<-rbind(d,d.tmp)
        } else {
            cat("Colnames of d & d.tmp DO NOT MATCH.\n")
            cat("chunk:",chunk,"Exiting now.\n",date(),"\n")
            quit(save='no')
        }
    }

    cat("Completed chunk",chunk,"\n")
}
cat("Completed merging.\n",date(),"\n")

library(data.table)
fwrite(d,paste0(inoutdir,"B.adjusted.platebatches.txt"),quote=F,sep="\t",row.names=F,col.names=T)