### Script to run PCA on a random subset of CpG sites
cat("Beginning analyses\n",date(),"\n\n")
suppressMessages(library("minfi"))


########################################################################################################
### Set up directory paths:
########################################################################################################
dataDirectory <-"/path/to/directory/"
sample.annotation <- file.path(dataDirectory,"sample_sheet_ids.csv")

analysis.dir <- "/path/to/analysis"
report.dir <- file.path(analysis.dir, "reports")
system(paste0("mkdir -p ",report.dir)) # Directory where the analysis files should be written to


########################################################################################################
### Sample annotations
########################################################################################################
targetscsv<-read.csv(sample.annotation)
targets<-read.metharray.sheet(dataDirectory)
targets<-targets[,c("Sample_Group","DNA_Source","Array")]
IDkey<-read.csv("data/ID_Key.csv",header=T)
IDkey<-merge(IDkey,targets,all=T)



########################################################################################################
###  LOAD IN DATA (DASEN-NORMALIZED DATA)
########################################################################################################
load(file=paste0(analysis.dir,"/dasen_betas.RDat"),verbose=T)
cat("Done loading dasen values\n",date(),"\n")

dasen.IDs<-as.matrix(colnames(dasen.values$b),ncol=1);colnames(dasen.IDs)<-"Sample_Group"
IDs<-merge(dasen.IDs,IDkey,sort=FALSE)
cat("Has the ID key information been added to the Sample names, without sorting the sample names?\n")
cat(all(dasen.IDs[,1]==IDs[,1]),"\n")



########################################################################################################
###  RUN PCA
########################################################################################################
if(sites.sample) {
    ncpg<-5000
    keep.cpg<-sample(rownames(dasen.values$M),ncpg,replace=T)
    Mpca<-t(data.frame(dasen.values$M[keep.cpg,]))
}else{
    Mpca<-t(data.frame(dasen.values$M))
}
Mpca.s<-apply(Mpca,2,scale)
Mpca<-Mpca.s[which(IDs[,'DNA_Source'] == "Buffy Coat" | IDs[,'DNA_Source'] == "PBMC"| IDs[,'DNA_Source'] == "Saliva"),]
colpch<-as.factor(IDs$DNA_Source[which(IDs[,'DNA_Source'] == "Buffy Coat" | IDs[,'DNA_Source'] == "PBMC" | IDs[,'DNA_Source'] == "Saliva")])
save(Mpca,file="testMpca.RDat")

cat("Starting PCA\n",date(),"\n")

pca<-prcomp(Mpca,scale.=FALSE,rank.=10)
save(pca,file=paste0(report.dir,"/dasen_Mpca_pca.RDat"))
pdf(paste0(report.dir,"/PCA_plots.pdf"),height=10,width=10)
par(mfrow=c(3,3),mar=c(4,4,1,1),mgp=c(1.75,.75,0))
    plot(summary(pca)$importance[2,1:10],ylim=c(0,1),type='b',ylab="Proportion of variance explained")
    points(summary(pca)$importance[3,1:10],col=2,type='b')
    legend("right",legend=c("Per axis","Cumulative"),title="Variance Explained",bty='n',col=1:2,pch=1:2)
    plot(pca$x[,1],pca$x[,2],col=colpch,pch=as.numeric(colpch),xlab="PC 1",ylab="PC 2")
    legend("topleft",legend=c("Buffy Coat","PBMC","Saliva"),title="Tissue",bty='n',col=1:3,pch=1:3)
    ## plot(scale(pca$x[,1]),scale(pca$x[,2]),col=as.factor(IDs$DNA_Source[which(IDs[,'DNA_Source'] == "Buffy Coat" | IDs[,'DNA_Source'] == "PBMC" | IDs[,'DNA_Source'] == "Saliva")]))
    plot(pca$x[,1],pca$x[,3],col=colpch,pch=as.numeric(colpch),xlab="PC 1",ylab="PC 3")
    plot(pca$x[,1],pca$x[,4],col=colpch,pch=as.numeric(colpch),xlab="PC 1",ylab="PC 4")
    plot(pca$x[,2],pca$x[,3],col=colpch,pch=as.numeric(colpch),xlab="PC 2",ylab="PC 3")
    plot(pca$x[,3],pca$x[,4],col=colpch,pch=as.numeric(colpch),xlab="PC 3",ylab="PC 4")
    plot(pca$x[,4],pca$x[,5],col=colpch,pch=as.numeric(colpch),xlab="PC 4",ylab="PC 5")
    plot(pca$x[,5],pca$x[,6],col=colpch,pch=as.numeric(colpch),xlab="PC 5",ylab="PC 6")
    plot(pca$x[,6],pca$x[,7],col=colpch,pch=as.numeric(colpch),xlab="PC 6",ylab="PC 7")
    plot(pca$x[,7],pca$x[,8],col=colpch,pch=as.numeric(colpch),xlab="PC 7",ylab="PC 8")
dev.off()

cat("Completed PCA\n",date(),"\n\n")
quit(save='no')
