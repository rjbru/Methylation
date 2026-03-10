#!/usr/bin/Rscript
### Script to get cell count proportions out of the methylation data from Catslife
### See SALIVA RESOURCE https://bioconductor.org/packages/release/data/experiment/vignettes/BeadSorted.Saliva.EPIC/inst/doc/BeadSorted.Saliva.EPIC.html
### See blood resources in wateRmelon package

### Residualization of Beta values done on linux server through SLURM to parallelize each part or chunk. Example using 5 chunks:
# Rscript 3.methylation_cellcounts.chunked.R \
	# --nparts 5 \
	# --part $1

### Following this step, the individual chunks were merged into a single file: B.residualized.txt

suppressMessages(library("optparse"))
cat("Beginning analyses\n",date(),"\n\n")

# setting options
option_list = list(
  make_option("--nparts", action="store", default=5, type='numeric',
              help="how many parts to chunk?"),
  make_option("--part", action="store", default=NA, type='numeric',
              help="the chunk being run")
)
opt = parse_args(OptionParser(option_list=option_list))
print(str(opt))

## if (!require("BiocManager", quietly = TRUE))
##     BiocManager::install(version = "3.18")
## BiocManager::install("ExperimentHub")
suppressMessages(library("minfi"))
suppressMessages(library("wateRmelon"))
suppressMessages(library("EpiDISH"))
suppressMessages(library("FlowSorted.Blood.EPIC"))
suppressMessages(library("BeadSorted.Saliva.EPIC"))
suppressMessages(library(ExperimentHub))
suppressMessages(library(ewastools))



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
cat("Has the ID key information been added to the Sample names, without sorting the sample names?\n",file=stdout())
cat(all(dasen.IDs[,1]==IDs[,1]),"\n",file=stdout())
if(all(dasen.IDs[,1]!=IDs[,1])) {
    cat("IDs don't match!!!\n",file=stderr())
    quit(save='no')
}

########################################################################################################
### ESTIMATE CELL TYPE PROPORTIONS FOR BLOOD AND SALIVA SEPARATELY 
########################################################################################################
cat("\nStarting Cell Type Proportion Estimation\n",date(),"\n")

saliva.samp<-which(IDs$DNA_Source == "Saliva")
blood.samp<-which(IDs[,'DNA_Source'] == "Buffy Coat" | IDs[,'DNA_Source'] == "PBMC")

b.blood<-dasen.values$b[,blood.samp]
b.saliva<-dasen.values$b[,saliva.samp]
m.blood<-dasen.values$M[,blood.samp]
m.saliva<-dasen.values$M[,saliva.samp]

### estimate cell proportions
library("EpiDISH")
data(centEpiFibIC.m)
data(centDHSbloodDMC.m)
cellprop.blood<-epidish(b.blood,as.matrix(centDHSbloodDMC.m),method="RPC")
cellprop.saliva = estimateLC(b.saliva,ref="salivaEPIC",constrain=TRUE)

cp.b<-cbind(as.character(colnames(b.blood)),cellprop.blood$estF);colnames(cp.b)[1]<-"Sample_Group"
cp.s<-cbind(as.character(colnames(b.saliva)),cellprop.saliva);colnames(cp.s)[1]<-"Sample_Group"

cp.all<-merge(cp.b,cp.s,all=T)
cp.IDs<-merge(cp.all,IDs)
write.table(cp.IDs,file=paste0(report.dir,"/cell_proportions.blood.saliva.txt"),row.names=F,col.names=T,sep="\t",quote=F)
cat("Completed Cell Type Proportion Estimation\n",date(),"\n\n")
 

########################################################################################################
### Residualize Beta values on cell type proportions, for saliva & blood separately
########################################################################################################
### This step done for each chunk separately
cat("Residualizing B values\n")
MBmat.blood<-b.blood
MBmat.saliva<-b.saliva       
    
cat("\nStarting B-value residualization\n",date(),"\n\n")
cat("Check if all the rownames (cpg sites) match between the M data frames for blood and saliva:\n")
if(all(rownames(MBmat.blood)==rownames(MBmat.saliva))){
	test.sites<-row.names(MBmat.blood)
    cat("TRUE\n")
}else{
    cat("**** ROWNAMES DO NOT MATCH\nQUITTING NOW",date(),"\n")
    quit(save="no")
}

### Set up start and end CpGs for this chunk:
ntests<-length(test.sites)
tstart<-(opt$part-1)*floor(ntests/opt$nparts)+1
tend<-opt$part*floor(ntests/opt$nparts)
if(opt$part==opt$nparts) tend<-ntests
cat("Starting residualization for\nchunk\tstart\tend\n")
cat(opt$part,"\t",tstart,"\t",tend,"\n")

### Adjust blood samples using monocytes as base
cat("CpG",colnames(MBmat.blood),sep="\t","\n",file=paste0(report.dir,"/B.residualized.blood.",opt$part,".txt"))
for(i in tstart:tend){
    fit<-lm(MBmat.blood[i,]~cellprop.blood$estF[,'B'] + cellprop.blood$estF[,'NK'] + cellprop.blood$estF[,'CD4T'] + cellprop.blood$estF[,'CD8T'] + cellprop.blood$estF[,'Eosino'] + cellprop.blood$estF[,'Neutro'] )
    resid.blood<-c(test.sites[i],fit$resid+coef(fit)[1])
    cat(resid.blood,sep="\t","\n",file=paste0(report.dir,"/B.residualized.blood.",opt$part,".txt"),append=TRUE)
}
cat("Done with blood adjustment. Starting saliva sample adjustment\n",date(),"\n")
    
### Adjust saliva samples by epithelial cell proportion:
cat("CpG",colnames(MBmat.saliva),sep="\t","\n",file=paste0(report.dir,"/B.residualized.saliva.",opt$part,".txt"))
for(i in tstart:tend){
    fit<-lm(MBmat.saliva[i,]~cellprop.saliva$Epithelial.cells)
    resid.saliva<-c(test.sites[i],fit$resid+coef(fit)[1])
    cat(resid.saliva,sep="\t","\n",file=paste0(report.dir,"/B.residualized.saliva.",opt$part,".txt"),append=TRUE)
}
cat("Completed chunk",opt$part,"of",opt$nparts,"of B residualization\n",date(),"\n") 



########################################################################################################
### Adjust for batches
########################################################################################################
for(tissue in c("blood", "saliva")){
	d<-read.table(paste0(report.dir,"/",opt$MorB,".residualized.",tissue,".",opt$part,".txt"),header=T)

	rownames(d)<-d[,1] ### Making rownames the CpG names from the first column, then removing that column
	d<-d[,-1]
	cat("Completed reading in data\n",date(),"\n")
	
	d.IDs<-as.matrix(colnames(d),ncol=1);colnames(d.IDs)<-"Sample_Group"
	d.IDs<-gsub("X20","20",d.IDs)
	IDs<-merge(d.IDs,targetscsv,sort=FALSE)
	cat("Has the ID key information been added to the Sample names, without sorting the sample names?\n",file=stdout())
	cat(all(d.IDs[,1]==IDs[,1]),"\n",file=stdout())
	if(any(d.IDs[,1]!=IDs[,1])) {
	    cat("IDs don't match!!!\n",file=stderr())
	    quit(save='no')
	}
	
	all(gsub("X20","20",colnames(d))==IDs[,1])
	
	
	cat("CpG",colnames(d),sep="\t","\n",file=paste0(report.dir,"/B.adjusted.regression.",tissue,".",opt$part,".txt"))
	
	for(cpg in 1:nrow(d)){
		CpG=rownames(d)[cpg]
	    fit<-lm(as.numeric(d[cpg,])~IDs$Sample_Plate)
	    cpgAdj<-c(CpG,resid(fit)+coef(fit)[1])
	    cat(cpgAdj,sep="\t","\n",file=paste0(report.dir,"/B.adjusted.regression.",tissue,".",opt$part,".txt"),append=TRUE)
	}
}
cat("Completed analyses\n",date(),"\n\n")
