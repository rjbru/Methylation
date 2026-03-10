### Script to QC and process CATSLife Methylation data
### following https://nbis-workshop-epigenomics.readthedocs.io/en/latest/content/tutorials/methylation_tutorials.html
### also uses https://www.bioconductor.org/packages/release/workflows/vignettes/methylationArrayAnalysis/inst/doc/methylationArrayAnalysis.html
### and https://www.rdocumentation.org/packages/minfi/versions/1.18.4

cat("Beginning analyses\n",date(),"\n\n")

if (!require("BiocManager", quietly = TRUE))
	install.packages("BiocManager")
    BiocManager::install(version = "3.22")
BiocManager::install("ExperimentHub")
BiocManager::install(c("minfi","FlowSorted.Blood.EPIC","ExperimentHub","BeadSorted.Saliva.EPIC","wateRmelon","IlluminaHumanMethylationEPICmanifest","EpiDISH","minfiData","missMethyl","Gviz","DMRcate","DMRcatedata","mCSEA"))

library("EpiDISH")
library("minfi")
library("wateRmelon")

## ## library("IlluminaHumanMethylationEPICmanifest")
## library("limma")
## library("RColorBrewer")
## library("missMethyl") # Can take a short time...
## library("minfiData")
## library("Gviz")
## library("data.table")
## library("DMRcate")
## library("DMRcatedata")
## library("stringr")
## library("mCSEA")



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
targets$Basename<-paste0(dataDirectory,targets$Sample_Group)
IDkey<-read.csv("data/ID_Key.csv",header=T)


########################################################################################################
### 1. Read methylation data
########################################################################################################
rgSet<-read.metharray.exp(targets=targets,force=TRUE)
save(rgSet,file=paste0(analysis.dir,"/2023_10_methylation_data_raw.RDat"))
load(file="/path/to/analysis/2023_10_methylation_data_raw.RDat",verbose=T)

### Information on the rgSet
pd<-pData(rgSet)
tis<-data.frame(as.factor(pd$DNA_Source),as.numeric(as.factor(pd$DNA_Source)));colnames(tis)<-c("tissue","tnumeric")
ctl.samp<-which(tis$tissue=="Cell Line")
cat("Completed reading in all the array data\n",date(),"\n\n")


########################################################################################################
### 2. FILTER POOR-PERFORMING PROBES and SAMPLES. REQUIRE PROBE MISSINGNESS <0.01 using a detP>0.05 threshold
### Calculate the detection p-values for probes and individuals.
### Requires mapping probes to genome/annotation, then filtering.
########################################################################################################
detP <- detectionP(rgSet)
save(detP,file=paste0(analysis.dir,"/2023_10_methylation_data_detP.RDat"))
load("/path/to/analysis/2023_10_methylation_data_detP.RDat",verbose=TRUE)
str(detP)
cat("completed detP calculations\ndetP dimensions:\n")
cat(dim(detP),"\n")
cat("does the order of the samples match between grgSet.ns and pd/tis/targets:\n")
all(colnames(rgSet)==pd$Sample_Group) ### Sample order still matches
all(colnames(detP)==pd$Sample_Group) ### Sample order still matches



# examine mean detection p-values across all samples to identify any failed samples
samp.missingness.thresh<-0.01
samp.mean.detP<-colMeans(detP)
m<-nrow(detP)
samp.missing<-colSums(detP < 0.05)
keep.samp <-  samp.missing >= (1 - samp.missingness.thresh)*m
cat("sample QC: 1% probe missingness threshold at SAMPLE LEVEL\nremove keep\n")
cat(table(keep.samp),"\n")
rm.samp<-which(!keep.samp)
if(length(rm.samp)>0){
    print(cbind(names(rm.samp),tis[which(!keep.samp),]))
    write.table(pd[rm.samp,],paste0(analysis.dir,"/2023_10_methylation_data_detP.failedsamp.txt"),row.names=F,col.names=T,sep="\t",quote=F)
}

# examine mean detection p-values across all probes to identify any failed probes
probe.missingness.thresh<-0.01
n<-ncol(detP)
probe.missing<-rowSums(detP < 0.05)
keep.probe <-  probe.missing >= (1 - probe.missingness.thresh)*n
cat("sample QC: 1% missingness threshold at PROBE LEVEL\nremove keep\n")
cat(table(keep.probe),"\n")
rm.probe<-which(!keep.probe)

if(length(rm.probe)>0){
    ## print(cbind(names(rm.probe),)
    write.table(as.matrix(names(rm.probe),ncol=1),paste0(analysis.dir,"/2023_10_methylation_data_detP.failedprobe.txt"),row.names=F,col.names=T,sep="\t",quote=F)
}


pdf(paste0(report.dir,"/minfi_QC.missingness_detP.pdf"),height=4,width=8)
	par(mfrow=c(1,2),mar=c(4,4,1,1),mgp=c(1.75,.75,0))
	hist(1-samp.missing/m,breaks=40,main='Sample Missingness (detP>0.05)', xlab="Missingness Per Sample");abline(v=samp.missingness.thresh,col="red")
	
	text(0.01,100,paste0("Probe detP>0.05\n",samp.missingness.thresh," Sample Missingness\nexclude\tretain\n",table(keep.samp)[1],"\t",table(keep.samp)[2]),pos=4)
	
	hist(1-probe.missing/n,breaks=100,main='Probe Missingness (detP>0.05)', xlab="Missingness Per Probe");abline(v=samp.missingness.thresh,col="red")
	text(0.2,4e5,paste0("Probe detP>0.05\n",probe.missingness.thresh," Probe Missingness\nexclude\tretain\n",table(keep.probe)[1],"\t",table(keep.probe)[2]),pos=4)
dev.off()


### Compare missingness of tissues:
d<-read.table("/path/to/analysis/reports/sample_missingness.txt",sep="\t",fill=T,header=T)
hist.all<-hist(d$samp.miss.prop,breaks=100)
fit<-lm(d$samp.miss.prop~d$DNA_Source)
summary(fit)
jpeg("/path/to/analysis/reports/Sample_missingness_tissue.jpg",width=6,height=5,units='in',res=400)
hist(d$samp.miss.prop[which(d$DNA_Source=="PBMC")],breaks=hist.all$breaks,col=rgb(1,0,0,.2),border=rgb(1,0,0,.2),ylim=c(0,60),main="Sample Missingness by Tissue",xlab="Missingness Per Sample")
hist(d$samp.miss.prop[which(d$DNA_Source=="Saliva")],breaks=hist.all$breaks,col=rgb(0,0,1,.2),border=rgb(0,0,1,.2),add=T)
hist(d$samp.miss.prop[which(d$DNA_Source=="Buffy Coat")],breaks=hist.all$breaks,col=rgb(0,1,0,.2),border=rgb(0,1,0,.2),add=T)
abline(v=0.01,col=2)
legend("topright",c("PBMC","Saliva","Buffy Coat"),col=c(rgb(1,0,0,.2),rgb(0,0,1,.2),rgb(0,1,0,.2)),pch=15,bty='n')
dev.off()
fit.excl<-lm(samp.miss.prop~DNA_Source,data=d[-which(d$samp.miss.prop>=0.01),])
summary(fit.excl)

samp.miss.prop<-1-samp.missing/m
miss.data<-cbind(samp.miss.prop,pd)
write.table(miss.data,paste0(report.dir,"/sample_missingness.txt"),sep="\t",quote=F,row.names=F,col.names=T)

### Map rgSet to genome to get probeIDs, then subset, removing failed samples and probes, and probes that land on SNPs
grgSet<-mapToGenome(rgSet) ##  Mapping to genome. REMOVES a few SNPs (m=1051943 --> m=865859)
grgSet.ns <- dropLociWithSnps(grgSet) ### DROPPING SITES ON SNPS. m=835424

rm.probes.rgSet<-which(rownames(grgSet.ns)%in%names(rm.probe)) ### 42,433 probes removed
rgSetflt <- grgSet.ns[-rm.probes.rgSet,-rm.samp] # 792,991 probes remain, 279 samples remain

### Also have to remove from targets and tis objects:
cat("does the order of the samples match between grgSet.ns and pd/tis/targets:\n")
all(colnames(grgSet.ns)==targets$Sample_Group) ### Order still matches
pd<-pd[-rm.samp,]
targets<-targets[-rm.samp,]
tis<-tis[-rm.samp,]

rgSetflt
cat("are there any probes that are in the remove list still in the filtered rgSetflt?:\n")
any(rownames(rgSetflt)%in%names(rm.probe)) ### Should return false, so have removed probes with detP fail

save(rgSetflt,file=paste0(analysis.dir,"/2023_10_methylation_data_rgSetflt.RDat"))

cat("Completed filtering probes and samples on detP\n",date(),"\n\n")




########################################################################################################
### 3. Background correction ('noob') and normalize with 'dasen' method (from wateRmelon)
########################################################################################################
rgSet.rmsamp<-rgSet[,-rm.samp] ### RGChannelSet object, with failed samples removed
MSetNoob<-preprocessNoob(rgSet.rmsamp,verbose=TRUE) ### Requires a RGChannelSet object, so have to use the rgSet.rmsamp above, having removed problem samples, but not problem probes, to be removed later
save(MSetNoob,file=paste0(analysis.dir,"/2023_10_methylation_data_noob.RDat"))
MSetNoob

cat("Completed noob background correction\n",date(),"\n\n")

### Remove failed probes from detP tests here: Retains 820604 sites & 279 samples
if(any(rownames(MSetNoob)%in%names(rm.probe))){
    rm.probes.MSetNoob<-which(rownames(MSetNoob)%in%names(rm.probe))
    MSetNoob.flt<-MSetNoob[-rm.probes.MSetNoob,]
}

any(rownames(MSetNoob.flt)%in%names(rm.probe)) ### FALSE, so removal of failed probes did work
save(MSetNoob.flt,file=paste0(analysis.dir,"/2023_10_methylation_data_noobflt.RDat"))



### Normalize using the dasen method in wateRmelon
dasen.melon<-dasen(MSetNoob.flt)
save(dasen.melon,file=paste0(analysis.dir,"/2023_10_methylation_data_dasen.RDat"))
dasen.melon
str(dasen.melon)
cat("Completed dasen normalization\n",date(),"\n\n")


### Plot the quality metrics:
qu<-qual(betas(MSetNoob.flt),betas(dasen.melon)) ### Calculates a couple of metrics between the normalized & non-normalized betas
str(qu)
pdf(paste0(report.dir,"/minfi_QC.wateRmelonQC.pdf"),height=8,width=8)
par(mfrow=c(2,2),mar=c(4,4,1,1),mgp=c(1.75,.75,0))
boxplot(qu[,1]~pd$DNA_Source)
boxplot(qu[,2]~pd$DNA_Source)
plot(qu[,1], qu[,2],col=tis$tnumeric,pch=tis$tnumeric);abline(0,1,col=1,lty=3,lwd=2)
legend('bottomright',legend=levels(tis$tissue),col=1:4,pch=1:4,bty='n',title='tissue')
dev.off()


all(colnames(dasen.melon)==pd$Sample_Group)

betas.m<-getBeta(dasen.melon)
Mvalues <- getM(dasen.melon)
dasen.values<-list()
dasen.values$b<-betas.m
dasen.values$M<-Mvalues
save(dasen.values,file=paste0(analysis.dir,"/dasen_betas.RDat"))
load("/path/to/analysis/dasen_betas.RDat",verbose=T)

### Compare normalization by tissue:
load("/path/to/analysis/2023_10_methylation_data_dasen.RDat",verbose=T)
load("/path/to/analysis/2023_10_methylation_data_noobflt.RDat",verbose=T)
qu<-qual(betas(MSetNoob.flt),betas(dasen.melon)) ### Calculates a couple of metrics between the normalized & non-normalized betas
rm.qual<-which(!rownames(pd)%in%rownames(qu))
pd<-pd[-rm.qual,]
all(rownames(pd)==rownames(qu))
ctl.samp<-which(pd$DNA_Source=="Cell Line")
tis<-as.factor(pd$DNA_Source[-ctl.samp])
tnumeric<-as.numeric(tis)
jpeg("/path/to/analysis/reports/minfi_QC.wateRmelonQC.byTissue.jpg",height=6,width=6,units='in',res=400)
par(mfrow=c(2,2),mar=c(4,4,1,1),mgp=c(1.75,.75,0))
boxplot(qu[-ctl.samp,1]~pd$DNA_Source[-ctl.samp],ylab="wateRmelon qual Method rmsd",xlab="Tissue")
boxplot(qu[-ctl.samp,2]~pd$DNA_Source[-ctl.samp],ylab="wateRmelon qual Method sdd",xlab="Tissue")
plot(qu[-ctl.samp,1], qu[-ctl.samp,2],col=tnumeric,pch=tnumeric,ylab="wateRmelon qual Method sdd",xlab="wateRmelon qual Method rmsd");abline(0,1,col=1,lty=3,lwd=2)
legend('bottomright',legend=unique(pd$DNA_Source[-ctl.samp]),col=1:3,pch=1:3,bty='n',title='tissue')
dev.off()

