#
#new exclution of kinship
A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\wnt pathway\\data6_Euro_nonRela.csv")
A_clean<-A[,c(1,12,13,16,17,32)]
PC<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS\\PCA.tab")
C<-merge(A_clean,PC,by.x="ID",by.y="f.eid")
C[is.na(C)] <- -9
write.csv(C,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS\\cov_pc_newRela.csv")

A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\wnt pathway\\with sost\\data_newRela_PRS_new.csv",head=TRUE)
A_clean<-A[,c(2,2,40,41,42,43,44,11)]
#1 means control;  2 means case; -9 means NA
A_clean[is.na(A_clean)] <- -9
#后续替代 excel处理
write.csv(A_clean,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS\\phe_newRela.csv")
##
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/shell
bash generate.sh
##################
bmd_1<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr1.BMD.glm.linear")
bmd_2<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr2.BMD.glm.linear")
bmd_3<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr3.BMD.glm.linear")
bmd_4<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr4.BMD.glm.linear")
bmd_5<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr5.BMD.glm.linear")
bmd_6<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr6.BMD.glm.linear")
bmd_7<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr7.BMD.glm.linear")
bmd_8<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr8.BMD.glm.linear")
bmd_9<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr9.BMD.glm.linear")
bmd_10<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr10.BMD.glm.linear")
bmd_11<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr11.BMD.glm.linear")
bmd_12<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr12.BMD.glm.linear")
bmd_13<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr13.BMD.glm.linear")
bmd_13<-bmd_13[,c(1:12)]
bmd_14<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr14.BMD.glm.linear")
bmd_15<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr15.BMD.glm.linear")
bmd_16<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr16.BMD.glm.linear")
bmd_17<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr17.BMD.glm.linear")
bmd_18<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr18.BMD.glm.linear")
bmd_19<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr19.BMD.glm.linear")
bmd_20<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr20.BMD.glm.linear")
bmd_21<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr21.BMD.glm.linear")
bmd_22<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB_chr22.BMD.glm.linear")

BMD<-rbind(bmd_1,bmd_2,bmd_3,bmd_4,bmd_5,bmd_6,bmd_7,bmd_8,bmd_9,bmd_10,bmd_11,bmd_12,bmd_13,bmd_14
,bmd_15,bmd_16,bmd_17,bmd_18,bmd_19,bmd_20,bmd_21,bmd_22)
write.table(BMD,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB.txt",sep="\t",quote=F,row.names=F)

################################################################################
rm(list=ls())

BMD<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB.txt",fill=T)
BMD_1<-filter(.data=BMD,ALT==A1)
BMD_1$A2<-BMD_1$REF
BMD_2<-filter(.data=BMD,REF==A1)
BMD_2$A2<-BMD_2$ALT

BMD_final<-rbind(BMD_1,BMD_2)
BMD_final_clean<-BMD_final[,c(3,6,13,9,10,12,8)]
colnames(BMD_final_clean)<-c("SNP","A1","A2","beta","se","P","N")
BMD_final_clean$P<-as.numeric(BMD_final_clean$P)
BMD_final_clean_sig<-filter(.data=BMD_final_clean,P<5e-08)

write.table(BMD_final_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/LDSC/eBMD_newRela_UKB_LDSC.txt",quote=F,sep="\t",row.names=F)

BMD_final$Z<-BMD_final$BETA/BMD_final$SE
BMD_final_2<-merge(BMD_final,freq,by.x="ID",by.y="SNP")
colnames(BMD_final_2)<-c("ID","#CHROM","POS","REF","ALT","A1","TEST","OBS_CT","BETA","SE","T_STAT","P","A2","Z","CHR","A1_freq","A2_freq","MAF","NCHROBS")
BMD_final_2_1<-filter(.data=BMD_final_2,A1==A1_freq)
BMD_final_2_1$freq<-BMD_final_2_1$MAF
BMD_final_2_2<-filter(.data=BMD_final_2,A1==A2_freq)
BMD_final_2_2$freq<-1-BMD_final_2_2$MAF
BMD_final_3<-rbind(BMD_final_2_1,BMD_final_2_2)
BMD_final_clean<-BMD_final_3[,c(1,6,13,20,9,10,12,8,14,2,3)]
colnames(BMD_final_clean)<-c("SNP","A1","A2","freq","beta","se","p","N","Z","CHR","POS")
write.table(BMD_final_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_UKB_SMR_clean_ccFDR.txt",quote=F,row.names=F,sep="\t")

BMD_final_clean<-BMD_final_3[,c(1,6,13,20,9,10,12,8)]
colnames(BMD_final_clean)<-c("SNP","A1","A2","freq","BETA","se","P","N")
write.table(BMD_final_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/LAVA/eBMD_UKB_SMR.ma",quote=F,row.names=F,sep="\t")
##################################################################################################
##################################################################################################
##################################################################################################
#ccfdr
rm(list=ls())

library(data.table)
#eBMD_UKB
C<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_UKB_SMR_clean_ccFDR.txt")
D<-C[!duplicated(C$SNP)]
D$p<-as.numeric(D$p)
write.table(D,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_UKB_SMR_clean_ccFDR.txt",quote=F,row.names=F,sep="\t")
#AF
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/RA_CVD/SMR/AF_SMR.ma")
A$Z<-A$b/A$se

B<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim",head=F)
B<-B[,c(2,1,4)]

C<-merge(A,B,by.x="SNP",by.y="V2")
colnames(C)<-c("SNP","A1","A2","freq","beta","se","p","N","Z","CHR","POS")
write.table(C,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AF_SMR_clean_ccFDR.txt",sep="\t",quote=F,row.names=F)
#CAD
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/RA_CVD/SMR/CAD_SMR.ma")
A$Z<-A$b/A$se

B<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim",head=F)
B<-B[,c(2,1,4)]

C<-merge(A,B,by.x="SNP",by.y="V2")
colnames(C)<-c("SNP","A1","A2","freq","beta","se","p","N","Z","CHR","POS")
write.table(C,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/CAD_SMR_clean_ccFDR.txt",sep="\t",quote=F,row.names=F)
#HF
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/RA_CVD/SMR/HF_SMR.ma")
A$Z<-A$b/A$se

B<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim",head=F)
B<-B[,c(2,1,4)]

C<-merge(A,B,by.x="SNP",by.y="V2")
colnames(C)<-c("SNP","A1","A2","freq","beta","se","p","N","Z","CHR","POS")
write.table(C,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/HF_SMR_clean_ccFDR.txt",sep="\t",quote=F,row.names=F)
#AS
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/RA_CVD/SMR/AS_SMR.ma")
A$Z<-A$b/A$se

B<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim",head=F)
B<-B[,c(2,1,4)]

C<-merge(A,B,by.x="SNP",by.y="V2")
colnames(C)<-c("SNP","A1","A2","freq","beta","se","p","N","Z","CHR","POS")
write.table(C,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AS_SMR_clean_ccFDR.txt",sep="\t",quote=F,row.names=F)
###################################################################
conda activate /storage/zhenghoufengLab/qianyu/ENTER/envs/ccFDR
##
python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py csv \
--auto \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_UKB_SMR_clean_ccFDR.txt  \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_UKB_SMR_clean_ccFDR.csv \
--force

python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py mat \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_UKB_SMR_clean_ccFDR.csv  \
--ref /storage/zhenghoufengLab/qianyu/Software/pleioFDR/9545380.ref \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_UKB_SMR_clean_ccFDR.mat
##
python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py csv \
--auto \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AF_SMR_clean_ccFDR.txt  \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AF_SMR_clean_ccFDR.csv \
--force

python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py mat \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AF_SMR_clean_ccFDR.csv  \
--ref /storage/zhenghoufengLab/qianyu/Software/pleioFDR/9545380.ref \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AF_SMR_clean_ccFDR.mat
##
python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py csv \
--auto \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/CAD_SMR_clean_ccFDR.txt  \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/CAD_SMR_clean_ccFDR.csv \
--force

python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py mat \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/CAD_SMR_clean_ccFDR.csv  \
--ref /storage/zhenghoufengLab/qianyu/Software/pleioFDR/9545380.ref \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/CAD_SMR_clean_ccFDR.mat
##
python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py csv \
--auto \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/HF_SMR_clean_ccFDR.txt  \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/HF_SMR_clean_ccFDR.csv \
--force

python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py mat \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/HF_SMR_clean_ccFDR.csv  \
--ref /storage/zhenghoufengLab/qianyu/Software/pleioFDR/9545380.ref \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/HF_SMR_clean_ccFDR.mat
##
python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py csv \
--auto \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AS_SMR_clean_ccFDR.txt  \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AS_SMR_clean_ccFDR.csv \
--force

python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py mat \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AS_SMR_clean_ccFDR.csv  \
--ref /storage/zhenghoufengLab/qianyu/Software/pleioFDR/9545380.ref \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AS_SMR_clean_ccFDR.mat
#######################################################################################
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/
cd ./eBMD_AF
sbatch ccFDR.sh
cd ./eBMD_CAD
sbatch ccFDR.sh
cd ./eBMD_HF
sbatch ccFDR.sh
cd ./eBMD_AS
sbatch ccFDR.sh
######################################################################
#LDSC
#data prepare
########
#cvd
cd /storage/zhenghoufengLab/qianyu/data/Sumstats/Brain_and_heart_disease
cp AF.sumstats.gz /storage/zhenghoufengLab/qianyu/project/sost_CVD/LDSC
cp AS.sumstats.gz /storage/zhenghoufengLab/qianyu/project/sost_CVD/LDSC
cp CAD.sumstats.gz /storage/zhenghoufengLab/qianyu/project/sost_CVD/LDSC
cp HF.sumstats.gz /storage/zhenghoufengLab/qianyu/project/sost_CVD/LDSC
####
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/LDSC/shell
bash ldsc.sh
#lava

mat<-read.table("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\LAVA\\eBMD_CVD_lavaSampleovelap_gcov_int.txt",row.names=1)
mat<-as.matrix(mat)
mat = round(cov2cor(mat),5)                       # standardise
write.table(mat, "E:\\PHD\\Project 3 Sclerostin and CVD\\data\\LAVA\\sample.overlap.txt", quote=F)   # save

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/LAVA/shell
sbatch LAVA.sh
############################################################################################################################################
library(data.table)
library(dplyr)

A<-fread("C:\\Users\\雷霆世纪\\Desktop\\eBMD_UKB_CVD_LAVA_bivar_samplecor.txt")
A<-na.omit(A)

cvd<-c("AF","AS","HF","CAD")

newdata=matrix(,ncol=13)
colnames(newdata) <- c("Number","phen1","phen2","rho","rho.lower","rho.upper","r2","r2.lower","r2.upper","p","loci","rank","FDR_P")

for(n in 1:4){
    tem<-filter(.data=A,phen1==cvd[n])
    tem<-tem[order(tem$p)]
    tem$rank<-1:nrow(tem)
    tem$FDR_P<-tem$p*nrow(tem)/tem$rank
    tem_sig<-filter(.data=tem,FDR_P<0.05)
    newdata<-rbind(newdata,tem_sig)
}
############################################################################################################################################
library(data.table)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/New-outcome-11_new.txt")
A$N<-264973
A$Z<-A$beta.outcome/A$se.outcome
A_clean<-A[,c(3,4,5,6,7,8,9,10,11,1,2)]
colnames(A_clean)<-c("SNP","A1","A2","freq","beta","se","p","N","Z","CHR","POS")
write.table(A_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/Fra_clean_ccFDR.txt",quote=F,row.names=F,sep="\t")

A_clean<-A[,c(3,4,5,6,7,8,9,10)]
colnames(A_clean)<-c("SNP","A1","A2","freq","BETA","se","P","N")
write.table(A_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/LAVA/Fra_SMR.ma",quote=F,row.names=F,sep="\t")
colnames(A_clean)<-c("SNP","A1","A2","freq","beta","se","P","N")
write.table(A_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/LDSC/Fra_LDSC.txt",quote=F,row.names=F,sep="\t")
###############################
conda activate /storage/zhenghoufengLab/qianyu/ENTER/envs/ccFDR
##
python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py csv \
--auto \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/Fra_clean_ccFDR.txt  \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/Fra_clean_ccFDR.csv \
--force

python /storage/zhenghoufengLab/qianyu/Software/pleioFDR/python_convert/sumstats.py mat \
--sumstats /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/Fra_clean_ccFDR.csv  \
--ref /storage/zhenghoufengLab/qianyu/Software/pleioFDR/9545380.ref \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/Fra_clean_ccFDR.mat
###############################
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/Fra_AF
sbatch ccFDR.sh
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/Fra_HF
sbatch ccFDR.sh
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/Fra_CAD
sbatch ccFDR.sh
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/Fra_AS
sbatch ccFDR.sh
###############################
#lava
mat<-read.table("C:\\Users\\qianyu\\Desktop\\Fra_sample.overlap",row.names=1)
mat<-as.matrix(mat)
mat = round(cov2cor(mat),5)                       # standardise
write.table(mat, "C:\\Users\\qianyu\\Desktop\\Fra_sample.overlap.txt", quote=F)   # save

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/LAVA/shell
sbatch LAVA_fra.sh

