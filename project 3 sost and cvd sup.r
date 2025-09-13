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

########################################
#Pleiotropy at genome–wide
module load R/3.6.3
R

library(data.table)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/SOST_clean_Z.txt")

B<-fread("/storage/zhenghoufengLab/guanpenglin/guanpenglin/BONE_ld/outcome_eBMD.txt")
B_clean<-B[,c(1,9)]

C<-merge(A,B_clean,by.x="SNP",by.y="SNP")
C_SOST<-C[,c(1,2)]
colnames(C_SOST)<-c("SNP","P")
write.table(C_SOST,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/com_SNP/SOST_eBMD/SOST_clean_com_Z.txt",row.names=F,sep="\t",quote=FALSE)

C_BMD<-C[,c(1,3)]
colnames(C_BMD)<-c("SNP","P")
write.table(C_BMD,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/com_SNP/SOST_eBMD/eBMD_clean_com_Z.txt",row.names=F,sep="\t",quote=FALSE)
#
module load R/3.6.3
R
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/SOST_clean_Z.txt")

B<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB.txt")
B_clean<-B[,c(3,12)]

C<-merge(A,B_clean,by.x="SNP",by.y="ID")
C_SOST<-C[,c(1,2)]
colnames(C_SOST)<-c("SNP","P")
write.table(C_SOST,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/com_SNP/SOST_eBMD_UKB/SOST_clean_com_Z.txt",row.names=F,sep="\t",quote=FALSE)

C_BMD<-C[,c(1,3)]
colnames(C_BMD)<-c("SNP","P")
write.table(C_BMD,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/com_SNP/SOST_eBMD_UKB/eBMD_UKB_clean_com_Z.txt",row.names=F,sep="\t",quote=FALSE)
#
module load R/3.6.3
R

library(data.table)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/SOST_clean_Z.txt")

CVD<-c("AF","AS","HF","CAD")
for(i in 1:4){
B<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/",CVD[i],"_clean_Z.txt",sep=""))
C<-merge(A,B,by.x="SNP",by.y="SNP")
C_SOST<-C[,c(1,2)]
colnames(C_SOST)<-c("SNP","P")
write.table(C_SOST,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/com_SNP/SOST_",CVD[i],"/SOST_clean_com_Z.txt",sep=""),row.names=F,sep="\t",quote=FALSE)

C_BMD<-C[,c(1,3)]
colnames(C_BMD)<-c("SNP","P")
write.table(C_BMD,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/com_SNP/SOST_",CVD[i],"/",CVD[i],"_clean_com_Z.txt",sep=""),row.names=F,sep="\t",quote=FALSE)
}

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/shell
bash clump_1.sh
#bash clump_2.sh
#############
module load R/3.6.3
R

library(data.table)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/eBMD_newRela_UKB.txt")
A_con<-A[A$A1==A$ALT,]
A_con$A2<-A_con$REF
A_incon<-A[A$A1==A$REF,]
A_incon$A2<-A_incon$ALT

A_com<-rbind(A_con,A_incon)
A_com_clean<-A_com[,c(3,6,13,9,10,12)]
colnames(A_com_clean)<-c("SNP","A1","A2","beta","se","P")
write.table(A_com_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/eBMD_UKB_clean.txt",row.names=F,sep="\t",quote=FALSE)
A_com_clean_Z<-A_com_clean[,c(1,6)]
write.table(A_com_clean_Z,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/eBMD_UKB_clean_Z.txt",row.names=F,sep="\t",quote=FALSE)
#############
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation
cp -a /storage/zhenghoufengLab/qianyu/data/Sumstats/Brain_and_heart_disease/AF/AF_clean.txt ./
cp -a /storage/zhenghoufengLab/qianyu/data/Sumstats/Brain_and_heart_disease/HF/HF_clean.txt ./
cp -a /storage/zhenghoufengLab/qianyu/data/Sumstats/Brain_and_heart_disease/CARDIoGRAMplusC4D_Consortium/CAD_2017/CAD_clean.txt ./
cp -a /storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/SOST_LDSC.txt ./
cp -a /storage/zhenghoufengLab/qianyu/data/Sumstats/Brain_and_heart_disease/MEGASTROKE_data/AS_clean.txt ./
cp -a /storage/zhenghoufengLab/guanpenglin/guanpenglin/BONE_ld/outcome_eBMD.txt ./
awk '{print $1"\t"$2"\t"$3"\t"$6"\t"$7"\t"$9}' outcome_eBMD.txt > eBMD_clean.txt
awk '{print $1"\t"$3"\t"$2"\t"$4"\t"$5"\t"$6}' AF_clean.txt > tem.txt
#rename tem.txt as AF_clean.txt and remove previous AF_clean.txt file
awk '{print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6}' CAD_clean.txt > tem.txt
#rename tem.txt as CAD_clean.txt and remove previous CAD_clean.txt file

module load R/3.6.3
R

library(data.table)
trait<-c("HF","AS")
for(i in 1:2){
    A<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/",trait[i],"_clean.txt",sep=""))
    A$A1<-toupper(A$A1)
    A$A2<-toupper(A$A2)
    write.table(A,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/",trait[i],"_clean.txt",sep=""),row.names=F,sep="\t",quote=FALSE)
}


library(data.table)
trait<-c("SOST","AF","AS","CAD","eBMD","HF","eBMD_UKB")

SOST<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/SOST_LDSC.txt"))
Result_Model_1<-c()
for(i in 2:7){
    combined<-paste("SOST",trait[i],sep="_")
    A<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/com_SNP/",combined,"/",trait[i],"_new.txt.clumped",sep=""))
    A_clean<-A[,3]

    SOST_merge<-merge(SOST,A_clean,by="SNP")
    SOST_merge_clean<-SOST_merge[,c(1,2,5)]
    colnames(SOST_merge_clean)<-c("SNP","Exp_A1","Exp_Z")
    CVD<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/",trait[i],"_clean.txt",sep=""))
    CVD_merge<-merge(CVD,A_clean,by="SNP")
    CVD_merge$Z<-CVD_merge$beta/CVD_merge$se
    CVD_merge_clean<-CVD_merge[,c(1,2,3,7)]
    colnames(CVD_merge_clean)<-c("SNP","Out_A1","Out_A2","Out_Z")

    combined_sost_cvd<-merge(SOST_merge_clean,CVD_merge_clean,by="SNP")

    combined_sost_cvd_con<-combined_sost_cvd[combined_sost_cvd$Exp_A1==combined_sost_cvd$Out_A1,]
    combined_sost_cvd_con$Out_Z_final<-combined_sost_cvd_con$Out_Z
    combined_sost_cvd_incon<-combined_sost_cvd[combined_sost_cvd$Exp_A1==combined_sost_cvd$Out_A2,]
    combined_sost_cvd_incon$Out_Z_final<-combined_sost_cvd_incon$Out_Z*-1

    combined_sost_cvd_final<-rbind(combined_sost_cvd_con,combined_sost_cvd_incon)
    result<-cor.test(combined_sost_cvd_final$Exp_Z,combined_sost_cvd_final$Out_Z_final,method="pearson")
    
    Result_Model_1<-rbind(Result_Model_1,c("SOST",trait[i],result[["estimate"]],result[["conf.int"]],result[["statistic"]],result[["p.value"]],result[["parameter"]]))
    colnames(Result_Model_1)<-c("trait_1","trait_2","cor","low_95","high_95","t","P","n_SNP")
    
    write.table(combined_sost_cvd_final,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/com_SNP/",combined,"/SOST_",trait[i],"_combined.txt",sep=""),row.names=F,sep="\t",quote=FALSE)
}
    write.table(Result_Model_1,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/SOST_CVD_eBMD_Z_correlation.txt"),row.names=F,sep="\t",quote=FALSE)

#############################################################################
#Pleiotropy at protein–coding genes
#clean data
cd /storage/zhenghoufengLab/qianyu/data/Sumstats/Brain_and_heart_disease/AF/
awk '{print $2"\t"$3"\t"$4}' nielsen-thorolfsdottir-willer-NG2018-AFib-gwas-summary-statistics.tbl > /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/AF_MAGMA_1.txt
#删除第一行
cd /storage/zhenghoufengLab/qianyu/data/Sumstats/Brain_and_heart_disease/HF
awk '{print $1"\t"$2"\t"$3}' HERMES_Jan2019_HeartFailure_summary_data.txt > /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/HF_MAGMA_1.txt
#删除第一行
cd /storage/zhenghoufengLab/qianyu/data/Sumstats/Brain_and_heart_disease/CARDIoGRAMplusC4D_Consortium/CAD_2017
awk '{print $2"\t"$3"\t"$4}' CAD.txt > /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/CAD_MAGMA_1.txt
#删除第一行
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/
awk '{print $4"\t"$1"\t"$2}' 13101_60_SOST_SOST.txt > /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/SOST_MAGMA_1.txt

module load R/3.6.3
R
library(data.table)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/SOST_MAGMA_1.txt")
A<-na.omit(A)
B<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim")
B_clean<-B[,c(2,1,4)]
C<-merge(A,B_clean,by.x="rsids",by.y="V2")
C_clean<-C[,c(1,4,5)]
write.table(C_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/SOST_MAGMA_1.txt",col.names=F,row.names=F,sep="\t",quote=FALSE)
#
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/AS_clean_Z.txt")
B<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim")
B_clean<-B[,c(2,1,4)]
C<-merge(A,B_clean,by.x="SNP",by.y="V2")
C_clean<-C[,c(1,3,4)]
write.table(C_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/AS_MAGMA_1.txt",col.names=F,row.names=F,sep="\t",quote=FALSE)
#
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/eBMD_UKB_clean_Z.txt")
B<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim")
B_clean<-B[,c(2,1,4)]
C<-merge(A,B_clean,by.x="SNP",by.y="V2")
C_clean<-C[,c(1,3,4)]
write.table(C_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/eBMD_UKB_MAGMA_1.txt",col.names=F,row.names=F,sep="\t",quote=FALSE)


/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--annotate \
--snp-loc /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/AS_MAGMA_1.txt \
--gene-loc /storage/zhenghoufengLab/qianyu/Software/NCBI37.3.gene.loc \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/AS_MAGMA_1

/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--annotate \
--snp-loc /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/AF_MAGMA_1.txt \
--gene-loc /storage/zhenghoufengLab/qianyu/Software/NCBI37.3.gene.loc \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/AF_MAGMA_1

/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--annotate \
--snp-loc /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/HF_MAGMA_1.txt \
--gene-loc /storage/zhenghoufengLab/qianyu/Software/NCBI37.3.gene.loc \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/HF_MAGMA_1

/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--annotate \
--snp-loc /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/CAD_MAGMA_1.txt \
--gene-loc /storage/zhenghoufengLab/qianyu/Software/NCBI37.3.gene.loc \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/CAD_MAGMA_1

/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--annotate \
--snp-loc /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/SOST_MAGMA_1.txt \
--gene-loc /storage/zhenghoufengLab/qianyu/Software/NCBI37.3.gene.loc \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/SOST_MAGMA_1

/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--annotate \
--snp-loc /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/eBMD_UKB_MAGMA_1.txt \
--gene-loc /storage/zhenghoufengLab/qianyu/Software/NCBI37.3.gene.loc \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/eBMD_UKB_MAGMA_1

2# 数据进行Gene-based analysis
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/

/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--pval /storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/SOST_clean_Z.txt N=35278 use=1,2 \
--gene-annot /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/SOST_MAGMA_1.genes.annot \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/SOST_MAGMA_2

/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--pval /storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/AF_clean_Z.txt N=1030836 use=1,2 \
--gene-annot /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/AF_MAGMA_1.genes.annot \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/AF_MAGMA_2

/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--pval /storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/AS_clean_Z.txt N=446696 use=1,2 \
--gene-annot /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/AS_MAGMA_1.genes.annot \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/AS_MAGMA_2

/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--pval /storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/CAD_clean_Z.txt N=332477 use=1,2 \
--gene-annot /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/CAD_MAGMA_1.genes.annot \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/CAD_MAGMA_2

/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--pval /storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/HF_clean_Z.txt N=977323 use=1,2 \
--gene-annot /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/HF_MAGMA_1.genes.annot \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/HF_MAGMA_2

/storage/zhenghoufengLab/qianyu/Software/MAGMA/magma \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--pval /storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/eBMD_UKB_clean_Z.txt N=379259 use=1,2 \
--gene-annot /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/eBMD_UKB_MAGMA_1.genes.annot \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MAGMA/eBMD_UKB_MAGMA_2

######
rm(list=ls())
gc()

library(data.table)
library(dplyr)

A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\magma\\SOST_MAGMA_2.genes.out")

trait<-c("AF","CAD","HF","AS","eBMD","eBMD_UKB")
for(i in 1:6){
    B<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\magma\\",trait[i],"_MAGMA_2.genes.out",sep=""))
    
    C<-merge(A,B,by="GENE")
    C_clean<-C[,1]

    SOST_com<-merge(A,C_clean,by="GENE")
    CVD_com<-merge(B,C_clean,by="GENE")

    SOST_com<-SOST_com[order(SOST_com$P)]
    SOST_com$rank<-1:nrow(SOST_com)
    SOST_com$FDR_P<-SOST_com$P*nrow(SOST_com)/SOST_com$rank
    SOST_com_sig<-filter(.data=SOST_com,FDR_P<0.05)

    CVD_com<-CVD_com[order(CVD_com$P)]
    CVD_com$rank<-1:nrow(CVD_com)
    CVD_com$FDR_P<-CVD_com$P*nrow(CVD_com)/CVD_com$rank
    CVD_com_sig<-filter(.data=CVD_com,FDR_P<0.05)

    final<-merge(SOST_com_sig,CVD_com_sig,by="GENE")
    write.table(final,paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\magma\\SOST_",trait[i],"_MAGMA_FDRsig.txt",sep=""),row.names=F,sep="\t",quote=FALSE)
    #enrich
    n<-nrow(C_clean)
    a<-nrow(CVD_com_sig)
    b<-nrow(SOST_com_sig)
    c<-nrow(final)
    pvalue = phyper(c-1,a,n-a,b,lower.tail=F)
    cat(pvalue,"\n")
}
##
1.888625e-09 
0.5211794 
1 
1 
1.085392e-05 
5.678362e-07
######################################################################
#snp chr pos z se z se
module load R/3.6.3
R

library(data.table)
SOST<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/SOST_SMR.ma",sep=""))
SOST<-na.omit(SOST)
SOST$Z<-SOST$Beta/SOST$SE
SOST_clean<-SOST[,c(1,2,7,5)]

Chr_pos<-fread(paste("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim"),head=FALSE)
Chr_pos$chr<-paste("chr",Chr_pos$V1,sep="")
Chr_pos_clean<-Chr_pos[,c(2,7,4)]

merge<-merge(Chr_pos_clean,SOST_clean,by.x="V2",by.y="rsids")

colnames(merge)<-c("SNPID","CHR","POS","Exp_A1","Z_SOST","V_SOST")

write.table(merge,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS_PW/SOST_clean.txt"),row.names=F,sep="\t",quote=FALSE)
#############
#需要根据bed过滤超过阈值的snp
module load R/3.6.3
R

library(data.table)
library(dplyr)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS_PW/shell/EUR_fourier_ls_all.bed",head=FALSE)

trait<-c("chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10","chr11","chr12","chr13","chr14",
"chr15","chr16","chr17","chr18","chr19","chr20","chr21","chr22")

newdata=matrix(,ncol=3)
colnames(newdata) <- c("chr","start","end")

for(i in 1:22){
    tem<-filter(.data=A,V1==trait[i])
    info<-data.frame(trait[i],min(tem$V2),max(tem$V3))
    colnames(info)<-c("chr","start","end")
    newdata<-rbind(newdata,info)
}
newdata<-na.omit(newdata)
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS_PW/shell/EUR_fourier_ls_all_clean.txt",sep=""),row.names=F,sep="\t",quote=FALSE)
#############
module load R/3.6.3
R

library(data.table)
library(dplyr)
trait<-c("SOST","AF","AS","CAD","eBMD","HF","eBMD_UKB")

SOST<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS_PW/SOST_clean.txt"))

for(i in 2:7){
    A<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/",trait[i],"_clean.txt",sep=""))
    A$Z<-A$beta/A$se
    A_clean<-A[,c(1,2,3,7,5)]
    
    merge<-merge(SOST,A_clean,by.x="SNPID",by.y="SNP")

    merge_con<-merge[merge$Exp_A1==merge$A1,]
    merge_con$Out_Z_final<-merge_con$Z
    merge_incon<-merge[merge$Exp_A1==merge$A2,]
    merge_incon$Out_Z_final<-merge_incon$Z*-1

    merge_com<-rbind(merge_con,merge_incon)
    merge_com_clean<-merge_com[,c(1:3,5:6,11,10)]

    name_1<-paste("Z",trait[i],sep="_")
    name_2<-paste("V",trait[i],sep="_")

    colnames(merge_com_clean)<-c("SNPID","CHR","POS","Z_SOST","V_SOST",name_1,name_2)
    merge_com_clean_1_22<-filter(.data=merge_com_clean,CHR!="chr23")
    
    GWASPW_chr<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS_PW/shell/EUR_fourier_ls_all_clean.txt")

    merge_com_clean_1_22_filter=matrix(,ncol=7)
    colnames(merge_com_clean_1_22_filter) <- c("SNPID","CHR","POS","Z_SOST","V_SOST",name_1,name_2)
    
    for(m in 1:22){
        tem<-GWASPW_chr[m,]
        data_tem<-filter(.data=merge_com_clean_1_22,CHR==tem$chr&POS>=tem$start&POS<=tem$end)
        merge_com_clean_1_22_filter<-rbind(merge_com_clean_1_22_filter,data_tem)
    }
    
    merge_com_clean_1_22_filter<-na.omit(merge_com_clean_1_22_filter)

    merge_com_clean_1_22_filter$CHR<-factor(merge_com_clean_1_22_filter$CHR,levels=c("chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10","chr11","chr12",
    "chr13","chr14","chr15","chr16","chr17","chr18","chr19","chr20","chr21","chr22"))

    merge_com_clean_1_22_filter<-merge_com_clean_1_22_filter[order(merge_com_clean_1_22_filter$CHR,as.numeric(merge_com_clean_1_22_filter$POS)),]
    
    merge_com_clean_1_22_filter<-merge_com_clean_1_22_filter[!duplicated(merge_com_clean_1_22_filter$SNPID),]

    name_3<-paste("SOST",trait[i],sep="_")

    write.table(merge_com_clean_1_22_filter,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS_PW/",name_3,"/",name_3,"_clean.txt",sep=""),row.names=F,sep="\t",quote=FALSE)
}

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS_PW/shell
bash gzip.sh
bash gwas_pw.sh

rm(list=ls())
gc()

library(data.table)
library(dplyr)
trait<-c("SOST","AF","AS","CAD","HF","eBMD_UKB","eBMD")

newdata=matrix(,ncol=10)
colnames(newdata) <- c("chunk","NSNP","chr","st","sp","PPA_1","PPA_2","PPA_3","PPA_4","trait")

for(i in 2:6){
    B<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\SOST_",trait[i],"_GWASPW.segbfs",sep=""))
    B_sig<-filter(.data=B,PPA_3>0.5|PPA_4>0.5)
    B_sig$trait<-trait[i]
    B_sig_clean<-B_sig[,c(1:5,16:20)]
    newdata<-rbind(newdata,B_sig_clean)
}
newdata<-na.omit(newdata)

table(newdata$trait)

write.table(newdata,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\PPA3_4_combined.txt",row.names=F,sep="\t",quote=FALSE)

newdata_2=matrix(,ncol=13)
colnames(newdata_2) <- c("chunk","NSNP","chr","st","sp","PPA_1","PPA_2","PPA_3","PPA_4","trait","order_final","stat_final","end_final")

ori<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\EUR_fourier_ls_all.bed"))
ori$order<-1:nrow(ori)
for (i in 1:nrow(newdata)){
    tem<-newdata[i,]
    tem_2<-filter(.data=ori,V1==tem$chr&V2<=tem$st&V3>=tem$sp)

    tem$order_final<-tem_2$order
    tem$stat_final<-tem_2$V2
    tem$end_final<-tem_2$V3

    newdata_2<-rbind(newdata_2,tem)
}
newdata_2<-na.omit(newdata_2)
table<-table(newdata_2$order_final,newdata_2$trait)
write.table(table,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\PPA3_4_combined_table.txt",row.names=T,sep="\t",quote=FALSE)
#手动add order_final
write.table(newdata_2,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\PPA3_4_combined_addINFO.txt",row.names=F,sep="\t",quote=FALSE)

for(i in 2:6){
    A<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\SOST_",trait[i],"_GWASPW.segbfs",sep=""))
    A_sig<-filter(.data=A,PPA_3>=0.9)
    print(nrow(A_sig))
}
####################################################################
rm(list=ls())
gc()

library(data.table)
library(dplyr)
trait<-c("SOST","AF","AS","CAD","HF","eBMD_UKB","eBMD")

A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\PPA3_4_combined_addINFO.txt")
A_clean<-A[,c(11,3,12:13)]
A_clean<-unique(A_clean)

B<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\PPA3_4_combined_table.txt",fill=TRUE)
B_eBMD<-filter(.data=B,eBMD_UKB==1)

GENE_anno<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\magma\\NCBI37.3.gene.loc")
GENE_anno$chr<-paste("chr",GENE_anno$V2,sep="")

newdata_2=matrix(,ncol=6)
colnames(newdata_2) <- c("V2","V3","V4","V6","order_final","trait")

for(i in c(2,4,5)){
    B_eBMD_out<-subset(B_eBMD,select=c("order_final",trait[i],"eBMD_UKB"))
    B_eBMD_out_overlap<-filter(B_eBMD_out,B_eBMD_out[,2]==1)
    C<-merge(A_clean,B_eBMD_out_overlap,by="order_final")

    newdata_1=matrix(,ncol=5)
    colnames(newdata_1) <- c("V2","V3","V4","V6","order_final")

    for(m in 1:nrow(C)){
        tem<-C[m,]
        candidate_1<-filter(.data=GENE_anno,chr==tem$chr&V3>=tem$stat_final&V3<=tem$end_final)
        candidate_2<-filter(.data=GENE_anno,chr==tem$chr&V4>=tem$stat_final&V4<=tem$end_final)
        candidate_combined<-rbind(candidate_1,candidate_2)
        candidate_combined<-unique(candidate_combined)
        candidate_combined_clean<-candidate_combined[,c(2:4,6)]
        candidate_combined_clean$order_final<-tem$order_final
        newdata_1<-rbind(newdata_1,candidate_combined_clean)
    }
    newdata_1<-na.omit(newdata_1)
    newdata_1$trait<-trait[i]
    newdata_2<-rbind(newdata_2,newdata_1)
}
newdata_2<-na.omit(newdata_2)
write.table(newdata_2,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\PPA3_4_eBMD_UKB_combined_candidateGene.txt",row.names=F,sep="\t",quote=FALSE)
####################################################################
rm(list=ls())
gc()

library(data.table)
library(dplyr)

A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\PPA3_4_eBMD_UKB_combined_candidateGene.txt")
A_AF<-filter(.data=A,trait=="AF")
A_AF_clean<-A_AF[,c("V6")]

B<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\magma\\SOST_AF_eBMD_UKB_MAGMA_overlap_annotated.txt")
B_clean<-B[,c(6)]

C<-merge(A_AF_clean,B_clean,by="V6")
C_add<-merge(C,A_AF,by="V6")
C_add_clean<-C_add[,c(1:4)]

write.table(C_add_clean,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\overlap_eBMD_UKB_magma_gwaspw.txt",row.names=F,sep="\t",quote=FALSE)

A_AF_clean_2<-A_AF[,c(1:4)]
B_clean_2<-B[,c(2:4,6)]
C_new<-rbind(A_AF_clean_2,B_clean_2)
C_new<-unique(C_new)
write.table(C_new,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\combined_magma_gwaspw.txt",row.names=F,sep="\t",quote=FALSE)

####################################################################
rm(list=ls())
gc()

SOST_AF<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\magma\\SOST_AF_MAGMA_FDRsig.txt",sep=""))
SOST_eBMD<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\magma\\SOST_eBMD_UKB_MAGMA_FDRsig.txt",sep=""))

SOST_AF_clean<-SOST_AF[,1]
SOST_eBMD_clean<-SOST_eBMD[,1]

overlap<-merge(SOST_AF_clean,SOST_eBMD_clean,by="GENE")

GENE_anno<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\magma\\NCBI37.3.gene.loc")

overlap_anno<-merge(overlap,GENE_anno,by.x="GENE",by.y="V1")
write.table(overlap_anno,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\magma\\SOST_AF_eBMD_UKB_MAGMA_overlap_annotated.txt",row.names=F,sep="\t",quote=FALSE)
###########################################################
rm(list=ls())
gc()

library(data.table)
library(dplyr)
A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_SMR.ma")
A<-na.omit(A)
A<-filter(.data=A,Pval<5e-08)
#A_EA_nor<-filter(.data=A,effectAllele=="A"|effectAllele=="G"|effectAllele=="C"|effectAllele=="T")
#A_EA_NEA_nor<-filter(.data=A_EA_nor,otherAllele=="A"|otherAllele=="G"|otherAllele=="C"|otherAllele=="T")
#colnames(A_EA_NEA_nor)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","P")
#write.table(A_EA_NEA_nor,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_clean_sig.txt",row.names=F,sep="\t",quote=FALSE)
colnames(A)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","P")
write.table(A,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_clean_sig.txt",row.names=F,sep="\t",quote=FALSE)

/storage/zhenghoufengLab/share/software/plink/plink \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/SOST_clean_sig.txt \
--bfile  /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--clump-r2 0.1 \
--clump-kb 250 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/SOST_ind

rm(list=ls())
gc()

library(data.table)
library(MendelianRandomization)
A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_ind.clumped")
A_clean<-A[,3]

B<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_clean_sig.txt")
B<-merge(B,A_clean,by.x="SNP",by.y="SNP")

trait<-c("eBMD","AF","AS","CAD","HF")

newdata=matrix(,ncol=8)
colnames(newdata) <- c("SNPs","beta", "se", "P_value","P_intercept", "Qrs","Exposure","outcome_N")

for(i in 1:5){
    tem<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\",trait[i],"_clean.txt",sep=""))
    tem<-merge(tem,B,by="SNP")
    
    tem_con<-tem[tem$Exp_A1==tem$A1,]
    tem_con$Out_beta<-tem_con$beta
    tem_incon<-tem[tem$Exp_A1==tem$A2,]
    tem_incon$Out_beta<-tem_incon$beta*-1
    
    tem_combined<-rbind(tem_con,tem_incon)
    ##IVW random##
    a=mr_ivw(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se),model = "random")
    ##IVW fixed##
    b=mr_ivw(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se),model = "fixed")
    ##mr egger##
    c=mr_egger(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se))
    ##weighted median##
    d=mr_median(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se), weighting = "weighted", iterations = 1000)
    re=list(a$SNPs,a$Estimate,a$StdError,a$Pvalue,NA,a$Heter.Stat[2],"SOST",trait[i],
            b$SNPs,b$Estimate,b$StdError,b$Pvalue,NA,b$Heter.Stat[2],"SOST",trait[i],
            c$SNPs,c$Estimate,c$StdError.Est,c$Pvalue.Est,c$Pvalue.Int,NA,"SOST",trait[i],
            d$SNPs,d$Estimate,d$StdError,d$Pvalue,NA,NA,"SOST",trait[i])
    rownames = c("IVW_random", "IVW_fixed", "MR-Egger", "Weighted_median")
    colnames = c("SNPs","beta", "se", "P_value","P_intercept", "Qrs","Exposure","outcome_N")
    
    result <- matrix(re, nrow = 4, byrow = TRUE,dimnames = list(rownames, colnames))
    newdata<-rbind(result,newdata)
}
write.table(newdata,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_outcome_17_MR.txt",row.names=F,sep="\t",quote=FALSE)




##################
library(data.table)
library(MendelianRandomization)
A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_ind.clumped")
A_clean<-A[,3]

B<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_clean_sig.txt")
B<-merge(B,A_clean,by.x="SNP",by.y="SNP")

tem<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\eBMD_clean.txt",sep=""))
tem<-merge(tem,B,by="SNP")
    
tem_con<-tem[tem$Exp_A1==tem$A1,]
tem_con$Out_beta<-tem_con$beta
tem_incon<-tem[tem$Exp_A1==tem$A2,]
tem_incon$Out_beta<-tem_incon$beta*-1

tem_combined<-rbind(tem_con,tem_incon)
write.table(tem_combined,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_eBMD_merge.txt",row.names=F,sep="\t",quote=FALSE)

#select E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\sost_newIVs.txt


rm(list=ls())
gc()

library(data.table)
library(MendelianRandomization)
A_clean<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\sost_newIVs.txt")

B<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_clean_sig.txt")
B<-merge(B,A_clean,by.x="SNP",by.y="SNP")

trait<-c("eBMD","AF","AS","CAD","HF")

newdata=matrix(,ncol=8)
colnames(newdata) <- c("SNPs","beta", "se", "P_value","P_intercept", "Qrs","Exposure","outcome_N")

for(i in 1:5){
    tem<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\",trait[i],"_clean.txt",sep=""))
    tem<-merge(tem,B,by="SNP")
    
    tem_con<-tem[tem$Exp_A1==tem$A1,]
    tem_con$Out_beta<-tem_con$beta
    tem_incon<-tem[tem$Exp_A1==tem$A2,]
    tem_incon$Out_beta<-tem_incon$beta*-1
    
    tem_combined<-rbind(tem_con,tem_incon)
    ##IVW random##
    a=mr_ivw(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se),model = "random")
    ##IVW fixed##
    b=mr_ivw(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se),model = "fixed")
    ##mr egger##
    c=mr_egger(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se))
    ##weighted median##
    d=mr_median(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se), weighting = "weighted", iterations = 1000)
    re=list(a$SNPs,a$Estimate,a$StdError,a$Pvalue,NA,a$Heter.Stat[2],"SOST",trait[i],
            b$SNPs,b$Estimate,b$StdError,b$Pvalue,NA,b$Heter.Stat[2],"SOST",trait[i],
            c$SNPs,c$Estimate,c$StdError.Est,c$Pvalue.Est,c$Pvalue.Int,NA,"SOST",trait[i],
            d$SNPs,d$Estimate,d$StdError,d$Pvalue,NA,NA,"SOST",trait[i])
    rownames = c("IVW_random", "IVW_fixed", "MR-Egger", "Weighted_median")
    colnames = c("SNPs","beta", "se", "P_value","P_intercept", "Qrs","Exposure","outcome_N")
    
    result <- matrix(re, nrow = 4, byrow = TRUE,dimnames = list(rownames, colnames))
    newdata<-rbind(result,newdata)
}
write.table(newdata,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_newIVs_outcome_MR.txt",row.names=F,sep="\t",quote=FALSE)
#############################
#new MR
rm(list=ls())
gc()

library(data.table)
A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\trunk.txt")


C<-merge(A,B,by.x="trunk",by.y="chunk")
C<-unique(C)
write.table(C,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\trunk_addpos.txt",row.names=F,sep="\t",quote=FALSE)
#
A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\trunk_addpos.txt")
GENE_anno<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\magma\\NCBI37.3.gene.loc")

trait<-c("AF","AS","CAD","HF")

for(i in 1:4){
    tem<-subset(A,select=c(trunk,trait[i],chr,st,sp))
}
################################################################
module load R/3.6.3
R

library(data.table)
A<-fread("/storage/zhenghoufengLab/share/database/UKB/Genotype/biobank/QC/MAF/UKB_MAF.txt")
A_clean<-A[,c(2,5)]
B<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/eBMD_UKB_clean.txt")
C<-merge(B,A_clean,by="SNP")
C$N<-379259
C_clean<-C[,c(1:3,7,4:6,8)]
colnames(C_clean)<-c("SNP","A1","A2","freq","b","se","p","N")
write.table(C_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/eBMD_UKB_SMR.ma",row.names=F,sep="\t",quote=FALSE)

/storage/zhenghoufengLab/qianyu/Software/SMR/smr_Linux \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--gwas-summary /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/eBMD_UKB_SMR.ma \
--beqtl-summary /storage/zhenghoufengLab/qianyu/data/eQTL/eQTLGEN/cis-eQTLs-full_eQTLGen_AF_incl_nr_formatted_20191212.new.txt_besd-dense \
--peqtl-smr 5e-8 \
--ld-upper-limit 0.9 \
--ld-lower-limit 0.05 \
--peqtl-heidi 1.57e-3 \
--heidi-min-m 3 \
--heidi-max-m 20 \
--cis-wind 2000 \
--thread-num 5 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/eBMD_UKB_eqtlgen

/storage/zhenghoufengLab/qianyu/Software/SMR/smr_Linux \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--gwas-summary /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/eBMD_UKB_SMR.ma \
--beqtl-summary /storage/zhenghoufengLab/qianyu/data/eQTL/GTEx_V7_cis_eqtl_summary/Whole_Blood \
--peqtl-smr 5e-8 \
--ld-upper-limit 0.9 \
--ld-lower-limit 0.05 \
--peqtl-heidi 1.57e-3 \
--heidi-min-m 3 \
--heidi-max-m 20 \
--cis-wind 2000 \
--thread-num 5 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/eBMD_UKB_GTExblood

/storage/zhenghoufengLab/qianyu/Software/SMR/smr_Linux \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--gwas-summary /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/eBMD_UKB_SMR.ma \
--beqtl-summary /storage/zhenghoufengLab/qianyu/data/eQTL/GTEx_V7_cis_eqtl_summary/Artery_Tibial \
--peqtl-smr 5e-8 \
--ld-upper-limit 0.9 \
--ld-lower-limit 0.05 \
--peqtl-heidi 1.57e-3 \
--heidi-min-m 3 \
--heidi-max-m 20 \
--cis-wind 2000 \
--thread-num 5 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/eBMD_UKB_AT

/storage/zhenghoufengLab/qianyu/Software/SMR/smr_Linux \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--gwas-summary /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/SOST_SMR.txt \
--beqtl-summary /storage/zhenghoufengLab/qianyu/data/eQTL/GTEx_V7_cis_eqtl_summary/Artery_Tibial \
--peqtl-smr 5e-8 \
--ld-upper-limit 0.9 \
--ld-lower-limit 0.05 \
--peqtl-heidi 1.57e-3 \
--heidi-min-m 3 \
--heidi-max-m 20 \
--cis-wind 2000 \
--thread-num 5 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/SOST_AT

/storage/zhenghoufengLab/qianyu/Software/SMR/smr_Linux \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--gwas-summary /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/SOST_SMR.txt \
--beqtl-summary /storage/zhenghoufengLab/qianyu/data/eQTL/eQTLGEN/cis-eQTLs-full_eQTLGen_AF_incl_nr_formatted_20191212.new.txt_besd-dense \
--peqtl-smr 5e-8 \
--ld-upper-limit 0.9 \
--ld-lower-limit 0.05 \
--peqtl-heidi 1.57e-3 \
--heidi-min-m 3 \
--heidi-max-m 20 \
--cis-wind 2000 \
--thread-num 5 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/SOST_eqtlgen

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost
awk '{print $4"\t"$5"\t"$6"\t"$12"\t"$7"\t"$10"\t"$8"\t"$11}' 13101_60_SOST_SOST.txt > /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/SOST_SMR.ma
#rename title as SNP A1 A2 freq b se p N
module load R/3.6.3
R

library(data.table)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/SOST_SMR.ma")
A<-na.omit(A)
#colnames(A)<-c("SNP","A1","A2","freq","b","se","p","N")
write.table(A,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/SOST_SMR.ma",row.names=F,sep="\t",quote=FALSE)
##################################
/storage/zhenghoufengLab/qianyu/Software/SMR/smr_Linux \
--bfile /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--gwas-summary /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/eBMD_UKB_SMR.ma \
--beqtl-summary /storage/zhenghoufengLab/qianyu/data/eQTL/GTEx_V7_cis_eqtl_summary/Whole_Blood \
--peqtl-smr 5e-8 \
--ld-upper-limit 0.9 \
--ld-lower-limit 0.05 \
--peqtl-heidi 1.57e-3 \
--heidi-min-m 3 \
--heidi-max-m 20 \
--cis-wind 2000 \
--thread-num 5 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/eBMD_UKB_GTExblood
##################################
rm(list=ls())
gc()

library(data.table)

A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\combined_magma_gwaspw.txt")
B<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\SMR\\Testis.epi")
B_clean<-B[,c(2,5)]
C<-merge(A,B_clean,by.x="V6",by.y="V5",all.x=TRUE)
write.table(C,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\combined_magma_gwaspw_ENSG.txt",row.names=F,sep="\t",quote=FALSE)
#手动清理 去除小数点后
#手动加sost combined_magma_gwaspw_ENSG_addSOST
##################################
rm(list=ls())
gc()
A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\combined_magma_gwaspw_ENSG.txt")
A_clean<-A[,c(1,5)]

trait<-c("AT","GTExblood","eqtlgen")

newdata=matrix(,ncol=8)
colnames(newdata) <- c("Gene","ENSG","b_SMR","se_SMR","p_SMR","p_HEIDI","pheno","tissue")

for (n in 1:2){
    smr<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\SMR\\eBMD_UKB_",trait[n],".smr",sep=""))
    smr_clean<-smr[,c(3,17:20)]
    tem<-merge(A_clean,smr_clean,by="Gene",all.x=TRUE)
    tem$pheno<-"eBMD_UKB"
    tem$tissue<-trait[n]
    newdata<-rbind(newdata,tem)
}

for (n in 3:3){
    smr<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\SMR\\eBMD_UKB_",trait[n],".smr",sep=""))
    smr_clean<-smr[,c(3,17:20)]
    tem<-merge(A_clean,smr_clean,by.x="ENSG",by.y="Gene",all.x=TRUE)
    tem$pheno<-"eBMD_UKB"
    tem$tissue<-trait[n]
    tem<-tem[,c(2,1,3:8)]
    newdata<-rbind(newdata,tem)
}
write.table(newdata,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\SMR_eBMD_UKB_combined_GWASPW_MAGMA.txt",row.names=F,sep="\t",quote=FALSE)
##################
rm(list=ls())
gc()

A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\combined_magma_gwaspw_ENSG.txt")
A_clean<-A[,c(1,5)]

trait<-c("GTEx_Artery_Aorta_whole","GTEx_Artery_Coronary_whole","GTEx_blood_whole","GTEx_Heart_Atrial_Appendage_whole","GTEx_Heart_Left_Ventricle_whole","eqtlgen_whole")

newdata=matrix(,ncol=8)
colnames(newdata) <- c("Gene","ENSG","b_SMR","se_SMR","p_SMR","p_HEIDI","pheno","tissue")

for (n in 1:5){
    smr<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\SMR\\AF_",trait[n],".smr",sep=""))
    smr_clean<-smr[,c(3,17:20)]
    tem<-merge(A_clean,smr_clean,by="Gene",all.x=TRUE)
    tem$pheno<-"AF"
    tem$tissue<-trait[n]
    newdata<-rbind(newdata,tem)
}

for (n in 6:6){
    smr<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\SMR\\AF_",trait[n],".smr",sep=""))
    smr_clean<-smr[,c(3,17:20)]
    tem<-merge(A_clean,smr_clean,by.x="ENSG",by.y="Gene",all.x=TRUE)
    tem$pheno<-"AF"
    tem$tissue<-trait[n]
    tem<-tem[,c(2,1,3:8)]
    newdata<-rbind(newdata,tem)
}
write.table(newdata,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\SMR_AF_combined_GWASPW_MAGMA.txt",row.names=F,sep="\t",quote=FALSE)
##################
rm(list=ls())
gc()

library(data.table)
library(dplyr)

A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\combined_magma_gwaspw_ENSG.txt")
A<-na.omit(A)

newdata=matrix(,ncol=10)
colnames(newdata) <- c("Gene","ENSG","b_SMR","se_SMR","p_SMR","p_HEIDI","pheno","tissue","order","P_SMR_FDR")

trait<-c("AT","GTExblood","eqtlgen")
for (i in 1:3){
tem<-filter(.data=A,tissue==trait[i])
tem<-tem[order(tem$p_SMR)]
tem$order<-1:nrow(tem)
tem$P_SMR_FDR<-tem$p_SMR*nrow(tem)/tem$order
tem_sig<-filter(.data=tem,P_SMR_FDR<0.05&p_HEIDI>0.05)
newdata<-rbind(newdata,tem_sig)
}
newdata<-na.omit(newdata)

A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\SMR\\SMR_AF_combined_GWASPW_MAGMA.txt")
A<-na.omit(A)

trait<-c("GTEx_Artery_Aorta_whole","GTEx_Artery_Coronary_whole","GTEx_blood_whole","GTEx_Heart_Atrial_Appendage_whole","GTEx_Heart_Left_Ventricle_whole","eqtlgen_whole")
for (i in 1:6){
tem<-filter(.data=A,tissue==trait[i])
tem<-tem[order(tem$p_SMR)]
tem$order<-1:nrow(tem)
tem$P_SMR_FDR<-tem$p_SMR*nrow(tem)/tem$order
tem_sig<-filter(.data=tem,P_SMR_FDR<0.05&p_HEIDI>0.05)
newdata<-rbind(newdata,tem_sig)
}
table<-table(newdata$Gene,newdata$pheno)

write.table(newdata,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\SMR_AF_combined_FDRsig_GWASPW_MAGMA.txt",row.names=F,sep="\t",quote=FALSE)
write.table(table,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS_PW\\new\\SMR_AF_combined_FDRsig_GWASPW_MAGMA_table.txt",row.names=T,sep="\t",quote=FALSE)
########################
cd /storage/zhenghoufengLab/qianyu/Software/annovar
perl annotate_variation.pl -geneanno -dbtype refGene -out b4 -buildver hg19 example/b4.avinput humandb/
########################
module load R/3.6.3
R

rm(list=ls())

library(CMplot)
library(data.table)
library(dplyr)
trait<-c("AF","AS","CAD","eBMD_UKB","HF","SOST")

for(n in 1:3){
setwd(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/Manplot/",trait[n],"/",sep=""))

A<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/",trait[n],"_clean_Z.txt",sep=""))
B<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim")
B_clean<-B[,c(2,1,4)]
Man_Plot<-merge(B_clean,A,by.x="V2",by.y="SNP")
colnames(Man_Plot)<-c("SNP","Chromosome","Position","trait1")
Man_Plot$trait1<-as.numeric(Man_Plot$trait1)
Man_Plot<-filter(.data=Man_Plot,trait1<1&trait1>0)
Man_Plot$Chromosome<-factor(Man_Plot$Chromosome)
Man_Plot$SNP<-factor(Man_Plot$SNP)

CMplot(Man_Plot,plot.type=c("q"),LOG10=TRUE,threshold=NULL,chr.den.col=NULL,file="jpg",memo="",dpi=400,
,file.output=TRUE,verbose=TRUE)
CMplot(Man_Plot,plot.type="m",threshold=c(5e-8,1e-6),amplify=FALSE,threshold.lty=c(1,2),threshold.col=c("red","blue"),signal.line=1,signal.col=c("red","green"),
 bin.size=1e6,outward=FALSE,file="jpg",memo="",dpi=400,file.output=TRUE,verbose=TRUE)
}


for(n in 4:6){
setwd(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/Manplot/",trait[n],"/",sep=""))

A<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/",trait[n],"_clean_Z.txt",sep=""))
B<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim")
B_clean<-B[,c(2,1,4)]
Man_Plot<-merge(B_clean,A,by.x="V2",by.y="SNP")
colnames(Man_Plot)<-c("SNP","Chromosome","Position","trait1")
Man_Plot$trait1<-as.numeric(Man_Plot$trait1)
Man_Plot<-filter(.data=Man_Plot,trait1<1&trait1>0)
Man_Plot$Chromosome<-factor(Man_Plot$Chromosome)
Man_Plot$SNP<-factor(Man_Plot$SNP)

CMplot(Man_Plot,plot.type=c("q"),LOG10=TRUE,threshold=NULL,chr.den.col=NULL,file="jpg",memo="",dpi=400,
,file.output=TRUE,verbose=TRUE)
CMplot(Man_Plot,plot.type="m",threshold=c(5e-8,1e-6),amplify=FALSE,threshold.lty=c(1,2),threshold.col=c("red","blue"),signal.line=1,signal.col=c("red","green"),
 bin.size=1e6,outward=FALSE,file="jpg",memo="",dpi=400,file.output=TRUE,verbose=TRUE)
}
####################################

/storage/zhenghoufengLab/share/software/plink/plink \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/Z_correlation/eBMD_UKB_clean_Z.txt \
--bfile  /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump-r2 0.1 \
--clump-kb 10000 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/Manplot/GW_eBMD_UKB_ind

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/Manplot/
bash GW_clump.sh
####################################
rm(list=ls())

library(data.table)
library(dplyr)
trait<-c("AF","AS","CAD","eBMD_UKB","HF","SOST")

newdata=matrix(,ncol=2)
colnames(newdata) <- c("SNP","label")

for(n in 1:6){
    A<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS\\Manplot\\GW_",trait[n],"_ind.clumped",sep=""))
    A_clean<-A[,3]
    A_clean$label<-trait[n]
    newdata<-rbind(newdata,A_clean)
}
newdata<-na.omit(newdata)
write.table(newdata,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS\\Manplot\\GW_ind_combined.txt",row.names=F,sep="\t",quote=FALSE)
####################################
/storage/zhenghoufengLab/share/software/plink/plink \
--bfile  /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--extract /storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/Manplot/GW_ind_combined_SNP.txt \
--r2 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/GWAS/Manplot/GW_ind_combined_SNP

rm(list=ls())

library(data.table)
library(dplyr)

A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS\\Manplot\\GW_ind_combined_SNP.ld")
B<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS\\Manplot\\GW_ind_combined.txt")
colnames(B)<-c("SNP_A","label_A")
C_1<-merge(A,B,by="SNP_A")

colnames(B)<-c("SNP_B","label_B")
C_2<-merge(C_1,B,by="SNP_B")
write.table(C_2,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS\\Manplot\\GW_ind_combined_LD.txt",row.names=F,sep="\t",quote=FALSE)
#############
rm(list=ls())

library(data.table)
library(dplyr)
trait<-c("AF","AS","CAD","eBMD_UKB","HF","SOST")

newdata=matrix(,ncol=5)
colnames(newdata) <- c("SNP","CHR","BP","P","label")

for(n in 1:6){
    A<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS\\Manplot\\GW_",trait[n],"_ind.clumped",sep=""))
    A_clean<-A[,c(3,1,4,5)]
    A_clean$label<-trait[n]
    newdata<-rbind(newdata,A_clean)
}
newdata<-na.omit(newdata)

newdata_2=matrix(,ncol=9)
colnames(newdata_2) <- c("SNP","CHR","BP","P","label","sost_snp","sost_chr","sost_pos","sost_p")

sost<-filter(.data=newdata,label=="SOST")
other<-filter(.data=newdata,label!="SOST")
for(n in 1:nrow(sost)){
    tem<-sost[n,]
    tem$lower<-tem$BP-1000*1000*10
    tem$high<-tem$BP+1000*1000*10
    tem_2<-filter(.data=other,CHR==tem$CHR&BP>=tem$lower&BP<=tem$high)
    tem_2$sost_snp<-tem$SNP
    tem_2$sost_chr<-tem$CHR
    tem_2$sost_pos<-tem$BP
    tem_2$sost_p<-tem$P
    newdata_2<-rbind(newdata_2,tem_2)
}
newdata_2<-na.omit(newdata_2)
write.table(newdata_2,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\GWAS\\Manplot\\GW_ind_combined_pos_overlap.txt",row.names=F,sep="\t",quote=FALSE)
#################################
#new MR
A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\new_pQTL\\13101_60_SOST_SOST.txt")
#12      460377  561892  +       B4GALNT3
#5kb 12 455377 566892
A<-filter(.data=A,Chrom=="chr12"&Pos>=455377&Pos<=566892)
A_1<-filter(.data=A,effectAllele=="A"|effectAllele=="T"|effectAllele=="C"|effectAllele=="G")
A_2<-filter(.data=A_1,otherAllele=="A"|otherAllele=="T"|otherAllele=="C"|otherAllele=="G")
A_2<-A_2[order(A_2[,8]),]
A_2$N<-1:nrow(A_2)
A_2$FDR_P<-A_2$Pval*nrow(A_2)/A_2$N
A_2_sig<-filter(.data=A_2,FDR_P<0.05)
A_2_sig_clean<-A_2_sig[,c(4,8)]
colnames(A_2_sig_clean)<-c("SNP","P")
write.table(A_2_sig_clean,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\tem.txt",row.names=F,sep="\t",quote=FALSE)

/storage/zhenghoufengLab/share/software/plink/plink \
--clump /storage/zhenghoufengLab/qianyu/tem/tem.txt \
--bfile  /storage/zhenghoufengLab/qianyu/Software/g1000_eur \
--clump-r2 0.1 \
--clump-kb 250 \
--clump-p1 0.1 \
--out /storage/zhenghoufengLab/qianyu/tem/tem

clumped<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\tem.clumped")
clumped_clean<-clumped[,3]
C<-merge(clumped_clean,A_2_sig,by.x="SNP",by.y="rsids")
C_clean<-C[,c(1:3,5:6,7,10,8,13)]
colnames(C_clean)<-c("SNP","chr","pos","Exp_A1","Exp_A2","Exp_beta","Exp_se","P","FDR_P")
write.table(C_clean,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\sost_exp_cisB4.txt",row.names=F,sep="\t",quote=FALSE)
####################
rm(list=ls())
gc()

library(data.table)
library(MendelianRandomization)
B<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\sost_exp_cisB4.txt")


trait<-c("eBMD_UKB","AF","AS","CAD","HF")

newdata=matrix(,ncol=8)
colnames(newdata) <- c("SNPs","beta", "se", "P_value","P_intercept", "Qrs","Exposure","outcome_N")

for(i in 1:5){
    tem<-fread(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\",trait[i],"_clean.txt",sep=""))
    tem<-merge(tem,B,by="SNP")
    
    tem_con<-tem[tem$Exp_A1==tem$A1,]
    tem_con$Out_beta<-tem_con$beta
    tem_incon<-tem[tem$Exp_A1==tem$A2,]
    tem_incon$Out_beta<-tem_incon$beta*-1
    
    tem_combined<-rbind(tem_con,tem_incon)
    ##IVW random##
    a=mr_ivw(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se),model = "random")
    ##IVW fixed##
    b=mr_ivw(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se),model = "fixed")
    ##mr egger##
    c=mr_egger(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se))
    ##weighted median##
    d=mr_median(mr_input(bx = tem_combined$Exp_beta, bxse = tem_combined$Exp_se, by = tem_combined$Out_beta, byse = tem_combined$se), weighting = "weighted", iterations = 1000)
    re=list(a$SNPs,a$Estimate,a$StdError,a$Pvalue,NA,a$Heter.Stat[2],"SOST",trait[i],
            b$SNPs,b$Estimate,b$StdError,b$Pvalue,NA,b$Heter.Stat[2],"SOST",trait[i],
            c$SNPs,c$Estimate,c$StdError.Est,c$Pvalue.Est,c$Pvalue.Int,NA,"SOST",trait[i],
            d$SNPs,d$Estimate,d$StdError,d$Pvalue,NA,NA,"SOST",trait[i])
    rownames = c("IVW_random", "IVW_fixed", "MR-Egger", "Weighted_median")
    colnames = c("SNPs","beta", "se", "P_value","P_intercept", "Qrs","Exposure","outcome_N")
    
    result <- matrix(re, nrow = 4, byrow = TRUE,dimnames = list(rownames, colnames))
    newdata<-rbind(result,newdata)
}
write.table(newdata,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\MR\\SOST_cisB4IVs_outcome_MR.txt",row.names=F,sep="\t",quote=FALSE)
##################################################################################################

rm(list=ls())

EurPan<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim")
EurPan<-EurPan[,c(2,1,4)]

CVD<-c("AF","CAD","AS","HF")

for(n in 2:4){
    A<-fread(paste("/storage/zhenghoufengLab/qianyu/project/RA_CVD/SMR/",CVD[n],"_SMR.ma",sep=""))
    A<-merge(A,EurPan,by.x="SNP",by.y="V2")
    A$Z<-A$b/A$se
    A_clean<-A[,c(1,9,10,7,2,3,8,5,6,4,11)]
    colnames(A_clean)<-c("SNP","CHR","BP","PVAL","A1","A2","N","BETA","SE","FRQ","Z")
    write.table(A_clean,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/mixer/",CVD[n],"_mixer.txt",sep=""),sep="\t",quote=F,row.names=F)
}
#####################
EurPan<-fread("/storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni.bim")
EurPan<-EurPan[,c(2,1,4)]

A<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/SMR/eBMD_UKB_SMR.ma"))
A<-merge(A,EurPan,by.x="SNP",by.y="V2")
A$Z<-A$b/A$se
A_clean<-A[,c(1,9,10,7,2,3,8,5,6,4,11)]
colnames(A_clean)<-c("SNP","CHR","BP","PVAL","A1","A2","N","BETA","SE","FRQ","Z")
write.table(A_clean,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/mixer/eBMD_UKB_mixer.txt"),sep="\t",quote=F,row.names=F)
######################################################################
gzip *.txt
#####################
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/mixer/shell/
bash generate_S1_mixer.sh
bash generate_S2_mixer.sh
bash generate_S3_mixer.sh
bash generate_S4_mixer.sh
############################################################################################################################################

############################################################################################################################################
############################################################################################################################################
#observational 
#cvd infor
rm(list=ls())

library(data.table)
A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\cohort data5_补充随访时间2.csv")
A_clean<-A[,c("ID","AF_status","HF_status","CAD_status","stroke_status","CVD_overall_status","AF_time2","HF_time2","CAD_time2","stroke_time2","CVD_overall_time2")]
write.table(A_clean,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\CVD_cohort_sun.txt",quote=F,row.names=F,sep="\t")
#####################
#cov infor
rm(list=ls())

library(data.table)
A<-fread("E:\\PHD\\Project 1 sleep\\cohort UKBB\\20200904\\sleep_BMD_4_before_QC.csv")
A$education_2[A$education>=1]<-1
A$education_2[A$education==-7]<-0
A_clean<-A[,c("ID","sex","Age","BMI","Smoking","alcohol","education_2","physical.activity_2")]
write.table(A_clean,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\cov_old.txt",quote=F,row.names=F,sep="\t")
#####################
#fra infor

rm(list=ls())
A<-fread("E:\\PHD\\Project 1 sleep\\observational study ukbb\\UK_Field-ID-sleep-BMD.tab")
ICD10<-A[,c(1,853:1065)]
ICD9<-A[,c(1,517:544)]
self<-A[,c(1,62:197)]
ICD10_time<-A[,c(1,1113:1325)]
ICD9_time<-A[,c(1,825:852)]

write.table(ICD10,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\ICD10.txt",quote=F,row.names=F,sep="\t")
write.table(ICD9,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\ICD9.txt",quote=F,row.names=F,sep="\t")
write.table(self,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\self.txt",quote=F,row.names=F,sep="\t")
write.table(ICD10_time,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\ICD10_time.txt",quote=F,row.names=F,sep="\t")
write.table(ICD9_time,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\ICD9_time.txt",quote=F,row.names=F,sep="\t")

rm(list=ls())

B<-fread(paste("E:\\PHD\\Project 1 sleep\\cohort UKBB\\20200904\\sleep_bone_selfreporttime.tab"),head=TRUE)
write.table(B,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\self_time.txt",quote=F,row.names=F,sep="\t")

#############ICD10 41270
#secondary
rm(list=ls())

library(data.table)
library(tidyverse) 
dat1_ICD10_ICD9<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\ICD10.txt",head=T,fill=TRUE)

id<-fread("E:\\PHD\\Project 1 sleep\\文章\\10th CB\\response to reviewer\\20210714\\code for secondary fracture ICD-10.csv",head=T,fill=TRUE)
v = as.vector(unlist(id))
rowcol<-do.call('rbind',sapply(v,function(x) which(dat1_ICD10_ICD9==x,arr.ind=T)))
Loc_row<-rowcol[,1]
rowcol<-cbind(dat1_ICD10_ICD9[Loc_row,1],rowcol)
Loc_col<-as.data.frame(rowcol[,2])#
RA_case<-dat1_ICD10_ICD9[Loc_row,]
RA_case<-RA_case[!duplicated(RA_case[,1]),]##去重复,生成case数据文件
RA_case_clean<-RA_case[,1]
RA_case_clean$status<-"Remove"

write.table(RA_case_clean,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD10 secondary facture.txt",quote=F,sep="\t",row.names=F)
#normal
rm(list=ls())

library(data.table)
library(tidyverse) 
dat1_ICD10_ICD9<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\ICD10.txt",head=T,fill=TRUE)

id<-fread("E:\\PHD\\Project 1 sleep\\文章\\10th CB\\response to reviewer\\20210714\\code for normal fracture ICD-10.csv",head=T,fill=TRUE)
v = as.vector(unlist(id))
rowcol<-do.call('rbind',sapply(v,function(x) which(dat1_ICD10_ICD9==x,arr.ind=T)))
Loc_row<-rowcol[,1]
rowcol<-cbind(dat1_ICD10_ICD9[Loc_row,1],rowcol)
Loc_col<-as.data.frame(rowcol[,2])#
RA_case<-dat1_ICD10_ICD9[Loc_row,]
RA_case<-RA_case[!duplicated(RA_case[,1]),]##去重复,生成case数据文件 

########ICD-10 time 41280
dat_ICD10ICD9_time<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\ICD10_time.txt",head=T)
dat_ICD10ICD9_time<-as.data.frame(dat_ICD10ICD9_time)

RA_time<-as.data.frame(dat_ICD10ICD9_time[Loc_row,])

RA_time<-RA_time[!duplicated(RA_time[,1]),]

ICD10_time<-as.data.frame(matrix(nrow=nrow(RA_case),ncol=3))
colnames(ICD10_time)<-c("ID","status","time")
ICD10_time$time<-as.character(ICD10_time$time)
ICD10_time$status<-"Yes"

for (i in 1: nrow(RA_time)){
  
  onecase_time<-data.frame(V1="0")###临时存放某一个case的时间
  
  loc<-subset(rowcol,rowcol$f.eid==RA_time$f.eid[i])##存放某一个人的患病信息的位置信息
  
  a_row=as.data.frame(loc[,2])##提取某一个人的行信息
  
  b_col=as.data.frame(loc[,3])##提取某一个人的列信息

  for (j in 1:nrow(b_col)){ 
    
    e=as.numeric(a_row[j,])##用于索引的临时变量
    
    c=as.numeric(b_col[j,])
    
    onecase_time[j]<-dat_ICD10ICD9_time[e,c]###提取一个人的全部结局的患病时间
    
    sort_time<-as.data.frame(sort(onecase_time))##对时间进行排序
  }
  ICD10_time[i,1]=RA_time[i,1]
  ICD10_time[i,3]<-as.character(sort_time[1,1])##合并
}
write.table(ICD10_time,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD10 normal facture.txt",quote=F,sep="\t",row.names=F)
####################################################################################
#############ICD9 41203
#secondary
rm(list=ls())

library(data.table)
library(tidyverse) 
dat1_ICD10_ICD9<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\ICD9.txt",head=T,fill=TRUE)

id<-fread("E:\\PHD\\Project 1 sleep\\文章\\10th CB\\response to reviewer\\20210714\\code for secondary fracture ICD-9.csv",head=T,fill=TRUE)
v = as.vector(unlist(id))
rowcol<-do.call('rbind',sapply(v,function(x) which(dat1_ICD10_ICD9==x,arr.ind=T)))
Loc_row<-rowcol[,1]
rowcol<-cbind(dat1_ICD10_ICD9[Loc_row,1],rowcol)
Loc_col<-as.data.frame(rowcol[,2])#
RA_case<-dat1_ICD10_ICD9[Loc_row,]
RA_case<-RA_case[!duplicated(RA_case[,1]),]##去重复,生成case数据文件
RA_case_clean<-RA_case[,1]
RA_case_clean$status<-"Remove"

write.table(RA_case_clean,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD9 secondary facture.txt",quote=F,sep="\t",row.names=F)
#normal
rm(list=ls())

library(data.table)
library(tidyverse) 
dat1_ICD10_ICD9<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\ICD9.txt",head=T,fill=TRUE)

id<-fread("E:\\PHD\\Project 1 sleep\\文章\\10th CB\\response to reviewer\\20210714\\code for normal fracture ICD-9.csv",head=T,fill=TRUE)
v = as.vector(unlist(id))
rowcol<-do.call('rbind',sapply(v,function(x) which(dat1_ICD10_ICD9==x,arr.ind=T)))
Loc_row<-rowcol[,1]
rowcol<-cbind(dat1_ICD10_ICD9[Loc_row,1],rowcol)
Loc_col<-as.data.frame(rowcol[,2])#
RA_case<-dat1_ICD10_ICD9[Loc_row,]
RA_case<-RA_case[!duplicated(RA_case[,1]),]##去重复,生成case数据文件 

########ICD-9 time 41263
dat_ICD10ICD9_time<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\ICD9_time.txt",head=T)
dat_ICD10ICD9_time<-as.data.frame(dat_ICD10ICD9_time)

RA_time<-as.data.frame(dat_ICD10ICD9_time[Loc_row,])

RA_time<-RA_time[!duplicated(RA_time[,1]),]

ICD10_time<-as.data.frame(matrix(nrow=nrow(RA_case),ncol=3))
colnames(ICD10_time)<-c("ID","status","time")
ICD10_time$time<-as.character(ICD10_time$time)
ICD10_time$status<-"Yes"

for (i in 1: nrow(RA_time)){
  
  onecase_time<-data.frame(V1="0")###临时存放某一个case的时间
  
  loc<-subset(rowcol,rowcol$f.eid==RA_time$f.eid[i])##存放某一个人的患病信息的位置信息
  
  a_row=as.data.frame(loc[,2])##提取某一个人的行信息
  
  b_col=as.data.frame(loc[,3])##提取某一个人的列信息

  for (j in 1:nrow(b_col)){ 
    
    e=as.numeric(a_row[j,])##用于索引的临时变量
    
    c=as.numeric(b_col[j,])
    
    onecase_time[j]<-dat_ICD10ICD9_time[e,c]###提取一个人的全部结局的患病时间
    
    sort_time<-as.data.frame(sort(onecase_time))##对时间进行排序
  }
  ICD10_time[i,1]=RA_time[i,1]
  ICD10_time[i,3]<-as.character(sort_time[1,1])##合并
}
write.table(ICD10_time,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD9 normal facture.txt",quote=F,sep="\t",row.names=F)
####################################################################################
#normal
rm(list=ls())

library(data.table)
library(tidyverse) 
dat1_ICD10_ICD9<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\self.txt",head=T,fill=TRUE)

id<-fread("E:\\PHD\\Project 1 sleep\\文章\\10th CB\\response to reviewer\\20210714\\code for overall fracture self-report.csv",head=T,fill=TRUE)
v = as.vector(unlist(id))
rowcol<-do.call('rbind',sapply(v,function(x) which(dat1_ICD10_ICD9==x,arr.ind=T)))
Loc_row<-rowcol[,1]
rowcol<-cbind(dat1_ICD10_ICD9[Loc_row,1],rowcol)
Loc_col<-as.data.frame(rowcol[,2])#
RA_case<-dat1_ICD10_ICD9[Loc_row,]
RA_case<-RA_case[!duplicated(RA_case[,1]),]##去重复,生成case数据文件 

########self time
dat_ICD10ICD9_time<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\self_time.txt",head=T)
dat_ICD10ICD9_time<-as.data.frame(dat_ICD10ICD9_time)

RA_time<-as.data.frame(dat_ICD10ICD9_time[Loc_row,])

RA_time<-RA_time[!duplicated(RA_time[,1]),]

ICD10_time<-as.data.frame(matrix(nrow=nrow(RA_case),ncol=3))
colnames(ICD10_time)<-c("ID","status","time")
ICD10_time$time<-as.character(ICD10_time$time)
ICD10_time$status<-"Yes"

for (i in 1: nrow(RA_time)){
  
  onecase_time<-data.frame(V1="0")###临时存放某一个case的时间
  
  loc<-subset(rowcol,rowcol$f.eid==RA_time$f.eid[i])##存放某一个人的患病信息的位置信息
  
  a_row=as.data.frame(loc[,2])##提取某一个人的行信息
  
  b_col=as.data.frame(loc[,3])##提取某一个人的列信息

  for (j in 1:nrow(b_col)){ 
    
    e=as.numeric(a_row[j,])##用于索引的临时变量
    
    c=as.numeric(b_col[j,])
    
    onecase_time[j]<-dat_ICD10ICD9_time[e,c]###提取一个人的全部结局的患病时间
    
    sort_time<-as.data.frame(sort(onecase_time))##对时间进行排序
  }
  ICD10_time[i,1]=RA_time[i,1]
  ICD10_time[i,3]<-as.character(sort_time[1,1])##合并
}
write.table(ICD10_time,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with self facture.txt",quote=F,sep="\t",row.names=F)
####################################################################################
#cohort
rm(list=ls())

library(data.table)
library(tidyverse) 

Data2_1<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD10 normal facture.txt",head=TRUE)
Data2_2<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD9 normal facture.txt",head=TRUE)
Data2_3<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with self facture.txt",head=TRUE)

Data3<-fread("E:\\PHD\\Project 1 sleep\\cohort UKBB\\20200904\\date_enter_cohort before QC.csv",head=TRUE)

Data3_1<-merge(Data2_1,Data3,by="ID")
Data3_2<-merge(Data2_2,Data3,by="ID")
Data3_3<-merge(Data2_3,Data3,by="ID")
write.table(Data3_1,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD10 normal facture_time.txt",quote=F,sep="\t",row.names=F)
write.table(Data3_2,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD9 normal facture_time.txt",quote=F,sep="\t",row.names=F)
write.table(Data3_3,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with self normal facture_time.txt",quote=F,sep="\t",row.names=F)
#excel 计算时间
###################################
rm(list=ls())

library(data.table)
library(tidyverse) 
#CVD cohort
CVD<-read.table("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\CVD_cohort_sun.txt",head=T)
CVD$AF_status[CVD$AF_status==1]<-1
CVD$AF_status[CVD$AF_status==0]<-NA
CVD$AF_status[CVD$CVD_overall_status==0]<-0
CVD$HF_status[CVD$HF_status==1]<-1
CVD$HF_status[CVD$HF_status==0]<-NA
CVD$HF_status[CVD$CVD_overall_status==0]<-0
CVD$CAD_status[CVD$CAD_status==1]<-1
CVD$CAD_status[CVD$CAD_status==0]<-NA
CVD$CAD_status[CVD$CVD_overall_status==0]<-0
CVD$stroke_status[CVD$stroke_status==1]<-1
CVD$stroke_status[CVD$stroke_status==0]<-NA
CVD$stroke_status[CVD$CVD_overall_status==0]<-0

trait<-c("fracture","AF","HF","CAD","stroke","CVD_overall")

#fracture info
#normal
Data3_1<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD10 normal facture_time.txt")
Data3_2<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD9 normal facture_time.txt")
Data3_3<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with self normal facture_time.txt")
Data3<-rbind(Data3_1,Data3_2,Data3_3)
Data3_clean<-Data3[,c(1,2,5)]
#secondary
Data1_1<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD10 secondary facture.txt",head=TRUE)
Data1_2<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD9 secondary facture.txt",head=TRUE)
Data1<-rbind(Data1_1,Data1_2)
Data1<-unique(Data1)

#cov
cov<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\cov_old.txt")

for(n in 2:6){
    tem<-CVD[,c(1,n,n+5)]
    colnames(tem)<-c("ID","cvd","cvd_time")
    #remove cvd cases before baseline
    tem_1<-filter(.data=tem,cvd_time>=0)
    #remove secondary fracture cases
    tem_2<-merge(tem_1,Data1,by.x="ID",by.y="f.eid",all.x=TRUE)
    tem_2$status[is.na(tem_2$status)]<-"keep"
    tem_3<-filter(.data=tem_2,status=="keep")
    #remove cvd cases before fracture case
    tem_4<-merge(tem_3,Data3_clean,by="ID",all.x=TRUE)
    tem_4$Fra_time[is.na(tem_4$Fra_time)]<-0
    tem_4$diff_time<-tem_4$cvd_time-tem_4$Fra_time
    tem_5<-filter(.data=tem_4,diff_time>0)
    #rename
    tem_5$status.y[is.na(tem_5$status.y)]<-0
    tem_5$status.y[tem_5$status.y=="Yes"]<-1

    tem_5_clean<-tem_5[,c(1:3,5,6,7)]
    cvd_status<-paste(trait[n],"status",sep="_")
    cvd_time<-paste(trait[n],"time2",sep="_")
    colnames(tem_5_clean)<-c("ID",cvd_status,cvd_time,"fra_stauts","fra_time","diff_time")
    #add cov
    final<-merge(tem_5_clean,cov,by="ID")

    write.table(final,paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\",trait[n],"_out_cohort.txt",sep=""),quote=F,row.names=F,sep="\t")
}
###################################
rm(list=ls())

library(data.table)
library(tidyverse) 
#fracture cohort
CVD<-read.table("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\CVD_cohort_sun.txt",head=T)
#control remove other CVDs
CVD$AF_status[CVD$AF_status==1]<-1
CVD$AF_status[CVD$AF_status==0]<-NA
CVD$AF_status[CVD$CVD_overall_status==0]<-0
CVD$HF_status[CVD$HF_status==1]<-1
CVD$HF_status[CVD$HF_status==0]<-NA
CVD$HF_status[CVD$CVD_overall_status==0]<-0
CVD$CAD_status[CVD$CAD_status==1]<-1
CVD$CAD_status[CVD$CAD_status==0]<-NA
CVD$CAD_status[CVD$CVD_overall_status==0]<-0
CVD$stroke_status[CVD$stroke_status==1]<-1
CVD$stroke_status[CVD$stroke_status==0]<-NA
CVD$stroke_status[CVD$CVD_overall_status==0]<-0


trait<-c("fracture","AF","HF","CAD","stroke","CVD_overall")
#fracture info
#normal
Data3_1<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD10 normal facture_time.txt")
Data3_2<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD9 normal facture_time.txt")
Data3_3<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with self normal facture_time.txt")
Data3<-rbind(Data3_1,Data3_2,Data3_3)
Data3_clean<-Data3[,c(1,2,5)]
#secondary
Data1_1<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD10 secondary facture.txt",head=TRUE)
Data1_2<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\participants with ICD9 secondary facture.txt",head=TRUE)
Data1<-rbind(Data1_1,Data1_2)
Data1<-unique(Data1)

#cov
cov<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\cov_old.txt")

#remove secondary fracture cases
fra_1<-merge(cov,Data1,by.x="ID",by.y="f.eid",all.x=TRUE)
fra_1$status[is.na(fra_1$status)]<-"keep"
fra_2<-filter(.data=fra_1,status=="keep")
#add control follow-up time
#original<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\cohort data5_补充随访时间2.csv",head=T)
#original<-original[,c("ID","loss_time_diff","death_time_diff","end_time_diff")]
#original$loss_time_diff[is.na(original$loss_time_diff)]<-999999
#original$death_time_diff[is.na(original$death_time_diff)]<-999999

#newdata=matrix(,ncol=5)
#colnames(newdata) <- c("ID","loss_time_diff","death_time_diff","end_time_diff","time")

#for(n in 1:nrow(original)){
#    test<-original[n,]
#    test$time<-min(test$loss_time_diff,test$death_time_diff,test$end_time_diff)
#    newdata<-rbind(newdata,test)
#    if(n%%10000==0){
#        print(n)
#    }
#}
#newdata<-na.omit(newdata)
#write.table(newdata,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\50w_controltime.txt",sep="\t",quote=F,row.names=F)
newdata<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\50w_controltime.txt")
newdata_clean<-newdata[,c(1,5)]

fra_3<-merge(fra_2,newdata_clean,by="ID")
fra_3<-unique(fra_3)
#remove fra cases before baseline
fra_4<-merge(fra_3,Data3_clean,by="ID",all.x=TRUE)
fra_4$status.y[is.na(fra_4$status.y)]<-0
fra_4$status.y[fra_4$status.y=="Yes"]<-1

fra_5_1<-filter(.data=fra_4,status.y==0)
fra_5_1$Fra_time<-fra_5_1$time
fra_5_2<-filter(.data=fra_4,status.y==1&Fra_time>0)
fra_5<-rbind(fra_5_1,fra_5_2)

for(n in 2:6){
    tem<-CVD[,c(1,n,n+5)]
    colnames(tem)<-c("ID","cvd","cvd_time")
    tem_2<-filter(.data=tem,cvd==1)
    #remove fracture cases before cvd case
    tem_4<-merge(fra_5,tem_2,by="ID",all.x=TRUE)
    tem_4$cvd_time[is.na(tem_4$cvd_time)]<-0
    tem_4$diff_time<-tem_4$Fra_time-tem_4$cvd_time
    tem_5<-filter(.data=tem_4,diff_time>0)
    tem_5$cvd[is.na(tem_5$cvd)]<-0

    cvd_time<-paste(trait[n],"time",sep="_")
    tem_5_clean<-tem_5[,c(1,11,12,13,14,15)]
    colnames(tem_5_clean)<-c("ID","fra_status","Fra_time",trait[n],cvd_time,"diff_time")
    #add cov
    final<-merge(tem_5_clean,cov,by="ID")
    cvd_status<-paste(trait[n],"status",sep="_")

    write.table(final,paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\fra_out_",trait[n],"_cohort.txt",sep=""),quote=F,row.names=F,sep="\t")
}
#######################################################
#cox
#fra_cvd
rm(list=ls())

library(data.table)
library(survival)

trait<-c("fracture","AF","HF","CAD","stroke","CVD_overall")
out<-c("fra_status","AF_status","HF_status","CAD_status","stroke_status","CVD_overall_status")

Result_Model_1<-c()
for (n in 2:6) {
data<-read.table(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\",trait[n],"_out_cohort.txt",sep=""),head=T)
tem_1<-filter(.data=data,data[,2]=="1"&fra_stauts=="1")
tem_1$time<-tem_1$diff_time
tem_2<-filter(.data=data,data[,2]!="1"|fra_stauts!="1")
tem_2$time<-tem_2[,3]
tem<-rbind(tem_1,tem_2)
Model_1<-coxph(Surv(time,tem[,2])~fra_stauts+sex+Age+ BMI + Smoking+ alcohol+education_2+physical.activity_2,data=tem)#线性回归
Result_Model_1<-rbind(Result_Model_1,c("primary","fracture",out[n],coef(summary(Model_1))[1,c(1,3,5)]))#将目标变量名和提取的beta值，se和p值储存

#remove 2 year
data_1<-filter(.data=tem,fra_stauts==1&diff_time>=730)
data_2<-filter(.data=tem,fra_stauts==0)
data_3<-rbind(data_1,data_2)
Model_1<-coxph(Surv(time,data_3[,2])~fra_stauts+sex+Age+ BMI + Smoking+ alcohol+education_2+physical.activity_2,data=data_3)#线性回归
Result_Model_1<-rbind(Result_Model_1,c("sensitivity_2","fracture",out[n],coef(summary(Model_1))[1,c(1,3,5)]))#将目标变量名和提取的beta值，se和p值储存

#remove fracture before baseline
data_4<-filter(.data=data_3,fra_stauts==1&fra_time>0)
data_5<-filter(.data=data_3,fra_stauts==0)
data_6<-rbind(data_4,data_5)
Model_1<-coxph(Surv(time,data_6[,2])~fra_stauts+sex+Age+ BMI + Smoking+ alcohol+education_2+physical.activity_2,data=data_6)#线性回归
Result_Model_1<-rbind(Result_Model_1,c("sensitivity_fraBefore","fracture",out[n],coef(summary(Model_1))[1,c(1,3,5)]))#将目标变量名和提取的beta值，se和p值储存
}
colnames(Result_Model_1)<-c("model","exp","out","beta","se","P")
write.table(Result_Model_1,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\result\\cvd_cohort_result.txt",sep="\t",quote=F,row.names=F)
###############
rm(list=ls())

library(data.table)
library(survival)
library(dplyr)

trait<-c("fracture","AF","HF","CAD","stroke","CVD_overall")
out<-c("fra_status","AF_status","HF_status","CAD_status","stroke_status","CVD_overall_status")

Result_Model_1<-c()
for (n in 2:6) {
data<-read.table(paste("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\fra_out_",trait[n],"_cohort.txt",sep=""),head=T)
tem_1<-filter(.data=data,data[,4]=="1"&fra_status=="1")
tem_1$time<-tem_1$diff_time
tem_2<-filter(.data=data,data[,4]!="1"|fra_status!="1")
tem_2$time<-tem_2[,3]
tem<-rbind(tem_1,tem_2)
Model_1<-coxph(Surv(time,fra_status)~tem[,4]+sex+Age+ BMI + Smoking+ alcohol+education_2+physical.activity_2,data=tem)#线性回归
Result_Model_1<-rbind(Result_Model_1,c("primary",out[n],"fracture",coef(summary(Model_1))[1,c(1,3,5)]))#将目标变量名和提取的beta值，se和p值储存

#remove 2 year
data_1<-filter(.data=tem,tem[,4]==1&diff_time>=730)
data_2<-filter(.data=tem,tem[,4]==0)
data_3<-rbind(data_1,data_2)
Model_1<-coxph(Surv(Fra_time,fra_status)~data_3[,4]+sex+Age+ BMI + Smoking+ alcohol+education_2+physical.activity_2,data=data_3)#线性回归
Result_Model_1<-rbind(Result_Model_1,c("sensitivity_2",out[n],"fracture",coef(summary(Model_1))[1,c(1,3,5)]))#将目标变量名和提取的beta值，se和p值储存

#remove cvd before baseline
data_4<-filter(.data=data_3,data_3[,4]==1&data_3[,5]>0)
data_5<-filter(.data=data_3,data_3[,4]==0)
data_6<-rbind(data_4,data_5)
Model_1<-coxph(Surv(Fra_time,fra_status)~data_6[,4]+sex+Age+ BMI + Smoking+ alcohol+education_2+physical.activity_2,data=data_6)#线性回归
Result_Model_1<-rbind(Result_Model_1,c("sensitivity_cvdBefore",out[n],"fracture",coef(summary(Model_1))[1,c(1,3,5)]))#将目标变量名和提取的beta值，se和p值储存
}
colnames(Result_Model_1)<-c("model","exp","out","beta","se","P")
write.table(Result_Model_1,"E:\\PHD\\Project 3 Sclerostin and CVD\\data\\observational\\result\\fra_cohort_result.txt",sep="\t",quote=F,row.names=F)
