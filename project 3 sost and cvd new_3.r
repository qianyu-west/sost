rm(list=ls())
library(dplyr)
library(data.table)
sost_gw<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/sost_5e8.txt",head=T)
sost_gw<-sost_gw[,c(4,5,6,7,10,8,11,12,1,2)]
colnames(sost_gw)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Exp_N","MAF","Chr","Pos")
sost_gw$Markername_v38<-paste(sost_gw$Chr,sost_gw$Pos,sep=":")
sost_gw_NoSV_1<-filter(.data=sost_gw,Exp_A1=="A"|Exp_A1=="T"|Exp_A1=="C"|Exp_A1=="G")
sost_gw_NoSV_2<-filter(.data=sost_gw_NoSV_1,Exp_A2=="A"|Exp_A2=="T"|Exp_A2=="C"|Exp_A2=="G")

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/sost_gw_NoSV_INFO.txt")
B<-fread("/storage/zhenghoufengLab/share/software/lifeOver/sost_gw_NoSV_hg38Tohg19.bed")
B<-B[,c(1,2)]
colnames(B)<-c("CHR","Pos_v37")
C<-cbind(A,B)
C$Markername_v37<-paste(C$CHR,C$Pos_v37,sep=":")
C$Markername_v38<-paste(C$CHR,C$Pos,sep=":")
C_clean<-C[,c(7,8)]

sost_gw_NoSV_2_info<-merge(sost_gw_NoSV_2,C_clean,by="Markername_v38")
sost_gw_NoSV_2_info<-unique(sost_gw_NoSV_2_info)


eBMD<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_UKB_SMR_clean_ccFDR.txt",sep=""),head=T)
eBMD<-eBMD[,c(1,2,3,5,6,7,8,10,11)]
colnames(eBMD)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P","Out_N","Chr","Pos")
eBMD$chr<-paste("chr",eBMD$Chr,sep="")
eBMD$Markername_v37<-paste(eBMD$chr,eBMD$Pos,sep=":")

sost_gw_NoSV_2_info_eBMD<-merge(sost_gw_NoSV_2_info,eBMD,by="Markername_v37",all.x=TRUE)
write.table(sost_gw_NoSV_2_info_eBMD,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_gw_NoSV_2_info_eBMD_whole.txt",
sep="\t",quote=F,row.names=F)
sost_gw_NoSV_2_info_eBMD<-na.omit(sost_gw_NoSV_2_info_eBMD)
sost_gw_NoSV_2_info_eBMD_clean_1<-filter(.data=sost_gw_NoSV_2_info_eBMD,Exp_A1==Out_A1|Exp_A1==Out_A2)
sost_gw_NoSV_2_info_eBMD_clean_2<-filter(.data=sost_gw_NoSV_2_info_eBMD_clean_1,Exp_A2==Out_A1|Exp_A2==Out_A2)
sost_gw_NoSV_2_info_eBMD_clean_final<-sost_gw_NoSV_2_info_eBMD_clean_2[,c(1:10,14:19)]
write.table(sost_gw_NoSV_2_info_eBMD_clean_final,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_gw_NoSV_2_info_eBMD.txt",
sep="\t",quote=F,row.names=F)
################################################
rm(list=ls())
library(MendelianRandomization)
library(dplyr)
library(data.table)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_gw_NoSV_2_info_eBMD.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw.R')

newdata=matrix(,ncol=11)
colnames(newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
    for(i in 1:nrow(A_final)){
        dat<-A_final[i,]
        if(nrow(dat)>0){
            resultend=data.frame(MR_ivw(dat))
            resultend$Exp<-dat$Markername_v37
            resultend$Out<-"eBMD"
            newdata=rbind(newdata,resultend)
            }
    }

newdata<-newdata[-1,]

b<-data.frame(c(unlist(newdata$SNPs)),c(unlist(newdata$beta)),c(unlist(newdata$se)),c(unlist(newdata$P_value)),c(unlist(newdata$OR)),c(unlist(newdata$low_95CI))
,c(unlist(newdata$Upper_95CI)),c(unlist(newdata$P_intercept)),c(unlist(newdata$Qrs)),c(unlist(newdata$Exp)),c(unlist(newdata$Out)))
colnames(b)<-c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
b$method<-rownames(newdata)
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_result_single_circulatingSOST_eBMD.txt",sep="\t",quote=F,row.names = F)
#################################################################
module load plink/1.90

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig.txt \
--clump-kb 500 \
--clump-r2 0.1 \
--clump-p1 0.05 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_ind

newdata=matrix(,ncol=3)
colnames(newdata)<-c("SNP","coloc","trait")

summary_1=matrix(,ncol=7)
colnames(summary_1)<-c("SNP","PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf","")

    sost<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/13101_60_SOST_SOST.txt",head=T)
    sost<-sost[,c(4,7,10,8,11,12)]
    colnames(sost)<-c("Markername","sost_beta","sost_se","sost_P","sost_N","MAF")

    pqtl<-read.table(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_SMR_clean_ccFDR.txt",sep=""),head=T)
    tem<-read.table(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_ind.clumped",sep=""),head=T)
    tem_rs<-tem[,c(3,2)]
    sost_ind<-merge(tem_rs,pqtl,by="SNP")
    sost_ind<-sost_ind[,-2]
    for(m in 1:nrow(sost_ind)){
        tem_2<-sost_ind[m,]
        tem_2$low<-tem_2$POS-100*1000
        tem_2$high<-tem_2$POS+100*1000
        pqtl_region<-filter(.data=pqtl,CHR==tem_2$CHR&POS>=tem_2$low&POS<=tem_2$high)
        pqtl_region_clean<-pqtl_region[,c(1,5,6,7,8)]
        colnames(pqtl_region_clean)<-c("Markername","pqtl_beta","pqtl_se","pqtl_P","pqtl_N")
        sost_pqtl<-merge(sost,pqtl_region_clean,by="Markername")
        sost_pqtl<-sost_pqtl[order(sost_pqtl$sost_P),]
        sost_pqtl_Dup<-sost_pqtl[!duplicated(sost_pqtl$Markername),]
        result <- coloc.abf(dataset2=list(pvalues=sost_pqtl_Dup$sost_P, type="quant", N=sost_pqtl_Dup$sost_N,snp=sost_pqtl_Dup$Markername),
        dataset1=list(pvalues=sost_pqtl_Dup$pqtl_P, type="quant", N=sost_pqtl_Dup$pqtl_N,snp=sost_pqtl_Dup$Markername),MAF=sost_pqtl_Dup$MAF,
        p1 = 1e-04, p2 = 1e-04,p12 = 1e-05)
        
        summary=matrix(,ncol=6)
        colnames(summary)<-c("SNP","PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf")

        summary<-rbind(summary,t(as.matrix(result$summary)))
        summary<-as.data.frame(summary)
        summary<-na.omit(summary)
        summary_1<-summary
        need_result<-filter(.data=summary_1,PP.H4.abf > 0.7)
    if(nrow(need_result)>0){
        tem_2$coloc<-"Yes"
    }else{
        tem_2$coloc<-"No"
    }
    tem_2$trait<-"eBMD"
    tem_2_clean<-tem_2[,c(1,14,15)]
    newdata<-rbind(newdata,tem_2_clean)
    }

newdata<-na.omit(newdata)
write.table(newdata,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/SOST_sigMR_pqtl_eBMD_coloc.txt",sep="\t",quote=F,row.names=F)
#################################################################
module load plink/1.90

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc.txt \
--clump-kb 500 \
--clump-r2 0.8 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_8

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc.txt \
--clump-kb 500 \
--clump-r2 0.001 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_1
#################################################################
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_sigMR_INFO.txt")
out_trait<-c("eBMD_UKB","AF","AS","HF","CAD")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 1:5){
    out<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/",out_trait[m],"_SMR_clean_ccFDR.txt",sep=""))
    out<-out[,c(1,2,3,5,6,7)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
    for(n in c(1,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_raw.txt",sep=""),sep="\t",quote=F,row.names=F)
#手动大写 stroke alleles
#################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_raw.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw.R')
outcome<-c("eBMD_UKB","AF","AS","HF","CAD")
pqtl<-c("1")

newdata=matrix(,ncol=11)
colnames(newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(m in 1:1){
    for(i in 1:5){
        dat<-filter(.data=A_final,out==outcome[i]&exp==pqtl[m])
        if(nrow(dat)>0){
            resultend=data.frame(MR_ivw(dat))
            resultend$Exp<-pqtl[m]
            resultend$Out<-outcome[i]
            newdata=rbind(newdata,resultend)
            }
    }
}
newdata<-newdata[-1,]

b<-data.frame(c(unlist(newdata$SNPs)),c(unlist(newdata$beta)),c(unlist(newdata$se)),c(unlist(newdata$P_value)),c(unlist(newdata$OR)),c(unlist(newdata$low_95CI))
,c(unlist(newdata$Upper_95CI)),c(unlist(newdata$P_intercept)),c(unlist(newdata$Qrs)),c(unlist(newdata$Exp)),c(unlist(newdata$Out)))
colnames(b)<-c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
b$method<-rownames(newdata)
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_result_r2_1.txt",sep="\t",quote=F,row.names = F)
#################################################################
module load plink/1.90

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--extract /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_raw_rs.txt \
--make-bed \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_raw

plink \
--bfile /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_raw \
--r square \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_raw_ld
#手动根据allele 翻转r方向，详见ld.xlsx
#################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

ld<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_sigMR_raw_ind_14_ld_matrix.txt",head=T)
ld$id<-colnames(ld)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_raw.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw_ld.R')
outcome<-c("eBMD_UKB","AF","AS","HF","CAD")
pqtl<-c("1","2","4","6","8")

MR_newdata=matrix(,ncol=11)
colnames(MR_newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(t in 5:5){
    for(i in 1:5){
        dat<-filter(.data=A_final,out==outcome[i]&exp==pqtl[t])
        if(nrow(dat)>0){
        dat_rs<-as.data.frame(dat[,1])
        dat_rs$rank<-1:nrow(dat_rs)
        ld_1<-merge(dat_rs,ld,by.x="SNP",by.y="id")
        ld_1<-ld_1[order(ld_1$rank),]
        ld_1_clean<-ld_1[,-2]
        ld_2<-as.data.frame(t(ld_1_clean))
        ld_2<-ld_2[-1,]
        ld_2$SNP<-rownames(ld_2)
        ld_3<-merge(dat_rs,ld_2,by.x="SNP",by.y="SNP")
        ld_3<-ld_3[order(ld_3$rank),]
        ld_3<-ld_3[,-c(1,2)]
        newdata=matrix(ld_3)
        newdata=matrix(nrow=nrow(ld_3),ncol=nrow(ld_3))

        for(n in 1:nrow(ld_3)){
            for(m in 1:nrow(ld_3)){
                newdata[m,n]<-ld_3[m,n]
                }
            }
            final<-apply(newdata,2,as.numeric)
            resultend=data.frame(MR_ivw(dat))
            resultend$Exp<-pqtl[t]
            resultend$Out<-outcome[i]
            MR_newdata=rbind(MR_newdata,resultend)
            }
    }
}
MR_newdata<-MR_newdata[-1,]

b<-data.frame(c(unlist(MR_newdata$SNPs)),c(unlist(MR_newdata$beta)),c(unlist(MR_newdata$se)),c(unlist(MR_newdata$P_value)),
c(unlist(MR_newdata$OR)),c(unlist(MR_newdata$low_95CI)),c(unlist(MR_newdata$Upper_95CI)),c(unlist(MR_newdata$P_intercept)),
c(unlist(MR_newdata$Qrs)),c(unlist(MR_newdata$Exp)),c(unlist(MR_newdata$Out)))
colnames(b)<-c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
b$method<-rownames(MR_newdata)
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_result_r2_8.txt",sep="\t",quote=F,row.names = F)
#################################################################################################################################################################
rm(list=ls())
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_sigMR_INFO.txt")
out_trait<-c("HDL","LDL","TC","logTG")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 1:4){
    out<-fread(paste("/storage/zhenghoufengLab/share/database/obesity/lipid/",out_trait[m],"_gwas.txt",sep=""))
    out<-out[,c(1,5,4,7,8,9)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
    for(n in c(1,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_lipid_raw.txt",sep=""),sep="\t",quote=F,row.names=F)
newdata_2<-filter(.data=newdata,Exp_A1==Out_A1|Exp_A1==Out_A2)
newdata_3<-filter(.data=newdata_2,Exp_A2==Out_A1|Exp_A2==Out_A2)

write.table(newdata_3,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_lipid_removeDup.txt",sep=""),sep="\t",quote=F,row.names=F)
#################################################################################################################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_lipid_removeDup.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw.R')
outcome<-c("HDL","LDL","TC","logTG")
pqtl<-c("1","2","4","6","8")

newdata=matrix(,ncol=11)
colnames(newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(m in 1:1){
    for(i in 1:5){
        dat<-filter(.data=A_final,out==outcome[i]&exp==pqtl[m])
        if(nrow(dat)>0){
            resultend=data.frame(MR_ivw(dat))
            resultend$Exp<-pqtl[m]
            resultend$Out<-outcome[i]
            newdata=rbind(newdata,resultend)
            }
    }
}
newdata<-newdata[-1,]

b<-data.frame(c(unlist(newdata$SNPs)),c(unlist(newdata$beta)),c(unlist(newdata$se)),c(unlist(newdata$P_value)),c(unlist(newdata$OR)),c(unlist(newdata$low_95CI))
,c(unlist(newdata$Upper_95CI)),c(unlist(newdata$P_intercept)),c(unlist(newdata$Qrs)),c(unlist(newdata$Exp)),c(unlist(newdata$Out)))
colnames(b)<-c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
b$method<-rownames(newdata)
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_lipid_result_r2_1.txt",sep="\t",quote=F,row.names = F)
#####################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

ld<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_sigMR_raw_ind_14_ld_matrix.txt",head=T)
ld$id<-colnames(ld)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_lipid_removeDup.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw_ld.R')
outcome<-c("HDL","LDL","TC","logTG")
pqtl<-c("1","2","4","6","8")

MR_newdata=matrix(,ncol=11)
colnames(MR_newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(t in 5:5){
    for(i in 1:5){
        dat<-filter(.data=A_final,out==outcome[i]&exp==pqtl[t])
        if(nrow(dat)>0){
        dat_rs<-as.data.frame(dat[,1])
        dat_rs$rank<-1:nrow(dat_rs)
        ld_1<-merge(dat_rs,ld,by.x="SNP",by.y="id")
        ld_1<-ld_1[order(ld_1$rank),]
        ld_1_clean<-ld_1[,-2]
        ld_2<-as.data.frame(t(ld_1_clean))
        ld_2<-ld_2[-1,]
        ld_2$SNP<-rownames(ld_2)
        ld_3<-merge(dat_rs,ld_2,by.x="SNP",by.y="SNP")
        ld_3<-ld_3[order(ld_3$rank),]
        ld_3<-ld_3[,-c(1,2)]
        newdata=matrix(ld_3)
        newdata=matrix(nrow=nrow(ld_3),ncol=nrow(ld_3))

        for(n in 1:nrow(ld_3)){
            for(m in 1:nrow(ld_3)){
                newdata[m,n]<-ld_3[m,n]
                }
            }
            final<-apply(newdata,2,as.numeric)
            resultend=data.frame(MR_ivw(dat))
            resultend$Exp<-pqtl[t]
            resultend$Out<-outcome[i]
            MR_newdata=rbind(MR_newdata,resultend)
            }
    }
}
MR_newdata<-MR_newdata[-1,]

b<-data.frame(c(unlist(MR_newdata$SNPs)),c(unlist(MR_newdata$beta)),c(unlist(MR_newdata$se)),c(unlist(MR_newdata$P_value)),
c(unlist(MR_newdata$OR)),c(unlist(MR_newdata$low_95CI)),c(unlist(MR_newdata$Upper_95CI)),c(unlist(MR_newdata$P_intercept)),
c(unlist(MR_newdata$Qrs)),c(unlist(MR_newdata$Exp)),c(unlist(MR_newdata$Out)))
colnames(b)<-c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
b$method<-rownames(MR_newdata)
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_lipid_result_r2_8.txt",sep="\t",quote=F,row.names = F)
#################################################################################################################################################################
rm(list=ls())
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_sigMR_INFO.txt")
out_trait<-c("dbp","sbp")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 1:2){
    out<-fread(paste("/storage/zhenghoufengLab/gujiaxuan/project/antihypertension_drug/snp_data/",out_trait[m],"_gwas.txt",sep=""))
    out<-out[,c(1,4,5,7,8,9)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
    for(n in c(1,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_bp_raw.txt",sep=""),sep="\t",quote=F,row.names=F)
newdata_2<-filter(.data=newdata,Exp_A1==Out_A1|Exp_A1==Out_A2)
newdata_3<-filter(.data=newdata_2,Exp_A2==Out_A1|Exp_A2==Out_A2)

write.table(newdata_3,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_bp_removeDup.txt",sep=""),sep="\t",quote=F,row.names=F)
#################################################################################################################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_bp_removeDup.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw.R')
outcome<-c("dbp","sbp")
pqtl<-c("1","2","4","6","8")

newdata=matrix(,ncol=11)
colnames(newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(m in 1:1){
    for(i in 1:5){
        dat<-filter(.data=A_final,out==outcome[i]&exp==pqtl[m])
        if(nrow(dat)>0){
            resultend=data.frame(MR_ivw(dat))
            resultend$Exp<-pqtl[m]
            resultend$Out<-outcome[i]
            newdata=rbind(newdata,resultend)
            }
    }
}
newdata<-newdata[-1,]

b<-data.frame(c(unlist(newdata$SNPs)),c(unlist(newdata$beta)),c(unlist(newdata$se)),c(unlist(newdata$P_value)),c(unlist(newdata$OR)),c(unlist(newdata$low_95CI))
,c(unlist(newdata$Upper_95CI)),c(unlist(newdata$P_intercept)),c(unlist(newdata$Qrs)),c(unlist(newdata$Exp)),c(unlist(newdata$Out)))
colnames(b)<-c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
b$method<-rownames(newdata)
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_bp_result_r2_1.txt",sep="\t",quote=F,row.names = F)
#####################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

ld<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_sigMR_raw_ind_14_ld_matrix.txt",head=T)
ld$id<-colnames(ld)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_bp_removeDup.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw_ld.R')
outcome<-c("dbp","sbp")
pqtl<-c("1","2","4","6","8")

MR_newdata=matrix(,ncol=11)
colnames(MR_newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(t in 5:5){
    for(i in 1:2){
        dat<-filter(.data=A_final,out==outcome[i]&exp==pqtl[t])
        if(nrow(dat)>0){
        dat_rs<-as.data.frame(dat[,1])
        dat_rs$rank<-1:nrow(dat_rs)
        ld_1<-merge(dat_rs,ld,by.x="SNP",by.y="id")
        ld_1<-ld_1[order(ld_1$rank),]
        ld_1_clean<-ld_1[,-2]
        ld_2<-as.data.frame(t(ld_1_clean))
        ld_2<-ld_2[-1,]
        ld_2$SNP<-rownames(ld_2)
        ld_3<-merge(dat_rs,ld_2,by.x="SNP",by.y="SNP")
        ld_3<-ld_3[order(ld_3$rank),]
        ld_3<-ld_3[,-c(1,2)]
        newdata=matrix(ld_3)
        newdata=matrix(nrow=nrow(ld_3),ncol=nrow(ld_3))
        for(n in 1:nrow(ld_3)){
            for(m in 1:nrow(ld_3)){
                newdata[m,n]<-ld_3[m,n]
                }
            }
            final<-apply(newdata,2,as.numeric)
            resultend=data.frame(MR_ivw(dat))
            resultend$Exp<-pqtl[t]
            resultend$Out<-outcome[i]
            MR_newdata=rbind(MR_newdata,resultend)
            }
    }
}
MR_newdata<-MR_newdata[-1,]

b<-data.frame(c(unlist(MR_newdata$SNPs)),c(unlist(MR_newdata$beta)),c(unlist(MR_newdata$se)),c(unlist(MR_newdata$P_value)),
c(unlist(MR_newdata$OR)),c(unlist(MR_newdata$low_95CI)),c(unlist(MR_newdata$Upper_95CI)),c(unlist(MR_newdata$P_intercept)),
c(unlist(MR_newdata$Qrs)),c(unlist(MR_newdata$Exp)),c(unlist(MR_newdata$Out)))
colnames(b)<-c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
b$method<-rownames(MR_newdata)
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_bp_result_r2_8.txt",sep="\t",quote=F,row.names = F)
#################################################################################################################################################################
rm(list=ls())
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_sigMR_INFO.txt")
out_trait<-c("HbA1c")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 1:1){
    out<-fread(paste("/storage/zhenghoufengLab/qianyu/data/Sumstats/T2D/MAGIC1000G_",out_trait[m],"_EUR.tsv",sep=""),fill=TRUE)
    out<-out[,c(1,4,5,7,8,9)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
    for(n in c(1,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_HbA1c_raw.txt",sep=""),sep="\t",quote=F,row.names=F)
newdata_2<-filter(.data=newdata,Exp_A1==Out_A1|Exp_A1==Out_A2)
newdata_3<-filter(.data=newdata_2,Exp_A2==Out_A1|Exp_A2==Out_A2)

write.table(newdata_3,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_HbA1c_removeDup.txt",sep=""),sep="\t",quote=F,row.names=F)
#################################################################################################################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_HbA1c_removeDup.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw.R')
outcome<-c("HbA1c")
pqtl<-c("1","2","4","6","8")

newdata=matrix(,ncol=11)
colnames(newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(m in 1:1){
    for(i in 1:1){
        dat<-filter(.data=A_final,out==outcome[i]&exp==pqtl[m])
        if(nrow(dat)>0){
            resultend=data.frame(MR_ivw(dat))
            resultend$Exp<-pqtl[m]
            resultend$Out<-outcome[i]
            newdata=rbind(newdata,resultend)
            }
    }
}
newdata<-newdata[-1,]

b<-data.frame(c(unlist(newdata$SNPs)),c(unlist(newdata$beta)),c(unlist(newdata$se)),c(unlist(newdata$P_value)),c(unlist(newdata$OR)),c(unlist(newdata$low_95CI))
,c(unlist(newdata$Upper_95CI)),c(unlist(newdata$P_intercept)),c(unlist(newdata$Qrs)),c(unlist(newdata$Exp)),c(unlist(newdata$Out)))
colnames(b)<-c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
b$method<-rownames(newdata)
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_HbA1c_result_r2_1.txt",sep="\t",quote=F,row.names = F)

#################################################################################################################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

ld<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_sigMR_raw_ind_14_ld_matrix.txt",head=T)
ld$id<-colnames(ld)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_HbA1c_removeDup.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw_ld.R')
outcome<-c("HbA1c")
pqtl<-c("1","2","4","6","8")

MR_newdata=matrix(,ncol=11)
colnames(MR_newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(t in 5:5){
    for(i in 1:5){
        dat<-filter(.data=A_final,out==outcome[i]&exp==pqtl[t])
        if(nrow(dat)>0){
        dat_rs<-as.data.frame(dat[,1])
        colnames(dat_rs)<-c("SNP")
        ld_1<-merge(dat_rs,ld,by.x="SNP",by.y="id")
        ld_2<-as.data.frame(t(ld_1))
        ld_2<-ld_2[-1,]
        ld_2$SNP<-rownames(ld_2)
        ld_3<-merge(dat_rs,ld_2,by.x="SNP",by.y="SNP")
        ld_3<-ld_3[,-1]
        newdata=matrix(ld_3)
        newdata=matrix(nrow=nrow(ld_3),ncol=nrow(ld_3))
        for(n in 1:nrow(ld_3)){
            for(m in 1:nrow(ld_3)){
                newdata[m,n]<-ld_3[m,n]
                }
            }
            final<-apply(newdata,2,as.numeric)
            resultend=data.frame(MR_ivw(dat))
            resultend$Exp<-pqtl[t]
            resultend$Out<-outcome[i]
            MR_newdata=rbind(MR_newdata,resultend)
            }
    }
}
MR_newdata<-MR_newdata[-1,]

b<-data.frame(c(unlist(MR_newdata$SNPs)),c(unlist(MR_newdata$beta)),c(unlist(MR_newdata$se)),c(unlist(MR_newdata$P_value)),
c(unlist(MR_newdata$OR)),c(unlist(MR_newdata$low_95CI)),c(unlist(MR_newdata$Upper_95CI)),c(unlist(MR_newdata$P_intercept)),
c(unlist(MR_newdata$Qrs)),c(unlist(MR_newdata$Exp)),c(unlist(MR_newdata$Out)))
colnames(b)<-c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
b$method<-rownames(MR_newdata)
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_HbA1c_result_r2_8.txt",sep="\t",quote=F,row.names = F)
#################################################################################################################################################################
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr

A<-fread("/storage/zhenghoufengLab/gujiaxuan/project/antihypertension_drug/snp_data/sbp_gwas.txt")
A_sig<-filter(.data=A,P<5e-08)
A_sig_clean<-A_sig[,c(1,9)]
colnames(A_sig_clean)<-c("SNP","P")
write.table(A_sig_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/sbp_gw_rs.txt",sep="\t",quote=F,row.names = F)

module load plink/1.90
plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/sbp_gw_rs.txt \
--clump-kb 500 \
--clump-r2 0.001 \
--clump-p1 0.05 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/sbp_gw_ind
#######################
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/sbp_gw_ind.clumped")
B<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_8.clumped")
C<-rbind(A,B)
C_rs<-C[,c(3,5)]
write.table(C_rs,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/sbp_sost_gw_ind.txt",quote=F,row.names=F,sep="\t")
#######################
module load plink/1.90
plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/sbp_sost_gw_ind.txt \
--clump-kb 500 \
--clump-r2 0.001 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/sbp_sost_gw_ind_ind
#######################
rm(list=ls())

C<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/sbp_sost_gw_ind_ind.clumped")
C_rs<-C[,3]

exp_1<-fread("/storage/zhenghoufengLab/gujiaxuan/project/antihypertension_drug/snp_data/sbp_gwas.txt")
exp_1<-exp_1[,c(1,4,5,7,8,9)]
colnames(exp_1)<-c("SNP","exp_1_A1","exp_1_A2","exp_1_beta","exp_1_se","exp_1_P")
exp_2<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/sost_clean_v37_INFO.txt")
exp_2<-exp_2[,c(1,2,3,5,6,7)]
colnames(exp_2)<-c("SNP","exp_2_A1","exp_2_A2","exp_2_beta","exp_2_se","exp_2_P")
out<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AF_SMR_clean_ccFDR.txt")
out<-out[,c(1,2,3,5,6,7)]
colnames(out)<-c("SNP","out_A1","out_A2","out_beta","out_se","out_P")

exp_1_rs<-merge(C_rs,exp_1,by="SNP")
exp_1_2_rs<-merge(exp_1_rs,exp_2,by="SNP")
exp_1_2_out_rs<-merge(exp_1_2_rs,out,by="SNP")

exp_1_2_out_rs_clean_1<-filter(.data=exp_1_2_out_rs,exp_1_A1==out_A1|exp_1_A1==out_A2)
exp_1_2_out_rs_clean_2<-filter(.data=exp_1_2_out_rs_clean_1,exp_1_A2==out_A1|exp_1_A2==out_A2)
exp_1_2_out_rs_clean_3<-filter(.data=exp_1_2_out_rs_clean_2,exp_2_A1==out_A1|exp_2_A1==out_A2)
exp_1_2_out_rs_clean_4<-filter(.data=exp_1_2_out_rs_clean_3,exp_2_A2==out_A1|exp_2_A2==out_A2)

exp_1_2_out_rs_clean_4_harm_1<-filter(.data=exp_1_2_out_rs_clean_4,exp_1_A1==out_A1)
exp_1_2_out_rs_clean_4_harm_1$exp_1_beta_harm<-exp_1_2_out_rs_clean_4_harm_1$exp_1_beta
exp_1_2_out_rs_clean_4_harm_2<-filter(.data=exp_1_2_out_rs_clean_4,exp_1_A2==out_A1)
exp_1_2_out_rs_clean_4_harm_2$exp_1_beta_harm<-exp_1_2_out_rs_clean_4_harm_2$exp_1_beta*-1
exp_1_2_out_rs_clean_4_harm_1_com<-rbind(exp_1_2_out_rs_clean_4_harm_1,exp_1_2_out_rs_clean_4_harm_2)

exp_1_2_out_rs_clean_4_harm_1_com_1<-filter(.data=exp_1_2_out_rs_clean_4_harm_1_com,exp_2_A1==out_A1)
exp_1_2_out_rs_clean_4_harm_1_com_1$exp_2_beta_harm<-exp_1_2_out_rs_clean_4_harm_1_com_1$exp_2_beta
exp_1_2_out_rs_clean_4_harm_1_com_2<-filter(.data=exp_1_2_out_rs_clean_4_harm_1_com,exp_2_A2==out_A1)
exp_1_2_out_rs_clean_4_harm_1_com_2$exp_2_beta_harm<-exp_1_2_out_rs_clean_4_harm_1_com_2$exp_2_beta*-1
exp_1_2_out_rs_clean_4_harm_1_com_final<-rbind(exp_1_2_out_rs_clean_4_harm_1_com_1,exp_1_2_out_rs_clean_4_harm_1_com_2)
write.table(exp_1_2_out_rs_clean_4_harm_1_com_final,
"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/MMR_exp1_sbp_exp2_sost_AF_MMR_INFO.txt",sep="\t",quote=F,row.names=F)
a=mr_mvivw(mr_mvinput(bx = cbind(exp_1_2_out_rs_clean_4_harm_1_com_final$exp_1_beta_harm,exp_1_2_out_rs_clean_4_harm_1_com_final$exp_2_beta_harm), 
bxse = cbind(exp_1_2_out_rs_clean_4_harm_1_com_final$exp_1_se,exp_1_2_out_rs_clean_4_harm_1_com_final$exp_2_se),
by = exp_1_2_out_rs_clean_4_harm_1_com_final$out_beta, byse = exp_1_2_out_rs_clean_4_harm_1_com_final$out_se))

MR_newdata=matrix(nrow=2,ncol=4)
colnames(MR_newdata) = c("Exposure","beta", "se", "P_value")
MR_newdata[,1]<-a$Exposure
MR_newdata[,2]<-a$Estimate
MR_newdata[,3]<-a$StdError
MR_newdata[,4]<-a$Pvalue
write.table(MR_newdata,
"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/MMR_exp1_sbp_exp2_sost_AF.txt",sep="\t",quote=F,row.names=F)
#################################################################################################################################################################
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr

A<-fread("/storage/zhenghoufengLab/gujiaxuan/project/antihypertension_drug/snp_data/dbp_gwas.txt")
A_sig<-filter(.data=A,P<5e-08)
A_sig_clean<-A_sig[,c(1,9)]
colnames(A_sig_clean)<-c("SNP","P")
write.table(A_sig_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/dbp_gw_rs.txt",sep="\t",quote=F,row.names = F)

module load plink/1.90
plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/dbp_gw_rs.txt \
--clump-kb 500 \
--clump-r2 0.001 \
--clump-p1 0.05 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/dbp_gw_ind
#######################
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/dbp_gw_ind.clumped")
B<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_8.clumped")
C<-rbind(A,B)
C_rs<-C[,c(3,5)]
write.table(C_rs,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/dbp_sost_gw_ind.txt",quote=F,row.names=F,sep="\t")
#######################
module load plink/1.90
plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/dbp_sost_gw_ind.txt \
--clump-kb 500 \
--clump-r2 0.001 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/dbp_sost_gw_ind_ind
#######################
rm(list=ls())

C<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/dbp_sost_gw_ind_ind.clumped")
C_rs<-C[,3]
exp_1<-fread("/storage/zhenghoufengLab/gujiaxuan/project/antihypertension_drug/snp_data/dbp_gwas.txt")
exp_1<-exp_1[,c(1,4,5,7,8,9)]
colnames(exp_1)<-c("SNP","exp_1_A1","exp_1_A2","exp_1_beta","exp_1_se","exp_1_P")
exp_2<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/sost_clean_v37_INFO.txt")
exp_2<-exp_2[,c(1,2,3,5,6,7)]
colnames(exp_2)<-c("SNP","exp_2_A1","exp_2_A2","exp_2_beta","exp_2_se","exp_2_P")
out<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AF_SMR_clean_ccFDR.txt")
out<-out[,c(1,2,3,5,6,7)]
colnames(out)<-c("SNP","out_A1","out_A2","out_beta","out_se","out_P")

exp_1_rs<-merge(C_rs,exp_1,by="SNP")
exp_1_2_rs<-merge(exp_1_rs,exp_2,by="SNP")
exp_1_2_out_rs<-merge(exp_1_2_rs,out,by="SNP")

exp_1_2_out_rs_clean_1<-filter(.data=exp_1_2_out_rs,exp_1_A1==out_A1|exp_1_A1==out_A2)
exp_1_2_out_rs_clean_2<-filter(.data=exp_1_2_out_rs_clean_1,exp_1_A2==out_A1|exp_1_A2==out_A2)
exp_1_2_out_rs_clean_3<-filter(.data=exp_1_2_out_rs_clean_2,exp_2_A1==out_A1|exp_2_A1==out_A2)
exp_1_2_out_rs_clean_4<-filter(.data=exp_1_2_out_rs_clean_3,exp_2_A2==out_A1|exp_2_A2==out_A2)

exp_1_2_out_rs_clean_4_harm_1<-filter(.data=exp_1_2_out_rs_clean_4,exp_1_A1==out_A1)
exp_1_2_out_rs_clean_4_harm_1$exp_1_beta_harm<-exp_1_2_out_rs_clean_4_harm_1$exp_1_beta
exp_1_2_out_rs_clean_4_harm_2<-filter(.data=exp_1_2_out_rs_clean_4,exp_1_A2==out_A1)
exp_1_2_out_rs_clean_4_harm_2$exp_1_beta_harm<-exp_1_2_out_rs_clean_4_harm_2$exp_1_beta*-1
exp_1_2_out_rs_clean_4_harm_1_com<-rbind(exp_1_2_out_rs_clean_4_harm_1,exp_1_2_out_rs_clean_4_harm_2)

exp_1_2_out_rs_clean_4_harm_1_com_1<-filter(.data=exp_1_2_out_rs_clean_4_harm_1_com,exp_2_A1==out_A1)
exp_1_2_out_rs_clean_4_harm_1_com_1$exp_2_beta_harm<-exp_1_2_out_rs_clean_4_harm_1_com_1$exp_2_beta
exp_1_2_out_rs_clean_4_harm_1_com_2<-filter(.data=exp_1_2_out_rs_clean_4_harm_1_com,exp_2_A2==out_A1)
exp_1_2_out_rs_clean_4_harm_1_com_2$exp_2_beta_harm<-exp_1_2_out_rs_clean_4_harm_1_com_2$exp_2_beta*-1
exp_1_2_out_rs_clean_4_harm_1_com_final<-rbind(exp_1_2_out_rs_clean_4_harm_1_com_1,exp_1_2_out_rs_clean_4_harm_1_com_2)

a=mr_mvivw(mr_mvinput(bx = cbind(exp_1_2_out_rs_clean_4_harm_1_com_final$exp_1_beta_harm,exp_1_2_out_rs_clean_4_harm_1_com_final$exp_2_beta_harm), 
bxse = cbind(exp_1_2_out_rs_clean_4_harm_1_com_final$exp_1_se,exp_1_2_out_rs_clean_4_harm_1_com_final$exp_2_se),
by = exp_1_2_out_rs_clean_4_harm_1_com_final$out_beta, byse = exp_1_2_out_rs_clean_4_harm_1_com_final$out_se))
write.table(exp_1_2_out_rs_clean_4_harm_1_com_final,
"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/MMR_exp1_dbp_exp2_sost_AF_MMR_INFO.txt",sep="\t",quote=F,row.names=F)

MR_newdata=matrix(nrow=2,ncol=4)
colnames(MR_newdata) = c("Exposure","beta", "se", "P_value")
MR_newdata[,1]<-a$Exposure
MR_newdata[,2]<-a$Estimate
MR_newdata[,3]<-a$StdError
MR_newdata[,4]<-a$Pvalue
write.table(MR_newdata,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/MMR_exp1_dbp_exp2_sost_AF.txt",sep="\t",quote=F,row.names=F)

#########################################################################################################
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/sost_gw_NoSV_INFO.txt")
A_clean<-A[,c(3,4)]
colnames(A_clean)<-c("SNP","P")
write.table(A_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/sost_gw_NoSV_INFO_ind.txt",quote=F,sep="\t",row.names=F)

module load plink/1.90
plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/sost_gw_NoSV_INFO_ind.txt \
--clump-kb 500 \
--clump-r2 0.1 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/sost_gw_NoSV_INFO_ind
############
rm(list=ls())

newdata=matrix(,ncol=3)
colnames(newdata)<-c("SNP","coloc","trait")

summary_1=matrix(,ncol=7)
colnames(summary_1)<-c("SNP","PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf","")

    sost<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/13101_60_SOST_SOST.txt",head=T)
    sost<-sost[,c(4,7,10,8,11,12)]
    colnames(sost)<-c("Markername","sost_beta","sost_se","sost_P","sost_N","MAF")

    pqtl<-read.table(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_SMR_clean_ccFDR.txt",sep=""),head=T)
    tem<-read.table(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/sost_gw_NoSV_INFO_ind.clumped",sep=""),head=T)
    tem_rs<-tem[,c(3,2)]
    sost_ind<-merge(tem_rs,pqtl,by="SNP")
    sost_ind<-sost_ind[,-2]
    for(m in 1:nrow(sost_ind)){
        tem_2<-sost_ind[m,]
        tem_2$low<-tem_2$POS-100*1000
        tem_2$high<-tem_2$POS+100*1000
        pqtl_region<-filter(.data=pqtl,CHR==tem_2$CHR&POS>=tem_2$low&POS<=tem_2$high)
        pqtl_region_clean<-pqtl_region[,c(1,5,6,7,8)]
        colnames(pqtl_region_clean)<-c("Markername","pqtl_beta","pqtl_se","pqtl_P","pqtl_N")
        sost_pqtl<-merge(sost,pqtl_region_clean,by="Markername")
        sost_pqtl<-sost_pqtl[order(sost_pqtl$sost_P),]
        sost_pqtl_Dup<-sost_pqtl[!duplicated(sost_pqtl$Markername),]
        result <- coloc.abf(dataset2=list(pvalues=sost_pqtl_Dup$sost_P, type="quant", N=sost_pqtl_Dup$sost_N,snp=sost_pqtl_Dup$Markername),
        dataset1=list(pvalues=sost_pqtl_Dup$pqtl_P, type="quant", N=sost_pqtl_Dup$pqtl_N,snp=sost_pqtl_Dup$Markername),MAF=sost_pqtl_Dup$MAF,
        p1 = 1e-04, p2 = 1e-04,p12 = 1e-05)
        
        summary=matrix(,ncol=6)
        colnames(summary)<-c("SNP","PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf")

        summary<-rbind(summary,t(as.matrix(result$summary)))
        summary<-as.data.frame(summary)
        summary<-na.omit(summary)
        summary_1<-summary
        need_result<-filter(.data=summary_1,PP.H4.abf > 0.7)
    if(nrow(need_result)>0){
        tem_2$coloc<-"Yes"
    }else{
        tem_2$coloc<-"No"
    }
    tem_2$trait<-"eBMD"
    tem_2_clean<-tem_2[,c(1,14,15)]
    newdata<-rbind(newdata,tem_2_clean)
    }
newdata<-na.omit(newdata)
tem_INFO<-tem[,c(3,1,4)]
newdata_INFO<-merge(newdata,tem_INFO,by.x="SNP",by.y="SNP")
write.table(newdata_INFO,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/sost_gw_NoSV_eBMD_coloc.txt",sep="\t",quote=F,row.names=F)
########################
rm(list=ls())


A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_gw_NoSV_2_info_eBMD.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw.R')

tem<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/sost_gw_NoSV_INFO_ind.clumped",sep=""),head=T)
tem_rs<-tem[,c(3)]

dat<-merge(tem_rs,A_final,by.x="SNP",by.y="SNP.x")
resultend=data.frame(MR_ivw(dat))
########################################################################
source activate locuszoom

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/locuszoom/B4_250kb_AAeqtl

/storage/zhenghoufengLab/share/software/locuszoom/bin/locuszoom \
	--epacts B4GALNT3_250kb_AAeQTL.txt.gz \
	--markercol  SNP \
	--pvalcol PVALUE \
	--flank 5kb \
	--refgene B4GALNT3 \
	--source 1000G_Nov2014 \
	--build hg19 \
	--pop EUR

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/locuszoom/sost_pqtl_B4250kb

/storage/zhenghoufengLab/share/software/locuszoom/bin/locuszoom \
	--epacts sost_pqtl_B4250k_V37_locuszoom.txt.gz \
	--markercol  SNP \
	--pvalcol PVALUE \
	--flank 5kb \
	--refgene B4GALNT3 \
	--source 1000G_Nov2014 \
	--build hg19 \
	--pop EUR

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/locuszoom/B4_250kb_BMD

/storage/zhenghoufengLab/share/software/locuszoom/bin/locuszoom \
	--epacts B4_250kb_BMD.txt.gz \
	--markercol  SNP \
	--pvalcol PVALUE \
	--flank 5kb \
	--refgene B4GALNT3 \
	--source 1000G_Nov2014 \
	--build hg19 \
	--pop EUR

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/locuszoom/B4_AF_250kb

/storage/zhenghoufengLab/share/software/locuszoom/bin/locuszoom \
	--epacts B4_250kb_AF_C.txt.gz \
	--markercol  SNP \
	--pvalcol PVALUE \
	--flank 5kb \
	--refgene B4GALNT3 \
	--source 1000G_Nov2014 \
	--build hg19 \
	--pop EUR

########################################################################
rm(list=ls())
library(dplyr)
library(tidyr)
library(data.table)

chr_pos<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim",head=F)
chr_pos<-filter(.data=chr_pos,V1==12)
chr_pos$Markername<-paste(chr_pos$V1,chr_pos$V4,sep=":")
chr_pos_clean<-chr_pos[,c(7,2,1,4)]

#eqtl<-fread("/storage/zhenghoufengLab/qianyu/data/eQTL/Artery_Tibial.allpairs.txt/B4_AT.log")
eqtl<-fread("/storage/zhenghoufengLab/qianyu/data/eQTL/Artery_Coronary.allpairs.txt/B4GALNT3.log")

eqtl_species=separate(eqtl,col=1,into=c("chr","Pos","Allele1","Allele2","version"),sep="_",remove=TRUE)
colnames(eqtl_species)<-c("chr","Pos","Ref","Alt","version","tss_distance","ma_samples","ma_count","maf","pval_nominal","slope","slope_se","gene_id")
eqtl_species$Markername<-paste(eqtl_species$chr,eqtl_species$Pos,sep=":")
eqtl_species_clean<-eqtl_species[,c(14,10)]

final<-merge(eqtl_species_clean,chr_pos_clean,by="Markername")
final_clean<-final[,c(3,4,5,5,2)]
colnames(final_clean)<-c("SNP","#CHROM","BEGIN","END","PVALUE")
#write.table(final_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/locuszoom/B4_250kb_ATeqtl/B4GALNT3_250kb_ATeQTL.txt",sep="\t",quote=F,row.names=F)
write.table(final_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/locuszoom/B4_250kb_ACeqtl/B4GALNT3_250kb_ACeQTL.txt",sep="\t",quote=F,row.names=F)

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/locuszoom/B4_250kb_ATeqtl/
/storage/zhenghoufengLab/qianyu/Software/tabix-0.2.6/bgzip B4GALNT3_250kb_ATeQTL.txt
/storage/zhenghoufengLab/qianyu/Software/tabix-0.2.6/tabix -c 2 -b 3 -e 4 -S 1 B4GALNT3_250kb_ATeQTL.txt.gz

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/locuszoom/B4_250kb_ACeqtl/
/storage/zhenghoufengLab/qianyu/Software/tabix-0.2.6/bgzip B4GALNT3_250kb_ACeQTL.txt
/storage/zhenghoufengLab/qianyu/Software/tabix-0.2.6/tabix -c 2 -b 3 -e 4 -S 1 B4GALNT3_250kb_ACeQTL.txt.gz

source activate locuszoom

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/locuszoom/B4_250kb_ATeqtl/

/storage/zhenghoufengLab/share/software/locuszoom/bin/locuszoom \
--epacts B4GALNT3_250kb_ATeQTL.txt.gz \
--markercol  SNP \
--pvalcol PVALUE \
--flank 5kb \
--refgene B4GALNT3 \
--source 1000G_Nov2014 \
--build hg19 \
--pop EUR

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/locuszoom/B4_250kb_ACeqtl/

/storage/zhenghoufengLab/share/software/locuszoom/bin/locuszoom \
--epacts B4GALNT3_250kb_ACeQTL.txt.gz \
--markercol  SNP \
--pvalcol PVALUE \
--flank 5kb \
--refgene B4GALNT3 \
--source 1000G_Nov2014 \
--build hg19 \
--pop EUR  
#########################################################################
#forest plot
#https://blog.csdn.net/dege857/article/details/127859291
#https://zhuanlan.zhihu.com/p/27207710
rm(list=ls())

library(forestplot)
library(forestploter)
library(readxl)
library(ggplot2)
dt<-read_excel("E:\\PHD\\Project 3 Sclerostin and CVD\\Manuscript\\20230325\\new remove mmr\\forest\\F4 A.xlsx")
#创建空列，用来存放森林图的图形部分
dt$' '<-paste(rep(" ",20),collapse=" ")#空格大小，反映到图片，就是森林图的大小
dt$lower<-dt$beta-1.96*dt$SE
dt$high<-dt$beta+1.96*dt$SE

tm <- forest_theme(base_size = 10,  #文本的大小
                   # Confidence interval point shape, line type/color/width
                   ci_pch = 15,   #可信区间点的形状
                   ci_col = "black",    #CI的颜色
                   ci_fill = "black",     #ci颜色填充
                   ci_alpha = 1,        #ci透明度
                   ci_lty = 1,            #CI的线型
                   ci_lwd = 1.5,          #CI的线宽
                   ci_Theight = 0.2, # Set an T end at the end of CI  ci的高度，默认是NULL
                   # Reference line width/type/color   参考线默认的参数，中间的竖的虚线
                   refline_lwd = 1,       #中间的竖的虚线
                   refline_lty = "dashed",
                   refline_col = "grey20",
                   # Vertical line width/type/color  垂直线宽/类型/颜色   可以添加一条额外的垂直线，如果没有就不显示
                   vertline_lwd = 1,              #可以添加一条额外的垂直线，如果没有就不显示
                   vertline_lty = "dashed",
                   vertline_col = "grey20")

plot<-forest(dt[,c(1:3,8,7,6)],#构图所用数据，这个顺序是成图顺序
             est=dt$beta,lower=dt$lower,upper=dt$high,ci_column=4,#森林图数据以及在图上的位置
             ref_line=0,#参考线
             arrow_lab=c("Decreasing","Increasing"),#增加x轴标注
             xlim =c(-0.13,0.1),#设置坐标轴的限制范围
             ticks_at=c(-0.1,-0.05,0,0.05,0.1),#设置坐标轴刻度位置
             theme=tm)

plot<-edit_plot(plot,row=c(1,2),col=4,which="ci",gp=gpar(col="#377eb8",fill="#377eb8"))
plot<-edit_plot(plot,row=c(3,4),col=4,which="ci",gp=gpar(col="#4daf4a",fill="#4daf4a"))
plot<-edit_plot(plot,row=c(5),col=4,which="ci",gp=gpar(col="#377133",fill="#377133"))
plot<-edit_plot(plot,row=c(1,2),which="background",gp=gpar(fill=c("#eff3f2")))
plot<-edit_plot(plot,row=c(3,4,5),which="background",gp=gpar(fill=c("white")))

plot<-add_border(plot,row=NULL,col=NULL,part="header",where=c("top"))#增加上端粗横线
p1<-add_border(plot,row=NULL,col=NULL,part="header",where=c("bottom"))#增加下端粗横线

p1
######################
dt<-read_excel("E:\\PHD\\Project 3 Sclerostin and CVD\\Manuscript\\20230325\\new remove mmr\\forest\\F4 B.xlsx")
#创建空列，用来存放森林图的图形部分
dt$' '<-paste(rep(" ",20),collapse=" ")#空格大小，反映到图片，就是森林图的大小
dt$lower<-dt$OR-1.96*dt$`95% CI`
dt$high<-dt$OR+1.96*dt$`95% CI`

plot<-forest(dt[,c(1:3,8,7,6)],#构图所用数据，这个顺序是成图顺序
             est=dt$OR,lower=dt$lower,upper=dt$high,ci_column=4,#森林图数据以及在图上的位置
             ref_line=1,#参考线
             arrow_lab=c("Decreasing","Increasing"),#增加x轴标注
             xlim =c(0.9,1.8),#设置坐标轴的限制范围
             ticks_at=c(0.9,1,1.2,1.4,1.6),#设置坐标轴刻度位置
             theme=tm)

plot<-edit_plot(plot,row=c(1,2),col=4,which="ci",gp=gpar(col="#377eb8",fill="#377eb8"))
plot<-edit_plot(plot,row=c(3,4),col=4,which="ci",gp=gpar(col="#4daf4a",fill="#4daf4a"))
plot<-edit_plot(plot,row=c(5),col=4,which="ci",gp=gpar(col="#377133",fill="#377133"))
plot<-edit_plot(plot,row=c(1,2),which="background",gp=gpar(fill=c("#eff3f2")))
plot<-edit_plot(plot,row=c(3,4,5),which="background",gp=gpar(fill=c("white")))

plot<-add_border(plot,row=NULL,col=NULL,part="header",where=c("top"))#增加上端粗横线
p2<-add_border(plot,row=NULL,col=NULL,part="header",where=c("bottom"))#增加下端粗横线

p2

######################
library(cowplot)
save_plot("E:\\PHD\\Project 3 Sclerostin and CVD\\Manuscript\\20230325\\new remove mmr\\forest\\test.pdf",
plot_grid(p1, p2,labels = "AUTO", ncol = 1,align = "v"),
base_width =13.5, base_height =5,units = "in",dpi = 500)
##############################################################################################################
rm(list=ls())

library(data.table)
library(dplyr)
Dat<-fread("C:\\Users\\qianyu\\Desktop\\20230310\\火山图\\singleMR.txt")
Dat$ZSTAT<-Dat$beta/Dat$se
Dat$log10_P<--log10(Dat$`P-value`)
Dat$color[Dat$`FDR-corrected P-value` < 0.01 & Dat$ZSTAT > 0]<-"Positive"
Dat$color[Dat$`FDR-corrected P-value` < 0.01 & Dat$ZSTAT < 0]<-"Negative"
Dat$color[Dat$`FDR-corrected P-value` >= 0.01]<-"No Significant"
Dat$color<-as.factor(Dat$color)
#Dat$color<-factor(Dat$color,levels=c('Negative','Positive','No Significant'))

library(ggplot2)
library(ggrepel)
#读取数据
#确定是上调还是下调，用于给图中点上色）
#Dat$threshold = factor(ifelse(Dat$FDR < 0.05 & abs(Dat$log2FC) >= 1, ifelse(Dat$log2FC>= 1 ,'Up','Down'),'NoSignifi'),levels=c('Up','Down','NoSignifi'))


p1<-ggplot(Dat,aes(x=ZSTAT,y=log10_P,color=color))+
  geom_point()+
  scale_color_manual(values=c("#ff4757", "#d2dae2","#546de5"))+#确定点的颜色
  geom_text_repel(
    data = subset(Dat,Dat$color=="Negative"),
    aes(label = `SNP (Chromosome:Position)`),
    size = 3,
    color = "black", show.legend = FALSE,max.overlaps=10)+#添加关注的点的基因名
  theme_bw()+#修改图片背景
  theme(
    legend.title = element_blank()#不显示图例标题
  )+
  ylab('-log10 (p-adj)')+#修改y轴名称
  xlab('Z score')+#修改x轴名称
  theme(panel.grid=element_blank())+#去除网格
  geom_vline(xintercept=c(0),lty=3,col="black",lwd=0.5) +#添加横线|FoldChange|>2
  geom_hline(yintercept = c(-log10(0.005)),lty=3,col=c("black"),lwd=0.5#添加竖线padj<0.05
  )

p1

ggsave("C:\\Users\\qianyu\\Desktop\\20230310\\火山图\\test.pdf",
width =10, height =13,units = "in",dpi = 500)
