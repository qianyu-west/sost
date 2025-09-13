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
--clump-r2 0.6 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_6

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc.txt \
--clump-kb 500 \
--clump-r2 0.4 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_4

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc.txt \
--clump-kb 500 \
--clump-r2 0.2 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_2

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc.txt \
--clump-kb 500 \
--clump-r2 0.1 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_01

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc.txt \
--clump-kb 500 \
--clump-r2 0.01 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_001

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
    for(n in c(1,"001","01",2,4,6,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }

      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc.txt"))
      ind<-ind[,c(1)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-"whole"
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_raw_01_whole.txt",sep=""),sep="\t",quote=F,row.names=F)
#手动大写 stroke alleles
#################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_raw_01_whole.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw.R')
outcome<-c("eBMD_UKB","AF","AS","HF","CAD")
pqtl<-c(1,"001","01")

newdata=matrix(,ncol=11)
colnames(newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(m in 1:3){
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_result_r2_01_whole.txt",sep="\t",quote=F,row.names = F)
#################################################################
rm(list=ls())
library(data.table)
ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc.txt"))
ind<-ind[,c(1)]
write.table(ind,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_whole_rs.txt",quote=F,row.names=F,col.names=F)

module load plink/1.90

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--extract /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_whole_rs.txt \
--make-bed \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_whole

plink \
--bfile /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_whole \
--r2 \
--ld-window 9999 \
--ld-window-kb 10000 \
--ld-window-r2 0 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_whole_LD

#################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

ld<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_sigMR_raw_ind_14_ld_matrix.txt",head=T)
ld$id<-colnames(ld)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_raw_01_whole.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw_ld.R')
outcome<-c("eBMD_UKB","AF","AS","HF","CAD")
pqtl<-c("2","4","8")

MR_newdata=matrix(,ncol=11)
colnames(MR_newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(t in 1:3){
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_result_r2_28_whole.txt",sep="\t",quote=F,row.names = F)
#################################################################################################################################################################
rm(list=ls())
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_sigMR_INFO.txt")
out_trait<-c("dbp","sbp","HDL","LDL","TC","logTG","HbA1c")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 1:2){
    out<-fread(paste("/storage/zhenghoufengLab/gujiaxuan/project/antihypertension_drug/snp_data/",out_trait[m],"_gwas.txt",sep=""))
    out<-out[,c(1,4,5,7,8,9)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
    for(n in c(1,"001","01",2,4,6,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }

      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc.txt"))
      ind<-ind[,c(1)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-"whole"
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_bp_whole_raw.txt",sep=""),sep="\t",quote=F,row.names=F)
newdata_2<-filter(.data=newdata,Exp_A1==Out_A1|Exp_A1==Out_A2)
newdata_3<-filter(.data=newdata_2,Exp_A2==Out_A1|Exp_A2==Out_A2)

write.table(newdata_3,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_bp_whole_removeDup.txt",sep=""),sep="\t",quote=F,row.names=F)
##################
rm(list=ls())
library(data.table)
library(dplyr)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_sigMR_INFO.txt")
out_trait<-c("dbp","sbp","HDL","LDL","TC","logTG","HbA1c")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 3:6){
    out<-fread(paste("/storage/zhenghoufengLab/share/database/obesity/lipid/",out_trait[m],"_gwas.txt",sep=""))
    out<-out[,c(1,5,4,7,8,9)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
    for(n in c(1,"001","01",2,4,6,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }

      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc.txt"))
      ind<-ind[,c(1)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-"whole"
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_lipid_whole_raw.txt",sep=""),sep="\t",quote=F,row.names=F)
newdata_2<-filter(.data=newdata,Exp_A1==Out_A1|Exp_A1==Out_A2)
newdata_3<-filter(.data=newdata_2,Exp_A2==Out_A1|Exp_A2==Out_A2)

write.table(newdata_3,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_lipid_whole_removeDup.txt",sep=""),sep="\t",quote=F,row.names=F)

##################
rm(list=ls())
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_sigMR_INFO.txt")
out_trait<-c("dbp","sbp","HDL","LDL","TC","logTG","HbA1c")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 7:7){
    out<-fread(paste("/storage/zhenghoufengLab/qianyu/data/Sumstats/T2D/MAGIC1000G_",out_trait[m],"_EUR.tsv",sep=""),fill=TRUE)
    out<-out[,c(1,4,5,7,8,9)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
    for(n in c(1,"001","01",2,4,6,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }

      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_singleMRsig_coloc.txt"))
      ind<-ind[,c(1)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-"whole"
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_ha1bc_whole_raw.txt",sep=""),sep="\t",quote=F,row.names=F)
newdata_2<-filter(.data=newdata,Exp_A1==Out_A1|Exp_A1==Out_A2)
newdata_3<-filter(.data=newdata_2,Exp_A2==Out_A1|Exp_A2==Out_A2)

write.table(newdata_3,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_ha1bc_whole_removeDup.txt",sep=""),sep="\t",quote=F,row.names=F)
#################################################################
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_ha1bc_whole_removeDup.txt")
B<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_lipid_whole_removeDup.txt")
C<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_bp_whole_removeDup.txt")

A_B<-rbind(A,B)
A_B_C<-rbind(A_B,C)
write.table(A_B_C,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_whole_removeDup.txt",sep="\t",quote=F,row.names=F)
#################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_whole_removeDup.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw.R')
outcome<-c("dbp","sbp","HDL","LDL","TC","logTG","HbA1c")
pqtl<-c(1,"001","01")

newdata=matrix(,ncol=11)
colnames(newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(m in 1:3){
    for(i in 1:7){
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_result_r2_01_mediator_whole.txt",sep="\t",quote=F,row.names = F)
#################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

ld<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_sigMR_raw_ind_14_ld_matrix.txt",head=T)
ld$id<-colnames(ld)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_sigMR_coloc_MR_whole_removeDup.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw_ld.R')
outcome<-c("dbp","sbp","HDL","LDL","TC","logTG","HbA1c")
pqtl<-c("2","4","6","8")

MR_newdata=matrix(,ncol=11)
colnames(MR_newdata) <- c("SNPs","beta", "se", "P_value", "OR","low_95CI","Upper_95CI","P_intercept", "Qrs","Exp","Out")
for(t in 1:4){
    for(i in 1:7){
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_sigMR_result_r2_28_mediator_whole.txt",sep="\t",quote=F,row.names = F)
#################################################
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/LDSC
source activate ldsc13
/storage/zhenghoufengLab/qianyu/Software/ldsc/ldsc.py \
--ref-ld-chr /storage/zhenghoufengLab/qianyu/Software/ldsc/eur_w_ld_chr/ \
--out eBMD_newRela_UKB_SOST_LDSC \
--rg eBMD_newRela_UKB.sumstats.gz,SOST.sumstats.gz \
--w-ld-chr /storage/zhenghoufengLab/qianyu/Software/ldsc/eur_w_ld_chr/ 
#################################################
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/SOST_clean_sig.txt")
A_clean<-A[,c(1,6)]
colnames(A_clean)<-c("SNP","P")
colnames(A)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P")
write.table(A_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/SOST_whole_GWsig.txt",sep="\t",quote=F,row.names=F)
write.table(A,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/SOST_clean_sig.txt",sep="\t",quote=F,row.names=F)
#################################################
module load plink/1.90
plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/SOST_whole_GWsig.txt \
--clump-kb 500 \
--clump-r2 0.001 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/SOST_whole_GWsig_ind_01
#################################################
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/SOST_clean_sig.txt")
out_trait<-c("eBMD_UKB","AF","AS","HF","CAD")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 1:1){
    out<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/",out_trait[m],"_SMR_clean_ccFDR.txt",sep=""))
    out<-out[,c(1,2,3,5,6,7)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/SOST_whole_GWsig_ind_01.clumped"))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-"0.001"
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_wholeG_raw_01_whole.txt",sep=""),sep="\t",quote=F,row.names=F)
#################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_wholeG_raw_01_whole.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw.R')
outcome<-c("eBMD_UKB","AF","AS","HF","CAD")
pqtl<-c("0.001")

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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_wholeG_result_r2_01_whole.txt",sep="\t",quote=F,row.names = F)
#################################################################
module load plink/1.90
plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/SOST_whole_GWsig.txt \
--clump-kb 500 \
--clump-r2 0.8 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/SOST_whole_GWsig_ind_8
#################################################
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/SOST_clean_sig.txt")
out_trait<-c("eBMD_UKB","AF","AS","HF","CAD")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 1:1){
    out<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/",out_trait[m],"_SMR_clean_ccFDR.txt",sep=""))
    out<-out[,c(1,2,3,5,6,7)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/SOST_whole_GWsig_ind_8.clumped"))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-"0.8"
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_wholeG_raw_08_whole.txt",sep=""),sep="\t",quote=F,row.names=F)

newdata_rs<-newdata[,c(1)]
newdata_rs<-na.omit(newdata_rs)

write.table(newdata_rs,
paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_wholeG_raw_08_whole_rs.txt",sep=""),
sep="\t",quote=F,row.names=F)
#################################################
module load plink/1.90

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--extract /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_wholeG_raw_08_whole_rs.txt \
--make-bed \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_wholeG_raw_08_whole_raw

plink \
--bfile /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_wholeG_raw_08_whole_raw \
--r square \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_wholeG_raw_08_whole_raw_ld
#################################################################
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_wholeG_raw_08_whole_raw_ld.ld")
B<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_wholeG_raw_08_whole_rs.txt")
B$rank<-1:nrow(B)
colnames(B)<-c("SNP_A","rank_A")
A_B_1<-merge(A,B,by="SNP_A")
colnames(B)<-c("SNP_B","rank_B")
A_B_2<-merge(A_B_1,B,by="SNP_B")

newdata<-data.frame(nrow=nrow(B),ncol=nrow(B))
for(n in 1:nrow(B)){
    newdata[n,n]<-1
}
for(n in 1:nrow(A_B_2)){
    tem<-A_B_2[n,]
    newdata[tem$rank_A,tem$rank_B]<-tem$R2
    newdata[tem$rank_B,tem$rank_A]<-tem$R2
}

newdata[is.na(newdata)]=0
write.table(newdata,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_wholeG_raw_08_ld_matrix.txt",sep="\t")
#手动替换
#################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

ld<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_wholeG_raw_08_ld_matrix.txt",head=T)
ld$id<-colnames(ld)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_wholeG_raw_08_whole_new.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw_ld.R')
outcome<-c("eBMD_UKB","AF","AS","HF","CAD")
pqtl<-c("1","2","4","6","0.8")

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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_wholeG_result_r2_08_whole.txt",sep="\t",quote=F,row.names = F)
#################################################################
rm(list=ls())
library(coloc)

newdata=matrix(,ncol=3)
colnames(newdata)<-c("SNP","coloc","trait")

summary_1=matrix(,ncol=7)
colnames(summary_1)<-c("SNP","PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf","")

    sost<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/13101_60_SOST_SOST.txt",head=T)
    sost<-sost[,c(4,7,10,8,11,12)]
    colnames(sost)<-c("Markername","sost_beta","sost_se","sost_P","sost_N","MAF")

    pqtl<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/AF_SMR_clean_ccFDR.txt",sep=""),head=T)
    pqtl$p<-as.numeric(pqtl$p)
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
    tem_2$trait<-"AF"
    tem_2_clean<-tem_2[,c(1,14,15)]
    newdata<-rbind(newdata,tem_2_clean)
    }
newdata<-na.omit(newdata)
tem_INFO<-tem[,c(3,1,4)]
newdata_INFO<-merge(newdata,tem_INFO,by.x="SNP",by.y="SNP")
write.table(newdata_INFO,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/sost_gw_NoSV_AF_coloc.txt",sep="\t",quote=F,row.names=F)
###########################################
#lava
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/SOST_BMD_CVD/LAVA/SOST_CVD_LAVA_bivar_samplecor.txt")
loci = fread("/storage/zhenghoufengLab/qianyu/Software/LAVA/Locus.txt")
B<-merge(A,loci,by.x="loci",by.y="LOC")
write.table(B,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/SOST_BMD_CVD/LAVA/SOST_CVD_LAVA_bivar_samplecor_Pos.txt",sep="\t",quote=F,row.names=F)