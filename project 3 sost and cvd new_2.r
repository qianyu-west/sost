sost pqtl gw sig /storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/sost_5e8.txt
#sost ENSG00000167941
sost cis-eqtl sig (gtex v7) /storage/zhenghoufengLab/qianyu/data/eQTL/Artery_Tibial.allpairs.txt/SOST_Artery_Tibia.log
sost cis-eqtl sig (gtex v7) /storage/zhenghoufengLab/qianyu/data/eQTL/Whole_Blood.allpairs.txt/SOST_Whole_Blood.log NA\search
sost cis-eqtl sig (gtex v7) /storage/zhenghoufengLab/qianyu/data/eQTL/Artery_Aorta.allpairs.txt/SOST_Artery_Aorta.log
sost cis-eqtl sig (gtex v7) /storage/zhenghoufengLab/qianyu/data/eQTL/Artery_Coronary.allpairs.txt/SOST_Artery_Coronary.log
sost cis-eqtl sig (gtex v7) /storage/zhenghoufengLab/qianyu/data/eQTL/Heart_Atrial_Appendage.allpairs.txt/SOST_Heart_Atrial_Appendage.log
sost cis-eqtl sig (gtex v7) /storage/zhenghoufengLab/qianyu/data/eQTL/Heart_Left_Ventricle.allpairs.txt/SOST_Heart_Left_Ventricle.log NA\search

sost cis-eqtl sig (eqtlgen) NA\search
#################################################################################################################################################################
rm(list=ls())
library(dplyr)
library(tidyr)
library(data.table)

eur<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim")
eur<-eur[,c(2,1,4)]
eur$Markername<-paste(eur$V1,eur$V4,sep=":")
eur<-eur[,c(1,4)]

tissue<-c("Artery_Tibial","Artery_Aorta","Artery_Coronary","Heart_Atrial_Appendage")

newdata=matrix(,ncol=3)
colnames(newdata)<-c("SNP","qtl_P","trait")

for(n in 1:4){
    eqtl<-fread(paste("/storage/zhenghoufengLab/qianyu/data/eQTL/",tissue[n],".allpairs.txt","/SOST_",tissue[n],".log",sep=""))
    eqtl_species=separate(eqtl,col=1,into=c("chr","Pos","Allele1","Allele2","version"),sep="_",remove=TRUE)
    colnames(eqtl_species)<-c("chr","Pos","Ref","Alt","version","tss_distance","ma_samples","ma_count","maf","pval_nominal","slope","slope_se","gene_id")
    eqtl_species$Markername<-paste(eqtl_species$chr,eqtl_species$Pos,sep=":")
    eqtl_species_rs<-merge(eqtl_species,eur,by="Markername")
    eqtl_species_rs<-eqtl_species_rs[order(eqtl_species_rs$pval_nominal),]
    eqtl_species_rs$order<-1:nrow(eqtl_species_rs)
    eqtl_species_rs$fdr<-eqtl_species_rs$pval_nominal*nrow(eqtl_species_rs)/eqtl_species_rs$order
    write.table(eqtl_species_rs,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S1/SOST_",tissue[n],"_info.txt",sep=""),sep="\t",quote=F,row.names=F)
    eqtl_species_rs_sig<-filter(.data=eqtl_species_rs,fdr<0.05)
    name<-paste("SOST_eqtl_",tissue[n],sep="")
    eqtl_species_rs_sig$Trait<-name
    eqtl_species_rs_sig_clean<-eqtl_species_rs_sig[,c(15,11,18)]
    colnames(eqtl_species_rs_sig_clean)<-c("SNP","qtl_P","trait")
    newdata<-rbind(newdata,eqtl_species_rs_sig_clean)
}
newdata<-na.omit(newdata)

pqtl<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/sost_5e8.txt")
pqtl_clean<-pqtl[,c("rsids","Pval")]
pqtl_clean$trait<-"SOST_pqtl"
colnames(pqtl_clean)<-c("SNP","qtl_P","trait")

eqtl_pqtl<-rbind(newdata,pqtl_clean)
write.table(eqtl_pqtl,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S1/SOST_eqtl_pqtl_info.txt",sep=""),sep="\t",quote=F,row.names=F)
#################################################################################################################################################################
#lava
library(data.table)
library(dplyr)
library(ggplot2)
library(ggrepel)
###########
#ebmd
A<-fread("E:\\PHD\\Project 3 Sclerostin and CVD\\data\\LAVA\\SOST_CVD_LAVA_bivar_samplecor.txt")
A<-na.omit(A)
#eBMD_UKB
PD_LSBMD<-filter(.data=A,phen1=="eBMD_UKB"&phen2=="SOST")

PD_LSBMD$log10p<-log(PD_LSBMD$p,10)*-1

PD_LSBMD<-PD_LSBMD[order(PD_LSBMD$p),]
PD_LSBMD$order<-1:nrow(PD_LSBMD)
PD_LSBMD$fdr<-PD_LSBMD$p*nrow(PD_LSBMD)/PD_LSBMD$order
PD_LSBMD_FDRsig<-filter(.data=PD_LSBMD,fdr<0.05)

PD_LSBMD$color[PD_LSBMD$fdr<0.05&PD_LSBMD$rho>0]<-"1"
PD_LSBMD$color[PD_LSBMD$fdr<0.05&PD_LSBMD$rho<0]<-"3"
PD_LSBMD$color[PD_LSBMD$fdr>0.05&PD_LSBMD$p<0.05&PD_LSBMD$rho>0]<-"2"
PD_LSBMD$color[PD_LSBMD$fdr>0.05&PD_LSBMD$p<0.05&PD_LSBMD$rho<0]<-"4"
PD_LSBMD$color[PD_LSBMD$p>0.05]<-"5"

ggplot(PD_LSBMD,aes(x=rho,y=log10p,color=color))+
  geom_point()+
  theme_bw()+#修改图片背景
  scale_color_manual(values=c("blue","#6495ED","#A52A2A","#FF0000FF","#808080"))+
  theme(legend.title = element_blank())+#不显示图例标题
  ylab('-log10 P-value')+#修改y轴名称
  xlab('rho between SOST and eBMD_UKB')+#修改x轴名称
  theme(panel.grid=element_blank())+#去除网格
  geom_vline(xintercept=c(0),lty=3,col="black",lwd=0.5) +#添加横线|FoldChange|>2
  geom_hline(yintercept = c(-log10(0.05)),lty=3,col=c("black"),lwd=0.5)#添加竖线padj<0.05
#AF
PD_LSBMD<-filter(.data=A,phen1=="AF"&phen2=="SOST")

PD_LSBMD$log10p<-log(PD_LSBMD$p,10)*-1

PD_LSBMD<-PD_LSBMD[order(PD_LSBMD$p),]
PD_LSBMD$order<-1:nrow(PD_LSBMD)
PD_LSBMD$fdr<-PD_LSBMD$p*nrow(PD_LSBMD)/PD_LSBMD$order
PD_LSBMD_FDRsig<-filter(.data=PD_LSBMD,fdr<0.05)

PD_LSBMD$color[PD_LSBMD$fdr<0.05&PD_LSBMD$rho>0]<-"1"
PD_LSBMD$color[PD_LSBMD$fdr<0.05&PD_LSBMD$rho<0]<-"3"
PD_LSBMD$color[PD_LSBMD$fdr>0.05&PD_LSBMD$p<0.05&PD_LSBMD$rho>0]<-"2"
PD_LSBMD$color[PD_LSBMD$fdr>0.05&PD_LSBMD$p<0.05&PD_LSBMD$rho<0]<-"4"
PD_LSBMD$color[PD_LSBMD$p>0.05]<-"5"

ggplot(PD_LSBMD,aes(x=rho,y=log10p,color=color))+
  geom_point()+
  theme_bw()+#修改图片背景
  scale_color_manual(values=c("blue","#6495ED","#A52A2A","#FF0000FF","#808080"))+
  theme(legend.title = element_blank())+#不显示图例标题
  ylab('-log10 P-value')+#修改y轴名称
  xlab('rho between SOST and AF')+#修改x轴名称
  theme(panel.grid=element_blank())+#去除网格
  geom_vline(xintercept=c(0),lty=3,col="black",lwd=0.5) +#添加横线|FoldChange|>2
  geom_hline(yintercept = c(-log10(0.05)),lty=3,col=c("black"),lwd=0.5)#添加竖线padj<0.05
#HF
PD_LSBMD<-filter(.data=A,phen1=="HF"&phen2=="SOST")

PD_LSBMD$log10p<-log(PD_LSBMD$p,10)*-1

PD_LSBMD<-PD_LSBMD[order(PD_LSBMD$p),]
PD_LSBMD$order<-1:nrow(PD_LSBMD)
PD_LSBMD$fdr<-PD_LSBMD$p*nrow(PD_LSBMD)/PD_LSBMD$order
PD_LSBMD_FDRsig<-filter(.data=PD_LSBMD,fdr<0.05)

PD_LSBMD$color[PD_LSBMD$fdr<0.05&PD_LSBMD$rho>0]<-"1"
PD_LSBMD$color[PD_LSBMD$fdr<0.05&PD_LSBMD$rho<0]<-"3"
PD_LSBMD$color[PD_LSBMD$fdr>0.05&PD_LSBMD$p<0.05&PD_LSBMD$rho>0]<-"2"
PD_LSBMD$color[PD_LSBMD$fdr>0.05&PD_LSBMD$p<0.05&PD_LSBMD$rho<0]<-"4"
PD_LSBMD$color[PD_LSBMD$p>0.05]<-"5"

ggplot(PD_LSBMD,aes(x=rho,y=log10p,color=color))+
  geom_point()+
  theme_bw()+#修改图片背景
  scale_color_manual(values=c("blue","#6495ED","#A52A2A","#FF0000FF","#808080"))+
  theme(legend.title = element_blank())+#不显示图例标题
  ylab('-log10 P-value')+#修改y轴名称
  xlab('rho between SOST and HF')+#修改x轴名称
  theme(panel.grid=element_blank())+#去除网格
  geom_vline(xintercept=c(0),lty=3,col="black",lwd=0.5) +#添加横线|FoldChange|>2
  geom_hline(yintercept = c(-log10(0.05)),lty=3,col=c("black"),lwd=0.5)#添加竖线padj<0.05
#CAD
PD_LSBMD<-filter(.data=A,phen1=="CAD"&phen2=="SOST")

PD_LSBMD$log10p<-log(PD_LSBMD$p,10)*-1

PD_LSBMD<-PD_LSBMD[order(PD_LSBMD$p),]
PD_LSBMD$order<-1:nrow(PD_LSBMD)
PD_LSBMD$fdr<-PD_LSBMD$p*nrow(PD_LSBMD)/PD_LSBMD$order
PD_LSBMD_FDRsig<-filter(.data=PD_LSBMD,fdr<0.05)

PD_LSBMD$color[PD_LSBMD$fdr<0.05&PD_LSBMD$rho>0]<-"1"
PD_LSBMD$color[PD_LSBMD$fdr<0.05&PD_LSBMD$rho<0]<-"3"
PD_LSBMD$color[PD_LSBMD$fdr>0.05&PD_LSBMD$p<0.05&PD_LSBMD$rho>0]<-"2"
PD_LSBMD$color[PD_LSBMD$fdr>0.05&PD_LSBMD$p<0.05&PD_LSBMD$rho<0]<-"4"
PD_LSBMD$color[PD_LSBMD$p>0.05]<-"5"

ggplot(PD_LSBMD,aes(x=rho,y=log10p,color=color))+
  geom_point()+
  theme_bw()+#修改图片背景
  scale_color_manual(values=c("blue","#6495ED","#FF0000FF","#808080"))+
  theme(legend.title = element_blank())+#不显示图例标题
  ylab('-log10 P-value')+#修改y轴名称
  xlab('rho between SOST and CAD')+#修改x轴名称
  theme(panel.grid=element_blank())+#去除网格
  geom_vline(xintercept=c(0),lty=3,col="black",lwd=0.5) +#添加横线|FoldChange|>2
  geom_hline(yintercept = c(-log10(0.05)),lty=3,col=c("black"),lwd=0.5)#添加竖线padj<0.05
#AS
PD_LSBMD<-filter(.data=A,phen1=="AS"&phen2=="SOST")

PD_LSBMD$log10p<-log(PD_LSBMD$p,10)*-1

PD_LSBMD<-PD_LSBMD[order(PD_LSBMD$p),]
PD_LSBMD$order<-1:nrow(PD_LSBMD)
PD_LSBMD$fdr<-PD_LSBMD$p*nrow(PD_LSBMD)/PD_LSBMD$order
PD_LSBMD_FDRsig<-filter(.data=PD_LSBMD,fdr<0.05)

PD_LSBMD$color[PD_LSBMD$fdr<0.05&PD_LSBMD$rho>0]<-"1"
PD_LSBMD$color[PD_LSBMD$fdr<0.05&PD_LSBMD$rho<0]<-"3"
PD_LSBMD$color[PD_LSBMD$fdr>0.05&PD_LSBMD$p<0.05&PD_LSBMD$rho>0]<-"2"
PD_LSBMD$color[PD_LSBMD$fdr>0.05&PD_LSBMD$p<0.05&PD_LSBMD$rho<0]<-"4"
PD_LSBMD$color[PD_LSBMD$p>0.05]<-"5"

ggplot(PD_LSBMD,aes(x=rho,y=log10p,color=color))+
  geom_point()+
  theme_bw()+#修改图片背景
  scale_color_manual(values=c("blue","#6495ED","#A52A2A","#FF0000FF","#808080"))+
  theme(legend.title = element_blank())+#不显示图例标题
  ylab('-log10 P-value')+#修改y轴名称
  xlab('rho between SOST and AS')+#修改x轴名称
  theme(panel.grid=element_blank())+#去除网格
  geom_vline(xintercept=c(0),lty=3,col="black",lwd=0.5) +#添加横线|FoldChange|>2
  geom_hline(yintercept = c(-log10(0.05)),lty=3,col=c("black"),lwd=0.5)#添加竖线padj<0.05

########################################################################################
rm(list=ls())
library(dplyr)
library(tidyr)
library(data.table)

tissue<-c("Artery_Tibial","Artery_Aorta","Artery_Coronary","Heart_Atrial_Appendage")

newdata=matrix(,ncol=3)
colnames(newdata)<-c("SNP","qtl_P","trait")

pqtl<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_SMR_clean_ccFDR.txt",sep=""))
#pqtl<-filter(.data=pqtl,p<1e-04)
pqtl$Markername<-paste(pqtl$CHR,pqtl$POS,sep=":")
pqtl_clean<-pqtl[,c(12,7,1)]
for(n in 1:4){
    eqtl<-fread(paste("/storage/zhenghoufengLab/qianyu/data/eQTL/",tissue[n],".allpairs.txt","/SOST_",tissue[n],".log",sep=""))
    eqtl_species=separate(eqtl,col=1,into=c("chr","Pos","Allele1","Allele2","version"),sep="_",remove=TRUE)
    colnames(eqtl_species)<-c("chr","Pos","Ref","Alt","version","tss_distance","ma_samples","ma_count","maf","pval_nominal","slope","slope_se","gene_id")
    eqtl_species$Markername<-paste(eqtl_species$chr,eqtl_species$Pos,sep=":")
    eqtl_species<-eqtl_species[order(eqtl_species$pval_nominal),]
    eqtl_species$order<-1:nrow(eqtl_species)
    eqtl_species$fdr<-eqtl_species$pval_nominal*nrow(eqtl_species)/eqtl_species$order
    eqtl_species_sig<-filter(.data=eqtl_species,fdr<0.05)

    eqtl_species_sig_rs<-eqtl_species_sig[,c(14,10,16)]
    eqtl_species_sig_rs_pqtl_sig<-merge(eqtl_species_sig_rs,pqtl_clean,by="Markername",all.x=TRUE)
    #eqtl_species_sig_rs_pqtl_sig<-merge(eqtl_species_sig_rs,pqtl_clean,by="Markername")
    name<-paste("SOST_eqtl_",tissue[n],sep="")
    eqtl_species_sig_rs_pqtl_sig$Trait<-name
    colnames(eqtl_species_sig_rs_pqtl_sig)<-c("Markername","eqtl_P","eqtl_fdrP","eBMD_P","SNP","trait")
    write.table(eqtl_species_sig_rs_pqtl_sig,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S2/",tissue[n],"_eqtlsig_ebmd_info.txt",sep=""),sep="\t",quote=F,row.names=F)
    #write.table(eqtl_species_sig_rs_pqtl_sig,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S2/",tissue[n],"_eqtlsig_ebmdsig_info.txt",sep=""),sep="\t",quote=F,row.names=F)
    #eqtl_species_sig_rs_pqtl_sig_clean<-eqtl_species_sig_rs_pqtl_sig[,c(5,2)]
    #colnames(eqtl_species_sig_rs_pqtl_sig_clean)<-c("SNP","P")
    #write.table(eqtl_species_sig_rs_pqtl_sig_clean,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S2/",tissue[n],"_eqtlsig_ebmdsig.txt",sep=""),sep="\t",quote=F,row.names=F)
}

module load plink/1.90

cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S2
cat tissue.txt |\
while read i
do
plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S2/${i}_eqtlsig_ebmdsig.txt \
--clump-kb 500 \
--clump-r2 0.1 \
--clump-p1 0.05 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/${i}_eqtlsig_ebmdsig_ind
done
#####################
tissue<-c("Artery_Tibial","Artery_Aorta","Artery_Coronary","Heart_Atrial_Appendage")

    sost<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_UKB_SMR_clean_ccFDR.txt",head=T)
    sost$Markername<-paste(sost$CHR,sost$POS,sep=":")
    sost_clean<-sost[,c(12,5,6,7,8,4)]
    colnames(sost_clean)<-c("Markername","sost_beta","sost_se","sost_P","sost_N","MAF")

newdata=matrix(,ncol=4)
colnames(newdata)<-c("Markername","SNP","coloc","trait")

for(n in 1:4){
    pqtl<-read.table(paste("/storage/zhenghoufengLab/qianyu/data/eQTL/",tissue[n],".allpairs.txt","/SOST_",tissue[n],".log",sep=""),head=F)
    pqtl_species=separate(pqtl,col=1,into=c("chr","Pos","Allele1","Allele2","version"),sep="_",remove=TRUE)
    colnames(pqtl_species)<-c("chr","Pos","Ref","Alt","version","tss_distance","ma_samples","ma_count","maf","pval_nominal","slope","slope_se","gene_id")
    pqtl_species$Markername<-paste(pqtl_species$chr,pqtl_species$Pos,sep=":")

    tem<-read.table(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/",tissue[n],"_eqtlsig_ebmdsig_ind.clumped",sep=""),head=T)
    tem_rs<-tem[,c(3,1,4)]
    tem_rs$Markername<-paste(tem_rs$CHR,tem_rs$BP,sep=":")
    tem_rs<-tem_rs[,c(1,4)]

    sost_ind<-merge(tem_rs,pqtl_species,by="Markername")
    for(m in 1:nrow(sost_ind)){
        tem_2<-sost_ind[m,]
        tem_2$Pos<-as.numeric(tem_2$Pos)
        tem_2$low<-tem_2$Pos-100*1000
        tem_2$high<-tem_2$Pos+100*1000
        pqtl_region<-filter(.data=pqtl_species,chr==tem_2$chr&Pos>=tem_2$low&Pos<=tem_2$high)
        pqtl_region_clean<-pqtl_region[,c(14,11,12,10,7)]
        colnames(pqtl_region_clean)<-c("Markername","pqtl_beta","pqtl_se","pqtl_P","pqtl_N")
        sost_pqtl<-merge(sost_clean,pqtl_region_clean,by="Markername")
        result <- coloc.abf(dataset2=list(pvalues=sost_pqtl$sost_P, type="quant", N=sost_pqtl$sost_N,snp=sost_pqtl$Markername),
        dataset1=list(pvalues=sost_pqtl$pqtl_P, type="quant", N=sost_pqtl$pqtl_N,snp=sost_pqtl$Markername),MAF=sost_pqtl$MAF,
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
    tem_2$trait<-tissue[n]
    tem_2_clean<-tem_2[,c(1,2,18,19)]
    newdata<-rbind(newdata,tem_2_clean)
    }
}
newdata<-na.omit(newdata)
write.table(newdata,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/SOST_eqlt_eBMD_coloc.txt",sep="\t",quote=F,row.names=F)
##########################################################################################################################
rm(list=ls())

sost_gw<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/sost_5e8.txt",sep=""))
sost_gw_NoSV_1<-filter(.data=sost_gw,effectAllele=="A"|effectAllele=="T"|effectAllele=="C"|effectAllele=="G")
sost_gw_NoSV_2<-filter(.data=sost_gw_NoSV_1,effectAllele=="A"|effectAllele=="T"|effectAllele=="C"|effectAllele=="G")
sost_gw_NoSV_2_clean<-sost_gw_NoSV_2[,c(1,2,4,8)]
sost_gw_NoSV_2_lifeover<-sost_gw_NoSV_2[,c(1,2,2)]
write.table(sost_gw_NoSV_2_lifeover,"/storage/zhenghoufengLab/share/software/lifeOver/sost_gw_NoSV.bed",sep="\t",quote=F,row.names=F,col.names=F)
write.table(sost_gw_NoSV_2_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/sost_gw_NoSV_INFO.txt",sep="\t",quote=F,row.names=F)

cd /storage/zhenghoufengLab/share/software/lifeOver
/storage/zhenghoufengLab/share/software/lifeOver/liftOver sost_gw_NoSV.bed hg38ToHg19.over.chain.gz sost_gw_NoSV_hg38Tohg19.bed sost_gw_NoSV_hg38Tohg19Unmap.bed

rm(list=ls())
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/sost_gw_NoSV_INFO.txt")
B<-fread("/storage/zhenghoufengLab/share/software/lifeOver/sost_gw_NoSV_hg38Tohg19.bed")
B<-B[,c(1,2)]
colnames(B)<-c("CHR","Pos_v37")
C<-cbind(A,B)
C$Markername_v37<-paste(C$CHR,C$Pos_v37,sep=":")
C_clean<-C[,c(3,7,4)]

#out<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_UKB_SMR_clean_ccFDR.txt",sep=""))
out_sig<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_UKB_SMR_clean_ccFDR.txt",sep=""))
#out_sig<-filter(.data=out,p<1e-04)
out_sig$chr_new<-paste("chr",out_sig$CHR,sep="")
out_sig$Markername_v37<-paste(out_sig$chr_new,out_sig$POS,sep=":")
out_sig_clean<-out_sig[,c(13,1,4,7)]

#sost_gw_out_sig<-merge(C_clean,out_sig_clean,by="Markername_v37")
sost_gw_out_sig<-merge(C_clean,out_sig_clean,by="Markername_v37",all.x=TRUE)
write.table(sost_gw_out_sig,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S2/sost_eBMD_UKB_whole.txt",sep="\t",quote=F,row.names=F)
#write.table(sost_gw_out_sig,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S2/sost_eBMD_UKB.txt",sep="\t",quote=F,row.names=F)
sost_gw_out_sig_clean<-sost_gw_out_sig[,c(2,3)]
colnames(sost_gw_out_sig_clean)<-c("SNP","P")
write.table(sost_gw_out_sig_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_UKB_clean.txt",sep="\t",quote=F,row.names=F)


module load plink/1.90
plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_UKB_clean.txt \
--clump-kb 500 \
--clump-r2 0.1 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_UKB_clean_ind
#coloc

newdata=matrix(,ncol=3)
colnames(newdata)<-c("SNP","coloc","trait")

summary_1=matrix(,ncol=7)
colnames(summary_1)<-c("SNP","PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf","")

    sost<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/13101_60_SOST_SOST.txt",head=T)
    sost<-sost[,c(4,7,10,8,11,12)]
    colnames(sost)<-c("Markername","sost_beta","sost_se","sost_P","sost_N","MAF")

    pqtl<-read.table(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/eBMD_SMR_clean_ccFDR.txt",sep=""),head=T)
    tem<-read.table(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_UKB_clean_ind.clumped",sep=""),head=T)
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
write.table(newdata,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/SOST_downstreamBiomarker.txt",sep="\t",quote=F,row.names=F)
#################################################################################################################################################################
rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/SOST_downstreamBiomarker.txt")
A<-filter(.data=A,coloc=="Yes")

pos<-fread("/storage/zhenghoufengLab/qianyu/Software/g1000_eur.bim")
pos<-pos[,c(2,1,4)]

A_pos<-merge(A,pos,by.x="SNP",by.y="V2",all.x=TRUE)
write.table(A_pos,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/coloc/SOST_downstreamBiomarker_coloc_Pos.txt",sep="\t",quote=F,row.names=F)
#################################################################################################################################################################
rm(list=ls())
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S3/sost_eBMD_UKB_clean.txt")
A_clean<-A[,c(1)]
out<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/sost/sost_clean_v37_INFO.txt",sep=""))
out_candidate<-merge(A_clean,out,by="SNP")
out_candidate_MR<-filter(.data=out_candidate,CHR==12)
out_candidate_MR_rs<-out_candidate_MR[,c(1,7)]
colnames(out_candidate_MR_rs)<-c("SNP","P")
write.table(out_candidate_MR_rs,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw.txt",sep="\t",quote=F,row.names=F)
out_candidate_MR_INFO<-out_candidate_MR[,c(1,2,3,5,6,7)]
colnames(out_candidate_MR_INFO)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P")
write.table(out_candidate_MR_INFO,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_INFO.txt",sep="\t",quote=F,row.names=F)

module load plink/1.90
plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw.txt \
--clump-kb 500 \
--clump-r2 0.8 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_8

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw.txt \
--clump-kb 500 \
--clump-r2 0.6 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_6

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw.txt \
--clump-kb 500 \
--clump-r2 0.4 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_4

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw.txt \
--clump-kb 500 \
--clump-r2 0.2 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_2

plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw.txt \
--clump-kb 500 \
--clump-r2 0.1 \
--clump-p1 5e-08 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_1

wc -l /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind*.clumped

rm(list=ls())
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_INFO.txt")
out_trait<-c("eBMD","AF","AS","HF","CAD")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 1:5){
    out<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/ccFDR/",out_trait[m],"_SMR_clean_ccFDR.txt",sep=""))
    out<-out[,c(1,2,3,5,6,7)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
    for(n in c(1,2,4,6,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_raw.txt",sep=""),sep="\t",quote=F,row.names=F)
newdata_2<-filter(.data=newdata,Exp_A1==Out_A1|Exp_A1==Out_A2)
newdata_3<-filter(.data=newdata_2,Exp_A2==Out_A1|Exp_A2==Out_A2)

write.table(newdata_3,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_removeDup.txt",sep=""),sep="\t",quote=F,row.names=F)

#################################################################################################################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_removeDup.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw.R')
outcome<-c("eBMD","AF","AS","HF","CAD")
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_result_r2_1.txt",sep="\t",quote=F,row.names = F)
#####################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

ld<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_raw_ind_8_ld_matrix.txt",head=T)
ld$id<-colnames(ld)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_removeDup.txt")
A<-na.omit(A)
A_1<-filter(.data=A,Exp_A1==Out_A1)
A_1$Out_beta_harm<-A_1$Out_beta
A_2<-filter(.data=A,Exp_A1!=Out_A1)
A_2$Out_beta_harm<-A_2$Out_beta*-1
A_final<-rbind(A_1,A_2)
source('/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_ivw_ld.R')
outcome<-c("eBMD","AF","AS","HF","CAD")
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_result_r2_8.txt",sep="\t",quote=F,row.names = F)
#################################################################################################################################################################
rm(list=ls())
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_INFO.txt")
out_trait<-c("HDL","LDL","TC","logTG")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 1:4){
    out<-fread(paste("/storage/zhenghoufengLab/share/database/obesity/lipid/",out_trait[m],"_gwas.txt",sep=""))
    out<-out[,c(1,5,4,7,8,9)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
    for(n in c(1,2,4,6,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_lipid_raw.txt",sep=""),sep="\t",quote=F,row.names=F)
newdata_2<-filter(.data=newdata,Exp_A1==Out_A1|Exp_A1==Out_A2)
newdata_3<-filter(.data=newdata_2,Exp_A2==Out_A1|Exp_A2==Out_A2)

write.table(newdata_3,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_lipid_removeDup.txt",sep=""),sep="\t",quote=F,row.names=F)
#################################################################################################################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_lipid_removeDup.txt")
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_lipid_result_r2_1.txt",sep="\t",quote=F,row.names = F)
#####################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

ld<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_raw_ind_8_ld_matrix.txt",head=T)
ld$id<-colnames(ld)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_lipid_removeDup.txt")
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_lipid_result_r2_8.txt",sep="\t",quote=F,row.names = F)
#################################################################################################################################################################
rm(list=ls())
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_INFO.txt")
out_trait<-c("dbp","sbp")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 1:2){
    out<-fread(paste("/storage/zhenghoufengLab/gujiaxuan/project/antihypertension_drug/snp_data/",out_trait[m],"_gwas.txt",sep=""))
    out<-out[,c(1,4,5,7,8,9)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
    for(n in c(1,2,4,6,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_bp_raw.txt",sep=""),sep="\t",quote=F,row.names=F)
newdata_2<-filter(.data=newdata,Exp_A1==Out_A1|Exp_A1==Out_A2)
newdata_3<-filter(.data=newdata_2,Exp_A2==Out_A1|Exp_A2==Out_A2)

write.table(newdata_3,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_bp_removeDup.txt",sep=""),sep="\t",quote=F,row.names=F)
#################################################################################################################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_bp_removeDup.txt")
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_bp_result_r2_1.txt",sep="\t",quote=F,row.names = F)
#####################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

ld<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_raw_ind_8_ld_matrix.txt",head=T)
ld$id<-colnames(ld)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_bp_removeDup.txt")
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_bp_result_r2_8.txt",sep="\t",quote=F,row.names = F)
#################################################################################################################################################################
rm(list=ls())
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_INFO.txt")
out_trait<-c("HbA1c")

newdata=matrix(,ncol=13)
colnames(newdata)<-c("SNP","Exp_A1","Exp_A2","Exp_beta","Exp_se","Exp_P","Out_A1","Out_A2","Out_beta","Out_se","Out_P","exp","out")

for(m in 1:1){
    out<-fread(paste("/storage/zhenghoufengLab/qianyu/data/Sumstats/T2D/MAGIC1000G_",out_trait[m],"_EUR.tsv",sep=""),fill=TRUE)
    out<-out[,c(1,4,5,7,8,9)]
    colnames(out)<-c("SNP","Out_A1","Out_A2","Out_beta","Out_se","Out_P")
    for(n in c(1,2,4,6,8)){
      ind<-fread(paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_",n,".clumped",sep=""))
      ind<-ind[,c(3)]
      A_ind<-merge(A,ind,by="SNP")
      Exp_out<-merge(A_ind,out,by="SNP",all.x=TRUE)
      Exp_out$exp<-n
      Exp_out$out<-out_trait[m]
      newdata<-rbind(newdata,Exp_out)
      }
}
write.table(newdata,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_HbA1c_raw.txt",sep=""),sep="\t",quote=F,row.names=F)
newdata_2<-filter(.data=newdata,Exp_A1==Out_A1|Exp_A1==Out_A2)
newdata_3<-filter(.data=newdata_2,Exp_A2==Out_A1|Exp_A2==Out_A2)

write.table(newdata_3,paste("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_HbA1c_removeDup.txt",sep=""),sep="\t",quote=F,row.names=F)
#################################################################################################################################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_HbA1c_removeDup.txt")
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_HbA1c_result_r2_1.txt",sep="\t",quote=F,row.names = F)
#####################################################
rm(list=ls())

library(MendelianRandomization)
library(dplyr)

ld<-read.table("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/sost_eBMD_UKB_raw_ind_8_ld_matrix.txt",head=T)
ld$id<-colnames(ld)
A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/MR_sost_eBMD_UKB_coloc_MR_HbA1c_removeDup.txt")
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
write.table(b,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/new_pQTL/MR/MR_HbA1c_result_r2_8.txt",sep="\t",quote=F,row.names = F)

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
--clump-r2 0.1 \
--clump-p1 0.05 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/sbp_gw_ind

rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/sbp_gw_ind.clumped")
B<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_8.clumped")
C<-rbind(A,B)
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

a=mr_mvivw(mr_mvinput(bx = cbind(exp_1_2_out_rs_clean_4_harm_1_com_final$exp_1_beta_harm,exp_1_2_out_rs_clean_4_harm_1_com_final$exp_2_beta_harm), 
bxse = cbind(exp_1_2_out_rs_clean_4_harm_1_com_final$exp_1_se,exp_1_2_out_rs_clean_4_harm_1_com_final$exp_2_se),
by = exp_1_2_out_rs_clean_4_harm_1_com_final$out_beta, byse = exp_1_2_out_rs_clean_4_harm_1_com_final$out_se))

MR_newdata=matrix(nrow=2,ncol=4)
colnames(MR_newdata) = c("Exposure","beta", "se", "P_value")
MR_newdata[,1]<-a$Exposure
MR_newdata[,2]<-a$Estimate
MR_newdata[,3]<-a$StdError
MR_newdata[,4]<-a$Pvalue
write.table(MR_newdata,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/MMR_exp1_sbp_exp2_sost_AF.txt",sep="\t",quote=F,row.names=F)
##############################################################################################################################
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr
rm(list=ls())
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
--clump-r2 0.1 \
--clump-p1 0.05 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/dbp_gw_ind

rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/dbp_gw_ind.clumped")
B<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_8.clumped")
C<-rbind(A,B)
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

MR_newdata=matrix(nrow=2,ncol=4)
colnames(MR_newdata) = c("Exposure","beta", "se", "P_value")
MR_newdata[,1]<-a$Exposure
MR_newdata[,2]<-a$Estimate
MR_newdata[,3]<-a$StdError
MR_newdata[,4]<-a$Pvalue
write.table(MR_newdata,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/MMR_exp1_dbp_exp2_sost_AF.txt",sep="\t",quote=F,row.names=F)
##############################################################################################################################
cd /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr
rm(list=ls())
A<-fread("/storage/zhenghoufengLab/share/database/obesity/lipid/logTG_gwas.txt")
A$p<-as.numeric(A$p)
A_sig<-filter(.data=A,p<5e-08)
A_sig_clean<-A_sig[,c(1,9)]
colnames(A_sig_clean)<-c("SNP","P")
write.table(A_sig_clean,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/logTG_gw_rs.txt",sep="\t",quote=F,row.names = F)

module load plink/1.90
plink \
--bfile /storage/zhenghoufengLab/qianyu/Software/GWAS_LD_all1-22_Moni \
--clump /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/logTG_gw_rs.txt \
--clump-kb 500 \
--clump-r2 0.1 \
--clump-p1 0.05 \
--out /storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/logTG_gw_ind

rm(list=ls())

A<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/logTG_gw_ind.clumped")
B<-fread("/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/Idea1/S4/sost_eBMD_UKB_raw_ind_8.clumped")
C<-rbind(A,B)
C_rs<-C[,3]

exp_1<-fread("/storage/zhenghoufengLab/share/database/obesity/lipid/logTG_gwas.txt")
exp_1<-exp_1[,c(1,5,4,7,8,9)]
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

MR_newdata=matrix(nrow=2,ncol=4)
colnames(MR_newdata) = c("Exposure","beta", "se", "P_value")
MR_newdata[,1]<-a$Exposure
MR_newdata[,2]<-a$Estimate
MR_newdata[,3]<-a$StdError
MR_newdata[,4]<-a$Pvalue
write.table(MR_newdata,"/storage/zhenghoufengLab/qianyu/project/sost_CVD/MR/mmr/MMR_exp1_logTG_exp2_sost_AF.txt",sep="\t",quote=F,row.names=F)
