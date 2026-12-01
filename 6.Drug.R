crtp<-read.table("D:/Protein_MachineL/6.drug/Ctrp.txt",header = T,sep="\t")
crtp<-crtp[abs(crtp$cor)>0.2,]
crtp<-crtp[crtp$fdr<0.05,]
crtp$drug<-toupper(crtp$drug)
gdsc<-read.table("D:/Protein_MachineL/6.drug/Gdsc.txt",header = T,sep="\t")
gdsc<-gdsc[abs(gdsc$cor)>0.2,]
gdsc<-gdsc[gdsc$fdr<0.05,]
gdsc$drug<-toupper(gdsc$drug)
drug1<-intersect(crtp$drug,gdsc$drug)
#PAC-1 https://pubmed.ncbi.nlm.nih.gov/33946730/
#belinostat (PXD-101) https://pubmed.ncbi.nlm.nih.gov/22694911/
#PHA-793887 https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6092490/
#PI-103 https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4220257/
#PIK-93  没有https://www.science.org/doi/10.1126/sciadv.ade9944
#SNX-2112 没有
#TPCA-1 没有
#DOCETAXEL 多西紫杉醇已被用作治疗复发性卵巢癌的单一药物，缓解率在 23% 至 40% 之间 https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2750619/
#Foretinib (GSK1363089) https://pubmed.ncbi.nlm.nih.gov/21551255/
#Masitinib  https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5681654/
#Navitoclax https://pubmed.ncbi.nlm.nih.gov/35123771/
#tubastatin A   https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5780018/
#VORINOSTAT https://pubmed.ncbi.nlm.nih.gov/18295319/
dgidb<-read.table("D:/Protein_MachineL/6.drug/DGIdb.txt",header = T,sep="\t")
dgidb$drug<-toupper(dgidb$drug)
drug2<-intersect(crtp$drug,dgidb$drug)
#CHLORAMBUCIL https://pubmed.ncbi.nlm.nih.gov/36759012/
#DACARBAZINE https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5917018/
drug3<-intersect(gdsc$drug,dgidb$drug)
drug<-drug1
#TEMOZOLOMIDE https://www.gynecologiconcology-online.net/article/S0090-8258(04)00191-X/abstract
#########
crtp<-crtp[crtp$drug %in% drug,]
#drug_crtp<-drug_crtp[drug_crtp$symbol %in% network$gene,]
#crtp[abs(crtp$cor)<0.25,3]<-0
#crtp<-crtp[-which(crtp$cor==0),]
crtp$logfdr<--log10(crtp$fdr)
crtp$type<-"CTRP"
###
gdsc<-gdsc[gdsc$drug %in% drug,]
gdsc$logfdr<--log10(gdsc$fdr)
gdsc$type<-"GDSC"
####
#crtp<-crtp[crtp$drug %in% drug,]
####
#dgidb<-dgidb[dgidb$drug %in% drug,]


drug_rbind<-rbind(gdsc,crtp)
drug_rbind$cor<-round(drug_rbind$cor, 3)
drug_rbind[drug_rbind$logfdr==Inf,6]<-50
###plot
library(ggplot2)
theme_heatmap <- 
  theme_bw(base_size = 7) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.key.size = unit(5, "pt"),
        panel.border = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_blank(),
        text = element_text(face='bold'),
        axis.text.x = element_text(angle=90,vjust=1, hjust=1))

p<-ggplot2::ggplot(drug_rbind,aes(x=drug, y=symbol))+
  geom_point(aes(color =cor, size = logfdr )) +
  geom_text(aes(label = cor), color = 'black', size = 1) +
  scale_size_area(max_size = 5) +
  scale_color_gradient2(low="#4E9C91",high ="#EF9836") +
  theme_heatmap +
  theme(legend.key.size = unit(12, "pt"),
        strip.background = element_rect(fill = '#E6E6E8')) +
  facet_wrap( ~ type,strip.position = 'bottom')
ggsave("D:/Protein_MachineL/6.drug/drug_heatmap.pdf",p,width =8 ,height =4)
crtp<-crtp[crtp$cor<0,]
gdsc<-gdsc[gdsc$cor<0,]
drug_neg<-intersect(crtp$drug,gdsc$drug)
drug_gene<-rbind(crtp[crtp$drug %in% drug_neg,],gdsc[gdsc$drug %in% drug_neg,])
#"DOCETAXEL","TRAMETINIB","TPCA-1",SUNITINIB","VORINOSTAT"
#VORINOSTAT https://pubmed.ncbi.nlm.nih.gov/18295319/
#SUNITINIB https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6235144/
