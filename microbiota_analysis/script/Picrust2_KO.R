library(ggplot2)
library(ggpubr)
library(cowplot)
library(tidyr)
library(stringr)
library(dplyr)
library(RColorBrewer)
library(sciRcolor)
library(ggsci)
library(tidyverse)
library(ComplexHeatmap)

out_dir <- c('microbiota/plot/')
group_col <- c('#6888f5','#d77071')
###KEGG Level2####
KOLe2 <- read.csv('microbiota/index_table/KO_predict/C126209/KEGG_L2.csv')
KOLe2 <- KOLe2%>%
  pivot_longer(cols = -Level2,names_to = 'Sample',values_to = "Abundance")
KOLe2$group <- str_split(KOLe2$Sample,pattern = '_',simplify = T)[,1]
KOLe2$group <- recode(KOLe2$group,'OEM'="OMA")

KOLe2_per <- list()
for(KO in unique(KOLe2$Level2)){
  sub_class <- KOLe2%>%filter(Level2==KO)
  plotx<-ggplot(sub_class,aes(group,Abundance,fill=group))+
    geom_boxplot(width=0.5)+
    scale_fill_manual(values = group_col)+
    theme_cowplot()+
    labs(x='')+
    ggtitle(KO)+
    theme(legend.position = 'none',
          plot.title = element_text(hjust = .5))+
    scale_y_continuous(expand = c(0.1,0.1))+
    stat_compare_means(comparisons = list(c('CON',"OMA")))
  KOLe2_per[[length(KOLe2_per) + 1]] = plotx
}
do.call(ggarrange,c(KOLe2_per,ncol = 1,nrow = 1)) -> combined.gp
pdf(file.path(out_dir,'kegg_level2.pdf'),width = 3,height = 3)
print(combined.gp)
dev.off()

KOLe2 <- read.csv('microbiota/index_table/KO_predict/C126209/KEGG_L2.csv')
head(KOLe2)

con_cols <- grep("CON", colnames(KOLe2), value = TRUE)
oem_cols <- grep("OEM", colnames(KOLe2), value = TRUE)

# 对每行进行 Wilcoxon 检验
KOLe2_pvalue <- vector()
for(KO in KOLe2$Level2){
  KOLe2_pvalue[length(KOLe2_pvalue) + 1] = wilcox.test(unlist(KOLe2[KOLe2$Level2==KO,con_cols]),
                                                       unlist(KOLe2[KOLe2$Level2==KO,oem_cols]),paired = FALSE)$p.value
}

# 将结果添加到数据框中
KOLe2$wilcox_p_value <- KOLe2_pvalue

KOLe2_sig <- KOLe2[KOLe2$wilcox_p_value<0.05,c("Level2",con_cols,oem_cols)]
rownames(KOLe2_sig)<-NULL
KOLe2_sig <- column_to_rownames(KOLe2_sig,'Level2')
KOLe2_sig <-scale(t(KOLe2_sig))
KOLe2_sig <- t(KOLe2_sig)

annotation_col <- data.frame(
  row.names = colnames(KOLe2_sig),
  Group=c(rep("CON",10),rep("OMA",10)))
ann_color <- list(Group=c(CON='#6888f5',OMA='#d77071'))

p<-pheatmap(KOLe2_sig,cluster_cols = F,name = 'Z-score',
            annotation_col = annotation_col,
            annotation_colors = ann_color,
            gaps_col = 10,
            border_color = 'white',
            cellwidth = 20,cellheight = 20,
            fontsize = 12
            #color = colorRampPalette(colors = c("blue","white","red"))(100)
)
p
pdf(file.path(out_dir,'kolevel2_heat.pdf'),height = 4,width = 10)
p
dev.off()

###KEGG Level3####
KOLe3 <- read.csv('microbiota/index_table/KO_predict/C126209/KEGG_L3.csv')
KOLe3 <- KOLe3%>%
  pivot_longer(cols = -Level3,names_to = 'Sample',values_to = "Abundance")
KOLe3$group <- str_split(KOLe3$Sample,pattern = '_',simplify = T)[,1]
KOLe3$group <- recode(KOLe3$group,'OEM'="OMA")

KOLe3_per <- list()
for(KO in unique(KOLe3$Level3)){
  sub_class <- KOLe3%>%filter(Level3==KO)
  plotx<-ggplot(sub_class,aes(group,Abundance,fill=group))+
    geom_boxplot(width=0.5)+
    scale_fill_manual(values = group_col)+
    theme_cowplot()+
    labs(x='')+
    ggtitle(KO)+
    theme(legend.position = 'none',
          plot.title = element_text(hjust = .5))+
    scale_y_continuous(expand = c(0.1,0.1))+
    stat_compare_means(comparisons = list(c('CON',"OMA")))
  KOLe3_per[[length(KOLe3_per) + 1]] = plotx
}
do.call(ggarrange,c(KOLe3_per,ncol = 1,nrow = 1)) -> combined.gp
pdf(file.path(out_dir,'kegg_level3.pdf'),width = 3,height = 3)
print(combined.gp)
dev.off()

KOLe3 <- read.csv('microbiota/index_table/KO_predict/C126209/KEGG_L3.csv')
head(KOLe3)

con_cols <- grep("CON", colnames(KOLe3), value = TRUE)
oem_cols <- grep("OEM", colnames(KOLe3), value = TRUE)

# 对每行进行 Wilcoxon 检验
KOLe3_pvalue <- vector()
for(KO in KOLe3$Level3){
  KOLe3_pvalue[length(KOLe3_pvalue) + 1] = wilcox.test(unlist(KOLe3[KOLe3$Level3==KO,con_cols]),
                                                       unlist(KOLe3[KOLe3$Level3==KO,oem_cols]),paired = FALSE)$p.value
}

# 将结果添加到数据框中
KOLe3$wilcox_p_value <- KOLe3_pvalue

KOLe3_sig <- KOLe3[KOLe3$wilcox_p_value<0.05,c("Level3",con_cols,oem_cols)]
rownames(KOLe3_sig)<-NULL
KOLe3_sig <- column_to_rownames(KOLe3_sig,'Level3')
KOLe3_sig <-scale(t(KOLe3_sig))
KOLe3_sig <- t(KOLe3_sig)

annotation_col <- data.frame(
  row.names = colnames(KOLe3_sig),
  Group=c(rep("CON",10),rep("OMA",10)))
ann_color <- list(Group=c(CON='#6888f5',OMA='#d77071'))

p<-pheatmap(KOLe3_sig,cluster_cols = F,name = 'Z-score',
            annotation_col = annotation_col,
            annotation_colors = ann_color,
            gaps_col = 10,
            border_color = 'white',
            cellwidth = 20,cellheight = 20,
            fontsize = 12
            #color = colorRampPalette(colors = c("blue","white","red"))(100)
)
p
pdf(file.path(out_dir,'kolevel3_heat.pdf'),height = 15,width = 10)
p
dev.off()

