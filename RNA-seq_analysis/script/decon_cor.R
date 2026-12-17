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

out_dir <- 'RNA-seq/plot/'

theta <- read.csv('RNA-seq/index_table/OMA_decon_formicro.csv',row.names = 1)
theta$group <- str_split(theta$samples,pattern = '_',simplify = T)[,1]
theta$group <- recode(theta$group,"OEM"="OMA")

group_col <- c('#6888f5','#d77071')

pdf(file.path(out_dir,'decon_fibro.pdf'),width = 9,height = 6)
ggplot(theta%>%filter(Celltype=='Fibroblast'),aes(Subtype,por,fill=group))+geom_boxplot()+
  scale_fill_manual(values = group_col)+
  theme_cowplot(font_size = 18)+
  labs(x='',y='Proportion')+
  ggtitle('Bulk deconvolution (Fibroblast)')+
  theme(plot.title = element_text(hjust = .5),
        axis.text = element_text(size = 13),
        axis.text.x = element_text(angle = 30,hjust = 1,vjust = 1))+
  scale_y_continuous(expand = c(0.05,0.05))+
  stat_compare_means(aes(group=group),label = "p.signif")
dev.off()

pdf(file.path(out_dir,'decon_myeloid.pdf'),width = 9,height = 6)
ggplot(theta%>%filter(Celltype=='Myeloid'),aes(Subtype,por,fill=group))+geom_boxplot()+
  scale_fill_manual(values = group_col)+
  theme_cowplot(font_size = 18)+
  labs(x='',y='Proportion')+
  ggtitle('Bulk deconvolution (Myeloid)')+
  theme(plot.title = element_text(hjust = .5),
        axis.text = element_text(size = 13),
        axis.text.x = element_text(angle = 30,hjust = 1,vjust = 1))+
  scale_y_continuous(expand = c(0.05,0.05))+
  stat_compare_means(aes(group=group),label = "p.signif")
dev.off()

pdf(file.path(out_dir,'decon_nkt.pdf'),width = 9,height = 6)
ggplot(theta%>%filter(Celltype=='T/NK'),aes(Subtype,por,fill=group))+geom_boxplot()+
  scale_fill_manual(values = group_col)+
  theme_cowplot(font_size = 18)+
  labs(x='',y='Proportion')+
  ggtitle('Bulk deconvolution (T/NK)')+
  theme(plot.title = element_text(hjust = .5),
        axis.text = element_text(size = 13),
        axis.text.x = element_text(angle = 30,hjust = 1,vjust = 1))+
  #scale_y_continuous(expand = c(0.05,0.05))+
  stat_compare_means(aes(group=group),label = "p.signif")
dev.off()

theta_linage <- theta%>%group_by(Celltype,samples)%>%
  summarise(percent=sum(por))

theta_linage$group <- str_split(theta_linage$samples,pattern = '_',simplify = T)[,1]
theta_linage$group <- recode(theta_linage$group,"OEM"="OMA")

pdf(file.path(out_dir,'decon_celltype.pdf'),width = 9,height = 6)
ggplot(theta_linage,aes(Celltype,percent,fill=group))+geom_boxplot()+
  scale_fill_manual(values = group_col)+
  theme_cowplot(font_size = 18)+
  labs(x='',y='Proportion')+
  ggtitle('Bulk deconvolution')+
  theme(plot.title = element_text(hjust = .5),
        axis.text.x = element_text(angle = 30,hjust = 1,vjust = 1),
        axis.text = element_text(size = 13))+
  scale_y_continuous(expand = c(0.05,0.05))+
  stat_compare_means(aes(group=group),label = "p.signif")
dev.off()
###################decon_abundance###################

###
theta_linage_OMA <- theta_linage%>%filter(group=="OMA")%>%select(-group)
theta_linage_OMA <- pivot_wider(theta_linage_OMA,values_from = 'percent',names_from = 'Celltype')

phy <- read.csv('microbiota/index_table/abundance/C126209/Phylum.csv')
phy <- column_to_rownames(phy,'Taxonomy')
phy_OMA <- as.data.frame(t(phy[,11:19])) 

merged_data <- cbind(theta_linage_OMA, phy_OMA)

calculate_cor <- function(col1, col2, data) {
  cor_test <- cor.test(data[[col1]], data[[col2]], method = "spearman")
  return(data.frame(
    CellType = col1,
    Genus = col2,
    Correlation = cor_test$estimate,
    PValue = cor_test$p.value
  ))
}


cell_types <- names(theta_linage_OMA)[-1]
genera <- names(phy_OMA)

# 遍历所有组合并计算相关性
results <- purrr::map_df(cell_types, function(ct) {
  purrr::map_df(genera, ~ calculate_cor(ct, .x, merged_data))
})
#results$AdjustedPValue <- p.adjust(results$PValue, method = "fdr")
results_sig <- results%>%filter(PValue<0.05)

#####
theta_OMA <- theta%>%filter(group=="OMA")%>%filter(Celltype%in%c('Fibroblast','T/NK','Myeloid'))%>%
  select(-group)%>%select(-Celltype)
theta_OMA <- pivot_wider(theta_OMA,values_from = 'por',names_from = 'Subtype')
theta_OMA <- theta_OMA%>%arrange(samples)


merged_data <- cbind(theta_OMA, phy_OMA)

cell_types <- names(theta_OMA)[-1]
genera <- names(phy_OMA)

# 遍历所有组合并计算相关性
results <- purrr::map_df(cell_types, function(ct) {
  purrr::map_df(genera, ~ calculate_cor(ct, .x, merged_data))
})
#results$AdjustedPValue <- p.adjust(results$PValue, method = "fdr")
results_sig <- results%>%filter(PValue<0.05)
colnames(results_sig)[2]<-'Phylum'

pdf(file.path(out_dir,'cell_phy_cor.pdf'),width = 8,height = 5)
ggplot(results_sig,aes(CellType,Phylum))+
  geom_point(aes(color=Correlation,size=abs(Correlation)))+
  theme_bw()+
  scale_color_gsea()+
  labs(size='|Correlation|')+
  theme(
    text = element_text(size = 18),
    axis.text.x = element_text(color = 'black',angle = 30,hjust = 1,vjust = 1,size = 13),
    axis.text.y = element_text(color = 'black',size = 13))
dev.off()

pdf(file.path(out_dir,'cell_phy.pdf'),width = 5,height = 4)
ggplot(merged_data, aes_string(y = "Fusobacteriota", x = "`Fib9_HOPX+`")) +
  geom_smooth(method = 'lm',se = T,color = "#756bb1", fill = "#cbc9e2")+
  geom_point(size=3)+
  theme_cowplot(font_size = 18)+
  theme(axis.text = element_text(size = 13))+
  stat_cor(method = 'spearman',size=5)

ggplot(merged_data, aes_string(y = "Pseudomonadota", x = "`Fib9_HOPX+`")) +
  geom_smooth(method = 'lm',se = T,color = "#756bb1", fill = "#cbc9e2")+
  geom_point(size=3)+
  theme_cowplot(font_size = 18)+
  theme(axis.text = element_text(size = 13))+
  stat_cor(method = 'spearman',size=5)

ggplot(merged_data, aes_string(y = "Pseudomonadota", x = "`NK-CCL5+`")) +
  geom_smooth(method = 'lm',se = T,color = "#756bb1", fill = "#cbc9e2")+
  geom_point(size=3)+
  theme_cowplot(font_size = 18)+
  theme(axis.text = element_text(size = 13))+
  stat_cor(method = 'spearman',size=5)

ggplot(merged_data, aes_string(y = "Fusobacteriota", x = "`NK-CCL5+`")) +
  geom_smooth(method = 'lm',se = T,color = "#756bb1", fill = "#cbc9e2")+
  geom_point(size=3)+
  theme_cowplot(font_size = 18)+
  theme(axis.text = element_text(size = 13))+
  stat_cor(method = 'spearman',size=5)
dev.off()

species <- read.csv('microbiota/index_table/abundance/C126209/Species_lineage.csv')
tax_split <- as.data.frame(str_split(species$Taxonomy,pattern = ';',simplify = T))

tax_split <- tax_split%>%
  mutate_all(~ str_replace(., "^[^_]*_", ""))
tax_split <- tax_split%>%
  mutate_all(~ str_replace(., "^[^_]*_", ""))
tax_target <- tax_split[tax_split$V2%in%c('Pseudomonadota','Fusobacteriota'),]

species$Taxonomy <- tax_split$V7
species <- species[species$Taxonomy%in%tax_target$V7,]
rownames(species) <- NULL
species <- column_to_rownames(species,'Taxonomy')
species_OMA <- as.data.frame(t(species[,11:19]))

merged_data <- cbind(theta_OMA, species_OMA)

cell_types <- names(theta_OMA)[-1]
genera <- names(species_OMA)

# 遍历所有组合并计算相关性
results <- purrr::map_df(cell_types, function(ct) {
  purrr::map_df(genera, ~ calculate_cor(ct, .x, merged_data))
})
#results$AdjustedPValue <- p.adjust(results$PValue, method = "fdr")
results_sig <- results%>%filter(PValue<0.05)
colnames(results_sig)[2]<-'Species'

pdf(file.path(out_dir,'cell_spec_cor.pdf'),width = 8,height = 10)
ggplot(results_sig,aes(y=CellType,x=Species))+
  geom_point(aes(color=Correlation,size=abs(Correlation)))+
  theme_bw()+
  scale_color_gsea()+
  labs(size='|Correlation|')+
  theme(
    text = element_text(size = 18),
    axis.text.x = element_text(color = 'black',angle = 30,hjust = 1,vjust = 1,size = 13),
    axis.text.y = element_text(color = 'black',size = 13))
dev.off()

pdf(file.path(out_dir,'cell_spec.pdf'),width = 5,height = 4)
ggplot(merged_data, aes_string(y = "Leptotrichia_wadei_A", x = "`Fib9_HOPX+`")) +
  geom_smooth(method = 'lm',se = T,color = "#756bb1", fill = "#cbc9e2")+
  geom_point(size=3)+
  theme_cowplot()+
  stat_cor(method = 'spearman')
dev.off()

ggplot(merged_data, aes_string(x = "Leptotrichia_wadei_A", y = "`NK-CCL5+`")) +
  geom_smooth(method = 'lm',se = T,color = "#756bb1", fill = "#cbc9e2")+
  geom_point(size=3)+
  theme_cowplot()+
  stat_cor(method = 'spearman')

####
#
KO_level3 <- read.csv("microbiota/index_table/KO_predict/C126209/KEGG_L3.csv")
KO_level3 <- column_to_rownames(KO_level3,"Level3")
KO_level3_OMA <- KO_level3[,11:19]
head(KO_level3_OMA)
KO_level3_OMA <- prop.table(as.matrix(KO_level3_OMA), margin = 2)

KO_level3_OMA <- as.data.frame(t(KO_level3_OMA))
#
species <- read.csv('microbiota/index_table/abundance/C126209/Species_lineage.csv')
tax_split <- as.data.frame(str_split(species$Taxonomy,pattern = ';',simplify = T))

tax_split <- tax_split%>%
  mutate_all(~ str_replace(., "^[^_]*_", ""))
tax_split <- tax_split%>%
  mutate_all(~ str_replace(., "^[^_]*_", ""))
tax_target <- tax_split[tax_split$V2%in%c('Pseudomonadota','Fusobacteriota'),]

species$Taxonomy <- tax_split$V7
species <- species[species$Taxonomy%in%tax_target$V7,]
rownames(species) <- NULL
species <- column_to_rownames(species,'Taxonomy')
species_OMA <- as.data.frame(t(species[,11:19]))

merged_data <- cbind(KO_level3_OMA, species_OMA)

KO_types <- names(KO_level3_OMA)
genera <- names(species_OMA)

# 遍历所有组合并计算相关性
results <- purrr::map_df(KO_types, function(ct) {
  purrr::map_df(genera, ~ calculate_cor(ct, .x, merged_data))
})
results$AdjustedPValue <- p.adjust(results$PValue, method = "fdr")
results_sig <- results%>%filter(PValue<0.05)
colnames(results_sig)[1:2]<-c("KO",'Species')

results_sig <- results_sig[results_sig$Species=='Leptotrichia_wadei_A',]
#results_sig$logp <- -log10(results_sig$PValue)


library(ggplot2)
library(cowplot)
library(patchwork)

# 定义绘图函数
plot_correlation <- function(x, y) {
  ggplot(merged_data, aes_string(x = x, y = y)) +
    geom_smooth(method = 'lm',se = T,color = "#756bb1", fill = "#cbc9e2")+
    geom_point(size=3)+
    theme_cowplot(font_size = 18)+
    theme(axis.text = element_text(size = 13))+
    stat_cor(method = 'spearman',size=5)
}

# 定义需要绘制的变量对
variables <- list(
  c("Leptotrichia_wadei_A", "`IL-17 signaling pathway`"),
  c("Leptotrichia_wadei_A", "`Progesterone-mediated oocyte maturation`"),
  c("Leptotrichia_wadei_A", "`Secondary bile acid biosynthesis`"),
  c("Leptotrichia_wadei_A", "`NOD-like receptor signaling pathway`")
)

# 生成图形列表
plot_list <- lapply(variables, function(vars) {
  plot_correlation(vars[1], vars[2])
})

# 使用 patchwork 组合图形
combined_plot <- wrap_plots(plot_list, nrow = 1, ncol = 4)

# 显示图形
pdf(file.path(out_dir,'KO_L_cor.pdf'),width = 18,height = 4)
print(combined_plot)
dev.off()
