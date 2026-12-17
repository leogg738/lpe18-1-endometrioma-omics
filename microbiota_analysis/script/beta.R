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

out_dit <- c('microbiota/plot/')
group_col <- c('#6888f5','#d77071')

##########PCA############
pca <- read.csv('microbiota/index_table/beta/PCA.csv')
pca$Group <- recode(pca$Group,"OEM"='OMA')
body_pca<-ggplot(pca, aes(x = PC1, y = PC2,color = Group)) +
  geom_point(size = 2, alpha=0.65) +
  scale_color_manual(values=group_col) +
  theme_cowplot() +
  guides(color=F) +
  labs(x = '', y = '') +
  stat_ellipse(level = 0.9)+
  theme(axis.text.x = element_text(color=NA), 
        axis.text.y =element_text(color=NA))
PC1_box<-ggplot(pca,aes(Group,PC1,fill=Group))+
  geom_boxplot()+
  theme_cowplot()+
  scale_fill_manual(values=group_col)+
  coord_flip()+
  guides(fill=F)+
  labs(x='',y='PC1(14.03%)')+
  stat_compare_means(comparisons = list(c('CON','OMA')))
 
PC2_box<-ggplot(pca,aes(Group,PC2,fill=Group))+
  geom_boxplot()+
  theme_cowplot()+
  scale_fill_manual(values=group_col)+
  #coord_flip()+
  guides(fill=F)+
  labs(x='',y='PC2(14.03%)')+
  theme(axis.text.x = element_text(angle = 90,hjust =1,vjust = 0.5))+
  stat_compare_means(comparisons = list(c('CON','OMA')))
PC2_box

top2 <- plot_grid(PC2_box, body_pca, ncol=2, rel_widths=c(0.3, 1))
bottom2 <- plot_grid(NULL, PC1_box, ncol=2, rel_widths=c(0.3, 1))
together2 <- plot_grid(top2, bottom2, nrow=2, rel_heights=c(1, 0.3))
together2

pdf(file.path(out_dit,'pca.pdf'),width = 5,height = 5)
together2
dev.off()


######PCoA########
pcoa <- read.csv('microbiota/index_table/beta/PCoA_bray_curtis.csv')
pcoa$Group <- c(rep("CON",10),rep("OMA",10))

adnois <- read.csv('microbiota/index_table/beta/adonis/bray_curtis/adonis.csv')
r_sq <- as.numeric(adnois[4,2])
p_val <- as.numeric(adnois[5,2])

body_pcoa <- ggplot(pcoa, aes(x = Axis.1, y = Axis.2 ,color = Group)) +
  geom_point(size = 2, alpha=0.65) +
  scale_color_manual(values=group_col) +
  theme_cowplot() +
  guides(color=F) +
  annotate('text', x = 0.5, y = -0.5, label= paste('P = ', p_val), size=4) +
  annotate('text', x = 0.5, y = -0.6, label= paste('R2 =' , round(r_sq,digits=3)), size=4)+
  labs(x = '', y = '') +
  stat_ellipse(level = 0.9)+
  theme(axis.text.x = element_text(color=NA), 
        axis.text.y =element_text(color=NA))
body_pcoa
PC1_box<-ggplot(pcoa,aes(Group,Axis.1,fill=Group))+
  geom_boxplot()+
  theme_cowplot()+
  scale_fill_manual(values=group_col)+
  coord_flip()+
  guides(fill=F)+
  labs(x='',y='PC1(23.6%)')+
  stat_compare_means(comparisons = list(c('CON','OMA')))
PC1_box

PC2_box<-ggplot(pcoa,aes(Group,Axis.2,fill=Group))+
  geom_boxplot()+
  theme_cowplot()+
  scale_fill_manual(values=group_col)+
  #coord_flip()+
  guides(fill=F)+
  labs(x='',y='PC2(19.3%)')+
  theme(axis.text.x = element_text(angle = 90,hjust =1,vjust = 0.5))+
  stat_compare_means(comparisons = list(c('CON','OMA')))
PC2_box

together2<-plot_grid(PC2_box,body_pcoa,NULL,PC1_box,
                     nrow=2,rel_widths = c(0.4, 1), rel_heights = c(1, 0.3))

pdf(file.path(out_dit,'pcoa_bray_curtis.pdf'),width = 5,height = 5)
together2
dev.off()

##########NMDS#############
nmds <- read.csv('microbiota/index_table/beta/NMDS_bray_curtis.csv')
nmds$Group <- c(rep("CON",10),rep("OMA",10))

body_nmds <- ggplot(nmds, aes(x =x, y = y ,color = Group)) +
  geom_point(size = 2, alpha=0.65) +
  scale_color_manual(values=group_col) +
  theme_cowplot() +
  annotate('text', x = 0.5, y = -0.5, label= paste('P = ', p_val), size=4) +
  annotate('text', x = 0.5, y = -0.6, label= paste('R2 =' , round(r_sq,digits=3)), size=4)+
  labs(x = '', y = '') +
  stat_ellipse(level = 0.9)
body_nmds

pdf(file.path(out_dit,'nmds_bray_curtis.pdf'),width = 5,height = 5)
body_nmds
dev.off()
