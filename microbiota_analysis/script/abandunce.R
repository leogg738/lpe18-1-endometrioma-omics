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
#######class########
class <- read.csv('microbiota/index_table/abundance/C126209/Class.csv')
class <- class %>%
  pivot_longer(
    cols = -Taxonomy,
    names_to = "Condition",
    values_to = "Abundance"
  )
class$group <- str_split(class$Condition,pattern = '_',simplify = T)[,1]
class$group <- recode(class$group,'OEM'="OMA")
#
Gammm_abund <- class%>%
  filter(Taxonomy=='Gammaproteobacteria')%>%
  arrange(desc(Abundance))
  
class$Condition <- factor(class$Condition, 
                          levels = Gammm_abund$Condition)
#
all_abund <- class%>%
  group_by(Taxonomy)%>%
  summarise(Abund_sum =sum(Abundance))%>%
  arrange(Abund_sum)
class$Taxonomy <- factor(class$Taxonomy,levels = all_abund$Taxonomy)


#
pdf(file.path(out_dit,'class_indivi.pdf'),width = 8,height = 4)
ggplot(class,aes(Condition,Abundance,fill=Taxonomy))+
  geom_bar(,stat = 'identity',position = 'stack')+
  facet_grid(~group, scales = "free_x")+
  theme_bw()+
  scale_y_continuous(expand = c(0.01,0.01))+
  scale_fill_npg()+
  theme(
    panel.grid.major = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = 'black',size = 12)
    )
dev.off()
#
class_sum <- class%>%
  group_by(group,Taxonomy)%>%
  summarise(Abundance_mean = mean(Abundance))

pdf(file.path(out_dit,'class_total.pdf'),width = 5,height = 4)
ggplot(class_sum,aes(group,Abundance_mean,fill=Taxonomy))+
  geom_bar(,stat = 'identity',position = 'stack')+
  theme_bw()+
  scale_fill_npg()+
  scale_y_continuous(expand = c(0.01,0.01))+
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = 'black',size = 12)
  )
dev.off()
#
class_per <- list()
for(Tax in unique(class$Taxonomy)){
  sub_class <- class%>%filter(Taxonomy==Tax)
  plotx<-ggplot(sub_class,aes(group,Abundance,fill=group))+
    geom_boxplot(width=0.5)+
    scale_fill_manual(values = group_col)+
    theme_cowplot()+
    labs(x='')+
    ggtitle(Tax)+
    theme(legend.position = 'none',
          plot.title = element_text(hjust = .5))+
    scale_y_continuous(expand = c(0.1,0.1))+
    stat_compare_means(comparisons = list(c('CON',"OMA")))
  class_per[[length(class_per) + 1]] = plotx
}
do.call(ggarrange,c(class_per,ncol = 1,nrow = 1)) -> combined.gp
pdf(file.path(out_dit,'class_per.pdf'),width = 3,3)
print(combined.gp)
dev.off()


#heatmap
class_heatmap <- read.csv('microbiota/index_table/abundance/C126209/Class.csv')
class_heatmap <- column_to_rownames(class_heatmap,'Taxonomy')
class_heatmap <-scale(t(class_heatmap))
class_heatmap <- t(class_heatmap)

annotation_col <- data.frame(
  row.names = colnames(class_heatmap),
  Group=c(rep("CON",10),rep("OMA",10)))
ann_color <- list(Group=c(CON='#6888f5',OMA='#d77071'))

p<-pheatmap(class_heatmap,cluster_cols = F,name = 'Z-score',
         annotation_col = annotation_col,
         annotation_colors = ann_color,
         gaps_col = 10,
         border_color = 'white',
         cellwidth = 20,cellheight = 20,
         fontsize = 12
         #color = colorRampPalette(colors = c("blue","white","red"))(100)
         )
pdf(file.path(out_dit,'class_heat.pdf'),height = 4,width = 10)
p
dev.off()


###########family############
family <- read.csv('microbiota/index_table/abundance/C126209/Family.csv')
family <- family %>%
  pivot_longer(
    cols = -Taxonomy,
    names_to = "Condition",
    values_to = "Abundance"
  )
family$group <- str_split(family$Condition,pattern = '_',simplify = T)[,1]
family$group <- recode(family$group,'OEM'="OMA")

#
all_abund <- family%>%
  group_by(Taxonomy)%>%
  summarise(Abund_sum =sum(Abundance))%>%
  arrange(Abund_sum)
family$Taxonomy <- factor(family$Taxonomy,levels = all_abund$Taxonomy)

#
top_abund <- family%>%
  filter(Taxonomy=='Enterobacteriaceae')%>%
  arrange(desc(Abundance))

family$Condition <- factor(family$Condition, 
                          levels = Gammm_abund$Condition)


#
pdf(file.path(out_dit,'family_indivi.pdf'),width = 10,height = 4)
ggplot(family,aes(Condition,Abundance,fill=Taxonomy))+
  geom_bar(,stat = 'identity',position = 'stack')+
  facet_grid(~group, scales = "free_x")+
  theme_bw()+
  scale_y_continuous(expand = c(0.01,0.01))+
  scale_fill_manual(values = c(brewer.pal(12,'Paired'),brewer.pal(12,'Set3'),brewer.pal(9,'Set1'),brewer.pal(3,'Dark2')))+
  theme(
    panel.grid.major = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = 'black',size = 12)
  )
dev.off()
#
family_sum <- family%>%
  group_by(group,Taxonomy)%>%
  summarise(Abundance_mean = mean(Abundance))

pdf(file.path(out_dit,'family_total.pdf'),width = 7,height = 4)
ggplot(family_sum,aes(group,Abundance_mean,fill=Taxonomy))+
  geom_bar(,stat = 'identity',position = 'stack')+
  theme_bw()+
  scale_fill_manual(values = c(brewer.pal(12,'Paired'),brewer.pal(12,'Set3'),brewer.pal(9,'Set1'),brewer.pal(3,'Dark2')))+
  scale_y_continuous(expand = c(0.01,0.01))+
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = 'black',size = 12)
  )
dev.off()
#
family_per <- list()
for(Tax in unique(family$Taxonomy)){
  sub_family <- family%>%filter(Taxonomy==Tax)
  plotx<-ggplot(sub_family,aes(group,Abundance,fill=group))+
    geom_boxplot(width=0.5)+
    scale_fill_manual(values = group_col)+
    theme_cowplot()+
    labs(x='')+
    ggtitle(Tax)+
    theme(legend.position = 'none',
          plot.title = element_text(hjust = .5))+
    scale_y_continuous(expand = c(0.1,0.1))+
    stat_compare_means(comparisons = list(c('CON',"OMA")))
  family_per[[length(family_per) + 1]] = plotx
}
do.call(ggarrange,c(family_per,ncol = 1,nrow = 1)) -> combined.gp
pdf(file.path(out_dit,'family_per.pdf'),width = 3,3)
print(combined.gp)
dev.off()

#heatmap
family_heatmap <- read.csv('microbiota/index_table/abundance/C126209/Family.csv')
family_heatmap <- column_to_rownames(family_heatmap,'Taxonomy')
family_heatmap <-scale(t(family_heatmap))
family_heatmap <- t(family_heatmap)

annotation_col <- data.frame(
  row.names = colnames(family_heatmap),
  Group=c(rep("CON",10),rep("OMA",10)))
ann_color <- list(Group=c(CON='#6888f5',OMA='#d77071'))

p<-pheatmap(family_heatmap,cluster_cols = F,name = 'Z-score',
            annotation_col = annotation_col,
            annotation_colors = ann_color,
            gaps_col = 10,
            border_color = 'white',
            cellwidth = 20,cellheight = 20,
            fontsize = 12
            #color = colorRampPalette(colors = c("blue","white","red"))(100)
)
pdf(file.path(out_dit,'family_heat.pdf'),height = 15,width = 10)
p
dev.off()


########phylum###########
phylum <- read.csv('microbiota/index_table/abundance/C126209/Phylum.csv')
phylum <- phylum %>%
  pivot_longer(
    cols = -Taxonomy,
    names_to = "Condition",
    values_to = "Abundance"
  )
phylum$group <- str_split(phylum$Condition,pattern = '_',simplify = T)[,1]
phylum$group <- recode(phylum$group,'OEM'="OMA")

#
all_abund <- phylum%>%
  group_by(Taxonomy)%>%
  summarise(Abund_sum =sum(Abundance))%>%
  arrange(Abund_sum)
phylum$Taxonomy <- factor(phylum$Taxonomy,levels = all_abund$Taxonomy)

#
top_abund <- phylum%>%
  filter(Taxonomy=='Pseudomonadota')%>%
  arrange(desc(Abundance))

phylum$Condition <- factor(phylum$Condition, 
                           levels = top_abund$Condition)


#
pdf(file.path(out_dit,'phylum_indivi.pdf'),width = 8,height = 4)
ggplot(phylum,aes(Condition,Abundance,fill=Taxonomy))+
  geom_bar(,stat = 'identity',position = 'stack')+
  facet_grid(~group, scales = "free_x")+
  theme_bw()+
  scale_y_continuous(expand = c(0.01,0.01))+
  scale_fill_manual(values = c(brewer.pal(12,'Paired'),brewer.pal(12,'Set3'),brewer.pal(9,'Set1'),brewer.pal(3,'Dark2')))+
  theme(
    panel.grid.major = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = 'black',size = 12)
  )
dev.off()
#
phylum_sum <- phylum%>%
  group_by(group,Taxonomy)%>%
  summarise(Abundance_mean = mean(Abundance))

pdf(file.path(out_dit,'phylum_total.pdf'),width = 5,height = 4)
ggplot(phylum_sum,aes(group,Abundance_mean,fill=Taxonomy))+
  geom_bar(,stat = 'identity',position = 'stack')+
  theme_bw()+
  scale_fill_manual(values = c(brewer.pal(12,'Paired'),brewer.pal(12,'Set3'),brewer.pal(9,'Set1'),brewer.pal(3,'Dark2')))+
  scale_y_continuous(expand = c(0.01,0.01))+
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = 'black',size = 12)
  )
dev.off()
#
phylum_per <- list()
for(Tax in unique(phylum$Taxonomy)){
  sub_phylum <- phylum%>%filter(Taxonomy==Tax)
  plotx<-ggplot(sub_phylum,aes(group,Abundance,fill=group))+
    geom_boxplot(width=0.5)+
    scale_fill_manual(values = group_col)+
    theme_cowplot()+
    labs(x='')+
    ggtitle(Tax)+
    theme(legend.position = 'none',
          plot.title = element_text(hjust = .5))+
    scale_y_continuous(expand = c(0.1,0.1))+
    stat_compare_means(comparisons = list(c('CON',"OMA")))
  phylum_per[[length(phylum_per) + 1]] = plotx
}
do.call(ggarrange,c(phylum_per,ncol = 1,nrow = 1)) -> combined.gp
pdf(file.path(out_dit,'phylum_per.pdf'),width = 3,height = 3)
print(combined.gp)
dev.off()

#heatmap
phylum_heatmap <- read.csv('microbiota/index_table/abundance/C126209/Phylum.csv')
phylum_heatmap <- column_to_rownames(phylum_heatmap,'Taxonomy')
phylum_heatmap <-scale(t(phylum_heatmap))
phylum_heatmap <- t(phylum_heatmap)

annotation_col <- data.frame(
  row.names = colnames(phylum_heatmap),
  Group=c(rep("CON",10),rep("OMA",10)))
ann_color <- list(Group=c(CON='#6888f5',OMA='#d77071'))

p<-pheatmap(phylum_heatmap,cluster_cols = F,name = 'Z-score',
            annotation_col = annotation_col,
            annotation_colors = ann_color,
            gaps_col = 10,
            border_color = 'white',
            cellwidth = 20,cellheight = 20,
            fontsize = 12
            #color = colorRampPalette(colors = c("blue","white","red"))(100)
)
p
pdf(file.path(out_dit,'phylum_heat.pdf'),height = 5,width = 10)
p
dev.off()

########species###########
species <- read.csv('microbiota/index_table/abundance/C126209/Species.csv')
species <- species %>%
  pivot_longer(
    cols = -Taxonomy,
    names_to = "Condition",
    values_to = "Abundance"
  )
species$group <- str_split(species$Condition,pattern = '_',simplify = T)[,1]
species$group <- recode(species$group,'OEM'="OMA")

#
all_abund <- species%>%
  group_by(Taxonomy)%>%
  summarise(Abund_sum =sum(Abundance))%>%
  arrange(Abund_sum)
species$Taxonomy <- factor(species$Taxonomy,levels = all_abund$Taxonomy)

#
top_abund <- species%>%
  filter(Taxonomy=='Pseudomonadota')%>%
  arrange(desc(Abundance))

species$Condition <- factor(species$Condition, 
                           levels = top_abund$Condition)


#
pdf(file.path(out_dit,'species_indivi.pdf'),width =14,height = 4)
ggplot(species,aes(Condition,Abundance,fill=Taxonomy))+
  geom_bar(,stat = 'identity',position = 'stack')+
  facet_grid(~group, scales = "free_x")+
  theme_bw()+
  scale_y_continuous(expand = c(0.01,0.01))+
  #scale_fill_manual(values = c(brewer.pal(12,'Paired'),brewer.pal(12,'Set3'),brewer.pal(9,'Set1'),brewer.pal(3,'Dark2')))+
  theme(
    panel.grid.major = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = 'black',size = 12)
  )
dev.off()
#
species_sum <- species%>%
  group_by(group,Taxonomy)%>%
  summarise(Abundance_mean = mean(Abundance))

pdf(file.path(out_dit,'species_total.pdf'),width = 2.5,height = 4)
ggplot(species_sum,aes(group,Abundance_mean,fill=Taxonomy))+
  geom_bar(,stat = 'identity',position = 'stack')+
  theme_bw()+
  #scale_fill_manual(values = c(brewer.pal(12,'Paired'),brewer.pal(12,'Set3'),brewer.pal(9,'Set1'),brewer.pal(3,'Dark2')))+
  scale_y_continuous(expand = c(0.01,0.01))+
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = 'black',size = 12),
    legend.position = 'none'
  )
dev.off()
#
species_per <- list()
for(Tax in unique(species$Taxonomy)){
  sub_species <- species%>%filter(Taxonomy==Tax)
  plotx<-ggplot(sub_species,aes(group,Abundance,fill=group))+
    geom_boxplot(width=0.5)+
    scale_fill_manual(values = group_col)+
    theme_cowplot()+
    labs(x='')+
    ggtitle(Tax)+
    theme(legend.position = 'none',
          plot.title = element_text(hjust = .5))+
    scale_y_continuous(expand = c(0.01,0.01))+
    stat_compare_means(comparisons = list(c('CON',"OMA")))
  species_per[[length(species_per) + 1]] = plotx
}
do.call(ggarrange,c(species_per,ncol = 1,nrow = 1)) -> combined.gp
pdf(file.path(out_dit,'species_per.pdf'),width = 3,height = 3)
print(combined.gp)
dev.off()

#heatmap
species_heatmap <- read.csv('microbiota/index_table/abundance/C126209/Species.csv')
species_heatmap <- column_to_rownames(species_heatmap,'Taxonomy')
species_heatmap <-scale(t(species_heatmap))
species_heatmap <- t(species_heatmap)

annotation_col <- data.frame(
  row.names = colnames(species_heatmap),
  Group=c(rep("CON",10),rep("OMA",10)))
ann_color <- list(Group=c(CON='#6888f5',OMA='#d77071'))

p<-pheatmap(species_heatmap,cluster_cols = F,name = 'Z-score',
            annotation_col = annotation_col,
            annotation_colors = ann_color,
            gaps_col = 10,
            border_color = 'white',
            cellwidth = 20,cellheight = 20,
            fontsize = 12
            #color = colorRampPalette(colors = c("blue","white","red"))(100)
)
p
pdf(file.path(out_dit,'species_heat.pdf'),height = 30,width = 10)
p
dev.off()

########Genus###########
Genus <- read.csv('microbiota/index_table/abundance/C126209/Genus.csv')
Genus <- Genus %>%
  pivot_longer(
    cols = -Taxonomy,
    names_to = "Condition",
    values_to = "Abundance"
  )
Genus$group <- str_split(Genus$Condition,pattern = '_',simplify = T)[,1]
Genus$group <- recode(Genus$group,'OEM'="OMA")

#
all_abund <- Genus%>%
  group_by(Taxonomy)%>%
  summarise(Abund_sum =sum(Abundance))%>%
  arrange(Abund_sum)
Genus$Taxonomy <- factor(Genus$Taxonomy,levels = all_abund$Taxonomy)

#
top_abund <- Genus%>%
  filter(Taxonomy=='Bacillus_A')%>%
  arrange(desc(Abundance))

Genus$Condition <- factor(Genus$Condition, 
                            levels = top_abund$Condition)


#
pdf(file.path(out_dit,'Genus_indivi.pdf'),width =10,height = 4)
ggplot(Genus,aes(Condition,Abundance,fill=Taxonomy))+
  geom_bar(,stat = 'identity',position = 'stack')+
  facet_grid(~group, scales = "free_x")+
  theme_bw()+
  scale_y_continuous(expand = c(0.01,0.01))+
  scale_fill_manual(values = c(brewer.pal(12,'Paired'),brewer.pal(12,'Set3'),brewer.pal(9,'Set1'),
                               brewer.pal(8,'Dark2'),brewer.pal(8,'Accent'),brewer.pal(7,"Set2")))+
  theme(
    panel.grid.major = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = 'black',size = 12)
  )
dev.off()
#
Genus_sum <- Genus%>%
  group_by(group,Taxonomy)%>%
  summarise(Abundance_mean = mean(Abundance))

pdf(file.path(out_dit,'Genus_total.pdf'),width = 2.5,height = 4)
ggplot(Genus_sum,aes(group,Abundance_mean,fill=Taxonomy))+
  geom_bar(,stat = 'identity',position = 'stack')+
  theme_bw()+
  scale_fill_manual(values = c(brewer.pal(12,'Paired'),brewer.pal(12,'Set3'),brewer.pal(9,'Set1'),
                               brewer.pal(8,'Dark2'),brewer.pal(8,'Accent'),brewer.pal(7,"Set2")))+
  scale_y_continuous(expand = c(0.01,0.01))+
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = 'black',size = 12),
    legend.position = 'none'
  )
dev.off()
#
Genus_per <- list()
for(Tax in unique(Genus$Taxonomy)){
  sub_Genus <- Genus%>%filter(Taxonomy==Tax)
  plotx<-ggplot(sub_Genus,aes(group,Abundance,fill=group))+
    geom_boxplot(width=0.5)+
    scale_fill_manual(values = group_col)+
    theme_cowplot()+
    labs(x='')+
    ggtitle(Tax)+
    theme(legend.position = 'none',
          plot.title = element_text(hjust = .5))+
    scale_y_continuous(expand = c(0.05,0.05))+
    stat_compare_means(comparisons = list(c('CON',"OMA")))
  Genus_per[[length(Genus_per) + 1]] = plotx
}
do.call(ggarrange,c(Genus_per,ncol = 1,nrow = 1)) -> combined.gp
pdf(file.path(out_dit,'Genus_per.pdf'),width = 3,height = 3)
print(combined.gp)
dev.off()

#Bacillus

Bac <- Genus[Genus$Taxonomy=='Bacillus_A',]
Bac <- Bac[Bac$Abundance>.1,]
ggplot(Bac,aes(group,Abundance,fill=group))+
  geom_boxplot(width=0.5)+
  scale_fill_manual(values = group_col)+
  theme_cowplot()+
  labs(x='')+
  ggtitle('Bacillus_A')+
  theme(legend.position = 'none',
        plot.title = element_text(hjust = .5))+
  scale_y_continuous(expand = c(0.05,0.05))+
  stat_compare_means(comparisons = list(c('CON',"OMA")),method = 't.test')

all_abund <- Genus%>%
  group_by(group,Taxonomy)%>%
  summarise(Abund_sum =sum(Abundance))%>%
  arrange(Abund_sum)%>%
  pivot_wider(names_from = 'group',
              values_from = 'Abund_sum')

write.csv(all_abund,'microbiota/index_table/Genus_propor.csv')




#heatmap
Genus_heatmap <- read.csv('microbiota/index_table/abundance/C126209/Genus.csv')
Genus_heatmap <- column_to_rownames(Genus_heatmap,'Taxonomy')
Genus_heatmap <-scale(t(Genus_heatmap))
Genus_heatmap <- t(Genus_heatmap)

annotation_col <- data.frame(
  row.names = colnames(Genus_heatmap),
  Group=c(rep("CON",10),rep("OMA",10)))
ann_color <- list(Group=c(CON='#6888f5',OMA='#d77071'))

p<-pheatmap(Genus_heatmap,cluster_cols = F,name = 'Z-score',
            annotation_col = annotation_col,
            annotation_colors = ann_color,
            gaps_col = 10,
            border_color = 'white',
            cellwidth = 20,cellheight = 20,
            fontsize = 12
            #color = colorRampPalette(colors = c("blue","white","red"))(100)
)
p
pdf(file.path(out_dit,'Genus_heat.pdf'),height = 20,width = 10)
p
dev.off()

