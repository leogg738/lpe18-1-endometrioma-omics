library(ggplot2)
library(ggpubr)
library(cowplot)

out_dit <- c('microbiota/plot/')

alpha_sum <- read.csv("microbiota/index_table/alpha_estimator_summary.csv")
alpha_sum$group <- c(rep('CON',10),rep("OMA",10))

group_col <- c('#6888f5','#d77071')


pdf(file.path(out_dit,'chao1.pdf'),width = 2,height = 2.5)
ggplot(alpha_sum,aes(group,chao1,fill=group))+
  geom_boxplot(width=0.5)+
  scale_fill_manual(values = group_col)+
  theme_cowplot()+
  labs(x='')+
  theme(legend.position = 'none')+
  scale_y_continuous(expand = c(0.1,0.1))+
  stat_compare_means(comparisons = list(c('CON',"OMA")))
dev.off()

pdf(file.path(out_dit,'shannon.pdf'),width = 2,height = 2.5)
ggplot(alpha_sum,aes(group,shannon,fill=group))+
  geom_boxplot(width=0.5)+
  scale_fill_manual(values = group_col)+
  theme_cowplot()+
  labs(x='')+
  theme(legend.position = 'none')+
  scale_y_continuous(expand = c(0.1,0.1))+
  stat_compare_means(comparisons = list(c('CON',"OMA")))
dev.off()

pdf(file.path(out_dit,'simpson.pdf'),width = 2,height = 2.5)
ggplot(alpha_sum,aes(group,simpson,fill=group))+
  geom_boxplot(width=0.5)+
  scale_fill_manual(values = group_col)+
  theme_cowplot()+
  labs(x='')+
  theme(legend.position = 'none')+
  scale_y_continuous(expand = c(0.1,0.1))+
  stat_compare_means(comparisons = list(c('CON',"OMA")))
dev.off()

