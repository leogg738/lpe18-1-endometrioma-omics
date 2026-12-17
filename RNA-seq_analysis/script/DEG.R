library(edgeR)
library(statmod)
library(tidyverse)
library(ggrastr)
library(ggrepel)
library(ggplot2)
library(cowplot)

out_dir <- 'RNA-seq/plot/'


counts_meta <- read.csv('RNA-seq/index_table/counts_anno.csv')
counts <- counts_meta[counts_meta$coding_type=='protein_coding',1:19]
rownames(counts) <- NULL
counts <- column_to_rownames(counts,'id')

group <- rep(c('CON','OMA'),each=9)
design <- model.matrix(~group)

dgelist <- DGEList(counts = counts, group = group)
keep.exprs <- filterByExpr(dgelist)
dgelist <- dgelist[keep.exprs,,keep.lib.sizes=FALSE] 
dgelist_norm <- calcNormFactors(dgelist, method = 'TMM')

## 表达矩阵DGEList构建与过滤低表达基因
dge <- DGEList(counts=counts, group=group)
keep.exprs <- filterByExpr(dge) #自动筛选过滤低表达基因
dge <- dge[keep.exprs,,keep.lib.sizes=FALSE] 
dge <- calcNormFactors(dge, method = 'TMM') #归一化因子用于 normalizes the library sizes
dge <- estimateDisp(dge, design, robust=T) 

## To perform quasi-likelihood(QL) F-test tests:  bulk RNA-seq 
fit <- glmQLFit(dge, design, robust=T)  #拟合模型 
lt <- glmQLFTest(fit) #统计检验#注意比对顺序:实验-1 /对照1

## To perform likelihood ratio test：  scRNA-seq and no replicates data
# fit <- glmFit(dge, design, robust=T)
# lt <- glmLRT(fit, contrast=c(-1,1))  #比对:顺序实验/对照，已设对照为1

tempDEG <- topTags(lt, n = nrow(dgelist$counts)) #sort by PValue, n is the number of genes/tags to return
tempDEG <- as.data.frame(tempDEG)
DEG_edgeR <- na.omit(tempDEG)
DEG_edgeR$logP <- -log10(DEG_edgeR$FDR)
DEG_edgeR$gene <- rownames(DEG_edgeR)
write.csv(DEG_edgeR,'RNA-seq/index_table/DEG_edgeR.csv')

pdf(file.path(out_dir,'voc_plot.pdf'),height = 4,width = 7)
ggplot(data = DEG_edgeR, aes(x = logFC, y = logP)) +
  geom_point_rast(aes(color = logFC,size=logP)) +  # 使用 shape = 21 支持 fill 和 color
  theme_cowplot(font_size = 17.78) +  # 使用 cowplot 主题
  theme(axis.text = element_text(size = 12.7))+
  scale_color_viridis_c(option = 'A') +  # 使用 viridis 颜色渐变填充显著点
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed') +  # 添加水平虚线
  geom_vline(xintercept = -2,linetype='dashed')+
  geom_vline(xintercept = 2,linetype='dashed')+
  labs(x = "log2(Fold Change)", y = "-log10(adj P-value)", color = "log2(Fold Change)",size='-log10(adj P-value)')+  # 设置坐标轴标签和图例标题
  geom_text_repel(data = DEG_edgeR[DEG_edgeR$gene%in%c('CPA3','SPP1','CXCL8','LYZ','CCL19','WNT2','GZMK','CXCR6','IL2RB'),],
                  aes(label= gene), color="black", size=4, fontface="italic")
dev.off()
##############PCA###############
# 加载包
library(DESeq2)
#library(FactoMineR)   # PCA分析
#library(factoextra)   # PCA可视化
meta <- data.frame(
  sample = colnames(counts),
  group = rep(c("CON","OMA"),each=9)
)
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = meta,
  design = ~ group
)
vst<- vst(dds, blind = TRUE)

pca <-plotPCA(vst, ntop = 2000, intgroup=c("group"))
pdf(file.path(out_dir,'PCA_top2000.pdf'),width =5.5,height = 4)
ggplot(pca$data,aes(PC1,PC2,color = group))+
  geom_point(size =3) +
  scale_color_manual(values=group_col) +
  theme_bw() +
  geom_hline(yintercept = 0,linetype='dashed',color='grey')+
  geom_vline(xintercept = 0,linetype='dashed',color='grey')+
  labs(x = 'PC1 (57%)', y = 'PC2 (9%)') +
  stat_ellipse(
    geom = "polygon",level=0.9,
    linetype = 1,size=0.8,
    aes(fill=group),
    alpha=0.1,
    show.legend = T
  )+
  scale_fill_manual(values = group_col)+
  theme(panel.grid = element_blank(),
        text = element_text(size = 17.78),
        axis.text = element_text(colour = 'black',size = 12.7),
        )
dev.off()
#ggsave2(file.path(out_dir,'PCA_top2000.pdf'),width = 6,height = 4,units = 'cm')
#########|LogFC|>4;<-3 metaspace######
enrich_resup <- read.csv('RNA-seq/index_table/logfc4up_enrich/metascape_result.csv')
enrich_resup$GroupID <- str_split(enrich_resup$GroupID,pattern = "_",simplify = T)[,2]
enrich_resup <- enrich_resup[enrich_resup$GroupID=='Summary',]
rownames(enrich_resup) <- NULL
enrich_resup <- enrich_resup[c(1:10),]
enrich_resup$group <- 'Up'
enrich_resup$Description <- factor(enrich_resup$Description,levels = enrich_resup$Description)

pdf(file.path(out_dir,'degup_enrich.pdf'),height = 4,width = 5)
ggplot(enrich_resup, aes(x = -(Log.q.value.), y = rev(Description), fill = group))+
  geom_bar(stat = "identity", width = 0.5,alpha=.7)+
  geom_text(aes(x=0.1,y=rev(Description),label = Description),size=5, hjust =0)+
  theme_classic()+
  labs(x='-log10(q value)',y='Up')+
  theme(text = element_text(size = 18),
    axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_text(colour = 'black'),
        axis.line = element_line(colour = 'black', linewidth =0.5),
        axis.text.x = element_text(colour = 'black', size = 13),
        axis.ticks.x = element_line(colour = 'black'),
        legend.position = "none")+
  scale_x_continuous(expand = c(0,0))+
  scale_fill_manual(values = c('#d77071'))
dev.off()


enrich_redown <- read.csv('RNA-seq/index_table/logfc3down_enrich/metascape_result.csv')
enrich_redown$GroupID <- str_split(enrich_redown$GroupID,pattern = "_",simplify = T)[,2]
enrich_redown <- enrich_redown[enrich_redown$GroupID=='Summary',]
rownames(enrich_redown) <- NULL
enrich_redown <- enrich_redown[c(1,2,5:6,10),]
enrich_redown$group <- 'Up'