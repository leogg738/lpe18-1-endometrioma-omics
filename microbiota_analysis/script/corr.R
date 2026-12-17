library(circlize)
library(scales)
library(reshape)

genus <- read.csv('microbiota/index_table/abundance/C126209/Genus_lineage.csv')
species <- read.csv('microbiota/index_table/abundance/C126209/Species_lineage.csv')
tax_split <- as.data.frame(str_split(species$Taxonomy,pattern = ";",simplify = T))

tax_split <- as.data.frame(str_split(genus$Taxonomy,pattern = ";",simplify = T))
colnames(tax_split) <- c('Kingdom','Phylum','Class','Order',"Family",'Genus')
length(unique(tax_split$Phylum))
phy_col <- setNames(brewer.pal(7,"Paired"),unique(tax_split$Phylum))
tax_split <- tax_split%>%mutate(phy_col=phy_col[Phylum])
genus$Taxonomy <- tax_split$Genus 
head(genus)
genus <- column_to_rownames(genus,'Taxonomy')
genus_cor <- cor(t(genus))
dim(genus_cor)
PAIRS <- melt(genus_cor)
PAIRS_2 <- subset(PAIRS, value != 1)
head(PAIRS_2)

chordDiagram(PAIRS_2, 
             annotationTrack = c ('name','grid'), #绘制外周圆弧区，显示名称和刻度轴
             #grid.col = c(GABRD = 'green3', PLVAP = 'red', CDKN3 = 'orange', CDC25C = 'purple', UBE2T = 'skyblue', SKA1 = 'blue'), #定义基因颜色
             col = colorRamp2(c(-1, 0, 1), c('blue', 'white', 'red'), transparency = 0.5), #根据相关性大小展示连线的颜色范围
             annotationTrackHeight = c(0.05, 0.05), #名称离圆弧的距离，以及圆弧的宽度
)

genus_oma <- genus[,11:20]

genus_oma <- genus_oma[!rowSums(genus_oma)==0,]
genus_oma <- genus_oma%>%filter(rowSums(.!=0)>2)
genus_cor <- cor(t(genus_oma))
dim(genus_cor)
PAIRS <- melt(genus_cor)
PAIRS_2 <- subset(PAIRS, value != 1)

genus_col <- setNames(tax_split$phy_col,tax_split$Genus)
genus_col <- genus_col[names(genus_col)%in%colnames(genus_cor)]

pdf(file.path(out_dit,'OMA_genus_cor.pdf'),width = 7,height = 7)
chordDiagram(PAIRS_2, 
             annotationTrack = c ('name','grid'), #绘制外周圆弧区，显示名称和刻度轴
             order = names(genus_col),
             grid.col = genus_col, #定义基因颜色
             col = colorRamp2(c(-1, 0, 1), c('blue', 'white', 'red'), transparency =0), #根据相关性大小展示连线的颜色范围
             annotationTrackHeight = c(0.05, 0.05), #名称离圆弧的距离，以及圆弧的宽度
)

# 创建一个图例
lgd  <- Legend(at = c(-1,0,1),col_fun = colorRamp2(c(-1, 0, 1), c('blue', 'white', 'red')),
               nrow = 1,legend_width = unit(8,'cm')) 
draw(lgd, x = unit(.99, 'npc'), y = unit(.2, 'npc'), just = c('right', 'bottom'))
dev.off()
######
genus_con <- genus[,1:10]

genus_con <- genus_con[!rowSums(genus_con)==0,]
genus_con <- genus_con%>%filter(rowSums(.!=0)>2)
genus_cor <- cor(t(genus_con))
dim(genus_cor)
PAIRS <- melt(genus_cor)
PAIRS_2 <- subset(PAIRS, value != 1)

genus_col <- setNames(tax_split$phy_col,tax_split$Genus)
genus_col <- genus_col[names(genus_col)%in%colnames(genus_cor)]

pdf(file.path(out_dit,'CON_genus_cor.pdf'),width = 7,height = 7)
chordDiagram(PAIRS_2, 
             annotationTrack = c ('name','grid'), #绘制外周圆弧区，显示名称和刻度轴
             order = names(genus_col),
             grid.col = genus_col, #定义基因颜色
             col = colorRamp2(c(-1, 0, 1), c('blue', 'white', 'red'), transparency =0), #根据相关性大小展示连线的颜色范围
             annotationTrackHeight = c(0.05, 0.05), #名称离圆弧的距离，以及圆弧的宽度
)

# 创建一个图例
lgd  <- Legend(at = c(-1,0,1),col_fun = colorRamp2(c(-1, 0, 1), c('blue', 'white', 'red')),
               nrow = 1,legend_width = unit(8,'cm')) 
draw(lgd, x = unit(.99, 'npc'), y = unit(.2, 'npc'), just = c('right', 'bottom'))
dev.off()
