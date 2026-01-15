#### This plot gives PCA plot for Input, SK-PLG, and SK+PLG and the individual amplicon plots.

# install.packages("tidyverse");
# install.packages('dplyr')
# install.packages("reshape2");
# install.packages('factoextra')
# install.packages("ggpubr")
# # install.packages('BiocManager')
# install.packages("plot3D")

# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install("DESeq2")
# 
library(ggplot2)
library(RColorBrewer)
library(pheatmap)
library(readr)
library(DESeq2)
library(ggpubr)
library(stats)
library(MASS)
library(plot3D)
library(tidyverse)
library(dplyr)


ampcount = c(1:12)

# DESeq2 analysis on my local machine
colData = data.frame(condition = factor(c("Control","Control","Control","Control",
                                          "Input","Input","Input","Input",
                                          "Rxn","Rxn","Rxn","Rxn")))

# Import the counts into R
all_amp_data = NULL
for (amp in ampcount) {
  temp = read_tsv(paste("Counts/Counts_amp",amp,".txt", sep = ''), col_names = F) %>% 
    na.omit() %>% 
    select(!"X1") %>% 
    mutate(Variants = X2) %>% 
    mutate(mutations = Variants) %>%
    select(!X2) %>% 
    separate(mutations, into = c("AA","Rest"), sep = "(?<=[A-Z])(?=[0-9])") %>%   
    separate(Rest, into= c("Pos","Mut"), sep = "(?<=[0-9])(?=[A-Z])") %>% 
    mutate(Pos = as.double(Pos)) %>% 
    rename(control1 = X3, control2 = X4, control3 = X5, control4 = X6,
           input1 = X7, input2 = X8, input3 = X9, input4 = X10,
           rxn1 = X11, rxn2 = X12, rxn3 = X13, rxn4 = X14) %>% 
    mutate(control1 = as.numeric(control1), control2 = as.numeric(control2),
           control3 = as.numeric(control3), control4 = as.numeric(control4),
           input1 = as.numeric(input1), input2 = as.numeric(input2),
           input3 = as.numeric(input3), input4 = as.numeric(input4),
           rxn1 = as.numeric(rxn1), rxn2 = as.numeric(rxn2),
           rxn3 = as.numeric(rxn3), rxn4 = as.numeric(rxn4))
  all_amp_data = rbind(all_amp_data,temp)
}


# Remove the nonsense variants and name rows
all_amp_data_processed = all_amp_data %>% 
  # filter(Mut != c("X","B")) %>% 
  select(!rxn1) %>% 
  column_to_rownames("Variants") 

colData2 = data.frame(condition = factor(c("Control","Control","Control","Control",
                                          "Input","Input","Input","Input",
                                          "Rxn","Rxn","Rxn")))

# Running DESeq2 without shrinkage correction
countData = all_amp_data_processed %>% select(!c("AA","Pos","Mut")) %>% 
  as.matrix() 

dds=DESeqDataSetFromMatrix(countData, colData2, formula(~ condition))
dds$condition <- relevel(dds$condition, ref = "Input")
dds=DESeq(dds)


vsd <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)

pca <- prcomp(t(assay(vsd)[,]))
row.names(pca$x)<-make.unique(row.names(pca$x))

condition_names = resultsNames(dds)

# Write out DESeq results against total data 
for (condition in condition_names) {
  res = results(dds, name = condition) %>% 
    as.data.frame() %>%
    rownames_to_column() %>% rename(Variant = rowname)
  write_tsv(res, paste(condition,"_total.txt", sep=""))
}
rld <- rlog(dds, blind=FALSE)

plotPCA(rld, intgroup=c("condition")) #This is the PCA of the aggregate data against all amplicons

pcaData <- plotPCA(rld, intgroup=c("condition"), returnData=TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
niceplot<-ggplot(pcaData, aes(PC1, PC2, color=condition, 
                              show.legend = T)) +
  geom_point(size=4) +
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +
  coord_fixed()+
  theme_classic()+
  theme(
    legend.title = element_blank(),
    axis.title.x = element_text(size = 16, face = 'bold'),
    axis.title.y = element_text(size = 16, face = 'bold'),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14),
    legend.text = element_text(size = 12))+
  scale_color_manual(values = c("#000000", "#CC79A7", "#E69F00"),
                     breaks = c("Input", "Control", "Rxn"))

print(niceplot)



# Just compare Rxn to Control
countData_control = all_amp_data_processed %>% select(!c("AA","Pos","Mut")) %>%
  select(!contains("input")) %>% 
  #select(!"rxn1") %>% #took rxn1 b/c it seems to be an outlier
  as.matrix()
colData_control = data.frame(condition = factor(c("Control","Control",
                                                  "Control","Control",
                                          "Rxn","Rxn","Rxn")))

dds=DESeqDataSetFromMatrix(countData_control, colData_control, formula(~ condition))
dds$condition <- relevel(dds$condition, ref = "Control")
dds=DESeq(dds)


pca <- prcomp(t(assay(vsd)[,]))
row.names(pca$x)<-make.unique(row.names(pca$x))

condition_names = resultsNames(dds)

# Write out DESeq results using control only
for (condition in condition_names) {
  res = results(dds, name = condition) %>%
    as.data.frame() %>%
    rownames_to_column() %>% rename(Variant = rowname)
  write_tsv(res, paste(condition,"_total.txt", sep=""))
}

rld <- rlog(dds, blind=FALSE)
plotPCA(rld, intgroup=c("condition")) 

# Look individually at each amplicon# Look individuTRUEally at each amplicon
# PCA plots look reasonably nice
# 
# 
for (amp in ampcount) {
  temp = read_tsv(paste("Counts/Counts_amp",amp,".txt", sep = ''), col_names = F) %>% 
    na.omit() %>% 
    select(!"X1") %>% 
    mutate(Variants = X2) %>% 
    mutate(mutations = Variants) %>%
    select(!X2) %>% 
    separate(mutations, into = c("AA","Rest"), sep = "(?<=[A-Z])(?=[0-9])") %>%   
    separate(Rest, into= c("Pos","Mut"), sep = "(?<=[0-9])(?=[A-Z])") %>% 
    mutate(Pos = as.double(Pos)) %>% 
    rename(control1 = X3, control2 = X4, control3 = X5, control4 = X6,
           input1 = X7, input2 = X8, input3 = X9, input4 = X10,
           rxn1 = X11, rxn2 = X12, rxn3 = X13, rxn4 = X14) %>% 
    mutate(control1 = as.numeric(control1), control2 = as.numeric(control2),
           control3 = as.numeric(control3), control4 = as.numeric(control4),
           input1 = as.numeric(input1), input2 = as.numeric(input2),
           input3 = as.numeric(input3), input4 = as.numeric(input4),
           rxn1 = as.numeric(rxn1), rxn2 = as.numeric(rxn2),
           rxn3 = as.numeric(rxn3), rxn4 = as.numeric(rxn4)) %>% 
    filter(Mut!= c("X","B"))
  write_csv(temp, paste0('amp',amp,'_counts_noXB.csv'))
  }

amp_count = c(1:12) 
for (amp in amp_count) {
  countDataName = read_csv(paste('amp',amp,'_counts_noXB.csv', sep = '')) %>% 
    select(!rxn1) %>% select(!c("AA","Pos","Mut")) %>% 
    column_to_rownames("Variants")
  Title = paste("Amplicon", amp, sep = ' ')
  countData = as.matrix(countDataName)
  colData = colData2
  
  dds=DESeqDataSetFromMatrix(countData, colData, formula(~ condition))
  dds$condition <- relevel(dds$condition, ref = "Input")
  dds=DESeq(dds)
  condition_names = resultsNames(dds)
  condition_names = condition_names[2:3]
  for (condition in condition_names) {
    res = results(dds, name = condition, alpha = 0.1) %>% as.data.frame() %>%
      rownames_to_column() %>% dplyr::rename(Variant = rowname)
    write_tsv(res, paste(condition,"_amp",amp,".txt", sep=""))
  }
  rld <- rlog(dds, blind=FALSE)
  sampleDists <- dist(t(assay(rld)))
  
  vsd <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
  pca <- prcomp(t(assay(vsd[,])))
  row.names(pca$x) <- make.unique(row.names(pca$x))
  
  components <- pca[["x"]] #pca is the object created with prcomp()
  components <- data.frame(components)
  components$PC2 <- -components$PC2
  components$PC3 <- -components$PC3
  components = cbind(components, dds$condition) %>% dplyr::rename(Enzyme = "dds$condition") 
  
  tot_explained_variance_ratio <- summary(pca)[["importance"]]['Proportion of Variance',]
  totot_explained_variance_ratio <- 100 * sum(tot_explained_variance_ratio)
  
  data3d = components %>% dplyr::select(Enzyme,PC1,PC2,PC3) %>% mutate(ColorCode = as.integer(factor(Enzyme)))
  head(data3d)
  assign(paste("Amp",amp,"_data3d", sep = ""), data3d)
  
  
  sampleDistMatrix <- as.matrix(sampleDists)
  rownames(sampleDistMatrix) <- paste(rld$condition, rld$type, sep="-")
  colnames(sampleDistMatrix) <- NULL
  # colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)
  # pheatmap(sampleDistMatrix,
  #          clustering_distance_rows=sampleDists,
  #          clustering_distance_cols=sampleDists,
  #          col=colors, main=Title)
  #plotPCA(vsd, intgroup=c("condition"))
  
  plotPCA(rld, intgroup=c("condition"))
  
  pcaData <- plotPCA(rld, intgroup=c("condition"), returnData=TRUE)
  percentVar <- round(100 * attr(pcaData, "percentVar"))
  niceplot<-ggplot(pcaData, aes(PC1, PC2, color=condition, 
                                show.legend = T)) +
    geom_point(size=2) +
    xlab(paste0("PC1: ",percentVar[1],"% variance")) +
    ylab(paste0("PC2: ",percentVar[2],"% variance")) +
    ggtitle(Title)+
    coord_fixed()+
    theme_classic()+
    xlim(-25,25)+ylim(-10,20)+
    theme(
      legend.title = element_blank(),
      axis.title.x = element_text(size = 16, face = 'bold'),
      axis.title.y = element_text(size = 16, face = 'bold'),
      axis.text.x = element_text(size = 14),
      axis.text.y = element_text(size = 14),
      legend.text = element_text(size = 12))+
    scale_color_manual(values = c("#000000", "#CC79A7", "#E69F00"),
                       breaks = c("Input", "Control", "Rxn")) #+  # set the legend order
  # geom_mark_ellipse(tol = 0.01, con.cap = 0, expand = 0.02, show.legend = F)
  # stat_ellipse(level = 0.8)
  print(niceplot)
  store = paste('ggplot_',amp,sep = "")
  assign(store,niceplot)
}

# Nice Looking Aggregate plot of P1 vs P2 for each amplicon
pca_combined = ggarrange(ggplot_1,ggplot_2,ggplot_3,ggplot_4,ggplot_5,ggplot_6,
                         ggplot_7,ggplot_8,ggplot_9,ggplot_10,ggplot_11,ggplot_12,
                         common.legend = TRUE, nrow = 3, ncol = 4)

ggsave("PCA_P1vP2_combined.pdf", plot = pca_combined, device = pdf)











