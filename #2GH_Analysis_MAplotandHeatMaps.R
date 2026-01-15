### This code makes MA plot and heatmaps for the data


# install.packages("tidyverse")
# install.packages("dplyr")
# install.packages("reshape2")
# install.packages("pheatmap")
# install.packages("reshape2")
library(pheatmap)
library(dplyr)
library(tidyverse)
library(readr)
library(scales)
library(reshape2)




# Import DESeq results compared to control



Plg_selection = read_tsv('condition_rxn_vs_control_total.txt') %>% 
  na.omit() %>%
  mutate(score = if_else(padj<0.1, "pass", "fail"))%>% 
  mutate(temp = Variant) %>%   
  separate(temp, into = c("AA","Rest"),sep = "(?<=[A-Z])(?=[0-9])") %>% 
  separate(Rest, into = c("Pos", "Mut"), sep = "(?<=[0-9])(?=[A-Z])") %>% 
  mutate(type = if_else(AA==Mut, "wt",
                        if_else(Mut=="X", "nonsense",
                                if_else(Mut=="B", "amber","missense"))))
write_tsv(Plg_selection, "DESeq2_SK_Plg-binding.txt")

ggplot() + 
  scale_x_log10()+
  geom_hline(yintercept = 0, color = "black") +
  # ggtitle('Input vs uPA')+
  xlab("BaseMean Score")+
  ylab("Log2-Fold Change")+
  scale_shape_manual(values = c(1,19))+
  geom_jitter(data = subset(Plg_selection, type == "missense"), 
              aes(baseMean, log2FoldChange, color = type, shape = score), 
              stroke = 0.5, size = 1.2)+
  geom_jitter(data = subset(Plg_selection, type == "nonsense"), 
              aes(baseMean, log2FoldChange, color = type, shape = score), 
              stroke = 0.5, size = 1.2)+
  geom_jitter(data = subset(Plg_selection, type == "wt"), 
              aes(baseMean, log2FoldChange, color = type, shape = score), 
              stroke = 0.5, size = 1.2)+
  geom_jitter(data = subset(Plg_selection, type == "amber"), 
              aes(baseMean, log2FoldChange, color = type, shape = score), 
              stroke = 0.5, size = 1.2)+
  geom_vline(xintercept = 100, color = "black", linetype = "dashed")+
  theme_classic()+
  theme(
    plot.title = element_text(size = 16),
    axis.title.x = element_text(size = 16, face = 'bold'),
    axis.title.y = element_text(size = 16, face = 'bold'),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14),
    legend.title = element_text(face = "bold", size = 14), # Change the legend title font
    legend.text = element_text(size = 12))+
  guides(shape = guide_none()) + # This line will remove the legend for "score"
  labs(color = "Mutation Type") # Rename 'type' legend title to 'Mutation Type'


# Make Heatmaps
# Currently with lots of filters but they look better if you just let the data be the data. (took out filters)
#Input information for generating heatmaps
aa22 =  "AVLIMFYWRKHDESTNQGCPXB"
aa22 = unlist(strsplit(aa22, split = ""))

aa20 =  "AVLIMFYWRKHDESTNQGCP"
aa20 = unlist(strsplit(aa20, split = ""))

SKseq = "IAGPEWLLDRPSVNNSQLVVSVAGTVEGTNQDISLKFFEIDLTSRPAHGGKTEQGLSPKSKPFATDSGAMSHKLEKADLLKAIQEQLIANVHSNDDYFEVIDFASDATITDRNGKVYFADKDGSVTLPTQPVQEFLLSGHVRVRPYKEKPIQNQAKSVDVEYTVQFTPLNPDDDFRPGLKDTKLLKTLAIGDTITSQELLAQAQSILNKNHPGYTIYERDSSIVTHDNDIFRTILPMDQEFTYRVKNREQAYRINKKSGLNEEINNTDLISEKYYVLKKGEKPYDPFDRSHLKLFTIKYVDVDTNELLKSEQLLTASERNLDFRDLYDPRDKAKLLYNNLDAFGIMDYTLTGKVEDNHDDTNRIITVYMGKRPEGENASYHLAYDKDRYTEEEREVYSYLRYTGTPIPDNPNDK"

Pos = c(1:nchar(SKseq))
AA = unlist(strsplit(SKseq, split=""))
WT_coded = cbind(Pos, AA, replicate(nchar(SKseq),20)) %>% as.data.frame() %>% 
  rename(value = V3) %>% mutate(value = as.numeric(value)) %>%
  rename(Mut = AA) %>% 
  mutate(padj = NA) %>% 
  as_tibble()


Plg_HM = Plg_selection %>% filter(score=='pass') %>% filter(baseMean>=100)
HM_data = Plg_HM %>% select(Pos,Mut,log2FoldChange,padj) %>% 
  rename(value = log2FoldChange)
HMlist = rbind(HM_data, WT_coded) %>% mutate(Pos = as.numeric(Pos)) %>% 
  filter(Pos <= 414)
HMlist     <- HMlist[order(HMlist$Pos),]
HMlist$Pos <- as.factor(HMlist$Pos)
# levels(HMlist$Pos)

ggplot(HMlist, aes(x = Pos, y = Mut)) +
  geom_tile(aes(fill=value))+
  scale_x_discrete(name = "Amino Acid Position",  breaks=c(seq(0,379,50)))+
  scale_y_discrete(name = "Amino Acid", limit = rev(aa20))+
  scale_fill_gradientn(colors = c("red", "snow2", "blue", "grey30"),
                       values = rescale(c(min(HM_data$value), 0, 
                                          max(HM_data$value), 20), 
                                        to = c(0,1)),
                       na.value = "ivory2") +
  theme(panel.background = element_rect(fill = 'white'),
        #legend.position = "none",
        axis.text=element_text(size=10),
        axis.title = element_text(size = 14))
ggsave("Plg_binding.png", device = "png", width = 11, height = 3, units = "in")
ggsave("Plg_binding.pdf", device = "pdf", width = 11, height = 3, units = "in")

Position_score = Plg_selection %>% 
  filter(score=='pass') %>% 
  filter(Mut != c("X","B")) %>%
  filter(type == 'missense') %>% 
  filter(baseMean>100) %>% 
  group_by(Pos) %>% 
  summarize(
    posSum = sum(log2FoldChange),
    count = n(),
    gt_zero_count = sum(log2FoldChange > 0),
    lt_zero_count = sum(log2FoldChange<= 0))%>%
  mutate(
    Pos = as.numeric(Pos),
    posMean = posSum / count,
    ratio_gt_zero = gt_zero_count / count,
    ratio_lt_zero = lt_zero_count / count)

write_tsv(Position_score, "Position_score.xls")


PlgPos_HM = Plg_selection %>% filter(score=='pass') %>% 
  filter(baseMean>=100) %>% 
  filter(log2FoldChange>0)
HM_data = PlgPos_HM %>% select(Pos,Mut,log2FoldChange,padj) %>% 
  rename(value = log2FoldChange)
HMlist = rbind(HM_data, WT_coded) %>% mutate(Pos = as.numeric(Pos)) %>% 
  filter(Pos <= 414)
HMlist     <- HMlist[order(HMlist$Pos),]
HMlist$Pos <- as.factor(HMlist$Pos)
# levels(HMlist$Pos)

ggplot(HMlist, aes(x = Pos, y = Mut)) +
  geom_tile(aes(fill=value))+
  scale_x_discrete(name = "Amino Acid Position",  breaks=c(seq(0,379,50)))+
  scale_y_discrete(name = "Amino Acid", limit = rev(aa20))+
  scale_fill_gradientn(colors = c( "snow2", "blue", "grey30"),
                       values = rescale(c(0, 
                                          max(HM_data$value), 20), 
                                        to = c(0,1)),
                       na.value = "ivory2") +
  theme(panel.background = element_rect(fill = 'white'),
        #legend.position = "none",
        axis.text=element_text(size=10),
        axis.title = element_text(size = 14))

ggsave("Plg_binding_Pos.png", device = "png", width = 11, height = 3, units = "in")
ggsave("Plg_binding_Pos.pdf", device = "pdf", width = 11, height = 3, units = "in")

Position_score_Pos = Plg_selection %>% 
  filter(score=='pass') %>% 
  filter(Mut != c("X","B")) %>%
  filter(type == 'missense') %>% 
  filter(baseMean>100) %>% 
  filter(log2FoldChange>0) %>% 
  group_by(Pos) %>% 
  summarize(
    posSum = sum(log2FoldChange),
    count = n()) %>% 
  mutate(
    Pos = as.numeric(Pos),
    posMean = posSum / count)

write_tsv(Position_score_Pos, "Position_score_Pos.xls")




PlgNeg_HM = Plg_selection %>% filter(score=='pass') %>% filter(baseMean>=100) %>% filter(log2FoldChange<0)
HM_data = PlgNeg_HM %>% select(Pos,Mut,log2FoldChange,padj) %>% 
  rename(value = log2FoldChange)
HMlist = rbind(HM_data, WT_coded) %>% mutate(Pos = as.numeric(Pos)) %>% 
  filter(Pos <= 414)
HMlist     <- HMlist[order(HMlist$Pos),]
HMlist$Pos <- as.factor(HMlist$Pos)
# levels(HMlist$Pos)

ggplot(HMlist, aes(x = Pos, y = Mut)) +
  geom_tile(aes(fill=value))+
  scale_x_discrete(name = "Amino Acid Position",  breaks=c(seq(0,379,50)))+
  scale_y_discrete(name = "Amino Acid", limit = rev(aa20))+
  scale_fill_gradientn(colors = c("red", "snow2", "grey30"),
                       values = rescale(c(min(HM_data$value), 0, 
                                        20), 
                                        to = c(0,1)),
                       na.value = "ivory2") +
  theme(panel.background = element_rect(fill = 'white'),
        #legend.position = "none",
        axis.text=element_text(size=10),
        axis.title = element_text(size = 14))
ggsave("Plg_binding_Neg.png", device = "png", width = 11, height = 3, units = "in")
ggsave("Plg_binding_Neg.pdf", device = "pdf", width = 11, height = 3, units = "in")


Position_score_Neg = Plg_selection %>% 
  filter(score=='pass') %>% 
  filter(Mut != c("X","B")) %>%
  filter(type == 'missense') %>% 
  filter(baseMean>100) %>% 
  filter(log2FoldChange<0) %>% 
  group_by(Pos) %>% 
  summarize(
    posSum = sum(log2FoldChange),
    count = n()) %>% 
  mutate(
    Pos = as.numeric(Pos),
    posMean = posSum / count)

write_tsv(Position_score_Neg, "Position_score_Neg.xls")

