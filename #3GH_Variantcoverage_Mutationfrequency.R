# This is for a heatmap of the variants present in the library (Coverage)
# install.packages("scales")
library(scales)
count_data_v2 = all_amp_data_processed %>% 
  filter(AA != Mut, Mut != "B")

aa21 =  "AVLIMFYWRKHDESTNQGCPX"
aa21 = unlist(strsplit(aa21, split = ""))


count_data_Input = count_data_v2 %>% select(contains(c("input", "AA", "Mut", "Pos"))) %>% 
  mutate(Input_sum = input1+input2+input3+input4, 
         Input_mean = (input1+input2+input3+input4)/4)

sum_sum = sum(count_data_Input$Input_sum)
sum_mean = sum(count_data_Input$Input_mean)

count_data_fraction = count_data_Input %>% mutate(sum_frac = Input_sum/sum_sum,
                                                  mean_frac = Input_mean/sum_mean) %>%
  mutate(mean_percent = mean_frac*100)

HM_data = count_data_fraction %>% select(Pos,Mut,mean_percent) %>% 
  rename(value = mean_percent)
HMlist = rbind(HM_data, WT_coded %>% select(!padj) %>% mutate(value = case_when(
  value == 20 ~ NA_real_, TRUE~value))) %>% mutate(Pos = as.numeric(Pos)) %>% 
  filter(Pos <= 414)
HMlist     <- HMlist[order(HMlist$Pos),]
HMlist$Pos <- as.factor(HMlist$Pos)

ggplot(HMlist, aes(x = Pos, y = Mut)) +
  geom_tile(aes(fill=value))+
  scale_x_discrete(name = "Amino Acid Position",  breaks=c(seq(0,414,50)))+
  scale_y_discrete(name = "Amino Acid", limit = rev(aa21))+
  scale_fill_gradientn(
    colors = c("white","grey100", "grey80","grey60","grey40", "grey20", "black"),
    values = rescale(c(min(HMlist$value, na.rm=TRUE), 
                       median(HMlist$value, na.rm=TRUE), 
                       max(HMlist$value, na.rm=TRUE))),
    na.value = "royalblue",
    name = "Percent of Library")+
  theme(panel.background = element_rect(fill = 'white'),
        legend.position = "right",
        axis.text=element_text(size=30),
        axis.title = element_text(size = 36))

ggsave("Library_distribution.pdf", device = "pdf", 
       width = 44, height = 8.5, units = "in")

