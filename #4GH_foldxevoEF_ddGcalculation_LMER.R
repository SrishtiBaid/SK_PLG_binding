 #install.packages("readxl")
 #install.packages("ggforce")
 #install.packages("ggbeeswarm")

library(ggbeeswarm)
library(readxl)
library(ggplot2)
library(dplyr)
library(lmerTest)
library(ggpubr)
library(ggforce)

ddG_data = read_xlsx("ddG_data.xlsx") %>% rename(EvoEF = "Mut-WT")

# This is the code taken from the Haynes et al. JBC 2025

create_boxplot_with_anova <- function(data, x_var, y_var, pos_var, title) {
  # Create groups based on the x_var condition
  data$group <- ifelse(data[[x_var]] > 0, ">0", "<=0")
  data$Pos <- as.factor(data$Pos)
  
  # Fit a linear mixed-effects model
  formula <- as.formula(paste(y_var, "~ group + (1 |", pos_var, ")"))
  lmer_result <- lmer(formula, data = data)
  print(lmer_result)
  
  # Obtain the ANOVA summary from the mixed-effects model
  anova_result <- anova(lmer_result)
  
  # Extract p-value for the group effect
  p_value <- anova_result$`Pr(>F)`[1]  # Assuming group is the first fixed effect
  print(p_value)
  
  # Calculate means and counts for each group
  group_means <- data %>%
    group_by(group) %>%
    summarize(mean_value = mean(get(y_var), na.rm = TRUE),
              count = n())
  
  mean_gt_0 <- group_means$mean_value[group_means$group == ">0"]
  mean_le_0 <- group_means$mean_value[group_means$group == "<=0"]
  count_gt_0 <- group_means$count[group_means$group == ">0"]
  count_le_0 <- group_means$count[group_means$group == "<=0"]
  
  p_value_text <- if (!is.na(p_value)) {
    sprintf("p-value: %.2e", p_value)
  } else {
    "p-value: NA"
  }
  
  # Generate the boxplot with jittered points
  p <- ggplot(data, aes(x = factor(group), y = get(y_var), color = group)) +
    geom_violin() +
    geom_quasirandom(width = 0.2, alpha = 0.5) +
    # geom_jitter(width = 0.2, alpha = 0.5) +
    ggtitle(title) +
    theme_classic() +
    labs(x = "Group", y = y_var, color = "Group") +
    annotate("text", x = 1, y = Inf, label = sprintf("Mean: %.2f\nN: %d", mean_le_0, count_le_0), hjust = 1.05, vjust = 1, size = 3.5) +
    annotate("text", x = 2, y = Inf, label = sprintf("Mean: %.2f\nN: %d", mean_gt_0, count_gt_0), hjust = 1.05, vjust = 1, size = 3.5) +
    annotate("text", x = 1.5, y = Inf, label = p_value_text, hjust = 0.5, vjust = 2, size = 3.5) +
    scale_color_manual(values = c("<=0" = "red", ">0" = "blue"))
  
  # Print ANOVA results to the console
  cat("\nANOVA results for", y_var, ":\n")
  print(anova_result)
  cat("\nCounts: ", y_var, " > 0: N = ", count_gt_0, ", ", y_var, " <= 0: N = ", count_le_0, "\n")
  
  return(p)
}


plot_EvoEF <- create_boxplot_with_anova(ddG_data, "log2FoldChange", "EvoEF", "Pos","EvoEF ddG")
ggarrange(plot_EvoEF)


plot_FoldX <- create_boxplot_with_anova(ddG_data, "log2FoldChange", "foldx_Mut", "Pos","FoldX ddG")
ggarrange(plot_FoldX)



