### This code generates solvent accessibility plot for the SK mutatnt library
library(dplyr)

data <- read.table("~/Desktop/Finalcodesforpaper/SK_RSAData.txt", header = TRUE, sep = "\t")


  geom_jitter()


# Reference maximum ASA values
max_asa <- c(
  A = 121, R = 265, N = 187, D = 193, C = 148, 
  Q = 214, E = 225, G = 97,  H = 216, I = 195, 
  L = 191, K = 230, M = 203, F = 228, P = 154, 
  S = 143, T = 163, W = 264, Y = 255, V = 165
)
# Calculate RSA
data$rsa <- mapply(function(residue, asa) {
  asa / max_asa[residue]
}, residue = data$Laura_AA, asa = data$Solvent_Acc)


######
# Load necessary libraries
library(ggplot2)
library(broom)

# Assuming `data` is your DataFrame
# Fit the linear model
lm_model <- lm(Laura_PosMean ~ rsa, data = data)

# Print summary of the linear model
summary(lm_model)

# Tidy the model to extract parameters
model_parameters <- tidy(lm_model)

# Print model parameters
print(model_parameters)

# Create the scatter plot with ggplot and add a linear regression line
ggplot(data, aes(x = rsa, y = Laura_PosMean)) +
  geom_point(size = 3, color = "grey30") +
  geom_smooth(method = "lm", formula = y ~ x, color = "red", 
              fill ="red4", se = TRUE, size = 2, linetype = "dashed") +
  #stat_cor(method = "pearson", label.x = 1, label.y = 3)+
  theme_classic()+
  labs(x = "Relative Accessible Surface Area", y = "Mean Position Enrichment Score")+
  theme(axis.title.x = element_text(size = 20), 
        axis.title.y = element_text(size = 20),
        axis.text.x = element_text(size = 18),
        axis.text.y = element_text(size = 18))+
  xlim(0, 1.25)+
  scale_x_continuous(breaks=seq(0,1.25,0.2))
  

ggsave("Score_vs_RSA_SK.pdf",device = "pdf")








