#### Load library ####
library("igraph")
library("msm")
library("MASS")
library("DiagrammeR")
library("DiagrammeRsvg")
library("rsvg")
library("rlist")
library("gplots")
library("ggplot2")
library("dplyr")
library("segmented")
library("mgcv")
library("ggplot2")
library("glmm.hp")

source("all_paths_raw.R")
source("check_positive_integers.R")
source("check_positive_integers_char.R")
source("validate_la_names.R")

#### loading all functions   ####

## (1) --- la_stability
source("la_stability.R")
##
## (2) --- la_structure
source("la_structure.R")
##
## (3) --- la_interactions
source("la_interactions.R")
##
## (4) --- la_strength.R
source("la_strength.R")
##
## (5) --- levins_predictions
source("levins_predictions.R")
##
## (6) --- levins_concurrent
source("levins_concurrent.R")
##
## (7) --- levins_concurrent_ns
source("levins_concurrent_ns.R")
##
## (8) --- la_paths
source("la_paths.R")
##
## (9) la_graph
source("la_graph.R")
##
## (10) random_graph
source("random_graph.R")
##
## (11) random_nd_graph
source("random_nd_graph.R")
##
## (12) random_symm_graph
source("random_symm_graph.R")
##
## (13) random_foodweb_graph
source("random_foodweb_graph.R")
##
## (14) --- model_validation
source("model_validation.R")
##
## (15) test_null_model
source("levins_predictions_notext.R")
source("levins_concurrent_ns_notext.R")
source("model_validation_notext.R")
source("random_graph_notext.R")
source("random_nd_graph_notext.R")
source("random_symm_graph_notext.R")
source("random_foodweb_graph_notext.R")
source("test_null_model.R")
##
## (16) --- sample_quantiles
source("sample_quantiles.R")
##
## (17) --- pseudo_p_values
source("pseudo_p_values.R")
##
## (18) --- predictions_heatmap
source("predictions_heatmap.R")
##
## (19) sa_interaction_strength
source("sa_interaction_strength.R")
##
## (20) --- barplot_sa_strength
source("barplot_sa_strength.R")
##
## (21) levins_predictions_alternative
source("levins_predictions_alternative.R")
##
## (22) levins_concurrent_ns_alt
source("levins_concurrent_ns_alt.R")
##
## (23) model_validation_alt
source("model_validation_alt.R")
##
## (24) sa_interaction
source("sa_interaction.R")
##
## (25) --- barplot_sa_interaction
source("barplot_sa_interaction.R")
##
## (26) --- histogram_tnm
source("histogram_tnm.R")
##
## (27) --- graph clean
source("cm_graph.R")

#### Executing functions for models ####
# Change directory if needed

# set seed (needed for replication of results)
set.seed(1)

#### Model 1 ####
# Upload the matrix
matrice<-read.table("Model1.txt",h=T)
# Check
matrice
# Graph
la_graph(as.matrix(matrice))
cm_graph(as.matrix(matrice))
matrice<-as.matrix(matrice)

#### Model 2 ####
# Upload the matrix
matrice<-read.table("Model2.txt",h=T)
# Check
matrice
# Graph
la_graph(as.matrix(matrice))
cm_graph(as.matrix(matrice))
matrice<-as.matrix(matrice)

#### Model 3 ####
# Upload the matrix for the focus model
matrice<-read.table("Model3.txt",h=T)
# Check
matrice
# Graph
la_graph(as.matrix(matrice))
cm_graph(as.matrix(matrice))
matrice<-as.matrix(matrice)

# la_stability
la_stability(matrice)

# la_structure
la_structure(matrice)

# la_interactions
la_interactions(matrice)

# Strength
matrice_str<-la_strength(matrice)

# la_paths
la_paths(matrice, matrice_str, type_info = "all", fname = "M")

# Correlation analysis between variables and years #
# Load dataset
dataset<-read.table("DataVariables.csv",h=T,sep=",")
# Check
dataset
summary(dataset)
# Biodiversity
detect_glm_family(dataset$RLI)
BiodiversityYear<-gam(RLI~Year, family= quasibinomial(link = "logit"), data = dataset)
summary(BiodiversityYear)
plot(dataset$RLI~dataset$Year)

# Rural population
detect_glm_family (dataset$RuralPopulation)
RuralPopulationYear<-gam(RuralPopulation~Year, family= Gamma(link="log"), data = dataset)
summary(RuralPopulationYear)
plot(dataset$RuralPopulation~dataset$Year)

# Urban population
detect_glm_family (dataset$UrbanPopulation)
UrbanPopulationYear<-gam(UrbanPopulation~Year, family= Gamma(link="log"), data = dataset)
summary(UrbanPopulationYear)
plot(dataset$UrbanPopulation~dataset$Year)

# Government
detect_glm_family (dataset$ForeignDirectInvestGov)
GovernmentYear<-gam(ForeignDirectInvestGov~Year, family= Gamma(link="log"), data = dataset)
summary(GovernmentYear)
plot(dataset$ForeignDirectInvestGov~dataset$Year)

# Paramilitares
detect_glm_family(dataset$Paramilitares)
ParamilitaresYear<-gam(Paramilitares~Year,family= Gamma(link="log"), data = dataset)
summary(ParamilitaresYear)
plot(dataset$Paramilitares~dataset$Year)

# Capital Business
detect_glm_family(dataset$CapitalBusAgriLand)
CapitalBusinessYear<-gam(CapitalBusAgriLand~Year, family= Gamma(link="log"), data = dataset)
summary(CapitalBusinessYear)
plot(dataset$CapitalBusAgriLand~dataset$Year)

# International Trade
detect_glm_family(dataset$InternationalTrade)
InternationalTradeYear<-gam(InternationalTrade~Year, family= gaussian(link="identity"), data = dataset)
summary(InternationalTradeYear)
plot(dataset$InternationalTrade~dataset$Year)

# Illicit Business
detect_glm_family(dataset$AreaCocaCultivation)
IllicitBusinessYear<-gam(AreaCocaCultivation~Year, family= Gamma(link="log"), data = dataset)
summary(IllicitBusinessYear)
plot(dataset$AreaCocaCultivation~dataset$Year)

## Correlation between variables ##
# Correlation between E-RP
BiodiversityRuralPop<-gam(RLI~RuralPopulation, family= quasibinomial(link = "logit"), data = dataset)
summary(BiodiversityRuralPop)

# Correlation between G-P
GovernmentParamilitaries<-gam(ForeignDirectInvestGov~Paramilitares, family= Gamma(link="log"), data = dataset)
summary(GovernmentParamilitaries)

# Correlation between P-CB
ParamilitaresCapitalBusiness<-gam(Paramilitares~CapitalBusAgriLand,family= Gamma(link="log"), data = dataset)
summary(ParamilitaresCapitalBusiness)

# Correlation between P-IT
ParamilitaresInternationalTrade<-gam(Paramilitares~InternationalTrade,family= Gamma(link="log"), data = dataset)
summary(ParamilitaresInternationalTrade)

## Model validation ##
# Perturbation input (2-column matrix wrapped in list())
df <- matrix(c("+", "E",
               "-", "RP"),
             ncol = 2,
             byrow = TRUE)

# Empirical observations (8-element NAMED character vector)
observed_df <- c(
  E  = "-",
  RP = "-",
  UP = "+",
  G  = "0",
  P  = "+",
  CB = "+",
  IT = "-",
  IB = "0"
) # Table 2 summarize these

# Verify length is 8 and names match the community matrix
length(observed_df)
names(observed_df)

# Run model_validation
model_validation(m_predictions, list(df), observed_df)

# Predictions
m_predictions<-levins_predictions(matrice)

# predictions_heatmap
predictions_heatmap(m_predictions)

# levins_concurrent input A
df_inputA <- matrix(c("-", "E"), 
                   ncol = 2, 
                   byrow = TRUE)
levins_concurrent(matrice, DF = df_inputA, RM = "uniform", INT_MIN = NA, INT_MAX = NA, NT = 1000, fname = NA)

# levins_concurrent input B
df_inputB <- matrix(c("+", "G", 
                     "-", "P", "-", "IB"), 
                   ncol = 2, 
                   byrow = TRUE)
levins_concurrent(matrice, DF = df_inputB, RM = "uniform", INT_MIN = NA, INT_MAX = NA, NT = 1000, fname = NA)

# levins_concurrent input C
df_inputC <- matrix(c("+", "IT", 
                     "+", "CB"), 
                   ncol = 2, 
                   byrow = TRUE)
levins_concurrent(matrice, DF = df_inputC, RM = "uniform", INT_MIN = NA, INT_MAX = NA, NT = 1000, fname = NA)

# levins_concurrent input A and input B
df_inputAB <- matrix(c("-", "E", "+", "G", 
                     "-", "P", "-", "IB"), 
                    ncol = 2, 
                    byrow = TRUE)
levins_concurrent(matrice, DF = df_inputAB, RM = "uniform", INT_MIN = NA, INT_MAX = NA, NT = 1000, fname = NA)

# levins_concurrent input A and input C
df_inputAC <- matrix(c("-", "E", "+", "IT", 
                       "+", "CB"), 
                     ncol = 2, 
                     byrow = TRUE)
levins_concurrent(matrice, DF = df_inputAC, RM = "uniform", INT_MIN = NA, INT_MAX = NA, NT = 1000, fname = NA)

# levins_concurrent input B and input C
df_inputBC <- matrix(c("+", "G", 
                      "-", "P", "-", "IB", "+", "IT", 
                      "+", "CB"), 
                    ncol = 2, 
                    byrow = TRUE)
levins_concurrent(matrice, DF = df_inputBC, RM = "uniform", INT_MIN = NA, INT_MAX = NA, NT = 1000, fname = NA)

# Plot of the data
data<-read.table("DataRpercentages.csv",h=T,sep=",")
data
# Calculate relative percentage increase/decrease compared to the first year
data_percentage <- data %>%
  group_by(Variable) %>%
  arrange(Year) %>%
  mutate(Z_Score = (Value - mean(Value, na.rm = TRUE)) / sd(Value, na.rm = TRUE)) %>%
  ungroup()
data_percentage
ggplot(data_percentage, aes(x = Year, y = Z_Score, color = Variable, group = Variable)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2) + 
  scale_color_brewer(palette = "Dark2") +
  scale_x_continuous(breaks = unique(data_percentage$Year)) +
  labs(
    title = "Relative Change of Variables Over Time",
    x = "Year",
    y = "Relative Change from Baseline (%)",
    color = "Variable"
  ) +
  theme_minimal()
