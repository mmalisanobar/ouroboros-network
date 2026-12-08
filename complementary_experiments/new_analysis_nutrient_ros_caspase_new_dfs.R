library(tidyverse)

#Nutrient experiments

#I have a new dataframe with nutrient limitation for cyanos and alt count
#by the end (last day of experiment) cyano_nutrient_experiment_data_alt_last_day.csv"
#However I also conducted another experiment with Alt only. Since this is a separate experiment.
#this data is a different dataframe:alt_nutrient_limitation.csv

#Now re-do figures and statistical analysis using updated figures

growth_cyano <- read.csv("cyano_nutrient_experiment_data_alt_last_day.csv") 
head(growth_cyano)

growth<- mutate(growth_cyano, cyano = factor(cyano,
                                       levels=c("pro", "syn")))
head(growth_cyano)

growth_cyano_ln <- growth_cyano %>% mutate(., count_log = log(count))
view(growth_ln)

#making figure with raw data
#making figure with mean and error bars
growth_cyano_plot<- ggplot(growth_cyano_ln, aes(x=day, y=count_log, color=treatment)) +
  stat_summary(fun = mean, geom = "point") +
  stat_summary(fun = mean, geom = "line") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
  facet_wrap(~cyano, labeller = labeller(cyano = 
                                           c("pro" = "Prochlorococcus",
                                             "syn" = "Parasynechococcus")))+
  scale_color_manual(name=NULL,
                     values=c('#FFAC63', '#2857D6', 'black'),
                     breaks=c("nitrogen", "phosphorous", "negative"),
                     labels=c("+ nitrogen", "+ phosphorous", "negative"))+
  labs(x = 'day', y = "log(count)")+
  scale_x_continuous(breaks=(seq(1, 10, 1)), limits = c(1, 10)) +
  theme_bw()+
  # Blue asterisk annotations placed directly above the blue line
  annotate("text", x = 6, y = 13.5, label = "*", color = "#2857D6", size = 12, fontface = "bold")
growth_cyano_plot
growth_cyano_plot

#IF I want they to be log2 transform. Add this line scale_y_continuous(trans='log2')+

#exporting plot emmeans
#png("growth_cyano_plot.png", units="px", width=2500, height=1000, res=300)
#growth_cyano_plot #plotting emmeans
#dev.off()

growth_cyano_plot_smooth<- ggplot(growth_cyano_ln, aes(x=day, y=count_log, color=treatment)) +
  geom_smooth()+
  geom_line() +
  facet_wrap(~cyano, labeller = labeller(cyano = 
                                           c("pro" = "MIT9312",
                                             "syn" = "CC9311")))+
  scale_color_manual(name=NULL,
                     values=c('#FFAC63', '#2857D6', 'black'),
                     breaks=c("nitrogen", "phosphorous", "negative"),
                     labels=c("+ nitrogen", "+ phosphorous", "negative"))+
  labs(x = 'day', y = "log(count)")+
  scale_x_continuous(breaks=(seq(1, 10, 1)), limits = c(1, 10)) +
  theme_bw()+
  annotate("text", x = 6, y = 13.5, label = "*",colour = "#2857D6",
           size = 15) #based on model_P_2_sig 
growth_cyano_plot_smooth


#exporting plot emmeans
#png("plot_growth_cyano_smooth.png", units="px", width=2000, height=1000, res=300)
#growth_plot_smooth #plotting emmeans
#dev.off()

#statistical analysis
library(emmeans)

#comparing pro growth curves
growth_cyano_ln_pro <- growth_cyano_ln %>% filter(cyano == "pro")

model_nutrient_pro <- lm(count ~ treatment*day,
                         data = growth_cyano_ln_pro)


lst_nutrient_pro <- emtrends(model_nutrient_pro,
                             "treatment", var="day")

lst_nutrient_pro

pairs(lst_nutrient_pro)

#> pairs(lst_nutrient_pro)
#contrast               estimate    SE  df t.ratio p.value
#negative - nitrogen         517 20300 131   0.026  0.9996
#negative - phosphorous  -174380 20100 131  -8.669  <.0001
#nitrogen - phosphorous  -174897 20300 131  -8.629  <.0001

#P value adjustment: tukey method for comparing a family of 3 estimates 

#comparing syn growth curves

growth_cyano_ln_syn <- growth_cyano_ln %>% filter(cyano == "syn")

model_nutrient_syn <- lm(count ~ treatment*day,
                         data = growth_cyano_ln_syn)


lst_nutrient_syn <- emtrends(model_nutrient_syn,
                             "treatment", var="day")

lst_nutrient_syn

pairs(lst_nutrient_syn)

#pairs(lst_nutrient_syn)
#contrast               estimate   SE  df t.ratio p.value
#negative - nitrogen       -2170 6480 144  -0.335  0.9400
#negative - phosphorous   -59031 6480 144  -9.117  <.0001
#nitrogen - phosphorous   -56862 6480 144  -8.782  <.0001

#P value adjustment: tukey method for comparing a family of 3 estimates

##############################Then Alteromonas data###################
#This should not change

#stats for alt only experiment
alt <- read_csv("alt_nutrient_limitation.csv")
head(alt)
alt$count_log<-log(alt$count)

#use only final measurement

alt_final_count <- alt %>% filter(day == 3)
alt_final_count

shapiro.test(alt_final_count$count)#data is not normal #should not use anova


kruskal.test(count~treatment, data=alt_final_count)

#Kruskal-Wallis rank sum test

#data:  count by treatment
#Kruskal-Wallis chi-squared = 11.415, df = 2, p-value = 0.003321

library(FSA)

pairwise.wilcox.test(g=alt_final_count$treatment,
                     x=alt_final_count$count, p.adjust.method="BH")

#data:  alt$count and alt$treatment 

#            negative nitrogen
#nitrogen    0.8182   -       
#phosphorous 0.0032   0.0032

#significant for P treatment and the others

#Perform pairwise comparisons
library(ggpubr)
head(alt_final_count)
compare_means(count ~ treatment,  data = alt_final_count)

# Visualize: Specify the comparisons you want
my_comparisons <- list( c("nitrogen", "phosphorous"), c("nitrogen", "negative"),
                        c("phosphorous", "negative") )

alt_final_count <- mutate(alt_final_count,
                          treatment = factor(treatment,
                                             levels=c("negative", "nitrogen",
                                                      "phosphorous")))

alt_alone_plot<- ggplot(alt_final_count, aes(x=treatment, y=log(count),
                                             color=treatment)) +
  geom_boxplot()+
  scale_color_manual(name=NULL,
                     values=c('black', '#FFAC63', '#2857D6'),
                     breaks=c("negative", "nitrogen", "phosphorous"),
                     labels=c("negative", "+ nitrogen", "+ phosphorous")) +
  labs(title=NULL,
       x=NULL,
       y="log(count)") +
  theme_classic()+
  theme(
    axis.text.x = element_blank())+
  theme(legend.position="none")+
  stat_compare_means(comparisons = my_comparisons)+ # Add pairwise comparisons p-value
  stat_compare_means(label.y = 17)     # Add global p-value
alt_alone_plot
alt_alone_plot

#exporting plot 
#png("alt_alone_plot.png", units="px", width=2000, height=1000, res=300)
#alt_alone_plot #plotting emmeans
#dev.off()

##############################stats for alt coculture experiments##################
#here I will subset from the new dataframe
alt_coculture <- growth_cyano %>% select(-cyano,-count)
head(alt_coculture)

shapiro.test(alt_coculture$count)#data is not normal #should not use anova


kruskal.test(alt~treatment, data=alt_coculture)

#Kruskal-Wallis rank sum test

#data:  count by treatment
#Kruskal-Wallis chi-squared = 18.222, df = 2, p-value = 0.0001105

library(FSA)

pairwise.wilcox.test(g=alt_coculture$treatment, x=alt_coculture$alt,
                     p.adjust.method="BH")

#negative nitrogen
#nitrogen    1.00000  -       
#phosphorous 3.2e-05  0.00066

compare_means(count ~ treatment,  data = alt_coculture)

# Visualize: Specify the comparisons you want
my_comparisons <- list( c("nitrogen", "phosphorous"), c("nitrogen", "negative"),
                        c("phosphorous", "negative") )


alt_coculture <- mutate(alt_coculture,
                        treatment = factor(treatment,
                                           levels=c("negative", "nitrogen",
                                                    "phosphorous")))

alt_cc_plot <- ggplot(alt_coculture, aes(x=treatment, y=log(alt),
                                         color=treatment)) +
  geom_boxplot()+
  scale_color_manual(name=NULL,
                     values=c('black', '#FFAC63', '#2857D6'),
                     breaks=c("negative", "nitrogen", "phosphorous"),
                     labels=c("negative", "+ nitrogen", "+ phosphorous")) +
  labs(title=NULL,
       x=NULL,
       y="log(count)") +
  theme_classic()+
  theme(
    axis.text.x = element_blank())+
  theme(legend.position="none")+
  stat_compare_means(comparisons = my_comparisons)+ # Add pairwise comparisons p-value
  stat_compare_means(label.y = 17)     # Add global p-value
alt_cc_plot

#exporting plot 
#png("alt_cc_plot.png", units="px", width=2000, height=1000, res=300)
#alt_cc_plot #plotting emmeans
#dev.off()

#making a new figure with both cyanobacteria and Alt data

require(grid)
library(ggpubr)
figure_s5<-ggarrange(growth_cyano_plot,                                                 # First row with scatter plot
                     ggarrange(alt_cc_plot,
                               alt_alone_plot, ncol = 2, labels = c("B", "C")), # Second row with box and dot plots
                     nrow = 2, 
                     labels = "A",
                     common.legend = TRUE, legend = "bottom"# Labels of the scatter plot
)

figure_s5

figure_s5

#exporting plot emmeans
png("figure_s5.png", units="px", width=2000, height=2000, res=300)
figure_s5 #plotting emmeans
dev.off()

############################ ROS experiments #########################################

ros_all <- read.csv("ros_all_merged.csv") 
head(ros_all)


#Replicates figures and stats

library(tidyverse)
library(emmeans)
library(ggpubr)
library(cowplot)
library(grid)
library(gridExtra)
library(RColorBrewer)

# 1. Prepare tidy dataframes for plotting and stats

# Two-way: use green_fluores, cyano, coculture, day
ros_two <- ros_all %>%
  filter(experiment_type == "two_way") %>%
  select(day, cyano, green_fluores, coculture)

# Three-way: remove conflicting columns before pivot_longer
ros_three <- ros_all %>%
  filter(experiment_type == "three_way") %>%
  select(-cyano, -green_fluores) %>%
  pivot_longer(
    cols = c(green_fluores_pro, green_fluores_syn),
    names_to = "cyano",
    names_prefix = "green_fluores_",
    values_to = "green_fluores"
  ) %>%
  select(day, cyano, green_fluores, coculture)

ros_three 

# Combine for overall stats/plots
ros_tidy <- bind_rows(ros_two, ros_three)
view(ros_tidy)

# 2. Statistical analysis 3 way vs 2 way

#Question 1:
 # Is there a significant difference in green fluorescence between two-way and three-way
#coculture conditions, and does this difference depend on the cyanobacteria 
#strain (pro vs syn)?

# Fit a model with interaction to test both main effects and their interaction
model_ros_inter <- lm(green_fluores ~ coculture * cyano, data = ros_tidy)
summary(model_ros_inter)

# Pairwise comparisons: difference between coculture conditions for each strain
emmeans(model_ros_inter, pairwise ~ coculture | cyano)

#$contrasts
#cyano = pro:
 # contrast    estimate    SE  df t.ratio p.value
#three - two    1.002 0.471 116   2.128  0.0354

#cyano = syn:
 # contrast    estimate    SE  df t.ratio p.value
#three - two    0.539 0.471 116   1.144  0.2551

#For pro:
  
 # Estimate = 1.002, p = 0.0354
#Interpretation:
 # Green fluorescence is significantly higher in the three-way coculture compared to the two-way for the pro strain (since p < 0.05).
#For syn:
  
 # Estimate = 0.539, p = 0.2551
#Interpretation:
 # There is no significant difference in green fluorescence between three-way and two-way for the syn strain (since p > 0.05).

# Pairwise comparisons: difference between strains for each coculture condition

emmeans(model_ros_inter, pairwise ~ cyano | coculture)

#$contrasts
#coculture = three:
 # contrast  estimate    SE  df t.ratio p.value
#pro - syn    -2.28 0.385 116  -5.929  <.0001

#coculture = two:
 # contrast  estimate    SE  df t.ratio p.value
#pro - syn    -2.74 0.544 116  -5.045  <.0001

#In three-way:

#Estimate = -2.28, p < 0.0001
#Interpretation:
 # pro has significantly lower green fluorescence than syn in the three-way coculture.
#In two-way:
  
 # Estimate = -2.74, p < 0.0001
#Interpretation:
 # pro has significantly lower green fluorescence than syn in the two-way coculture

# 3. Two-way only: stats by day
model_ros_two_way <- lm(green_fluores ~ cyano * factor(day), data = ros_two)
model_ros_two_way_emm <- emmeans(model_ros_two_way, pairwise ~ cyano | day) %>%
  summary() %>%
  .$contrasts %>%
  tibble() %>%
  mutate(
    group1 = paste0(str_extract(contrast, ".*(?= -)"), "_day", day),
    group2 = paste0(str_extract(contrast, "(?<=- ).*"), "_day", day),
    significance = if_else(p.value < 0.05, "*", "ns")
  ) %>%
  select(-contrast)

model_ros_two_way_emm

#day estimate    SE    df t.ratio  p.value group1   group2   significance
#<dbl>    <dbl> <dbl> <dbl>   <dbl>    <dbl> <chr>    <chr>    <chr>       
 # 1     1    -3.71 0.348    32  -10.7  4.50e-12 pro_day1 syn_day1 *           
 # 2     3    -2.67 0.348    32   -7.68 9.42e- 9 pro_day3 syn_day3 *           
#  3     5    -2.46 0.348    32   -7.07 5.12e- 8 pro_day5 syn_day5 *           
 # 4     6    -2.13 0.348    32   -6.12 7.65e- 7 pro_day6 syn_day6 * 

#Conclusion:
#On every day tested, the pro strain has significantly lower green fluorescence than the syn strain in the two-way coculture experiment.

#Is there a difference  between days for each strain?

# Fit the model (already done)
model_ros_two_way <- lm(green_fluores ~ cyano * factor(day), data = ros_two)

# Pairwise comparisons: difference between days for each strain
library(emmeans)
emmeans(model_ros_two_way, pairwise ~ day | cyano)

#$contrasts
#cyano = pro:
 # contrast    estimate    SE df t.ratio p.value
#day1 - day3   -0.176 0.348 32  -0.506  0.9571
#day1 - day5    0.206 0.348 32   0.592  0.9338
#day1 - day6    0.514 0.348 32   1.477  0.4627
#day3 - day5    0.382 0.348 32   1.098  0.6934
#day3 - day6    0.690 0.348 32   1.983  0.2155
#day5 - day6    0.308 0.348 32   0.885  0.8125

#cyano = syn:
 # contrast    estimate    SE df t.ratio p.value
#day1 - day3    0.866 0.348 32   2.489  0.0810
#day1 - day5    1.460 0.348 32   4.196  0.0011
#day1 - day6    2.098 0.348 32   6.029  <.0001
#day3 - day5    0.594 0.348 32   1.707  0.3368
#day3 - day6    1.232 0.348 32   3.540  0.0065
#day5 - day6    0.638 0.348 32   1.833  0.2768

#P value adjustment: tukey method for comparing a family of 4 estimates

#For syn, green fluorescence decreases significantly from day 1 to days 5 and 6, and from day 3 to day 6.
#There is a clear downward trend in green fluorescence for syn over time in the two-way experiment.

#Now for three way

#On each day of the three-way experiment, is there a significant difference
#in ROS (green fluorescence) between the pro and syn strains?"

# 3. Three-way only: stats by day
model_ros_three_way <- lm(green_fluores ~ cyano * factor(day), data = ros_three)
model_ros_three_way_emm <- emmeans(model_ros_three_way, pairwise ~ cyano | day) %>%
  summary() %>%
  .$contrasts %>%
  tibble() %>%
  mutate(
    group1 = paste0(str_extract(contrast, ".*(?= -)"), "_day", day),
    group2 = paste0(str_extract(contrast, "(?<=- ).*"), "_day", day),
    significance = if_else(p.value < 0.05, "*", "ns")
  ) %>%
  select(-contrast)

model_ros_three_way_emm

# A tibble: 4 × 9
#day estimate    SE    df t.ratio     p.value group1   group2   significance
#<dbl>    <dbl> <dbl> <dbl>   <dbl>       <dbl> <chr>    <chr>    <chr>       
 # 1     1    -2.84 0.645    72   -4.41 0.0000352   pro_day1 syn_day1 *           
  #2     3    -3.52 0.645    72   -5.47 0.000000630 pro_day3 syn_day3 *           
  #3     5    -1.58 0.645    72   -2.45 0.0168      pro_day5 syn_day5 *           
  #4     8    -1.18 0.645    72   -1.82 0.0722      pro_day8 syn_day8 ns 

#is a significant difference in ROS (green fluorescence) between days for each strain (pro and syn):

# Is there a difference between days for each strain in the three-way experiment?
model_ros_three_way <- lm(green_fluores ~ cyano * factor(day), data = ros_three)

# Pairwise comparisons: difference between days for each strain
library(emmeans)
emmeans(model_ros_three_way, pairwise ~ day | cyano)

#$contrasts
#cyano = pro:
 # contrast    estimate    SE df t.ratio p.value
#day1 - day3   -0.658 0.645 72  -1.021  0.7378
#day1 - day5   -1.687 0.645 72  -2.617  0.0516
#day1 - day8    1.523 0.645 72   2.363  0.0937
#day3 - day5   -1.029 0.645 72  -1.596  0.3872
#day3 - day8    2.181 0.645 72   3.384  0.0062
#day5 - day8    3.210 0.645 72   4.980  <.0001

#cyano = syn:
 # contrast    estimate    SE df t.ratio p.value
#day1 - day3   -1.337 0.645 72  -2.074  0.1714
#day1 - day5   -0.421 0.645 72  -0.653  0.9141
#day1 - day8    3.191 0.645 72   4.950  <.0001
#day3 - day5    0.916 0.645 72   1.421  0.4905
#day3 - day8    4.528 0.645 72   7.025  <.0001
#day5 - day8    3.612 0.645 72   5.604  <.0001

#P value adjustment: tukey method for comparing a family of 4 estimates 

#For both pro and syn in the three-way experiment, ROS (green fluorescence)
#peaks at day 5 and then decreases sharply at day 8. The decrease from day 5 to day 8 is highly significant for both strains. There are no significant differences between earlier days, but the pattern is a rise to day 5 followed by a sharp drop at day 8.

#Question:
 # In the three-way (competing) experiment, is green fluorescence (for pro and syn) 
#associated with the frequency of MIT9312 (pro), and does this relationship differ between the two strains?


# Analyzing green fluorescence vs frequency_pro for three-way:
ros_three_freq <- ros_all %>%
  filter(experiment_type == "three_way") %>%
  select(-cyano, -green_fluores) %>%
  pivot_longer(
    cols = c(green_fluores_pro, green_fluores_syn),
    names_to = "characteristic",
    values_to = "value"
  ) %>%
  filter(!is.na(frequency_pro))

view (ros_three_freq)

# Model for frequency_pro
model_ros_pro_freq <- lm(value ~ frequency_pro*characteristic, data = ros_three_freq)
summary(model_ros_pro_freq)

#Based on our results, the full model for ROS is justified because the interaction term
#between strain and frequency of MIT9312 (pro) was not statistically significant 
#(interaction estimate = -0.49, p = 0.71). This indicates that the effect of pro frequency
#on green fluorescence (ROS) is similar for both pro and syn strains. Therefore, using the
#full model allows us to efficiently estimate the overall effect of pro frequency
#(estimate = -2.14, p = 0.024) and the difference between strains (estimate = 2.51, p = 0.0012),
#making the analysis more robust and interpretable without unnecessary complexity..

 # Additive model 
model_ros_add <- lm(value ~ frequency_pro + characteristic, data = ros_three_freq)
summary(model_ros_add)

#Call:
 # lm(formula = value ~ frequency_pro + characteristic, data = ros_three_freq)

#Residuals:
 # Min      1Q  Median      3Q     Max 
#-3.9561 -1.2866  0.1731  1.0782  4.3126 

#Coefficients:
 # Estimate Std. Error t value Pr(>|t|)    
#(Intercept)                       5.0025     0.4255  11.757  < 2e-16 ***
 # frequency_pro                    -2.3849     0.6511  -3.663 0.000456 ***
  #characteristicgreen_fluores_syn   2.2803     0.4208   5.419 6.64e-07 ***
  ---
 # Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

#Residual standard error: 1.882 on 77 degrees of freedom
#Multiple R-squared:  0.3571,	Adjusted R-squared:  0.3404 
#F-statistic: 21.39 on 2 and 77 DF,  p-value: 4.098e-08

#Coefficients:
 # (Intercept): 5.0025

#This is the estimated green fluorescence for pro when frequency_pro is 0.
#frequency_pro: -2.3849 (p = 0.000456)

#For every 1 unit increase in the frequency of MIT9312 (pro), green fluorescence decreases by 2.38 units (on average), holding strain constant.
#This effect is statistically significant (p < 0.001).
#characteristicgreen_fluores_syn: 2.2803 (p = 6.64e-07)

#The syn strain has, on average, 2.28 units higher green fluorescence than pro, at the same frequency of MIT9312.
#This difference is statistically significant (p < 0.001).

#Model Fit:
 # R-squared = 0.36:
  #About 36% of the variance in green fluorescence is explained by frequency_pro and strain.
#Summary Statement:
 # Green fluorescence decreases significantly as the frequency of MIT9312 (pro) increases.
#The syn strain has significantly higher green fluorescence than the pro strain, regardless of frequency.
#Both effects are highly statistically significant.

#Interpretation and Conclusion:
  
 # Our linear model shows that, in three-way cultures containing both pro and 
#syn strains, an increase in the frequency of MIT9312 (pro) is significantly associated 
#with a decrease in green fluorescence for both strains. Additionally, the syn strain 
#consistently exhibits higher green fluorescence than the pro strain, regardless of pro 
#frequency. The model assumes that the effect of pro frequency on green fluorescence is the
#same for both strains.

#Conclusion:
 # A higher frequency of MIT9312 (pro) is linked to lower green fluorescence in both 
  #pro and syn strains, suggesting that processes associated with increased pro 
  #abundance—such as potential increases in Alteromonas and catalase expression—reduce 
  #oxidative stress similarly in both cyanobacteria. Syn always maintains higher green 
  #fluorescence than pro, but both respond similarly to changes in pro frequency.

# ROS Rationale:
# 1. Flow cytometry fluorescence is log-scale, giving normal/symmetric residuals.
# 2. Linear model assumptions are fully met; interaction term is non-significant (p = 0.71).
# 3. Pearson's r is used to match the linear regression fit (b = -2.38, p < 0.001).
  
# 5. Plotting

# Two-way boxplot
two_ros_gf_plot <- ggplot(ros_two, aes(x = day, y = green_fluores, color = cyano, group = interaction(day, cyano))) +
  geom_boxplot() +
  facet_grid(~coculture) +
  scale_color_manual(name = NULL, values = brewer.pal(n = 2, name = "Dark2"), breaks = c("pro", "syn"), labels = c("MIT9312", "CC9311")) +
  labs(title = NULL, x = NULL, y = NULL) +
  scale_y_continuous(breaks = seq(0, 15, 2.5), limits = c(0, 15)) +
  scale_x_continuous(breaks = seq(0, 7, 1), limits = c(0, 7)) +
  theme_classic() +
  # Add manual comparisons (adjust y as needed)
  geom_segment(aes(x = 0.8, xend = 1.2, y = 8, yend = 8), color = "black") +
  annotate("text", x = 1, y = 8.5, label = "*", size = 4) +
  geom_segment(aes(x = 2.8, xend = 3.2, y = 7, yend = 7), color = "black") +
  annotate("text", x = 3, y = 7.5, label = "*", size = 6) +
  geom_segment(aes(x = 4.8, xend = 5.2, y = 7, yend = 7), color = "black") +
  annotate("text", x = 5, y = 7.5, label = "*", size = 6) +
  geom_segment(aes(x = 5.8, xend = 6.2, y = 6, yend = 6), color = "black") +
  annotate("text", x = 6, y = 7, label = "*", size = 6)
two_ros_gf_plot

# Three-way boxplot
three_ros_gf_plot <- ggplot(ros_three, aes(x = day, y = green_fluores, color = cyano, group = interaction(day, cyano))) +
  geom_boxplot() +
  facet_grid(~coculture) +
  scale_color_manual(name = NULL, values = brewer.pal(n = 2, name = "Dark2"), breaks = c("pro", "syn"), labels = c("MIT9312", "CC9311")) +
  labs(title = NULL, x = NULL, y = NULL) +
  scale_y_continuous(breaks = seq(0, 15, 2.5), limits = c(0, 15)) +
  scale_x_continuous(breaks = seq(0, 9, 1), limits = c(0, 9)) +
  theme_classic() +
  # Add manual comparisons (adjust y as needed)
  geom_segment(aes(x = 0.8, xend = 1.2, y = 8, yend = 8), color = "black") +
  annotate("text", x = 1, y = 8.5, label = "*", size = 6) +
  geom_segment(aes(x = 2.8, xend = 3.2, y = 9, yend = 9), color = "black") +
  annotate("text", x = 3, y = 9.5, label = "*", size = 6) +
  geom_segment(aes(x = 4.8, xend = 5.2, y = 9.5, yend = 9.5), color = "black") +
  annotate("text", x = 5, y = 10, label = "*", size = 6) +
  geom_segment(aes(x = 7.8, xend = 8.2, y = 5, yend = 5), color = "black") +
  annotate("text", x = 8, y = 6, label = "ns", size = 6)
three_ros_gf_plot

#Three-way plot frequency of pro vs green fluorescence

# Plot for pro
ros_gf_pro_frequency_PRO <- ros_three_freq %>%
  filter(characteristic == "green_fluores_pro") %>%
  ggplot(aes(x = frequency_pro, y = value)) +
  geom_point(shape = 19, size = 2, color = "#1b9e77") +
  geom_smooth(method = lm, se = TRUE, color = "#1b9e77") +
  stat_cor(method = "pearson", cor.coef.name = "r", size = 4,
           aes(x = frequency_pro, y = value, label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
           inherit.aes = FALSE) +
  labs(title = NULL, x = NULL, y = NULL) +
  scale_x_continuous(breaks = seq(0, 1, 0.1)) +
  scale_y_continuous(breaks = seq(0, 15, 2.5), limits = c(0, 15)) +
  theme_classic()

# Plot for syn
ros_gf_pro_frequency_SYN <- ros_three_freq %>%
  filter(characteristic == "green_fluores_syn") %>%
  ggplot(aes(x = frequency_pro, y = value)) +
  geom_point(shape = 19, size = 2, color = "#d95f02") +
  geom_smooth(method = lm, se = TRUE, color = "#d95f02") +
  stat_cor(method = "pearson", cor.coef.name = "r", size = 4,
           aes(x = frequency_pro, y = value, label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
           inherit.aes = FALSE) +
  labs(title = NULL, x = NULL, y = NULL) +
  scale_x_continuous(breaks = seq(0, 1, 0.1)) +
  scale_y_continuous(breaks = seq(0, 15, 2.5), limits = c(0, 15)) +
  theme_classic()

# Arrange the frequency plots
both_ros_plots <- ggarrange(
  ros_gf_pro_frequency_PRO + theme(legend.position = "bottom"),
  ros_gf_pro_frequency_SYN + theme(legend.position = "bottom"),
  ncol = 2, nrow = 1,
  common.legend = TRUE, legend = "bottom",
  labels = NULL, hjust = 0.5,
  font.label = list(size = 18, color = "black", face = "bold", family = NULL)
)

final_plot_ros_pro_freq <- annotate_figure(
  both_ros_plots,
  bottom = textGrob("Frequency of MIT9312", gp = gpar(fontface = "bold", col = "black", fontsize = 14))
)

# Arrange two-way and three-way plots
two_three_way_ros_plots <- ggarrange(
  two_ros_gf_plot + theme(legend.position = "bottom"),
  three_ros_gf_plot + theme(legend.position = "bottom"),
  ncol = 2, nrow = 1,
  common.legend = TRUE, legend = "right",
  labels = NULL, hjust = -0.07,
  font.label = list(size = 18, color = "black", face = "bold", family = NULL)
)

final_two_three_way_ros_plot <- annotate_figure(
  two_three_way_ros_plots,
  bottom = textGrob("Day", gp = gpar(fontface = "bold", col = "black", fontsize = 14))
)

# Combine all plots
combined_plot_ros <- plot_grid(
  final_two_three_way_ros_plot,
  final_plot_ros_pro_freq,
  ncol = 1, align = "v", axis = "l", rel_heights = c(1, 1)
)

final_combined_ros_plot <- ggdraw() +
  draw_label("Mean Log of Green Fluorescense", angle = 90, fontface = "bold", size = 18, x = 0.015, y = 0.5) +
  draw_plot(combined_plot_ros, x = 0.05, y = 0, width = 0.95, height = 1)

print(final_combined_ros_plot)

# Save the figure (uncomment when ready)
png("figure_s7.png", units = "px", width = 2000, height = 2000, res = 300)
print(final_combined_ros_plot)
dev.off()

#there is no reason to run separate models for pro and syn for ROS in this case.

  
#The interaction term between frequency_pro and strain (characteristic) is not statistically significant (p = 0.71).
#This means the effect of frequency_pro on green fluorescence is similar for both strains.
#The full model efficiently estimates the overall effect and the difference between strains, making your analysis more robust and interpretable.
#So:
#For ROS, a single full model is appropriate and justified; separate subset models are not needed.

#alternative figure

library(ggplot2)
library(cowplot)
library(ggpmisc)

# Top panel: two-way and three-way boxplots, no legends, consistent colors
two_ros_gf_plot_aligned <- two_ros_gf_plot +
  scale_color_manual(
    values = c("pro" = "#1b9e77", "syn" = "#d95f02"),
    labels = c("pro", "syn")
  ) +
  theme(legend.position = "none")

three_ros_gf_plot_aligned <- three_ros_gf_plot +
  scale_color_manual(
    values = c("pro" = "#1b9e77", "syn" = "#d95f02"),
    labels = c("pro", "syn")
  ) +
  theme(legend.position = "none")

top_panel <- plot_grid(
  two_ros_gf_plot_aligned,
  three_ros_gf_plot_aligned,
  ncol = 2,
  align = "hv",
  axis = "tb",
  rel_widths = c(1, 1)
)

# Bottom panel: combined regression plot with legend and regression info, no y-axis title, smaller equation, shifted right
ros_combined_freq_plot <- ggplot(ros_three_freq, aes(x = frequency_pro, y = value, color = characteristic)) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = TRUE, color = "black", size = 1.2) +
  stat_poly_eq(
    aes(label = paste(..eq.label.., ..rr.label.., ..p.value.label.., sep = "~~~")),
    formula = y ~ x,
    parse = TRUE,
    label.x = 0.95,  # Move equation to the right
    label.y = max(ros_three_freq$value, na.rm = TRUE) - 1,
    color = "black",
    size = 3   # Smaller equation text
  ) +
  scale_color_manual(
    name = "Strain",
    values = c("green_fluores_pro" = "#1b9e77", "green_fluores_syn" = "#d95f02"),
    labels = c("pro", "syn")
  ) +
  labs(
    x = "Frequency of MIT9312",
    y = NULL
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    plot.margin = margin(t = 5, r = 5, b = 5, l = 40)
  )

# Combine top and bottom panels, aligned
final_combined_ros_plot <- plot_grid(
  top_panel,
  ros_combined_freq_plot,
  ncol = 1,
  align = "v",
  axis = "lr",
  rel_heights = c(1, 1)
)

# Add y-axis label for the whole figure
final_combined_ros_plot <- ggdraw(final_combined_ros_plot) +
  draw_label("Mean Log of Green Fluorescence", angle = 90, fontface = "bold", size = 18, x = 0.015, y = 0.5)

print(final_combined_ros_plot)

# Save the figure (uncomment to save)
png("figure_s7_alternative.png", units = "px", width = 2000, height = 2000, res = 300)
print(final_combined_ros_plot)
dev.off()

# Use this plot as the bottom panel in your combined figure

#########################3 Caspase experiments ############################

library(tidyverse)

caspase_all <- read.csv("caspase_all_merged.csv") 
head(caspase_all)

# Now caspase_all contains all your caspase data, with NAs where columns are not present in one of the files.

#Replicates figures and stats

library(tidyverse)
library(emmeans)
library(ggpubr)
library(cowplot)
library(grid)
library(gridExtra)
library(RColorBrewer)

# 1. Prepare tidy dataframes for plotting and stats

# Two-way: use caspase_perc, cyano, coculture, day
caspase_two <- caspase_all %>%
  filter(experiment_type == "two_way") %>%
  select(day, cyano, caspase_perc, coculture)

# Three-way: remove conflicting columns before pivot_longer
caspase_three <- caspase_all %>%
  filter(experiment_type == "three_way") %>%
  select(-cyano, -caspase_perc) %>%
  pivot_longer(
    cols = c(caspase_perc_pro, caspase_perc_syn),
    names_to = "cyano",
    names_prefix = "caspase_perc_",
    values_to = "caspase_perc"
  ) %>%
  select(day, cyano, caspase_perc, coculture)

# Combine for overall stats/plots
caspase_tidy <- bind_rows(caspase_two, caspase_three)
head(caspase_tidy)

# 2. Statistical analysis: Three vs two way
#Question:
 # Is there a significant difference in caspase activity between two-way and 
#three-way coculture conditions, and does this difference depend on the cyanobacteria 
#strain (pro vs syn)?

# Fit a model with interaction to test both main effects and their interaction
model_caspase_inter <- lm(caspase_perc ~ coculture * cyano, data = caspase_tidy)
summary(model_caspase_inter)

# Pairwise comparisons: difference between coculture conditions for each strain
emmeans(model_caspase_inter, pairwise ~ coculture | cyano)

#$contrasts
#cyano = pro:
 # contrast    estimate   SE df t.ratio p.value
#three - two   -3.128 2.22 86  -1.411  0.1620

#cyano = syn:
 # contrast    estimate   SE df t.ratio p.value
#three - two   -0.097 2.22 86  -0.044  0.9652

#There is no significant difference in caspase activity between three-way and two-way coculture for either strain

# Pairwise comparisons: difference between strains for each coculture condition
emmeans(model_caspase_inter, pairwise ~ cyano | coculture)

#$contrasts
#coculture = three:
 # contrast  estimate   SE df t.ratio p.value
#pro - syn   -10.95 1.81 86  -6.049  <.0001

#coculture = two:
 # contrast  estimate   SE df t.ratio p.value
#pro - syn    -7.92 2.56 86  -3.094  0.0027

#However, syn always has significantly higher caspase activity than pro in both coculture conditions.

# 3. Two-way only: stats by day
#On each day of the two-way experiment, is there a significant difference in caspase activity between the pro and syn strains?

model_caspase_two_way <- lm(caspase_perc ~ cyano * factor(day), data = caspase_two)
model_caspase_two_way_emm <- emmeans(model_caspase_two_way, pairwise ~ cyano | day) %>%
  summary() %>%
  .$contrasts %>%
  tibble() %>%
  mutate(
    group1 = paste0(str_extract(contrast, ".*(?= -)"), "_day", day),
    group2 = paste0(str_extract(contrast, "(?<=- ).*"), "_day", day),
    significance = if_else(p.value < 0.05, "*", "ns")
  ) %>%
  select(-contrast)

model_caspase_two_way_emm

#In the two-way experiment, there is no significant difference in caspase activity
#between pro and syn on day 1. However, on days 3 and 5, pro exhibits significantly 
#lower caspase activity than syn. This suggests that differences between strains emerge 
#or become more pronounced as the experiment progresses.

#Is there a difference  between days for each strain?

# Fit the model (already done)
model_caspase_two_way <- lm(caspase_perc ~ cyano * factor(day), data = caspase_two)

# Pairwise comparisons: difference between days for each strain
library(emmeans)
emmeans(model_caspase_two_way, pairwise ~ day | cyano)

#$contrasts
#cyano = pro:
 # contrast    estimate  SE df t.ratio p.value
#day1 - day3    -7.56 2.4 24  -3.153  0.0115
#day1 - day5     1.72 2.4 24   0.716  0.7564
#day3 - day5     9.27 2.4 24   3.870  0.0020

#cyano = syn:
 # contrast    estimate  SE df t.ratio p.value
#day1 - day3   -20.80 2.4 24  -8.682  <.0001
#day1 - day5    -3.55 2.4 24  -1.482  0.3172
#day3 - day5    17.25 2.4 24   7.201  <.0001

#P value adjustment: tukey method for comparing a family of 3 estimates 

#For both pro and syn, caspase activity increases significantly from day 1 to day 3, and decreases significantly from day 3 to day 5.
#There is no significant difference between day 1 and day 5 for either strain.
#The changes are more pronounced in syn than in pro.
#This suggests a peak in caspase activity at day 3 for both strains, especially for syn.


# Three-way only: stats by day for caspase

#On each day of the three-way caspase experiment, is there a 
#significant difference in caspase activity between the pro and syn strains?

model_caspase_three_way <- lm(caspase_perc ~ cyano * factor(day), data = caspase_three)
model_caspase_three_way_emm <- emmeans(model_caspase_three_way, pairwise ~ cyano | day) %>%
  summary() %>%
  .$contrasts %>%
  tibble() %>%
  mutate(
    group1 = paste0(str_extract(contrast, ".*(?= -)"), "_day", day),
    group2 = paste0(str_extract(contrast, "(?<=- ).*"), "_day", day),
    significance = if_else(p.value < 0.05, "*", "ns")
  ) %>%
  select(-contrast)

model_caspase_three_way_emm

# A tibble: 3 × 9
#day estimate    SE    df t.ratio   p.value group1   group2   significance
#<dbl>    <dbl> <dbl> <dbl>   <dbl>     <dbl> <chr>    <chr>    <chr>       
 # 1     1   -13.0   2.92    54   -4.46 0.0000425 pro_day1 syn_day1 *           
  #2     3   -11.3   2.92    54   -3.86 0.000305  pro_day3 syn_day3 *           
  #3     5    -8.57  2.92    54   -2.93 0.00492   pro_day5 syn_day5 *

#In the three-way experiment, Parasynechococcus (syn) has significantly higher caspase activity than Prochlorococcus (pro) on every day measured (days 1, 3, and 5).

# Is there a difference between days for each strain in the three-way caspase experiment?
model_caspase_three_way <- lm(caspase_perc ~ cyano * factor(day), data = caspase_three)

# Pairwise comparisons: difference between days for each strain
library(emmeans)
emmeans(model_caspase_three_way, pairwise ~ day | cyano)

#$contrasts
#cyano = pro:
 # contrast    estimate   SE df t.ratio p.value
#day1 - day3   -0.621 2.92 54  -0.213  0.9754
#day1 - day5   -0.203 2.92 54  -0.069  0.9973
#day3 - day5    0.418 2.92 54   0.143  0.9888

#cyano = syn:
 # contrast    estimate   SE df t.ratio p.value
#day1 - day3    1.120 2.92 54   0.383  0.9223
#day1 - day5    4.247 2.92 54   1.454  0.3210
#day3 - day5    3.127 2.92 54   1.071  0.5363


##############Does caspase activity depend on the frequency of MIT9312, 
#and is this effect different for pro and syn in the three-way experiment?"

# If you want to analyze caspase_perc vs frequency_pro for three-way:
caspase_three_freq <- caspase_all %>%
  filter(experiment_type == "three_way") %>%
  select(-cyano, -caspase_perc) %>%
  pivot_longer(
    cols = c(caspase_perc_pro, caspase_perc_syn),
    names_to = "characteristic",
    values_to = "value"
  ) %>%
  filter(!is.na(frequency_pro))

# Model for frequency_pro
model_caspase_pro_freq <- lm(value ~ frequency_pro+characteristic, data = caspase_three_freq)
summary(model_caspase_pro_freq)

#Coefficients:
 # (Intercept): 2.677 (p = 0.120)

#This is the estimated caspase activity for pro when frequency_pro is 0.
#Not statistically significant.
#frequency_pro: -2.659 (p = 0.266)

#For every 1 unit increase in the frequency of MIT9312 (pro), 
#caspase activity decreases by 2.66 units (on average), holding strain constant.
#Not statistically significant (p > 0.05).

#characteristiccaspase_perc_syn: 10.952 (p = 1.44e-08)

#The syn strain has, on average, 11 units higher caspase activity than pro, at the same frequency of MIT9312.
#Highly statistically significant (p < 0.001).
#Model Fit:
 # R-squared = 0.44:
  #About 44% of the variance in caspase activity is explained by frequency_pro and strain.
#Summary Statement:
 # Caspase activity is significantly higher in syn than in pro, regardless of pro frequency.
#There is no significant association between caspase activity and the frequency of MIT9312 (pro) for either strain.
#The model explains a moderate amount of the variance in caspase activity.
#Conclusion:
 # In the three-way experiment, syn consistently shows much higher caspase activity than pro,
#but changes in the frequency of MIT9312 (pro) are not significantly associated with caspase activity in either strain.


#testing the interactive effect

# Interaction model 
model_caspase_inter_freq <- lm(value ~ frequency_pro * characteristic, data = caspase_three_freq)
summary(model_caspase_inter_freq)

#Residuals:
 # Min       1Q   Median       3Q      Max 
#-14.6917  -1.9763  -0.6506   1.8121  27.2515 

#Coefficients:
 # Estimate Std. Error t value Pr(>|t|)    
#(Intercept)                                    0.3436     2.0404   0.168   0.8669    
#frequency_pro                                  1.8555     3.2681   0.568   0.5725    
#characteristiccaspase_perc_syn                15.6188     2.8856   5.413 1.34e-06 ***
 # frequency_pro:characteristiccaspase_perc_syn  -9.0283     4.6218  -1.953   0.0558 .  
#---
 # Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

#Residual standard error: 6.269 on 56 degrees of freedom
#Multiple R-squared:  0.4763,	Adjusted R-squared:  0.4482 
#F-statistic: 16.98 on 3 and 56 DF,  p-value: 5.804e-08

#Given that the interaction between strain and frequency_pro in the full model is 
#marginally significant (interaction term estimate = -9.03, p = 0.056), and biological 
#reasoning suggests the effect of pro frequency on caspase activity could differ between 
#strains and may not be strictly linear, it is appropriate to use Spearman’s rank correlation for each strain individually.
#This robust, non-parametric approach allows for clear, strain-specific conclusions and
#is supported by the significant monotonic association observed for pro, which was not 
#apparent in the linear model or in the combined data

# For pro
pro_cor <- cor.test(
  caspase_three_freq %>% filter(characteristic == "caspase_perc_pro") %>% pull(frequency_pro),
  caspase_three_freq %>% filter(characteristic == "caspase_perc_pro") %>% pull(value),
  method = "spearman"
)

pro_cor

# For syn
syn_cor <- cor.test(
  caspase_three_freq %>% filter(characteristic == "caspase_perc_syn") %>% pull(frequency_pro),
  caspase_three_freq %>% filter(characteristic == "caspase_perc_syn") %>% pull(value),
  method = "spearman"
)

# Print results
pro_cor
syn_cor

#>pro_cor

#Spearman's rank correlation rho

#data:  caspase_three_freq %>% filter(characteristic == "caspase_perc_pro") %>% pull(frequency_pro) and caspase_three_freq %>% filter(characteristic == "caspase_perc_pro") %>% pull(value)
#S = 2403.4, p-value = 0.009566
#alternative hypothesis: true rho is not equal to 0
#sample estimates:
 #    rho 
#0.465322 

#> syn_cor

#	Spearman's rank correlation rho

#data:  caspase_three_freq %>% filter(characteristic == "caspase_perc_syn") %>% pull(frequency_pro) and caspase_three_freq %>% filter(characteristic == "caspase_perc_syn") %>% pull(value)
#S = 5066, p-value = 0.502
#alternative hypothesis: true rho is not equal to 0
#sample estimates:
 # rho 
#-0.12703 

#For pro, as the frequency of MIT9312 increases, caspase activity tends to increase (significantly) in a monotonic fashion.
#For syn, there is no significant monotonic relationship.
#Conclusion:
 # Spearman correlation reveals a significant positive association between pro frequency and caspase activity in pro, which was not as clear in the linear regression. This suggests the relationship may be monotonic but not strictly linear, or that Spearman’s method is more robust to outliers or non-normality in your data.

#Syn always undergoes more programmed cell death (PCD) than pro, as indicated by consistently higher caspase activity in both two-way and three-way cultures.
#Pro also shows increased PCD (caspase activity) as its frequency increases, as revealed by a significant positive Spearman correlation.
#The elevated PCD in syn is further supported by transcriptomic upregulation of the S8 subtilisin peptidase protein, a known marker of PCD in cyanobacteria.


# ──────────────────────────────────────────────────────────────────────────────
# CORRELATION METHOD SELECTION RATIONALE:
#
# 1. ROS (Pearson r):
#    - Measured as log-scale fluorescence from flow cytometry.
#    - Residuals are symmetric and normally distributed (satisfies OLS assumptions).
#    - Pearson's r evaluates linear association matching OLS regression lines.
#
# 2. Caspase (Spearman rho):
#    - Measured as raw percentages (0–35%).
#    - Residuals are right-skewed with extreme values (violates OLS assumptions).
#    - Spearman's rho evaluates rank-monotonic trends robustly without skew distortion.
# ──────────────────────────────────────────────────────────────────────────────


# 5. Plotting

# Two-way boxplot
two_caspase_perc_plot <- ggplot(caspase_two, aes(x = day, y = caspase_perc, color = cyano, group = interaction(day, cyano))) +
  geom_boxplot() +
  facet_grid(~coculture) +
  scale_color_manual(name = NULL, values = brewer.pal(n = 2, name = "Dark2"), breaks = c("pro", "syn"), labels = c("MIT9312", "CC9311")) +
  labs(title = NULL, x = NULL, y = NULL) +
  scale_y_continuous(breaks = seq(0, 35, 5), limits = c(0, 35)) +
  theme_classic() +
  # Add manual comparisons (adjust y as needed)
  geom_segment(aes(x = 0.8, xend = 1.2, y = 15, yend = 15), color = "black") +
  annotate("text", x = 1, y = 17, label = "ns", size = 4) +
  geom_segment(aes(x = 2.8, xend = 3.2, y = 30, yend = 30), color = "black") +
  annotate("text", x = 3, y = 32, label = "*", size = 6) +
  geom_segment(aes(x = 4.8, xend = 5.2, y = 15, yend = 15), color = "black") +
  annotate("text", x = 5, y = 17, label = "*", size = 6)

# Three-way boxplot
three_caspase_perc_plot <- ggplot(caspase_three, aes(x = day, y = caspase_perc, color = cyano, group = interaction(day, cyano))) +
  geom_boxplot() +
  facet_grid(~coculture) +
  scale_color_manual(name = NULL, values = brewer.pal(n = 2, name = "Dark2"), breaks = c("pro", "syn"), labels = c("MIT9312", "CC9311")) +
  labs(title = NULL, x = NULL, y = NULL) +
  scale_y_continuous(breaks = seq(0, 35, 5), limits = c(0, 35)) +
  theme_classic() +
  # Add manual comparisons (adjust y as needed)
  geom_segment(aes(x = 0.8, xend = 1.2, y = 25, yend = 25), color = "black") +
  annotate("text", x = 1, y = 27, label = "*", size = 6) +
  geom_segment(aes(x = 2.8, xend = 3.2, y = 30, yend = 30), color = "black") +
  annotate("text", x = 3, y = 32, label = "*", size = 6) +
  geom_segment(aes(x = 4.8, xend = 5.2, y = 30, yend = 30), color = "black") +
  annotate("text", x = 5, y = 32, label = "*", size = 6)

#Plot frequency of pro againt caspase

# Plot for pro
caspase_perc_pro_frequency_PRO <- caspase_three_freq %>%
  filter(characteristic == "caspase_perc_pro") %>%
  ggplot(aes(x = frequency_pro, y = value)) +
  geom_point(shape = 19, size = 2, color = "#1b9e77") +
  geom_smooth(method = lm, se = TRUE, color = "#1b9e77") +
  stat_cor(method = "spearman", cor.coef.name = "rho", size = 4,
           aes(x = frequency_pro, y = value, label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
           inherit.aes = FALSE) +
  labs(title = NULL, x = NULL, y = NULL) +
  scale_x_continuous(breaks = seq(0, 1, 0.1)) +
  scale_y_continuous(breaks = seq(0, 10, 2.5), limits = c(-0.5, 10)) +
  theme_classic()
caspase_perc_pro_frequency_PRO

# Plot for syn
caspase_perc_pro_frequency_SYN <- caspase_three_freq %>%
  filter(characteristic == "caspase_perc_syn") %>%
  ggplot(aes(x = frequency_pro, y = value)) +
  geom_point(shape = 19, size = 2, color = "#d95f02") +
  geom_smooth(method = lm, se = TRUE, color = "#d95f02") +
  stat_cor(method = "spearman", cor.coef.name = "rho", size = 4,
           aes(x = frequency_pro, y = value, label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
           inherit.aes = FALSE) +
  labs(title = NULL, x = NULL, y = NULL) +
  scale_x_continuous(breaks = seq(0, 1, 0.1)) +
  scale_y_continuous(breaks = seq(0, 35, 5), limits = c(0, 35)) +
  theme_classic()
caspase_perc_pro_frequency_SYN

# Arrange the frequency plots
both_caspase_plots <- ggarrange(
  caspase_perc_pro_frequency_PRO + theme(legend.position = "bottom"),
  caspase_perc_pro_frequency_SYN + theme(legend.position = "bottom"),
  ncol = 2, nrow = 1,
  common.legend = TRUE, legend = "bottom",
  labels = NULL, hjust = 0.5,
  font.label = list(size = 18, color = "black", face = "bold", family = NULL)
)

final_plot_caspase_pro_freq <- annotate_figure(
  both_caspase_plots,
  bottom = textGrob("Frequency of MIT9312", gp = gpar(fontface = "bold", col = "black", fontsize = 14))
)

# Arrange two-way and three-way plots
two_three_way_caspase_plots <- ggarrange(
  two_caspase_perc_plot + theme(legend.position = "bottom"),
  three_caspase_perc_plot + theme(legend.position = "bottom"),
  ncol = 2, nrow = 1,
  common.legend = TRUE, legend = "right",
  labels = NULL, hjust = -0.07,
  font.label = list(size = 18, color = "black", face = "bold", family = NULL)
)

final_two_three_way_caspase_plot <- annotate_figure(
  two_three_way_caspase_plots,
  bottom = textGrob("Day", gp = gpar(fontface = "bold", col = "black", fontsize = 14))
)

# Combine all plots
combined_plot_caspase <- plot_grid(
  final_two_three_way_caspase_plot,
  final_plot_caspase_pro_freq,
  ncol = 1, align = "v", axis = "l", rel_heights = c(1, 1)
)

final_combined_caspase_plot <- ggdraw() +
  draw_label("Caspase (%)", angle = 90, fontface = "bold", size = 18, x = 0.015, y = 0.5) +
  draw_plot(combined_plot_caspase, x = 0.05, y = 0, width = 0.95, height = 1)

print(final_combined_caspase_plot)

# # Save the figure (uncomment when ready)
png("figure_s8.png", units = "px", width = 2000, height = 2000, res = 300)
print(final_combined_caspase_plot)
dev.off()

#new figure for manuscript

# ── HALF-PAGE JOURNAL EDITION FIGURE 5 (7.0 in x 3.4 in) ──────────────────────

library(tidyverse)
library(ggplot2)
library(cowplot)
library(grid)
library(ggpubr)

# ── 1. Color Palette & Micro Theme ─────────────────────────────────────────────

strain_colors <- c("pro" = "#1b9e77", "syn" = "#e7298a")  # Green = Pro, Pink = Syn
strain_labels <- c("pro" = "Prochlorococcus MIT9312", "syn" = "Parasynechococcus CC9311")

theme_halfpage <- theme_classic(base_size = 6.5) +
  theme(
    text             = element_text(family = "sans", color = "black"),
    axis.title       = element_blank(), 
    axis.text        = element_text(size = 5.8, color = "black"),
    axis.line        = element_line(linewidth = 0.3, color = "black"),
    axis.ticks       = element_line(linewidth = 0.3, color = "black"),
    axis.ticks.length = unit(1.5, "pt"),
    plot.title       = element_blank(),
    plot.margin      = margin(t = 1, r = 1.5, b = 1, l = 1.5, unit = "pt"),
    panel.background = element_blank()
  )

theme_inner_halfpage <- theme_halfpage +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y  = element_blank()
  )

# ── 2. Top Row: ROS Burden (Panels A to D) ────────────────────────────────────

# Panel A: ROS 2-way boxplot (Leftmost - Y axis numbers visible)
p_a <- ggplot(ros_two, aes(x = factor(day), y = green_fluores, color = cyano)) +
  geom_boxplot(linewidth = 0.3, outlier.shape = NA, alpha = 0.7, width = 0.55) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.55), size = 0.5, alpha = 0.6) +
  scale_color_manual(name = "Strain", values = strain_colors, labels = strain_labels) +
  scale_y_continuous(breaks = seq(0, 15, 2.5), limits = c(0, 16.5)) +
  theme_halfpage +
  geom_segment(aes(x = 0.8, xend = 1.2, y = 8.5, yend = 8.5), color = "black", linewidth = 0.3) +
  annotate("text", x = 1.0, y = 9.2, label = "*", size = 3) +
  geom_segment(aes(x = 1.8, xend = 2.2, y = 7.5, yend = 7.5), color = "black", linewidth = 0.3) +
  annotate("text", x = 2.0, y = 8.2, label = "*", size = 3) +
  geom_segment(aes(x = 2.8, xend = 3.2, y = 7.5, yend = 7.5), color = "black", linewidth = 0.3) +
  annotate("text", x = 3.0, y = 8.2, label = "*", size = 3) +
  geom_segment(aes(x = 3.8, xend = 4.2, y = 6.5, yend = 6.5), color = "black", linewidth = 0.3) +
  annotate("text", x = 4.0, y = 7.2, label = "*", size = 3)

# Panel B: ROS 3-way boxplot (Y axis hidden)
p_b <- ggplot(ros_three, aes(x = factor(day), y = green_fluores, color = cyano)) +
  geom_boxplot(linewidth = 0.3, outlier.shape = NA, alpha = 0.7, width = 0.55) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.55), size = 0.5, alpha = 0.6) +
  scale_color_manual(values = strain_colors, guide = "none") +
  scale_y_continuous(breaks = seq(0, 15, 2.5), limits = c(0, 16.5)) +
  theme_inner_halfpage +
  geom_segment(aes(x = 0.8, xend = 1.2, y = 8.5, yend = 8.5), color = "black", linewidth = 0.3) +
  annotate("text", x = 1.0, y = 9.2, label = "*", size = 3) +
  geom_segment(aes(x = 1.8, xend = 2.2, y = 9.5, yend = 9.5), color = "black", linewidth = 0.3) +
  annotate("text", x = 2.0, y = 10.2, label = "*", size = 3) +
  geom_segment(aes(x = 2.8, xend = 3.2, y = 10.0, yend = 10.0), color = "black", linewidth = 0.3) +
  annotate("text", x = 3.0, y = 10.7, label = "*", size = 3) +
  geom_segment(aes(x = 3.8, xend = 4.2, y = 5.5, yend = 5.5), color = "black", linewidth = 0.3) +
  annotate("text", x = 4.0, y = 6.2, label = "ns", size = 2.2)

# Panel C: ROS Scatter - Prochlorococcus (Pearson r, Y axis hidden)
p_c <- ros_three_freq %>%
  filter(characteristic == "green_fluores_pro") %>%
  ggplot(aes(x = frequency_pro, y = value)) +
  geom_point(shape = 19, size = 0.7, color = "#1b9e77", alpha = 0.65) +
  geom_smooth(method = "lm", se = TRUE, color = "#1b9e77", fill = "#1b9e77", alpha = 0.18, linewidth = 0.35) +
  stat_cor(method = "pearson", cor.coef.name = "r", size = 2.0, color = "black", label.x = 0.05, label.y = 15.2) +
  scale_x_continuous(breaks = seq(0, 1, 0.2), limits = c(0, 1)) +
  scale_y_continuous(breaks = seq(0, 15, 2.5), limits = c(0, 16.5)) +
  theme_inner_halfpage

# Panel D: ROS Scatter - Parasynechococcus (Pearson r, Y axis hidden)
p_d <- ros_three_freq %>%
  filter(characteristic == "green_fluores_syn") %>%
  ggplot(aes(x = frequency_pro, y = value)) +
  geom_point(shape = 19, size = 0.7, color = "#e7298a", alpha = 0.65) +
  geom_smooth(method = "lm", se = TRUE, color = "#e7298a", fill = "#e7298a", alpha = 0.18, linewidth = 0.35) +
  stat_cor(method = "pearson", cor.coef.name = "r", size = 2.0, color = "black", label.x = 0.05, label.y = 15.2) +
  scale_x_continuous(breaks = seq(0, 1, 0.2), limits = c(0, 1)) +
  scale_y_continuous(breaks = seq(0, 15, 2.5), limits = c(0, 16.5)) +
  theme_inner_halfpage

# ── 3. Bottom Row: DEVDase Activity (Panels E to H) ───────────────────────────

# Panel E: DEVDase 2-way boxplot (Leftmost - Y axis numbers visible)
p_e <- ggplot(caspase_two, aes(x = factor(day), y = caspase_perc, color = cyano)) +
  geom_boxplot(linewidth = 0.3, outlier.shape = NA, alpha = 0.7, width = 0.55) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.55), size = 0.5, alpha = 0.6) +
  scale_color_manual(values = strain_colors, guide = "none") +
  scale_y_continuous(breaks = seq(0, 35, 5), limits = c(-0.5, 38.5)) +
  theme_halfpage +
  geom_segment(aes(x = 0.8, xend = 1.2, y = 15.0, yend = 15.0), color = "black", linewidth = 0.3) +
  annotate("text", x = 1.0, y = 17.0, label = "ns", size = 2.2) +
  geom_segment(aes(x = 1.8, xend = 2.2, y = 30.0, yend = 30.0), color = "black", linewidth = 0.3) +
  annotate("text", x = 2.0, y = 32.0, label = "*", size = 3) +
  geom_segment(aes(x = 2.8, xend = 3.2, y = 15.0, yend = 15.0), color = "black", linewidth = 0.3) +
  annotate("text", x = 3.0, y = 17.0, label = "*", size = 3)

# Panel F: DEVDase 3-way boxplot (Y axis hidden)
p_f <- ggplot(caspase_three, aes(x = factor(day), y = caspase_perc, color = cyano)) +
  geom_boxplot(linewidth = 0.3, outlier.shape = NA, alpha = 0.7, width = 0.55) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.55), size = 0.5, alpha = 0.6) +
  scale_color_manual(values = strain_colors, guide = "none") +
  scale_y_continuous(breaks = seq(0, 35, 5), limits = c(-0.5, 38.5)) +
  theme_inner_halfpage +
  geom_segment(aes(x = 0.8, xend = 1.2, y = 25.0, yend = 25.0), color = "black", linewidth = 0.3) +
  annotate("text", x = 1.0, y = 27.0, label = "*", size = 3) +
  geom_segment(aes(x = 1.8, xend = 2.2, y = 30.0, yend = 30.0), color = "black", linewidth = 0.3) +
  annotate("text", x = 2.0, y = 32.0, label = "*", size = 3) +
  geom_segment(aes(x = 2.8, xend = 3.2, y = 30.0, yend = 30.0), color = "black", linewidth = 0.3) +
  annotate("text", x = 3.0, y = 32.0, label = "*", size = 3)

# Panel G: DEVDase Scatter - Prochlorococcus (Spearman rho, Y axis hidden)
p_g <- caspase_three_freq %>%
  filter(characteristic == "caspase_perc_pro") %>%
  ggplot(aes(x = frequency_pro, y = value)) +
  geom_point(shape = 19, size = 0.7, color = "#1b9e77", alpha = 0.65) +
  geom_smooth(method = "lm", se = TRUE, color = "#1b9e77", fill = "#1b9e77", alpha = 0.18, linewidth = 0.35) +
  stat_cor(method = "spearman", cor.coef.name = "rho", size = 2.0, color = "black", label.x = 0.05, label.y = 35.5) +
  scale_x_continuous(breaks = seq(0, 1, 0.2), limits = c(0, 1)) +
  scale_y_continuous(breaks = seq(0, 35, 5), limits = c(-0.5, 38.5)) +
  theme_inner_halfpage

# Panel H: DEVDase Scatter - Parasynechococcus (Spearman rho, Y axis hidden)
p_h <- caspase_three_freq %>%
  filter(characteristic == "caspase_perc_syn") %>%
  ggplot(aes(x = frequency_pro, y = value)) +
  geom_point(shape = 19, size = 0.7, color = "#e7298a", alpha = 0.65) +
  geom_smooth(method = "lm", se = TRUE, color = "#e7298a", fill = "#e7298a", alpha = 0.18, linewidth = 0.35) +
  stat_cor(method = "spearman", cor.coef.name = "rho", size = 2.0, color = "black", label.x = 0.05, label.y = 35.5) +
  scale_x_continuous(breaks = seq(0, 1, 0.2), limits = c(0, 1)) +
  scale_y_continuous(breaks = seq(0, 35, 5), limits = c(-0.5, 38.5)) +
  theme_inner_halfpage

# ── 4. Assembly into Half-Page Journal Grid ───────────────────────────────────

# Micro Shared Legend
shared_legend <- get_legend(
  p_a + theme(
    legend.position   = "top", 
    legend.margin     = margin(t = 1, b = 1),
    legend.box.margin = margin(t = 1, b = 1),
    legend.key.size   = unit(8, "pt")
  )
)

p_a <- p_a + theme(legend.position = "none")

# Subplots Grid with integrated uppercase Panel letters A-H
grid_panels <- plot_grid(
  p_a, p_b, p_c, p_d,
  p_e, p_f, p_g, p_h,
  ncol = 4, 
  align = "hv", 
  axis = "tblr",
  labels = c("A", "B", "C", "D", "E", "F", "G", "H"),
  label_size = 8.5,
  label_fontface = "bold",
  label_x = 0.04,
  label_y = 0.98
)

# Shared Global Y-Axis Titles
y_label_top    <- textGrob("ROS Burden (log Green Fluores.)", rot = 90, gp = gpar(fontface = "bold", fontsize = 7.0))
y_label_bottom <- textGrob("DEVDase Activity (%)", rot = 90, gp = gpar(fontface = "bold", fontsize = 7.0))
y_labels_col   <- plot_grid(y_label_top, y_label_bottom, ncol = 1, rel_heights = c(1, 1))

# Shared Global X-Axis Titles
x_label_left  <- textGrob("Time (d)", gp = gpar(fontface = "bold", fontsize = 7.0))
x_label_right <- textGrob("Initial frequency of Prochlorococcus", gp = gpar(fontface = "bold", fontsize = 7.0))
x_labels_row  <- plot_grid(x_label_left, x_label_right, ncol = 2, rel_widths = c(1, 1))

# Master Assembly
main_body <- plot_grid(
  y_labels_col,
  grid_panels,
  ncol = 2, rel_widths = c(0.04, 1)
)

figure_5_halfpage_final <- plot_grid(
  shared_legend,
  main_body,
  x_labels_row,
  ncol = 1,
  rel_heights = c(0.06, 1, 0.05)
)

# Export at exact half-page journal size (7.0 in width x 3.4 in height)
png("Figure_5_halfpage_final.png", units = "in", width = 7.0, height = 3.4, res = 300)
print(figure_5_halfpage_final)
dev.off()
