library(tidyverse)
library(readxl)
library(MASS)
library(emmeans)
library(rlang)

###########################################################################
#making the fitness plots for three-way co-cultures
#original growth data which was used to calculate three-way exponential GR
#can be found in the below tables:

#nutrient_experiment_competing_cultures for N:P experiments
#light_experiment_competing_cultures for light experiments
#temp_experiment_competing_cultures for temperature experiments
#evolved_competing_cultures for evolved cultures


gfc <- read.csv('Universal_data_competing_filled.csv',header=TRUE,stringsAsFactors=TRUE)

gfc <- mutate(gfc,
                             P_N_ratio = factor(P_N_ratio, levels=c("low", "regular", "high")),
                             light_condition = factor(light_condition, levels=c("low", "regular", "high")),
                             temperature_celsius = factor(temperature_celsius, levels=c("20", "22", "24","26"))
                             )

#For exponential vs. malthusian

gfc_e<-subset(gfc,r_squared_pro>=0.97&r_squared_syn>=0.97)

gfc_m<-subset(gfc,malthusian_syn<1.5&malthusian_pro<1.5&malthusian_syn>0.2&malthusian_pro>0.2)

#ancestral vs. evolved

gfc_ea<-subset(gfc_e,status=="ancestral")
competing_malthusian<-subset(gfc_m,status=="ancestral")

gfc_ea$fitness<-gfc_ea$exp_fitness
competing_malthusian$fitness<-competing_malthusian$malthusian_fitness
competing_malthusian$temperature<-competing_malthusian$temperature_celsius
competing_malthusian$light<-competing_malthusian$light_condition
competing_malthusian$frequency<-competing_malthusian$frequency_pro
competing_malthusian$phosphate<-competing_malthusian$P_N_ratio

gfc_ee<-subset(gfc_e,P_N_ratio=="regular"&light_condition=="regular"&temperature_celsius=="22")
gfc_me<-subset(gfc_m,P_N_ratio=="regular"&light_condition=="regular"&temperature_celsius=="22")

gfc_ee$fitness<-gfc_ee$exp_fitness
gfc_me$fitness<-gfc_me$malthusian_fitness

gfc_me $fitness<-gfc_me $malthusian_fitness
gfc_me $temperature<-gfc_me $temperature_celsius
gfc_me $light<-gfc_me $light_condition
gfc_me $frequency<-gfc_me $frequency_pro
gfc_me $phosphate<-gfc_me $P_N_ratio

#nutrient P_N ratios

#Subsetting to obtain just P_N data

gfc_ea_P <- gfc_ea %>%
  filter(!light_condition %in% c("high","low")) %>% 
  filter(!temperature_celsius %in% c("24","26","20"))

model_fitness_P <- lm(fitness ~ frequency_pro + P_N_ratio,data = gfc_ea_P)
shapiro.test(resid(model_fitness_P))
hist(resid(model_fitness_P))
plot(fitted(model_fitness_P),resid(model_fitness_P))

#Not normal; transforming

data.c<-gfc_ea_P
data.min<-min(data.c$fitness)*1.0001
data.c$fitness<-data.c$fitness-data.min
model<-lm(fitness~frequency_pro + P_N_ratio,data=data.c)

boxcox<-boxcox(model,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model_fitness_P <- lm(fitness^model.transform ~ frequency_pro + P_N_ratio,data = data.c)
shapiro.test(resid(model_fitness_P))
hist(resid(model_fitness_P))
plot(fitted(model_fitness_P),resid(model_fitness_P))

summary(model_fitness_P)

# # Call:
# lm(formula = fitness^model.transform ~ frequency_pro + P_N_ratio, 
    # data = data.c)

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -0.48561 -0.10919  0.00294  0.12651  0.44459 

# Coefficients:
                  # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)       0.818982   0.045831  17.870  < 2e-16 ***
# frequency_pro    -0.423755   0.062461  -6.784 4.58e-10 ***
# P_N_ratioregular  0.073631   0.040557   1.815   0.0719 .  
# P_N_ratiohigh     0.007125   0.045865   0.155   0.8768    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 0.1874 on 121 degrees of freedom
# Multiple R-squared:  0.2995,	Adjusted R-squared:  0.2821 
# F-statistic: 17.24 on 3 and 121 DF,  p-value: 2.186e-09

trend<-summary(emtrends(model_fitness_P,var="frequency_pro",predict=TRUE,~frequency_pro))

 # frequency_pro frequency_pro.trend     SE  df lower.CL upper.CL
         # 0.495              -0.424 0.0625 121   -0.547     -0.3

# Results are averaged over the levels of: P_N_ratio 
# Confidence level used: 0.95 

#Compile table with all the slope values

slope_archive<-data.frame(evolution="Ancestor",treatment="P",type="Exp",slope=as.numeric(trend[2]),lower.ci=as.numeric(trend[5]),upper.ci=as.numeric(trend[6]))

#First I have to obtain the coefficients to plot my regressions and equilibrium frequencies

model_fitness_P_i <- lm(fitness ~ frequency_pro * P_N_ratio,data = gfc_ea_P)

slopes_mu_p<-summary(emtrends(model_fitness_P_i,pairwise~P_N_ratio,var="frequency_pro"))$emtrends[,2]
intercepts_mu_p<-summary(emmeans(model_fitness_P_i,pairwise~frequency_pro*P_N_ratio,at=list(frequency_pro=0)))$emmeans[,3]
eqfreq_mu_p<--intercepts_mu_p/slopes_mu_p

#Function for making graphs; var must be a string

compete_graph_mu<-function(df,var,colors,slopes,intercepts,eqfreqs,breaks,labels) {
	color_sym<-sym(var)
	ggplot(df, aes(x=frequency_pro, y=fitness, color=!!color_sym)) +
	  geom_point(shape=19, size=2) +
	  geom_abline(slope=slopes, intercept=intercepts, color=colors,linewidth=1)+
	  geom_vline(xintercept = eqfreqs, linetype="dotted", color = colors, linewidth=1.3)+
	  geom_hline(yintercept = 0)+
	  scale_color_manual(name=NULL, values=colors, breaks=breaks,labels=labels) +
	  scale_x_continuous(breaks=(seq(0, 1, 0.2)), limits = c(-.1, 1.1)) +
	  scale_y_continuous(breaks=(seq(-1.4, 1.4, 0.2)), limits = c(-1.4, 1.4), labels = scales::number_format(accuracy = 0.1)) +
	  theme_classic() +
	  theme(axis.title=element_text(size=14,face="bold"))+
	  theme(legend.text = element_text(color = "black", size=14))+
	  theme(axis.text.x=element_text(size=12))+
	  theme(axis.text.y=element_text(size=12))+
	  theme(axis.title = element_blank())+
	  theme(legend.position="bottom")
}

colors=c("#FFAC63","black","#2857D6","magenta")

pdf("GR_fitness_phosphate.mu.pdf",height=5,width=5)
compete_graph_mu(gfc_ea_P,"P_N_ratio",colors[1:3],slopes_mu_p,intercepts_mu_p,eqfreq_mu_p,c("low","regular","high"),c("160:1","16:1","1.6:1"))
dev.off()

######################################################################################
########################################################################################
#Light experiments
#fitting my linear model
#Subsetting to obtain just light data

gfc_a_light <- gfc_ea %>%
  filter(!P_N_ratio %in% c("high","low")) %>% 
  filter(!temperature_celsius %in% c("24","26","20"))

#fitting my data
#ALL light conditions

model_fitness_light <- lm(fitness ~ frequency_pro + light_condition,data = gfc_a_light)
shapiro.test(resid(model_fitness_light))
hist(resid(model_fitness_light))
plot(fitted(model_fitness_light),resid(model_fitness_light))

data.c<-gfc_a_light
data.min<-min(data.c$fitness)*1.0001
data.c$fitness<-data.c$fitness-data.min
model_fitness_light <- lm(fitness ~ frequency_pro + light_condition,data = data.c)

boxcox<-boxcox(model_fitness_light,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model_fitness_light <- lm(fitness^model.transform ~ frequency_pro + light_condition,data = data.c)
shapiro.test(resid(model_fitness_light))
hist(resid(model_fitness_light))
plot(fitted(model_fitness_light),resid(model_fitness_light))

summary(model_fitness_light)

# Call:
# lm(formula = fitness^model.transform ~ frequency_pro + light_condition, 
    # data = data.c)

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -0.92613 -0.15684 -0.00821  0.17651  0.64517 

# Coefficients:
                       # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)             1.42429    0.06122  23.266  < 2e-16 ***
# frequency_pro          -0.65872    0.08652  -7.614 5.66e-12 ***
# light_conditionregular  0.12931    0.05638   2.293   0.0235 *  
# light_conditionhigh    -0.04808    0.06282  -0.765   0.4455    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 0.2634 on 125 degrees of freedom
# Multiple R-squared:  0.3451,	Adjusted R-squared:  0.3294 
# F-statistic: 21.96 on 3 and 125 DF,  p-value: 1.73e-11

#Light is significant; trying interaction

model_fitness_light_i <- lm(fitness ~ frequency_pro* light_condition,data = data.c)
boxcox<-boxcox(model_fitness_light_i,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model_fitness_light_i <- lm(fitness^model.transform ~ frequency_pro*light_condition,data = data.c)
summary(model_fitness_light_i)

#interaction term not significant

trend<-summary(emtrends(model_fitness_light,var="frequency_pro",predict=TRUE,~frequency_pro))

newline<-c("Ancestor","L","Exp",as.numeric(trend[2]),as.numeric(trend[5]),as.numeric(trend[6]))

slope_archive<-rbind(slope_archive,newline)

model_fitness_light_i <- lm(fitness ~ frequency_pro * light_condition,data = gfc_a_light)

slopes_mu_light<-summary(emtrends(model_fitness_light_i,pairwise~light_condition,var="frequency_pro"))$emtrends[,2]
intercepts_mu_light<-summary(emmeans(model_fitness_light_i,pairwise~frequency_pro*light_condition,at=list(frequency_pro=0)))$emmeans[,3]
eqfreq_mu_light<--intercepts_mu_light/slopes_mu_light

#making the graph

pdf("GR_fitness_light.mu.pdf",height=5,width=5)
compete_graph_mu(gfc_a_light,"light_condition",colors[1:3],slopes_mu_light,intercepts_mu_light,eqfreq_mu_light,c("low","regular","high"),c("11umol/m²/s" ,"88umol/m²/s","127umol/m²/s"))
dev.off()

###############################################################################
#Temperature competing cultures data

#fitting my linear model
#Subsetting to obtain just temperature data

gfc_a_temp <- gfc_ea %>%
  filter(!P_N_ratio %in% c("high","low")) %>% 
  filter(!light_condition %in% c("high","low"))

#fitting my data
#ALL temp conditions

model_fitness_temp<-lm(fitness~frequency_pro+temperature_celsius,data=gfc_a_temp)

shapiro.test(resid(model_fitness_temp))
hist(resid(model_fitness_temp))
plot(fitted(model_fitness_temp),resid(model_fitness_temp))

summary(model_fitness_temp)

# Call:
# lm(formula = fitness ~ frequency_pro + temperature_celsius, data = gfc_a_temp)

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -0.64014 -0.08680 -0.00370  0.08184  0.64757 

# Coefficients:
                      # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)            0.10682    0.03166   3.374 0.000911 ***
# frequency_pro         -0.26365    0.03787  -6.963 6.29e-11 ***
# temperature_celsius22  0.03494    0.03286   1.063 0.289083    
# temperature_celsius24  0.01636    0.03421   0.478 0.632953    
# temperature_celsius26  0.08326    0.03669   2.269 0.024449 *  
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 0.1587 on 177 degrees of freedom
# Multiple R-squared:  0.2237,	Adjusted R-squared:  0.2061 
# F-statistic: 12.75 on 4 and 177 DF,  p-value: 3.857e-09

#temperature significant, testing interaction

model_fitness_temp_i<-lm(fitness~frequency_pro*temperature_celsius,data=gfc_a_temp)

shapiro.test(resid(model_fitness_temp_i))
hist(resid(model_fitness_temp_i))
plot(fitted(model_fitness_temp_i),resid(model_fitness_temp_i))

summary(model_fitness_temp_i)

#interaction not significant

trend<-summary(emtrends(model_fitness_temp,var="frequency_pro",predict=TRUE,~frequency_pro))

newline<-c("Ancestor","T","Exp",as.numeric(trend[2]),as.numeric(trend[5]),as.numeric(trend[6]))

slope_archive<-rbind(slope_archive,newline)

#making the graph

model_fitness_temp_i <- lm(fitness ~ frequency_pro * temperature_celsius,data = gfc_a_temp)

slopes_mu_temp<-summary(emtrends(model_fitness_temp_i,pairwise~ temperature_celsius,var="frequency_pro"))$emtrends[,2]
intercepts_mu_temp<-summary(emmeans(model_fitness_temp_i,pairwise~frequency_pro* temperature_celsius,at=list(frequency_pro=0)))$emmeans[,3]
eqfreq_mu_temp<--intercepts_mu_temp/slopes_mu_temp

pdf("GR_fitness_temperature.mu.pdf",height=5,width=5)
compete_graph_mu(gfc_a_temp,"temperature_celsius",colors,slopes_mu_temp,intercepts_mu_temp,eqfreq_mu_temp,c("20","22" ,"24", "26"),c("20°C","22°C" ,"24°C", "26°C"))
dev.off()

############################################################################################
############################################################################################
#Evolved competing cultures data

model_fitness_ancestral_evolved <- lm(fitness ~ frequency_pro + status,data = gfc_ee)
shapiro.test(resid(model_fitness_ancestral_evolved))
hist(resid(model_fitness_ancestral_evolved))
plot(fitted(model_fitness_ancestral_evolved),resid(model_fitness_ancestral_evolved))

data.c<-gfc_ee
data.min<-min(data.c$fitness)*1.0001
data.c$fitness<-data.c$fitness-data.min
model_fitness_ancestral_evolved <-lm(fitness~ frequency_pro + status,data=data.c)

boxcox<-boxcox(model_fitness_ancestral_evolved,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model_fitness_ancestral_evolved <-lm(fitness^model.transform ~ frequency_pro + status,data=data.c)
shapiro.test(resid(model_fitness_ancestral_evolved))
hist(resid(model_fitness_ancestral_evolved))
plot(fitted(model_fitness_ancestral_evolved),resid(model_fitness_ancestral_evolved))

summary(model_fitness_ancestral_evolved)

# Call:
# lm(formula = fitness^model.transform ~ frequency_pro + status, 
    # data = data.c)

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -0.58706 -0.08701 -0.00616  0.09091  0.87867 

# Coefficients:
                      # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)            0.81028    0.03223  25.138  < 2e-16 ***
# frequency_pro         -0.35063    0.04850  -7.229 1.82e-11 ***
# statusevolved_ambient -0.06036    0.03250  -1.857  0.06511 .  
# statusevolved_high    -0.08637    0.03270  -2.641  0.00907 ** 
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 0.168 on 162 degrees of freedom
# Multiple R-squared:  0.2487,	Adjusted R-squared:  0.2348 
# F-statistic: 17.87 on 3 and 162 DF,  p-value: 4.525e-10

#Significant; testing interaction term

model_fitness_ancestral_evolved_i <-lm(fitness~ frequency_pro * status,data=data.c)

boxcox<-boxcox(model_fitness_ancestral_evolved_i,lambda=seq(-5,5,.1))
model.transform_i<-boxcox$x[which.max(boxcox$y)]

model_fitness_ancestral_evolved_i <-lm(fitness^model.transform_i ~ frequency_pro * status,data=data.c)
shapiro.test(resid(model_fitness_ancestral_evolved_i))
hist(resid(model_fitness_ancestral_evolved_i))
plot(fitted(model_fitness_ancestral_evolved_i),resid(model_fitness_ancestral_evolved_i))

summary(model_fitness_ancestral_evolved_i)

#interaction term not significant

est<-summary(emmeans(model_fitness_ancestral_evolved, pairwise~status))
est$emmeans[,c(2,5,6)]<-est$emmeans[,c(2,5,6)]^(1/model.transform)+data.min

# $emmeans
 # status           emmean     SE  df lower.CL upper.CL
 # ancestral        0.0409 0.0226 162  -0.0121  0.09547
 # evolved_ambient -0.0305 0.0228 162  -0.0819  0.02256
 # evolved_high    -0.0604 0.0232 162  -0.1116 -0.00739

# Confidence level used: 0.95 

# $contrasts
 # contrast                       estimate     SE  df t.ratio p.value
 # ancestral - evolved_ambient      0.0604 0.0325 162   1.857  0.1546
 # ancestral - evolved_high         0.0864 0.0327 162   2.641  0.0245
 # evolved_ambient - evolved_high   0.0260 0.0323 162   0.804  0.7009

# P value adjustment: tukey method for comparing a family of 3 estimates  

# ancestral intercept is significantly higher than evolved_high.

trend<-summary(emtrends(model_fitness_ancestral_evolved,var="frequency_pro",predict=TRUE,~frequency_pro))

newline<-c("Evolved","E","Exp",as.numeric(trend[2]),as.numeric(trend[5]),as.numeric(trend[6]))

slope_archive<-rbind(slope_archive,newline)

#making the graph

model_fitness_evol_i <- lm(fitness ~ frequency_pro * status,data = gfc_ee)

slopes_mu_evol<-summary(emtrends(model_fitness_evol_i,pairwise~status,var="frequency_pro"))$emtrends[,2]
intercepts_mu_evol<-summary(emmeans(model_fitness_evol_i,pairwise~frequency_pro*status,at=list(frequency_pro=0)))$emmeans[,3]
eqfreq_mu_evol<--intercepts_mu_evol/slopes_mu_evol

pdf("GR_fitness_evol.mu.pdf",height=5,width=5)
compete_graph_mu(gfc_ee,"status",c(colors[2], colors[1], colors[3]),slopes_mu_evol,intercepts_mu_evol,eqfreq_mu_evol,c("ancestral","evolved_ambient" ,"evolved_high"),c("ancestral","400ppm" ,"800ppm"))
dev.off()

#-----------------------------------------------------------

#Malthusian growth rates

#Function for graphs

compete_graph_mal<-function(df,var,colors,slopes,intercepts,eqfreqs,breaks,labels) {
	color_sym<-sym(var)
	ggplot(df, aes(x=frequency, y=fitness, color=!!color_sym)) +
	  geom_point(shape=19, size=2) +
	  geom_abline(slope=slopes, intercept=intercepts, color=colors,size=1)+
	  geom_vline(xintercept = eqfreqs, linetype="dotted", color = colors, size=1.3)+
	  geom_hline(yintercept = 0)+
	  scale_color_manual(name=NULL, values=colors, breaks=breaks,labels=labels) +
	  scale_x_continuous(breaks=(seq(0, 1, 0.2)), limits = c(-.1, 1.1)) +
	  scale_y_continuous(breaks=(seq(-1.4, 1.4, 0.2)), limits = c(-1.4, 1.4), labels = scales::number_format(accuracy = 0.1)) +
	  theme_classic() +
	  theme(axis.title=element_text(size=14,face="bold"))+
	  theme(legend.text = element_text(color = "black", size=14))+
	  theme(axis.text.x=element_text(size=12))+
	  theme(axis.text.y=element_text(size=12))+
	  theme(axis.title = element_blank())+
	  theme(legend.position="bottom")
}

malthusian_P<-subset(competing_malthusian,temperature=="22"&light=="regular")

model_fitness_P<-lm(fitness~frequency+phosphate,data=malthusian_P)
shapiro.test(resid(model_fitness_P))
hist(resid(model_fitness_P))
plot(fitted(model_fitness_P),resid(model_fitness_P))

data.c<-malthusian_P
data.min<-min(data.c$fitness)*1.0001
data.c$fitness<-data.c$fitness-data.min
model_fitness_P<-lm(fitness~frequency+phosphate,data=data.c)

boxcox<-boxcox(model_fitness_P,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model_fitness_P<-lm(fitness^model.transform~frequency+phosphate,data=data.c)

shapiro.test(resid(model_fitness_P))
hist(resid(model_fitness_P))
plot(fitted(model_fitness_P),resid(model_fitness_P))

summary(model_fitness_P)

# # Call:
# lm(formula = fitness^model.transform ~ frequency + phosphate, 
    # data = data.c)

# Residuals:
      # Min        1Q    Median        3Q       Max 
# -0.246224 -0.064299  0.005079  0.046181  0.204014 

# Coefficients:
                 # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)       0.45098    0.02133  21.147  < 2e-16 ***
# frequency        -0.25151    0.02911  -8.639 1.62e-14 ***
# phosphateregular  0.01772    0.01935   0.916    0.361    
# phosphatehigh     0.02233    0.02147   1.040    0.300    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 0.09232 on 132 degrees of freedom
# Multiple R-squared:  0.3659,	Adjusted R-squared:  0.3515 
# F-statistic: 25.39 on 3 and 132 DF,  p-value: 4.961e-13

#phosphate not a significant predictor

trend<-summary(emtrends(model_fitness_P,var="frequency",predict=TRUE,~frequency))

newline<-c("Ancestor","P","Mal",as.numeric(trend[2]),as.numeric(trend[5]),as.numeric(trend[6]))

slope_archive<-rbind(slope_archive,newline)

model_fitness_P_i <- lm(fitness ~ frequency * phosphate,data = malthusian_P)

slopes_mal_p<-summary(emtrends(model_fitness_P_i,pairwise~phosphate,var="frequency"))$emtrends[,2]
intercepts_mal_p<-summary(emmeans(model_fitness_P_i,pairwise~frequency*phosphate,at=list(frequency=0)))$emmeans[,3]
eqfreq_mal_p<--intercepts_mal_p/slopes_mal_p

pdf("GR_fitness_phosphate.m.pdf",height=5,width=5)
compete_graph_mal(malthusian_P,"phosphate",colors[1:3],slopes_mal_p,intercepts_mal_p,eqfreq_mal_p,c("low","regular","high"),c("160:1","16:1","1.6:1"))
dev.off()

#Light experiments

malthusian_light<-subset(competing_malthusian,temperature=="22"&phosphate=="regular")

model_fitness_light<-lm(fitness~frequency+light,data=malthusian_light)
shapiro.test(resid(model_fitness_light))
hist(resid(model_fitness_light))
plot(fitted(model_fitness_light),resid(model_fitness_light))

summary(model_fitness_light)

# Call:
# lm(formula = fitness ~ frequency + light, data = malthusian_light)

# Residuals:
      # Min        1Q    Median        3Q       Max 
# -0.271464 -0.064864 -0.000192  0.064435  0.206235 

# Coefficients:
             # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)   0.03533    0.02277   1.551   0.1232    
# frequency    -0.28085    0.03294  -8.526 2.48e-14 ***
# lightregular  0.02707    0.02167   1.249   0.2138    
# lighthigh    -0.04444    0.02386  -1.862   0.0647 .  
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 0.1059 on 137 degrees of freedom
# Multiple R-squared:  0.3656,	Adjusted R-squared:  0.3517 
# F-statistic: 26.32 on 3 and 137 DF,  p-value: 1.66e-13

#light not a significant predictor

trend<-summary(emtrends(model_fitness_light,var="frequency",predict=TRUE,~frequency))

newline<-c("Ancestor","L","Mal",as.numeric(trend[2]),as.numeric(trend[5]),as.numeric(trend[6]))

slope_archive<-rbind(slope_archive,newline)

model_fitness_light_i <- lm(fitness ~ frequency * light,data = malthusian_light)

slopes_mal_light<-summary(emtrends(model_fitness_light_i,pairwise~light,var='frequency'))$emtrends[,2]
intercepts_mal_light<-summary(emmeans(model_fitness_light_i,pairwise~frequency*light,at=list(frequency=0)))$emmeans[,3]
eqfreq_mal_light<--intercepts_mal_light/slopes_mal_light

pdf("GR_fitness_light.m.pdf",height=5,width=5)
compete_graph_mal(malthusian_light,"light",colors[1:3],slopes_mal_light,intercepts_mal_light,eqfreq_mal_light,c("low","regular","high"),c("11umol/m²/s" ,"88umol/m²/s","127umol/m²/s"))
dev.off()

#temperature experiments

malthusian_temp<-subset(competing_malthusian,light=="regular"&phosphate=="regular")

model_fitness_temp<-lm(fitness~frequency+temperature,data=malthusian_temp)
shapiro.test(resid(model_fitness_temp))
hist(resid(model_fitness_temp))
plot(fitted(model_fitness_temp),resid(model_fitness_temp))

summary(model_fitness_temp)

# # Call:
# lm(formula = fitness ~ frequency + temperature, data = malthusian_temp)

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -0.31262 -0.07043 -0.00207  0.06538  0.36767 

# Coefficients:
               # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)    0.002485   0.021885   0.114  0.90973    
# frequency     -0.125066   0.025872  -4.834 2.81e-06 ***
# temperature22 -0.016558   0.022559  -0.734  0.46390    
# temperature24  0.022815   0.023795   0.959  0.33890    
# temperature26  0.080609   0.025045   3.219  0.00152 ** 
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 0.1104 on 184 degrees of freedom
# Multiple R-squared:  0.1688,	Adjusted R-squared:  0.1507 
# F-statistic: 9.339 on 4 and 184 DF,  p-value: 6.806e-07

#temperature significant; testing interaction

model_fitness_temp_i<-lm(fitness~frequency*temperature,data=malthusian_temp)
shapiro.test(resid(model_fitness_temp_i))
hist(resid(model_fitness_temp_i))
plot(fitted(model_fitness_temp_i),resid(model_fitness_temp_i))

summary(model_fitness_temp_i)

#interaction not significant

emmeans(model_fitness_temp,pairwise~temperature)

# $emmeans
 # temperature  emmean     SE  df lower.CL upper.CL
 # 20          -0.0627 0.0177 184  -0.0976 -0.02778
 # 22          -0.0792 0.0140 184  -0.1069 -0.05153
 # 24          -0.0399 0.0159 184  -0.0713 -0.00839
 # 26           0.0179 0.0177 184  -0.0169  0.05276

# Confidence level used: 0.95 

# $contrasts
 # contrast                      estimate     SE  df t.ratio p.value
 # temperature20 - temperature22   0.0166 0.0226 184   0.734  0.8833
 # temperature20 - temperature24  -0.0228 0.0238 184  -0.959  0.7729
 # temperature20 - temperature26  -0.0806 0.0250 184  -3.219  0.0082
 # temperature22 - temperature24  -0.0394 0.0212 184  -1.855  0.2510
 # temperature22 - temperature26  -0.0972 0.0226 184  -4.291  0.0002
 # temperature24 - temperature26  -0.0578 0.0239 184  -2.421  0.0766

# P value adjustment: tukey method for comparing a family of 4 estimates 

#26C significantly greater than 20 and 22, marginally greater than 24

trend<-summary(emtrends(model_fitness_temp,var="frequency",predict=TRUE,~frequency))

newline<-c("Ancestor","T","Mal",as.numeric(trend[2]),as.numeric(trend[5]),as.numeric(trend[6]))

slope_archive<-rbind(slope_archive,newline)

model_fitness_temp_i <- lm(fitness ~ frequency * temperature,data = malthusian_temp)

slopes_mal_temp<-summary(emtrends(model_fitness_temp_i,pairwise~temperature,var='frequency'))$emtrends[,2]
intercepts_mal_temp<-summary(emmeans(model_fitness_temp_i,pairwise~frequency*temperature,at=list(frequency=0)))$emmeans[,3]
eqfreq_mal_temp<--intercepts_mal_temp/slopes_mal_temp

pdf("GR_fitness_temperature_m.pdf",height=5,width=5)
compete_graph_mal(malthusian_temp,"temperature",colors,slopes_mal_temp,intercepts_mal_temp,eqfreq_mal_temp,c("20","22" ,"24", "26"),c("20°C","22°C" ,"24°C", "26°C"))
dev.off()

#evolved cultures

model_fitness_evol<-lm(fitness~frequency+status,data=gfc_me)
shapiro.test(resid(model_fitness_evol))
hist(resid(model_fitness_evol))
plot(fitted(model_fitness_evol),resid(model_fitness_evol))

data.c<-gfc_me
data.min<-min(data.c$fitness)*1.0001
data.c$fitness<-data.c$fitness-data.min
model_fitness_evol<-lm(fitness~frequency+status,data=data.c)

boxcox<-boxcox(model_fitness_evol,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model_fitness_evol<-lm(fitness^model.transform~frequency+status,data=data.c)
shapiro.test(resid(model_fitness_evol))
hist(resid(model_fitness_evol))
plot(fitted(model_fitness_evol),resid(model_fitness_evol))

summary(model_fitness_evol)

# Call:
# lm(formula = fitness^model.transform ~ frequency_pro + status, 
    # data = data.c)

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -0.42202 -0.05846 -0.00535  0.05577  0.26150 

# Coefficients:
                      # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)            0.51633    0.01947  26.517   <2e-16 ***
# frequency_pro         -0.29911    0.02843 -10.523   <2e-16 ***
# statusevolved_ambient -0.04548    0.01954  -2.328   0.0210 *  
# statusevolved_high    -0.04401    0.01989  -2.213   0.0282 *  
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 0.1069 on 180 degrees of freedom
# Multiple R-squared:  0.381,	Adjusted R-squared:  0.3706 
# F-statistic: 36.93 on 3 and 180 DF,  p-value: < 2.2e-16

#evolutionary status significant, checking interaction

model_fitness_evol.i<-lm(fitness~frequency*status,data=gfc_me)
shapiro.test(resid(model_fitness_evol.i))
hist(resid(model_fitness_evol.i))
plot(fitted(model_fitness_evol.i),resid(model_fitness_evol.i))

data.c<-gfc_me
data.min<-min(data.c$fitness)*1.0001
data.c$fitness<-data.c$fitness-data.min
model_fitness_evol.i<-lm(fitness~frequency*status,data=data.c)

boxcox<-boxcox(model_fitness_evol.i,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model_fitness_evol.i<-lm(fitness^model.transform~frequency*status,data=data.c)
shapiro.test(resid(model_fitness_evol.i))
hist(resid(model_fitness_evol.i))
plot(fitted(model_fitness_evol.i),resid(model_fitness_evol.i))

summary(model_fitness_evol.i)

#Interaction not significant.

emmeans(model_fitness_evol,pairwise~status)

# $emmeans
 # status          emmean     SE  df lower.CL upper.CL
 # ancestral        0.398 0.0138 180    0.371    0.425
 # evolved_ambient  0.352 0.0135 180    0.326    0.379
 # evolved_high     0.354 0.0140 180    0.326    0.381

# Confidence level used: 0.95 

# $contrasts
 # contrast                       estimate     SE  df t.ratio p.value
 # ancestral - evolved_ambient     0.04548 0.0195 180   2.328  0.0545
 # ancestral - evolved_high        0.04401 0.0199 180   2.213  0.0718
 # evolved_ambient - evolved_high -0.00147 0.0194 180  -0.076  0.9968

# P value adjustment: tukey method for comparing a family of 3 estimates 

#Both evolved strains have marginally lower fitnesses than the ancestor.

trend<-summary(emtrends(model_fitness_evol,var="frequency",predict=TRUE,~frequency))

newline<-c("Evolved","E","Mal",as.numeric(trend[2]),as.numeric(trend[5]),as.numeric(trend[6]))

slope_archive<-rbind(slope_archive,newline)

#plotting all evolved together

model_fitness_evol_i <- lm(fitness ~ frequency * status,data = gfc_me)

slopes_mal_evol<-summary(emtrends(model_fitness_evol_i,pairwise~status,var="frequency"))$emtrends[,2]
intercepts_mal_evol<-summary(emmeans(model_fitness_evol_i,pairwise~frequency*status,at=list(frequency=0)))$emmeans[,3]
eqfreq_mal_evol<--intercepts_mal_evol/slopes_mal_evol

pdf("GR_fitness_evol.m.pdf",height=5,width=5)
compete_graph_mal(gfc_me,"status",c(colors[2], colors[1], colors[3]), slopes_mal_evol,intercepts_mal_evol,eqfreq_mal_evol,c("ancestral","evolved_ambient" ,"evolved_high"),c("ancestral","400ppm" ,"800ppm"))
dev.off()

#Print Legends
pdf("LegendTemp.pdf",height=5,width=5)
	ggplot(competing_malthusian, aes(x=frequency, y=fitness, color=temperature)) +
	  geom_point(shape=19, size=2) +
	  scale_color_manual(name="Temperature", values=colors, breaks=c("temp_20","temp_22" ,"temp_24", "temp_26"),labels=c("20°C","22°C" ,"24°C", "26°C")) +
	  theme_classic() +
	  theme(legend.text = element_text(color = "black", size=14))+
	  theme(legend.title = element_text(color= "black", size=14))+
	  theme(legend.position="right")
dev.off()

pdf("LegendP.pdf",height=5,width=5)
	ggplot(competing_malthusian, aes(x=frequency, y=fitness, color=phosphate)) +
	  geom_point(shape=19, size=2) +
	  scale_color_manual(name="N:P Ratio", values=colors[1:3], breaks=c("low","regular" ,"high"),labels=c("160:1","16:1" ,"1.6:1")) +
	  theme_classic() +
	  theme(legend.text = element_text(color = "black", size=14))+
	  theme(legend.title = element_text(color= "black", size=14))+
	  theme(legend.position="right")
dev.off()

pdf("LegendLight.pdf",height=5,width=5)
	ggplot(competing_malthusian, aes(x=frequency, y=fitness, color=light)) +
	  geom_point(shape=19, size=2) +
	  scale_color_manual(name="Light", values=colors[1:3], breaks=c("low","regular" ,"high"),labels=c("11 umol/m²/s" ,"88 umol/m²/s","127 umol/m²/s")) +
	  theme_classic() +
	  theme(legend.text = element_text(color = "black", size=14))+
	  theme(legend.title = element_text(color= "black", size=14))+
	  theme(legend.position="right")
dev.off()

pdf("LegendEvol.pdf",height=5,width=5)
	ggplot(competing_malthusian, aes(x=frequency, y=fitness, color=status)) +
	  geom_point(shape=19, size=2) +
	  scale_color_manual(name="Evolutionary Condition", values=colors[1:3], breaks=c("ancestral","400ppm" ,"800ppm"),labels=c("ancestral","400 ppm" ,"800 ppm")) +
	  theme_classic() +
	  theme(legend.text = element_text(color = "black", size=14))+
	  theme(legend.title = element_text(color= "black", size=14))+
	  theme(legend.position="right")
dev.off()

#Make plot of slopes

bar<-t(matrix(slope_archive$slope,nrow=4))
lower<-t(matrix(slope_archive$lower.ci,nrow=4))
upper<-t(matrix(slope_archive$upper.ci,nrow=4))

pdf("3waySlopes.pdf",width=5,height=4)
coords<-barplot(as.numeric(bar),beside=TRUE,yaxt="n",xaxt="n",col=c("White","gray"),ylim=c(-1,0))
title(ylab="NFD Slope",mgp=c(2.3,1,0))
axis(3,at=c((coords[1]+coords[2])/2,(coords[3]+coords[4])/2,(coords[5]+coords[6])/2,(coords[7]+coords[8])/2),labels=c("N:P","Light","Temperature","Evolution"),lty=1,cex.axis=0.8)
axis(2,at=c(0,-0.2,-0.4,-0.6,-0.8,-1.0),cex.axis=.8)
box()
for(i in 1:8){
	segments(coords[i],as.numeric(lower)[i],coords[i],as.numeric(upper[i]))
}
legend(7,-.8,c("Exponential","Malthusian"),fill=c("white","gray"),cex=.8,bty="n")
dev.off()