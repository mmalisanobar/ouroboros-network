library(tidyverse)
library(MASS)
library(emmeans)

#Code for analyzing two-way (Pro or Syn + Alteromonas growth curves)

#making the two-way growth rates plots followed by statistical analysis

grs <- read.csv("Universal_data_single.csv",header=TRUE,stringsAsFactors=TRUE)
grs <- mutate(grs, 
                             P_N_ratio = factor(P_N_ratio, levels=c("low", "regular", "high")),
                             light_condition = factor(light_condition, levels=c("low", "regular", "high")),
                             temperature_celsius = factor(temperature_celsius, levels=c("20", "22", "24","26")))

#first ancestrals
#removing evolved data
grs_a <- grs %>% filter(!status %in% c("evolved_ambient", "evolved_elevated"))

grs_e<- subset(grs, P_N_ratio=="regular"&light_condition=="regular"&temperature_celsius=="22")

#Exponential first

grs_ax<-subset(grs_a,R_squared>=0.97)

#first lets analyse phosphate single cultures

#fitting my linear model
#Subsetting to obtain just P_N data
#removing light and temperature experimentation

growth_rate_single_P <- grs_ax %>%
  filter(!light_condition %in% c("high","low")) %>% 
  filter(!temperature_celsius %in% c("24","26","20"))

model_P <- lm(exponential ~  P_N_ratio+strain,
              data = growth_rate_single_P)

shapiro.test(resid(model_P))
plot(fitted(model_P),resid(model_P))

#Acceptable fit

summary(model_P)

#No effect of P

emmeans_model_P <- emmeans(model_P, pairwise ~ strain)
emmeans_model_P

# $emmeans
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.686 0.0173 136    0.652    0.720
 # MIT9312  0.579 0.0184 136    0.542    0.615

# Results are averaged over the levels of: P_N_ratio 
# Confidence level used: 0.95 

# $contrasts
 # contrast         estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.107 0.0251 136   4.285  <.0001

# Results are averaged over the levels of: P_N_ratio 
 
#No effect of N:P on exponential growth rate
#Syn grows significantly faster than Pro regardless of N:P

#make the figure for only phosphate data
pdf(file="JJM_phosphate_mu.pdf",width=5,height=5)
ggplot(growth_rate_single_P, aes(x=P_N_ratio , y=exponential , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Exponential~(d^-1)))+
  xlab(bquote(N:P~ratio))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1.5)) +
  scale_x_discrete(breaks=c("low","regular","high"), labels=c("160:1" , "16:1","1.6:1"))+
  theme_classic()+
  facet_grid(.~strain,labeller=as_labeller(c(CC9311="Synechococcus",MIT9312="Prochlorococcus")))+
  scale_color_manual(values=c("CC9311"="pink","MIT9312"="lightgreen"))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.text.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=12))+
  theme(strip.text.x=element_text(size=12))+
  theme(legend.position = "none")
dev.off()

##############################################################################
#light 

growth_rate_single_light <- grs_ax %>%
  filter(!P_N_ratio %in% c("high","low")) %>% 
  filter(!temperature_celsius %in% c("24","26","20"))

model_light <- lm(exponential ~  light_condition+strain,
                  data = growth_rate_single_light)

shapiro.test(resid(model_light))
plot(fitted(model_light),resid(model_light))

#Acceptable fit

summary(model_light)

#emmeans
emmeans_model_light <- emmeans(model_light, pairwise ~ strain)
emmeans_model_light

# $emmeans
 # strain  emmean    SE  df lower.CL upper.CL
 # CC9311   0.772 0.016 163    0.741    0.804
 # MIT9312  0.528 0.019 163    0.491    0.566

# Results are averaged over the levels of: light_condition 
# Confidence level used: 0.95 

# $contrasts
 # contrast         estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.244 0.0248 163   9.850  <.0001

# Results are averaged over the levels of: light_condition 
 
#Syn grows significantly higher than Pro in all light conditions

###############plotting only the light cultures
pdf("JJM_light_mu.pdf",height=5,width=5)
ggplot(growth_rate_single_light, aes(x=light_condition , y=exponential , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Exponential~(d^-1)))+
  xlab(expression(paste("Light (",mu,"mol photons m"^{-2}*" s"^{-1}*")")))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1.5)) +
  scale_x_discrete(breaks=c("low","regular","high"), labels=c("11" , "88","127"))+
  theme_classic()+
  facet_grid(.~strain,labeller=as_labeller(c(CC9311="Synechococcus",MIT9312="Prochlorococcus")))+
  scale_color_manual(values=c("CC9311"="pink","MIT9312"="lightgreen"))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.text.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=12))+
  theme(strip.text.x=element_text(size=12))+
  theme(legend.position = "none")
dev.off()

#temperature #single cultures

growth_rate_single_temp <- grs_ax %>%
  filter(!P_N_ratio %in% c("high","low")) %>% 
  filter(!light_condition %in% c("high","low"))

model_temperature <- lm(exponential ~  temperature_celsius+strain,
                        data = growth_rate_single_temp)

shapiro.test(resid(model_temperature))
plot(fitted(model_temperature),resid(model_temperature))

#Acceptable fit

summary(model_temperature)

#Both parameters are significant. Testing interaction.

model_temperature.int <- lm(exponential ~  temperature_celsius*strain,
                        data = growth_rate_single_temp)

shapiro.test(resid(model_temperature.int))
plot(fitted(model_temperature.int),resid(model_temperature.int))

#Acceptable fit

summary(model_temperature.int)

anova(model_temperature,model_temperature.int)

#Interaction model is superior, p < 0.0001

#emmeans
emmeans_model_temp <- emmeans(model_temperature.int, list(pairwise ~ strain|temperature_celsius,pairwise ~ temperature_celsius|strain))
emmeans_model_temp

# $`emmeans of strain | temperature_celsius`
# temperature_celsius = 20:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.791 0.0306 169    0.731    0.852
 # MIT9312  0.446 0.0315 169    0.384    0.508

# temperature_celsius = 22:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.725 0.0244 169    0.677    0.773
 # MIT9312  0.597 0.0279 169    0.542    0.652

# temperature_celsius = 24:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.857 0.0299 169    0.798    0.916
 # MIT9312  0.777 0.0299 169    0.718    0.835

# temperature_celsius = 26:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.763 0.0285 169    0.706    0.819
 # MIT9312  0.744 0.0267 169    0.691    0.796

# Confidence level used: 0.95 

# $`pairwise differences of strain | temperature_celsius`
# temperature_celsius = 20:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.3454 0.0439 169   7.860  <.0001

# temperature_celsius = 22:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.1278 0.0370 169   3.452  0.0007

# temperature_celsius = 24:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0802 0.0422 169   1.899  0.0592

# temperature_celsius = 26:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0191 0.0391 169   0.489  0.6252


# $`emmeans of temperature_celsius | strain`
# strain = CC9311:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.791 0.0306 169    0.731    0.852
 # 22                   0.725 0.0244 169    0.677    0.773
 # 24                   0.857 0.0299 169    0.798    0.916
 # 26                   0.763 0.0285 169    0.706    0.819

# strain = MIT9312:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.446 0.0315 169    0.384    0.508
 # 22                   0.597 0.0279 169    0.542    0.652
 # 24                   0.777 0.0299 169    0.718    0.835
 # 26                   0.744 0.0267 169    0.691    0.796

# Confidence level used: 0.95 

# $`pairwise differences of temperature_celsius | strain`
# strain = CC9311:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22   0.0665 0.0392 169   1.699  0.3275
 # temperature_celsius20 - temperature_celsius24  -0.0654 0.0428 169  -1.527  0.4234
 # temperature_celsius20 - temperature_celsius26   0.0287 0.0418 169   0.686  0.9023
 # temperature_celsius22 - temperature_celsius24  -0.1319 0.0386 169  -3.421  0.0043
 # temperature_celsius22 - temperature_celsius26  -0.0378 0.0375 169  -1.009  0.7445
 # temperature_celsius24 - temperature_celsius26   0.0941 0.0413 169   2.279  0.1070

# strain = MIT9312:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  -0.1510 0.0420 169  -3.592  0.0024
 # temperature_celsius20 - temperature_celsius24  -0.3305 0.0434 169  -7.615  <.0001
 # temperature_celsius20 - temperature_celsius26  -0.2976 0.0413 169  -7.205  <.0001
 # temperature_celsius22 - temperature_celsius24  -0.1795 0.0408 169  -4.395  0.0001
 # temperature_celsius22 - temperature_celsius26  -0.1466 0.0386 169  -3.797  0.0012
 # temperature_celsius24 - temperature_celsius26   0.0330 0.0401 169   0.823  0.8438

# P value adjustment: tukey method for comparing a family of 4 estimates 

#Syn grows faster than Pro at 20 and 22 but not at 24 or 26
#Syn grows significantly faster at 24 than at 22; no other significant differences
#Pro grows significantly slower at 20 than all other temps; significantly slower at 22 than 24 or 26. No diff between 24 and 26.

#Make temperature plot

pdf("JJM_temp_mu.pdf",height=5,width=5)
ggplot(growth_rate_single_temp , aes(x=as.factor(temperature_celsius), y=exponential , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Exponential~(d^-1)))+
  xlab(expression(paste("Temperature ("^o*"C)")))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1.4)) +
  theme_classic()+
  facet_grid(.~strain,labeller=as_labeller(c(CC9311="Synechococcus",MIT9312="Prochlorococcus")))+
  scale_color_manual(values=c("CC9311"="pink","MIT9312"="lightgreen"))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.text.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=12))+
  theme(strip.text.x=element_text(size=12))+
  theme(legend.position = "none")
dev.off()

#now evolved

grs_ex<-subset(grs_e,R_squared>=0.97)

model.evolved <- lm(exponential ~  status+strain,
                    data = grs_ex)

shapiro.test(resid(model.evolved))
hist(resid(model.evolved))
plot(fitted(model.evolved),resid(model.evolved))

#Not normal

boxcox<-boxcox(model.evolved)
model.transform<-boxcox$x[which.max(boxcox$y)]

model.evolved <- lm(exponential^model.transform ~  status+strain,
                    data = grs_ex)

shapiro.test(resid(model.evolved))
hist(resid(model.evolved))
plot(fitted(model.evolved),resid(model.evolved))

#Acceptable fit

summary(model.evolved)

#both parameters significant; testing interaction

model.evolved.int <- lm(exponential ~  status*strain,
                    data = grs_ex)

boxcox<-boxcox(model.evolved.int)
model.transform.int<-boxcox$x[which.max(boxcox$y)]

model.evolved.int <- lm(exponential^(model.transform.int) ~  status*strain,
                    data = grs_ex)

shapiro.test(resid(model.evolved.int))
hist(resid(model.evolved.int))
plot(fitted(model.evolved.int),resid(model.evolved.int))

summary(model.evolved.int)

#Interaction not significant.

emmeans_model_evolved <- summary(emmeans(model.evolved, list(pairwise ~ status|strain,pairwise~strain|status)))
emmeans_model_evolved$'emmeans of status | strain'[,c(3,6,7)]<-emmeans_model_evolved$'emmeans of strain'[,c(3,6,7)]^(1/model.transform)
emmeans_model_evolved$'emmeans of strain | status'[,c(3,6,7)]<-emmeans_model_evolved$'emmeans of status'[,c(3,6,7)]^(1/model.transform)
emmeans_model_evolved

# $`emmeans of status | strain`
# strain = CC9311:
 # status           emmean       SE  df lower.CL upper.CL
 # ancestral        0.7187 0.000907 130   0.7850   0.6580
 # evolved_ambient  0.5548 0.001000 130   0.6100   0.5048
 # evolved_elevated 0.9283 0.001040 130   1.0241   0.8417

# strain = MIT9312:
 # status           emmean       SE  df lower.CL upper.CL
 # ancestral        0.7158 0.000978 130   0.7928   0.6464
 # evolved_ambient  0.8404 0.001050 130   0.9299   0.7596
 # evolved_elevated 0.6483 0.001070 130   0.7196   0.5842

# Confidence level used: 0.95 

# $`pairwise differences of status | strain`
# strain = CC9311:
 # 2                                  estimate      SE  df t.ratio p.value
 # ancestral - evolved_ambient         0.00519 0.00120 130   4.341  0.0001
 # ancestral - evolved_elevated        0.00318 0.00122 130   2.600  0.0279
 # evolved_ambient - evolved_elevated -0.00202 0.00129 130  -1.566  0.2641

# strain = MIT9312:
 # 2                                  estimate      SE  df t.ratio p.value
 # ancestral - evolved_ambient         0.00519 0.00120 130   4.341  0.0001
 # ancestral - evolved_elevated        0.00318 0.00122 130   2.600  0.0279
 # evolved_ambient - evolved_elevated -0.00202 0.00129 130  -1.566  0.2641

# P value adjustment: tukey method for comparing a family of 3 estimates 

# $`emmeans of strain | status`
# status = ancestral:
 # strain         emmean       SE  df    lower.CL      upper.CL
 # CC9311       12653040 0.000907 130      159592 9.9539517e+08
 # MIT9312 4607395382262 0.000978 130 42303540406 4.9732706e+14

# status = evolved_ambient:
 # strain         emmean       SE  df    lower.CL      upper.CL
 # CC9311             40 0.001000 130           0 5.0650000e+03
 # MIT9312      15445286 0.001050 130       98057 2.4076166e+09

# status = evolved_elevated:
 # strain         emmean       SE  df    lower.CL      upper.CL
 # CC9311           5483 0.001040 130          36 8.1717800e+05
 # MIT9312    2079033305 0.001070 130    11868160 3.6026294e+11

# Confidence level used: 0.95 

# $`pairwise differences of strain | status`
# status = ancestral:
 # 2                estimate      SE  df t.ratio p.value
 # CC9311 - MIT9312 -0.00527 0.00101 130  -5.242  <.0001

# status = evolved_ambient:
 # 2                estimate      SE  df t.ratio p.value
 # CC9311 - MIT9312 -0.00527 0.00101 130  -5.242  <.0001

# status = evolved_elevated:
 # 2                estimate      SE  df t.ratio p.value
 # CC9311 - MIT9312 -0.00527 0.00101 130  -5.242  <.0001
 
#Syn always grows faster than Pro
#Evolved grows faster than ancestor (but no diff betw evolutionary conditions)

pdf("JJM_evolved_mu.pdf",height=5,width=5)
ggplot(grs_ex, aes(x=status , y=exponential , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Exponential~(d^-1)))+
  xlab(bquote(Evolutionary~Condition))+
  scale_y_continuous(breaks=(seq(0, 2.2, 0.2)), limits = c(0, 2.2)) +
  scale_x_discrete(breaks=c("ancestral","evolved_ambient","evolved_elevated"), labels=c("Ancestral" , "400 ppm","800 ppm"))+
  theme_classic()+
  facet_grid(.~strain,labeller=as_labeller(c(CC9311="Synechococcus",MIT9312="Prochlorococcus")))+
  scale_color_manual(values=c("CC9311"="pink","MIT9312"="lightgreen"))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.text.x=element_text(size=10))+
  theme(axis.text.y=element_text(size=10))+
  theme(strip.text.x=element_text(size=10))+
  theme(legend.position = "none")
dev.off()

#all data together

bigmodel<-lm(exponential~strain+P_N_ratio+light_condition+temperature_celsius,data=grs_ax)

shapiro.test(resid(bigmodel))
plot(fitted(bigmodel),resid(bigmodel))

#Acceptable fit

summary(bigmodel)

#Only strain and temperature are significant, consistent with individual models.

bigmodel<-lm(exponential~strain*temperature_celsius,data=grs_ax)

shapiro.test(resid(bigmodel))
plot(fitted(bigmodel),resid(bigmodel))

#Acceptable fit

summary(bigmodel)

emmeans.full<-emmeans(bigmodel,list(c(pairwise~temperature_celsius|strain,pairwise~strain|temperature_celsius)))
emmeans.full

# $`emmeans of temperature_celsius | strain`
# strain = CC9311:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.791 0.0327 370    0.727    0.856
 # 22                   0.739 0.0119 370    0.716    0.763
 # 24                   0.857 0.0319 370    0.794    0.919
 # 26                   0.763 0.0304 370    0.703    0.822

# strain = MIT9312:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.446 0.0336 370    0.380    0.512
 # 22                   0.545 0.0135 370    0.518    0.571
 # 24                   0.777 0.0319 370    0.714    0.839
 # 26                   0.744 0.0285 370    0.687    0.800

# Confidence level used: 0.95 

# $`pairwise differences of temperature_celsius | strain`
# strain = CC9311:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22   0.0522 0.0348 370   1.499  0.4393
 # temperature_celsius20 - temperature_celsius24  -0.0654 0.0457 370  -1.431  0.4809
 # temperature_celsius20 - temperature_celsius26   0.0287 0.0447 370   0.643  0.9180
 # temperature_celsius22 - temperature_celsius24  -0.1176 0.0340 370  -3.453  0.0034
 # temperature_celsius22 - temperature_celsius26  -0.0235 0.0327 370  -0.719  0.8895
 # temperature_celsius24 - temperature_celsius26   0.0941 0.0441 370   2.135  0.1439

# strain = MIT9312:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  -0.0988 0.0362 370  -2.725  0.0339
 # temperature_celsius20 - temperature_celsius24  -0.3305 0.0463 370  -7.134  <.0001
 # temperature_celsius20 - temperature_celsius26  -0.2976 0.0441 370  -6.750  <.0001
 # temperature_celsius22 - temperature_celsius24  -0.2318 0.0346 370  -6.690  <.0001
 # temperature_celsius22 - temperature_celsius26  -0.1988 0.0316 370  -6.297  <.0001
 # temperature_celsius24 - temperature_celsius26   0.0330 0.0428 370   0.771  0.8677

# P value adjustment: tukey method for comparing a family of 4 estimates 

# $`emmeans of temperature_celsius | temperature_celsius`
# temperature_celsius = 20:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.791 0.0327 370    0.727    0.856
 # MIT9312  0.446 0.0336 370    0.380    0.512

# temperature_celsius = 22:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.739 0.0119 370    0.716    0.763
 # MIT9312  0.545 0.0135 370    0.518    0.571

# temperature_celsius = 24:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.857 0.0319 370    0.794    0.919
 # MIT9312  0.777 0.0319 370    0.714    0.839

# temperature_celsius = 26:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.763 0.0304 370    0.703    0.822
 # MIT9312  0.744 0.0285 370    0.687    0.800

# Confidence level used: 0.95 

# $`pairwise differences of temperature_celsius | temperature_celsius`
# temperature_celsius = 20:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.3454 0.0469 370   7.363  <.0001

# temperature_celsius = 22:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.1945 0.0180 370  10.779  <.0001

# temperature_celsius = 24:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0802 0.0451 370   1.779  0.0760

# temperature_celsius = 26:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0191 0.0417 370   0.459  0.6469
  
#Results identical to using limited model.

pdf("JJM_full_mu.pdf",height=5,width=5)
ggplot(grs_ax , aes(x=as.factor(temperature_celsius), y=exponential , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Exponential~(d^-1)))+
  xlab(expression(paste("Temperature ("^o*"C)")))+
  scale_y_continuous(breaks=(seq(0, 1.6, 0.2)), limits = c(0, 1.6)) +
  theme_classic()+
  facet_grid(.~strain,labeller=as_labeller(c(CC9311="Synechococcus",MIT9312="Prochlorococcus")))+
  scale_color_manual(values=c("CC9311"="pink","MIT9312"="lightgreen"))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.text.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=12))+
  theme(strip.text.x=element_text(size=12))+
  theme(legend.position = "none")
dev.off()


###############################################################

##for malthusian growth rates values for each experimental condition

#Remove outliers

remove_outliers <- function(x,a,b, na.rm = TRUE, ...) {
  qnt <- quantile(x, probs=c(a, b), na.rm = na.rm, ...)
  y <- x
  y[x < qnt[1]] <- NA
  y[x > qnt[2]] <- NA
  y
}

grs_am<-grs_a %>%
	group_by(strain) %>%
		mutate(malthusian = remove_outliers(malthusian,.025,.975))

grs_am<-subset(grs_am,malthusian!="NA")

#malthusian vs. phosphate

p_n_df_all<-subset(grs_am,light_condition=="regular"&temperature_celsius=="22")

model_m_phosphate<-lm(malthusian~strain+P_N_ratio,data=p_n_df_all)

shapiro.test(resid(model_m_phosphate))
hist(resid(model_m_phosphate))
plot(fitted(model_m_phosphate),resid(model_m_phosphate))

boxcox<-boxcox(model_m_phosphate)
model.transform<-boxcox$x[which.max(boxcox$y)]

model_m_phosphate<-lm(malthusian^model.transform~strain+P_N_ratio,data=p_n_df_all)

shapiro.test(resid(model_m_phosphate))
hist(resid(model_m_phosphate))
plot(fitted(model_m_phosphate),resid(model_m_phosphate))

summary(model_m_phosphate)

emmeans(model_m_phosphate,pairwise~strain)

# $emmeans
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.627 0.0150 131    0.597    0.657
 # MIT9312  0.458 0.0158 131    0.426    0.489

# Results are averaged over the levels of: P_N_ratio 
# Confidence level used: 0.95 

# $contrasts
 # contrast         estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.169 0.0217 131   7.814  <.0001

# Results are averaged over the levels of: P_N_ratio 

#No effect of P; Syn always grows faster than Pro.

pdf("JJM_phosphate_m.pdf",height=5,width=5)
ggplot(p_n_df_all, aes(x=P_N_ratio, y=malthusian , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Malthusian~(d^-1)))+
  xlab(bquote(N:P~ratio))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1.5)) +
  scale_x_discrete(breaks=c("low","regular","high"), labels=c("160:1" , "16:1","1.6:1"))+
  theme_classic()+
  facet_grid(.~strain,labeller=as_labeller(c(CC9311="Synechococcus",MIT9312="Prochlorococcus")))+
  scale_color_manual(values=c("CC9311"="pink","MIT9312"="lightgreen"))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.text.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=12))+
  theme(strip.text.x=element_text(size=12))+
  theme(legend.position = "none")
dev.off()

#malthusian vs. light

light_df_all<- subset(grs_am,temperature_celsius=="22"&P_N_ratio=="regular")

model_m_light<-lm(malthusian~strain+light_condition,data=light_df_all)

shapiro.test(resid(model_m_light))
hist(resid(model_m_light))
plot(fitted(model_m_light),resid(model_m_light))

#Acceptable

summary(model_m_light)

#both significant; checking interaction

model_m_light.int<-lm(malthusian~strain*light_condition,data=light_df_all)

shapiro.test(resid(model_m_light.int))
hist(resid(model_m_light.int))
plot(fitted(model_m_light.int),resid(model_m_light.int))

#Acceptable

summary(model_m_light.int)

#Interaction significant.

est<-summary(emmeans(model_m_light.int, list(pairwise~strain|light_condition,pairwise~light_condition|strain)))
est

# $`emmeans of strain | light_condition`
# light_condition = low:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.784 0.0194 153    0.745    0.822
 # MIT9312  0.407 0.0224 153    0.363    0.451

# light_condition = regular:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.673 0.0190 153    0.635    0.710
 # MIT9312  0.548 0.0218 153    0.505    0.591

# light_condition = high:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.799 0.0173 153    0.765    0.833
 # MIT9312  0.519 0.0209 153    0.478    0.561

# Confidence level used: 0.95 

# $`pairwise differences of strain | light_condition`
# light_condition = low:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.377 0.0296 153  12.737  <.0001

# light_condition = regular:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.125 0.0290 153   4.305  <.0001

# light_condition = high:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.280 0.0272 153  10.294  <.0001


# $`emmeans of light_condition | strain`
# strain = CC9311:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.784 0.0194 153    0.745    0.822
 # regular          0.673 0.0190 153    0.635    0.710
 # high             0.799 0.0173 153    0.765    0.833

# strain = MIT9312:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.407 0.0224 153    0.363    0.451
 # regular          0.548 0.0218 153    0.505    0.591
 # high             0.519 0.0209 153    0.478    0.561

# Confidence level used: 0.95 

# $`pairwise differences of light_condition | strain`
# strain = CC9311:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular    0.1108 0.0271 153   4.082  0.0002
 # low - high      -0.0154 0.0260 153  -0.592  0.8245
 # regular - high  -0.1262 0.0257 153  -4.905  <.0001

# strain = MIT9312:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular   -0.1412 0.0313 153  -4.518  <.0001
 # low - high      -0.1126 0.0306 153  -3.677  0.0009
 # regular - high   0.0286 0.0302 153   0.947  0.6116

# P value adjustment: tukey method for comparing a family of 3 estimates 

#Syn always grows faster than Pro.
#For Syn, regular is significantly lower than low and high.
#For Pro, low is lower than high and regular.

###########################################################
#plotting all light conditions

pdf("JJM_light_m.pdf",height=5,width=5)
  ggplot(light_df_all, aes(x=light_condition, y=malthusian , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Malthusian~(d^-1)))+
  xlab(expression(paste("Light (",mu,"mol photons m"^{-2}*" s"^{-1}*")")))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1.5)) +
  scale_x_discrete(breaks=c("low","regular","high"), labels=c("11" , "88","127"))+
  theme_classic()+
  facet_grid(.~strain,labeller=as_labeller(c(CC9311="Synechococcus",MIT9312="Prochlorococcus")))+
  scale_color_manual(values=c("CC9311"="pink","MIT9312"="lightgreen"))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.text.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=12))+
  theme(strip.text.x=element_text(size=12))+
  theme(legend.position = "none")
dev.off()

##################################################
#temperature

temp_df_all<- subset(grs_am,light_condition=="regular"&P_N_ratio=="regular")

model_m_temp<-lm(malthusian~strain+temperature_celsius,data=temp_df_all)

shapiro.test(resid(model_m_temp))
hist(resid(model_m_temp))
plot(fitted(model_m_temp),resid(model_m_temp))

boxcox<-boxcox(model_m_temp,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model_m_temp<-lm(malthusian^model.transform~strain+temperature_celsius,data=temp_df_all)

shapiro.test(resid(model_m_temp))
hist(resid(model_m_temp))
plot(fitted(model_m_temp),resid(model_m_temp))

#Acceptable.

summary(model_m_temp)

#Both significant; checking for interactions.

model_m_temp.int<-lm(malthusian~strain*temperature_celsius,data=temp_df_all)

shapiro.test(resid(model_m_temp.int))
hist(resid(model_m_temp.int))
plot(fitted(model_m_temp.int),resid(model_m_temp.int))

boxcox<-boxcox(model_m_temp.int,lambda=seq(-5,5,.1))
model.transform.int<-boxcox$x[which.max(boxcox$y)]

model_m_temp.int<-lm(malthusian^model.transform.int~strain*temperature_celsius,data=temp_df_all)

shapiro.test(resid(model_m_temp.int))
hist(resid(model_m_temp.int))
plot(fitted(model_m_temp.int),resid(model_m_temp.int))

#Acceptable

summary(model_m_temp.int)

#strong interactions.

est<-summary(emmeans(model_m_temp.int,list(pairwise~strain|temperature_celsius,pairwise~temperature_celsius|strain)))
est$'emmeans of temperature | strain'[,c(3,6,7)]<-est$'emmeans of temperature | strain'[,c(3,6,7)]^(1/model.transform.int)
est$`emmeans of strain | temperature`[,c(3,6,7)]<-est$`emmeans of strain | temperature`[,c(3,6,7)]^(1/model.transform.int)
est

# $`emmeans of strain | temperature_celsius`
# temperature_celsius = 20:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.565 0.0281 161    0.509    0.620
 # MIT9312  0.207 0.0298 161    0.148    0.266

# temperature_celsius = 22:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.448 0.0228 161    0.403    0.493
 # MIT9312  0.298 0.0262 161    0.246    0.349

# temperature_celsius = 24:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.748 0.0274 161    0.694    0.802
 # MIT9312  0.603 0.0281 161    0.547    0.658

# temperature_celsius = 26:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.557 0.0268 161    0.505    0.610
 # MIT9312  0.510 0.0262 161    0.458    0.562

# Confidence level used: 0.95 

# $`pairwise differences of strain | temperature_celsius`
# temperature_celsius = 20:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.3578 0.0410 161   8.736  <.0001

# temperature_celsius = 22:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.1499 0.0347 161   4.321  <.0001

# temperature_celsius = 24:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.1450 0.0393 161   3.688  0.0003

# temperature_celsius = 26:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0473 0.0374 161   1.265  0.2077


# $`emmeans of temperature_celsius | strain`
# strain = CC9311:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.565 0.0281 161    0.509    0.620
 # 22                   0.448 0.0228 161    0.403    0.493
 # 24                   0.748 0.0274 161    0.694    0.802
 # 26                   0.557 0.0268 161    0.505    0.610

# strain = MIT9312:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.207 0.0298 161    0.148    0.266
 # 22                   0.298 0.0262 161    0.246    0.349
 # 24                   0.603 0.0281 161    0.547    0.658
 # 26                   0.510 0.0262 161    0.458    0.562

# Confidence level used: 0.95 

# $`pairwise differences of temperature_celsius | strain`
# strain = CC9311:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  0.11716 0.0362 161   3.235  0.0080
 # temperature_celsius20 - temperature_celsius24 -0.18300 0.0393 161  -4.656  <.0001
 # temperature_celsius20 - temperature_celsius26  0.00726 0.0388 161   0.187  0.9977
 # temperature_celsius22 - temperature_celsius24 -0.30016 0.0357 161  -8.417  <.0001
 # temperature_celsius22 - temperature_celsius26 -0.10990 0.0352 161  -3.126  0.0112
 # temperature_celsius24 - temperature_celsius26  0.19026 0.0383 161   4.963  <.0001

# strain = MIT9312:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22 -0.09078 0.0396 161  -2.291  0.1043
 # temperature_celsius20 - temperature_celsius24 -0.39586 0.0410 161  -9.665  <.0001
 # temperature_celsius20 - temperature_celsius26 -0.30323 0.0396 161  -7.654  <.0001
 # temperature_celsius22 - temperature_celsius24 -0.30508 0.0384 161  -7.940  <.0001
 # temperature_celsius22 - temperature_celsius26 -0.21245 0.0370 161  -5.743  <.0001
 # temperature_celsius24 - temperature_celsius26  0.09263 0.0384 161   2.411  0.0791

# P value adjustment: tukey method for comparing a family of 4 estimates 

# $`emmeans of strain | temperature`
# temperature_celsius = 20:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.762 0.0281 161    0.725    0.797
 # MIT9312  0.472 0.0298 161    0.403    0.532

# temperature_celsius = 22:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.682 0.0228 161    0.648    0.714
 # MIT9312  0.562 0.0262 161    0.513    0.606

# temperature_celsius = 24:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.871 0.0274 161    0.840    0.900
 # MIT9312  0.786 0.0281 161    0.750    0.820

# temperature_celsius = 26:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.757 0.0268 161    0.722    0.790
 # MIT9312  0.726 0.0262 161    0.690    0.760

# Confidence level used: 0.95 

#Syn grows faster than Pro except at the highest temperature where there is no difference.
#Syn grows faster at 20 than 22 but slower than at 24. Slower at 22 than 24 and 26. Slower at 26 than 24.
#Pro grows faster at 24 and 26 than 20 or 22; and no difference between 20 and 22 or 24 and 26.

pdf("JJM_temp_m.pdf",height=5,width=5)
  ggplot(temp_df_all, aes(x=temperature_celsius , y=malthusian , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Malthusian~(d^-1)))+
  xlab(expression(paste("Temperature ("^o*"C)")))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1.4)) +
  theme_classic()+
  facet_grid(.~strain,labeller=as_labeller(c(CC9311="Synechococcus",MIT9312="Prochlorococcus")))+
  scale_color_manual(values=c("CC9311"="pink","MIT9312"="lightgreen"))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.text.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=12))+
  theme(strip.text.x=element_text(size=12))+
  theme(legend.position = "none")
dev.off()

############################# evolution cultures #####################

model_m_evolved<-lm(malthusian~strain+status,data=grs_e)

shapiro.test(resid(model_m_evolved))
hist(resid(model_m_evolved))
plot(fitted(model_m_evolved),resid(model_m_evolved))

#Acceptable

summary(model_m_evolved)

#All significant, checking for interaction

model_m_evolved.int<-lm(malthusian~strain*status,data=grs_e)

shapiro.test(resid(model_m_evolved.int))
hist(resid(model_m_evolved.int))
plot(fitted(model_m_evolved.int),resid(model_m_evolved.int))

#Acceptable

summary(model_m_evolved.int)

#interaction NOT significant

est<-emmeans(model_m_evolved,list(pairwise~strain,pairwise~status))
est

# # $`emmeans of strain`
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.828 0.0265 159    0.776    0.880
 # MIT9312  0.655 0.0305 159    0.595    0.715

# Results are averaged over the levels of: status 
# Confidence level used: 0.95 

# $`pairwise differences of strain`
 # 1                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.173 0.0404 159   4.282  <.0001

# Results are averaged over the levels of: status 

# $`emmeans of status`
 # status           emmean     SE  df lower.CL upper.CL
 # ancestral         0.597 0.0352 159    0.528    0.667
 # evolved_ambient   0.843 0.0343 159    0.776    0.911
 # evolved_elevated  0.784 0.0349 159    0.715    0.853

# Results are averaged over the levels of: strain 
# Confidence level used: 0.95 

# $`pairwise differences of status`
 # 1                                  estimate     SE  df t.ratio p.value
 # ancestral - evolved_ambient         -0.2463 0.0490 159  -5.030  <.0001
 # ancestral - evolved_elevated        -0.1872 0.0494 159  -3.790  0.0006
 # evolved_ambient - evolved_elevated   0.0591 0.0487 159   1.212  0.4476

# Results are averaged over the levels of: strain 
# P value adjustment: tukey method for comparing a family of 3 estimates 

#Syn grows faster than pro. Evolved cultures grow faster than ancestral ones.

#plotting all evolved

pdf("JJM_evolved_m.pdf",height=5,width=5)
  ggplot(grs_e, aes(x=status, y=malthusian , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Malthusian~(d^-1)))+
  xlab(bquote(Evolutionary~Condition))+
  scale_y_continuous(breaks=(seq(0, 2.2, 0.2)), limits = c(0, 2.2)) +
  scale_x_discrete(breaks=c("ancestral","evolved_ambient","evolved_elevated"), labels=c("Ancestral" , "400 ppm","800 ppm"))+
  theme_classic()+
  facet_grid(.~strain,labeller=as_labeller(c(CC9311="Synechococcus",MIT9312="Prochlorococcus")))+
  scale_color_manual(values=c("CC9311"="pink","MIT9312"="lightgreen"))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.text.x=element_text(size=10))+
  theme(axis.text.y=element_text(size=10))+
  theme(strip.text.x=element_text(size=10))+
  theme(legend.position = "none")
dev.off()

#Complete model for malthusian growth rates

bigmodel_m<-lm(malthusian~strain+P_N_ratio+light_condition+temperature_celsius,data=grs_am)

shapiro.test(resid(bigmodel_m))
hist(resid(bigmodel_m))
plot(fitted(bigmodel_m),resid(bigmodel_m))

boxcox<-boxcox(bigmodel_m,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

bigmodel_m<-lm(malthusian^model.transform~strain+P_N_ratio+light_condition+temperature_celsius,data=grs_am)

shapiro.test(resid(bigmodel_m))
hist(resid(bigmodel_m))
plot(fitted(bigmodel_m),resid(bigmodel_m))

#Acceptable

summary(bigmodel_m)

#strain, light, and temperature come out as significant. Running simplified model.

bigmodel_m<-lm(malthusian~strain+light_condition+temperature_celsius,data=grs_am)

shapiro.test(resid(bigmodel_m))
hist(resid(bigmodel_m))
plot(fitted(bigmodel_m),resid(bigmodel_m))

boxcox<-boxcox(bigmodel_m,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

bigmodel_m<-lm(malthusian^model.transform~strain+light_condition+temperature_celsius,data=grs_am)

shapiro.test(resid(bigmodel_m))
hist(resid(bigmodel_m))
plot(fitted(bigmodel_m),resid(bigmodel_m))

#Acceptable

summary(bigmodel_m)

#All still significant, checking for interactions

bigmodel_m.st<-lm(malthusian^model.transform~strain*temperature_celsius+light_condition,data=grs_am)
bigmodel_m.sl<-lm(malthusian^model.transform~strain*light_condition+temperature_celsius,data=grs_am)
bigmodel_m.3w<-lm(malthusian^model.transform~strain*(temperature_celsius+light_condition),data=grs_am)

BIC(bigmodel_m.st,bigmodel_m.sl,bigmodel_m.3w)

#The 3-way interaction is best!

summary(bigmodel_m.3w)

est<-summary(emmeans(bigmodel_m.3w,list(pairwise~temperature_celsius|strain,pairwise~strain|temperature_celsius,pairwise~light_condition|strain,pairwise~strain|light_condition)))
est$'emmeans of temperature_celsius | strain'[,c(3,6,7)]<-est$'emmeans of temperature_celsius | strain'[,c(3,6,7)]^(1/model.transform)
est$`emmeans of strain | temperature_celsius`[,c(3,6,7)]<-est$`emmeans of strain | temperature_celsius`[,c(3,6,7)]^(1/model.transform)
est$`emmeans of strain | light_condition`[,c(3,6,7)]<-est$`emmeans of strain | light_condition`[,c(3,6,7)]^(1/model.transform)
est$`emmeans of light_condition | strain`[,c(3,6,7)]<-est$`emmeans of light_condition | strain`[,c(3,6,7)]^(1/model.transform)
est

# $`emmeans of temperature_celsius | strain`
# strain = CC9311:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.817 0.0316 349    0.774    0.858
 # 22                   0.768 0.0115 349    0.751    0.783
 # 24                   0.921 0.0310 349    0.882    0.958
 # 26                   0.810 0.0304 349    0.769    0.850

# strain = MIT9312:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.400 0.0339 349    0.320    0.471
 # 22                   0.504 0.0133 349    0.479    0.529
 # 24                   0.738 0.0325 349    0.690    0.783
 # 26                   0.671 0.0308 349    0.623    0.717

# Results are averaged over the levels of: light_condition 
# Confidence level used: 0.95 

# $`pairwise differences of temperature_celsius | strain`
# strain = CC9311:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  0.07128 0.0318 349   2.243  0.1139
 # temperature_celsius20 - temperature_celsius24 -0.16027 0.0395 349  -4.059  0.0004
 # temperature_celsius20 - temperature_celsius26  0.00963 0.0390 349   0.247  0.9947
 # temperature_celsius22 - temperature_celsius24 -0.23156 0.0311 349  -7.434  <.0001
 # temperature_celsius22 - temperature_celsius26 -0.06166 0.0306 349  -2.017  0.1835
 # temperature_celsius24 - temperature_celsius26  0.16990 0.0385 349   4.412  0.0001

# strain = MIT9312:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22 -0.10116 0.0337 349  -3.003  0.0151
 # temperature_celsius20 - temperature_celsius24 -0.38544 0.0411 349  -9.368  <.0001
 # temperature_celsius20 - temperature_celsius26 -0.29707 0.0398 349  -7.465  <.0001
 # temperature_celsius22 - temperature_celsius24 -0.28429 0.0323 349  -8.814  <.0001
 # temperature_celsius22 - temperature_celsius26 -0.19591 0.0305 349  -6.419  <.0001
 # temperature_celsius24 - temperature_celsius26  0.08837 0.0386 349   2.290  0.1024

# Results are averaged over the levels of: light_condition 
# P value adjustment: tukey method for comparing a family of 4 estimates 

# $`emmeans of strain | temperature_celsius`
# temperature_celsius = 20:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.817 0.0316 349    0.774    0.858
 # MIT9312  0.400 0.0339 349    0.320    0.471

# temperature_celsius = 22:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.768 0.0115 349    0.751    0.783
 # MIT9312  0.504 0.0133 349    0.479    0.529

# temperature_celsius = 24:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.921 0.0310 349    0.882    0.958
 # MIT9312  0.738 0.0325 349    0.690    0.783

# temperature_celsius = 26:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.810 0.0304 349    0.769    0.850
 # MIT9312  0.671 0.0308 349    0.623    0.717

# Results are averaged over the levels of: light_condition 
# Confidence level used: 0.95 

# $`pairwise differences of strain | temperature_celsius`
# temperature_celsius = 20:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.498 0.0464 349  10.737  <.0001

# temperature_celsius = 22:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.326 0.0176 349  18.518  <.0001

# temperature_celsius = 24:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.273 0.0449 349   6.076  <.0001

# temperature_celsius = 26:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.191 0.0433 349   4.423  <.0001

# Results are averaged over the levels of: light_condition 

# $`emmeans of light_condition | strain`
# strain = CC9311:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.848 0.0283 349    0.811    0.885
 # regular          0.775 0.0125 349    0.758    0.792
 # high             0.865 0.0264 349    0.831    0.898

# strain = MIT9312:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.510 0.0317 349    0.448    0.566
 # regular          0.644 0.0128 349    0.624    0.664
 # high             0.608 0.0303 349    0.557    0.656

# Results are averaged over the levels of: temperature_celsius 
# Confidence level used: 0.95 

# $`pairwise differences of light_condition | strain`
# strain = CC9311:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular    0.1075 0.0274 349   3.915  0.0003
 # low - high      -0.0254 0.0312 349  -0.812  0.6960
 # regular - high  -0.1328 0.0254 349  -5.230  <.0001

# strain = MIT9312:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular   -0.1553 0.0311 349  -5.000  <.0001
 # low - high      -0.1111 0.0368 349  -3.017  0.0077
 # regular - high   0.0442 0.0296 349   1.494  0.2949

# Results are averaged over the levels of: temperature_celsius 
# P value adjustment: tukey method for comparing a family of 3 estimates 

# $`emmeans of strain | light_condition`
# light_condition = low:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.848 0.0283 349    0.811    0.885
 # MIT9312  0.510 0.0317 349    0.448    0.566

# light_condition = regular:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.775 0.0125 349    0.758    0.792
 # MIT9312  0.644 0.0128 349    0.624    0.664

# light_condition = high:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.865 0.0264 349    0.831    0.898
 # MIT9312  0.608 0.0303 349    0.557    0.656

# Results are averaged over the levels of: temperature_celsius 
# Confidence level used: 0.95 

# $`pairwise differences of strain | light_condition`
# light_condition = low:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.438 0.0426 349  10.296  <.0001

# light_condition = regular:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.176 0.0179 349   9.814  <.0001

# light_condition = high:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.352 0.0402 349   8.778  <.0001

# Results are averaged over the levels of: temperature_celsius 

#Syn grows faster at 24 than 20, 22, or 26; no difference between the others
#Pro grows faster at 24 and 26 than 20 or 22; faster at 22 than 20, no diff between 24 and 26.
#Syn grows faster than Pro at all temperatures.
#Syn grows slower at regular than low or high light.
#Pro grows slower at low than regular or high right.
#Syn grows faster than Pro at all light conditions.

#These are kind of weird because of no temp x light experiments, but they are consistent with the separate analyses more or less.
