library(tidyverse)
library(MASS)
library(emmeans)

#Code for analyzing two-way Pro or Syn + Alteromonas Fv/Fm


#making the two-way growth rates plots followed by statistical analysis

fv_fm <- read.csv("Universal_data_single.csv",header=TRUE,stringsAsFactors=TRUE)
fv_fm<-subset(fv_fm,fv_fm!="NA")
fv_fm <- mutate(fv_fm, 
                             P_N_ratio = factor(P_N_ratio, levels=c("low", "regular", "high")),
                             light_condition = factor(light_condition, levels=c("low", "regular", "high")),
                             temperature_celsius = factor(temperature_celsius, levels=c("20", "22", "24","26")))

fv_fm$mt_st<-fv_fm$fmd_fo_fmd/fv_fm$fv_fm

fv_fm_ancestral <- fv_fm %>% filter(!status %in%
                                                                c("evolved_ambient", "evolved_elevated"))

#for each growth condition, doing Fv/Fm and then Fv/Fm(mt), then ratio of the two

#phosphate

#Subsetting to obtain just P_N data

fv_fm_P <- fv_fm_ancestral %>%
  filter(!light_condition %in% c("high","low")) %>% 
  filter(!temperature_celsius %in% c("24","26","20"))

#statistical analysis for fv_fm data according to categorical variable

model_P <- lm(fv_fm ~  P_N_ratio+strain,
              data = fv_fm_P)

shapiro.test(resid(model_P))
plot(fitted(model_P),resid(model_P))

#Acceptable fit

summary(model_P)

#Effect of both P and strain; trying interaction

model_P_int <- lm(fv_fm ~  P_N_ratio*strain,
              data = fv_fm_P)

shapiro.test(resid(model_P_int))
plot(fitted(model_P_int),resid(model_P_int))

#Acceptable fit

summary(model_P_int)

anova(model_P,model_P_int)

#Interaction superior.

emmeans_model_P <- emmeans(model_P_int, list(pairwise ~ strain|P_N_ratio,pairwise~P_N_ratio|strain))
emmeans_model_P

# $`emmeans of strain | P_N_ratio`
# P_N_ratio = low:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.527 0.0201 128    0.487    0.567
 # MIT9312  0.443 0.0226 128    0.398    0.487

# P_N_ratio = regular:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.542 0.0163 128    0.510    0.574
 # MIT9312  0.468 0.0183 128    0.432    0.504

# P_N_ratio = high:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.636 0.0172 128    0.602    0.670
 # MIT9312  0.466 0.0187 128    0.429    0.503

# Confidence level used: 0.95 

# $`pairwise differences of strain | P_N_ratio`
# P_N_ratio = low:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0847 0.0302 128   2.800  0.0059

# P_N_ratio = regular:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0742 0.0245 128   3.034  0.0029

# P_N_ratio = high:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.1703 0.0254 128   6.711  <.0001


# $`emmeans of P_N_ratio | strain`
# strain = CC9311:
 # P_N_ratio emmean     SE  df lower.CL upper.CL
 # low        0.527 0.0201 128    0.487    0.567
 # regular    0.542 0.0163 128    0.510    0.574
 # high       0.636 0.0172 128    0.602    0.670

# strain = MIT9312:
 # P_N_ratio emmean     SE  df lower.CL upper.CL
 # low        0.443 0.0226 128    0.398    0.487
 # regular    0.468 0.0183 128    0.432    0.504
 # high       0.466 0.0187 128    0.429    0.503

# Confidence level used: 0.95 

# $`pairwise differences of P_N_ratio | strain`
# strain = CC9311:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular  -0.01475 0.0258 128  -0.571  0.8359
 # low - high     -0.10926 0.0264 128  -4.133  0.0002
 # regular - high -0.09450 0.0237 128  -3.995  0.0003

# strain = MIT9312:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular  -0.02527 0.0291 128  -0.869  0.6606
 # low - high     -0.02371 0.0293 128  -0.809  0.6984
 # regular - high  0.00155 0.0261 128   0.059  0.9981

# P value adjustment: tukey method for comparing a family of 3 estimates 
 
#Fv/Fm higher for Syn at all P_N ratios.
#Within Syn, high P_N ratio had significantly higher Fv/Fm; no effect on Pro Fv/FM.

#make the figure for only phosphate data
pdf(file="JJM_phosphate_fvfm.pdf",width=5,height=5)
ggplot(fv_fm_P, aes(x=P_N_ratio , y=fv_fm , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm))+
  xlab(bquote(N:P~ratio))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1)) +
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

model_P <- lm(fmd_fo_fmd ~  P_N_ratio+strain,
              data = fv_fm_P)

shapiro.test(resid(model_P))
plot(fitted(model_P),resid(model_P))

#Acceptable fit

summary(model_P)

#Effect of both P and strain; trying interaction

model_P_int <- lm(fmd_fo_fmd ~  P_N_ratio*strain,
              data = fv_fm_P)

shapiro.test(resid(model_P_int))
plot(fitted(model_P_int),resid(model_P_int))

#Acceptable fit

summary(model_P_int)

anova(model_P,model_P_int)

#Interaction superior.

emmeans_model_P <- emmeans(model_P_int, list(pairwise ~ strain|P_N_ratio,pairwise~P_N_ratio|strain))
emmeans_model_P

# $`emmeans of strain | P_N_ratio`
# P_N_ratio = low:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.528 0.0204 128    0.488    0.568
 # MIT9312  0.476 0.0229 128    0.430    0.521

# P_N_ratio = regular:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.565 0.0165 128    0.532    0.597
 # MIT9312  0.508 0.0185 128    0.472    0.545

# P_N_ratio = high:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.652 0.0174 128    0.618    0.687
 # MIT9312  0.508 0.0189 128    0.470    0.545

# Confidence level used: 0.95 

# $`pairwise differences of strain | P_N_ratio`
# P_N_ratio = low:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0523 0.0306 128   1.705  0.0906

# P_N_ratio = regular:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0566 0.0248 128   2.286  0.0239

# P_N_ratio = high:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.1448 0.0257 128   5.633  <.0001


# $`emmeans of P_N_ratio | strain`
# strain = CC9311:
 # P_N_ratio emmean     SE  df lower.CL upper.CL
 # low        0.528 0.0204 128    0.488    0.568
 # regular    0.565 0.0165 128    0.532    0.597
 # high       0.652 0.0174 128    0.618    0.687

# strain = MIT9312:
 # P_N_ratio emmean     SE  df lower.CL upper.CL
 # low        0.476 0.0229 128    0.430    0.521
 # regular    0.508 0.0185 128    0.472    0.545
 # high       0.508 0.0189 128    0.470    0.545

# Confidence level used: 0.95 

# $`pairwise differences of P_N_ratio | strain`
# strain = CC9311:
 # 2               estimate     SE  df t.ratio p.value
 # low - regular  -0.036718 0.0262 128  -1.402  0.3429
 # low - high     -0.124455 0.0268 128  -4.647  <.0001
 # regular - high -0.087737 0.0240 128  -3.661  0.0011

# strain = MIT9312:
 # 2               estimate     SE  df t.ratio p.value
 # low - regular  -0.032344 0.0294 128  -1.098  0.5168
 # low - high     -0.031945 0.0297 128  -1.075  0.5312
 # regular - high  0.000399 0.0265 128   0.015  0.9999

# P value adjustment: tukey method for comparing a family of 3 estimates 
 
#Fv/Fm higher for Syn at regular and high but not at low.
#Within Syn, high P_N ratio had significantly higher Fv/Fm; no effect on Pro Fv/FM.

#make the figure for only phosphate data
pdf(file="JJM_phosphate_fvfm_mt.pdf",width=5,height=5)
ggplot(fv_fm_P, aes(x=P_N_ratio , y=fmd_fo_fmd , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm~(MT)))+
  xlab(bquote(N:P~ratio))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1)) +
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

model_P <- lm(mt_st ~  P_N_ratio+strain,
              data = fv_fm_P)

shapiro.test(resid(model_P))
hist(resid(model_P))
plot(fitted(model_P),resid(model_P))

#Wonky, adjusting

boxcox<-boxcox(model_P,lambda=seq(-15,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model_P <- lm(mt_st^model.transform ~  P_N_ratio+strain,
              data = fv_fm_P)

shapiro.test(resid(model_P))
hist(resid(model_P))
plot(fitted(model_P),resid(model_P))

#much better

summary(model_P)

#Effect of strain only

emmeans_model_P <- summary(emmeans(model_P, pairwise ~ strain))
emmeans_model_P$emmeans[,c(2,5,6)]<-emmeans_model_P$emmeans[,c(2,5,6)]^(1/model.transform)
emmeans_model_P

# $emmeans
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311    1.02 0.0379 130     1.04    0.998
 # MIT9312   1.16 0.0421 130     1.20    1.115

# Results are averaged over the levels of: P_N_ratio 
# Confidence level used: 0.95 

# $contrasts
 # contrast         estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.347 0.0562 130   6.169  <.0001

# Results are averaged over the levels of: P_N_ratio 

#Ratio is always lower for CC9311

#make the figure for only phosphate data
pdf(file="JJM_phosphate_mtst.pdf",width=5,height=5)
ggplot(fv_fm_P, aes(x=P_N_ratio , y=mt_st , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm~(MT/ST)))+
  xlab(bquote(N:P~ratio))+
  scale_y_continuous(breaks=(seq(0.75, 2, 0.25)), limits = c(0.75, 2)) +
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

fv_fm_light <- fv_fm_ancestral %>%
  filter(!P_N_ratio %in% c("high","low")) %>% 
  filter(!temperature_celsius %in% c("24","26","20"))

model_light <- lm(fv_fm ~  light_condition+strain,
                  data = fv_fm_light)

shapiro.test(resid(model_light))
plot(fitted(model_light),resid(model_light))

#Acceptable fit

summary(model_light)

#Both factors significant, checking interaction

model_light_int <- lm(fv_fm ~  strain*light_condition,
                  data = fv_fm_light)

shapiro.test(resid(model_light_int))
plot(fitted(model_light_int),resid(model_light_int))

anova(model_light,model_light_int)

#non-interaction model superior

#emmeans
emmeans_model_light <- emmeans(model_light, list(pairwise~strain|light_condition,pairwise~light_condition|strain))
emmeans_model_light

# $`emmeans of strain | light_condition`
# light_condition = low:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.600 0.0152 161    0.570    0.630
 # MIT9312  0.521 0.0171 161    0.487    0.555

# light_condition = regular:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.544 0.0160 161    0.512    0.575
 # MIT9312  0.465 0.0169 161    0.432    0.499

# light_condition = high:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.491 0.0150 161    0.462    0.521
 # MIT9312  0.412 0.0167 161    0.379    0.445

# Confidence level used: 0.95 

# $`pairwise differences of strain | light_condition`
# light_condition = low:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0788 0.0163 161   4.832  <.0001

# light_condition = regular:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0788 0.0163 161   4.832  <.0001

# light_condition = high:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0788 0.0163 161   4.832  <.0001


# $`emmeans of light_condition | strain`
# strain = CC9311:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.600 0.0152 161    0.570    0.630
 # regular          0.544 0.0160 161    0.512    0.575
 # high             0.491 0.0150 161    0.462    0.521

# strain = MIT9312:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.521 0.0171 161    0.487    0.555
 # regular          0.465 0.0169 161    0.432    0.499
 # high             0.412 0.0167 161    0.379    0.445

# Confidence level used: 0.95 

# $`pairwise differences of light_condition | strain`
# strain = CC9311:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular    0.0557 0.0199 161   2.803  0.0156
 # low - high       0.1086 0.0193 161   5.621  <.0001
 # regular - high   0.0529 0.0196 161   2.696  0.0211

# strain = MIT9312:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular    0.0557 0.0199 161   2.803  0.0156
 # low - high       0.1086 0.0193 161   5.621  <.0001
 # regular - high   0.0529 0.0196 161   2.696  0.0211

# P value adjustment: tukey method for comparing a family of 3 estimates 

#Syn has higher Fv/Fm than Pro at all light levels
#There are significant differences between all light treatments, as expected going down with increasing light

###############plotting only the light cultures
pdf("JJM_light_fvfm.pdf",height=5,width=5)
ggplot(fv_fm_light, aes(x=light_condition , y=fv_fm , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm))+
  xlab(expression(paste("Light (",mu,"mol photons m"^{-2}*" s"^{-1}*")")))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1)) +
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

model_light <- lm(fmd_fo_fmd ~  light_condition+strain,
                  data = fv_fm_light)

shapiro.test(resid(model_light))
plot(fitted(model_light),resid(model_light))

#Acceptable fit

summary(model_light)

#Both factors significant, checking interaction

model_light_int <- lm(fmd_fo_fmd ~  strain*light_condition,
                  data = fv_fm_light)

shapiro.test(resid(model_light_int))
plot(fitted(model_light_int),resid(model_light_int))

anova(model_light,model_light_int)

#non-interaction model superior

#emmeans
emmeans_model_light <- emmeans(model_light, list(pairwise~strain|light_condition,pairwise~light_condition|strain))
emmeans_model_light

# $`emmeans of strain | light_condition`
# light_condition = low:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.622 0.0139 161    0.594    0.649
 # MIT9312  0.562 0.0156 161    0.531    0.592

# light_condition = regular:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.566 0.0146 161    0.538    0.595
 # MIT9312  0.506 0.0154 161    0.476    0.537

# light_condition = high:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.513 0.0136 161    0.486    0.540
 # MIT9312  0.453 0.0152 161    0.422    0.483

# Confidence level used: 0.95 

# $`pairwise differences of strain | light_condition`
# light_condition = low:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0602 0.0149 161   4.043  0.0001

# light_condition = regular:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0602 0.0149 161   4.043  0.0001

# light_condition = high:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0602 0.0149 161   4.043  0.0001


# $`emmeans of light_condition | strain`
# strain = CC9311:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.622 0.0139 161    0.594    0.649
 # regular          0.566 0.0146 161    0.538    0.595
 # high             0.513 0.0136 161    0.486    0.540

# strain = MIT9312:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.562 0.0156 161    0.531    0.592
 # regular          0.506 0.0154 161    0.476    0.537
 # high             0.453 0.0152 161    0.422    0.483

# Confidence level used: 0.95 

# $`pairwise differences of light_condition | strain`
# strain = CC9311:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular    0.0554 0.0182 161   3.052  0.0075
 # low - high       0.1090 0.0176 161   6.177  <.0001
 # regular - high   0.0536 0.0179 161   2.991  0.0090

# strain = MIT9312:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular    0.0554 0.0182 161   3.052  0.0075
 # low - high       0.1090 0.0176 161   6.177  <.0001
 # regular - high   0.0536 0.0179 161   2.991  0.0090

# P value adjustment: tukey method for comparing a family of 3 estimates 

#Conclusions same as for Fv/Fm.

###############plotting only the light cultures
pdf("JJM_light_fvfm_mt.pdf",height=5,width=5)
ggplot(fv_fm_light, aes(x=light_condition , y=fmd_fo_fmd , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm~(MT)))+
  xlab(expression(paste("Light (",mu,"mol photons m"^{-2}*" s"^{-1}*")")))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1)) +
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

model_light <- lm(mt_st ~  light_condition+strain,
                  data = fv_fm_light)

shapiro.test(resid(model_light))
hist(resid(model_light))
plot(fitted(model_light),resid(model_light))

boxcox<-boxcox(model_light,lambda=seq(-15,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model_light <- lm(mt_st^model.transform ~  light_condition+strain,
                  data = fv_fm_light)

shapiro.test(resid(model_light))
hist(resid(model_light))
plot(fitted(model_light),resid(model_light))

#acceptable

summary(model_light)

#Only strain significant

#emmeans
emmeans_model_light <- summary(emmeans(model_light, pairwise~strain))
emmeans_model_light $emmeans[,c(2,5,6)]<-emmeans_model_light $emmeans[,c(2,5,6)]^(1/model.transform)
emmeans_model_light

# $emmeans
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311    1.02 0.0269 161     1.04     1.01
 # MIT9312   1.08 0.0325 161     1.11     1.06

# Results are averaged over the levels of: light_condition 
# Confidence level used: 0.95 

# $contrasts
 # contrast         estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.164 0.0422 161   3.886  0.0001

# Results are averaged over the levels of: light_condition 

#Syn is always lower

###############plotting only the light cultures
pdf("JJM_light_mtst.pdf",height=5,width=5)
ggplot(fv_fm_light, aes(x=light_condition , y=mt_st , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm~(MT/ST)))+
  xlab(expression(paste("Light (",mu,"mol photons m"^{-2}*" s"^{-1}*")")))+
  scale_y_continuous(breaks=(seq(0.75, 2, 0.25)), limits = c(0.75, 2)) +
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

fv_fm_temp <- fv_fm_ancestral %>%
  filter(!P_N_ratio %in% c("high","low")) %>% 
  filter(!light_condition %in% c("high","low"))

model_temperature <- lm(fv_fm ~  temperature_celsius+strain,
                        data = fv_fm_temp)

shapiro.test(resid(model_temperature))
plot(fitted(model_temperature),resid(model_temperature))

#Acceptable fit

summary(model_temperature)

#Both parameters are significant. Testing interaction.

model_temperature.int <- lm(fv_fm ~  temperature_celsius*strain,
                        data = fv_fm_temp)

shapiro.test(resid(model_temperature.int))
plot(fitted(model_temperature.int),resid(model_temperature.int))

#Acceptable fit

anova(model_temperature,model_temperature.int)

#Non-interaction model is superior.

#emmeans
emmeans_model_temp <- emmeans(model_temperature, list(pairwise~strain|temperature_celsius, pairwise ~ temperature_celsius|strain))
emmeans_model_temp

# $`emmeans of strain | temperature_celsius`
# temperature_celsius = 20:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.513 0.0165 161    0.481    0.546
 # MIT9312  0.395 0.0171 161    0.361    0.429

# temperature_celsius = 22:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.561 0.0138 161    0.534    0.589
 # MIT9312  0.443 0.0146 161    0.414    0.472

# temperature_celsius = 24:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.635 0.0157 161    0.604    0.666
 # MIT9312  0.517 0.0157 161    0.486    0.548

# temperature_celsius = 26:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.595 0.0157 161    0.564    0.626
 # MIT9312  0.477 0.0157 161    0.446    0.508

# Confidence level used: 0.95 

# $`pairwise differences of strain | temperature_celsius`
# temperature_celsius = 20:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.118 0.0139 161   8.521  <.0001

# temperature_celsius = 22:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.118 0.0139 161   8.521  <.0001

# temperature_celsius = 24:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.118 0.0139 161   8.521  <.0001

# temperature_celsius = 26:
 # 2                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.118 0.0139 161   8.521  <.0001


# $`emmeans of temperature_celsius | strain`
# strain = CC9311:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.513 0.0165 161    0.481    0.546
 # 22                   0.561 0.0138 161    0.534    0.589
 # 24                   0.635 0.0157 161    0.604    0.666
 # 26                   0.595 0.0157 161    0.564    0.626

# strain = MIT9312:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.395 0.0171 161    0.361    0.429
 # 22                   0.443 0.0146 161    0.414    0.472
 # 24                   0.517 0.0157 161    0.486    0.548
 # 26                   0.477 0.0157 161    0.446    0.508

# Confidence level used: 0.95 

# $`pairwise differences of temperature_celsius | strain`
# strain = CC9311:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  -0.0483 0.0197 161  -2.455  0.0711
 # temperature_celsius20 - temperature_celsius24  -0.1217 0.0208 161  -5.849  <.0001
 # temperature_celsius20 - temperature_celsius26  -0.0822 0.0208 161  -3.950  0.0007
 # temperature_celsius22 - temperature_celsius24  -0.0735 0.0188 161  -3.914  0.0008
 # temperature_celsius22 - temperature_celsius26  -0.0339 0.0188 161  -1.808  0.2732
 # temperature_celsius24 - temperature_celsius26   0.0395 0.0199 161   1.983  0.1988

# strain = MIT9312:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  -0.0483 0.0197 161  -2.455  0.0711
 # temperature_celsius20 - temperature_celsius24  -0.1217 0.0208 161  -5.849  <.0001
 # temperature_celsius20 - temperature_celsius26  -0.0822 0.0208 161  -3.950  0.0007
 # temperature_celsius22 - temperature_celsius24  -0.0735 0.0188 161  -3.914  0.0008
 # temperature_celsius22 - temperature_celsius26  -0.0339 0.0188 161  -1.808  0.2732
 # temperature_celsius24 - temperature_celsius26   0.0395 0.0199 161   1.983  0.1988

# P value adjustment: tukey method for comparing a family of 4 estimates

#Syn has higher Fv/Fm at all temperatures
#For both, 22 marginally > 20, 24 and 26 > 20, 24>22

#Make temperature plot

pdf("JJM_temp_fvfm.pdf",height=5,width=5)
ggplot(fv_fm_temp , aes(x=as.factor(temperature_celsius), y=fv_fm , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm))+
  xlab(expression(paste("Temperature ("^o*"C)")))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1)) +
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

model_temperature <- lm(fmd_fo_fmd ~  temperature_celsius+strain,
                        data = fv_fm_temp)

shapiro.test(resid(model_temperature))
plot(fitted(model_temperature),resid(model_temperature))

#Acceptable fit

summary(model_temperature)

#Both parameters are significant. Testing interaction.

model_temperature.int <- lm(fmd_fo_fmd ~  temperature_celsius*strain,
                        data = fv_fm_temp)

shapiro.test(resid(model_temperature.int))
hist(resid(model_temperature.int))
plot(fitted(model_temperature.int),resid(model_temperature.int))

anova(model_temperature,model_temperature.int)

#Non-interaction model is marginally superior anyway.

#emmeans
emmeans_model_temp <- emmeans(model_temperature, list(pairwise~strain|temperature_celsius, pairwise ~ temperature_celsius|strain))
emmeans_model_temp

# $`emmeans of strain | temperature_celsius`
# temperature_celsius = 20:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.549 0.0166 161    0.516    0.581
 # MIT9312  0.451 0.0173 161    0.417    0.485

# temperature_celsius = 22:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.583 0.0139 161    0.555    0.610
 # MIT9312  0.485 0.0147 161    0.456    0.514

# temperature_celsius = 24:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.651 0.0158 161    0.619    0.682
 # MIT9312  0.553 0.0158 161    0.522    0.584

# temperature_celsius = 26:
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.613 0.0158 161    0.581    0.644
 # MIT9312  0.515 0.0158 161    0.484    0.546

# Confidence level used: 0.95 

# $`pairwise differences of strain | temperature_celsius`
# temperature_celsius = 20:
 # 2                estimate    SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0977 0.014 161   6.978  <.0001

# temperature_celsius = 22:
 # 2                estimate    SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0977 0.014 161   6.978  <.0001

# temperature_celsius = 24:
 # 2                estimate    SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0977 0.014 161   6.978  <.0001

# temperature_celsius = 26:
 # 2                estimate    SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0977 0.014 161   6.978  <.0001


# $`emmeans of temperature_celsius | strain`
# strain = CC9311:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.549 0.0166 161    0.516    0.581
 # 22                   0.583 0.0139 161    0.555    0.610
 # 24                   0.651 0.0158 161    0.619    0.682
 # 26                   0.613 0.0158 161    0.581    0.644

# strain = MIT9312:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.451 0.0173 161    0.417    0.485
 # 22                   0.485 0.0147 161    0.456    0.514
 # 24                   0.553 0.0158 161    0.522    0.584
 # 26                   0.515 0.0158 161    0.484    0.546

# Confidence level used: 0.95 

# $`pairwise differences of temperature_celsius | strain`
# strain = CC9311:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  -0.0343 0.0198 161  -1.727  0.3129
 # temperature_celsius20 - temperature_celsius24  -0.1019 0.0210 161  -4.856  <.0001
 # temperature_celsius20 - temperature_celsius26  -0.0639 0.0210 161  -3.046  0.0143
 # temperature_celsius22 - temperature_celsius24  -0.0677 0.0189 161  -3.576  0.0026
 # temperature_celsius22 - temperature_celsius26  -0.0297 0.0189 161  -1.569  0.3994
 # temperature_celsius24 - temperature_celsius26   0.0380 0.0201 161   1.890  0.2366

# strain = MIT9312:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  -0.0343 0.0198 161  -1.727  0.3129
 # temperature_celsius20 - temperature_celsius24  -0.1019 0.0210 161  -4.856  <.0001
 # temperature_celsius20 - temperature_celsius26  -0.0639 0.0210 161  -3.046  0.0143
 # temperature_celsius22 - temperature_celsius24  -0.0677 0.0189 161  -3.576  0.0026
 # temperature_celsius22 - temperature_celsius26  -0.0297 0.0189 161  -1.569  0.3994
 # temperature_celsius24 - temperature_celsius26   0.0380 0.0201 161   1.890  0.2366

# P value adjustment: tukey method for comparing a family of 4 estimates 

#Syn has higher Fv/Fm at all temperatures
#For both 24/26 > 20, 24 > 22

#Make temperature plot

pdf("JJM_temp_fvfm_mt.pdf",height=5,width=5)
ggplot(fv_fm_temp , aes(x=as.factor(temperature_celsius), y=fmd_fo_fmd , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm~(MT)))+
  xlab(expression(paste("Temperature ("^o*"C)")))+
  scale_y_continuous(breaks=(seq(0, 1.4, 0.2)), limits = c(0, 1)) +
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

model_temperature <- lm(mt_st ~  temperature_celsius+strain,
                        data = fv_fm_temp)

shapiro.test(resid(model_temperature))
hist(resid(model_temperature))
plot(fitted(model_temperature),resid(model_temperature))

boxcox<-boxcox(model_temperature,lambda=seq(-15,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model_temperature <- lm(mt_st^model.transform ~  temperature_celsius+strain,
                        data = fv_fm_temp)

shapiro.test(resid(model_temperature))
hist(resid(model_temperature))
plot(fitted(model_temperature),resid(model_temperature))

#acceptable

summary(model_temperature)

#Both parameters are significant. Testing interaction.

model_temperature.int <- lm(mt_st ~  temperature_celsius*strain,
                        data = fv_fm_temp)

shapiro.test(resid(model_temperature.int))

boxcox<-boxcox(model_temperature.int,lambda=seq(-15,5,.1))
model.transform.int<-boxcox$x[which.max(boxcox$y)]

model_temperature.int <- lm(mt_st^model.transform.int ~  temperature_celsius*strain,
                        data = fv_fm_temp)

shapiro.test(resid(model_temperature.int))
hist(resid(model_temperature.int))
plot(fitted(model_temperature.int),resid(model_temperature.int))

#Acceptable fit

anova(model_temperature,model_temperature.int)

#Interaction model is superior.

#emmeans
emmeans_model_temp <- summary(emmeans(model_temperature.int, list(pairwise~strain, pairwise ~ temperature_celsius|strain)))
emmeans_model_temp $'emmeans of strain'[,c(2,5,6)]<-emmeans_model_temp $`emmeans of strain`[,c(2,5,6)]^(1/model.transform)
emmeans_model_temp $`emmeans of temperature_celsius | strain`[,c(3,6,7)]<-emmeans_model_temp $`emmeans of temperature_celsius | strain`[,c(3,6,7)]^(1/model.transform)
emmeans_model_temp

# $`emmeans of strain`
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311    1.02 0.0356 158     1.03     1.01
 # MIT9312   1.07 0.0377 158     1.09     1.06

# Results are averaged over the levels of: temperature_celsius 
# Confidence level used: 0.95 

# $`pairwise differences of strain`
 # 1                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.324 0.0518 158   6.256  <.0001

# Results are averaged over the levels of: temperature_celsius 

# $`emmeans of temperature_celsius | strain`
# strain = CC9311:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                    1.04 0.0754 158     1.07    1.016
 # 22                    1.02 0.0611 158     1.03    1.001
 # 24                    1.01 0.0735 158     1.03    0.994
 # 26                    1.00 0.0735 158     1.02    0.986

# strain = MIT9312:
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                    1.08 0.0849 158     1.14    1.048
 # 22                    1.06 0.0686 158     1.10    1.039
 # 24                    1.05 0.0735 158     1.08    1.025
 # 26                    1.09 0.0735 158     1.14    1.060

# Confidence level used: 0.95 

# $`pairwise differences of temperature_celsius | strain`
# strain = CC9311:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  -0.1502 0.0971 158  -1.547  0.4119
 # temperature_celsius20 - temperature_celsius24  -0.1900 0.1050 158  -1.804  0.2754
 # temperature_celsius20 - temperature_celsius26  -0.2594 0.1050 158  -2.462  0.0700
 # temperature_celsius22 - temperature_celsius24  -0.0398 0.0956 158  -0.417  0.9755
 # temperature_celsius22 - temperature_celsius26  -0.1092 0.0956 158  -1.142  0.6639
 # temperature_celsius24 - temperature_celsius26  -0.0694 0.1040 158  -0.667  0.9094

# strain = MIT9312:
 # 2                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  -0.0839 0.1090 158  -0.769  0.8684
 # temperature_celsius20 - temperature_celsius24  -0.1666 0.1120 158  -1.483  0.4500
 # temperature_celsius20 - temperature_celsius26   0.0394 0.1120 158   0.351  0.9851
 # temperature_celsius22 - temperature_celsius24  -0.0827 0.1010 158  -0.822  0.8438
 # temperature_celsius22 - temperature_celsius26   0.1233 0.1010 158   1.227  0.6109
 # temperature_celsius24 - temperature_celsius26   0.2060 0.1040 158   1.981  0.1995

# P value adjustment: tukey method for comparing a family of 4 estimates 

#Pro has higher MT/ST ratio. No effect of Temp after correcting for multiple comparisons.

#Make temperature plot

pdf("JJM_temp_mtst.pdf",height=5,width=5)
ggplot(fv_fm_temp , aes(x=as.factor(temperature_celsius), y=mt_st , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm~(MT/ST)))+
  xlab(expression(paste("Temperature ("^o*"C)")))+
  scale_y_continuous(breaks=(seq(0.75, 2, 0.25)), limits = c(0.75, 2)) +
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

fv_fm_evolved <-  fv_fm %>% 
  filter (!phosphate_um %in% c("20","0.2")) %>% filter(!temperature_celsius %in% c("24","26","20")) %>%
  filter(!light_um %in% c("127","11"))%>% filter(!status %in% c("ancestral"))

fv_fm_ancestral_standard  <-  fv_fm %>% 
  filter (!phosphate_um %in% c("20","0.2")) %>% filter(!temperature_celsius %in% c("24","26","20")) %>%
  filter(!light_um %in% c("127","11"))%>% 
  filter(!status %in% c("evolved_ambient", "evolved_elevated"))

fv_fm_evolved_ancestral <- rbind(fv_fm_evolved,
                                              fv_fm_ancestral_standard)%>%
  mutate(., status = factor(status, levels=c("ancestral", "evolved_ambient","evolved_elevated")))

model.evolved <- lm(fv_fm ~  status+strain,
                    data = fv_fm_evolved_ancestral)

shapiro.test(resid(model.evolved))
hist(resid(model.evolved))
plot(fitted(model.evolved),resid(model.evolved))

summary(model.evolved)

#Acceptable fit and NEITHER parameter significant.

pdf("JJM_evolved_fvfm.pdf",height=5,width=5)
ggplot(fv_fm_evolved_ancestral, aes(x=status , y=fv_fm , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm))+
  xlab(bquote(Evolutionary~Condition))+
  scale_y_continuous(breaks=(seq(0, 2.2, 0.2)), limits = c(0, 1)) +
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

model.evolved <- lm(fmd_fo_fmd ~  status+strain,
                    data = fv_fm_evolved_ancestral)

shapiro.test(resid(model.evolved))
hist(resid(model.evolved))
plot(fitted(model.evolved),resid(model.evolved))

summary(model.evolved)

#Acceptable fit and NEITHER parameter significant.

pdf("JJM_evolved_fvfm_mt.pdf",height=5,width=5)
ggplot(fv_fm_evolved_ancestral, aes(x=status , y=fmd_fo_fmd , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm~(MT)))+
  xlab(bquote(Evolutionary~Condition))+
  scale_y_continuous(breaks=(seq(0, 2.2, 0.2)), limits = c(0, 1)) +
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

model.evolved <- lm(mt_st ~  status+strain,
                    data = fv_fm_evolved_ancestral)

shapiro.test(resid(model.evolved))
hist(resid(model.evolved))
plot(fitted(model.evolved),resid(model.evolved))

boxcox<-boxcox(model.evolved,lambda=seq(-15,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

model.evolved <- lm(mt_st^model.transform ~  status+strain,
                    data = fv_fm_evolved_ancestral)

shapiro.test(resid(model.evolved))
hist(resid(model.evolved))
plot(fitted(model.evolved),resid(model.evolved))

summary(model.evolved)

#Neither parameter significant

pdf("JJM_evolved_mtst.pdf",height=5,width=5)
ggplot(fv_fm_evolved_ancestral, aes(x=status , y=mt_st , color=strain)) +
  geom_boxplot(lwd=1) +
  geom_jitter(shape=19)+
  labs(title= NULL,
       x=NULL,
       y=NULL) +
  ylab(bquote(Fv/Fm~(MT/ST)))+
  xlab(bquote(Evolutionary~Condition))+
  scale_y_continuous(breaks=(seq(0.75, 2, 0.25)), limits = c(0.75, 2)) +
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

#statistical analysis
#all data together (ancestral)

#quantitative independent variables

bigmodel<-lm(fv_fm~strain+phosphate_um+light_um+temperature_kelvin,data=fv_fm_ancestral)

shapiro.test(resid(bigmodel))
hist(resid(bigmodel))
plot(fitted(bigmodel),resid(bigmodel))

#Acceptable fit

summary(bigmodel)

# Everything is significant (lol)
#Only interactions with strain can be analyzed because factorial experiment not performed.

bigmodel.sp<-lm(fv_fm~strain*phosphate_um+light_um+temperature_kelvin,data=fv_fm_ancestral)
bigmodel.sl<-lm(fv_fm~strain*light_um+phosphate_um+temperature_kelvin,data=fv_fm_ancestral)
bigmodel.st<-lm(fv_fm~strain*temperature_kelvin+phosphate_um+light_um,data=fv_fm_ancestral)

summary(bigmodel.sp)
summary(bigmodel.sl)
summary(bigmodel.st)

#Interaction significant with phosphate and light, but not temperature

bigmodel.int<-lm(fv_fm~strain*(phosphate_um+light_um)+temperature_kelvin,data=fv_fm_ancestral)
summary(bigmodel.int)

anova(bigmodel,bigmodel.sp)
anova(bigmodel,bigmodel.sl)
anova(bigmodel,bigmodel.int)
anova(bigmodel.sp,bigmodel.int)
anova(bigmodel.sl,bigmodel.int)

#Fully interactive model is best.

emmeans_bigmodel_quant <- emmeans(bigmodel.int, pairwise~strain*phosphate_um*temperature_kelvin*light_um)
emmeans_bigmodel_quant

# $emmeans
 # strain  phosphate_um temperature_kelvin light_um emmean      SE  df lower.CL upper.CL
 # CC9311          4.22                296     82.5   0.57 0.00679 354    0.556    0.583
 # MIT9312         4.22                296     82.5   0.46 0.00766 354    0.445    0.475

# Confidence level used: 0.95 

# $contrasts
 # contrast                                                                                                                                                                                          
 # CC9311 phosphate_um4.22382271468144 temperature_kelvin295.626454293629 light_um82.5346260387812 - MIT9312 phosphate_um4.22382271468144 temperature_kelvin295.626454293629 light_um82.5346260387812
 # estimate     SE  df t.ratio p.value
    # 0.109 0.0102 354  10.672  <.0001
    
emtrends1_bigmodel_quant <- emtrends(bigmodel.int, var="light_um",pairwise~strain*temperature_kelvin*phosphate_um)
emtrends1_bigmodel_quant
emtrends2_bigmodel_quant <- emtrends(bigmodel.int, var="phosphate_um",pairwise~strain*temperature_kelvin*light_um)
emtrends2_bigmodel_quant
emtrends3_bigmodel_quant <- emtrends(bigmodel.int, var="temperature_kelvin",pairwise~strain*phosphate_um*light_um)
emtrends3_bigmodel_quant

# $emtrends
 # strain  temperature_kelvin phosphate_um light_um.trend       SE  df  lower.CL  upper.CL
 # CC9311                 296         4.22      -0.000585 0.000195 354 -0.000968 -0.000202
 # MIT9312                296         4.22      -0.001376 0.000245 354 -0.001857 -0.000894

# Confidence level used: 0.95 

# $contrasts
 # contrast                                                                                                                                        
 # CC9311 temperature_kelvin295.626454293629 phosphate_um4.22382271468144 - MIT9312 temperature_kelvin295.626454293629 phosphate_um4.22382271468144
 # estimate       SE  df t.ratio p.value
  # 0.00079 0.000312 354   2.531  0.0118

# $emtrends
 # strain  temperature_kelvin light_um phosphate_um.trend      SE  df lower.CL upper.CL
 # CC9311                 296     82.5            0.00500 0.00112 354  0.00281  0.00719
 # MIT9312                296     82.5            0.00135 0.00122 354 -0.00105  0.00375

# Confidence level used: 0.95 

# $contrasts
 # contrast                                                                                                                                
 # CC9311 temperature_kelvin295.626454293629 light_um82.5346260387812 - MIT9312 temperature_kelvin295.626454293629 light_um82.5346260387812
 # estimate      SE  df t.ratio p.value
  # 0.00365 0.00165 354   2.216  0.0273

# $emtrends
 # strain  phosphate_um light_um temperature_kelvin.trend      SE  df lower.CL upper.CL
 # CC9311          4.22     82.5                    0.017 0.00333 354   0.0104   0.0235
 # MIT9312         4.22     82.5                    0.017 0.00333 354   0.0104   0.0235

# Confidence level used: 0.95 

# $contrasts
 # contrast                                                                                                                     estimate SE
 # CC9311 phosphate_um4.22382271468144 light_um82.5346260387812 - MIT9312 phosphate_um4.22382271468144 light_um82.5346260387812        0  0
  # df t.ratio p.value
 # 354     NaN     NaN

#Considering all of the variables applied quantitatively, Syn always has higher Fv/Fm than Pro.
#Fv/Fm decreasing with N/P ratio, but faster for Syn than Pro.
#Fv/Fm decreases with light, but faster for Pro than for Syn
#Fv/Fm increases with temperature at the same rate for both strains.

bigmodel<-lm(fmd_fo_fmd~strain+phosphate_um+light_um+temperature_kelvin,data=fv_fm_ancestral)

shapiro.test(resid(bigmodel))
hist(resid(bigmodel))
plot(fitted(bigmodel),resid(bigmodel))

#Acceptable fit

summary(bigmodel)

# Everything is significant (lol)
#Only interactions with strain can be analyzed because factorial experiment not performed.

bigmodel.sp<-lm(fmd_fo_fmd ~strain*phosphate_um+light_um+temperature_kelvin,data=fv_fm_ancestral)
bigmodel.sl<-lm(fmd_fo_fmd ~strain*light_um+phosphate_um+temperature_kelvin,data=fv_fm_ancestral)
bigmodel.st<-lm(fmd_fo_fmd ~strain*temperature_kelvin+phosphate_um+light_um,data=fv_fm_ancestral)

summary(bigmodel.sp)
summary(bigmodel.sl)
summary(bigmodel.st)

#Interaction significant with phosphate and light, but not temperature

bigmodel.int<-lm(fmd_fo_fmd ~strain*(phosphate_um+light_um)+temperature_kelvin,data=fv_fm_ancestral)
summary(bigmodel.int)

anova(bigmodel,bigmodel.sp)
anova(bigmodel,bigmodel.sl)
anova(bigmodel,bigmodel.int)
anova(bigmodel.sp,bigmodel.int)
anova(bigmodel.sl,bigmodel.int)

#Fully interactive model is best.

emmeans_bigmodel_quant <- emmeans(bigmodel.int, pairwise~strain*phosphate_um*temperature_kelvin*light_um)
emmeans_bigmodel_quant

# $emmeans
 # strain  phosphate_um temperature_kelvin light_um emmean      SE  df lower.CL upper.CL
 # CC9311          4.22                296     82.5  0.589 0.00664 354    0.576    0.602
 # MIT9312         4.22                296     82.5  0.501 0.00749 354    0.487    0.516

# Confidence level used: 0.95 

# $contrasts
 # contrast                                                                                                                                                                                          
 # CC9311 phosphate_um4.22382271468144 temperature_kelvin295.626454293629 light_um82.5346260387812 - MIT9312 phosphate_um4.22382271468144 temperature_kelvin295.626454293629 light_um82.5346260387812
 # estimate   SE  df t.ratio p.value
   # 0.0874 0.01 354   8.724  <.0001
    
emtrends1_bigmodel_quant <- emtrends(bigmodel.int, var="light_um",pairwise~strain*temperature_kelvin*phosphate_um)
emtrends1_bigmodel_quant
emtrends2_bigmodel_quant <- emtrends(bigmodel.int, var="phosphate_um",pairwise~strain*temperature_kelvin*light_um)
emtrends2_bigmodel_quant
emtrends3_bigmodel_quant <- emtrends(bigmodel.int, var="temperature_kelvin",pairwise~strain*phosphate_um*light_um)
emtrends3_bigmodel_quant

# $emtrends
 # strain  temperature_kelvin phosphate_um light_um.trend       SE  df lower.CL  upper.CL
 # CC9311                 296         4.22      -0.000655 0.000190 354 -0.00103 -0.000281
 # MIT9312                296         4.22      -0.001276 0.000239 354 -0.00175 -0.000806

# Confidence level used: 0.95 

# $contrasts
 # contrast                                                                                                                                        
 # CC9311 temperature_kelvin295.626454293629 phosphate_um4.22382271468144 - MIT9312 temperature_kelvin295.626454293629 phosphate_um4.22382271468144
 # estimate       SE  df t.ratio p.value
 # 0.000621 0.000305 354   2.033  0.0428

# $emtrends
 # strain  temperature_kelvin light_um phosphate_um.trend      SE  df lower.CL upper.CL
 # CC9311                 296     82.5            0.00486 0.00109 354  0.00272  0.00701
 # MIT9312                296     82.5            0.00133 0.00119 354 -0.00102  0.00367

# Confidence level used: 0.95 

# $contrasts
 # contrast                                                                                                                                
 # CC9311 temperature_kelvin295.626454293629 light_um82.5346260387812 - MIT9312 temperature_kelvin295.626454293629 light_um82.5346260387812
 # estimate      SE  df t.ratio p.value
  # 0.00354 0.00161 354   2.195  0.0288

# $emtrends
 # strain  phosphate_um light_um temperature_kelvin.trend      SE  df lower.CL upper.CL
 # CC9311          4.22     82.5                   0.0148 0.00326 354  0.00841   0.0212
 # MIT9312         4.22     82.5                   0.0148 0.00326 354  0.00841   0.0212

# Confidence level used: 0.95 

# $contrasts
 # contrast                                                                                                                     estimate SE
 # CC9311 phosphate_um4.22382271468144 light_um82.5346260387812 - MIT9312 phosphate_um4.22382271468144 light_um82.5346260387812        0  0
  # df t.ratio p.value
 # 354     NaN     NaN

#All the same conclusions are drawn for Fv/Fm(MT) as for Fv/Fm.

#qualitative independent variables

bigmodel<-lm(fv_fm~strain+P_N_ratio+light_condition+temperature_celsius,data=fv_fm_ancestral)

shapiro.test(resid(bigmodel))
hist(resid(bigmodel))
plot(fitted(bigmodel),resid(bigmodel))

#Close enough

summary(bigmodel)

#Everything significant; testing interactions.

bigmodel.sp<-lm(fv_fm ~strain*P_N_ratio+light_condition+temperature_celsius,data=fv_fm_ancestral)
bigmodel.sl<-lm(fv_fm ~strain* light_condition + P_N_ratio + temperature_celsius,data=fv_fm_ancestral)
bigmodel.st<-lm(fv_fm ~strain* temperature_celsius + P_N_ratio + light_condition,data=fv_fm_ancestral)

anova(bigmodel,bigmodel.sp)
anova(bigmodel,bigmodel.sl)
anova(bigmodel,bigmodel.st)

#Interaction significant with light but not phosphate or temperature

summary(bigmodel.sl)

emmeans.full<-emmeans(bigmodel.sl,list(pairwise~strain,pairwise~P_N_ratio,pairwise~temperature_celsius,pairwise~light_condition|strain))
emmeans.full

# $`emmeans of strain`
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.578 0.0191 350    0.540    0.615
 # MIT9312  0.483 0.0199 350    0.444    0.522

# Results are averaged over the levels of: light_condition, P_N_ratio, temperature_celsius 
# Confidence level used: 0.95 

# $`pairwise differences of strain`
 # 1                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312   0.0943 0.0129 350   7.284  <.0001

# Results are averaged over the levels of: light_condition, P_N_ratio, temperature_celsius 

# $`emmeans of P_N_ratio`
 # P_N_ratio emmean     SE  df lower.CL upper.CL
 # low        0.500 0.0265 350    0.448    0.552
 # regular    0.520 0.0107 350    0.499    0.541
 # high       0.571 0.0250 350    0.522    0.620

# Results are averaged over the levels of: strain, light_condition, temperature_celsius 
# Confidence level used: 0.95 

# $`pairwise differences of P_N_ratio`
 # 1              estimate     SE  df t.ratio p.value
 # low - regular   -0.0194 0.0211 350  -0.923  0.6259
 # low - high      -0.0707 0.0214 350  -3.304  0.0030
 # regular - high  -0.0513 0.0191 350  -2.682  0.0209

# Results are averaged over the levels of: strain, light_condition, temperature_celsius 
# P value adjustment: tukey method for comparing a family of 3 estimates 

# $`emmeans of temperature_celsius`
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.467 0.0259 350    0.416    0.518
 # 22                   0.515 0.0104 350    0.495    0.536
 # 24                   0.589 0.0251 350    0.540    0.639
 # 26                   0.550 0.0251 350    0.500    0.599

# Results are averaged over the levels of: strain, light_condition, P_N_ratio 
# Confidence level used: 0.95 

# $`pairwise differences of temperature_celsius`
 # 1                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  -0.0483 0.0211 350  -2.292  0.1018
 # temperature_celsius20 - temperature_celsius24  -0.1221 0.0223 350  -5.477  <.0001
 # temperature_celsius20 - temperature_celsius26  -0.0825 0.0223 350  -3.703  0.0014
 # temperature_celsius22 - temperature_celsius24  -0.0738 0.0201 350  -3.671  0.0016
 # temperature_celsius22 - temperature_celsius26  -0.0343 0.0201 350  -1.704  0.3229
 # temperature_celsius24 - temperature_celsius26   0.0395 0.0214 350   1.851  0.2514

# Results are averaged over the levels of: strain, light_condition, P_N_ratio 
# P value adjustment: tukey method for comparing a family of 4 estimates 

# $`emmeans of light_condition | strain`
# strain = CC9311:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.609 0.0268 350    0.557    0.662
 # regular          0.589 0.0127 350    0.565    0.614
 # high             0.534 0.0266 350    0.481    0.586

# strain = MIT9312:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.572 0.0297 350    0.514    0.631
 # regular          0.466 0.0129 350    0.440    0.491
 # high             0.412 0.0291 350    0.355    0.469

# Results are averaged over the levels of: P_N_ratio, temperature_celsius 
# Confidence level used: 0.95 

# $`pairwise differences of light_condition | strain`
# strain = CC9311:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular    0.0199 0.0217 350   0.917  0.6302
 # low - high       0.0757 0.0230 350   3.291  0.0032
 # regular - high   0.0557 0.0216 350   2.585  0.0273

# strain = MIT9312:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular    0.1066 0.0256 350   4.162  0.0001
 # low - high       0.1603 0.0288 350   5.563  <.0001
 # regular - high   0.0538 0.0249 350   2.163  0.0790

# Results are averaged over the levels of: P_N_ratio, temperature_celsius 
# P value adjustment: tukey method for comparing a family of 3 estimates 

#Fv/Fm of Syn always higher than Pro
#Fv/Fm higher for both at high N:P ratio
#Fv/Fm 24C>20,22C; 26C>20C
#For Syn, Fv/FM lower at high light than regular or low. For Pro, Fv/Fm higher at low light than regular or high.

bigmodel<-lm(fmd_fo_fmd~strain+P_N_ratio+light_condition+temperature_celsius,data=fv_fm_ancestral)

shapiro.test(resid(bigmodel))
hist(resid(bigmodel))
plot(fitted(bigmodel),resid(bigmodel))

#Close enough

summary(bigmodel)

#Everything significant; testing interactions.

bigmodel.sp<-lm(fmd_fo_fmd ~strain*P_N_ratio+light_condition+temperature_celsius,data=fv_fm_ancestral)
bigmodel.sl<-lm(fmd_fo_fmd ~strain* light_condition + P_N_ratio + temperature_celsius,data=fv_fm_ancestral)
bigmodel.st<-lm(fmd_fo_fmd ~strain* temperature_celsius + P_N_ratio + light_condition,data=fv_fm_ancestral)

anova(bigmodel,bigmodel.sp)
anova(bigmodel,bigmodel.sl)
anova(bigmodel,bigmodel.st)

#Interaction significant with light but not phosphate or temperature -- although MARGINAL with both.

summary(bigmodel.sl)

emmeans.full<-emmeans(bigmodel.sl,list(pairwise~strain,pairwise~P_N_ratio,pairwise~temperature_celsius,pairwise~light_condition|strain))
emmeans.full

# $`emmeans of strain`
 # strain  emmean     SE  df lower.CL upper.CL
 # CC9311   0.593 0.0187 350    0.557    0.630
 # MIT9312  0.519 0.0195 350    0.481    0.558

# Results are averaged over the levels of: light_condition, P_N_ratio, temperature_celsius 
# Confidence level used: 0.95 

# $`pairwise differences of strain`
 # 1                estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312    0.074 0.0126 350   5.857  <.0001

# Results are averaged over the levels of: light_condition, P_N_ratio, temperature_celsius 

# $`emmeans of P_N_ratio`
 # P_N_ratio emmean     SE  df lower.CL upper.CL
 # low        0.517 0.0259 350    0.466    0.568
 # regular    0.552 0.0104 350    0.532    0.573
 # high       0.600 0.0244 350    0.552    0.648

# Results are averaged over the levels of: strain, light_condition, temperature_celsius 
# Confidence level used: 0.95 

# $`pairwise differences of P_N_ratio`
 # 1              estimate     SE  df t.ratio p.value
 # low - regular   -0.0348 0.0206 350  -1.693  0.2091
 # low - high      -0.0829 0.0209 350  -3.964  0.0003
 # regular - high  -0.0480 0.0187 350  -2.573  0.0282

# Results are averaged over the levels of: strain, light_condition, temperature_celsius 
# P value adjustment: tukey method for comparing a family of 3 estimates 

# $`emmeans of temperature_celsius`
 # temperature_celsius emmean     SE  df lower.CL upper.CL
 # 20                   0.506 0.0253 350    0.457    0.556
 # 22                   0.541 0.0102 350    0.521    0.561
 # 24                   0.608 0.0245 350    0.560    0.657
 # 26                   0.570 0.0245 350    0.522    0.619

# Results are averaged over the levels of: strain, light_condition, P_N_ratio 
# Confidence level used: 0.95 

# $`pairwise differences of temperature_celsius`
 # 1                                             estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22  -0.0343 0.0206 350  -1.665  0.3438
 # temperature_celsius20 - temperature_celsius24  -0.1021 0.0218 350  -4.690  <.0001
 # temperature_celsius20 - temperature_celsius26  -0.0641 0.0218 350  -2.945  0.0180
 # temperature_celsius22 - temperature_celsius24  -0.0678 0.0196 350  -3.456  0.0034
 # temperature_celsius22 - temperature_celsius26  -0.0299 0.0196 350  -1.521  0.4259
 # temperature_celsius24 - temperature_celsius26   0.0380 0.0209 350   1.821  0.2650

# Results are averaged over the levels of: strain, light_condition, P_N_ratio 
# P value adjustment: tukey method for comparing a family of 4 estimates 

# $`emmeans of light_condition | strain`
# strain = CC9311:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.630 0.0261 350    0.578    0.681
 # regular          0.604 0.0124 350    0.580    0.629
 # high             0.546 0.0260 350    0.495    0.597

# strain = MIT9312:
 # light_condition emmean     SE  df lower.CL upper.CL
 # low              0.602 0.0290 350    0.545    0.659
 # regular          0.504 0.0126 350    0.479    0.529
 # high             0.453 0.0284 350    0.397    0.509

# Results are averaged over the levels of: P_N_ratio, temperature_celsius 
# Confidence level used: 0.95 

# $`pairwise differences of light_condition | strain`
# strain = CC9311:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular    0.0252 0.0212 350   1.188  0.4610
 # low - high       0.0835 0.0225 350   3.719  0.0007
 # regular - high   0.0583 0.0211 350   2.768  0.0163

# strain = MIT9312:
 # 2              estimate     SE  df t.ratio p.value
 # low - regular    0.0978 0.0250 350   3.911  0.0003
 # low - high       0.1489 0.0282 350   5.289  <.0001
 # regular - high   0.0511 0.0243 350   2.104  0.0906

# Results are averaged over the levels of: P_N_ratio, temperature_celsius 
# P value adjustment: tukey method for comparing a family of 3 estimates 

#Results for Fv/Fm(MT) exactly the same as Fv/Fm

bigmodel<-lm(mt_st~strain+P_N_ratio+light_condition+temperature_celsius,data=fv_fm_ancestral)

shapiro.test(resid(bigmodel))
hist(resid(bigmodel))
plot(fitted(bigmodel),resid(bigmodel))

boxcox<-boxcox(bigmodel,lambda=seq(-15,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

bigmodel<-lm(mt_st^model.transform~strain+P_N_ratio+light_condition+temperature_celsius,data=fv_fm_ancestral)

shapiro.test(resid(bigmodel))
hist(resid(bigmodel))
plot(fitted(bigmodel),resid(bigmodel))

summary(bigmodel)

#Strain and temp significant; simplifying and testing interaction

bigmodel<-lm(mt_st^model.transform~strain+temperature_celsius,data=fv_fm_ancestral)
bigmodel.st<-lm(mt_st^model.transform ~strain* temperature_celsius,data=fv_fm_ancestral)

anova(bigmodel,bigmodel.st)

#Interaction not significant

summary(bigmodel)

emmeans.full<-emmeans(bigmodel,list(pairwise~strain,pairwise~temperature_celsius|strain))
emmeans.full

#results indistinguishable from temperature alone.