###################################Analysing bacteria data###################################

library(tidyverse)
library(emmeans)
library(MASS)

#function to make graphs

treatment_graphs<-function(df,xcol,colors,breaks,labels) {
	ggplot(df,aes(x=df[,xcol],y=count,fill=df[,2]))+
		geom_boxplot(lwd=1)+
		labs(title=NULL,x=NULL,y=NULL)+
		ylab(bquote(Cell~Count~(mL^-1)))+
		scale_y_continuous(breaks=c(0,2e6,4e6,6e6,8e6,1e7,1.2e7,1.4e7,1.6e7,1.8e7,2e7),limits=(c(0,2e7)))+
		scale_x_discrete(breaks=breaks,labels=labels)+
		scale_fill_manual(name=NULL,values=colors,breaks=c("CC9311","MIT9312","both"),labels=c("Synechococcus", "Prochlorococcus","3-way"))+
		theme_classic()+
		theme(axis.title=element_text(size=14,face="bold"))+
 		theme(legend.text = element_text(color = "black", size=14))+
 		theme(axis.text.x=element_text(size=12))+
 		theme(axis.text.y=element_text(size=12))
}

colors=c("pink","lightgreen","magenta")

bacteria <- read.csv("super_table_bacteria_count.csv",header=TRUE,stringsAsFactors=TRUE)

bacteria <- mutate(bacteria, 
                             P_N_ratio = factor(P_N_ratio, levels=c("low", "regular", "high")),
                             light_condition = factor(light_condition, levels=c("low", "regular", "high")),
                             temperature_celsius = factor(temperature_celsius, levels=c("20", "22", "24","26")),
                             partner = factor(partner, levels=c("CC9311","MIT9312","both")))

#first ancestrals

bacteria_ancestral <- bacteria %>% filter(!status %in%
                                                    c("evolved_ambient", "evolved_elevated"))

#phosphate single cultures #bacteria

#fitting my linear model
#Subsetting to obtain just P_N data

bacteria_P <- bacteria_ancestral %>%
  filter(!light_condition %in% c("high","low")) %>% 
  filter(!temperature_celsius %in% c("24","26","20")) %>% mutate(count_log = log10(count))

model<-lm(count~P_N_ratio+partner,data=bacteria_P)

shapiro.test(resid(model))
hist(resid(model))
plot(fitted(model),resid(model))

summary(model)

#No effect of N:P ratio on bacterial counts

pdf("Bacteria_phosphate.pdf",height=5,width=7)
treatment_graphs(bacteria_ancestral,3,colors,c("low","regular","high"),c("160:1","16:1","1.6:1"))
dev.off()

#light 

bacteria_light <- bacteria_ancestral %>%
  filter(!P_N_ratio %in% c("high","low")) %>% 
  filter(!temperature_celsius %in% c("24","26","20"))%>% mutate(count_log = log10(count))

model<-lm(count~light_condition+partner,data=bacteria_light)

shapiro.test(resid(model))
hist(resid(model))
plot(fitted(model),resid(model))

summary(model)

#Significant effect of light on bacterial counts; not partner.

emmeans(model,pairwise~light_condition)

# $emmeans
 # light_condition  emmean     SE  df lower.CL upper.CL
 # low             5923493 103000 809  5721837  6125149
 # regular         7142861 116000 809  6914571  7371150
 # high            5610044 109000 809  5395505  5824583

# Results are averaged over the levels of: partner 
# Confidence level used: 0.95 

# $contrasts
 # contrast       estimate     SE  df t.ratio p.value
 # low - regular  -1219368 155000 809  -7.887  <.0001
 # low - high       313449 150000 809   2.092  0.0921
 # regular - high  1532817 160000 809   9.588  <.0001

# Results are averaged over the levels of: partner 
# P value adjustment: tukey method for comparing a family of 3 estimates 

pdf("Bacteria_light.pdf",height=5,width=7)
treatment_graphs(bacteria_ancestral,5,colors,c("low","regular","high"),c("11" ,"88","127"))
dev.off()

#More bacteria at regular light than high or low; no significant difference between high and low.

#temperature

bacteria_temp <- bacteria_ancestral %>%
  filter(!light_condition %in% c("high","low")) %>% 
  filter(!P_N_ratio %in% c("high","low")) %>% mutate(count_log = log10(count))

model<-lm(count~temperature_celsius+partner,data=bacteria_temp)

shapiro.test(resid(model))
hist(resid(model))
plot(fitted(model),resid(model))

summary(model)

#Significant effect of temperature on bacterial counts; not partner.

emmeans(model,pairwise~temperature_celsius)

# $emmeans
 # temperature_celsius  emmean     SE  df lower.CL upper.CL
 # 20                  3855111 106000 872  3646484  4063739
 # 22                  7151297 103000 872  6949675  7352919
 # 24                  6255342 114000 872  6031562  6479122
 # 26                  5753076 108000 872  5541526  5964625

# Results are averaged over the levels of: partner 
# Confidence level used: 0.95 

# $contrasts
 # contrast                                      estimate     SE  df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22 -3296186 149000 872 -22.177  <.0001
 # temperature_celsius20 - temperature_celsius24 -2400231 154000 872 -15.588  <.0001
 # temperature_celsius20 - temperature_celsius26 -1897964 150000 872 -12.613  <.0001
 # temperature_celsius22 - temperature_celsius24   895955 155000 872   5.785  <.0001
 # temperature_celsius22 - temperature_celsius26  1398221 150000 872   9.339  <.0001
 # temperature_celsius24 - temperature_celsius26   502266 155000 872   3.235  0.0069

# Results are averaged over the levels of: partner 
# P value adjustment: tukey method for comparing a family of 4 estimates 

pdf("Bacteria_temp.pdf",height=5,width=7)
treatment_graphs(bacteria_ancestral,7,colors,c("20","22","24","26"),c("20" ,"22","24","26"))
dev.off()

#Bacteria are lowest at 20, peak at 22, then drop off at 24 and 26. No effect of partner. All contrasts are significant.

#Try a combined model.

model<-lm(count~P_N_ratio+light_condition+temperature_celsius+partner,data=subset(bacteria,status=="ancestral"))

shapiro.test(resid(model))
hist(resid(model))
plot(fitted(model),resid(model))

summary(model)

emmeans(model,list(pairwise~P_N_ratio,pairwise~light_condition,pairwise~temperature_celsius))

# $`emmeans of P_N_ratio`
 # P_N_ratio  emmean     SE   df lower.CL upper.CL
 # low       4652805 215000 1790  4230967  5074643
 # regular   4833133  82400 1790  4671598  4994669
 # high      4473845 208000 1790  4065547  4882143

# Results are averaged over the levels of: light_condition, temperature_celsius, partner 
# Confidence level used: 0.95 

# $`pairwise differences of P_N_ratio`
 # 1              estimate     SE   df t.ratio p.value
 # low - regular   -180328 172000 1790  -1.051  0.5449
 # low - high       178960 180000 1790   0.994  0.5805
 # regular - high   359288 163000 1790   2.204  0.0708

# Results are averaged over the levels of: light_condition, temperature_celsius, partner 
# P value adjustment: tukey method for comparing a family of 3 estimates 

# $`emmeans of light_condition`
 # light_condition  emmean     SE   df lower.CL upper.CL
 # low             4367104 197000 1790  3980122  4754086
 # regular         5567301  91100 1790  5388656  5745946
 # high            4025378 201000 1790  3630667  4420089

# Results are averaged over the levels of: P_N_ratio, temperature_celsius, partner 
# Confidence level used: 0.95 

# $`pairwise differences of light_condition`
 # 1              estimate     SE   df t.ratio p.value
 # low - regular  -1200197 144000 1790  -8.328  <.0001
 # low - high       341726 140000 1790   2.447  0.0385
 # regular - high  1541923 149000 1790  10.352  <.0001

# Results are averaged over the levels of: P_N_ratio, temperature_celsius, partner 
# P value adjustment: tukey method for comparing a family of 3 estimates 

# $`emmeans of temperature_celsius`
 # temperature_celsius  emmean     SE   df lower.CL upper.CL
 # 20                  2747753 199000 1790  2358143  3137362
 # 22                  6060642  84200 1790  5895451  6225833
 # 24                  5147517 203000 1790  4748692  5546341
 # 26                  4657133 199000 1790  4265936  5048331

# Results are averaged over the levels of: P_N_ratio, light_condition, partner 
# Confidence level used: 0.95 

# $`pairwise differences of temperature_celsius`
 # 1                                             estimate     SE   df t.ratio p.value
 # temperature_celsius20 - temperature_celsius22 -3312890 156000 1790 -21.216  <.0001
 # temperature_celsius20 - temperature_celsius24 -2399764 163000 1790 -14.761  <.0001
 # temperature_celsius20 - temperature_celsius26 -1909381 159000 1790 -12.015  <.0001
 # temperature_celsius22 - temperature_celsius24   913125 162000 1790   5.639  <.0001
 # temperature_celsius22 - temperature_celsius26  1403509 157000 1790   8.919  <.0001
 # temperature_celsius24 - temperature_celsius26   490383 164000 1790   2.993  0.0149

# Results are averaged over the levels of: P_N_ratio, light_condition, partner 
# P value adjustment: tukey method for comparing a family of 4 estimates 

#Still significant in a combined model; so making plots with ALL data instead of subsets.

#Interactions?

model<-lm(count~light_condition+temperature_celsius+partner,data=subset(bacteria,status=="ancestral"))
model.lp<-lm(count~light_condition*partner+temperature_celsius,data=subset(bacteria,status=="ancestral"))
model.tp<-lm(count~light_condition+temperature_celsius*partner,data=subset(bacteria,status=="ancestral"))

BIC(model,model.lp,model.tp)

#Interaction doesn't improve the model.

#Evolution

bacteria_evolved <- bacteria %>% 
  filter (!phosphate_um %in% c("20","0.2")) %>% filter(!temperature_celsius %in% c("24","26","20")) %>%
  filter(!light_um %in% c("127","11"))%>% mutate(., count_log = log10(count))%>%
  mutate(., status = factor(status, levels=c("ancestral", "evolved_ambient", "evolved_elevated")))

model<-lm(count~status+partner,data=bacteria_evolved)

shapiro.test(resid(model))
hist(resid(model))
plot(fitted(model),resid(model))

summary(model)

#light and temperature both significant, not partner. Therefore, plotting ALL data and not just subsets.

#Significant effect of evolution and partner. Testing interaction.

model.i<-lm(count~status*partner,data=bacteria_evolved)

shapiro.test(resid(model.i))
hist(resid(model.i))
plot(fitted(model.i),resid(model.i))

boxcox<-boxcox(model.i)
model.transform<-boxcox$x[which.max(boxcox$y)]

model.i<-lm(count^model.transform~status*partner,data=bacteria_evolved)

shapiro.test(resid(model.i))
hist(resid(model.i))
plot(fitted(model.i),resid(model.i))

summary(model.i)

#interactions are significant.

est<-summary(emmeans(model.i,list(pairwise~status|partner,pairwise~partner|status)))
est$'emmeans of status | partner'[,c(3,6,7)]<-est$'emmeans of status | partner'[,c(3,6,7)]^(1/model.transform)
est$'emmeans of partner | status'[,c(3,6,7)]<-est$'emmeans of partner | status'[,c(3,6,7)]^(1/model.transform)
est

# $`emmeans of status | partner`
# partner = both:
 # status            emmean    SE  df lower.CL upper.CL
 # ancestral        6719522 121.0 913  6177512  7282171
 # evolved_ambient  4290737  77.9 913  4005251  4585128
 # evolved_elevated 4727656  73.3 913  4446343  5016792

# partner = CC9311:
 # status            emmean    SE  df lower.CL upper.CL
 # ancestral        7161578  98.2 913  6706751  7629929
 # evolved_ambient  3511471  95.1 913  3195205  3841246
 # evolved_elevated 3362172  95.6 913  3050626  3687427

# partner = MIT9312:
 # status            emmean    SE  df lower.CL upper.CL
 # ancestral        6999582  96.1 913  6559290  7452836
 # evolved_ambient  5691304  94.6 913  5297506  6097894
 # evolved_elevated 4355162  90.4 913  4022468  4699830

# Confidence level used: 0.95 

# $`pairwise differences of status | partner`
# partner = both:
 # 2                                  estimate  SE  df t.ratio p.value
 # ancestral - evolved_ambient          1149.6 144 913   7.988  <.0001
 # ancestral - evolved_elevated          924.3 141 913   6.533  <.0001
 # evolved_ambient - evolved_elevated   -225.3 107 913  -2.106  0.0892

# partner = CC9311:
 # 2                                  estimate  SE  df t.ratio p.value
 # ancestral - evolved_ambient          1766.3 137 913  12.922  <.0001
 # ancestral - evolved_elevated         1853.4 137 913  13.523  <.0001
 # evolved_ambient - evolved_elevated     87.1 135 913   0.646  0.7947

# partner = MIT9312:
 # 2                                  estimate  SE  df t.ratio p.value
 # ancestral - evolved_ambient           578.0 135 913   4.288  0.0001
 # ancestral - evolved_elevated         1235.0 132 913   9.363  <.0001
 # evolved_ambient - evolved_elevated    657.0 131 913   5.023  <.0001

# P value adjustment: tukey method for comparing a family of 3 estimates 

# $`emmeans of partner | status`
# status = ancestral:
 # partner  emmean    SE  df lower.CL upper.CL
 # both    6719522 121.0 913  6177512  7282171
 # CC9311  7161578  98.2 913  6706751  7629929
 # MIT9312 6999582  96.1 913  6559290  7452836

# status = evolved_ambient:
 # partner  emmean    SE  df lower.CL upper.CL
 # both    4290737  77.9 913  4005251  4585128
 # CC9311  3511471  95.1 913  3195205  3841246
 # MIT9312 5691304  94.6 913  5297506  6097894

# status = evolved_elevated:
 # partner  emmean    SE  df lower.CL upper.CL
 # both    4727656  73.3 913  4446343  5016792
 # CC9311  3362172  95.6 913  3050626  3687427
 # MIT9312 4355162  90.4 913  4022468  4699830

# Confidence level used: 0.95 

# $`pairwise differences of partner | status`
# status = ancestral:
 # 2                estimate  SE  df t.ratio p.value
 # both - CC9311        -187 156 913  -1.202  0.4524
 # both - MIT9312       -119 155 913  -0.772  0.7203
 # CC9311 - MIT9312       68 137 913   0.495  0.8737

# status = evolved_ambient:
 # 2                estimate  SE  df t.ratio p.value
 # both - CC9311         429 123 913   3.495  0.0014
 # both - MIT9312       -691 123 913  -5.640  <.0001
 # CC9311 - MIT9312    -1120 134 913  -8.356  <.0001

# status = evolved_elevated:
 # 2                estimate  SE  df t.ratio p.value
 # both - CC9311         742 120 913   6.159  <.0001
 # both - MIT9312        191 116 913   1.645  0.2274
 # CC9311 - MIT9312     -550 132 913  -4.185  0.0001

# P value adjustment: tukey method for comparing a family of 3 estimates 

#Cell counts were lower in evolved cultures than the ancestor for all partner conditions; they were even lower for 800ppm evolved with Pro-only cultures.

#There was no difference in cell counts by partner for ancestral cultures. In evolved cultures, most pairwise comparisons were different, with Syn having the lowest and Pro usually the highest (although not sig diff betw Pro only and both for 800 ppm evolved).

pdf("Bacteria_evol.pdf",height=5,width=7)
treatment_graphs(bacteria_evolved,9,colors,c("ancestral","evolved_ambient","evolved_elevated"),c("Ancestral" ,"400 ppm","800 ppm"))
dev.off()

#Now check the impact of Fv/Fm and phytoplankton growth rate in 2-way cultures

grs<-read.csv("Universal_data_single.csv",header=TRUE,stringsAsFactors=TRUE)
grs <- mutate(grs, 
                             P_N_ratio = factor(P_N_ratio, levels=c("low", "regular", "high")),
                             light_condition = factor(light_condition, levels=c("low", "regular", "high")),
                             temperature_celsius = factor(temperature_celsius, levels=c("20", "22", "24","26")))

bact_exp<-lm(alt~exponential*strain,data=subset(grs,exponential!="NA"))

shapiro.test(resid(bact_exp))
hist(resid(bact_exp))
plot(fitted(bact_exp),resid(bact_exp))

summary(bact_exp)

# Call:
# lm(formula = alt ~ exponential * strain, data = subset(grs, exponential != 
    # "NA"))

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -5136395 -1256607   -18609  1176640  6257601 

# Coefficients:
                          # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)                7408336     519053  14.273  < 2e-16 ***
# exponential               -2228410     648615  -3.436 0.000646 ***
# strainMIT9312             -1339118     679229  -1.972 0.049279 *  
# exponential:strainMIT9312  1762271     947345   1.860 0.063509 .  
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 1725000 on 448 degrees of freedom
  # (15 observations deleted due to missingness)
# Multiple R-squared:  0.02777,	Adjusted R-squared:  0.02126 
# F-statistic: 4.265 on 3 and 448 DF,  p-value: 0.005509

test(emtrends(bact_exp,var="exponential",pairwise~strain))
confint(emtrends(bact_exp,var="exponential",pairwise~strain))

# $emtrends
 # strain  exponential.trend     SE  df t.ratio p.value
 # CC9311           -2228410 649000 448  -3.436  0.0006
 # MIT9312           -466140 690000 448  -0.675  0.5000


# $contrasts
 # contrast         estimate     SE  df t.ratio p.value
 # CC9311 - MIT9312 -1762271 947000 448  -1.860  0.0635
 
 # $emtrends
 # strain  exponential.trend     SE  df lower.CL upper.CL
 # CC9311           -2228410 649000 448 -3503116  -953704
 # MIT9312           -466140 690000 448 -1823119   890840

# Confidence level used: 0.95 

# $contrasts
 # contrast         estimate     SE  df lower.CL upper.CL
 # CC9311 - MIT9312 -1762271 947000 448 -3624062    99521

# Confidence level used: 0.95 
 
 #Marginally significant difference between strains; Pro not significantly negative.
 
bact_mal<-lm(alt~malthusian*strain,data=subset(grs,malthusian!="NA"))

shapiro.test(resid(bact_mal))
hist(resid(bact_mal))
plot(fitted(bact_mal),resid(bact_mal))

summary(bact_mal)

# Call:
# lm(formula = alt ~ malthusian * strain, data = subset(grs, malthusian != 
    # "NA"))

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -4979566 -1251245   -31508  1077413  6095202 

# Coefficients:
                         # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)               8051397     595360  13.524  < 2e-16 ***
# malthusian               -3075317     754384  -4.077 5.41e-05 ***
# strainMIT9312            -1674247     733925  -2.281   0.0230 *  
# malthusian:strainMIT9312  2053427    1036767   1.981   0.0482 *  
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 1713000 on 448 degrees of freedom
  # (41 observations deleted due to missingness)
# Multiple R-squared:  0.04115,	Adjusted R-squared:  0.03473 
# F-statistic: 6.409 on 3 and 448 DF,  p-value: 0.0002941

confint(emtrends(bact_mal,var="malthusian",pairwise~strain))
test(emtrends(bact_mal,var="malthusian",pairwise~strain))

# $emtrends
 # strain  malthusian.trend     SE  df lower.CL upper.CL
 # CC9311          -3075317 754000 448 -4557888 -1592746
 # MIT9312         -1021890 711000 448 -2419571   375791

# Confidence level used: 0.95 

# $contrasts
 # contrast         estimate      SE  df lower.CL upper.CL
 # CC9311 - MIT9312 -2053427 1040000 448 -4090957   -15896

# Confidence level used: 0.95 

# $emtrends
 # strain  malthusian.trend     SE  df t.ratio p.value
 # CC9311          -3075317 754000 448  -4.077 <0.0001
 # MIT9312         -1021890 711000 448  -1.437  0.1515


# $contrasts
 # contrast         estimate      SE  df t.ratio p.value
 # CC9311 - MIT9312 -2053427 1040000 448  -1.981  0.0482
 
 #Pro not significantly negative, significant difference between two slopes.

alt_graph_trend<-function(df,xcol,colors,slopes,intercepts,xlim) {
	ggplot(df, aes(x=df[,xcol], y=alt, color=strain)) +
	  geom_point(shape=19, size=2) +
	  scale_color_manual(values=colors)+
	  geom_abline(slope=slopes, intercept=intercepts, color=colors,linewidth=1)+
	  scale_x_continuous(breaks=(seq(0, 1.5, 0.25)), limits = c(0, xlim)) +
	  scale_y_continuous(breaks=(seq(0, 1.25e7, 2.5e6)), limits = c(0, 1.25e7), labels=c(0,2.5,5,7.5,10,12.5)) +
	  theme_classic() +
	  theme(axis.title=element_text(size=14,face="bold"))+
	  theme(axis.text.x=element_text(size=12))+
	  theme(axis.text.y=element_text(size=12))+
	  theme(axis.title = element_blank())
}

coef<-coef(bact_exp)
slopes<-c(coef[2],coef[2]+coef[4])
intercepts<-c(coef[1],coef[1]+coef[3])

pdf("Bacteria_exp.pdf",height=5,width=7)
alt_graph_trend(subset(grs,alt!="NA"),12,c("pink","lightgreen"),slopes,intercepts,1.5)
dev.off()

coef<-coef(bact_mal)
slopes<-c(coef[2],coef[2]+coef[4])
intercepts<-c(coef[1],coef[1]+coef[3])

pdf("Bacteria_mal.pdf",height=5,width=7)
alt_graph_trend(subset(grs,alt!="NA"),11,c("pink","lightgreen"),slopes,intercepts,1.5)
dev.off()

#Alteromonas abundance decreases as Syn growth rate increases. The rate is not affected by Pro's growth parameters.

#Now check the impact of treatments, Syn and Pro growth rates, and relative Pro fitness in 3-way cultures

gfc <- read.csv('Universal_data_competing_filled.csv',header=TRUE,stringsAsFactors=TRUE)

gfc <- mutate(gfc,
                             P_N_ratio = factor(P_N_ratio, levels=c("low", "regular", "high")),
                             light_condition = factor(light_condition, levels=c("low", "regular", "high")),
                             temperature_celsius = factor(temperature_celsius, levels=c("20", "22", "24","26"))
                             )

gfc<-subset(gfc,alt!="NA"&alt<=8e7)

tw_graph_trend<-function(dfpro,dfsyn,procol,syncol,proline,synline,xlim,colors) {
	ggplot()+
      geom_point(data=dfsyn, aes(x=dfsyn[,syncol], y=alt),shape=19,color=colors[1], size=2)+
	  geom_point(data=dfpro, aes(x=dfpro[,procol], y=alt),shape=19,color=colors[2], size=2)+
	  geom_line(aes(x=seq(xlim[1],xlim[2],0.1),y=synline),color=colors[1],linewidth=1)+
	  geom_line(aes(x=seq(xlim[1],xlim[2],0.1),y=proline),color=colors[2],linewidth=1)+
	  scale_x_continuous(breaks=(seq(xlim[1],xlim[2], 0.5)), limits = xlim) +
	  scale_y_continuous(breaks=(seq(0, 1.25e7, 2.5e6)), limits = c(0, 1.25e7), labels=c(0,2.5,5,7.5,10,12.5)) +
	  theme_classic() +
	  theme(axis.title=element_text(size=16,face="bold"))+
	  theme(axis.text.x=element_text(size=14))+
	  theme(axis.text.y=element_text(size=14))+
	  theme(axis.title = element_blank())
}

#Like for 2-way, let's focus on fitness and growth rate

tw_synx<-lm(alt~exp_syn,data=subset(gfc,exp_syn!="NA"&r_squared_syn>0.9))
summary(tw_synx)

# Call:
# lm(formula = alt ~ exp_syn, data = subset(gfc, exp_syn != "NA" & 
    # r_squared_syn > 0.9))

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -3216797 -1344310    70473   981129  5891021 

# Coefficients:
            # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)  5667206     443726  12.772   <2e-16 ***
# exp_syn        85536     561946   0.152    0.879    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 1691000 on 376 degrees of freedom
# Multiple R-squared:  6.162e-05,	Adjusted R-squared:  -0.002598 
# F-statistic: 0.02317 on 1 and 376 DF,  p-value: 0.8791

#Syn exponential growth rate doesn't affect Alt in 3 way culture

tw_prox<-lm(alt~exp_pro,data=subset(gfc,exp_pro!="NA"&r_squared_pro>0.9&exp_pro<2))
#Note: required removal of extreme outlier growth rate measurement to fit model
summary(tw_prox)

shapiro.test(resid(tw_prox))
hist(resid(tw_prox))
plot(fitted(tw_prox),resid(tw_prox))

boxcox<-boxcox(tw_prox,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

tw_prox<-lm(alt^model.transform~exp_pro,data=subset(gfc,exp_pro!="NA"&r_squared_pro>0.9&exp_pro<2))
summary(tw_prox)

shapiro.test(resid(tw_prox))
hist(resid(tw_prox))
plot(fitted(tw_prox),resid(tw_prox))

# Call:
# lm(formula = alt^model.transform ~ exp_pro, data = subset(gfc, 
    # exp_pro != "NA" & r_squared_pro > 0.9 & exp_pro < 2))

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -149.231  -45.530    7.086   39.229  177.873 

# Coefficients:
            # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)   548.02      13.17  41.611  < 2e-16 ***
# exp_pro       -65.44      17.55  -3.729 0.000222 ***
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 58.61 on 372 degrees of freedom
# Multiple R-squared:  0.03603,	Adjusted R-squared:  0.03344 
# F-statistic:  13.9 on 1 and 372 DF,  p-value: 0.0002223

#Significantly affected by Pro exponential growth rate

x=seq(0,1.5,.1)
syn=coef(tw_synx)[2]*x+coef(tw_synx)[1]
pro=(coef(tw_prox)[2]*x+coef(tw_prox)[1])^(1/model.transform)

pdf("Bacteria_3way.exp.pdf",height=5,width=5)
tw_graph_trend(subset(gfc,exp_pro!="NA"&r_squared_pro>0.9&exp_pro<2),subset(gfc,exp_syn!="NA"&r_squared_syn>0.9),14,16,pro,syn, c(0,1.5),colors[1:2])
dev.off()

tw_synm<-lm(alt~malthusian_syn,data=subset(gfc,malthusian_syn!="NA"&malthusian_syn<=1.5))
summary(tw_synm)

# Call:
# lm(formula = alt ~ malthusian_syn, data = subset(gfc, malthusian_syn != 
    # "NA" & malthusian_syn <= 2))

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -3169126 -1375343    55960   987120  5961852 

# Coefficients:
               # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)     5937076     503659  11.788   <2e-16 ***
# malthusian_syn  -263895     634609  -0.416    0.678    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 1693000 on 380 degrees of freedom
# Multiple R-squared:  0.0004548,	Adjusted R-squared:  -0.002176 
# F-statistic: 0.1729 on 1 and 380 DF,  p-value: 0.6778

#Not affected by Syn malthusian growth rate

tw_prom<-lm(alt~malthusian_pro,data=subset(gfc,malthusian_pro!="NA"&malthusian_pro<=1.5))
summary(tw_prom)

# Call:
# lm(formula = alt ~ malthusian_pro, data = subset(gfc, malthusian_pro != 
    # "NA" & malthusian_pro <= 1.5))

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -3264377 -1400016    54946  1002789  5977442 

# Coefficients:
               # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)     6287598     416326  15.103   <2e-16 ***
# malthusian_pro  -806024     581147  -1.387    0.166    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 1684000 on 379 degrees of freedom
# Multiple R-squared:  0.00505,	Adjusted R-squared:  0.002425 
# F-statistic: 1.924 on 1 and 379 DF,  p-value: 0.1663

#Weak correlation

x=seq(0,1.5,.1)
syn=coef(tw_synm)[2]*x+coef(tw_synm)[1]
pro=coef(tw_prom)[2]*x+coef(tw_prom)[1]

pdf("Bacteria_3way.mal.pdf",height=5,width=5)
tw_graph_trend(subset(gfc,malthusian_pro!="NA"&malthusian_pro<=1.5),subset(gfc,malthusian_syn!="NA"&malthusian_syn<=1.5),11,12,pro,syn,c(0,1.5),colors[1:2])
dev.off()

tw_mf<-lm(alt~malthusian_fitness,data=gfc)
summary(tw_mf)

# Call:
# lm(formula = alt ~ malthusian_fitness, data = gfc)

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -3199372 -1412715    64664   999356  5919549 

# Coefficients:
                   # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)         5723472      97264  58.845   <2e-16 ***
# malthusian_fitness   -38719     575659  -0.067    0.946    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 1693000 on 381 degrees of freedom
# Multiple R-squared:  1.187e-05,	Adjusted R-squared:  -0.002613 
# F-statistic: 0.004524 on 1 and 381 DF,  p-value: 0.9464

tw_xf<-lm(alt~exp_fitness,data=subset(gfc,exp_pro!="NA"&r_squared_pro>=0.99&r_squared_syn>=0.9&exp_pro<2))
#Necessary to remove extreme Pro exponential growth rate outlier to make model fit assumptions
summary(tw_xf)

shapiro.test(resid(tw_xf))
hist(resid(tw_xf))
plot(fitted(tw_xf),resid(tw_xf))

boxcox<-boxcox(tw_xf,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

tw_xf<-lm(alt^model.transform~exp_fitness,data=subset(gfc,exp_pro!="NA"&r_squared_pro>=0.99&r_squared_syn>=0.9&exp_pro<2))
summary(tw_xf)

shapiro.test(resid(tw_xf))
hist(resid(tw_xf))
plot(fitted(tw_xf),resid(tw_xf))

summary(tw_xf)

# Call:
# lm(formula = alt^model.transform ~ exp_fitness, data = subset(gfc, 
    # exp_pro != "NA" & r_squared_pro >= 0.99 & r_squared_syn >= 
        # 0.9 & exp_pro < 2))

# Residuals:
    # Min      1Q  Median      3Q     Max 
# -833.44 -291.14   46.64  230.59  990.71 

# Coefficients:
            # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)  2365.39      19.22 123.071   <2e-16 ***
# exp_fitness  -248.75      97.31  -2.556    0.011 *  
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 342.4 on 332 degrees of freedom
# Multiple R-squared:  0.0193,	Adjusted R-squared:  0.01635 
# F-statistic: 6.534 on 1 and 332 DF,  p-value: 0.01103

x=seq(-1.5,1.5,.1)
mal=coef(tw_mf)[2]*x+coef(tw_mf)[1]
exp=(coef(tw_xf)[2]*x+coef(tw_xf)[1])^(1/model.transform)

pdf("Bacteria_3way.fitness.pdf",height=5,width=5)
tw_graph_trend(gfc,subset(gfc,exp_pro!="NA"&r_squared_pro>=0.99&r_squared_syn>=0.9&exp_pro<2),13,18,mal,exp, c(-1.5,1.5),c("magenta","orange"))
dev.off()

# Alteromonas cell density decreases significantly as Pro growth rate and relative fitness increases.

tw_freq<-lm(alt~frequency_pro,data=gfc)
summary(tw_freq)

shapiro.test(resid(tw_freq))
hist(resid(tw_freq))
plot(fitted(tw_freq),resid(tw_freq))

boxcox<-boxcox(tw_freq,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

tw_freq<-lm(alt^model.transform~frequency_pro,data=gfc)
summary(tw_freq)

shapiro.test(resid(tw_freq))
hist(resid(tw_freq))
plot(fitted(tw_freq),resid(tw_freq))

summary(tw_freq)

# Call:
# lm(formula = alt^model.transform ~ frequency_pro, data = gfc)

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -126.156  -49.366    7.398   39.551  160.622 

# Coefficients:
              # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)    485.999      5.672  85.688  < 2e-16 ***
# frequency_pro   27.777      9.858   2.818  0.00509 ** 
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 59.53 on 381 degrees of freedom
# Multiple R-squared:  0.02041,	Adjusted R-squared:  0.01784 
# F-statistic:  7.94 on 1 and 381 DF,  p-value: 0.005089

#Abundance of Alt increases as Pro frequency increases

#Plot freq Pro vs. Alt

x=seq(0,1,.1)
y=(coef(tw_freq)[2]*x+coef(tw_freq)[1])^(1/model.transform)

regline=data.frame(x=x,y=y)

pdf("Bacteria_3way.twfreq.pdf",height=5,width=5)
	ggplot()+
	  geom_point(data=subset(gfc,alt<=8e7), aes(x=frequency_pro, y=alt),shape=19,size=2) +
	  geom_line(data=regline,aes(x=x,y=y),linewidth=1) +
	  scale_x_continuous(breaks=(seq(0, 1, 0.2)), limits = c(0, 1)) +
	  scale_y_continuous(breaks=(seq(0, 1.25e7, 2.5e6)), limits = c(0, 1.25e7), labels=c(0,2.5,5,7.5,10,12.5)) +
	  theme_classic() +
	  theme(axis.title=element_text(size=14,face="bold"))+
	  theme(axis.text.x=element_text(size=16))+
	  theme(axis.text.y=element_text(size=16))+
	  theme(axis.title = element_blank())
dev.off()

#So frequency and growth rate are significant predictors; how do they interact with temperature, light, and evolutionary status?

tw_freq_temp<-lm(alt~frequency_pro+temperature_celsius,data=gfc)
summary(tw_freq_temp)
tw_freq_light<-lm(alt~frequency_pro+light_condition,data=gfc)
summary(tw_freq_light)
tw_freq_evol<-lm(alt~frequency_pro+status,data=gfc)
summary(tw_freq_evol)

tw_prox_temp<-lm(alt~exp_pro+temperature_celsius,data=subset(gfc,exp_pro!="NA"&r_squared_pro>0.9&exp_pro<2))
summary(tw_prox_temp)
tw_prox_light<-lm(alt~exp_pro+light_condition,data=subset(gfc,exp_pro!="NA"&r_squared_pro>0.9&exp_pro<2))
summary(tw_prox_light)
tw_prox_evol<-lm(alt~exp_pro+status,data=subset(gfc,exp_pro!="NA"&r_squared_pro>0.9&exp_pro<2))
summary(tw_prox_evol)

#Both evolutionary condition and temperature are still strong predictors of Alteromonas abundance in conjunction with frequency, exponential growth rate, and relative fitness, but the effect of light disappears when frequency is considered.

#Checking for combinatory models and interactions

tw_freq_ts<-lm(alt~frequency_pro+temperature_celsius+status,data=gfc)
tw_freq_temp_i<-lm(alt~frequency_pro*temperature_celsius,data=gfc)
tw_freq_evol_i<-lm(alt~frequency_pro*status,data=gfc)
tw_freq_ts_i<-lm(alt~frequency_pro*(temperature_celsius+status),data=gfc)

BIC(tw_freq,tw_freq_temp,tw_freq_light,tw_freq_evol,tw_freq_temp_i,tw_freq_evol_i,tw_freq_ts,tw_freq_ts_i)

tw_prox_ts<-lm(alt~exp_pro+temperature_celsius+status,data=subset(gfc,exp_pro!="NA"&r_squared_pro>0.9&exp_pro<2))
tw_prox_temp_i<-lm(alt~exp_pro*temperature_celsius,data=subset(gfc,exp_pro!="NA"&r_squared_pro>0.9&exp_pro<2))
tw_prox_evol_i<-lm(alt~exp_pro*status,data=subset(gfc,exp_pro!="NA"&r_squared_pro>0.9&exp_pro<2))
tw_prox_ts_i<-lm(alt~exp_pro*(temperature_celsius+status),data=subset(gfc,exp_pro!="NA"&r_squared_pro>0.9&exp_pro<2))

BIC(tw_prox,tw_prox_temp,tw_prox_light,tw_prox_evol,tw_prox_temp_i,tw_prox_evol_i,tw_prox_ts,tw_prox_ts_i)

#In both cases, the combinatorial model, with temp and evolutionary status, but without interactions, is best.

shapiro.test(resid(tw_freq_ts))
hist(resid(tw_freq_ts))
plot(fitted(tw_freq_ts),resid(tw_freq_ts))

boxcox<-boxcox(tw_freq_ts,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

tw_freq_ts<-lm(alt^model.transform~frequency_pro+temperature_celsius+status,data=gfc)

shapiro.test(resid(tw_freq_ts))
hist(resid(tw_freq_ts))
plot(fitted(tw_freq_ts),resid(tw_freq_ts))

#Still not obviously normal so take with a grain of salt

summary(tw_freq_ts)

# Call:
# lm(formula = alt^model.transform ~ frequency_pro + temperature_celsius + 
    # status, data = gfc)

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -0.28783 -0.05960 -0.00911  0.07184  0.43918 

# Coefficients:
                      # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)            4.52851    0.02025 223.619  < 2e-16 ***
# frequency_pro          0.05167    0.01890   2.733  0.00657 ** 
# temperature_celsius22  0.23336    0.01981  11.781  < 2e-16 ***
# temperature_celsius24  0.24910    0.02413  10.325  < 2e-16 ***
# temperature_celsius26  0.14389    0.02529   5.689 2.58e-08 ***
# statusevolved_ambient -0.17713    0.02006  -8.830  < 2e-16 ***
# statusevolved_high    -0.15735    0.01933  -8.138 5.93e-15 ***
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 0.1119 on 376 degrees of freedom
# Multiple R-squared:  0.4026,	Adjusted R-squared:  0.3931 
# F-statistic: 42.24 on 6 and 376 DF,  p-value: < 2.2e-16

coef<-coef(tw_freq_ts)

gfc_adj<-gfc

gfc_adj$alt[gfc_adj$temperature_celsius=="22"]<-((gfc_adj$alt[gfc_adj$temperature_celsius=="22"]^model.transform)-coef[3])^(1/model.transform)
gfc_adj$alt[gfc_adj$temperature_celsius=="24"]<-((gfc_adj$alt[gfc_adj$temperature_celsius=="24"]^model.transform)-coef[4])^(1/model.transform)
gfc_adj$alt[gfc_adj$temperature_celsius=="26"]<-((gfc_adj$alt[gfc_adj$temperature_celsius=="26"]^model.transform)-coef[5])^(1/model.transform)
gfc_adj$alt[gfc_adj$status=="evolved_ambient"]<-((gfc_adj$alt[gfc_adj$status=="evolved_ambient"]^model.transform)-coef[6])^(1/model.transform)
gfc_adj$alt[gfc_adj$status=="evolved_high"]<-((gfc_adj$alt[gfc_adj$status=="evolved_high"]^model.transform)-coef[7])^(1/model.transform)

x=seq(0,1,.1)
y=(x*coef[2]+coef[1])^(1/model.transform)

colors=c("#FFAC63","black","#2857D6","magenta")

pdf("Bacteria_3way.tw_freq_ts.pdf",height=5,width=6)
	ggplot()+
	  geom_point(data=subset(gfc_adj,temperature_celsius=="20"), aes(x=frequency_pro, y=alt, color="20C"), shape=19,size=2) +
	  geom_point(data=subset(gfc_adj,temperature_celsius== "22"&status=="ancestral"), aes(x=frequency_pro, y=alt,color="22C"), shape=19,size=2) +
	  geom_point(data=subset(gfc_adj,temperature_celsius=="24"), aes(x=frequency_pro, y=alt,color="24C"), shape=19,size=2) +
	  geom_point(data=subset(gfc_adj,temperature_celsius=="26"), aes(x=frequency_pro, y=alt,color="26C"), shape=19,size=2) +
	  geom_point(data=subset(gfc_adj,status=="evolved_ambient"), aes(x=frequency_pro, y=alt,color="400 ppm"),shape=19,size=2) +
	  geom_point(data=subset(gfc_adj,status=="evolved_high"), aes(x=frequency_pro, y=alt,color="800 ppm"),shape=19,size=2) +
	  scale_color_manual(name="Treatment",values=c("20C"=colors[1],"22C"=colors[2],"24C"=colors[3],"26C"=colors[4],"400 ppm"="gray","800 ppm"="brown"))+
	  geom_line(aes(x=x,y=y),linewidth=1) +
	  scale_x_continuous(breaks=(seq(0, 1., 0.2)), limits = c(0, 1)) +
	  scale_y_continuous(breaks=(seq(0, 1e7, 2.5e6)), limits = c(0, 1e7), labels=c(0,2.5,5,7.5,10)) +
	  theme_classic() +
	  theme(axis.title=element_text(size=14,face="bold"))+
	  theme(axis.text.x=element_text(size=14))+
	  theme(axis.text.y=element_text(size=14))+
	  theme(axis.title = element_blank())
dev.off()

shapiro.test(resid(tw_prox_ts))
hist(resid(tw_prox_ts))
plot(fitted(tw_prox_ts),resid(tw_prox_ts))

boxcox<-boxcox(tw_prox_ts,lambda=seq(-5,5,.1))
model.transform<-boxcox$x[which.max(boxcox$y)]

tw_prox_ts<-lm(alt^model.transform~exp_pro+temperature_celsius+status,data=subset(gfc,exp_pro!="NA"&r_squared_pro>0.9&exp_pro<2))

shapiro.test(resid(tw_prox_ts))
hist(resid(tw_prox_ts))
plot(fitted(tw_prox_ts),resid(tw_prox_ts))

#This model looks good

summary(tw_prox_ts)

# Call:
# lm(formula = alt^model.transform ~ exp_pro + temperature_celsius + 
    # status, data = subset(gfc, exp_pro != "NA" & r_squared_pro > 
    # 0.9 & exp_pro < 2))

# Residuals:
     # Min       1Q   Median       3Q      Max 
# -0.30621 -0.05610 -0.01084  0.06698  0.42298 

# Coefficients:
                      # Estimate Std. Error t value Pr(>|t|)    
# (Intercept)            4.65355    0.02978 156.244  < 2e-16 ***
# exp_pro               -0.14360    0.03487  -4.118 4.73e-05 ***
# temperature_celsius22  0.23162    0.01936  11.965  < 2e-16 ***
# temperature_celsius24  0.26910    0.02406  11.184  < 2e-16 ***
# temperature_celsius26  0.16247    0.02476   6.562 1.81e-10 ***
# statusevolved_ambient -0.15444    0.02101  -7.350 1.30e-12 ***
# statusevolved_high    -0.15984    0.01950  -8.198 4.13e-15 ***
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Residual standard error: 0.1092 on 367 degrees of freedom
# Multiple R-squared:  0.4217,	Adjusted R-squared:  0.4123 
# F-statistic: 44.61 on 6 and 367 DF,  p-value: < 2.2e-16

#Need to make all the plots, including of the negative Syn data

coef<-coef(tw_prox_ts)

gfc_adj<-gfc

gfc_adj$alt[gfc_adj$temperature_celsius=="22"]<-((gfc_adj$alt[gfc_adj$temperature_celsius=="22"]^model.transform)-coef[3])^(1/model.transform)
gfc_adj$alt[gfc_adj$temperature_celsius=="24"]<-((gfc_adj$alt[gfc_adj$temperature_celsius=="24"]^model.transform)-coef[4])^(1/model.transform)
gfc_adj$alt[gfc_adj$temperature_celsius=="26"]<-((gfc_adj$alt[gfc_adj$temperature_celsius=="26"]^model.transform)-coef[5])^(1/model.transform)
gfc_adj$alt[gfc_adj$status=="evolved_ambient"]<-((gfc_adj$alt[gfc_adj$status=="evolved_ambient"]^model.transform)-coef[6])^(1/model.transform)
gfc_adj$alt[gfc_adj$status=="evolved_high"]<-((gfc_adj$alt[gfc_adj$status=="evolved_high"]^model.transform)-coef[7])^(1/model.transform)

x=seq(0,1.5,.1)
y=(x*coef[2]+coef[1])^(1/model.transform)

colors=c("#FFAC63","black","#2857D6","magenta")

pdf("Bacteria_3way.tw_prox_ts.pdf",height=5,width=6)
	ggplot()+
	  geom_point(data=subset(gfc_adj,exp_pro!="NA"&r_squared_pro>=0.99&r_squared_syn>=0.9&exp_pro<2&temperature_celsius=="20"), aes(x=exp_pro, y=alt, color="20C"), shape=19,size=2) +
	  geom_point(data=subset(gfc_adj,exp_pro!="NA"&r_squared_pro>=0.99&r_squared_syn>=0.9&exp_pro<2&temperature_celsius== "22"&status=="ancestral"), aes(x=exp_pro, y=alt,color="22C"), shape=19,size=2) +
	  geom_point(data=subset(gfc_adj,exp_pro!="NA"&r_squared_pro>=0.99&r_squared_syn>=0.9&exp_pro<2&temperature_celsius=="24"), aes(x=exp_pro, y=alt,color="24C"), shape=19,size=2) +
	  geom_point(data=subset(gfc_adj,exp_pro!="NA"&r_squared_pro>=0.99&r_squared_syn>=0.9&exp_pro<2&temperature_celsius=="26"), aes(x=exp_pro, y=alt,color="26C"), shape=19,size=2) +
	  geom_point(data=subset(gfc_adj,exp_pro!="NA"&r_squared_pro>=0.99&r_squared_syn>=0.9&exp_pro<2&status=="evolved_ambient"), aes(x=exp_pro, y=alt,color="400 ppm"),shape=19,size=2) +
	  geom_point(data=subset(gfc_adj,exp_pro!="NA"&r_squared_pro>=0.99&r_squared_syn>=0.9&exp_pro<2&status=="evolved_high"), aes(x=exp_pro, y=alt,color="800 ppm"),shape=19,size=2) +
	  scale_color_manual(name="Treatment",values=c("20C"=colors[1],"22C"=colors[2],"24C"=colors[3],"26C"=colors[4],"400 ppm"="gray","800 ppm"="brown"))+
	  geom_line(aes(x=x,y=y),linewidth=1) +
	  scale_x_continuous(breaks=(seq(0, 1.5, 0.5)), limits = c(0, 1.5)) +
	  scale_y_continuous(breaks=(seq(0, 1e7, 2.5e6)), limits = c(0, 1e7), labels=c(0,2.5,5,7.5,10)) +
	  theme_classic() +
	  theme(axis.title=element_text(size=14,face="bold"))+
	  theme(axis.text.x=element_text(size=14))+
	  theme(axis.text.y=element_text(size=14))+
	  theme(axis.title = element_blank())
dev.off()

