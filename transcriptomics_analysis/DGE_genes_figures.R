library(tidyverse)
library(readxl)
library(ggplot2)

#making GLM figures for cyanos #ancestral and evolved

pro<- read_csv2("all_results_pro_ancestral.csv")
pro_evolved<- read_csv2("all_results_pro_evolved.csv")
syn9311<- read_csv2("all_results_syn_ancestral.csv")
syn9311_evolved<- read_csv2("all_results_syn_evolved.csv")
#alt<- read_csv2("all_results_alt_ancestral.csv")# will not include these results anymore
#alt_evolved<- read_csv2("all_results_alt_evolved.csv")#difficult interpretation
alt_pro<- read_csv2("all_results_alt_pro_ancestral.csv")
alt_pro_evolved<- read_csv2("all_results_alt_pro_evolved.csv")
alt_syn<- read_csv2("all_results_alt_syn_ancestral.csv")
alt_syn_evolved<- read_csv2("all_results_alt_syn_evolved.csv")

head(pro)
#pro

plot_pro <- ggplot(pro , aes(x = logCPM, y=logFC, col=FDR < 0.05 & abs(logFC) >1)) + 
  geom_point(alpha=0.8) + scale_colour_manual(values=c("black","red"),
                                              breaks=c("FALSE","TRUE"),
                                              labels=c("dif. expressed","non-dif. expressed" )) +
  theme_classic()+
  scale_y_continuous(breaks = seq(-13, 12, 2), limits = c(-13,12))+
  scale_x_continuous(breaks = seq(2, 20, 2),limits = c(2,20))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())

plot_pro 



#syn9311

plot_syn9311 <- ggplot(syn9311 , aes(x = logCPM, y=logFC, col=FDR < 0.05 & abs(logFC) >1)) + 
  geom_point(alpha=0.8) + scale_colour_manual(values=c("black","red"),
                                              breaks=c("FALSE","TRUE"),
                                              labels=c("dif. expressed","non-dif. expressed" )) +
  theme_classic()+
  scale_y_continuous(breaks = seq(-13, 12, 2), limits = c(-13,12))+
  scale_x_continuous(breaks = seq(2, 20, 2),limits = c(2,20))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())

plot_syn9311

#alt

#plot_alt <- ggplot(alt, aes(x = logCPM, y=logFC, col=FDR< 0.05 & abs(logFC) >1)) + 
 # geom_point(alpha=0.8) + scale_colour_manual(values=c("black","red"),
  #                                            breaks=c("FALSE","TRUE"),
   #                                           labels=c("dif. expressed","non-dif. expressed" )) +
  #theme_classic()+
  #scale_y_continuous(breaks = seq(-15, 15, 2), limits = c(-15,15))+
  #scale_x_continuous(breaks = seq(0, 15, 2))+
  #theme(axis.title=element_text(size=14,face="bold"))+
  #theme(legend.text = element_text(color = "black", size=14))

#plot_alt 

#alt_pro

plot_alt_pro <- ggplot(alt_pro, aes(x = logCPM, y=logFC, col=FDR < 0.05 & abs(logFC) >1)) + 
  geom_point(alpha=0.8) + scale_colour_manual(values=c("black","red"),
                                              breaks=c("FALSE","TRUE"),
                                              labels=c("dif. expressed","non-dif. expressed" )) +
  theme_classic()+
  scale_y_continuous(breaks = seq(-13, 12, 2), limits = c(-13,12))+
  scale_x_continuous(breaks = seq(2, 20, 2),limits = c(2,20))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())

plot_alt_pro 

#alt_syn

plot_alt_syn <- ggplot(alt_syn, aes(x = logCPM, y=logFC, col=FDR < 0.05 & abs(logFC) >1)) + 
  geom_point(alpha=0.8) + scale_colour_manual(values=c("black","red"),
                                              breaks=c("FALSE","TRUE"),
                                              labels=c("dif. expressed","non-dif. expressed" )) +
  theme_classic()+
  scale_y_continuous(breaks = seq(-13, 12, 2), limits = c(-13,12))+
  scale_x_continuous(breaks = seq(2, 20, 2),limits = c(2,20))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())

plot_alt_syn  

library(ggpubr)
# Join plots

plot_DEG_ancestral<- ggarrange(plot_pro,plot_syn9311,plot_alt_syn,plot_alt_pro,
                           labels = c("A", "B","C", "D" ),
                           common.legend = TRUE,legend = "bottom",
                           nrow=2, ncol=2,hjust = -0.05)
#plot_alt_syn = the effect of adding pro
#plot_alt_pro = the effect of adding syn
library(cowplot)
library(grid)
#install.packages("gridExtra")
library(gridExtra)

y.grob <- textGrob("logFC", 
                   gp=gpar(fontface="bold", col="black", fontsize=22), rot=90)

x.grob <- textGrob("logCPM", 
                   gp=gpar(fontface="bold", col="black", fontsize=22))

#add to plot

grid.arrange(arrangeGrob(plot_DEG_ancestral, left = y.grob, bottom = x.grob))


#exporting barplot figure #clusterProfiler
png("plot_DEG_ancestral.png", units="px", width=2000, height=2000, res=300)
grid.arrange(arrangeGrob(plot_DEG_ancestral, left = y.grob, bottom = x.grob))
dev.off()

#evolved data

#pro

plot_pro_evolved <- ggplot(pro_evolved , aes(x = logCPM, y=logFC, col=FDR < 0.05 & abs(logFC) >1)) + 
  geom_point(alpha=0.8) + scale_colour_manual(values=c("black","red"),
                                              breaks=c("FALSE","TRUE"),
                                              labels=c("dif. expressed","non-dif. expressed" )) +
  theme_classic()+
  scale_y_continuous(breaks = seq(-10, 12, 2), limits = c(-10,12))+
  scale_x_continuous(breaks = seq(2, 20, 2),limits = c(2,20))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())

plot_pro_evolved 


#syn9311

plot_syn9311_evolved <- ggplot(syn9311_evolved, aes(x = logCPM, y=logFC, col=FDR < 0.05 & abs(logFC) >1)) + 
  geom_point(alpha=0.8) + scale_colour_manual(values=c("black","red"),
                                              breaks=c("FALSE","TRUE"),
                                              labels=c("dif. expressed","non-dif. expressed" )) +
  theme_classic()+
  scale_y_continuous(breaks = seq(-10, 12, 2), limits = c(-10,12))+
  scale_x_continuous(breaks = seq(2, 20, 2),limits = c(2,20))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())

plot_syn9311_evolved 

#alt

#plot_alt_evolved <- ggplot(alt_evolved, aes(x = logCPM, y=logFC, col=FDR < 0.05 & abs(logFC) >1)) + 
 # geom_point(alpha=0.8) + scale_colour_manual(values=c("black","red"),
  #                                            breaks=c("FALSE","TRUE"),
   #                                           labels=c("dif. expressed","non-dif. expressed" )) +
  #theme_classic()+
  #scale_y_continuous(breaks = seq(-15, 15, 2), limits = c(-15,15))+
  #scale_x_continuous(breaks = seq(0, 15, 2))+
  #theme(axis.title=element_text(size=14,face="bold"))+
  #theme(legend.text = element_text(color = "black", size=14))

#plot_alt_evolved 

#alt_pro

plot_alt_pro_evolved <- ggplot(alt_pro_evolved, aes(x = logCPM, y=logFC, col=FDR < 0.05 & abs(logFC) >1)) + 
  geom_point(alpha=0.8) + scale_colour_manual(values=c("black","red"),
                                              breaks=c("FALSE","TRUE"),
                                              labels=c("dif. expressed","non-dif. expressed" )) +
  theme_classic()+
  scale_y_continuous(breaks = seq(-10, 12, 2), limits = c(-10,12))+
  scale_x_continuous(breaks = seq(2, 20, 2),limits = c(2,20))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())

plot_alt_pro_evolved 

#alt_syn

plot_alt_syn_evolved <- ggplot(alt_syn_evolved, aes(x = logCPM, y=logFC, col=FDR < 0.05 & abs(logFC) >1)) + 
  geom_point(alpha=0.8) + scale_colour_manual(values=c("black","red"),
                                              breaks=c("FALSE","TRUE"),
                                              labels=c("dif. expressed","non-dif. expressed" )) +
  theme_classic()+
  scale_y_continuous(breaks = seq(-10, 12, 2), limits = c(-10,12))+
  scale_x_continuous(breaks = seq(2, 20, 2),limits = c(2,20))+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())


plot_alt_syn_evolved  

library(ggpubr)
# Join plots

plot_DEG_evolved<- ggarrange(plot_pro_evolved,plot_syn9311_evolved,plot_alt_syn_evolved,
                             plot_alt_pro_evolved,
                               labels = c("A", "B", "C","D"),
                               common.legend = TRUE,legend = "bottom",
                               nrow=2, ncol=2,  hjust = -0.05)
plot_DEG_evolved
?ggarrange
#plot_alt_syn = the effect of adding pro
#plot_alt_pro = the effect of adding syn
library(cowplot)
library(grid)
#install.packages("gridExtra")
library(gridExtra)

y.grob <- textGrob("logFC", 
                   gp=gpar(fontface="bold", col="black", fontsize=22), rot=90)

x.grob <- textGrob("logCPM", 
                   gp=gpar(fontface="bold", col="black", fontsize=22))

#add to plot

grid.arrange(arrangeGrob(plot_DEG_evolved, left = y.grob, bottom = x.grob))

#exporting barplot figure #clusterProfiler
png("plot_DEG_evolved.png", units="px", width=2000, height=2000, res=300)
grid.arrange(arrangeGrob(plot_DEG_evolved, left = y.grob, bottom = x.grob))
dev.off()



