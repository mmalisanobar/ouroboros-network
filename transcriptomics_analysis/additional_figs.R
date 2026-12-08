library(readxl)
library(tidyverse)


#ancestral data
phosphate_t <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "phosphate")%>%
  mutate(., effect = factor(effect, levels=c("MIT9312", "CC9311")))



#plot results

plot_phosphate_t <- ggplot(phosphate_t , aes(logFC, product))


plot_phosphate_t  <- plot_phosphate_t  + geom_col(aes(fill= significance,
                                                      width = 0.2)) +
  scale_fill_manual(name=NULL,
                    values=c("black", "grey"),
                    breaks=c("yes", "no"),
                    labels=c("FDR<0.05", "FDR>0.05")) +
  geom_vline(xintercept=0, size=1,colour="black") +
  theme(axis.text.y = element_text(size = 18, face = "bold"),
        axis.text.x = element_text(size = 18, face = "bold"), 
        axis.line = element_line(linetype = "solid"),
        panel.background=element_rect(fill="white", colour="black", linetype = 'solid'),
        panel.grid.major=element_line(size=0.15,linetype='solid', colour="gray90"),
        panel.grid.minor=element_blank(),
        axis.title.y=element_blank(),
        axis.title.x = element_text(size = 18, face = "bold"),
        legend.text = element_text(size= 18),legend.title = element_text(size=18),
        legend.position= 'bottom') +
  labs(x = "logFC relative to two-way cultures", y = NULL, size = NULL)
plot_phosphate_t 


plot_phosphate_t  <- plot_phosphate_t   + facet_grid( ~ effect)+
  theme(strip.background = element_rect(colour="black", fill="white", 
                                        size=1.5, linetype="solid"))+
  theme(strip.text.x = element_text(size=18, color="black",
                                    face="bold.italic"),
        strip.text.y = element_text(size=18, color="black",
                                    face="bold.italic"))+
  theme(axis.title.x=element_blank())+
  scale_x_continuous(breaks = seq(-5, 5, 2.5), limits = c(-5, 5))
  

plot_phosphate_t 

png("plot_phosphate_t_A.png", units="px", width=, 4000, height=2000, res=300)
print(plot_phosphate_t )
dev.off()

#nitrogen

nitrogen_t <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "nitrogen")%>%
  mutate(., effect = factor(effect, levels=c("MIT9312", "CC9311")))
nitrogen_t
#plot results

plot_nitrogen_t <- ggplot(nitrogen_t , aes(logFC, product))


plot_nitrogen_t  <- plot_nitrogen_t   + geom_col(aes(fill= significance,
                                                      width = 0.2)) +
  scale_fill_manual(name=NULL,
                    values=c("black", "grey"),
                    breaks=c("yes", "no"),
                    labels=c("FDR<0.05", "FDR>0.05")) +
  geom_vline(xintercept=0, size=1,colour="black") +
  theme(axis.text.y = element_text(size = 18, face = "bold"),
        axis.text.x = element_text(size = 18, face = "bold"), 
        axis.line = element_line(linetype = "solid"),
        panel.background=element_rect(fill="white", colour="black", linetype = 'solid'),
        panel.grid.major=element_line(size=0.15,linetype='solid', colour="gray90"),
        panel.grid.minor=element_blank(),
        axis.title.y=element_blank(),
        axis.title.x = element_text(size = 18, face = "bold"),
        legend.text = element_text(size= 18),legend.title = element_text(size=18),
        legend.position= 'bottom') +
  labs(x = "logFC relative to two-way cultures", y = NULL, size = NULL)
plot_nitrogen_t 


plot_nitrogen_t  <- plot_nitrogen_t   + facet_grid( ~ effect)+
  theme(strip.background = element_rect(colour="black", fill="white", 
                                        size=1.5, linetype="solid"))+
  theme(strip.text.x = element_text(size=18, color="black",
                                    face="bold.italic"),
        strip.text.y = element_text(size=18, color="black",
                                    face="bold.italic"))+
  theme(axis.title.x=element_blank())+
  scale_x_continuous(breaks = seq(-5, 5, 2.5), limits = c(-5, 5))

plot_nitrogen_t

png("plot_nitrogen_t_A.png", units="px", width=, 4000, height=2000, res=300)
print(plot_nitrogen_t)
dev.off()

#stress

stress_genes <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "stress")%>%
  mutate(., effect = factor(effect, levels=c("MIT9312", "CC9311")))
view(stress_genes)
#plot results

stress_genes<- ggplot(stress_genes , aes(logFC, product))


plot_stress_genes  <- stress_genes  + geom_col(aes(fill= significance,
                                                     width = 0.2)) +
  scale_fill_manual(name=NULL,
                    values=c("black", "grey"),
                    breaks=c("yes", "no"),
                    labels=c("FDR<0.05", "FDR>0.05")) +
  geom_vline(xintercept=0, size=1,colour="black") +
  theme(axis.text.y = element_text(size = 18, face = "bold"),
        axis.text.x = element_text(size = 18, face = "bold"), 
        axis.line = element_line(linetype = "solid"),
        panel.background=element_rect(fill="white", colour="black", linetype = 'solid'),
        panel.grid.major=element_line(size=0.15,linetype='solid', colour="gray90"),
        panel.grid.minor=element_blank(),
        axis.title.y=element_blank(),
        axis.title.x = element_text(size = 18, face = "bold"),
        legend.text = element_text(size= 18),legend.title = element_text(size=18),
        legend.position= 'bottom') +
  labs(x = "logFC relative to two-way cultures", y = NULL, size = NULL)
plot_stress_genes 


plot_stress_genes <- plot_stress_genes  + facet_grid( ~ effect)+
  theme(strip.background = element_rect(colour="black", fill="white", 
                                        size=1.5, linetype="solid"))+
  theme(strip.text.x = element_text(size=18, color="black",
                                    face="bold.italic"),
        strip.text.y = element_text(size=18, color="black",
                                    face="bold.italic"))+
  theme(axis.title.x=element_blank())+
  scale_x_continuous(breaks = seq(-5, 5, 2.5), limits = c(-5, 5))

plot_stress_genes 

png("plot_stress_t_A.png", units="px", width=, 4000, height=2000, res=300)
print(plot_stress_genes)
dev.off()

#nutrient


nutrient_genes <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "nutrient")%>%
  mutate(., effect = factor(effect, levels=c("MIT9312", "CC9311")))
nutrient_genes
#plot results

nutrient_genes<- ggplot(nutrient_genes , aes(logFC, product))


plot_nutrient_genes  <- nutrient_genes  + geom_col(aes(fill= significance,
                                                   width = 0.2)) +
  scale_fill_manual(name=NULL,
                    values=c("black", "grey"),
                    breaks=c("yes", "no"),
                    labels=c("FDR<0.05", "FDR>0.05")) +
  geom_vline(xintercept=0, size=1,colour="black") +
  theme(axis.text.y = element_text(size = 18, face = "bold"),
        axis.text.x = element_text(size = 18, face = "bold"), 
        axis.line = element_line(linetype = "solid"),
        panel.background=element_rect(fill="white", colour="black", linetype = 'solid'),
        panel.grid.major=element_line(size=0.15,linetype='solid', colour="gray90"),
        panel.grid.minor=element_blank(),
        axis.title.y=element_blank(),
        axis.title.x = element_text(size = 18, face = "bold"),
        legend.text = element_text(size= 18),legend.title = element_text(size=10),
        legend.position= 'bottom') +
  labs(x = "logFC relative to two-way cultures", y = NULL, size = NULL)
plot_nutrient_genes 


plot_nutrient_genes  <- plot_nutrient_genes   + facet_grid( ~ effect)+
  theme(strip.background = element_rect(colour="black", fill="white", 
                                        size=1.5, linetype="solid"))+
  theme(strip.text.x = element_text(size=18, color="black",
                                    face="bold.italic"),
        strip.text.y = element_text(size=18, color="black",
                                    face="bold.italic"))+
  theme(axis.title.x=element_blank())+
  scale_x_continuous(breaks = seq(-5, 5, 2.5), limits = c(-5, 5))
  

plot_nutrient_genes  

png("plot_carbon_t_A.png", units="px", width=, 4000, height=2000, res=300)
print(plot_nutrient_genes)
dev.off()

# Join plots

library(cowplot)
library(grid)
library(gridExtra)


top_row <- plot_grid(
  plot_nutrient_genes + theme(legend.position = "none"),
  plot_nitrogen_t + theme(legend.position = "none"),
  labels = c('A', 'B'), label_size = 18, align = 'v', axis = 'l'
)

bottom_row <- plot_grid(
  plot_phosphate_t + theme(legend.position = "none"),
  plot_stress_genes + theme(legend.position = "none"),
  labels = c('C', 'D'), label_size = 18, align = 'v', axis = 'l'
)

# Combine top and bottom rows
plot_key_genes <- plot_grid(
  top_row, bottom_row, 
  ncol = 1, align = "hv", 
  rel_heights = c(2, 2), 
  rel_widths = c(2, 2)
)

# Extract the legend
legend <- get_legend(
  plot_phosphate_t + theme(legend.position = "bottom")
)

# Add the legend below the combined plot
plot_key_genes_with_legend <- plot_grid(
  plot_key_genes, legend, 
  ncol = 1, rel_heights = c(1, 0.1) # Adjust relative heights
)

# Add axis labels
y.grob <- textGrob(
  "genes", 
  gp = gpar(fontface = "bold", col = "black", fontsize = 26), 
  rot = 90
)

x.grob <- textGrob(
  "logFC relative to two-way cultures", 
  gp = gpar(fontface = "bold", col = "black", fontsize = 26)
)

# Add axis labels to the final plot
final_plot <- grid.arrange(
  arrangeGrob(plot_key_genes_with_legend, left = y.grob, bottom = x.grob)
)

# Export the plot
png("plot_key_genes_ancestral.png", units = "px", width = 5000, height = 3000, res = 300)
grid.arrange(arrangeGrob(plot_key_genes_with_legend, left = y.grob, bottom = x.grob))
dev.off()


#evolved data

library(tidyverse)
#phosphate
phosphate_t_evolved_syn_response <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "phosphate") %>% filter(effect == "CC9311") %>% pull(GID)
phosphate_t_evolved_syn_response #only syn effect GIDs

all_results_alt_syn_response <- read_csv2('all_results_alt_pro_evolved.csv') %>%
  filter(GID %in% c(phosphate_t_evolved_syn_response)) %>%  #getting the GIDs above in syn evolved table
  select(GID, logFC, FDR, product)%>% mutate(significance = if_else(FDR< 0.05, "yes", "no"))

all_results_alt_syn_response$effect <- c("CC9311","CC9311","CC9311","CC9311","CC9311","CC9311")
all_results_alt_syn_response$condition <- c("phosphate","phosphate","phosphate","phosphate",
                                         "phosphate","phosphate")

view(all_results_alt_syn_response) 

phosphate_t_evolved_pro_response <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "phosphate") %>% filter(effect == "MIT9312") %>% pull(GID)
phosphate_t_evolved_syn_response #only pro effect GIDs

all_results_alt_pro_response <- read_csv2('all_results_alt_syn_evolved.csv') %>%
  filter(GID %in% c(phosphate_t_evolved_syn_response)) %>%  #getting the GIDs above in syn evolved table
  select(GID, logFC, FDR, product) %>% mutate(significance = if_else(FDR< 0.05, "yes", "no"))

all_results_alt_pro_response$effect <- c("MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312")
all_results_alt_pro_response$condition <- c("phosphate","phosphate","phosphate","phosphate",
                                            "phosphate","phosphate")


all_results_alt_pro_response 

phosphate_t_evolved<- list(all_results_alt_pro_response,all_results_alt_syn_response)
phosphate_t_evolved

library(reshape)
phosphate_t_evolved <- merge_recurse(phosphate_t_evolved)
head(phosphate_t_evolved)

phosphate_t_evolved<- phosphate_t_evolved %>%
  mutate(., effect = factor(effect, levels=c("MIT9312", "CC9311")))

#plot results

plot_phosphate_evolved <- ggplot(phosphate_t_evolved, aes(logFC, product))


plot_phosphate_evolved  <- plot_phosphate_evolved  + geom_col(aes(fill= significance,
                                                      width = 0.2)) +
  scale_fill_manual(name=NULL,
                    values=c("black", "grey"),
                    breaks=c("yes", "no"),
                    labels=c("FDR<0.05", "FDR>0.05")) +
  geom_vline(xintercept=0, size=1,colour="black") +
  theme(axis.text.y = element_text(size = 18, face = "bold"),
        axis.text.x = element_text(size = 18, face = "bold"), 
        axis.line = element_line(linetype = "solid"),
        panel.background=element_rect(fill="white", colour="black", linetype = 'solid'),
        panel.grid.major=element_line(size=0.15,linetype='solid', colour="gray90"),
        panel.grid.minor=element_blank(),
        axis.title.y=element_blank(),
        axis.title.x = element_text(size = 18, face = "bold"),
        legend.text = element_text(size= 18),legend.title = element_text(size=18),
        legend.position= 'bottom') +
  labs(x = "logFC relative to two-way cultures", y = NULL, size = NULL)+
  theme(axis.title.x=element_blank())
plot_phosphate_evolved


plot_phosphate_evolved  <- plot_phosphate_evolved  + facet_grid( ~ effect)+
  theme(strip.background = element_rect(colour="black", fill="white", 
                                        size=1.5, linetype="solid"))+
  theme(strip.text.x = element_text(size=18, color="black",
                                    face="bold.italic"),
        strip.text.y = element_text(size=18, color="black",
                                    face="bold.italic"))+
  scale_x_continuous(breaks = seq(-5, 5, 2.5), limits = c(-5, 5))

plot_phosphate_evolved

png("plot_phosphate_t_E.png", units="px", width=, 4000, height=2000, res=300)
print(plot_phosphate_evolved)
dev.off()

library(tidyverse)
#nitrogen
nitrogen_t_evolved_syn_response <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "nitrogen") %>% filter(effect == "CC9311") %>% pull(GID)
nitrogen_t_evolved_syn_response #only syn effect GIDs

nitrogen_t_evolved_syn_response<- c("EZ55_00391","EZ55_00390","EZ55_02700","EZ55_00801",
                                    "EZ55_02613","EZ55_00679","EZ55_01552","EZ55_00681","EZ55_03223",
                                    "EZ55_00689","EZ55_00690")
nitrogen_t_evolved_syn_response
all_results_alt_syn_response_nitrogen <- read_csv2('all_results_alt_pro_evolved.csv') %>%
  filter(GID %in% c(nitrogen_t_evolved_syn_response)) %>%  #getting the GIDs above in syn evolved table
  select(GID, logFC, FDR, product)%>% mutate(significance = if_else(FDR< 0.05, "yes", "no"))


all_results_alt_syn_response_nitrogen$effect <- c("CC9311","CC9311","CC9311","CC9311","CC9311","CC9311","CC9311",
                                                  "CC9311","CC9311")
all_results_alt_syn_response_nitrogen$condition <- c("nitrogen","nitrogen","nitrogen","nitrogen",
                                            "nitrogen","nitrogen","nitrogen","nitrogen","nitrogen")

all_results_alt_syn_response_nitrogen$product <- make.unique(all_results_alt_syn_response_nitrogen$product,sep = "_") 
view(all_results_alt_syn_response_nitrogen)

nitrogen_t_evolved_pro_response <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "nitrogen") %>% filter(effect == "MIT9312") %>% pull(GID)
nitrogen_t_evolved_pro_response #only pro effect GIDs

nitrogen_t_evolved_pro_response<- c("EZ55_00391","EZ55_00390","EZ55_02700","EZ55_00801",
                                    "EZ55_02613","EZ55_00679","EZ55_01552","EZ55_00681","EZ55_03223",
                                    "EZ55_00689","EZ55_00690")

all_results_alt_pro_response_nitrogen <- read_csv2('all_results_alt_syn_evolved.csv') %>%
  filter(GID %in% c(nitrogen_t_evolved_pro_response)) %>%  #getting the GIDs above in syn evolved table
  select(GID, logFC, FDR, product) %>% mutate(significance = if_else(FDR< 0.05, "yes", "no"))

all_results_alt_pro_response_nitrogen$effect <- c("MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312",
                                                  "MIT9312","MIT9312")
all_results_alt_pro_response_nitrogen$condition <- c("nitrogen","nitrogen","nitrogen","nitrogen",
                                                     "nitrogen","nitrogen","nitrogen",
                                                     "nitrogen","nitrogen")


all_results_alt_pro_response_nitrogen$product <- make.unique(all_results_alt_pro_response_nitrogen$product,sep = "_") 


nitrogen_t_evolved<- list(all_results_alt_pro_response_nitrogen,all_results_alt_syn_response_nitrogen)
nitrogen_t_evolved

library(reshape)
nitrogen_t_evolved <- merge_recurse(nitrogen_t_evolved) 

nitrogen_t_evolved<-nitrogen_t_evolved %>%
  mutate(., effect = factor(effect, levels=c("MIT9312", "CC9311")))

#plot results

plot_nitrogen_evolved <- ggplot(nitrogen_t_evolved, aes(logFC, product))


plot_nitrogen_evolved   <- plot_nitrogen_evolved   + geom_col(aes(fill= significance,
                                                     width = 0.2)) +
  scale_fill_manual(name=NULL,
                    values=c("black", "grey"),
                    breaks=c("yes", "no"),
                    labels=c("FDR<0.05", "FDR>0.05")) +
  geom_vline(xintercept=0, size=1,colour="black") +
  theme(axis.text.y = element_text(size = 18, face = "bold"),
        axis.text.x = element_text(size = 18, face = "bold"), 
        axis.line = element_line(linetype = "solid"),
        panel.background=element_rect(fill="white", colour="black", linetype = 'solid'),
        panel.grid.major=element_line(size=0.15,linetype='solid', colour="gray90"),
        panel.grid.minor=element_blank(),
        axis.title.y=element_blank(),
        axis.title.x = element_text(size = 18, face = "bold"),
        legend.text = element_text(size= 18),legend.title = element_text(size=18),
        legend.position= 'bottom') +
  labs(x = "logFC relative to two-way cultures", y = NULL, size = NULL)+
  theme(axis.title.x=element_blank())
plot_nitrogen_evolved  


plot_nitrogen_evolved   <- plot_nitrogen_evolved    + facet_grid( ~ effect)+
  theme(strip.background = element_rect(colour="black", fill="white", 
                                        size=1.5, linetype="solid"))+
  theme(strip.text.x = element_text(size=18, color="black",
                                    face="bold.italic"),
        strip.text.y = element_text(size=18, color="black",
                                    face="bold.italic"))+
  scale_x_continuous(breaks = seq(-6, 5, 2.5), limits = c(-6, 6))

plot_nitrogen_evolved 

png("plot_nitrogen_t_E.png", units="px", width=, 4000, height=2000, res=300)
print(plot_nitrogen_evolved )
dev.off()


#stress
stress_evolved_syn_response <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "stress") %>% filter(effect == "CC9311")%>% pull(GID)
view(stress_evolved_syn_response) #only syn effect GIDs

all_results_alt_syn_response_stress <- read_csv2('all_results_alt_pro_evolved.csv') %>%
  filter(GID %in% c(stress_evolved_syn_response)) %>%  #getting the GIDs above in syn evolved table
  select(GID, logFC, FDR, product)%>% mutate(significance = if_else(FDR< 0.05, "yes", "no"))
all_results_alt_syn_response_stress

all_results_alt_syn_response_stress$effect <- c("CC9311","CC9311","CC9311","CC9311","CC9311","CC9311","CC9311",
                                        "CC9311","CC9311","CC9311","CC9311","CC9311","CC9311","CC9311",
                                        "CC9311","CC9311","CC9311","CC9311","CC9311","CC9311","CC9311")
all_results_alt_syn_response_stress$condition <- c("stress","stress","stress","stress",
                                                   "stress","stress","stress",
                                                   "stress","stress","stress","stress","stress",
                                                   "stress","stress","stress","stress","stress",
                                                   "stress","stress","stress","stress")

all_results_alt_syn_response_stress$product <- make.unique(all_results_alt_syn_response_stress$product,sep = "_") 
all_results_alt_syn_response_stress 
stress_evolved_pro_response <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "stress") %>% filter(effect == "MIT9312") %>% pull(GID)
stress_evolved_pro_response

all_results_alt_pro_response_stress <- read_csv2('all_results_alt_syn_evolved.csv') %>%
  filter(GID %in% c(stress_evolved_pro_response)) %>%  #getting the GIDs above in syn evolved table
  select(GID, logFC, FDR, product) %>% mutate(significance = if_else(FDR< 0.05, "yes", "no"))
dim(all_results_alt_pro_response_stress)

all_results_alt_pro_response_stress$effect <- c("MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312",
                                                "MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312",
                                                "MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312")
all_results_alt_pro_response_stress$condition <- c("stress","stress","stress","stress",
                                                   "stress","stress","stress",
                                                   "stress","stress","stress","stress","stress",
                                                   "stress","stress","stress","stress","stress",
                                                   "stress","stress","stress","stress")


all_results_alt_pro_response_stress$product <- make.unique(all_results_alt_pro_response_stress$product,sep = "_") 


stress_evolved<- list(all_results_alt_pro_response_stress,all_results_alt_syn_response_stress)
stress_evolved

library(reshape)
stress_evolved <- merge_recurse(stress_evolved) 

view(stress_evolved )

stress_evolved<-stress_evolved %>%
  mutate(., effect = factor(effect, levels=c("MIT9312", "CC9311")))


#plot results

plot_stress_evolved <- ggplot(stress_evolved , aes(logFC, product))


plot_stress_evolved   <- plot_stress_evolved  + geom_col(aes(fill= significance,
                                                   width = 0.2)) +
  scale_fill_manual(name=NULL,
                    values=c("black", "grey"),
                    breaks=c("yes", "no"),
                    labels=c("FDR<0.05", "FDR>0.05")) +
  geom_vline(xintercept=0, size=1,colour="black") +
  theme(axis.text.y = element_text(size = 18, face = "bold"),
        axis.text.x = element_text(size = 18, face = "bold"), 
        axis.line = element_line(linetype = "solid"),
        panel.background=element_rect(fill="white", colour="black", linetype = 'solid'),
        panel.grid.major=element_line(size=0.15,linetype='solid', colour="gray90"),
        panel.grid.minor=element_blank(),
        axis.title.y=element_blank(),
        axis.title.x = element_text(size = 18, face = "bold"),
        legend.text = element_text(size= 18),legend.title = element_text(size=18),
        legend.position= 'bottom') +
  labs(x = "logFC relative to two-way cultures", y = NULL, size = NULL)+
  theme(axis.title.x=element_blank())
plot_stress_evolved 


plot_stress_evolved  <- plot_stress_evolved   + facet_grid( ~ effect)+
  theme(strip.background = element_rect(colour="black", fill="white", 
                                        size=1.5, linetype="solid"))+
  theme(strip.text.x = element_text(size=18, color="black",
                                    face="bold.italic"),
        strip.text.y = element_text(size=18, color="black",
                                    face="bold.italic"))+
  scale_x_continuous(breaks = seq(-5, 5, 2.5), limits = c(-5, 5))

plot_stress_evolved 

png("plot_stress_E.png", units="px", width=, 4000, height=2000, res=300)
print(plot_stress_evolved )
dev.off()

#nutrient
nutrient_evolved_syn_response <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "nutrient") %>% filter(effect == "CC9311") %>% pull(GID)
nutrient_evolved_syn_response

all_results_alt_syn_response_nutrient <- read_csv2('all_results_alt_pro_evolved.csv') %>%
  filter(GID %in% c(nutrient_evolved_syn_response)) %>%  #getting the GIDs above in syn evolved table
  select(GID, logFC, FDR, product)%>% mutate(significance = if_else(FDR< 0.05, "yes", "no"))
dim(all_results_alt_syn_response_nutrient)

all_results_alt_syn_response_nutrient$effect <- c("CC9311","CC9311","CC9311","CC9311","CC9311","CC9311","CC9311",
                                                "CC9311","CC9311","CC9311","CC9311","CC9311","CC9311",
                                                "CC9311","CC9311","CC9311","CC9311","CC9311","CC9311","CC9311")
          
all_results_alt_syn_response_nutrient$condition <- c("nutrient","nutrient","nutrient","nutrient",
                                                   "nutrient","nutrient","nutrient",
                                                   "nutrient","nutrient","nutrient","nutrient","nutrient","nutrient",
                                                   "nutrient","nutrient","nutrient","nutrient","nutrient","nutrient","nutrient")


all_results_alt_syn_response_nutrient$product <- make.unique(all_results_alt_syn_response_nutrient$product,sep = "_") 
view(all_results_alt_syn_response_nutrient)

nutrient_evolved_pro_response  <- read_csv2('phosphate_nitrogen_transporters_stress.csv') %>%
  filter(condition == "nutrient") %>% filter(effect == "MIT9312") %>% pull(GID)
nutrient_evolved_pro_response

all_results_alt_pro_response_nutrient <- read_csv2('all_results_alt_syn_evolved.csv') %>%
  filter(GID %in% c(nutrient_evolved_pro_response)) %>%  #getting the GIDs above in syn evolved table
  select(GID, logFC, FDR, product) %>% mutate(significance = if_else(FDR< 0.05, "yes", "no"))
dim(all_results_alt_pro_response_nutrient)

all_results_alt_pro_response_nutrient$effect <- c("MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312",
                                                "MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312",
                                                "MIT9312","MIT9312","MIT9312","MIT9312","MIT9312","MIT9312")
all_results_alt_pro_response_nutrient$condition <- c("nutrient","nutrient","nutrient","nutrient",
                                                   "nutrient","nutrient","nutrient",
                                                   "nutrient","nutrient","nutrient","nutrient","nutrient","nutrient",
                                                   "nutrient","nutrient","nutrient","nutrient","nutrient","nutrient",
                                                   "nutrient")


all_results_alt_pro_response_nutrient$product <- make.unique(all_results_alt_pro_response_nutrient$product,sep = "_") 
all_results_alt_pro_response_nutrient

nutrient_evolved<- list(all_results_alt_pro_response_nutrient,all_results_alt_syn_response_nutrient)
nutrient_evolved

library(reshape)
nutrient_evolved<- merge_recurse(nutrient_evolved) 
dim(nutrient_evolved)

nutrient_evolved<-nutrient_evolved %>%
  mutate(., effect = factor(effect, levels=c("MIT9312", "CC9311")))

plot_nutrient_evolved <- ggplot(nutrient_evolved, aes(logFC, product))


plot_nutrient_evolved <- plot_nutrient_evolved  + geom_col(aes(fill= significance,
                                                       width = 0.2)) +
  scale_fill_manual(name=NULL,
                    values=c("black", "grey"),
                    breaks=c("yes", "no"),
                    labels=c("FDR<0.05", "FDR>0.05")) +
  geom_vline(xintercept=0, size=1,colour="black") +
  theme(axis.text.y = element_text(size = 18, face = "bold"),
        axis.text.x = element_text(size = 18, face = "bold"),
        axis.line = element_line(linetype = "solid"),
        panel.background=element_rect(fill="white", colour="black", linetype = 'solid'),
        panel.grid.major=element_line(size=0.15,linetype='solid', colour="gray90"),
        panel.grid.minor=element_blank(),
        axis.title.y=element_blank(),
        axis.title.x = element_text(size = 18, face = "bold"),
        legend.text = element_text(size= 18),legend.title = element_text(size=18),
        legend.position= 'bottom') +
  labs(x = "logFC relative to two-way cultures", y = NULL, size = NULL)+
  theme(axis.title.x=element_blank())
plot_nutrient_evolved 


plot_nutrient_evolved   <- plot_nutrient_evolved   + facet_grid( ~ effect)+
  theme(strip.background = element_rect(colour="black", fill="white", 
                                        size=1.5, linetype="solid"))+
  theme(strip.text.x = element_text(size=18, color="black",
                                    face="bold.italic"),
        strip.text.y = element_text(size=18, color="black",
                                    face="bold.italic"))+
  
  scale_x_continuous(breaks = seq(-5, 5, 2.5), limits = c(-5, 5))

plot_nutrient_evolved  


png("plot_carbon_E.png", units="px", width=, 4000, height=2000, res=300)
print(plot_nutrient_evolved )
dev.off()

#putting all plots together
library(cowplot)
library(grid)
library(gridExtra)


top_row <- plot_grid(
  plot_nutrient_evolved + theme(legend.position = "none"),
  plot_nitrogen_evolved + theme(legend.position = "none"),
  labels = c('A', 'B'), label_size = 18, align = 'v', axis = 'l'
)

bottom_row <- plot_grid(
  plot_phosphate_evolved + theme(legend.position = "none"),
  plot_stress_evolved + theme(legend.position = "none"),
  labels = c('C', 'D'), label_size = 18, align = 'v', axis = 'l'
)

# Combine top and bottom rows
plot_key_genes_evolved <- plot_grid(
  top_row, bottom_row, 
  ncol = 1, align = "hv", 
  rel_heights = c(2, 2), 
  rel_widths = c(2, 2)
)

# Extract the legend
legend_evolved <- get_legend(
  plot_phosphate_evolved + theme(legend.position = "bottom")
)

# Add the legend below the combined plot
plot_key_genes_evolved_with_legend <- plot_grid(
  plot_key_genes_evolved, legend_evolved, 
  ncol = 1, rel_heights = c(1, 0.1) # Adjust relative heights
)

# Add axis labels
y.grob <- textGrob(
  "genes", 
  gp = gpar(fontface = "bold", col = "black", fontsize = 26), 
  rot = 90
)

x.grob <- textGrob(
  "logFC relative to two-way cultures", 
  gp = gpar(fontface = "bold", col = "black", fontsize = 26)
)

# Add axis labels to the final plot
final_plot_evolved <- grid.arrange(
  arrangeGrob(plot_key_genes_evolved_with_legend, left = y.grob, bottom = x.grob)
)

# Export the plot
png("plot_key_genes_evolved.png", units = "px", width = 5000, height = 3000, res = 300)
grid.arrange(arrangeGrob(plot_key_genes_evolved_with_legend, left = y.grob, bottom = x.grob))
dev.off()
