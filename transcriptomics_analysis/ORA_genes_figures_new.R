library(tidyverse)
library(cowplot)

#Ancestral
#ORA Pro
pro_ORA <- read_csv2('sig_pro_ancestral.csv')
view(pro_ORA) 

pro_ORA_new_df$conclusion = factor(pro_ORA_new_df$conclusion,
                         levels = c("increased" , "neutral" , "decreased"))
#for this line to work need to obtain pro_ORA_new_df below

pro_ORA_plot <- pro_ORA_new_df %>% #see how to obtain pro_ORA_new_df below
  ggplot(aes(reorder(Description, -pvalue), Count)) + 
  geom_col(aes(fill = conclusion), show.legend = TRUE) + #need to add it to all levels to appear
  guides(fill = guide_legend(title="direction: ")) +
  scale_fill_manual(values = c("increased" = "red",         
                               "neutral" = "black",
                               "decreased" = "blue"),
                    drop = FALSE)+
  coord_flip()+ 
  scale_y_continuous(breaks = seq(0, 25, 5), limits = c(0,25))+
  labs(x="Kegg categories",y="Count")+
  theme_classic(base_size = 18)+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())

pro_ORA_plot

?geom_col
?reorder

#adding up or down information to figure

#need sig table

pro_results <- read_csv2("all_results_pro_ancestral.csv")

#getting gene ids for each pathway
#photosynthesis

photosynthesis_pro <- pro_ORA %>% 
  filter(Description == "Photosynthesis - Prochlorococcus marinus MIT 9312")#filter the category

photosynthesis_pro 
photosynthesis_pro <- photosynthesis_pro %>%
  mutate(geneID = gsub('/',',',photosynthesis_pro$geneID)) #removing the /

photosynthesis_genes_pro<- cat(gsub("(\\w+)", '"\\1"', photosynthesis_pro$geneID)) #adding quotes

photosynthesis_pro_products  <- pro_results  %>% 
  filter(GID %in% c("PMT9312_0462","PMT9312_0468","PMT9312_1532","PMT9312_0230",
                    "PMT9312_1545","PMT9312_1543","PMT9312_0894","PMT9312_1700",
                    "PMT9312_0321","PMT9312_0469","PMT9312_0225","PMT9312_0581",
                    "PMT9312_1144","PMT9312_1531","PMT9312_1086","PMT9312_0300",
                    "PMT9312_1547","PMT9312_1548","PMT9312_1546","PMT9312_1670",
                    "PMT9312_1544")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(photosynthesis_pro_products$conclusion)#-15 #decreased
#if negative, decreased
#if positive, increased
#if 0, neutral

#ribosome

ribosome_pro <- pro_ORA %>% 
  filter(Description == "Ribosome - Prochlorococcus marinus MIT 9312")#filter the category

ribosome_pro <- ribosome_pro %>%
  mutate(geneID = gsub('/',',',ribosome_pro$geneID)) #removing the /

ribosome_pro<- cat(gsub("(\\w+)", '"\\1"', ribosome_pro$geneID)) #adding quotes


ribosome_pro_products  <- pro_results  %>% 
  filter(GID %in% c("PMT9312_0475","PMT9312_0530","PMT9312_1638","PMT9312_1644","PMT9312_1637","PMT9312_1634","PMT9312_0761","PMT9312_0205","PMT9312_1641","PMT9312_1630","PMT9312_1629","PMT9312_1647","PMT9312_1650","PMT9312_1625","PMT9312_1624","PMT9312_1602")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC< 0, -1, 1))

sum(ribosome_pro_products$conclusion) #-6 decreased

#oxidative phosphorylation

OP_pro <- pro_ORA %>% 
  filter(Description == "Oxidative phosphorylation - Prochlorococcus marinus MIT 9312")#filter the category

OP_pro<- OP_pro %>%
  mutate(geneID = gsub('/',',',OP_pro$geneID)) #removing the /

OP_pro<- cat(gsub("(\\w+)", '"\\1"', OP_pro$geneID)) #adding quotes


OP_pro_products  <- pro_results  %>% 
  filter(GID %in% c("PMT9312_1354","PMT9312_0512","PMT9312_1532","PMT9312_1545","PMT9312_1543","PMT9312_0434","PMT9312_1531","PMT9312_1547","PMT9312_1548","PMT9312_1546","PMT9312_1544")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC< 0, -1, 1))

sum(OP_pro_products$conclusion) #-5 decreased

#NER

NER_pro <- pro_ORA %>% 
  filter(Description == "Nucleotide excision repair - Prochlorococcus marinus MIT 9312")#filter the category

NER_pro <- NER_pro %>%
  mutate(geneID = gsub('/',',',NER_pro$geneID)) #removing the /

NER_pro<- cat(gsub("(\\w+)", '"\\1"', NER_pro$geneID)) #adding quotes


NER_pro_products  <- pro_results %>% 
  filter(GID %in% c("PMT9312_0961","PMT9312_1804","PMT9312_0306","PMT9312_1741")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC< 0, -1, 1))

sum(NER_pro_products$conclusion) #4 #increased

#TCA

TCA_pro <- pro_ORA %>% 
  filter(Description == "Citrate cycle (TCA cycle) - Prochlorococcus marinus MIT 9312")#filter the category

TCA_pro <- TCA_pro %>%
  mutate(geneID = gsub('/',',',TCA_pro$geneID)) #removing the /

TCA_pro<- cat(gsub("(\\w+)", '"\\1"', TCA_pro$geneID)) #adding quotes


TCA_pro_products  <- pro_results  %>% 
  filter(GID %in% c("PMT9312_1354","PMT9312_1688","PMT9312_1559","PMT9312_0400")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC< 0, -1, 1))

sum(TCA_pro_products$conclusion) #2 #increased

#adding new column with conclusion to ORA table

pro_ORA_new_df <- pro_ORA %>% filter(pvalue <0.05)%>%
  mutate(., Description = recode(.x=Description,
                                 "Photosynthesis - Prochlorococcus marinus MIT 9312" = "Photosynthesis",
                                 "Ribosome - Prochlorococcus marinus MIT 9312" = "Ribosome",
                                 "Oxidative phosphorylation - Prochlorococcus marinus MIT 9312" = "Oxidative phosphorylation",
                                 "Nucleotide excision repair - Prochlorococcus marinus MIT 9312" = "Nucleotide excision repair",
                                 "Citrate cycle (TCA cycle) - Prochlorococcus marinus MIT 9312" = "Citrate cycle (TCA cycle)"))
pro_ORA_new_df$conclusion <- c("decreased","decreased","decreased","increased","increased")
view(pro_ORA_new_df) #adding to the figure

#Syn 9311

syn9311_ORA <- read_csv2('sig_syn_ancestral.csv')

syn_ORA_new_df$conclusion = factor(syn_ORA_new_df$conclusion,
                                   levels = c("increased" , "neutral" , "decreased"))
#for this line to work need to obtain syn_ORA_new_df below


syn9311_ORA_plot <- syn_ORA_new_df %>% #see how to obtain syn_ORA_new_df below
  ggplot(aes(reorder(Description, -pvalue), Count)) + 
  guides(fill = guide_legend(title="direction: ")) +
  geom_col(aes(fill = conclusion),show.legend = TRUE) + 
  scale_fill_manual(values = c("increased" = "red",         
                               "neutral" = "black",
                               "decreased" = "blue"),
                    drop = FALSE)+
  coord_flip()+
  scale_y_continuous(breaks = seq(0, 25, 5), limits = c(0,25))+
  labs(x="Kegg categories",y="Count")+
  theme_classic(base_size = 18)+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())


syn9311_ORA_plot

#getting results table

syn9311_results<- read_csv2("all_results_syn_ancestral.csv")

#getting gene ids for each pathway
#glutathione met

glutathione_syn <- syn9311_ORA %>% 
  filter(Description == "Glutathione metabolism - Synechococcus sp. CC9311")#filter the category

glutathione_syn <-glutathione_syn %>%
  mutate(geneID = gsub('/',',',glutathione_syn$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"', glutathione_syn$geneID)) #adding quotes

glutathione_syn_products  <- syn9311_results %>% 
  filter(GID %in% c("sync_1688","sync_1002","sync_0096","sync_1931","sync_0214","sync_2850","sync_1820","sync_2245")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(glutathione_syn_products$conclusion)#2 #increased

#PPP

PPP_syn <- syn9311_ORA %>% 
  filter(Description == "Pentose phosphate pathway - Synechococcus sp. CC9311")#filter the category

PPP_syn  <-PPP_syn  %>%
  mutate(geneID = gsub('/',',',PPP_syn$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"', PPP_syn$geneID)) #adding quotes

PPP_syn_products  <- syn9311_results %>% 
  filter(GID %in% c("sync_1918","sync_1688","sync_2008","sync_1002","sync_1376","sync_0130","sync_2287","sync_1683","sync_1689","sync_1703")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(PPP_syn_products$conclusion)#-6 #decreased

#Carotenoid

carotenoid_syn <- syn9311_ORA %>% 
  filter(Description == "Carotenoid biosynthesis - Synechococcus sp. CC9311")#filter the category

carotenoid_syn <-carotenoid_syn %>%
  mutate(geneID = gsub('/',',',carotenoid_syn$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"', carotenoid_syn$geneID)) #adding quotes

carotenoid_syn_products  <- syn9311_results %>% 
  filter(GID %in% c("sync_0336","sync_2612","sync_2607","sync_0974","sync_2608")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(carotenoid_syn_products$conclusion)#5 increased

#Lysine biosynthesis

LB_syn <- syn9311_ORA %>% 
  filter(Description == "Lysine biosynthesis - Synechococcus sp. CC9311")#filter the category

LB_syn <-LB_syn  %>%
  mutate(geneID = gsub('/',',',LB_syn$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"', LB_syn$geneID)) #adding quotes

LB_syn_products  <- syn9311_results %>% 
  filter(GID %in% c("sync_0744","sync_0075","sync_1531","sync_1368","sync_0372","sync_0068")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(LB_syn_products$conclusion)#4 increased

#NER

NER_syn <- syn9311_ORA %>% 
  filter(Description == "Nucleotide excision repair - Synechococcus sp. CC9311")#filter the category

NER_syn  <-NER_syn   %>%
  mutate(geneID = gsub('/',',',NER_syn$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"', NER_syn$geneID)) #adding quotes

NER_syn_products  <- syn9311_results %>% 
  filter(GID %in% c("sync_1679","sync_0227","sync_0074","sync_2806")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(NER_syn_products$conclusion)#4 increased

#adding new column with conclusion to ORA table

syn_ORA_new_df <- syn9311_ORA %>% filter(pvalue <0.05)%>%
  mutate(., Description = recode(.x=Description,
                                 "Glutathione metabolism - Synechococcus sp. CC9311" = "Glutathione metabolism ",
                                 "Pentose phosphate pathway - Synechococcus sp. CC9311" = "Pentose phosphate pathway",
                                 "Carotenoid biosynthesis - Synechococcus sp. CC9311" = "Carotenoid biosynthesis",
                                 "Lysine biosynthesis - Synechococcus sp. CC9311" = "Lysine biosynthesis",
                                 "Nucleotide excision repair - Synechococcus sp. CC9311" = "Nucleotide excision repair"))
syn_ORA_new_df$conclusion <- c("increased","decreased","increased","increased","increased")
view(syn_ORA_new_df) #adding to the figure

#Alt
#We won't be including the overall 3 vs 2 way response for alteromonas
#difficult to interpret

#alt_ORA <- read_csv2('sig_alt_comp_single_kos.csv')

#alt_ORA_plot <- alt_ORA  %>% filter(pvalue <0.01)%>%
 # ggplot(aes(reorder(Description, -pvalue), Count)) + 
  #geom_col(aes(fill = pvalue)) + 
  #scale_fill_gradient(name="p-value",low = "blue", 
   #                   high = "red",
    #                  breaks = seq(0, 0.01,0.005), limits = c(0,0.01))+
  #coord_flip()+
  #labs(x="Kegg categories",y="Count")+
  #theme_classic(base_size = 12)+
  #theme(axis.title=element_text(size=14,face="bold"))+
  #theme(legend.text = element_text(color = "black", size=14))


#alt_ORA_plot

#Alt #pro

alt_pro_ORA <- read_csv2('sig_alt_comp_single_pro_kos.csv')

alt_pro_ORA_new_df$conclusion = factor(alt_pro_ORA_new_df$conclusion,
                                   levels = c("increased" , "neutral" , "decreased"))
#for this line to work need to obtain alt_pro_ORA_new_df below

  
alt_pro_ORA_plot <- alt_pro_ORA_new_df %>%
  ggplot(aes(reorder(Description, -pvalue), Count)) + 
  geom_col(aes(fill = conclusion),show.legend = TRUE) + 
  guides(fill = guide_legend(title="direction: ")) +
  scale_fill_manual(
    values = c("red","black","blue"),
    breaks = c("increased", "neutral","decreased"),
    labels = c("increased","neutral","decreased"),drop = FALSE)+
  coord_flip()+
  scale_y_continuous(breaks = seq(0, 55, 5), limits = c(0,55))+
  labs(x="Kegg categories",y="Count")+
  theme_classic(base_size = 18)+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())

alt_pro_ORA_plot

#getting results table

alt_pro_results <- read_csv2("DGE_genes_Alt_comp_vs_single_pro.csv")#only sig genes
  
head(alt_pro_results )
KO_info <- read_csv2("KO_EZ55.csv")
head(KO_info)
#need to join with ko


alt_pro_results_kos <- inner_join(alt_pro_results, KO_info, by=("GID"))


#getting gene ids for each pathway
#ribosome

ribosome_alt <- alt_pro_ORA %>% 
  filter(Description == "Ribosome")

ribosome_alt  <-ribosome_alt  %>%
  mutate(geneID = gsub('/',',',ribosome_alt$geneID)) #removing the /

ribosome_alt

cat(gsub("(\\w+)", '"\\1"', ribosome_alt$geneID))#adding quotes

alt_pro_results_kos

ribosome_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K02914","K02909","K02990","K02952","K02886","K02919","K02890","K02982","K02864","K02871","K02911","K02963","K02965","K02988","K02897","K02892","K02926","K02874","K02992","K02939","K02878","K02956","K02906","K02863","K02935","K02967","K02931","K02895","K02970","K02913","K02950","K02996","K02876","K02881","K02904","K02946","K02933","K02961","K02907")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(ribosome_alt_products$conclusion)#25 #increased

#bio of cofactors

BC_alt <- alt_pro_ORA %>% 
  filter(Description == "Biosynthesis of cofactors")

BC_alt <-BC_alt  %>%
  mutate(geneID = gsub('/',',',BC_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"', BC_alt$geneID))#adding quotes


BC_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K02496","K08310","K00600","K00012","K01918","K02227","K01956","K00963","K01465","K00940","K03517","K00228","K00767","K00789","K08973","K11752","K00254","K03147","K03635","K00609","K03184","K01939","K11753","K04487","K01937","K01012","K03639","K00652","K11754","K00793","K00858","K01885","K00969","K00457","K01556","K00950","K22226","K01491","K01955","K02257","K00794","K02169","K00077","K03472","K14652","K08679","K14153","K00059","K01113","K00287","K01665","K02170","K00859","K01756")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(BC_alt_products$conclusion)#34 #increased

#Carbon metabolism

CM_alt <- alt_pro_ORA %>% 
  filter(Description == "Carbon metabolism")

CM_alt <- CM_alt  %>%
  mutate(geneID = gsub('/',',',CM_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"', CM_alt$geneID))#adding quotes


CM_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00033","K01676","K00134","K00058","K00024","K01825","K15918","K01782","K00600","K00029","K01647","K01807","K13788","K01623","K01682","K01007","K00927","K01638","K01610","K00830","K00626","K00873","K00140","K00281","K01679","K00605","K00163","K00948","K01491","K01689","K03781","K00239","K00036","K01637","K02437","K01738","K02160","K00850","K01079","K01690","K00627","K01962","K00121","K07516","K00640","K00851")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(CM_alt_products$conclusion)#18 #increased

#Carbon metabolism

VLI_alt <- alt_pro_ORA %>% 
  filter(Description == "Valine, leucine and isoleucine degradation")
 
VLI_alt <- VLI_alt  %>%
  mutate(geneID = gsub('/',',',VLI_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"', VLI_alt$geneID))#adding quotes


VLI_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01029","K01825","K01782","K01028","K00249","K00632","K13766","K00626","K00140","K01969","K00020","K00166","K00253","K01968","K01692","K00263","K01640","K09699","K00167")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
view(VLI_alt_products)
sum(VLI_alt_products$conclusion)#-6 #decreased

#Biosynthesis of aa

Bio_aa_alt <- alt_pro_ORA %>% 
  filter(Description == "Biosynthesis of amino acids")

Bio_aa_alt <- Bio_aa_alt  %>%
  mutate(geneID = gsub('/',',',Bio_aa_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"', Bio_aa_alt$geneID))#adding quotes


Bio_aa_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00931","K00134","K00058","K00147","K00600","K01735","K03786","K01647","K01807","K14187","K00789","K00290","K00651","K01623","K01682","K00928","K01652","K00817","K00927","K00265","K00873","K00766","K00133","K00948","K01689","K00500","K01658","K01649","K01738","K00850","K01079","K01626","K00640")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(Bio_aa_alt_products$conclusion)#16 #increased

#Flagellar assembly

FA_alt <- alt_pro_ORA %>% 
  filter(Description == "Flagellar assembly")

FA_alt  <- FA_alt   %>%
  mutate(geneID = gsub('/',',',FA_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"', FA_alt$geneID))#adding quotes


FA_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K02406","K02416","K02556","K02386","K02388","K02389","K02400","K02391","K10943","K02412","K02414","K02390","K02398","K02392","K02394","K02421")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(FA_alt_products$conclusion)#7 #increased

#Bac chemotaxis

BC_alt <- alt_pro_ORA %>% 
  filter(Description == "Bacterial chemotaxis")

BC_alt  <- BC_alt   %>%
  mutate(geneID = gsub('/',',',BC_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',BC_alt$geneID))#adding quotes


BC_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K03407","K02416","K02556","K03406","K03414","K03413","K03408","K03410","K03415","K03776","K03412","K00575")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(BC_alt_products$conclusion)#13 #increased

#AAG metabolism

AAG_alt <- alt_pro_ORA %>% 
  filter(Description == "Alanine, aspartate and glutamate metabolism")

AAG_alt  <- AAG_alt   %>%
  mutate(geneID = gsub('/',',',AAG_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',AAG_alt$geneID))#adding quotes


AAG_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00764","K01580","K01956","K13821","K00609","K01424","K01939","K00135","K01437","K00265","K00830","K01955","K00820","K13051","K00262","K01756")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(AAG_alt_products$conclusion)#14 #increased

#Pyruvate metabolism

Pyruvate_alt <- alt_pro_ORA %>% 
  filter(Description == "Pyruvate metabolism")

Pyruvate_alt   <- Pyruvate_alt    %>%
  mutate(geneID = gsub('/',',',Pyruvate_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',Pyruvate_alt$geneID))#adding quotes


Pyruvate_alt   <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01676","K00024","K00029","K13788","K01007","K00138","K01638","K01610","K00626","K00873","K00114","K00101","K01679","K00163","K01649","K02160","K00627","K01962","K00121")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

view(Pyruvate_alt )
sum(Pyruvate_alt$conclusion)#2 #increased

#Fatty acid metabolism

FA_alt <- alt_pro_ORA %>% 
  filter(Description == "Fatty acid metabolism")

FA_alt  <- FA_alt   %>%
  mutate(geneID = gsub('/',',',FA_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',FA_alt$geneID))#adding quotes


FA_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01825","K01782","K01897","K00249","K00632","K01716","K00626","K06445","K02160","K00507","K01692","K00059","K01962","K07516","K22770")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
view(FA_alt_products)
sum(FA_alt_products$conclusion)#-5 #decreased

#Purine metabolism

purine_alt <- alt_pro_ORA %>% 
  filter(Description == "Purine metabolism")

purine_alt  <- purine_alt   %>%
  mutate(geneID = gsub('/',',',purine_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',purine_alt$geneID))#adding quotes


purine_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01952","K01933","K00764","K00602","K01945","K01589","K01951","K00088","K01835","K00940","K09913","K13483","K01939","K11177","K00526","K01524","K00839","K00948","K01768","K00942","K01515","K04765","K11178","K01756")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(purine_alt_products$conclusion)#18 #increased

#Fatty acid degradation

FA_degr_alt <- alt_pro_ORA %>% 
  filter(Description == "Fatty acid degradation")

FA_degr_alt  <- FA_degr_alt   %>%
  mutate(geneID = gsub('/',',',FA_degr_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',FA_degr_alt$geneID))#adding quotes


FA_degr_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01825","K01782","K01897","K07517","K00249","K00496","K00632","K00626","K06445","K01692","K00121","K07516")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(FA_degr_alt_products$conclusion)#2 #decreased

#Aminoacyl-tRNA biosynthesis

AA_tRNA_alt <- alt_pro_ORA %>% 
  filter(Description == "Aminoacyl-tRNA biosynthesis")

AA_tRNA_alt  <- AA_tRNA_alt  %>%
  mutate(geneID = gsub('/',',',AA_tRNA_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',AA_tRNA_alt$geneID))#adding quotes


AA_tRNA_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01867","K01874","K01876","K01879","K01869","K01870","K01889","K01887","K04567","K01885","K01892","K00604")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(AA_tRNA_alt_products$conclusion)#8 #increased

#Glycolysis

Glycolysis_alt <- alt_pro_ORA %>% 
  filter(Description == "Glycolysis / Gluconeogenesis")

Glycolysis_alt  <- Glycolysis_alt %>%
  mutate(geneID = gsub('/',',',Glycolysis_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',Glycolysis_alt$geneID))#adding quotes


Glycolysis_alt_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00134","K01835","K01623","K01007","K00927","K00138","K01610","K00873","K00114","K00163","K01689","K01785","K00850","K00627","K00121")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(Glycolysis_alt_alt_products$conclusion)#4 #increased

#Nucleotide metabolism

nucleotide_alt <- alt_pro_ORA %>% 
  filter(Description == "Nucleotide metabolism")

nucleotide_alt  <- nucleotide_alt %>%
  mutate(geneID = gsub('/',',',nucleotide_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',nucleotide_alt$geneID))#adding quotes


nucleotide_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01951","K00857","K00088","K00940","K09913","K13483","K01939","K11177","K01937","K00526","K00942","K04765","K11178","K00945","K06287","K01756")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(nucleotide_alt_products$conclusion)#8 #increased

#Propanoate metabolism

proponoate_alt <- alt_pro_ORA %>% 
  filter(Description == "Propanoate metabolism")

proponoate_alt  <- proponoate_alt %>%
  mutate(geneID = gsub('/',',',proponoate_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',proponoate_alt$geneID))#adding quotes


proponoate_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01825","K01782","K13788","K01682","K03417","K00140","K00166","K01908","K01659","K02160","K01692","K09699","K01962","K00167")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(proponoate_alt_products$conclusion)#0 neutral

#Lipoic acid metabolism

LA_alt <- alt_pro_ORA %>% 
  filter(Description == "Lipoic acid metabolism")

LA_alt <- LA_alt %>%
  mutate(geneID = gsub('/',',',LA_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',LA_alt$geneID))#adding quotes


LA_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00281","K00605","K00166","K00163","K02437","K09699","K00627","K00167")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(LA_alt_products$conclusion)#0 neutral

#Folate biosynthesis

folate_alt <- alt_pro_ORA %>% 
  filter(Description == "Folate biosynthesis")

folate_alt <- folate_alt %>%
  mutate(geneID = gsub('/',',',folate_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',folate_alt$geneID))#adding quotes


folate_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K13938","K08310","K03635","K03639","K11754","K00950","K00500","K14652","K01724","K01113","K00287","K01665")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(folate_alt_products$conclusion)#0 decreased

#Glyoxylate met

Glyoxylate_alt <- alt_pro_ORA %>% 
  filter(Description == "Glyoxylate and dicarboxylate metabolism")

Glyoxylate_alt <- Glyoxylate_alt %>%
  mutate(geneID = gsub('/',',',Glyoxylate_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',Glyoxylate_alt$geneID))#adding quotes


Glyoxylate_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00024","K15918","K00600","K01647","K01682","K01638","K00830","K00626","K00281","K00605","K03781","K01637","K02437")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
Glyoxylate_alt_products
sum(Glyoxylate_alt_products$conclusion)#10 increased

#Biolfilm formation

biolfilm_alt <- alt_pro_ORA %>% 
  filter(Description == "Biofilm formation - Vibrio cholerae")
biolfilm_alt

biolfilm_alt <- biolfilm_alt %>%
  mutate(geneID = gsub('/',',',biolfilm_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',biolfilm_alt$geneID))#adding quotes


biolfilm_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K03563","K03087","K10943","K20920","K02458","K02456","K16554","K02460","K10914","K10942","K20988","K10924","K00640")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
view(biolfilm_alt_products)
sum(biolfilm_alt_products$conclusion)#-1 decreased


#Sulfur relay system

SRS_alt <- alt_pro_ORA %>% 
  filter(Description == "Sulfur relay system")


SRS_alt <- SRS_alt%>%
  mutate(geneID = gsub('/',',',SRS_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',SRS_alt$geneID))#adding quotes


SRS_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K03635","K07235","K04487","K03639","K00566","K01011","K04085")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(SRS_alt_products$conclusion)#1 increased

#Glycine, serine and threonine met

GST_met_alt <- alt_pro_ORA %>% 
  filter(Description == "Glycine, serine and threonine metabolism")


GST_met_alt<- GST_met_alt %>%
  mutate(geneID = gsub('/',',',GST_met_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',GST_met_alt$geneID))#adding quotes


GST_met_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00058","K15918","K00600","K00108","K00928","K00060","K00830","K00281","K00605","K00133","K00130","K02437","K01079")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(GST_met_alt_products$conclusion)#9 increased

#Pyrimidine met

pryimidine_alt <- alt_pro_ORA %>% 
  filter(Description == "Pyrimidine metabolism")


pryimidine_alt<- pryimidine_alt %>%
  mutate(geneID = gsub('/',',',pryimidine_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',pryimidine_alt$geneID))#adding quotes


pryimidine_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00857","K01956","K01465","K00940","K09913","K00254","K00609","K01937","K00526","K01955","K04765","K00945","K06287")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(pryimidine_alt_products$conclusion)#9 increased

#Carbon fixation

CF_alt <- alt_pro_ORA %>% 
  filter(Description == "Carbon fixation in photosynthetic organisms")
CF_alt

CF_alt<-CF_alt %>%
  mutate(geneID = gsub('/',',',CF_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',CF_alt$geneID))#adding quotes


CF_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00134","K00024","K00029","K01807","K01623","K00927","K01610")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(CF_alt_products$conclusion)#6 increased

#Pinene camphor and geraniol met

PCG_alt <- alt_pro_ORA %>% 
  filter(Description == "Pinene, camphor and geraniol degradation")


PCG_alt<-PCG_alt %>%
  mutate(geneID = gsub('/',',',PCG_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',PCG_alt$geneID))#adding quotes


PCG_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01825","K01782","K00632","K11731","K01692","K01640")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(PCG_alt_products$conclusion)#5 increased

#2-Oxocarboxylic acid

oxalate_alt <- alt_pro_ORA %>% 
  filter(Description == "2-Oxocarboxylic acid metabolism")


oxalate_alt <- oxalate_alt %>%
  mutate(geneID = gsub('/',',',oxalate_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',oxalate_alt$geneID))#adding quotes


oxalate_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01647","K01682","K00928","K01652","K00830","K00166","K00163","K00133","K01649","K09699","K00627","K00167")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(oxalate_alt_products$conclusion)#4 increased

#Butanoate metabolism

butonoate_alt <- alt_pro_ORA %>% 
  filter(Description == "Butanoate metabolism")


butonoate_alt<- butonoate_alt %>%
  mutate(geneID = gsub('/',',',butonoate_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',butonoate_alt$geneID))#adding quotes


butonoate_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01029","K01825","K01782","K01028","K01580","K01652","K00135","K00626","K00239","K01692","K01640","K07516")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(butonoate_alt_products$conclusion)#5 increased

#TCA

TCA_alt <- alt_pro_ORA %>% 
  filter(Description == "Citrate cycle (TCA cycle)")


TCA_alt<- TCA_alt %>%
  mutate(geneID = gsub('/',',',TCA_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',TCA_alt$geneID))#adding quotes


TCA_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01676","K00024","K01647","K01682","K01610","K01679","K00163","K00239","K00627")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(TCA_alt_products$conclusion)#5 increased

#one c for folate

C_folate_alt <- alt_pro_ORA %>% 
  filter(Description == "One carbon pool by folate")


C_folate_alt <- C_folate_alt  %>%
  mutate(geneID = gsub('/',',',C_folate_alt $geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',C_folate_alt$geneID))#adding quotes


C_folate_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K13938","K00602","K00600","K00605","K01491","K00287","K00604")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(C_folate_alt_products$conclusion)#1 increased

#Homogenous recombination

H_recombination_alt <- alt_pro_ORA %>% 
  filter(Description == "Homologous recombination")


H_recombination_alt <- H_recombination_alt  %>%
  mutate(geneID = gsub('/',',',H_recombination_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',H_recombination_alt$geneID))#adding quotes


H_recombination_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K02342","K03629","K03583","K03655","K02343","K01159","K02340","K04066","K02338")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(H_recombination_alt_products$conclusion)#2 increased

#Mismatch repair

mismatch_r_alt <- alt_pro_ORA %>% 
  filter(Description == "Mismatch repair")


mismatch_r_alt <- mismatch_r_alt  %>%
  mutate(geneID = gsub('/',',',mismatch_r_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',mismatch_r_alt$geneID))#adding quotes


mismatch_r_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K02342","K03555","K10747","K01972","K02343","K02340","K02338")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(mismatch_r_alt_products$conclusion)#4 increased

#Drug metabolism

drug_metabolism_alt <- alt_pro_ORA %>% 
  filter(Description == "Drug metabolism - other enzymes")


drug_metabolism_alt <- drug_metabolism_alt  %>%
  mutate(geneID = gsub('/',',',drug_metabolism_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',drug_metabolism_alt$geneID))#adding quotes


drug_metabolism_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01951","K00857","K00088","K00940","K03782","K00799")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
drug_metabolism_alt_products
sum(drug_metabolism_alt_products$conclusion)#0 neutral

#Nicotinate metabolism

NN_metabolism_alt <- alt_pro_ORA %>% 
  filter(Description == "Nicotinate and nicotinamide metabolism")
NN_metabolism_alt

NN_metabolism_alt <- NN_metabolism_alt %>%
  mutate(geneID = gsub('/',',',NN_metabolism_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',NN_metabolism_alt$geneID))#adding quotes


NN_metabolism_alt_products  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00324","K12410","K03517","K00767","K00135","K00858","K03426","K00969","K00325","K04765")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(NN_metabolism_alt_products$conclusion)#7 increased

#Biotin metabolism

biotin_metabolism_alt <- alt_pro_ORA %>% 
  filter(Description == "Biotin metabolism")

biotin_metabolism_alt <- biotin_metabolism_alt %>%
  mutate(geneID = gsub('/',',',biotin_metabolism_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',biotin_metabolism_alt$geneID))#adding quotes


biotin_metabolism_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01012","K00652","K02169","K00059","K02170")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(biotin_metabolism_alt $conclusion)#3 increased

#Carbon fixation in prokaryotes

carbon_fixation_p_alt <- alt_pro_ORA %>% 
  filter(Description == "Carbon fixation pathways in prokaryotes")
carbon_fixation_p_alt

carbon_fixation_p_alt <- carbon_fixation_p_alt %>%
  mutate(geneID = gsub('/',',',carbon_fixation_p_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',carbon_fixation_p_alt$geneID))#adding quotes


carbon_fixation_p_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01676","K00024","K13788","K01682","K01007","K00626","K01679","K01491","K00239","K02160","K01962")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(carbon_fixation_p_alt$conclusion)#4 increased

#PPP

PPP_alt <- alt_pro_ORA %>% 
  filter(Description == "Pentose phosphate pathway")


PPP_alt<- PPP_alt %>%
  mutate(geneID = gsub('/',',',PPP_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',PPP_alt$geneID))#adding quotes


PPP_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00033","K01807","K01835","K01623","K00948","K00036","K00850","K01690","K00851")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(PPP_alt$conclusion)#3 increased

#P, T and T biosynthesis

PTT_alt <- alt_pro_ORA %>% 
  filter(Description == "Phenylalanine, tyrosine and tryptophan biosynthesis")


PTT_alt<- PTT_alt %>%
  mutate(geneID = gsub('/',',',PTT_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',PTT_alt$geneID))#adding quotes


PTT_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01735","K03786","K14187","K00817","K00766","K00500","K01658","K01626")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(PTT_alt$conclusion)#0 increased

#DNA replication

DNA_replic_alt <- alt_pro_ORA %>% 
  filter(Description == "DNA replication")


DNA_replic_alt<- DNA_replic_alt %>%
  mutate(geneID = gsub('/',',',DNA_replic_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',DNA_replic_alt$geneID))#adding quotes


DNA_replic_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K02342","K03470","K10747","K01972","K02343","K02340","K02338")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(DNA_replic_alt$conclusion)#4 increased

#Pantothenate and coa biosynthesis

Pantothenate_coa_alt <- alt_pro_ORA %>% 
  filter(Description == "Pantothenate and CoA biosynthesis")


Pantothenate_coa_alt<- Pantothenate_coa_alt%>%
  mutate(geneID = gsub('/',',',Pantothenate_coa_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',Pantothenate_coa_alt$geneID))#adding quotes


Pantothenate_coa_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01918","K01652","K00997","K00077","K04765","K00859")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(Pantothenate_coa_alt$conclusion)#4 increased

#amino sugar metabolism

Aa_sugar_alt <- alt_pro_ORA %>% 
  filter(Description == "Amino sugar and nucleotide sugar metabolism")


Aa_sugar_alt <-Aa_sugar_alt %>%
  mutate(geneID = gsub('/',',',Aa_sugar_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',Aa_sugar_alt$geneID))#adding quotes


Aa_sugar_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00012","K00963","K01835","K15899","K00847","K07106","K01183","K00965","K01207","K00820","K08679","K00849")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
Aa_sugar_alt
sum(Aa_sugar_alt$conclusion)#4 increased

#Beta alanine metabolism

beta_al_alt <- alt_pro_ORA %>% 
  filter(Description == "beta-Alanine metabolism")


beta_al_alt <-beta_al_alt %>%
  mutate(geneID = gsub('/',',',beta_al_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',beta_al_alt$geneID))#adding quotes


beta_al_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01825","K01782","K01580","K01918","K00140","K01692")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
beta_al_alt
sum(beta_al_alt$conclusion)#4 increased

#terpenoid

terpenoid_alt <- alt_pro_ORA %>% 
  filter(Description == "Terpenoid backbone biosynthesis")


terpenoid_alt <-terpenoid_alt %>%
  mutate(geneID = gsub('/',',',terpenoid_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',terpenoid_alt$geneID))#adding quotes


terpenoid_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00795","K01662","K00991","K00626","K03526","K00919","K00099")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
sum(terpenoid_alt$conclusion)#2

#Caprolactam degradation

caprolactam_alt <- alt_pro_ORA %>% 
  filter(Description == "Caprolactam degradation")


caprolactam_alt<-caprolactam_alt %>%
  mutate(geneID = gsub('/',',',caprolactam_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',caprolactam_alt$geneID))#adding quotes


caprolactam_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01825","K01782","K00496","K01692")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
caprolactam_alt

sum(caprolactam_alt$conclusion)#4 increased

#Cysteine and methionine met

Cysteine_methione_alt <- alt_pro_ORA %>% 
  filter(Description == "Cysteine and methionine metabolism")


Cysteine_methione_alt <-Cysteine_methione_alt %>%
  mutate(geneID = gsub('/',',',Cysteine_methione_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',Cysteine_methione_alt$geneID))#adding quotes


Cysteine_methione_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00058","K00024","K00789","K00651","K00928","K00133","K01011","K01740","K01738","K00640")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(Cysteine_methione_alt$conclusion)#6 increased

#Cyamino acid metabolism

cyanoamino_acid_alt <- alt_pro_ORA %>% 
  filter(Description == "Cyanoamino acid metabolism")
cyanoamino_acid_alt

cyanoamino_acid_alt <-cyanoamino_acid_alt  %>%
  mutate(geneID = gsub('/',',',cyanoamino_acid_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',cyanoamino_acid_alt$geneID))#adding quotes


cyanoamino_acid_alt  <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00600","K01424","K13051","K05350","K05349")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
cyanoamino_acid_alt

sum(cyanoamino_acid_alt$conclusion)#3 increased

#Starch/sucrose metabolism

starch_alt <- alt_pro_ORA %>% 
  filter(Description == "Starch and sucrose metabolism")


starch_alt <-starch_alt %>%
  mutate(geneID = gsub('/',',',starch_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',starch_alt$geneID))#adding quotes


starch_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K00963","K05341","K01835","K00690","K00847","K00705","K05350","K00688","K05349")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
starch_alt

sum(starch_alt$conclusion)#-2 decreased

#Riboflavin metabolism

riboflavin_alt <- alt_pro_ORA %>% 
  filter(Description == "Riboflavin metabolism")


riboflavin_alt <-riboflavin_alt %>%
  mutate(geneID = gsub('/',',',riboflavin_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',riboflavin_alt$geneID))#adding quotes


riboflavin_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K11752","K11753","K00793","K00794","K14652","K01515")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(riboflavin_alt$conclusion)#4 increased

#Fatty acid biosynthesis

FA_biosynthesis_alt <- alt_pro_ORA %>% 
  filter(Description == "Fatty acid biosynthesis")


FA_biosynthesis_alt <-FA_biosynthesis_alt %>%
  mutate(geneID = gsub('/',',',FA_biosynthesis_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',FA_biosynthesis_alt$geneID))#adding quotes


FA_biosynthesis_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01897","K01716","K02160","K00059","K01962")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(FA_biosynthesis_alt$conclusion)#-4 decreased

#Peroxisome

Peroxisome_alt <- alt_pro_ORA %>% 
  filter(Description == "Peroxisome")


Peroxisome_alt<-Peroxisome_alt %>%
  mutate(geneID = gsub('/',',',Peroxisome_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',Peroxisome_alt$geneID))#adding quotes


Peroxisome_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01897","K04564","K00830","K03426","K03781","K01640","K04565")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
Peroxisome_alt 

sum(Peroxisome_alt$conclusion)#2 increased

#Galactose metabolism

galactose_alt <- alt_pro_ORA %>% 
  filter(Description == "Galactose metabolism")


galactose_alt<-galactose_alt %>%
  mutate(geneID = gsub('/',',',galactose_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',galactose_alt$geneID))#adding quotes


galactose_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01684","K00963","K01835","K01785","K00965","K00850","K00849")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(galactose_alt$conclusion)#1 increased

#Biofilm e coli

biofilm_e_coli_alt <- alt_pro_ORA %>% 
  filter(Description == "Biofilm formation - Escherichia coli")


biofilm_e_coli_alt<-galactose_alt %>%
  mutate(geneID = gsub('/',',',biofilm_e_coli_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',biofilm_e_coli_alt$geneID))#adding quotes


biofilm_e_coli_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K03563","K03087","K07638","K02398","K10914","K00688","K03563","K03087","K07638","K02398","K10914","K00688","K03563","K03087","K07638","K02398","K10914","K00688","K03563","K03087","K07638","K02398","K10914","K00688","K03563","K03087","K07638","K02398","K10914","K00688","K03563","K03087","K07638","K02398","K10914","K00688","K03563","K03087","K07638","K02398","K10914","K00688")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(biofilm_e_coli_alt$conclusion)#-6 decreased

#Tryptophan met

tryptophan_alt <- alt_pro_ORA %>% 
  filter(Description == "Tryptophan metabolism")


tryptophan_alt<-tryptophan_alt %>%
  mutate(geneID = gsub('/',',',tryptophan_alt$geneID)) #removing the /

cat(gsub("(\\w+)", '"\\1"',tryptophan_alt$geneID))#adding quotes


tryptophan_alt <- alt_pro_results_kos %>% 
  filter(KO %in% c("K01825","K01782","K00626","K01556","K03781","K01692","K03782")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(tryptophan_alt$conclusion)#0 neutral


#adding new column with conclusion to ORA table

alt_pro_ORA_new_df <- alt_pro_ORA %>% filter(pvalue <0.01)%>%
  mutate(., Description = recode(.x=Description,
                                 "Biofilm formation - Vibrio cholerae"="Biofilm - 1",
                                 "Biofilm formation - Escherichia coli"="Biofilm - 2"))
alt_pro_ORA_new_df$conclusion <- c("increased","increased","increased","decreased","increased",
                                   "increased","increased","increased","increased","decreased",
                                   "increased","increased","increased","increased","increased",
                                   "neutral","neutral","neutral","increased","decreased",
                                   "increased","increased","increased","increased","increased",
                                   "increased","increased","increased","increased","increased",
                                   "increased","neutral","increased","increased","increased",
                                   "increased","neutral","increased","increased","increased",
                                   "increased","increased","increased","increased","increased",
                                   "decreased","increased","decreased","increased","increased",
                                   "decreased","neutral")
alt_pro_ORA_new_df #adding to the figure

#Alt #syn

alt_syn_ORA <- read_csv2('sig_alt_comp_single_syn_kos.csv')

alt_syn_ORA_new_df$conclusion = factor(alt_syn_ORA_new_df$conclusion,
                                       levels = c("increased" , "neutral" , "decreased"))
#for this line to work need to obtain alt_syn_ORA_new_df below


alt_syn_ORA_plot <- alt_syn_ORA_new_df %>% 
  ggplot(aes(reorder(Description, -pvalue), Count)) + 
  guides(fill = guide_legend(title="direction: ")) +
  geom_col(aes(fill = conclusion),show.legend = TRUE) + 
  scale_fill_manual(
    values = c("red","black","blue"),
    breaks = c("increased", "neutral","decreased"),
    labels = c("increased","neutral","decreased"),drop = FALSE)+
  coord_flip()+
  scale_y_continuous(breaks = seq(0, 55, 5), limits = c(0,55))+
  labs(x="Kegg categories",y="Count")+
  theme_classic(base_size = 18)+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())

alt_syn_ORA_plot

#getting results table

alt_syn_results<- read_csv2("DGE_genes_Alt_comp_vs_single_syn.csv")

#need to join with ko
alt_syn_results_kos <- inner_join(alt_syn_results, KO_info, by=("GID"))

#getting gene ids for each pathway
#ribosome

Flagella_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Flagellar assembly")

Flagella_alt_syn  <-Flagella_alt_syn  %>%
  mutate(geneID = gsub('/',',',Flagella_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', Flagella_alt_syn$geneID))#adding quotes


Flagella_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K02388","K02391","K02400","K02389","K02414","K02394","K02390","K02392","K02416","K02397","K02407","K02406","K02421","K02556","K02387","K02393","K02395")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
Flagella_alt_syn
sum(Flagella_alt_syn$conclusion)#13 #increased

#Biosynthesis of aa

bio_aa_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Biosynthesis of amino acids")

bio_aa_alt_syn   <-bio_aa_alt_syn   %>%
  mutate(geneID = gsub('/',',',bio_aa_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', bio_aa_alt_syn$geneID))#adding quotes


bio_aa_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K00549","K00058","K00789","K00651","K01682","K01652","K03786","K00548","K00817","K01752","K00600","K01681","K01647","K00931","K01243","K00640","K00134","K01649","K00265","K00500","K00872","K01733","K01653")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(bio_aa_alt_syn$conclusion)#14 #increased

#fatty acid metabolism

FA_met_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Fatty acid metabolism")

FA_met_alt_syn   <-FA_met_alt_syn   %>%
  mutate(geneID = gsub('/',',',FA_met_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', FA_met_alt_syn$geneID))#adding quotes


FA_met_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K01897","K22770","K00059","K01782","K01825","K00249","K01716","K22769","K00507","K01962","K07516","K00626","K02160","K00647")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(FA_met_alt_syn$conclusion)#-10 decreased

#BC

BC_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Biosynthesis of cofactors")

BC_alt_syn  <- BC_alt_syn   %>%
  mutate(geneID = gsub('/',',',BC_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', BC_alt_syn$geneID))#adding quotes


BC_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K03147","K14153","K03148","K00789","K01012","K00963","K02496","K20862","K00059","K03525","K03184","K02257","K03635","K00652","K00600","K08679","K00969","K03150","K01113","K00793","K01465","K02170","K08973","K03639","K01665","K00647","K00950")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(BC_alt_syn$conclusion)# 12increased

#carbon metabolism

carbon_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Carbon metabolism")

carbon_alt_syn  <- carbon_alt_syn  %>%
  mutate(geneID = gsub('/',',',carbon_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', carbon_alt_syn$geneID))#adding quotes


carbon_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K15918","K00058","K00029","K00855","K01682","K01679","K01782","K01825","K00830","K03781","K01637","K01638","K01752","K01962","K00600","K01681","K01647","K00640","K07516","K00626","K02160","K00134","K00140","K00297","K01610","K00605")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
view(carbon_alt_syn)
sum(carbon_alt_syn$conclusion)#10 increased

#carbon metabolism

biofilm_vibrio_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Biofilm formation - Vibrio cholerae")

biofilm_vibrio_alt_syn <- biofilm_vibrio_alt_syn  %>%
  mutate(geneID = gsub('/',',',biofilm_vibrio_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', biofilm_vibrio_alt_syn$geneID))#adding quotes


biofilm_vibrio_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K03563","K10942","K20920","K16554","K20965","K02777","K20988","K02452","K00640","K10924","K03606","K10914","K02459","K02456")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(biofilm_vibrio_alt_syn$conclusion)#2 increased

#Ribosome

Ribosome_syn <- alt_syn_ORA %>% 
  filter(Description == "Ribosome")

Ribosome_syn <- Ribosome_syn  %>%
  mutate(geneID = gsub('/',',',Ribosome_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', Ribosome_syn$geneID))#adding quotes


Ribosome_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K02914","K02909","K02911","K02956","K02968","K02952","K02959","K02970","K02867","K02988","K02902","K02919","K02899","K02906","K02946","K02954")) %>% 
  select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(biofilm_vibrio_alt_syn$conclusion)#2 increased

#Bacterial chemotaxis

chemotaxis_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Bacterial chemotaxis")

chemotaxis_alt_syn <-chemotaxis_alt_syn  %>%
  mutate(geneID = gsub('/',',',chemotaxis_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', chemotaxis_alt_syn$geneID))#adding quotes


chemotaxis_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K02416","K03406","K03408","K02556","K03414","K03410","K00575","K03412")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(chemotaxis_alt_syn$conclusion)#7 increased


#VLI degradation

VLI_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Valine, leucine and isoleucine degradation")

VLI_alt_syn  <-VLI_alt_syn   %>%
  mutate(geneID = gsub('/',',',VLI_alt_syn $geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', VLI_alt_syn $geneID))#adding quotes


VLI_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K01029","K01028","K00263","K01782","K01825","K00249","K00626","K00167","K00140","K00166","K00253")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
VLI_alt_syn 

sum(chemotaxis_alt_syn $conclusion)#7 increased


#Glyoxylate

glyoxylate_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Glyoxylate and dicarboxylate metabolism")

glyoxylate_alt_syn <-glyoxylate_alt_syn   %>%
  mutate(geneID = gsub('/',',',glyoxylate_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', glyoxylate_alt_syn$geneID))#adding quotes


glyoxylate_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K15918","K01682","K00830","K03781","K01637","K01638","K00600","K01681","K01647","K00626","K00605")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
glyoxylate_alt_syn  

sum(glyoxylate_alt_syn$conclusion)#7 increased

#Biotin

biotin_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Biotin metabolism")

biotin_alt_syn <-biotin_alt_syn   %>%
  mutate(geneID = gsub('/',',',biotin_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', biotin_alt_syn$geneID))#adding quotes


biotin_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K01012","K00059","K00652","K02170","K03524","K00647")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
biotin_alt_syn

sum(biotin_alt_syn$conclusion)#1 increased

#Biotin

pyruvate_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Pyruvate metabolism")

pyruvate_alt_syn <-pyruvate_alt_syn    %>%
  mutate(geneID = gsub('/',',',pyruvate_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', pyruvate_alt_syn$geneID))#adding quotes


pyruvate_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K00029","K01679","K01069","K01638","K01962","K20509","K00101","K00626","K02160","K01649","K03777","K01610")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

pyruvate_alt_syn
sum(pyruvate_alt_syn$conclusion)#1 #increased

#Drug metabolism

drugs_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Drug metabolism - other enzymes")

drugs_alt_syn <- drugs_alt_syn  %>%
  mutate(geneID = gsub('/',',',drugs_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', drugs_alt_syn$geneID))#adding quotes


drugs_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K00799","K01489","K00876","K00857","K01951","K03782")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
drugs_alt_syn
sum(drugs_alt_syn$conclusion)#0 neutral

#Butanoate metabolism

butanoate_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Butanoate metabolism")

butanoate_alt_syn <- butanoate_alt_syn %>%
  mutate(geneID = gsub('/',',',butanoate_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', butanoate_alt_syn$geneID))#adding quotes


butanoate_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K01029","K01028","K01782","K01825","K01652","K00135","K07516","K20509","K00626","K01653")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
butanoate_alt_syn
sum(butanoate_alt_syn$conclusion)#5 #increased

#FA biosynthesis

FA_bio_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Fatty acid biosynthesis")

FA_bio_alt_syn <- FA_bio_alt_syn  %>%
  mutate(geneID = gsub('/',',',FA_bio_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', FA_bio_alt_syn$geneID))#adding quotes


FA_bio_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K01897","K00059","K01716","K01962","K02160","K00647")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(FA_bio_alt_syn$conclusion)#-4 decreased

#Nucleotide metabolism

Nucleotide_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Nucleotide metabolism")

Nucleotide_alt_syn <- Nucleotide_alt_syn %>%
  mutate(geneID = gsub('/',',',Nucleotide_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', Nucleotide_alt_syn$geneID))#adding quotes


Nucleotide_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K09913","K11177","K06287","K01489","K00876","K00857","K01488","K07023","K11178","K01951")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(Nucleotide_alt_syn$conclusion)#3 increased

#FA degradation

FA_degr_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Fatty acid degradation")

FA_degr_alt_syn <- FA_degr_alt_syn %>%
  mutate(geneID = gsub('/',',',FA_degr_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', FA_degr_alt_syn$geneID))#adding quotes


FA_degr_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K01897","K07517","K01782","K01825","K00249","K07516","K00626")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(FA_degr_alt_syn$conclusion)#-2 decreased

#Glycine, serine and threonine

GST_met_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Glycine, serine and threonine metabolism")
GST_met_alt_syn

GST_met_alt_syn  <- GST_met_alt_syn %>%
  mutate(geneID = gsub('/',',',GST_met_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', GST_met_alt_syn$geneID))#adding quotes


GST_met_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K15918","K00058","K00830","K01752","K00600","K00130","K00872","K01733","K00605")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
GST_met_alt_syn

sum(GST_met_alt_syn$conclusion)#3 increased

#oxalate

oxalate_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "2-Oxocarboxylic acid metabolism")


oxalate_alt_syn   <- oxalate_alt_syn  %>%
  mutate(geneID = gsub('/',',',oxalate_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', oxalate_alt_syn$geneID))#adding quotes


oxalate_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K01682","K01652","K00830","K01681","K01647","K00167","K01649","K00166","K01653")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
oxalate_alt_syn

sum(oxalate_alt_syn$conclusion)#8 increased

#VLI biosynthesis

VLI_bio_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Valine, leucine and isoleucine biosynthesis")


VLI_bio_alt_syn   <- VLI_bio_alt_syn  %>%
  mutate(geneID = gsub('/',',',VLI_bio_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',VLI_bio_alt_syn$geneID))#adding quotes


VLI_bio_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K00263","K01652","K01649","K01653")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(VLI_bio_alt_syn$conclusion)#2 increased

#proponoate metabolism

proponoate_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Propanoate metabolism")


proponoate_alt_syn  <- proponoate_alt_syn  %>%
  mutate(geneID = gsub('/',',',proponoate_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',proponoate_alt_syn$geneID))#adding quotes


proponoate_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K01682","K01782","K01825","K01962","K02160","K00167","K00140","K00166")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
proponoate_alt_syn

sum(proponoate_alt_syn$conclusion)#1 increased

#cysteine and methionine metabolism

cys_meth_met_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Cysteine and methionine metabolism")


cys_meth_met_alt_syn  <- cys_meth_met_alt_syn  %>%
  mutate(geneID = gsub('/',',',cys_meth_met_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',cys_meth_met_alt_syn$geneID))#adding quotes


cys_meth_met_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K00549","K00058","K00789","K00651","K00548","K01752","K01243","K01740","K00640")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
cys_meth_met_alt_syn

sum(cys_meth_met_alt_syn$conclusion)#5 increased

#Folate biosynthesis

folate_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Folate biosynthesis")


folate_alt_syn  <- folate_alt_syn  %>%
  mutate(geneID = gsub('/',',',folate_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',folate_alt_syn$geneID))#adding quotes


folate_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K07589","K03635","K01113","K03639","K00500","K01665","K00950")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(folate_alt_syn$conclusion)#1 increased

#Pyrimidine metabolism

pyrimidine_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Pyrimidine metabolism")


pyrimidine_alt_syn <- pyrimidine_alt_syn %>%
  mutate(geneID = gsub('/',',',pyrimidine_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',pyrimidine_alt_syn$geneID))#adding quotes


pyrimidine_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K09913","K06287","K01489","K00876","K09020","K00857","K01465","K07023")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(pyrimidine_alt_syn$conclusion)#0 increased

#Sulfur relay system

SRS_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Sulfur relay system")


SRS_alt_syn <- SRS_alt_syn %>%
  mutate(geneID = gsub('/',',',SRS_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',SRS_alt_syn$geneID))#adding quotes


SRS_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K03148","K03635","K07235","K03639")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(SRS_alt_syn$conclusion)#0 neutral

#Peroxisome

peroxisome_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Peroxisome")

peroxisome_alt_syn <- peroxisome_alt_syn %>%
  mutate(geneID = gsub('/',',',peroxisome_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',peroxisome_alt_syn$geneID))#adding quotes


peroxisome_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K01897","K00830","K03781","K04564","K03426","K04565")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
peroxisome_alt_syn 

sum(peroxisome_alt_syn$conclusion)#5 increased

#AA usgar metabolism

sugar_met_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Amino sugar and nucleotide sugar metabolism")

sugar_met_alt_syn <- sugar_met_alt_syn %>%
  mutate(geneID = gsub('/',',',sugar_met_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',sugar_met_alt_syn$geneID))#adding quotes


sugar_met_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K00963","K00075","K02777","K01183","K08679","K18676","K16011","K00847","K07106")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(sugar_met_alt_syn$conclusion)#3 increased

#peptidoglycan bio

peptidoglycan_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Peptidoglycan biosynthesis")

peptidoglycan_alt_syn <- peptidoglycan_alt_syn %>%
  mutate(geneID = gsub('/',',',peptidoglycan_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',peptidoglycan_alt_syn$geneID))#adding quotes


peptidoglycan_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K01929","K01000","K01928","K00075","K03587")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
peptidoglycan_alt_syn

sum(peptidoglycan_alt_syn$conclusion)#3 increased

#carbon fixation

photosynthesis_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Carbon fixation in photosynthetic organisms")

photosynthesis_alt_syn<- photosynthesis_alt_syn%>%
  mutate(geneID = gsub('/',',',photosynthesis_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',photosynthesis_alt_syn$geneID))#adding quotes


photosynthesis_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K00029","K00855","K00134","K01610")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
photosynthesis_alt_syn

sum(photosynthesis_alt_syn$conclusion)#2 increased

#thiamine met

thiamine_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Thiamine metabolism")

thiamine_alt_syn <- thiamine_alt_syn%>%
  mutate(geneID = gsub('/',',',thiamine_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',thiamine_alt_syn$geneID))#adding quotes


thiamine_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K03147","K14153","K03148","K03150")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(thiamine_alt_syn$conclusion)#4 increased

#one carbon folate

one_c_folate_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "One carbon pool by folate")

one_c_folate_alt_syn <-one_c_folate_alt_syn %>%
  mutate(geneID = gsub('/',',',one_c_folate_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',one_c_folate_alt_syn$geneID))#adding quotes


one_c_folate_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K00548","K00600","K00297","K00605")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(one_c_folate_alt_syn$conclusion)#0 increased

#TCA

TCA_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Citrate cycle (TCA cycle)")

TCA_alt_syn <-TCA_alt_syn %>%
  mutate(geneID = gsub('/',',',TCA_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',TCA_alt_syn$geneID))#adding quotes


TCA_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K01682","K01679","K01681","K01647","K01610")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(TCA_alt_syn$conclusion)#6 increased

#Nitrotuluene degr

nitro_degr_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Nitrotoluene degradation")

nitro_degr_alt_syn<-nitro_degr_alt_syn %>%
  mutate(geneID = gsub('/',',',nitro_degr_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',nitro_degr_alt_syn$geneID))#adding quotes


nitro_degr_alt_syn <- alt_syn_results_kos %>% 
  filter(KO %in% c("K10680","K06282","K06281")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(nitro_degr_alt_syn$conclusion)#3 increased

#Mismatch repair

mismatch_rep_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Mismatch repair")

mismatch_rep_alt_syn <-mismatch_rep_alt_syn %>%
  mutate(geneID = gsub('/',',',mismatch_rep_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',mismatch_rep_alt_syn$geneID))#adding quotes


mismatch_rep_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K10747","K02342","K01972","K03602")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(mismatch_rep_alt_syn$conclusion)#2 increased

#nicotinate and nicotinamide met

nico_met_rep_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Nicotinate and nicotinamide metabolism")

nico_met_rep_alt_syn <-nico_met_rep_alt_syn %>%
  mutate(geneID = gsub('/',',',nico_met_rep_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',nico_met_rep_alt_syn$geneID))#adding quotes


nico_met_rep_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K00324","K00325","K00135","K12410","K00969","K03426")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(nico_met_rep_alt_syn$conclusion)#3 increased

#starch and sugar

starch_sugar_alt_syn <- alt_syn_ORA %>% 
  filter(Description == "Starch and sucrose metabolism")
starch_sugar_alt_syn 

starch_sugar_alt_syn <-starch_sugar_alt_syn %>%
  mutate(geneID = gsub('/',',',starch_sugar_alt_syn$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',starch_sugar_alt_syn$geneID))#adding quotes


starch_sugar_alt_syn<- alt_syn_results_kos %>% 
  filter(KO %in% c("K00963","K00690","K05341","K02777","K00847")) %>% 
  select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))


sum(starch_sugar_alt_syn$conclusion)#-2 decreased

#adding new column with conclusion to ORA table

alt_syn_ORA_new_df <- alt_syn_ORA %>% filter(pvalue <0.01)%>%
  mutate(., Description = recode(.x=Description,
                                 "Biofilm formation - Vibrio cholerae"="Biofilm - 1"))
alt_syn_ORA_new_df$conclusion <- c("increased","increased","decreased","increased","increased",
                                   "increased","increased","increased","increased","increased",
                                   "increased","increased","decreased","increased","decreased",
                                   "increased","decreased","increased","increased","increased",
                                   "increased","increased","increased","neutral","neutral",
                                   "decreased","increased","increased","increased","increased",
                                   "increased", "neutral", "increased", "increased", "increased",
                                   "neutral")
alt_syn_ORA_new_df #adding to the figure


library(ggpubr)
# Join plots

top_row <- plot_grid(pro_ORA_plot+ theme(legend.position="none"),
                     syn9311_ORA_plot+ theme(legend.position="none"),
                     labels = c('A', 'B'), label_size = 18,align = 'v', axis = 'l')

bottom_row <- plot_grid(alt_syn_ORA_plot+ theme(legend.position="none"),#the effect of adding pro
                        alt_pro_ORA_plot+ theme(legend.position="none"), labels = c('C', 'D'),#the effect of adding syn
                        label_size = 18,align = 'v', axis = 'l')

plot_ORA_ancestral<-plot_grid(top_row, bottom_row, label_size = 12, ncol = 1,align = "hv",
                              rel_heights = c(0.5,2),
                              rel_widths = c(2,0.5))
?plot_grid
legend <- get_legend(
  # create some space to the left of the legend
  pro_ORA_plot + theme(legend.box.margin = margin(0, 0, 0, 12))
)

# add the legend to the row we made earlier. Give it one-third of 
# the width of one plot (via rel_widths).
plot_ORA_ancestral<-plot_grid(plot_ORA_ancestral, legend, rel_widths = c(3, .4))

library(cowplot)
library(grid)
#install.packages("gridExtra")
library(gridExtra)

y.grob <- textGrob("KEGG categories", 
                   gp=gpar(fontface="bold", col="black", fontsize=22), rot=90)

x.grob <- textGrob("Count", 
                   gp=gpar(fontface="bold", col="black", fontsize=22))

#add to plot

grid.arrange(arrangeGrob(plot_ORA_ancestral, left = y.grob, bottom = x.grob))


#exporting barplot figure #clusterProfiler,88
png("plot_ORA_ancestral.png", units="px", width=5500, height=3500, res=300)
grid.arrange(arrangeGrob(plot_ORA_ancestral, left = y.grob, bottom = x.grob))
dev.off()
dev.set(which = dev.next())

#Evolved

pro_ORA_evolved <- read_csv2('sig_pro_EVOLVED.csv')
view(pro_ORA) 
pro_ORA_evolved 

pro_ORA_evolved_plot <- pro_ORA_ev_new_df  %>% 
  ggplot(aes(reorder(Description, -pvalue), Count)) + 
  geom_col(aes(fill = conclusion), show.legend = TRUE) + #need to add it to all levels to appear
  guides(fill = guide_legend(title="direction: ")) +
  scale_fill_manual(values = c("increased" = "red",         
                               "neutral" = "black",
                               "decreased" = "blue"),
                    drop = FALSE)+
  coord_flip()+ 
  scale_y_continuous(breaks = seq(0, 25, 5), limits = c(0,25))+
  labs(x="Kegg categories",y="Count")+
  theme_classic(base_size = 18)+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())
pro_ORA_evolved_plot 

?geom_col
?reorder

#need sig table

pro_evolved_res <- read_csv2("all_results_pro_evolved.csv")

#getting gene ids for each pathway
#photosynthesis

photosynthesis_pro_ev <- pro_ORA_evolved %>% 
  filter(Description == "Photosynthesis - Prochlorococcus marinus MIT 9312")#filter the category

photosynthesis_pro_ev
photosynthesis_pro_ev <- photosynthesis_pro_ev %>%
  mutate(geneID = gsub('/',',',photosynthesis_pro_ev$geneID)) #removing the /

photosynthesis_pro_ev<- cat(gsub("(\\w+)", '"\\1"', photosynthesis_pro_ev$geneID)) #adding quotes

photosynthesis_pro_ev  <- pro_evolved_res  %>% 
  filter(GID %in% c("PMT9312_0332","PMT9312_1700","PMT9312_0469","PMT9312_1531","PMT9312_0299","PMT9312_1086","PMT9312_0230","PMT9312_1611","PMT9312_0321","PMT9312_0331","PMT9312_0581","PMT9312_1450","PMT9312_1616","PMT9312_1543","PMT9312_1257","PMT9312_1545","PMT9312_0302")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(photosynthesis_pro_ev$conclusion)#-13 #decreased

#glyoxylate

glyoxylate_pro_ev <- pro_ORA_evolved %>% 
  filter(Description == "Glyoxylate and dicarboxylate metabolism - Prochlorococcus marinus MIT 9312")#filter the category


glyoxylate_pro_ev <- glyoxylate_pro_ev %>%
  mutate(geneID = gsub('/',',',glyoxylate_pro_ev$geneID)) #removing the /

glyoxylate_pro_ev<- cat(gsub("(\\w+)", '"\\1"', glyoxylate_pro_ev$geneID)) #adding quotes

glyoxylate_pro_ev  <- pro_evolved_res  %>% 
  filter(GID %in% c("PMT9312_1604","PMT9312_0619","PMT9312_0550","PMT9312_1760","PMT9312_1793","PMT9312_0880")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
glyoxylate_pro_ev
sum(glyoxylate_pro_ev$conclusion)#6 #increased

#carbon fixation

carbon_fix_pro_ev <- pro_ORA_evolved %>% 
  filter(Description == "Carbon fixation in photosynthetic organisms - Prochlorococcus marinus MIT 9312")#filter the category


carbon_fix_pro_ev <- carbon_fix_pro_ev %>%
  mutate(geneID = gsub('/',',',carbon_fix_pro_ev$geneID)) #removing the /

carbon_fix_pro_ev<- cat(gsub("(\\w+)", '"\\1"', carbon_fix_pro_ev$geneID)) #adding quotes

carbon_fix_pro_ev <- pro_evolved_res  %>% 
  filter(GID %in% c("PMT9312_1667","PMT9312_0550","PMT9312_0789","PMT9312_0023","PMT9312_0793")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
carbon_fix_pro_ev
sum(carbon_fix_pro_ev$conclusion)#3 increased

#RNA polymerase

rna_syn_pro_ev <- pro_ORA_evolved %>% 
  filter(Description == "RNA polymerase - Prochlorococcus marinus MIT 9312")#filter the category


rna_syn_pro_ev <- rna_syn_pro_ev %>%
  mutate(geneID = gsub('/',',',rna_syn_pro_ev$geneID)) #removing the /

rna_syn_pro_ev<- cat(gsub("(\\w+)", '"\\1"', rna_syn_pro_ev$geneID)) #adding quotes

rna_syn_pro_ev <- pro_evolved_res  %>% 
  filter(GID %in% c("PMT9312_1577","PMT9312_1628","PMT9312_1576")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
rna_syn_pro_ev
sum(rna_syn_pro_ev$conclusion)#-1 decrease

#nitrogen metabolism

nitrogen_met_pro_ev <- pro_ORA_evolved %>% 
  filter(Description == "Nitrogen metabolism - Prochlorococcus marinus MIT 9312")#filter the category
view(nitrogen_met_pro_ev)

nitrogen_met_pro_ev<- nitrogen_met_pro_ev %>%
  mutate(geneID = gsub('/',',',nitrogen_met_pro_ev$geneID)) #removing the /

nitrogen_met_pro_ev<- cat(gsub("(\\w+)", '"\\1"', nitrogen_met_pro_ev$geneID)) #adding quotes

nitrogen_met_pro_ev <- pro_evolved_res  %>% 
  filter(GID %in% c("PMT9312_1604","PMT9312_0880")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
nitrogen_met_pro_ev
sum(nitrogen_met_pro_ev$conclusion)#2 increase

#carbon met

carbon_met_pro_ev <- pro_ORA_evolved %>% 
  filter(Description == "Carbon metabolism - Prochlorococcus marinus MIT 9312")#filter the category
view(nitrogen_met_pro_ev)

carbon_met_pro_ev<- carbon_met_pro_ev%>%
  mutate(geneID = gsub('/',',',carbon_met_pro_ev$geneID)) #removing the /

carbon_met_pro_ev<- cat(gsub("(\\w+)", '"\\1"', carbon_met_pro_ev$geneID)) #adding quotes

carbon_met_pro_ev <- pro_evolved_res  %>% 
  filter(GID %in% c("PMT9312_0619","PMT9312_1667","PMT9312_0519","PMT9312_0550","PMT9312_0789","PMT9312_1760","PMT9312_1793","PMT9312_1688","PMT9312_0023","PMT9312_0793","PMT9312_1091")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(carbon_met_pro_ev$conclusion)#7 increase

#nucleotide excision repair

nucleotide_rep_pro_ev <- pro_ORA_evolved %>% 
  filter(Description == "Nucleotide excision repair - Prochlorococcus marinus MIT 9312")#filter the category

nucleotide_rep_pro_ev<- nucleotide_rep_pro_ev %>%
  mutate(geneID = gsub('/',',',nucleotide_rep_pro_ev$geneID)) #removing the /

nucleotide_rep_pro_ev<- cat(gsub("(\\w+)", '"\\1"', nucleotide_rep_pro_ev$geneID)) #adding quotes

nucleotide_rep_pro_ev <- pro_evolved_res  %>% 
  filter(GID %in% c("PMT9312_0961","PMT9312_1804","PMT9312_1741")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(nucleotide_rep_pro_ev$conclusion)#0 neutral

#RNA degradation

rna_degr_pro_ev <- pro_ORA_evolved %>% 
  filter(Description == "RNA degradation - Prochlorococcus marinus MIT 9312")#filter the category

rna_degr_pro_ev <- rna_degr_pro_ev %>%
  mutate(geneID = gsub('/',',',rna_degr_pro_ev$geneID)) #removing the /

rna_degr_pro_ev<- cat(gsub("(\\w+)", '"\\1"', rna_degr_pro_ev$geneID)) #adding quotes

rna_degr_pro_ev <- pro_evolved_res  %>% 
  filter(GID %in% c("PMT9312_1529","PMT9312_0451","PMT9312_1744","PMT9312_1292")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(rna_degr_pro_ev$conclusion)#-2 decreased

#adding new column with conclusion to ORA table

pro_ORA_ev_new_df <- pro_ORA_evolved %>% filter(pvalue <0.05)%>%
  mutate(., Description = recode(.x=Description,
                                 "Photosynthesis - Prochlorococcus marinus MIT 9312" = "Photosynthesis",
                                 "Glyoxylate and dicarboxylate metabolism - Prochlorococcus marinus MIT 9312"="Glyoxylate and dicarboxylate metabolism",
                                 "Carbon fixation in photosynthetic organisms - Prochlorococcus marinus MIT 9312" = "Carbon fixation in photosynthetic organisms",
                                 "RNA polymerase - Prochlorococcus marinus MIT 9312"="RNA polymerase",
                                 "Nitrogen metabolism - Prochlorococcus marinus MIT 9312" = "Nitrogen metabolism",
                                 "Carbon metabolism - Prochlorococcus marinus MIT 9312" = "Carbon metabolism",
                                 "Nucleotide excision repair - Prochlorococcus marinus MIT 9312" = "Nucleotide excision repair",
                                 "RNA degradation - Prochlorococcus marinus MIT 9312" = "RNA degradation"))
pro_ORA_ev_new_df$conclusion <- c("decreased","increased","increased",
                                  "decreased","increased","increased","neutral","decreased")
pro_ORA_ev_new_df #adding to the figure



#Syn 9311

syn9311_ORA_evolved <- read_csv2('sig_syn_EVOLVED.csv')


syn9311_ORA_evolved_plot <- syn_ORA_ev_new_df %>% 
  ggplot(aes(reorder(Description, -pvalue), Count)) + 
  geom_col(aes(fill = conclusion),show.legend = TRUE) + 
  scale_fill_manual(values = c("increased" = "red",         
                               "neutral" = "black",
                               "decreased" = "blue"),
                    drop = FALSE)+
  coord_flip()+
  scale_y_continuous(breaks = seq(0, 25, 5), limits = c(0,25))+
  labs(x="Kegg categories",y="Count")+
  theme_classic(base_size = 18)+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())


syn9311_ORA_evolved_plot 

#need sig table

syn_evolved_res <- read_csv2("all_results_syn_evolved.csv")

#getting gene ids for each pathway

#amino trna

aminoacyl_syn_ev <- syn9311_ORA_evolved %>% 
  filter(Description == "Aminoacyl-tRNA biosynthesis - Synechococcus sp. CC9311")#filter the category


aminoacyl_syn_ev <- aminoacyl_syn_ev %>%
  mutate(geneID = gsub('/',',',aminoacyl_syn_ev$geneID)) #removing the /

aminoacyl_syn_ev<- cat(gsub("(\\w+)", '"\\1"', aminoacyl_syn_ev$geneID)) #adding quotes

aminoacyl_syn_ev <- syn_evolved_res  %>% 
  filter(GID %in% c("sync_0390","sync_0458","sync_0333","sync_1339","sync_0441","sync_2825","sync_0082","sync_2458","sync_0524","sync_2854","sync_2259","sync_0577","sync_0832","sync_0116","sync_2203","sync_2194","sync_1005","sync_2537","sync_0555","sync_1199","sync_1393","sync_2589","sync_1131","sync_2083")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(aminoacyl_syn_ev$conclusion)#22 increased
aminoacyl_syn_ev 

#nitrogen met

nitrogen_met_syn_ev <- syn9311_ORA_evolved %>% 
  filter(Description == "Nitrogen metabolism - Synechococcus sp. CC9311")#filter the category


nitrogen_met_syn_ev  <- nitrogen_met_syn_ev  %>%
  mutate(geneID = gsub('/',',',nitrogen_met_syn_ev$geneID)) #removing the /

nitrogen_met_syn_ev<- cat(gsub("(\\w+)", '"\\1"', nitrogen_met_syn_ev$geneID)) #adding quotes

nitrogen_met_syn_ev <- syn_evolved_res  %>% 
  filter(GID %in% c("sync_2901","sync_2887","sync_0105","sync_2898","sync_1253")) %>% select(GID, logFC, product) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(nitrogen_met_syn_ev$conclusion)#- decreased
aminoacyl_syn_ev 

#adding new column with conclusion to ORA table

syn_ORA_ev_new_df <- syn9311_ORA_evolved %>% filter(pvalue <0.05)%>%
  mutate(., Description = recode(.x=Description,
                                 "Aminoacyl-tRNA biosynthesis - Synechococcus sp. CC9311" = "Aminoacyl-tRNA biosynthesis",
                                 "Nitrogen metabolism - Synechococcus sp. CC9311"="Nitrogen metabolism"))
syn_ORA_ev_new_df$conclusion <- c("increased","decreased")
view(syn_ORA_ev_new_df)#adding to the figure


#Alt

#alt_ORA_evolved <- read_csv2('sig_alt_comp_single_kos_EVOLVED.csv')


#alt_ORA_evolved_plot <- alt_ORA_evolved %>% filter(pvalue <0.01)%>%
  #ggplot(aes(reorder(Description, -pvalue), Count)) + 
  #geom_col(aes(fill = pvalue)) + 
  #scale_fill_gradient(name="p-value",low = "blue", 
   #                   high = "red",
    #                  breaks = seq(0, 0.01,0.005), limits = c(0,0.01))+
  #coord_flip()+
  #labs(x="Kegg categories",y="Count")+
  #theme_classic(base_size = 12)+
  #theme(axis.title=element_text(size=14,face="bold"))+
  #theme(legend.text = element_text(color = "black", size=14))


#alt_ORA_evolved_plot 

#Alt #pro

alt_pro_ORA_evolved <- read_csv2('sig_alt_comp_single_pro_kos_EVOLVED.csv')


alt_pro_ORA_evolved_plot <- alt_pro_ORA_evolved_new_df %>% 
  ggplot(aes(reorder(Description, -pvalue), Count)) + 
  geom_col(aes(fill = conclusion),show.legend = TRUE) + 
  guides(fill = guide_legend(title="direction: ")) +
  scale_fill_manual(
    values = c("red","black","blue"),
    breaks = c("increased", "neutral","decreased"),
    labels = c("increased","neutral","decreased"),drop = FALSE)+
  coord_flip()+
  scale_y_continuous(breaks = seq(0, 40, 5), limits = c(0,40))+
  labs(x="Kegg categories",y="Count")+
  theme_classic(base_size = 18)+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())


alt_pro_ORA_evolved_plot 

#need sig table

alt_pro_evolved_res<- read_csv2("DGE_genes_Alt_comp_vs_single_pro_EVOLVED.csv")

alt_pro_results_kos <- inner_join(alt_pro_evolved_res, KO_info, by=("GID"))

#getting gene ids for each pathway

#biosynthesis of aa

bios_aa_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Biosynthesis of amino acids")#filter the category


bios_aa_alt_pro <- bios_aa_alt_pro%>%
  mutate(geneID = gsub('/',',',bios_aa_alt_pro$geneID)) #removing the /

bios_aa_alt_pro <- cat(gsub("(\\w+)", '"\\1"', bios_aa_alt_pro$geneID)) #adding quotes

bios_aa_alt_pro <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00265","K00215","K00817","K00831","K00500","K01652","K00640","K01689","K01915","K00266","K00058","K03786","K00928","K01687","K01754","K01733","K00872","K00052","K00611","K02500","K01653","K12524","K01940","K00053","K01703","K00147","K00134","K00600","K14682")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(bios_aa_alt_pro$conclusion)#24 increased

#Ribosome

ribosome_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Ribosome")#filter the category


ribosome_alt_pro <- ribosome_alt_pro %>%
  mutate(geneID = gsub('/',',',ribosome_alt_pro$geneID)) #removing the /

ribosome_alt_pro<- cat(gsub("(\\w+)", '"\\1"', ribosome_alt_pro$geneID)) #adding quotes

ribosome_alt_pro <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K02914","K02909","K02911","K02888","K02988","K02902","K02959","K02968","K02970","K02956","K02863","K02876","K02864","K02982","K02907","K02926","K02886","K02881","K02961","K02935","K02890","K02892","K02904")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(ribosome_alt_pro$conclusion)#5 increased


#VLI bio

VLI_bio_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Valine, leucine and isoleucine biosynthesis")#filter the category


VLI_bio_alt_pro <- VLI_bio_alt_pro %>%
  mutate(geneID = gsub('/',',',VLI_bio_alt_pro$geneID)) #removing the /

VLI_bio_alt_pro<- cat(gsub("(\\w+)", '"\\1"', VLI_bio_alt_pro$geneID)) #adding quotes

VLI_bio_alt_pro <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K01652","K00263","K01687","K01754","K00052","K01653","K00053","K01703")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(VLI_bio_alt_pro$conclusion)#7 increased

#VLI degra

VLI_degr_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Valine, leucine and isoleucine degradation")#filter the category


VLI_degr_alt_pro <- VLI_degr_alt_pro %>%
  mutate(geneID = gsub('/',',',VLI_degr_alt_pro$geneID)) #removing the /

VLI_degr_alt_pro<- cat(gsub("(\\w+)", '"\\1"', VLI_degr_alt_pro$geneID)) #adding quotes

VLI_degr_alt_pro <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00249","K00166","K13766","K00632","K09699","K00626","K00263","K00253","K01782","K01968","K01969","K01029")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(VLI_degr_alt_pro$conclusion)#-6 decreased

#flagellar assembly

flagellus_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Flagellar assembly")#filter the category


flagellus_alt_pro <- flagellus_alt_pro %>%
  mutate(geneID = gsub('/',',',flagellus_alt_pro$geneID)) #removing the /

flagellus_alt_pro<- cat(gsub("(\\w+)", '"\\1"', flagellus_alt_pro$geneID)) #adding quotes

flagellus_alt_pro <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K02398","K02415","K02401","K02386","K21218","K09860","K02422","K02411","K02400","K02387","K02408")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(flagellus_alt_pro$conclusion)#-10 decreased

#Carbon met

carbon_met_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Carbon metabolism")#filter the category


carbon_met_alt_pro <- carbon_met_alt_pro %>%
  mutate(geneID = gsub('/',',',carbon_met_alt_pro$geneID)) #removing the /

carbon_met_alt_pro<- cat(gsub("(\\w+)", '"\\1"', carbon_met_alt_pro$geneID)) #adding quotes

carbon_met_alt_pro <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00018","K15918","K01625","K13788","K00831","K00209","K00640","K00851","K00027","K01689","K01902","K01903","K00626","K00281","K00058","K00024","K01782","K01754","K00121","K00134","K00600","K01961","K03781")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(carbon_met_alt_pro$conclusion)#15 increased

#proponoate met

propanoate_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Propanoate metabolism")#filter the category

propanoate_alt_pro
propanoate_alt_pro <- propanoate_alt_pro %>%
  mutate(geneID = gsub('/',',',propanoate_alt_pro$geneID)) #removing the /

propanoate_alt_pro<- cat(gsub("(\\w+)", '"\\1"', propanoate_alt_pro$geneID)) #adding quotes

propanoate_alt_pro <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00166","K13788","K01902","K09699","K01903","K01782","K08325","K20455","K01659","K09788","K01961","K03417")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(propanoate_alt_pro$conclusion)#-2 decreased

#C5 Branched dibasic acid met

c5_c_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "C5-Branched dibasic acid metabolism")#filter the category

c5_c_alt_pro
c5_c_alt_pro <- c5_c_alt_pro %>%
  mutate(geneID = gsub('/',',',c5_c_alt_pro$geneID)) #removing the /

c5_c_alt_pro<- cat(gsub("(\\w+)", '"\\1"', c5_c_alt_pro$geneID)) #adding quotes

c5_c_alt_pro<- alt_pro_results_kos   %>% 
  filter(KO %in% c("K01652","K01902","K01903","K00052","K01653","K01703","K10218")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(c5_c_alt_pro$conclusion)#8 increased

#GST metabolism

GST_met_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Glycine, serine and threonine metabolism")#filter the category

GST_met_alt_pro
GST_met_alt_pro <- GST_met_alt_pro %>%
  mutate(geneID = gsub('/',',',GST_met_alt_pro$geneID)) #removing the /

GST_met_alt_pro<- cat(gsub("(\\w+)", '"\\1"', GST_met_alt_pro$geneID)) #adding quotes

GST_met_alt_pro<- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00018","K15918","K00831","K00281","K00058","K00928","K01754","K01733","K00872","K12524","K00600")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(GST_met_alt_pro$conclusion)#9 increased

#FA metabolism

FA_met_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Fatty acid metabolism")#filter the category

FA_met_alt_pro <- FA_met_alt_pro %>%
  mutate(geneID = gsub('/',',',FA_met_alt_pro$geneID)) #removing the /

FA_met_alt_pro<- cat(gsub("(\\w+)", '"\\1"', FA_met_alt_pro$geneID)) #adding quotes

FA_met_alt_pro<- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00249","K00507","K00209","K22770","K00632","K00626","K01782","K22769","K01961")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(FA_met_alt_pro$conclusion)#-1 decreased

#Biolfim vibrio ch

biofilm_vibrio_met_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Biofilm formation - Vibrio cholerae")#filter the category
biofilm_vibrio_met_alt_pro

biofilm_vibrio_met_alt_pro <- biofilm_vibrio_met_alt_pro %>%
  mutate(geneID = gsub('/',',',biofilm_vibrio_met_alt_pro$geneID)) #removing the /

biofilm_vibrio_met_alt_pro<- cat(gsub("(\\w+)", '"\\1"', biofilm_vibrio_met_alt_pro$geneID)) #adding quotes

biofilm_vibrio_met_alt_pro<- alt_pro_results_kos   %>% 
  filter(KO %in% c("K03563","K10927","K10926","K10924","K02459","K00640","K10925","K10914","K16554","K02455")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
biofilm_vibrio_met_alt_pro
sum(biofilm_vibrio_met_alt_pro$conclusion)#4 increased

#oxalate

oxalate_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "2-Oxocarboxylic acid metabolism")#filter the category
oxalate_alt_pro

oxalate_alt_pro <- oxalate_alt_pro %>%
  mutate(geneID = gsub('/',',',oxalate_alt_pro$geneID)) #removing the /

oxalate_alt_pro<- cat(gsub("(\\w+)", '"\\1"', oxalate_alt_pro$geneID)) #adding quotes

oxalate_alt_pro<- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00166","K01652","K09699","K00928","K01687","K00052","K01653","K00053","K01703","K14682")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(oxalate_alt_pro$conclusion)#7 increased

#AAG met

AAG_met_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Alanine, aspartate and glutamate metabolism")#filter the category
oxalate_alt_pro

AAG_met_alt_pro <- AAG_met_alt_pro %>%
  mutate(geneID = gsub('/',',',AAG_met_alt_pro$geneID)) #removing the /

AAG_met_alt_pro<- cat(gsub("(\\w+)", '"\\1"', AAG_met_alt_pro$geneID)) #adding quotes

AAG_met_alt_pro<- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00265","K01425","K13051","K00135","K01915","K00266","K01955","K01940")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(AAG_met_alt_pro$conclusion)#8 increased

#nucleotide met

nucl_met_alt_pro <- alt_pro_ORA_evolved %>% 
  filter(Description == "Nucleotide metabolism")#filter the category


nucl_met_alt_pro  <- nucl_met_alt_pro  %>%
  mutate(geneID = gsub('/',',',nucl_met_alt_pro$geneID)) #removing the /

nucl_met_alt_pro <- cat(gsub("(\\w+)", '"\\1"', nucl_met_alt_pro$geneID)) #adding quotes

nucl_met_alt_pro<- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00857","K01494","K01487","K01489","K06287","K00943","K01951","K00560","K11177","K09913")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(nucl_met_alt_pro$conclusion)#0 neutral

#glyoxylate

glyoxylate_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Glyoxylate and dicarboxylate metabolism")#filter the category
glyoxylate_alt_pro_ev

glyoxylate_alt_pro_ev <- glyoxylate_alt_pro_ev  %>%
  mutate(geneID = gsub('/',',',glyoxylate_alt_pro_ev$geneID)) #removing the /

glyoxylate_alt_pro_ev <- cat(gsub("(\\w+)", '"\\1"', glyoxylate_alt_pro_ev$geneID)) #adding quotes

glyoxylate_alt_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00018","K15918","K01625","K01915","K00626","K00281","K00024","K00600","K03781")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
 
glyoxylate_alt_pro_ev
sum(glyoxylate_alt_pro_ev$conclusion)#5 increased

#peptidoglycan bio

peptidoglycan_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Peptidoglycan biosynthesis")#filter the category
peptidoglycan_alt_pro_ev

peptidoglycan_alt_pro_ev<- peptidoglycan_alt_pro_ev  %>%
  mutate(geneID = gsub('/',',',peptidoglycan_alt_pro_ev$geneID)) #removing the /

peptidoglycan_alt_pro_ev <- cat(gsub("(\\w+)", '"\\1"', peptidoglycan_alt_pro_ev$geneID)) #adding quotes

peptidoglycan_alt_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K03587","K06153","K01924","K01000","K01929","K01925")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
peptidoglycan_alt_pro_ev
sum(peptidoglycan_alt_pro_ev$conclusion)#6 increased

#Pyrimidine metabolism

pyrimidine_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Pyrimidine metabolism")#filter the category
pyrimidine_alt_pro_ev

pyrimidine_alt_pro_ev <- pyrimidine_alt_pro_ev %>%
  mutate(geneID = gsub('/',',',pyrimidine_alt_pro_ev$geneID)) #removing the /

pyrimidine_alt_pro_ev <- cat(gsub("(\\w+)", '"\\1"', pyrimidine_alt_pro_ev$geneID)) #adding quotes

pyrimidine_alt_pro_ev  <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00857","K01494","K01489","K06287","K00943","K00560","K01955","K09913")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(pyrimidine_alt_pro_ev$conclusion)#-2 decreased

#photosynthesis

photosynthesis_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Photosynthesis")#filter the category
photosynthesis_alt_pro_ev

photosynthesis_alt_pro_ev <- photosynthesis_alt_pro_ev %>%
  mutate(geneID = gsub('/',',',photosynthesis_alt_pro_ev$geneID)) #removing the /

photosynthesis_alt_pro_ev<- cat(gsub("(\\w+)", '"\\1"', photosynthesis_alt_pro_ev$geneID)) #adding quotes

photosynthesis_alt_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K02113","K02112","K02115","K02109","K02111","K02114")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(photosynthesis_alt_pro_ev$conclusion)#6 increased

#butanoate met

butanoate_met_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Butanoate metabolism")#filter the category

butanoate_met_alt_pro_ev <- butanoate_met_alt_pro_ev %>%
  mutate(geneID = gsub('/',',',butanoate_met_alt_pro_ev$geneID)) #removing the /

butanoate_met_alt_pro_ev<- cat(gsub("(\\w+)", '"\\1"', butanoate_met_alt_pro_ev$geneID)) #adding quotes

butanoate_met_alt_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K20509","K01652","K00209","K00135","K00626","K01782","K01653","K01029")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(butanoate_met_alt_pro_ev$conclusion)#7 increased

#one carbon pool folate

one_c_folate_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "One carbon pool by folate")#filter the category

one_c_folate_alt_pro_ev  <- one_c_folate_alt_pro_ev %>%
  mutate(geneID = gsub('/',',',one_c_folate_alt_pro_ev$geneID)) #removing the /

one_c_folate_alt_pro_ev <- cat(gsub("(\\w+)", '"\\1"', one_c_folate_alt_pro_ev $geneID)) #adding quotes

one_c_folate_alt_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00602","K00287","K13938","K00560","K00600")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
one_c_folate_alt_pro_ev
sum(one_c_folate_alt_pro_ev$conclusion)#-1 decreased


#mismatch repair

mismatch_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Mismatch repair")#filter the category

mismatch_alt_pro_ev  <- mismatch_alt_pro_ev %>%
  mutate(geneID = gsub('/',',',mismatch_alt_pro_ev$geneID)) #removing the /

mismatch_alt_pro_ev <- cat(gsub("(\\w+)", '"\\1"', mismatch_alt_pro_ev$geneID)) #adding quotes

mismatch_alt_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K03602","K02342","K01972","K02343","K02340")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
one_c_folate_alt_pro_ev
sum(mismatch_alt_pro_ev$conclusion)#3 increased

#bacterial chemotaxis

chemotaxis_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Bacterial chemotaxis")#filter the category

chemotaxis_alt_pro_ev   <- chemotaxis_alt_pro_ev  %>%
  mutate(geneID = gsub('/',',',chemotaxis_alt_pro_ev$geneID)) #removing the /

chemotaxis_alt_pro_ev <- cat(gsub("(\\w+)", '"\\1"', chemotaxis_alt_pro_ev$geneID)) #adding quotes

chemotaxis_alt_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K03407","K03413","K03412","K03406")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
chemotaxis_alt_pro_ev
sum(chemotaxis_alt_pro_ev$conclusion)#3increased

#antifolate resistance

antifolate_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Antifolate resistance")#filter the category

antifolate_alt_pro_ev  <- antifolate_alt_pro_ev  %>%
  mutate(geneID = gsub('/',',',antifolate_alt_pro_ev$geneID)) #removing the /

antifolate_alt_pro_ev <- cat(gsub("(\\w+)", '"\\1"', antifolate_alt_pro_ev$geneID)) #adding quotes

antifolate_alt_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00602","K00287","K00560","K00600")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
antifolate_alt_pro_ev
sum(antifolate_alt_pro_ev$conclusion)#0 neutral

#panthothenate and coa syn

panthonthenate_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Pantothenate and CoA biosynthesis")#filter the category
panthonthenate_alt_pro_ev

panthonthenate_alt_pro_ev  <- panthonthenate_alt_pro_ev  %>%
  mutate(geneID = gsub('/',',',panthonthenate_alt_pro_ev$geneID)) #removing the /

panthonthenate_alt_pro_ev <- cat(gsub("(\\w+)", '"\\1"', panthonthenate_alt_pro_ev$geneID)) #adding quotes

panthonthenate_alt_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K03525","K01652","K01687","K01653","K00053")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
panthonthenate_alt_pro_ev
sum(panthonthenate_alt_pro_ev$conclusion)#4 increased

#Nitrogen metabolism

Nitrogen_met_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Nitrogen metabolism")#filter the category
Nitrogen_met_alt_pro_ev

Nitrogen_met_alt_pro_ev  <- Nitrogen_met_alt_pro_ev  %>%
  mutate(geneID = gsub('/',',',Nitrogen_met_alt_pro_ev$geneID)) #removing the /

Nitrogen_met_alt_pro_ev <- cat(gsub("(\\w+)", '"\\1"', Nitrogen_met_alt_pro_ev$geneID)) #adding quotes

Nitrogen_met_alt_pro_ev<- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00265","K01915","K00266","K15578","K00362","K15577")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
Nitrogen_met_alt_pro_ev
sum(Nitrogen_met_alt_pro_ev$conclusion)#4 increased

#oxydative phosphorylation

OF_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Oxidative phosphorylation")#filter the category
OF_alt_pro_ev

OF_alt_pro_ev  <- OF_alt_pro_ev  %>%
  mutate(geneID = gsub('/',',',OF_alt_pro_ev$geneID)) #removing the /

OF_alt_pro_ev <- cat(gsub("(\\w+)", '"\\1"', OF_alt_pro_ev $geneID)) #adding quotes

OF_alt_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K02257","K00405","K00406","K02259","K02113","K02112","K02115","K00425","K02109","K02111","K02114")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(OF_alt_pro_ev$conclusion)#11 increased


#bios of cofactors

bio_cofac_alt_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Biosynthesis of cofactors")#filter the category
bio_cofac_alt_pro_ev

bio_cofac_alt_pro_ev <- bio_cofac_alt_pro_ev  %>%
  mutate(geneID = gsub('/',',',bio_cofac_alt_pro_ev$geneID)) #removing the /

bio_cofac_alt_pro_ev <- cat(gsub("(\\w+)", '"\\1"', bio_cofac_alt_pro_ev$geneID)) #adding quotes

bio_cofac_alt_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K03525","K00457","K02496","K00963","K02257","K00831","K00287","K14153","K03150","K02259","K03147","K01955","K03148","K14652","K00600")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(bio_cofac_alt_pro_ev$conclusion)#7 increased

#Pyruvate metabolism

pyruvate_met_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Pyruvate metabolism")#filter the category
pyruvate_met_pro_ev 

pyruvate_met_pro_ev  <- pyruvate_met_pro_ev   %>%
  mutate(geneID = gsub('/',',',pyruvate_met_pro_ev$geneID)) #removing the /

pyruvate_met_pro_ev  <- cat(gsub("(\\w+)", '"\\1"', pyruvate_met_pro_ev $geneID)) #adding quotes

pyruvate_met_pro_ev  <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K20509","K01069","K13788","K00027","K00626","K00024","K00121","K01961")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(pyruvate_met_pro_ev$conclusion)#1 increased

#Starch and sucrose

starch_sucrose_met_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Starch and sucrose metabolism")#filter the category
starch_sucrose_met_pro_ev 

starch_sucrose_met_pro_ev  <- starch_sucrose_met_pro_ev   %>%
  mutate(geneID = gsub('/',',',starch_sucrose_met_pro_ev$geneID)) #removing the /

starch_sucrose_met_pro_ev <- cat(gsub("(\\w+)", '"\\1"', starch_sucrose_met_pro_ev $geneID)) #adding quotes

starch_sucrose_met_pro_ev   <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00847","K05341","K00690","K00963","K00705","K05349","K00688")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(starch_sucrose_met_pro_ev$conclusion)#-2 decreased

#Tyrosine metabolism

tyrosine_met_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Tyrosine metabolism")#filter the category
tyrosine_met_pro_ev

tyrosine_met_pro_ev <-tyrosine_met_pro_ev %>%
  mutate(geneID = gsub('/',',',tyrosine_met_pro_ev$geneID)) #removing the /

tyrosine_met_pro_ev <- cat(gsub("(\\w+)", '"\\1"', tyrosine_met_pro_ev$geneID)) #adding quotes

tyrosine_met_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00457","K00451","K00817","K00135","K01800","K00121")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(tyrosine_met_pro_ev$conclusion)#-2 decreased

#Thiamine metabolism

thiamine_met_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Thiamine metabolism")#filter the category
thiamine_met_pro_ev

thiamine_met_pro_ev <-thiamine_met_pro_ev %>%
  mutate(geneID = gsub('/',',',thiamine_met_pro_ev$geneID)) #removing the /

thiamine_met_pro_ev <- cat(gsub("(\\w+)", '"\\1"', thiamine_met_pro_ev$geneID)) #adding quotes

thiamine_met_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K14153","K03150","K03147","K03148")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(thiamine_met_pro_ev$conclusion)#4 increased

#FA degradation

FA_degr_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Fatty acid degradation")#filter the category
FA_degr_pro_ev

FA_degr_pro_ev <-FA_degr_pro_ev %>%
  mutate(geneID = gsub('/',',',FA_degr_pro_ev$geneID)) #removing the /

FA_degr_pro_ev <- cat(gsub("(\\w+)", '"\\1"', FA_degr_pro_ev$geneID)) #adding quotes

FA_degr_pro_ev  <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00249","K00632","K00626","K01782","K00121")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(FA_degr_pro_ev $conclusion)#-1 decreased

#Arginine biosynthesis

arginine_bio_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Arginine biosynthesis")#filter the category
arginine_bio_pro_ev

arginine_bio_pro_ev <-arginine_bio_pro_ev %>%
  mutate(geneID = gsub('/',',',arginine_bio_pro_ev$geneID)) #removing the /

arginine_bio_pro_ev <- cat(gsub("(\\w+)", '"\\1"', arginine_bio_pro_ev$geneID)) #adding quotes

arginine_bio_pro_ev  <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K01425","K01915","K00611","K01940","K14682")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(arginine_bio_pro_ev$conclusion)#5 increased

#Biofilm form e coli

biofilm_ecoli_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Biofilm formation - Escherichia coli")#filter the category
biofilm_ecoli_pro_ev

biofilm_ecoli_pro_ev <-biofilm_ecoli_pro_ev %>%
  mutate(geneID = gsub('/',',',biofilm_ecoli_pro_ev$geneID)) #removing the /

biofilm_ecoli_pro_ev  <- cat(gsub("(\\w+)", '"\\1"', biofilm_ecoli_pro_ev$geneID)) #adding quotes

biofilm_ecoli_pro_ev   <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K03563","K03567","K02398","K10914","K00688")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(biofilm_ecoli_pro_ev$conclusion)#-5 decreased

#Biofilm form pseudomonas

biofilm_pseudomonas_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Biofilm formation - Pseudomonas aeruginosa")#filter the category
biofilm_pseudomonas_pro_ev

biofilm_pseudomonas_pro_ev <-biofilm_pseudomonas_pro_ev%>%
  mutate(geneID = gsub('/',',',biofilm_pseudomonas_pro_ev$geneID)) #removing the /

biofilm_pseudomonas_pro_ev  <- cat(gsub("(\\w+)", '"\\1"', biofilm_pseudomonas_pro_ev$geneID)) #adding quotes

biofilm_pseudomonas_pro_ev  <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K03563","K02398","K16011","K10914","K20971","K20977")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(biofilm_pseudomonas_pro_ev$conclusion)#-4 decreased

#cysteine methionine met

cyst_meth_met_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Cysteine and methionine metabolism")#filter the category
cyst_meth_met_pro_ev

cyst_meth_met_pro_ev <-cyst_meth_met_pro_ev %>%
  mutate(geneID = gsub('/',',',cyst_meth_met_pro_ev$geneID)) #removing the /

cyst_meth_met_pro_ev  <- cat(gsub("(\\w+)", '"\\1"', cyst_meth_met_pro_ev$geneID)) #adding quotes

cyst_meth_met_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00831","K01740","K00640","K00058","K00928","K00024","K12524")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(cyst_meth_met_pro_ev$conclusion)#5 increased

#homologous recombination

homo_rec_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Homologous recombination")#filter the category
homo_rec_pro_ev

homo_rec_pro_ev <-homo_rec_pro_ev%>%
  mutate(geneID = gsub('/',',',homo_rec_pro_ev$geneID)) #removing the /

homo_rec_pro_ev<- cat(gsub("(\\w+)", '"\\1"', homo_rec_pro_ev$geneID)) #adding quotes

homo_rec_pro_ev<- alt_pro_results_kos   %>% 
  filter(KO %in% c("K03629","K02342","K02343","K04066","K02340")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(homo_rec_pro_ev$conclusion)#3 increased

#bacterial secretion

secretion_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Bacterial secretion system")#filter the category
secretion_pro_ev

secretion_pro_ev <-secretion_pro_ev %>%
  mutate(geneID = gsub('/',',',secretion_pro_ev$geneID)) #removing the /

secretion_pro_ev<- cat(gsub("(\\w+)", '"\\1"', secretion_pro_ev$geneID)) #adding quotes

secretion_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K02459","K03076","K03070","K03074","K02455")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(secretion_pro_ev$conclusion)#5 increased

#Lysine biosynthesis

lysin_bio_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Lysine biosynthesis")#filter the category
lysin_bio_pro_ev 

lysin_bio_pro_ev  <-lysin_bio_pro_ev  %>%
  mutate(geneID = gsub('/',',',lysin_bio_pro_ev$geneID)) #removing the /

lysin_bio_pro_ev <- cat(gsub("(\\w+)", '"\\1"', lysin_bio_pro_ev $geneID)) #adding quotes

lysin_bio_pro_ev  <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K00215","K01929","K00928","K12524")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(lysin_bio_pro_ev$conclusion)#4 increased

#Protein export

protien_exp_pro_ev <- alt_pro_ORA_evolved %>% 
  filter(Description == "Protein export")#filter the category
protien_exp_pro_ev 

protien_exp_pro_ev  <-protien_exp_pro_ev %>%
  mutate(geneID = gsub('/',',',protien_exp_pro_ev$geneID)) #removing the /

protien_exp_pro_ev <- cat(gsub("(\\w+)", '"\\1"', protien_exp_pro_ev$geneID)) #adding quotes

protien_exp_pro_ev <- alt_pro_results_kos   %>% 
  filter(KO %in% c("K03100","K03076","K03070","K03074")) %>%
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(protien_exp_pro_ev$conclusion)#2 increased


#adding new column with conclusion to ORA table

alt_pro_ORA_evolved_new_df <- alt_pro_ORA_evolved %>% filter(pvalue <0.01)%>%
  mutate(., Description = recode(.x=Description,
                                 "Biofilm formation - Vibrio cholerae"="Biofilm - 1",
                                 "Biofilm formation - Escherichia coli"="Biofilm - 2",
                                 "Biofilm formation - Pseudomonas aeruginosa" = "Biofilm - 3"))
alt_pro_ORA_evolved_new_df$conclusion <- c("increased","increased","increased","decreased","decreased",
                                   "increased","decreased","increased","increased","decreased",
                                   "increased","increased","increased","neutral","increased",
                                   "increased","decreased","decreased","increased","decreased",
                                   "increased","decreased","neutral","increased","increased",
                                   "increased","increased","increased","decreased","decreased",
                                   "increased","decreased","increased","decreased","decreased",
                                   "increased","increased","increased","increased","increased")
alt_pro_ORA_evolved_new_df #adding to the figure

#Alt #syn

alt_syn_ORA_evolved <- read_csv2('sig_alt_comp_single_syn_kos_EVOLVED.csv')


alt_syn_ORA_evolved_plot <- alt_syn_ORA_evolved_new_df %>% 
  ggplot(aes(reorder(Description, -pvalue), Count)) + 
  geom_col(aes(fill = conclusion),show.legend = TRUE) + 
  guides(fill = guide_legend(title="direction: ")) +
  scale_fill_manual(
    values = c("red","black","blue"),
    breaks = c("increased", "neutral","decreased"),
    labels = c("increased","neutral","decreased"),drop = FALSE)+
  coord_flip()+
  scale_y_continuous(breaks = seq(0, 40, 5), limits = c(0,40))+
  labs(x="Kegg categories",y="Count")+
  theme_classic(base_size = 18)+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(axis.title = element_blank())



alt_syn_ORA_evolved_plot 

#getting results table

alt_syn_evolved_res<- read_csv2("DGE_genes_Alt_comp_vs_single_syn_EVOLVED.csv")

#need to join with ko
alt_syn_evolved_res_kos <- inner_join(alt_syn_evolved_res, KO_info, by=("GID"))

#getting gene ids for each pathway
#flagella

Flagella_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Flagellar assembly")

Flagella_alt_syn_ev <-Flagella_alt_syn_ev  %>%
  mutate(geneID = gsub('/',',',Flagella_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', Flagella_alt_syn_ev$geneID))#adding quotes


Flagella_alt_syn_ev <- alt_syn_evolved_res_kos %>% 
  filter(KO %in% c("K02400","K02415","K02406","K10943","K02393","K02398","K02390","K02391","K02394","K02412","K02396","K02410","K02389","K02395","K02408","K02388","K02392","K02414")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(Flagella_alt_syn_ev$conclusion)#16 #increased

#biosynthesis of aa

bios_aa_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Biosynthesis of amino acids")

bios_aa_alt_syn_ev <-bios_aa_alt_syn_ev  %>%
  mutate(geneID = gsub('/',',',bios_aa_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', bios_aa_alt_syn_ev$geneID))#adding quotes


bios_aa_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K01652","K01657","K00789","K00817","K00549","K00640","K01687","K01733","K00548","K00147","K00872","K12524","K01754","K01689","K00053","K00651","K00058","K00873","K02500","K00052","K01703","K01681","K01704")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(bios_aa_alt_syn_ev$conclusion)#23 #increased

#VLI bios

VLI_bio_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Valine, leucine and isoleucine biosynthesis")

VLI_bio_alt_syn_ev  <-VLI_bio_alt_syn_ev   %>%
  mutate(geneID = gsub('/',',',VLI_bio_alt_syn_ev $geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', VLI_bio_alt_syn_ev$geneID))#adding quotes


VLI_bio_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K01652","K01687","K00263","K01754","K00053","K00052","K01703","K01704")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(VLI_bio_alt_syn_ev$conclusion)#6 #increased

#Ribosome

Ribosome_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Ribosome")

Ribosome_alt_syn_ev  <-Ribosome_alt_syn_ev   %>%
  mutate(geneID = gsub('/',',',Ribosome_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', Ribosome_alt_syn_ev$geneID))#adding quotes


Ribosome_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K02914","K02909","K02911","K02988","K02956","K02959","K02968","K02970","K02902","K02963","K02863","K02864","K02982")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(Ribosome_alt_syn_ev$conclusion)#-3 decreased

#FA metabolism

FA_met_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Fatty acid metabolism")

FA_met_alt_syn_ev <-FA_met_alt_syn_ev   %>%
  mutate(geneID = gsub('/',',',FA_met_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', FA_met_alt_syn_ev$geneID))#adding quotes


FA_met_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K00249","K00507","K00209","K01961","K01692","K07516","K00645","K02160","K22770","K00626")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(FA_met_alt_syn_ev$conclusion)#4 increased

#Carbon metabolism

Carbon_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Carbon metabolism")

Carbon_alt_syn_ev <-Carbon_alt_syn_ev   %>%
  mutate(geneID = gsub('/',',',Carbon_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', Carbon_alt_syn_ev$geneID))#adding quotes


Carbon_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K15918","K00209","K00640","K01961","K01754","K00281","K01689","K00058","K01902","K07516","K00873","K01679","K00121","K02160","K00851","K03781","K01681","K00626","K00297")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(Carbon_alt_syn_ev$conclusion)#14 increased

#biofilm vibrio

Biofilm_vibrio_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Biofilm formation - Vibrio cholerae")

Biofilm_vibrio_alt_syn_ev <-Biofilm_vibrio_alt_syn_ev   %>%
  mutate(geneID = gsub('/',',',Biofilm_vibrio_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', Biofilm_vibrio_alt_syn_ev$geneID))#adding quotes


Biofilm_vibrio_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K03563","K02459","K00640","K10943","K10927","K10942","K10926","K10925","K10924")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(Biofilm_vibrio_alt_syn_ev$conclusion)#5 increased

#VLI degradation

VLI_degr_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Valine, leucine and isoleucine degradation")

VLI_degr_alt_syn_ev <- VLI_degr_alt_syn_ev  %>%
  mutate(geneID = gsub('/',',',VLI_degr_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', VLI_degr_alt_syn_ev$geneID))#adding quotes


VLI_degr_alt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K00249","K00167","K00263","K01692","K00253","K01029","K00626")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(VLI_degr_alt_syn_ev$conclusion)#3 increased

#C5-Branched dibasic acid met

C5_banched_met_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "C5-Branched dibasic acid metabolism")

C5_banched_met_alt_syn_ev <- C5_banched_met_alt_syn_ev  %>%
  mutate(geneID = gsub('/',',',C5_banched_met_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"', C5_banched_met_alt_syn_ev$geneID))#adding quotes


C5_banched_met_alt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K01652","K01902","K00052","K01703","K01704")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(C5_banched_met_alt_syn_ev$conclusion)#5 increased

#oxalate

oxalate_met_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "2-Oxocarboxylic acid metabolism")

oxalate_met_alt_syn_ev  <-oxalate_met_alt_syn_ev  %>%
  mutate(geneID = gsub('/',',',oxalate_met_alt_syn_ev $geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',oxalate_met_alt_syn_ev$geneID))#adding quotes


oxalate_met_alt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K01652","K00167","K01687","K00053","K00052","K01703","K01681","K01704")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))

sum(oxalate_met_alt_syn_ev$conclusion)#8 increased

#cystein and methionine met

cyst_met_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Cysteine and methionine metabolism")

cyst_met_alt_syn_ev  <-cyst_met_alt_syn_ev  %>%
  mutate(geneID = gsub('/',',',cyst_met_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',cyst_met_alt_syn_ev$geneID))#adding quotes


cyst_met_alt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K01011","K00789","K00549","K00640","K00548","K12524","K00651","K00058")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
cyst_met_alt_syn_ev
sum(cyst_met_alt_syn_ev$conclusion)#8 increased

#nitrogen metabolism

nitrogen_met_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Nitrogen metabolism")

nitrogen_met_alt_syn_ev <-nitrogen_met_alt_syn_ev  %>%
  mutate(geneID = gsub('/',',',nitrogen_met_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',nitrogen_met_alt_syn_ev$geneID))#adding quotes


nitrogen_met_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K15578","K00372","K15576","K00363","K00362","K15577")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
nitrogen_met_alt_syn_ev
  sum(nitrogen_met_alt_syn_ev$conclusion)#-6 decreased
  
#Glycine serine and threonine metabolism
  
GST_met_alt_syn_ev <- alt_syn_ORA_evolved %>% 
    filter(Description == "Glycine, serine and threonine metabolism")
  
GST_met_alt_syn_ev <-GST_met_alt_syn_ev  %>%
    mutate(geneID = gsub('/',',',GST_met_alt_syn_ev$geneID)) #removing the /
  
  
cat(gsub("(\\w+)", '"\\1"',GST_met_alt_syn_ev$geneID))#adding quotes
  
  
GST_met_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
    filter(KO %in% c("K15918","K01733","K00872","K12524","K01754","K00281","K00058")) %>% 
    select(GID, logFC, genes) %>%
    mutate(conclusion = if_else(logFC>0, 1, -1))
GST_met_alt_syn_ev

sum(GST_met_alt_syn_ev$conclusion)#7 increased 

#Carbon fixation pathways in prokaryotes

carbon_fixation_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Carbon fixation pathways in prokaryotes")

carbon_fixation_alt_syn_ev <-carbon_fixation_alt_syn_ev  %>%
  mutate(geneID = gsub('/',',',carbon_fixation_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',carbon_fixation_alt_syn_ev$geneID))#adding quotes


carbon_fixation_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K01961","K01902","K01679","K02160","K01681","K00626","K00297")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
carbon_fixation_alt_syn_ev

sum(carbon_fixation_alt_syn_ev$conclusion)#7 increased 

#Fatty acid degradation

FA_degr_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Fatty acid degradation")

FA_degr_alt_syn_ev<- FA_degr_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',FA_degr_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',FA_degr_alt_syn_ev$geneID))#adding quotes


FA_degr_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K00249","K01692","K07516","K00121","K00626")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
FA_degr_alt_syn_ev

sum(FA_degr_alt_syn_ev$conclusion)#1 increased 

#Biosynthesis of cofactors

cofactors_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Biosynthesis of cofactors")

cofactors_alt_syn_ev<- cofactors_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',cofactors_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',cofactors_alt_syn_ev$geneID))#adding quotes


cofactors_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K01012","K03525","K14153","K03147","K00652","K03150","K03148","K02303","K00789","K00287","K01935","K02257","K01955")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
cofactors_alt_syn_ev

sum(cofactors_alt_syn_ev$conclusion)#7 increased 

#Biofilm formation pseudomonas

biofilm_pseudomonas_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Biofilm formation - Pseudomonas aeruginosa")
biofilm_pseudomonas_alt_syn_ev 

biofilm_pseudomonas_alt_syn_ev <- biofilm_pseudomonas_alt_syn_ev%>%
  mutate(geneID = gsub('/',',',biofilm_pseudomonas_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',biofilm_pseudomonas_alt_syn_ev$geneID))#adding quotes


biofilm_pseudomonas_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K03563","K01657","K02398","K16011","K20971","K12990")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
biofilm_pseudomonas_alt_syn_ev

sum(biofilm_pseudomonas_alt_syn_ev$conclusion)#-4 decreased

#Thiamine metabolism

thiamine_met_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Thiamine metabolism")
thiamine_met_alt_syn_ev 

thiamine_met_alt_syn_ev  <- thiamine_met_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',thiamine_met_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',thiamine_met_alt_syn_ev$geneID))#adding quotes


thiamine_met_alt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K14153","K03147","K03150","K03148")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
thiamine_met_alt_syn_ev 

sum(thiamine_met_alt_syn_ev$conclusion)#4 increased

#photosynthesis

photosynthesis_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Photosynthesis")
photosynthesis_alt_syn_ev

photosynthesis_alt_syn_ev  <- photosynthesis_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',photosynthesis_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',photosynthesis_alt_syn_ev$geneID))#adding quotes


photosynthesis_alt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K02113","K02112","K02115","K02114","K02111")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
photosynthesis_alt_syn_ev

sum(photosynthesis_alt_syn_ev$conclusion)#5 increased

#propanoate metabolism

propanoate_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Propanoate metabolism")
propanoate_alt_syn_ev 

propanoate_alt_syn_ev  <- propanoate_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',propanoate_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',propanoate_alt_syn_ev$geneID))#adding quotes


propanoate_alt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K00167","K19745","K01961","K01692","K01902","K02160")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
propanoate_alt_syn_ev

sum(propanoate_alt_syn_ev$conclusion)#4 increased

#FA biosynthesis

FA_bios_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Fatty acid biosynthesis")
FA_bios_alt_syn_ev

FA_bios_alt_syn_ev <- FA_bios_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',FA_bios_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',FA_bios_alt_syn_ev$geneID))#adding quotes


FA_bios_alt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K00209","K01961","K00645","K02160")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
FA_bios_alt_syn_ev

sum(FA_bios_alt_syn_ev$conclusion)#4 increased

#One carbon pool by folate

one_c_folatealt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "One carbon pool by folate")
one_c_folatealt_syn_ev

one_c_folatealt_syn_ev<- one_c_folatealt_syn_ev%>%
  mutate(geneID = gsub('/',',',one_c_folatealt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',one_c_folatealt_syn_ev$geneID))#adding quotes


one_c_folatealt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K00287","K00548","K00602","K00297")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
one_c_folatealt_syn_ev

sum(one_c_folatealt_syn_ev$conclusion)#2 increased

#pantothenate anc CoA biosynthesis

pantothenate_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Pantothenate and CoA biosynthesis")
pantothenate_alt_syn_ev

pantothenate_alt_syn_ev <- pantothenate_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',pantothenate_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',pantothenate_alt_syn_ev $geneID))#adding quotes


pantothenate_alt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K03525","K01652","K01687","K00053")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
pantothenate_alt_syn_ev

sum(pantothenate_alt_syn_ev$conclusion)#3 increased

#Butanoate metabolism

butanaote_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Butanoate metabolism")
butanaote_alt_syn_ev 

butanaote_alt_syn_ev <- butanaote_alt_syn_ev  %>%
  mutate(geneID = gsub('/',',',butanaote_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',butanaote_alt_syn_ev$geneID))#adding quotes


butanaote_alt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K01652","K00209","K01692","K07516","K01029","K00626")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
butanaote_alt_syn_ev

sum(butanaote_alt_syn_ev$conclusion)#7 increased

#Biotin metabolism

biotine_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Biotin metabolism")
biotine_alt_syn_ev 

biotine_alt_syn_ev  <- biotine_alt_syn_ev  %>%
  mutate(geneID = gsub('/',',',biotine_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',biotine_alt_syn_ev$geneID))#adding quotes


biotine_alt_syn_ev <- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K01012","K00652","K01935")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
biotine_alt_syn_ev

sum(butanaote_alt_syn_ev$conclusion)#6 increased

#Sulfur metabolism

sulfur_met_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Sulfur metabolism")
sulfur_met_alt_syn_ev 

sulfur_met_alt_syn_ev  <- sulfur_met_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',sulfur_met_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',sulfur_met_alt_syn_ev$geneID))#adding quotes


sulfur_met_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K01011","K00640","K01082","K00860","K00956","K00651")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
biotine_alt_syn_ev

sum(sulfur_met_alt_syn_ev$conclusion)#6 increased

#Bacterial chemotaxis

chemotaxis_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Bacterial chemotaxis")
chemotaxis_alt_syn_ev 

chemotaxis_alt_syn_ev <- chemotaxis_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',chemotaxis_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',chemotaxis_alt_syn_ev$geneID))#adding quotes


chemotaxis_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K03407","K02410","K03406")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
chemotaxis_alt_syn_ev

sum(chemotaxis_alt_syn_ev$conclusion)#1 increased

#CAMP resistance

CAMP_res_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Cationic antimicrobial peptide (CAMP) resistance")
CAMP_res_alt_syn_ev

CAMP_res_alt_syn_ev<- CAMP_res_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',CAMP_res_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',CAMP_res_alt_syn_ev$geneID))#adding quotes


CAMP_res_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K03760","K03767","K07660","K19226")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
CAMP_res_alt_syn_ev

sum(CAMP_res_alt_syn_ev$conclusion)#-4 decreased

#Longevity pathway warm

longevity_res_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Longevity regulating pathway - worm")
longevity_res_alt_syn_ev

longevity_res_alt_syn_ev<- longevity_res_alt_syn_ev%>%
  mutate(geneID = gsub('/',',',longevity_res_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',longevity_res_alt_syn_ev$geneID))#adding quotes


longevity_res_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
  filter(KO %in% c("K04077","K00507","K04043","K03781")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
longevity_res_alt_syn_ev

sum(longevity_res_alt_syn_ev$conclusion)#1 increased

#Pyruvate metabolism

pyruvate_met_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Pyruvate metabolism")
pyruvate_met_alt_syn_ev

pyruvate_met_alt_syn_ev <- pyruvate_met_alt_syn_ev%>%
  mutate(geneID = gsub('/',',',pyruvate_met_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',pyruvate_met_alt_syn_ev$geneID))#adding quotes


pyruvate_met_alt_syn_ev<- alt_syn_evolved_res_kos %>% 
  filter(KO %in% c("K01961","K00873","K01679","K00121","K02160","K00626")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
pyruvate_met_alt_syn_ev

sum(pyruvate_met_alt_syn_ev$conclusion)#5 increased

#Purine metabolism

purine_met_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Purine metabolism")
purine_met_alt_syn_ev

purine_met_alt_syn_ev <- purine_met_alt_syn_ev%>%
  mutate(geneID = gsub('/',',',purine_met_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',purine_met_alt_syn_ev$geneID))#adding quotes


purine_met_alt_syn_ev<- alt_syn_evolved_res_kos %>% 
  filter(KO %in% c("K01515","K01945","K01589","K09913","K00602","K00860","K00956","K11177")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
purine_met_alt_syn_ev

sum(purine_met_alt_syn_ev$conclusion)#6 increased

#OP

OP_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Oxidative phosphorylation")
OP_alt_syn_ev

OP_alt_syn_ev<- OP_alt_syn_ev%>%
  mutate(geneID = gsub('/',',',OP_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',OP_alt_syn_ev$geneID))#adding quotes


OP_alt_syn_ev<- alt_syn_evolved_res_kos %>% 
  filter(KO %in% c("K00405","K02257","K02113","K02112","K00406","K02115","K02114","K02111")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
OP_alt_syn_ev

sum(OP_alt_syn_ev$conclusion)#8 increased


#SC metabolism

SC_met_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Selenocompound metabolism")
SC_met_alt_syn_ev

SC_met_alt_syn_ev<- SC_met_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',SC_met_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',SC_met_alt_syn_ev$geneID))#adding quotes


SC_met_alt_syn_ev<- alt_syn_evolved_res_kos %>% 
  filter(KO %in% c("K00549","K00548","K00956")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
SC_met_alt_syn_ev

sum(SC_met_alt_syn_ev$conclusion)#3 increased

#Glyoxylate

glyoxylate_alt_syn_ev <- alt_syn_ORA_evolved %>% 
  filter(Description == "Glyoxylate and dicarboxylate metabolism")
glyoxylate_alt_syn_ev

glyoxylate_alt_syn_ev <- glyoxylate_alt_syn_ev %>%
  mutate(geneID = gsub('/',',',glyoxylate_alt_syn_ev$geneID)) #removing the /


cat(gsub("(\\w+)", '"\\1"',glyoxylate_alt_syn_ev$geneID))#adding quotes


glyoxylate_alt_syn_ev <- alt_syn_evolved_res_kos %>% 
  filter(KO %in% c("K15918","K00281","K03781","K01681","K00626")) %>% 
  select(GID, logFC, genes) %>%
  mutate(conclusion = if_else(logFC>0, 1, -1))
glyoxylate_alt_syn_ev 

sum(glyoxylate_alt_syn_ev$conclusion)#4 increased


#Mismatch repair

#mismatch_rep_alt_syn_ev <- alt_syn_ORA_evolved %>% 
 # filter(Description == "Mismatch repair")
#mismatch_rep_alt_syn_ev

#mismatch_rep_alt_syn_ev<- mismatch_rep_alt_syn_ev%>%
 # mutate(geneID = gsub('/',',',mismatch_rep_alt_syn_ev$geneID)) #removing the /


#cat(gsub("(\\w+)", '"\\1"',mismatch_rep_alt_syn_ev$geneID))#adding quotes

#mismatch_rep_alt_syn_ev<- alt_syn_evolved_res_kos%>% 
 # filter(KO %in% c("K03602","K02342","K10747")) %>% 
  #select(GID, logFC, product) %>%
  #mutate(conclusion = if_else(logFC>0, 1, -1))
#mismatch_rep_alt_syn_ev

#sum(mismatch_rep_alt_syn_ev$conclusion)#-1 decreased
#I did not have to run this because this pathway is >0.01. However it
#is interesting that mismatch repair decreased when pro is inserted but upregulated
#when syn is inserted

#adding new column with conclusion to ORA table

alt_syn_ORA_evolved_new_df <- alt_syn_ORA_evolved %>% filter(pvalue <0.01)%>%
  mutate(., Description = recode(.x=Description, "Longevity regulating pathway - worm"="Longevity regulating pathway",
                                 "Biofilm formation - Vibrio cholerae"="Biofilm - 1",
                                 "Biofilm formation - Pseudomonas aeruginosa" = "Biofilm - 3",
                                 "Cationic antimicrobial peptide (CAMP) resistance" = "Cationic antimicrobial peptide resistance"))

alt_syn_ORA_evolved_new_df$conclusion <- c("increased","increased","increased","decreased","increased",
                                           "increased","increased","increased","increased","increased",
                                           "increased","decreased","increased","increased","increased",
                                           "increased","decreased","increased","increased","increased",
                                           "increased","increased","increased","increased","increased",
                                           "increased","increased","decreased","increased","increased",
                                           "increased","increased","increased","increased")
view(alt_syn_ORA_evolved_new_df)#adding to the figure

library(ggpubr)
# Join plots

#plot_ORA_evolved<- ggarrange(pro_ORA_evolved_plot,syn9311_ORA_evolved_plot,alt_ORA_evolved_plot,
                               #alt_pro_ORA_evolved_plot,alt_syn_ORA_evolved_plot,
                               #labels = c("A", "B", "C","D", "E" ),
                               #common.legend = TRUE,legend = "bottom",
                               #nrow=1, ncol=5)

library(ggpubr)
# Join plots evolved

top_row_ev <- plot_grid(pro_ORA_evolved_plot + theme(legend.position="none"),
                        syn9311_ORA_evolved_plot+ theme(legend.position="none"), 
                        labels = c('A', 'B'), label_size = 18,align = 'v', axis = 'l')

bottom_row_ev <- plot_grid(alt_syn_ORA_evolved_plot+ theme(legend.position="none"),#the effect of adding pro
                           alt_pro_ORA_evolved_plot+ theme(legend.position="none"), labels = c('C', 'D'),#the effect of adding syn
                           label_size = 18,align = 'v', axis = 'l')

plot_ORA_evolved<-plot_grid(top_row_ev, bottom_row_ev, label_size = 12, ncol = 1,align = "hv",
                              rel_heights = c(0.5,2),
                              rel_widths = c(0.5,1))

legend <- get_legend(
  # create some space to the left of the legend
  pro_ORA_evolved_plot + theme(legend.box.margin = margin(0, 0, 0, 12))
)

# add the legend to the row we made earlier. Give it one-third of 
# the width of one plot (via rel_widths).
plot_ORA_evolved<-plot_grid(plot_ORA_evolved, legend, rel_widths = c(3, .4))

library(cowplot)
library(grid)
#install.packages("gridExtra")
library(gridExtra)

y.grob <- textGrob("KEGG categories", 
                   gp=gpar(fontface="bold", col="black", fontsize=22), rot=90)

x.grob <- textGrob("Count", 
                   gp=gpar(fontface="bold", col="black", fontsize=22))

#add to plot

grid.arrange(arrangeGrob(plot_ORA_evolved, left = y.grob, bottom = x.grob))


#exporting barplot figure #clusterProfiler,88
png("plot_ORA_evolved.png", units="px", width=5000, height=2750, res=300)
grid.arrange(arrangeGrob(plot_ORA_evolved, left = y.grob, bottom = x.grob))
dev.off()
#dev.set(which = dev.next())

#making venn diagrams between pro ans syn effects for ancestral and evolved


alt_syn_ORA_new_df
alt_syn_ORA_evolved_new_df

# Convert to vectors
test_a_vector <- as.vector(unlist(alt_syn_ORA_new_df$Description)) #pro effect ancestral
test_b_vector <- as.vector(unlist(alt_syn_ORA_evolved_new_df$Description))#pro effect evolved
test_c_vector <- as.vector(unlist(alt_pro_ORA_new_df$Description)) #syn effect ancestral
test_d_vector <- as.vector(unlist(alt_pro_ORA_evolved_new_df$Description)) #syn effect evolved

test_a_vector

install.packages("VennDiagram")
library(VennDiagram)
xx.2<- list(A=test_a_vector, B=test_b_vector,
            C=test_c_vector, D=test_d_vector)


# Create Venn Diagram 
venn.diagram(
  x = xx.2, col=c("#440154ff", '#21908dff',"blue","darkgreen"),
  category.names = c("Pro ancestral" , "Pro evolved",
                     "Syn ancestral", "Syn evolved"), fill = c(alpha("#440154ff",0.3),
                                                     alpha('#21908dff',0.3),
                                                     alpha('blue',0.3),
                                                     alpha('darkgreen',0.3)),
  filename = '#Ven_Test_all.tiff',
  output=TRUE, cat.pos = 1)

Intersect <- function (x) {  
  # Multiple set version of intersect
  # x is a list
  if (length(x) == 1) {
    unlist(x)
  } else if (length(x) == 2) {
    intersect(x[[1]], x[[2]])
  } else if (length(x) > 2){
    intersect(x[[1]], Intersect(x[-1]))
  }
}

Union <- function (x) {  
  # Multiple set version of union
  # x is a list
  if (length(x) == 1) {
    unlist(x)
  } else if (length(x) == 2) {
    union(x[[1]], x[[2]])
  } else if (length(x) > 2) {
    union(x[[1]], Union(x[-1]))
  }
}

Setdiff <- function (x, y) {
  # Remove the union of the y's from the common x's. 
  # x and y are lists of characters.
  xx <- Intersect(x)
  yy <- Union(y)
  setdiff(xx, yy)
}

set.seed(1)

xx.2
Intersect(xx.2) #categories shared by all contrasts #18 categories are shared by all 
  
        
#Setdiff(xx.1[c("C", "D")], xx.1[c("A", "B")])#if I had more categories
#[1] "O" "P" "K" "H"

#okay, so 18 categories are found in both pro ancestral and pro evolved effect.
#comparisons agains three way vs two-way syn


shared_pathways<- Intersect(xx.2)

alt_syn_ORA_new_df_overlap <- alt_syn_ORA_new_df%>%
  filter(Description %in% shared_pathways) #pro effect ancestral

alt_syn_ORA_evolved_new_df_overlap <- alt_syn_ORA_evolved_new_df %>%
  filter(Description %in% shared_pathways )#pro effect evolved

alt_pro_ORA_new_df_overlap <- alt_pro_ORA_new_df%>%
  filter(Description %in% shared_pathways) #syn effect ancestral
alt_pro_ORA_new_df_overlap 

alt_pro_ORA_evolved_new_df_overlap <- alt_pro_ORA_evolved_new_df %>%
  filter(Description %in% shared_pathways )#syn effect evolved

alt_pro_ORA_evolved_new_df_overlap
alt_syn_ORA_new_df_overlap$effect <- c("MIT9312 A","MIT9312 A","MIT9312 A","MIT9312 A","MIT9312 A",
                                           "MIT9312 A","MIT9312 A","MIT9312 A","MIT9312 A","MIT9312 A",
                                       "MIT9312 A","MIT9312 A","MIT9312 A","MIT9312 A","MIT9312 A",
                                       "MIT9312 A","MIT9312 A","MIT9312 A")
alt_syn_ORA_evolved_new_df_overlap$effect <- c("MIT9312 E","MIT9312 E","MIT9312 E","MIT9312 E","MIT9312 E",
                                               "MIT9312 E","MIT9312 E","MIT9312 E","MIT9312 E","MIT9312 E",
                                               "MIT9312 E","MIT9312 E","MIT9312 E","MIT9312 E","MIT9312 E",
                                               "MIT9312 E","MIT9312 E","MIT9312 E")

alt_pro_ORA_new_df_overlap$effect <- c("CC9311 A","CC9311 A","CC9311 A","CC9311 A","CC9311 A",
                                       "CC9311 A","CC9311 A","CC9311 A","CC9311 A","CC9311 A",
                                       "CC9311 A","CC9311 A","CC9311 A","CC9311 A","CC9311 A",
                                       "CC9311 A","CC9311 A","CC9311 A")

alt_pro_ORA_new_df_overlap

alt_pro_ORA_evolved_new_df_overlap$effect <- c("CC9311 E","CC9311 E","CC9311 E","CC9311 E","CC9311 E",
                                               "CC9311 E","CC9311 E","CC9311 E","CC9311 E","CC9311 E",
                                               "CC9311 E","CC9311 E","CC9311 E","CC9311 E","CC9311 E",
                                               "CC9311 E","CC9311 E","CC9311 E")



df_kegg_overlap <- list(alt_syn_ORA_new_df_overlap,alt_pro_ORA_new_df_overlap,
                        alt_syn_ORA_evolved_new_df_overlap, alt_pro_ORA_evolved_new_df_overlap)
df_kegg_overlap

library(reshape)
df_kegg_overlap <- merge_recurse(df_kegg_overlap)

#this function is really useful actually. merge different lists into a single df

#plot with all
head(df_kegg_overlap)

view(df_kegg_overlap)

df_kegg_overlap<- df_kegg_overlap %>%
  mutate(significance = if_else(pvalue< 0.01, "*", ""))#adding significance

df_kegg_overlap$effect = factor(df_kegg_overlap$effect,
                                   levels = c("MIT9312 A" , "CC9311 A" , "MIT9312 E",
                                              "CC9311 E"))


#saving df to re-do figure if necessary)
library(writexl)
write_csv(df_kegg_overlap, "df_kegg_overlap_ancestral_evolved.csv")#summarized results
write_xlsx(df_kegg_overlap, "df_kegg_overlap_ancestral_evolved.xlsx") #summarized results

df_kegg_overlap_plot <- ggplot(df_kegg_overlap, aes(x = Description, y = Count, fill=conclusion)) + 
  geom_bar(stat = "identity",width=0.5)+
  theme_classic()+
  scale_fill_manual(name=NULL,
                    values=c("red", "black", "blue"),
                    breaks=c("increased", "neutral","decreased"),
                    labels=c("increased", "neutral","decreased"))+
  theme(axis.text.x = element_text(angle = 90))+
  theme(text = element_text(size=15))+
  labs(title = NULL, x = NULL, y = "Count", size = NULL)+
  coord_flip()+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))

df_kegg_overlap_plot <- df_kegg_overlap_plot+ facet_grid(.~effect)+
  theme(axis.title=element_text(size=14,face="bold"))+
  theme(legend.text = element_text(color = "black", size=14))+
  theme(legend.position = "bottom") 


df_kegg_overlap_plot 
#exporting barplot figure 
png("plot_ORA_overlap_all.png", units="px", width=2500, height=2500, res=300)
print(df_kegg_overlap_plot )
dev.off()
