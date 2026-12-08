load('Pro_evolved_final.Rdata') #Pro data #2 way #3way
#loading the initial required packages
library(edgeR)
library(tidyverse)
library(org.Pmarinus9312.eg.db)

######################DGE ANALYSIS FOR PRO#################################################


head(y$counts)
head(y$samples)

targets<- read_csv2('targets_pro_evolved.csv') #upload targets file #samples info
head(targets)

y
head(y$counts)
head(targets)

#modifying our DGEList object to include info from organismal database
y$genes$symbol <- mapIds(org.Pmarinus9312.eg.db, rownames(y),
                         keytype = "GID", column = "PRODUCT")

# I removed the genes for 16,23 and 5S rRNAS)
y_2 <- rownames(y) %in% c("PMT9312_R0009", "PMT9312_R0012",
                          "PMT9312_R0013","PMT9312_R0014",
                          "PMT9312_R0030","PMT9312_R0002",
                          "PMT9312_R0029","PMT9312_R0023",
                          "PMT9312_R0010","PMT9312_R0026",
                          "PMT9312_R0035","PMT9312_R0007",
                          "PMT9312_R0021","PMT9312_R0011",
                          "PMT9312_R0024","PMT9312_R0038")
y_2


dge <- y[!y_2, ] #then I subset my y object based on y_2
dim(dge)
dge

library(metaseqR2)

counts_pro <- dge$counts #dge counts
head(counts_pro)

counts_down_pro <- downsampleCounts(counts_pro)
head(counts_down_pro)
?downsampleCounts

y<- DGEList(counts_down_pro) #converting to DESEq object again
y

#setting condition
head(targets)
condition <- targets$condition #setting conditions for design
co2 <- targets$co2 #setting conditions for design

design1 <- model.matrix(~0+ condition)#1722 
design2 <- model.matrix(~0+ condition+co2) #76
design3 <- model.matrix(~0+ condition*co2) #191

keep <- filterByExpr(y,design1) #default edgeR #Determine which genes have sufficiently large counts to be retained in a statistical analysis.
table(keep) #
#FALSE  TRUE 
#1788   201

design_list <- list(design1,design2,design3)
model_test <- selectModel(y$counts,design_list,criterion="bic")
barplot(table(model_test$pref))
summary(model_test$pref)
#overwhelmingly, the majority of genes are best explained by the condition single or competing.
#co2 is, for the most part, unimportant, so let's eliminate it to simplify the model

y <- y[keep, , keep.lib.sizes=FALSE]
y
y <- calcNormFactors(y, method="TMM")
y
y <- estimateGLMCommonDisp(y,design1)
y <- estimateGLMTrendedDisp(y,design1)
y <- estimateGLMTagwiseDisp(y,design1)
plotBCV(y)


#Fit a quasi-likelihood negative binomial generalized log-linear model to 
#count data. Conduct genewise statistical tests for a given coefficient or contrast
#takes cares of dispersion errors of our model which could cause false positives or negatives

fit <- glmQLFit(y, design1, robust=TRUE)
#install.packages("statmod")
library(statmod)
?glmQLFit

head(fit$coefficients)
plotQLDisp(fit)
summary(fit$df.prior)


#glmQLFTest
design

#overall

#glmQLFTest
design1
competingvssingle <- makeContrasts(conditioncompeting-conditionsingle, levels=design1)

res_pro <- glmQLFTest(fit, contrast=competingvssingle)
head(res_pro)

#Writing results for dge pro evolved

out <- topTags(res_pro, n=Inf, adjust.method="BH")

res_pro_evolved_fig <- as.data.frame(out$table)

res_pro_evolved_fig$product <- mapIds(org.Pmarinus9312.eg.db, rownames(res_pro_evolved_fig),
                          keytype = "GID", column = "PRODUCT")#adding products again

res_pro_evolved_fig <- tibble::rownames_to_column(res_pro_evolved_fig, "GID")


#write_csv2(res_pro_evolved_fig, "all_results_pro_evolved.csv") #summarized results

?glmQLFTest
is.de <- decideTestsDGE(res_pro, lfc=1, adjust.method = "fdr")
?decideTestsDGE
summary(is.de)

#1*conditioncompeting -1*conditionsingle
#Down                                        62
#NotSig                                      74
#Up                                          65

plotMD(res, status=is.de)


?topTags
out <- topTags(res_pro, n=Inf, adjust.method="BH")
keep <- out$table$FDR <= 0.05 & abs(out$table$logFC) >= 1
sig <- as.data.frame(out[keep,])
head(sig)

dim(sig)
sig$genes <- mapIds(org.Pmarinus9312.eg.db, rownames(sig),
                    keytype = "GID", column = "PRODUCT")

#do not run
#adding GID to df
GID <- rownames(sig)
rownames(sig) <- NULL
sig <- cbind(GID,sig)
head(sig)


#write_csv2(sig, "DGE_genes_pro_competing_vs_single_EVOLVED.csv") #summarized result
#sig <- read_csv('DGE_genes_pro_competing_vs_single_EVOLVED.csv') #upload targets file #samples info
#head(sig)

#sig_up <- sig %>% filter(logFC > 1) #65
#dim(sig_up)
#view(sig_up)

#sig_down <- sig %>% filter(logFC < 1) # 62
#dim(sig_down)
#view(sig_down)


#plotting ORA results
#BiocManager::install("clusterProfiler")
library(clusterProfiler)


sig_list_pro <- rownames(sig)
sig_list_pro

sig_pro_ora_EVOLVED <- enrichKEGG(gene = sig_list_pro , organism = 'pmi',  pvalueCutoff = 1,
                          pAdjustMethod = "BH", minGSSize = 1, qvalueCutoff=1, keyType = "kegg")
head(sig_pro_ora_EVOLVED)

sig_pro_ora_EVOLVED <- as.data.frame(sig_pro_ora_EVOLVED)
sig_pro_ora_EVOLVED


#write_csv2(sig_pro_ora_EVOLVED, "sig_pro_EVOLVED.csv") #summarized results
sig_pro_ora_EVOLVED <- read_csv('sig_pro_EVOLVED.csv') 


######################DGE ANALYSIS FOR SYN#################################################

load('Syn_evolved_final.Rdata')

#install.packages("org.Ssp.CC9311.eg.db", repos=NULL, type="source")
library(org.Ssp.CC9311.eg.db)

head(y$counts)
view(y$samples)

targets_syn<- read_csv2('targets_syn_evolved.csv') #upload targets file #samples info
view(targets_syn)

#modifying our DGEList object to include info from organismal database
y$genes$symbol <- mapIds(org.Ssp.CC9311.eg.db, rownames(y),
                         keytype = "GID", column = "GENENAME")

y$genes$product <- mapIds(org.Ssp.CC9311.eg.db, rownames(y),
                          keytype = "GID", column = "GENEPRODUCT")

# I removed the genes for 16,23 and 5S rRNAS)
y_2 <- rownames(y) %in% c("rrsA", "rrsB","rrlA", "rrfB","rrlB","rrfA")
y_2

dge <- y[!y_2, ] #then I subset my y object based on y_2
dim(dge)

mygenes_syn <- dge$genes
mygenes_syn

counts_syn <- dge$counts #dge counts
head(counts_syn)

library(metaseqR2)
counts_down_syn <- downsampleCounts(counts_syn)
head(counts_down_syn)
?downsampleCounts

y<- DGEList(counts_down_syn) #converting to DESEq object again
y

#setting condition
condition <- targets_syn$condition #setting conditions for design
co2 <- targets_syn$co2 #setting conditions for design

design1_syn <- model.matrix(~0+ condition) #2501
design2_syn <- model.matrix(~0+ condition+co2) #208 
design3_syn <- model.matrix(~0+ condition*co2) #227
design4_syn <- model.matrix(~0+ condition+condition*co2) #0


design_list <- list(design1_syn,design2_syn,design3_syn,design4_syn)
model_test <- selectModel(y$counts,design_list,criterion="bic")
barplot(table(model_test$pref))
summary(model_test$pref)

keep <- filterByExpr(y,design1_syn) #default edgeR #Determine which genes have sufficiently large counts to be retained in a statistical analysis.
table(keep) #
#FALSE  TRUE 
#1301  1635


y <- y[keep, , keep.lib.sizes=FALSE]
dim(y)
y <- calcNormFactors(y, method="TMM")
y
y <- estimateGLMCommonDisp(y,design1_syn)
y <- estimateGLMTrendedDisp(y,design1_syn)
y <- estimateGLMTagwiseDisp(y,design1_syn)
plotBCV(y)

#Fit a quasi-likelihood negative binomial generalized log-linear model to 
#count data. Conduct genewise statistical tests for a given coefficient or contrast
#takes cares of dispersion errors of our model which could cause false positives or negatives

fit_syn <- glmQLFit(y, design1_syn, robust=TRUE)
#install.packages("statmod")
library(statmod)
?glmQLFit

head(fit_syn$coefficients)
plotQLDisp(fit_syn)
summary(fit_syn$df.prior)

design1_syn
competingvssingle_syn <- makeContrasts(conditioncompeting-conditionsingle, levels=design1_syn)
res_syn <- glmQLFTest(fit_syn, contrast=competingvssingle_syn)
head(res_syn)


res_syn$product <- mapIds(org.Ssp.CC9311.eg.db, rownames(res_syn),
                          keytype = "GID", column = "GENEPRODUCT")#adding products again

res_syn

#writing table for res_syn

out_syn <- topTags(res_syn, n=Inf, adjust.method="BH")

res_syn_evolved_fig <- as.data.frame(out_syn$table)

res_syn_evolved_fig$product <- mapIds(org.Ssp.CC9311.eg.db, rownames(res_syn_evolved_fig),
                          keytype = "GID", column = "GENEPRODUCT")#adding products again

res_syn_evolved_fig <- tibble::rownames_to_column(res_syn_evolved_fig, "GID")

#write_csv2(res_syn_evolved_fig, "all_results_syn_evolved.csv") #summarized results

is.de_syn <- decideTestsDGE(res_syn, lfc=1, adjust.method = "fdr")
summary(is.de_syn)

#1*conditioncompeting -1*conditionsingle
#Down                                       298
#NotSig                                    1007
#Up                                         330

plotMD(res_syn, status=is.de_syn)

?topTags
out_syn <- topTags(res_syn, n=Inf, adjust.method="BH")
keep <- out_syn$table$FDR <= 0.05 & abs(out_syn$table$logFC) >= 1
sig_syn <- as.data.frame(out_syn[keep,])

dim(sig_syn)
sig_syn$genes <- mapIds(org.Ssp.CC9311.eg.db, rownames(sig_syn),
                        keytype = "GID", column = "GENEPRODUCT")

#adding GID to df
#GID <- rownames(sig_syn)
#rownames(sig_syn) <- NULL
#sig_syn <- cbind(GID,sig_syn)
#head(sig_syn)


#write_csv2(sig_syn, "DGE_genes_syn_competing_vs_single_EVOLVED.csv") #summarized result
#sig_syn <- read_excel(path='DGE_genes_syn_competing_vs_single_EVOLVED.csv') #upload targets file #samples info
#head(sig_syn)

sig_up_syn <- sig_syn %>% filter(logFC > 1) #330
dim(sig_up_syn)
view(sig_up_syn)


sig_down_syn <- sig_syn %>% filter(logFC < 1) #298
dim(sig_down_syn)
view(sig_down_syn)


#ORA analysis
library(clusterProfiler)

sig_list_syn <- rownames(sig_syn)
sig_list_syn 

sig_syn_ora <- enrichKEGG(gene = sig_list_syn, organism = 'syg',  pvalueCutoff = 1,
                          pAdjustMethod = "BH", minGSSize = 1, qvalueCutoff=1, keyType = "kegg")
head(sig_syn)

sig_syn_ora <- as.data.frame(sig_syn_ora)
view(sig_syn_ora)

#write_csv2(sig_syn_ora, "sig_syn_EVOLVED.csv") #summarized results

sig_syn_ora<- read_csv("sig_syn_EVOLVED.csv")


######################DGE ANALYSIS FOR ALT#################################################

load('Alt_evolved_final.Rdata')

#install.packages("org.AspEZ55.eg.db", repos=NULL, type="source")
library("org.AspEZ55.eg.db")

head(y$counts)
y$samples

targets_alt<- read_csv2('targets_alt_evolved.csv') #upload targets file #samples info
head(targets_alt)

#modifying our DGEList object to include info from organismal database
y$genes$symbol <- mapIds(org.AspEZ55.eg.db, rownames(y),
                         keytype = "GID", column = "PRODUCT")

dim(y)

# I removed the genes for 16,23 and 5S rRNAS)
y_2 <- rownames(y) %in% c("EZ55_00054","EZ55_00054.rRNA","EZ55_00055","EZ55_00055.tRNA",
                          "EZ55_00056","EZ55_00056.tRNA","EZ55_00057","EZ55_00057.rRNA",
                          "EZ55_00058","EZ55_00058.rRNA","EZ55_00059","EZ55_00059.rRNA",
                          "EZ55_00346","EZ55_00346.rRNA","EZ55_00347","EZ55_00347.rRNA",
                          "EZ55_00348","EZ55_00348.rRNA","EZ55_02640","EZ55_03378",
                          "EZ55_03379","EZ55_03382","EZ55_03536","EZ55_03537","EZ55_03538",
                          "EZ55_02636","EZ55_02637")
y_2

dge <- y[!y_2, ] #then I subset my y object based on y_2
dim(dge)

mygenes <- dge$genes
mygenes

counts_alt <- dge$counts #dge counts
head(counts_alt)

library(metaseqR2)
counts_down_alt <- downsampleCounts(counts_alt)
head(counts_down_alt)
?downsampleCounts

y<- DGEList(counts_down_alt) #converting to DESEq object again
y

#setting condition
head(targets_alt)
condition <- targets_alt$condition #setting conditions for design
cyano <- targets_alt$cyano #setting conditions for design
co2<- targets_alt$co2

design_alt_1 <- model.matrix(~0+ cyano) #making design #4134
design_alt_2 <- model.matrix(~0+ cyano + co2) #making design #202
design_alt_3 <- model.matrix(~0+ cyano + co2 + cyano*co2) #making design #48

head(design_alt_1)
design_list <- list(design_alt_1,design_alt_2,design_alt_3)
model_test <- selectModel(y$counts,design_list,criterion="bic")
barplot(table(model_test$pref))
summary(model_test$pref)

#again, overwhelmingly the effect of co2 is really small to explain my genes
#so I will simplify the model and analyse only the differences between three and two way


keep <- filterByExpr(y,design_alt_1) #default edgeR #Determine which genes have sufficiently large counts to be retained in a statistical analysis.
table(keep) #
#FALSE  TRUE 
#1021  3363

y <- y[keep, , keep.lib.sizes=FALSE]
y

y <- calcNormFactors(y, method="TMM")
y
y <- estimateGLMCommonDisp(y,design_alt_1)
y <- estimateGLMTrendedDisp(y,design_alt_1)
y <- estimateGLMTagwiseDisp(y,design_alt_1)
plotBCV(y)

fit <- glmQLFit(y, design_alt_1, robust=TRUE)
#install.packages("statmod")
library(statmod)
?glmQLFit

head(fit$coefficients)
plotQLDisp(fit)
summary(fit$df.prior)


#genes which are DGE in competing comparing to single
#glmQLFTest
competingvssingle_evolved <- makeContrasts(cyanoboth- (cyanopro+cyanosyn)/2, levels=design_alt_1)
res_competingvssingle_evolved <- glmQLFTest(fit, contrast=competingvssingle_evolved)
head(res_competingvssingle_evolved)


res_competingvssingle_evolved$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle_evolved),
                                        keytype = "GID", column = "PRODUCT")#adding products again

#writing results for alt all ancestral 

out_alt_comp_single_evolved <- topTags(res_competingvssingle_evolved, n=Inf, adjust.method="BH")

res_competingvssingle_evolved_fig <- as.data.frame(out_alt_comp_single_evolved$table)

res_competingvssingle_evolved_fig$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle_evolved_fig),
                                        keytype = "GID", column = "PRODUCT")#adding products again

res_competingvssingle_evolved_fig<- tibble::rownames_to_column(res_competingvssingle_evolved_fig, "GID")


#write_csv2(res_competingvssingle_evolved_fig, "all_results_alt_evolved.csv") #summarized results

is.de <- decideTestsDGE(res_competingvssingle_evolved, lfc=1, adjust.method = "fdr")
summary(is.de)

#1*cyanoboth -0.5*cyanopro -0.5*cyanosyn
#Down                                       385
#NotSig                                    2705
#Up                                         273

out_alt_comp_single_evolved <- topTags(res_competingvssingle_evolved, n=Inf, adjust.method="BH")
keep <- out_alt_comp_single_evolved$table$FDR <= 0.05 & abs(out_alt_comp_single_evolved$table$logFC) >= 1
sig_alt_comp_single_evolved <- as.data.frame(out_alt_comp_single_evolved[keep,])

sig_alt_comp_single_evolved
sig_alt_comp_single_evolved$genes <- mapIds(org.AspEZ55.eg.db, rownames(sig_alt_comp_single_evolved),
                                    keytype = "GID", column = "PRODUCT")

sig_alt_comp_single_up_evolved <- sig_alt_comp_single_evolved %>% filter(logFC > 1) #273
dim(sig_alt_comp_single_up_evolved)
view(sig_alt_comp_single_up_evolved)

sig_alt_comp_single_down_evolved <- sig_alt_comp_single_evolved %>% filter(logFC < 1) # 385
dim(sig_alt_comp_single_down_evolved)
view(sig_alt_comp_single_down_evolved)


#genes that are DGE in competing compared to just pro
competingvssingle_pro_evolved <- makeContrasts(cyanoboth-cyanopro, levels=design_alt_1)
res_competingvssingle_pro_evolved <- glmQLFTest(fit, contrast=competingvssingle_pro_evolved)


res_competingvssingle_pro_evolved$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle_pro_evolved),
                                            keytype = "GID", column = "PRODUCT")#adding products again

#writing results for alt pro ancestral 

out_alt_comp_single_pro_evolved <- topTags(res_competingvssingle_pro_evolved, n=Inf, adjust.method="BH")

res_competingvssingle_pro_evolved_fig <- as.data.frame(out_alt_comp_single_pro_evolved$table)

res_competingvssingle_pro_evolved_fig$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle_pro_evolved_fig),
                                            keytype = "GID", column = "PRODUCT")#adding products again


res_competingvssingle_pro_evolved_fig <- tibble::rownames_to_column(res_competingvssingle_pro_evolved_fig, "GID")


#write_csv2(res_competingvssingle_pro_evolved_fig, "all_results_alt_pro_evolved.csv") #summarized results

is.de <- decideTestsDGE(res_competingvssingle_pro_evolved, lfc=1, adjust.method = "fdr")
summary(is.de)

#1*cyanoboth -1*cyanopro
#Down                       451
#NotSig                    2598
#Up                         314

out_alt_comp_single_pro_evolved <- topTags(res_competingvssingle_pro_evolved, n=Inf, adjust.method="BH")
keep <- out_alt_comp_single_pro_evolved$table$FDR <= 0.05 & abs(out_alt_comp_single_pro_evolved$table$logFC) >= 1
sig_alt_comp_single_pro_evolved <- as.data.frame(out_alt_comp_single_pro_evolved[keep,])

sig_alt_comp_single_pro_evolved$genes <- mapIds(org.AspEZ55.eg.db, rownames(sig_alt_comp_single_pro_evolved),
                                        keytype = "GID", column = "PRODUCT")
head(sig_alt_comp_single_pro_evolved)

sig_alt_comp_single_pro_up_evolved <- sig_alt_comp_single_pro_evolved %>% filter(logFC > 1) #314
dim(sig_alt_comp_single_pro_up_evolved)
view(sig_alt_comp_single_pro_up_evolved)

sig_alt_comp_single_pro_down_evolved <- sig_alt_comp_single_pro_evolved %>% filter(logFC < 1) # 451
dim(sig_alt_comp_single_pro_down_evolved)
view(sig_alt_comp_single_pro_down_evolved)

#genes that are DGE in competing compared to just syn

competingvssingle_syn_evolved <- makeContrasts(cyanoboth-cyanosyn, levels=design_alt_1)
res_competingvssingle_syn_evolved <- glmQLFTest(fit, contrast=competingvssingle_syn_evolved)


res_competingvssingle_syn_evolved$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle_syn_evolved),
                                            keytype = "GID", column = "PRODUCT")#adding products again

#writing results for alt syn ancestral 

out_alt_comp_single_syn_evolved <- topTags(res_competingvssingle_syn_evolved, n=Inf, adjust.method="BH")

res_competingvssingle_syn_evolved_fig <- as.data.frame(out_alt_comp_single_syn_evolved$table)

res_competingvssingle_syn_evolved_fig$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle_syn_evolved_fig),
                                            keytype = "GID", column = "PRODUCT")#adding products again


res_competingvssingle_syn_evolved_fig <- tibble::rownames_to_column(res_competingvssingle_syn_evolved_fig, "GID")

#write_csv2(res_competingvssingle_syn_evolved_fig, "all_results_alt_syn_evolved.csv") #summarized results

is.de <- decideTestsDGE(res_competingvssingle_syn_evolved, lfc=1, adjust.method = "fdr")
summary(is.de)

#1*cyanoboth -1*cyanosyn
#Down                       338
#NotSig                    2759
#Up                         266

out_alt_comp_single_syn_evolved <- topTags(res_competingvssingle_syn_evolved, n=Inf, adjust.method="BH")
keep <- out_alt_comp_single_syn_evolved$table$FDR <= 0.05 & abs(out_alt_comp_single_syn_evolved$table$logFC) >= 1
sig_alt_comp_single_syn_evolved <- as.data.frame(out_alt_comp_single_syn_evolved[keep,])

sig_alt_comp_single_syn_evolved$genes <- mapIds(org.AspEZ55.eg.db, rownames(sig_alt_comp_single_syn_evolved),
                                        keytype = "GID", column = "PRODUCT")
head(sig_alt_comp_single_syn_evolved)

sig_alt_comp_single_syn_up_evolved <- sig_alt_comp_single_syn_evolved %>% filter(logFC > 1) #266
dim(sig_alt_comp_single_syn_up_evolved)
view(sig_alt_comp_single_syn_up_evolved)

sig_alt_comp_single_syn_down_evolved <- sig_alt_comp_single_syn_evolved %>% filter(logFC < 1) # 338
dim(sig_alt_comp_single_syn_down_evolved)
view(sig_alt_comp_single_syn_down_evolved)

#plotting ORA results
library(clusterProfiler)

library(tidyverse)
KO_info <- read_csv2("KO_EZ55.csv")
head(KO_info)
str(KO_info)

#############################for overall competing - single#############


#adding GID to df
GID <- rownames(sig_alt_comp_single_evolved)
rownames(sig_alt_comp_single_evolved) <- NULL
sig_alt_comp_single_evolved <- cbind(GID,sig_alt_comp_single_evolved)
head(sig_alt_comp_single_evolved)

#write_csv2(sig_alt_comp_single_evolved, "DGE_genes_Alt_comp_vs_single_EVOLVED.csv") #summarized results

#importing the DGE table

sig_alt_comp_single_evolved<- read_csv2('DGE_genes_Alt_comp_vs_single_EVOLVED.csv') #upload targets file #samples info
head(sig_alt_comp_single_evolved)
dim(sig_alt_comp_single_evolved)#658 ok

sig_alt_comp_single_kos_evolved <- inner_join(sig_alt_comp_single_evolved, KO_info, by=("GID")) %>% select(GID, KO)%>%
  pull(KO) %>% na.exclude() #1
head(sig_alt_comp_single_kos_evolved)

sig_alt_comp_single_kos_evolved_kegg <- enrichKEGG(gene = sig_alt_comp_single_kos_evolved, organism = 'ko',  pvalueCutoff = 1,
                                      pAdjustMethod = "BH", minGSSize = 1, qvalueCutoff=1, keyType = "kegg")


sig_alt_comp_single_kos_evolved_kegg <- as.data.frame(sig_alt_comp_single_kos_evolved_kegg)


#write_csv2(sig_alt_comp_single_kos_evolved_kegg, "sig_alt_comp_single_kos_EVOLVED.csv") #summarized results

#importing the ORA table
sig_alt_comp_single_kos_evolved_kegg<- read_excel(path='sig_alt_comp_single_kos_EVOLVED.xlsx')




############################for competing against pro only###############

#adding GID to df
GID <- rownames(sig_alt_comp_single_pro_evolved)
rownames(sig_alt_comp_single_pro_evolved) <- NULL
sig_alt_comp_single_pro_evolved <- cbind(GID,sig_alt_comp_single_pro_evolved)
head(sig_alt_comp_single_pro_evolved)

#write_csv2(sig_alt_comp_single_pro_evolved, "DGE_genes_Alt_comp_vs_single_pro_EVOLVED.csv") #summarized results

sig_alt_comp_single_pro_evolved<- read_csv2('DGE_genes_Alt_comp_vs_single_pro_EVOLVED.csv') #upload targets file #samples info
dim(sig_alt_comp_single_pro_evolved)#765 OK

sig_alt_comp_single_pro_kos_evolved <- inner_join(sig_alt_comp_single_pro_evolved, KO_info, by=("GID")) %>% select(GID, KO)%>%
  pull(KO) %>% na.exclude() #1
view(sig_alt_comp_single_pro_kos)


sig_alt_comp_single_pro_kos_evolved_kegg <- enrichKEGG(gene = sig_alt_comp_single_pro_kos_evolved, organism = 'ko',  pvalueCutoff = 1,
                                          pAdjustMethod = "BH", minGSSize = 1, qvalueCutoff=1, keyType = "kegg")


sig_alt_comp_single_pro_kos_evolved_kegg <- as.data.frame(sig_alt_comp_single_pro_kos_evolved_kegg)

#write_csv2(sig_alt_comp_single_pro_kos_evolved_kegg, "sig_alt_comp_single_pro_kos_EVOLVED.csv") #summarized results

#importing the ORA table
sig_alt_comp_single_pro_kos_evolved_kegg<- read_csv('sig_alt_comp_single_pro_kos_EVOLVED.csv') 
head(sig_alt_comp_single_pro_kos_evolved_kegg)


##################################for competing against syn only####################

#adding GID to df
GID <- rownames(sig_alt_comp_single_syn_evolved)
rownames(sig_alt_comp_single_syn_evolved) <- NULL
sig_alt_comp_single_syn_evolved <- cbind(GID,sig_alt_comp_single_syn_evolved)
head(sig_alt_comp_single_syn_evolved)

#write_csv2(sig_alt_comp_single_syn_evolved, "DGE_genes_Alt_comp_vs_single_syn_EVOLVED.csv") #summarized results

#uploading sig list
sig_alt_comp_single_syn_evolved<- read_csv2('DGE_genes_Alt_comp_vs_single_syn_EVOLVED.csv') 
head(sig_alt_comp_single_syn_evolved)
dim(sig_alt_comp_single_syn_evolved) #604 ok

sig_alt_comp_single_syn_kos_evolved <- inner_join(sig_alt_comp_single_syn_evolved, KO_info, by=("GID")) %>% select(GID, KO)%>%
  pull(KO) %>% na.exclude() #1
view(sig_alt_comp_single_syn_kos)

sig_alt_comp_single_syn_kos_evolved_kegg <- enrichKEGG(gene = sig_alt_comp_single_syn_kos_evolved, organism = 'ko',  pvalueCutoff = 1,
                                          pAdjustMethod = "BH", minGSSize = 1, qvalueCutoff=1, keyType = "kegg")


sig_alt_comp_single_syn_kos_evolved_kegg<- as.data.frame(sig_alt_comp_single_syn_kos_evolved_kegg)

#write_csv2(sig_alt_comp_single_syn_kos_evolved_kegg, "sig_alt_comp_single_syn_kos_EVOLVED.csv") #summarized results

#importing the ORA table
sig_alt_comp_single_syn_kos_evolved_kegg<- read_csv('sig_alt_comp_single_syn_kos_EVOLVED.csv') 
head(sig_alt_comp_single_syn_kos_evolved_kegg)


