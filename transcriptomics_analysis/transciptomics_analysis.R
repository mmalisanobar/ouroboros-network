load('Pro_ancestral_final.Rdata') #Pro data #2 way #3way
#loading the initial required packages
library(edgeR)
library(tidyverse)
library(org.Pmarinus9312.eg.db)

######################DGE ANALYSIS FOR PRO#################################################

#install.packages("baySeq_2.35.2.tar.gz", repos=NULL, type="source")
#library(baySeq)

#if (!requireNamespace("devtools",quietly=TRUE))
  #install.packages("devtools")

#library(devtools)
#install_github("pmoulos/metaseqR2")
#library(metaseqR2)
#BiocManager::install("metaseqR2") 

#The alignment of reads to the reference genome was performed with STAR. 
#Some of the options to STAR differ from the standard value to allow the alignment 
#of short reads with only few mismatches 
#(outFilterScoreMinOverLread 0.2, –outFilterMatchNminOverLread 0.2, outFilterMismatchNoverLmax 0.1).


#We used the same parameters to the new and old sequences. For the old sequences, I used
#the files originaed from cultures which were grown at 400ppm 

#featuresCounts was runned with  strandSpecific = 2 (reverse stranded). Most of the reads on
#the new data come from reverse strand. If run unstranded old data had the double of reads (paired reads).
#When running only reverse strand both batches had similar % of mapped reads to the reference genome from bam files
#So it worked!

#By the end of the alignment I had 11 BAM files. 5 from competing cultures and 6 from old single cultures
#install.packages("org.Pmarinus9312.eg.db", repos=NULL, type="source")

head(y$counts)
head(y$samples)

targets<- read_csv2('targets_pro.csv') #upload targets file #samples info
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

#install.packages("htmltools")
#install.packages('xfun', repos = 'https://yihui.r-universe.dev')
library(metaseqR2)
#The library sizes were dramatically different. So we had to do some kind of normalization
#to account for it. Otherwise all genes would be differently downregulated. We did it
#with metaseqR2

#This function downsamples the library sizes of a read counts table to the lowest 
#library size, according to the methdology used in (Soneson and Delorenzi, BMC Bioinformatics, 2013).


counts_pro <- dge$counts #dge counts
head(counts_pro)

counts_down_pro <- downsampleCounts(counts_pro)
head(counts_down_pro)
?downsampleCounts

y<- DGEList(counts_down_pro) #converting to DESEq object again
y

#setting condition
condition <- targets$condition #setting conditions for design

design <- model.matrix(~0+ condition) #making design
design
keep <- filterByExpr(y,design) #default edgeR #Determine which genes have sufficiently large counts to be retained in a statistical analysis.
table(keep) #
#FALSE  TRUE 
#1658   331


y <- y[keep, , keep.lib.sizes=FALSE]
y
y <- calcNormFactors(y, method="TMM")
y
y <- estimateGLMCommonDisp(y,design)
y <- estimateGLMTrendedDisp(y,design)
y <- estimateGLMTagwiseDisp(y,design)
plotBCV(y)


#Fit a quasi-likelihood negative binomial generalized log-linear model to 
#count data. Conduct genewise statistical tests for a given coefficient or contrast
#takes cares of dispersion errors of our model which could cause false positives or negatives

fit <- glmQLFit(y, design, robust=TRUE)
#install.packages("statmod")
library(statmod)
?glmQLFit

head(fit$coefficients)
plotQLDisp(fit)
summary(fit$df.prior)

design
#glmQLFTest
design
competingvssingle <- makeContrasts(conditioncompeting-conditionsingle, levels=design)
res <- glmQLFTest(fit, contrast=competingvssingle)
head(res)



res$product <- mapIds(org.Pmarinus9312.eg.db, rownames(res),
                  keytype = "GID", column = "PRODUCT")#adding products again

res

#making DGE figure

out <- topTags(res, n=Inf, adjust.method="BH")
res_pro_fig <- as.data.frame(out$table)

res_pro_fig$product <- mapIds(org.Pmarinus9312.eg.db, rownames(res_pro_fig),
                      keytype = "GID", column = "PRODUCT")#adding products again

res_pro_fig <- tibble::rownames_to_column(res_pro_fig, "GID")


write.csv2(res_pro_fig, "all_results_pro_ancestral.csv")


?glmQLFTest
is.de <- decideTestsDGE(res, lfc=1, adjust.method = "fdr")
?decideTestsDGE
summary(is.de)

#1*conditioncompeting -1*conditionsingle
#Down                                        88
#NotSig                                     174
#Up                                          93

plotMD(res, status=is.de)


?topTags
out <- topTags(res, n=Inf, adjust.method="BH")
keep <- out$table$FDR <= 0.05 & abs(out$table$logFC) >= 1
sig <- as.data.frame(out[keep,])
head(sig)

head(sig)
sig$genes <- mapIds(org.Pmarinus9312.eg.db, rownames(sig),
                    keytype = "GID", column = "PRODUCT")

#adding GID to df
#GID <- rownames(sig)
#rownames(sig) <- NULL
#sig <- cbind(GID,sig)
#head(sig)

#do not run
#write.csv2(sig, "DGE_genes_pro_competing_vs_single.csv")
#sig <- read_csv2('DGE_genes_pro_competing_vs_single.csv') #upload targets file #samples info
#head(sig)

#sig_up <- sig %>% filter(logFC > 1) #93
#dim(sig_up)
#view(sig_up)

#sig_down <- sig %>% filter(logFC < 1) # 88
#dim(sig_down)
#view(sig_down)


#plotting ORA results
BiocManager::install("clusterProfiler")
library(clusterProfiler)


sig_list_pro <- rownames(sig)
sig_list_pro

set.seed(1234) 
sig_pro_ora <- enrichKEGG(gene = sig_list_pro , organism = 'pmi',  pvalueCutoff = 1,
                     pAdjustMethod = "BH", minGSSize = 1, qvalueCutoff=1, 
                     keyType = "kegg")
head(sig_pro_ora)

sig_pro_ora <- as.data.frame(sig_pro_ora)
view(sig_pro_ora)

write.csv2(sig_pro_ora, "sig_pro_ancestral.csv")#summarized results
sig_pro_ora_df <- read_csv2('sig_pro_ancestral.csv') 
sig_pro_ora

#analysis of DGE in each pathway was conducted and can br provided upon request

###################################DGEanalysis for CC9311######################################

load('Syn_ancestral_final.Rdata')

#install.packages("org.Ssp.CC9311.eg.db", repos=NULL, type="source")
library(org.Ssp.CC9311.eg.db)

head(y$counts)
head(y$samples)

targets_syn<- read_csv2('targets_syn.csv') #upload targets file #samples info
head(targets_syn)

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
condition
design_syn <- model.matrix(~0+ condition) #making design
design_syn
keep <- filterByExpr(y,design_syn) #default edgeR #Determine which genes have sufficiently large counts to be retained in a statistical analysis.
table(keep) #
#FALSE  TRUE 
#1075  1861

y <- y[keep, , keep.lib.sizes=FALSE]
y
y <- calcNormFactors(y, method="TMM")
y
y <- estimateGLMCommonDisp(y,design_syn)
y <- estimateGLMTrendedDisp(y,design_syn)
y <- estimateGLMTagwiseDisp(y,design_syn)
plotBCV(y)


#Fit a quasi-likelihood negative binomial generalized log-linear model to 
#count data. Conduct genewise statistical tests for a given coefficient or contrast
#takes cares of dispersion errors of our model which could cause false positives or negatives

fit_syn <- glmQLFit(y, design_syn, robust=TRUE)
#install.packages("statmod")
library(statmod)
?glmQLFit

head(fit$coefficients)
plotQLDisp(fit)
summary(fit$df.prior)


#glmQLFTest
design_syn
competingvssingle_syn <- makeContrasts(conditioncompeting-conditionsingle, levels=design_syn)
res_syn <- glmQLFTest(fit_syn, contrast=competingvssingle_syn)
head(res_syn)


res_syn$product <- mapIds(org.Ssp.CC9311.eg.db, rownames(res_syn),
                      keytype = "GID", column = "GENEPRODUCT")#adding products again

res_syn

#writing table for res_syn

out_syn <- topTags(res_syn, n=Inf, adjust.method="BH")

res_syn_fig <- as.data.frame(out_syn$table)

res_syn_fig$product <- mapIds(org.Ssp.CC9311.eg.db, rownames(res_syn_fig),
                          keytype = "GID", column = "GENEPRODUCT")#adding products again

res_syn_fig <- tibble::rownames_to_column(res_syn_fig, "GID")


#write_csv2(res_syn_fig, "all_results_syn_ancestral.csv") #summarized results


is.de_syn <- decideTestsDGE(res_syn, lfc=1, adjust.method = "fdr")
summary(is.de_syn)

#1*conditioncompeting -1*conditionsingle
#Down                                       323
#NotSig                                    1190
#Up                                         348

plotMD(res_syn, status=is.de_syn)


?topTags
out_syn <- topTags(res_syn, n=Inf, adjust.method="BH")
view(out_syn)
keep <- out_syn$table$FDR <= 0.05 & abs(out_syn$table$logFC) >= 1
sig_syn <- as.data.frame(out_syn[keep,])

sig_syn
sig_syn$genes <- mapIds(org.Ssp.CC9311.eg.db, rownames(sig_syn),
                    keytype = "GID", column = "GENEPRODUCT")

#adding GID to df
#GID <- rownames(sig_syn)
#rownames(sig_syn) <- NULL
#sig_syn <- cbind(GID,sig_syn)
#head(sig_syn)


#do not run
#write_csv2(sig_syn, "DGE_genes_syn_competing_vs_single.csv") #summarized result
#sig_syn <- read_csv2('DGE_genes_syn_competing_vs_single.csv') #upload targets file #samples info
#head(sig_syn)

#sig_up_syn <- sig_syn %>% filter(logFC > 1) #348
#dim(sig_up_syn)
#view(sig_up_syn)


#sig_down_syn <- sig_syn %>% filter(logFC < 1) # 323
#dim(sig_down_syn)
#view(sig_down_syn)


#plotting ORA results
library(clusterProfiler)

sig_list_syn <- rownames(sig_syn)
sig_list_syn

sig_syn_ora <- enrichKEGG(gene = sig_list_syn, organism = 'syg',  pvalueCutoff = 1,
                      pAdjustMethod = "BH", minGSSize = 1, qvalueCutoff=1, keyType = "kegg")
head(sig_syn)

sig_syn_ora <- as.data.frame(sig_syn_ora)
view(sig_syn_ora)

#write_csv2(sig_syn_ora, "sig_syn_ancestral.csv") #summarized results
sig_syn_ora <- read_csv2("sig_syn_ancestral.csv") 

#analysis of DGE in each pathway was conducted and can br provided upon request

################################DGE analysis Alteromonas#####################################

load('Alt_ancestral_final.Rdata')

#install.packages("org.AspEZ55.eg.db", repos=NULL, type="source")
library("org.AspEZ55.eg.db")

head(y$counts)
y$samples

targets_alt<- read_csv2('targets_alt.csv') #upload targets file #samples info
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
view(targets_alt)
condition <- targets_alt$condition #setting conditions for design
cyano <- targets_alt$cyano #setting conditions for design

design <- model.matrix(~0+ cyano) #making design
design
keep <- filterByExpr(y,design) #default edgeR #Determine which genes have sufficiently large counts to be retained in a statistical analysis.
table(keep) #
#FALSE  TRUE 
#524  3860

y <- y[keep, , keep.lib.sizes=FALSE]
y
y <- calcNormFactors(y, method="TMM")
y
y <- estimateGLMCommonDisp(y,design)
y <- estimateGLMTrendedDisp(y,design)
y <- estimateGLMTagwiseDisp(y,design)
plotBCV(y)

fit <- glmQLFit(y, design, robust=TRUE)
#install.packages("statmod")
library(statmod)
?glmQLFit

head(fit$coefficients)
plotQLDisp(fit)
summary(fit$df.prior)

design

#genes which are DGE in competing comparing to single
#glmQLFTest
design
competingvssingle <- makeContrasts(cyanoboth- (cyanopro+cyanosyn)/2, levels=design)
res_competingvssingle <- glmQLFTest(fit, contrast=competingvssingle)
head(res_competingvssingle)


res_competingvssingle$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle),
                      keytype = "GID", column = "PRODUCT")#adding products again

#writing results for alt all ancestral 

out_alt_comp_single <- topTags(res_competingvssingle, n=Inf, adjust.method="BH")

res_competingvssingle_fig <- as.data.frame(out_alt_comp_single$table)

res_competingvssingle_fig$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle_fig),
                                        keytype = "GID", column = "PRODUCT")#adding products again

res_competingvssingle_fig <- tibble::rownames_to_column(res_competingvssingle_fig, "GID")


#write_csv2(res_competingvssingle_fig, "all_results_alt_ancestral.csv") #summarized results

is.de <- decideTestsDGE(res_competingvssingle, lfc=1, adjust.method = "fdr")
summary(is.de)

#-1*cyanoboth 0.5*cyanopro 0.5*cyanosyn
#Down                                      534
#NotSig                                   2777
#Up                                        549

out_alt_comp_single <- topTags(res_competingvssingle, n=Inf, adjust.method="BH")
keep <- out_alt_comp_single$table$FDR <= 0.05 & abs(out_alt_comp_single$table$logFC) >= 1
sig_alt_comp_single <- as.data.frame(out_alt_comp_single[keep,])

sig_alt_comp_single
sig_alt_comp_single$genes <- mapIds(org.AspEZ55.eg.db, rownames(sig_alt_comp_single),
                    keytype = "GID", column = "PRODUCT")

sig_alt_comp_single_up <- sig_alt_comp_single %>% filter(logFC > 1) #549
dim(sig_alt_comp_single_up)

sig_alt_comp_single_down <- sig_alt_comp_single %>% filter(logFC < 1) # 534
dim(sig_alt_comp_single_down )
dim(sig_alt_comp_single_down)

#genes that are DGE in competing compared to just pro
competingvssingle_pro <- makeContrasts(cyanoboth-cyanopro, levels=design)
res_competingvssingle_pro <- glmQLFTest(fit, contrast=competingvssingle_pro)


res_competingvssingle_pro$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle_pro),
                                        keytype = "GID", column = "PRODUCT")#adding products again


#writing results for alt pro ancestral 

out_alt_comp_single_pro <- topTags(res_competingvssingle_pro, n=Inf, adjust.method="BH")

res_competingvssingle_pro_fig <- as.data.frame(out_alt_comp_single_pro$table)

res_competingvssingle_pro_fig$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle_pro_fig),
                                            keytype = "GID", column = "PRODUCT")#adding products again


res_competingvssingle_pro_fig <- tibble::rownames_to_column(res_competingvssingle_pro_fig, "GID")


#write_csv2(res_competingvssingle_pro_fig, "all_results_alt_pro_ancestral.csv") #summarized results

is.de <- decideTestsDGE(res_competingvssingle_pro, lfc=1, adjust.method = "fdr")
summary(is.de)

plotMD(res_competingvssingle_pro, status=is.de)


#1*cyanoboth -1*cyanopro
#Down                       780
#NotSig                    2363
#Up                         717

out_alt_comp_single_pro <- topTags(res_competingvssingle_pro, n=Inf, adjust.method="BH")
keep <- out_alt_comp_single_pro$table$FDR <= 0.05 & abs(out_alt_comp_single_pro$table$logFC) >= 1
sig_alt_comp_single_pro <- as.data.frame(out_alt_comp_single_pro[keep,])

sig_alt_comp_single_pro$genes <- mapIds(org.AspEZ55.eg.db, rownames(sig_alt_comp_single_pro),
                                    keytype = "GID", column = "PRODUCT")
head(sig_alt_comp_single_pro)

sig_alt_comp_single_pro_up <- sig_alt_comp_single_pro %>% filter(logFC > 1) #717
dim(sig_alt_comp_single_pro_up)

sig_alt_comp_single_pro_down <- sig_alt_comp_single_pro %>% filter(logFC < 1) # 780
dim(sig_alt_comp_single_pro_down )



#genes that are DGE in competing compared to just syn

competingvssingle_syn <- makeContrasts(cyanoboth-cyanosyn, levels=design)
res_competingvssingle_syn <- glmQLFTest(fit, contrast=competingvssingle_syn)


res_competingvssingle_syn$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle_syn),
                                            keytype = "GID", column = "PRODUCT")#adding products again

#writing results for alt syn ancestral

out_alt_comp_single_syn <- topTags(res_competingvssingle_syn, n=Inf, adjust.method="BH")

res_competingvssingle_syn_fig <- as.data.frame(out_alt_comp_single_syn$table)

res_competingvssingle_syn_fig$product <- mapIds(org.AspEZ55.eg.db, rownames(res_competingvssingle_syn_fig),
                                            keytype = "GID", column = "PRODUCT")#adding products again


res_competingvssingle_syn_fig  <- tibble::rownames_to_column(res_competingvssingle_syn_fig, "GID")

#write_csv2(res_competingvssingle_syn_fig, "all_results_alt_syn_ancestral.csv") #summarized results


is.de <- decideTestsDGE(res_competingvssingle_syn, lfc=1, adjust.method = "fdr")
summary(is.de)

#1*cyanoboth -1*cyanosyn
#Down                       449
#NotSig                    2840
#Up                         571

plotMD(res_competingvssingle_syn, status=is.de)

out_alt_comp_single_syn <- topTags(res_competingvssingle_syn, n=Inf, adjust.method="BH")
keep <- out_alt_comp_single_syn$table$FDR <= 0.05 & abs(out_alt_comp_single_syn$table$logFC) >= 1
sig_alt_comp_single_syn <- as.data.frame(out_alt_comp_single_syn[keep,])

sig_alt_comp_single_syn$genes <- mapIds(org.AspEZ55.eg.db, rownames(sig_alt_comp_single_syn),
                                        keytype = "GID", column = "PRODUCT")
head(sig_alt_comp_single_syn)

sig_alt_comp_single_syn_up <- sig_alt_comp_single_syn %>% filter(logFC > 1) #571
dim(sig_alt_comp_single_syn_up)
view(sig_alt_comp_single_syn_up)

sig_alt_comp_single_syn_down <- sig_alt_comp_single_syn %>% filter(logFC < 1) # 449
dim(sig_alt_comp_single_syn_down )


#plotting ORA results
library(clusterProfiler)

library(tidyverse)
KO_info <- read_csv2("KO_EZ55.csv")
head(KO_info)
str(KO_info)

############################# ora for overall competing - single#############


#adding GID to df
GID <- rownames(sig_alt_comp_single)
rownames(sig_alt_comp_single) <- NULL
sig_alt_comp_single <- cbind(GID,sig_alt_comp_single)
head(sig_alt_comp_single)

#write_csv2(sig_alt_comp_single, "DGE_genes_Alt_comp_vs_single.csv") #summarized results

#importing the DGE table
#do not run
#sig_alt_comp_single<- read_csv('DGE_genes_Alt_comp_vs_single.csv') #upload targets file #samples info
#head(sig_alt_comp_single)

sig_alt_comp_single_kos <- inner_join(sig_alt_comp_single, KO_info, by=("GID")) %>% select(GID, KO)%>%
  pull(KO) %>% na.exclude() #1
head(sig_alt_comp_single_kos)

sig_alt_comp_single_kos <- enrichKEGG(gene = sig_alt_comp_single_kos, organism = 'ko',  pvalueCutoff = 1,
                      pAdjustMethod = "BH", minGSSize = 1, qvalueCutoff=1, keyType = "kegg")


sig_alt_comp_single_kos <- as.data.frame(sig_alt_comp_single_kos)
dim(sig_alt_comp_single_kos)

#write_csv2(sig_alt_comp_single_kos, "sig_alt_comp_single_kos.csv") #summarized results

#importing the ORA table
sig_alt_comp_single_kos<- read_csv('sig_alt_comp_single_kos.csv')


#analysis of DGE in each pathway was conducted and can be provided upon request

############################for competing against pro only###############


head(sig_alt_comp_single_pro)

#adding GID to df
GID <- rownames(sig_alt_comp_single_pro)
rownames(sig_alt_comp_single_pro) <- NULL
sig_alt_comp_single_pro <- cbind(GID,sig_alt_comp_single_pro)
head(sig_alt_comp_single_pro)

#do not run
#write_csv2(sig_alt_comp_single_pro, "DGE_genes_Alt_comp_vs_single_pro.csv") #summarized results

#sig_alt_comp_single_pro<- read_csv('DGE_genes_Alt_comp_vs_single_pro.csv') #upload targets file #samples info
#dim(sig_alt_comp_single_pro)

sig_alt_comp_single_pro_kos <- inner_join(sig_alt_comp_single_pro, KO_info, by=("GID")) %>% select(GID, KO)%>%
  pull(KO) %>% na.exclude() #1
view(sig_alt_comp_single_pro_kos)


sig_alt_comp_single_pro_kos <- enrichKEGG(gene = sig_alt_comp_single_pro_kos, organism = 'ko',  pvalueCutoff = 1,
                                      pAdjustMethod = "BH", minGSSize = 1, qvalueCutoff=1, keyType = "kegg")


sig_alt_comp_single_pro_kos <- as.data.frame(sig_alt_comp_single_pro_kos)

#write_csv2(sig_alt_comp_single_pro_kos, "sig_alt_comp_single_pro_kos.csv") #summarized results

#importing the ORA table
sig_alt_comp_single_pro_kos<- read_csv('sig_alt_comp_single_pro_kos.csv') 
head(sig_alt_comp_single_pro_kos)


#analysis of DGE in each pathway was conducted and can be provided upon request

##################################for competing against syn only####################

#adding GID to df
GID <- rownames(sig_alt_comp_single_syn)
rownames(sig_alt_comp_single_syn) <- NULL
sig_alt_comp_single_syn <- cbind(GID,sig_alt_comp_single_syn)
head(sig_alt_comp_single_syn)

#write_csv2(sig_alt_comp_single_syn, "DGE_genes_Alt_comp_vs_single_syn.csv") #summarized results

#do not run
#sig_alt_comp_single_syn<- read_csv(path='DGE_genes_Alt_comp_vs_single_syn.csv') 
#head(sig_alt_comp_single_syn)

sig_alt_comp_single_syn_kos <- inner_join(sig_alt_comp_single_syn, KO_info, by=("GID")) %>% select(GID, KO)%>%
  pull(KO) %>% na.exclude() #1
view(sig_alt_comp_single_syn_kos)

sig_alt_comp_single_syn_kos <- enrichKEGG(gene = sig_alt_comp_single_syn_kos, organism = 'ko',  pvalueCutoff = 1,
                                          pAdjustMethod = "BH", minGSSize = 1, qvalueCutoff=1, keyType = "kegg")


sig_alt_comp_single_syn_kos <- as.data.frame(sig_alt_comp_single_syn_kos)

#write_csv2(sig_alt_comp_single_syn_kos, "sig_alt_comp_single_syn_kos.csv") #summarized results

#importing the ORA table
sig_alt_comp_single_syn_kos<- read_csv('sig_alt_comp_single_syn_kos.csv') 
head(sig_alt_comp_single_syn_kos)


#analysis of DGE in each pathway was conducted and can be provided upon request
