[README.txt](https://github.com/user-attachments/files/36028757/README.txt)
The data in this repository includes all the information needed to replicate our findings, and is subdivided in three folders:
growth_data_analysis, transcriptomics_analysis and complementary_experiments. All dataframes are provided as .csv files.

The growth_data_analysis folder is further subdivided into three folders:

2Way: Contains R code files for the analysis of 2-way co-cultures as well as the Fv/Fm analyses that were performed on those cultures. The file "Universal_data_single.csv" contains the growth curve data, with the following columns:

Strain: which cyanobacterial strain was included in the culture. All cultures were co-cultures of the heterotrophic bacterium Alteromonas with one cyanobacterial strain.
Replicate: designation from our in-house culture collection for the biological replicate strain used
Transfer: Each culture was transferred multiple times into fresh media; this number allows subsequent transfers of the same biological replicate to be connected.
P_N_ratio: Which phosphate level was used, either regular, low, or high (16:1, 160:1, or 1.6:1 N:P)
phosphate_um: actual concentration of phosphate in micromol L^-1
light_condition: which light level was used, either regular, low, or high (88, 11, or 127 micromol photons m^-2 ^-s)
light_um: actual light level used
temperature_celsius and temperature_kelvin: temperature treatments used
status: whether the strain was a stock strain (ancestral) or was a mutant population collected after 500 generations of continuous culture evolution at either 400 ppm (evolved_ambient) or 800 ppm (evolved_elevate) pCO2.
malthusian: calculated malthusian growth rate m for the culture, obtained using the entire duration of the transfer with the equation m = ln(Nt/N0)/t, where Nt and N0 are the final and initial cell counts and t is the time between inoculation and transfer
exponential: calculated exponential growth rate mu for the culture, obtained from at least 3 points during logarithmic growth, representing the linear regression of cell count vs. time
R_squared: the goodness-of-fit of the regression used to calculate the exponential growth rate
alt: Alteromonas cell count obtained by flow cytometry immediately prior to transfer
fv_fm: Fv/Fm photosynthetic efficiency calculated from a single-turnover flash series immediately prior to transfer
fmd_fo_fmd: Fv/Fm photosynthetic efficiency determined from a longer multiple-turnover flash series immediately prior to transfer

3Way: Contains R code files for the analysis of 3-way co-cultures. The file "Universal_data_competing_filled.csv" contains the growth curve data, with the following columns:

pair_pro_syn: designation from our in-house culture collection for the biological replicate strains of Prochlorococcus and Parasynechococcus used
Transfer: Each culture was transferred multiple times into fresh media; this number allows subsequent transfers of the same biological replicate to be connected. In some cases a second value is included after an underscore; in these cases, the culture was split into multiple replicate tubes at transfer in order to generate sufficient biomass for RNA extraction.
P_N_ratio: Which phosphate level was used, either regular, low, or high (16:1, 160:1, or 1.6:1 N:P)
phosphate_um: actual concentration of phosphate in micromol L^-1
light_condition: which light level was used, either regular, low, or high (88, 11, or 127 micromol photons m^-2 ^-s)
light_um: actual light level used
temperature_celsius and temperature_kelvin: temperature treatments used
status: whether the strain was a stock strain (ancestral) or was a mutant population collected after 500 generations of continuous culture evolution at either 400 ppm (evolved_ambient) or 800 ppm (evolved_elevate) pCO2.
frequency_pro: initial frequency of Prochlorococcus relative to Parasynechococcus for the transfer.
malthusian_pro and malthusian_syn: calculated malthusian growth rate m for the indicated cyanobacterium, obtained using the entire duration of the transfer with the equation m = ln(Nt/N0)/t, where Nt and N0 are the final and initial cell counts and t is the time between inoculation and transfer
malthusian_fitness: relative malthusian fitness of Prochlorococcus, calculated as malthusian_pro - malthusian_syn
exp_pro and exp_syn: calculated exponential growth rate mu for the indicated cyanobacterium, obtained from at least 3 points during logarithmic growth, representing the linear regression of cell count vs. time
r_squared_pro and r_squared_syn: the goodness-of-fit of the regression used to calculate the exponential growth rates
exp_fitness: relative exponential fitness of Prochlorococcus, calculated as exp_pro - exp_syn
alt: Alteromonas cell count obtained by flow cytometry immediately prior to transfer

Bacteria: Contains R code files for the analysis of Alteromonas cell densities in the cultures described above. The data is contained in three .csv files which represent different subsets of the total available data, tailored toward particular analyses. Each file, along with its column headings, are described below.

super_table_bacteria_count.csv: this file contains all of the Alteromonas counts from both the 2-way and 3-way cultures.

count: Alteromonas cell count obtained by flow cytometry immediately prior to transfer
condition: Whether the culture was 2-way (single) or 3-way (competing)
partner: which cyanobacterial strain was included in the culture, or "both" for 3-way cultures
P_N_ratio: Which phosphate level was used, either regular, low, or high (16:1, 160:1, or 1.6:1 N:P)
phosphate_um: actual concentration of phosphate in micromol L^-1
light_condition: which light level was used, either regular, low, or high (88, 11, or 127 micromol photons m^-2 ^-s)
light_um: actual light level used
temperature_celsius and temperature_kelvin: temperature treatments used
status: whether the strain was a stock strain (ancestral) or was a mutant population collected after 500 generations of continuous culture evolution at either 400 ppm (evolved_ambient) or 800 ppm (evolved_elevate) pCO2.

The files universal_data_single.csv and universal_data_competing.csv are also included here in order to compare the effects of Fv/Fm and cyanobacterial growth rates on Alteromonas abundance. Their headings are the same as described in the previous sections.


complementary_experiments

This folder contains the data and code for the experiments performed after the transcriptomics analysis: the effect of three-way spent media nutrient limitation on growth, intracellular ROS and DEVDase (caspase-3/7) activity. All .csv files are separated by commas with points as decimal marks. Cell counts were obtained by flow cytometry. In all files, strains 26, 27, 29, 30 and 31 are Prochlorococcus MIT9312 and strains 46, 47, 48, 49 and 50 are Parasynechococcus CC9311 (designations from our in-house culture collection).

new_analysis_nutrient_ros_caspase_new_dfs.R: statistical analysis and figures for the nutrient limitation experiments (electronic supplementary material, figure S8) and for the ROS and DEVDase experiments (Figure 5).

cyano_nutrient_experiment_data_alt_last_day.csv: growth of Prochlorococcus and Parasynechococcus in spent media from three-way cultures, with no addition or amended with nitrogen or phosphorus to fresh PEv concentrations, with the following columns:

strain: cyanobacterial strain used
cyano: pro (Prochlorococcus MIT9312) or syn (Parasynechococcus CC9311)
count: cyanobacterial cell count (cells mL^-1)
treatment: negative (no addition), nitrogen or phosphorous
day: day of the experiment
date: sampling date (month/day/year)
alt: Alteromonas cell count in the same culture (cells mL^-1), measured on the last day of the experiment

alt_nutrient_limitation.csv: growth of Alteromonas alone under the same treatments, with the following columns:

strain: cyanobacterial strain from whose culture the Alteromonas was isolated
count: Alteromonas cell count (cells mL^-1)
treatment: negative (no addition), nitrogen or phosphorous
day: day of the experiment
date: sampling date (month/day/year)

ros_all_merged.csv: intracellular ROS in two-way and three-way cultures, measured with DCFH-DA. Rows from two-way cultures use the columns strain to green_fluores; rows from three-way cultures use the columns pair to green_fluores_syn. Columns that do not apply are NA. The file has the following columns:

strain: cyanobacterial strain used (two-way cultures)
cyano: pro or syn (two-way cultures)
count: cyanobacterial cell count (cells mL^-1)
ros_cells: number of ROS-positive cells
ros_perc: percentage of ROS-positive cells
green_fluores: mean log green fluorescence of DCFH-DA stained cells
coculture: two (two-way) or three (three-way)
day: day of the experiment
date: sampling date (month/day/year)
experiment_type: two_way or three_way
pair: Prochlorococcus and Parasynechococcus strains combined in the three-way culture (pro_syn)
initial_freq: initial Prochlorococcus:Parasynechococcus ratio, 10_1 (10:1) or 1_10 (1:10)
value_pro and value_syn: Prochlorococcus and Parasynechococcus cell counts (cells mL^-1)
frequency_pro: frequency of Prochlorococcus on the sampling day, calculated as value_pro / (value_pro + value_syn)
ros_cells_pro, ros_perc_pro and green_fluores_pro: ros_cells, ros_perc and green_fluores for Prochlorococcus in three-way cultures
ros_cells_syn, ros_perc_syn and green_fluores_syn: the same for Parasynechococcus in three-way cultures

caspase_all_merged.csv: DEVDase (caspase-3/7) activity in two-way and three-way cultures, measured with the Caspase 3/7 Activity kit (AAT Bioquest). Rows from two-way cultures use the columns strain to green_fluores_total; rows from three-way cultures use the columns pair to green_fluores_total_syn. Columns that do not apply are NA. The file has the following columns:

strain: cyanobacterial strain used (two-way cultures)
cyano: pro or syn (two-way cultures)
count: cyanobacterial cell count (cells mL^-1)
caspase_perc: percentage of DEVDase-positive cells
green_fluores_caspase: mean log green fluorescence of DEVDase-positive cells
green_fluores_total: mean log green fluorescence of all cells
coculture: two (two-way) or three (three-way)
day: day of the experiment
date: sampling date (month/day/year)
experiment_type: two_way or three_way
pair: Prochlorococcus and Parasynechococcus strains combined in the three-way culture (pro_syn)
initial_freq: initial Prochlorococcus:Parasynechococcus ratio, 10_1 (10:1) or 1_10 (1:10)
value_pro and value_syn: Prochlorococcus and Parasynechococcus cell counts (cells mL^-1)
frequency_pro: frequency of Prochlorococcus on the sampling day, calculated as value_pro / (value_pro + value_syn)
caspase_perc_pro, green_fluores_caspase_pro and green_fluores_total_pro: caspase_perc, green_fluores_caspase and green_fluores_total for Prochlorococcus in three-way cultures
caspase_perc_syn, green_fluores_caspase_syn and green_fluores_total_syn: the same for Parasynechococcus in three-way cultures


transcriptomics_analysis

This folder contains the scripts and data for the differential gene expression (DGE) and KEGG over-representation (ORA) analyses of Prochlorococcus MIT9312, Parasynechococcus CC9311 and Alteromonas EZ55 in two-way and three-way co-cultures (ancestral and evolved strains). All .csv files are separated by semicolons with commas as decimal marks, except df_kegg_overlap_ancestral_evolved.csv (commas as separators, points as decimal marks).

Reference genomes (.fasta) and annotation files were obtained as described in Barreto Filho et al. (ISME Communications, 2022): MIT9312 (ASM1264v1) and CC9311 (ASM1458v1) from Ensembl Bacteria (https://bacteria.ensembl.org/index.html), and EZ55 from IMG/M (taxon ID 2785510739).

Sequence files are available from NCBI under BioProject PRJNA377729 (SRA accession numbers SRX2619948-SRX2619957, SRX3033334-SRX3033345 and SRX14411251-SRX14411274) and BioProject PRJNA1566735 (BioSample accession numbers SAMN65732222-SAMN65732234).

Scripts

base_code_aligment_STAR.txt: code for read alignment with STAR and read counting with featureCounts. Because this step was run on a Linux server, the resulting count tables are provided as .Rdata files, so the analyses below can be run in RStudio.
transciptomics_analysis.R: DGE (edgeR) and ORA (clusterProfiler) for ancestral cultures.
transcriptomics_analysis_evolved_cultures.R: DGE and ORA for evolved cultures.
DGE_genes_figures.R: logFC vs. logCPM figures (electronic supplementary material, figures S13 and S17). Reads the all_results files.
ORA_genes_figures_new.R: KEGG pathway figures and Venn diagram (figures S14, S18 and S19). Reads the sig, all_results, DGE_genes and KO_EZ55.csv files.
additional_figs.R: figures of selected genes (figures S15, S16, S20 and S21). Reads phosphate_nitrogen_transporters_stress.csv and the evolved all_results_alt_pro and all_results_alt_syn files.
The two analysis scripts produce the all_results, DGE_genes and sig files used by the figure scripts. These files are also provided.

Annotation packages: the folders org.Pmarinus9312.eg.db, org.Ssp.CC9311.eg.db and org.AspEZ55.eg.db are R annotation packages for MIT9312, CC9311 and EZ55, which link gene IDs to gene products (Barreto Filho et al., ISME Communications, 2022). They can be installed with install.packages("folder name", repos = NULL, type = "source").

File names

In the result files below, pro = MIT9312, syn = CC9311 and alt = EZ55. Files with "evolved" or "EVOLVED" in the name are from evolved cultures; the others are from ancestral cultures. For MIT9312 and CC9311, three-way co-cultures were compared with two-way co-cultures. For EZ55, three comparisons were made: three-way vs. the average of both two-way co-cultures (alt, Alt_comp_vs_single), three-way vs. two-way with MIT9312, i.e. the effect of adding CC9311 (alt_pro), and three-way vs. two-way with CC9311, i.e. the effect of adding MIT9312 (alt_syn).

Data files

Pro_ancestral_final.Rdata, Syn_ancestral_final.Rdata, Alt_ancestral_final.Rdata, Pro_evolved_final.Rdata, Syn_evolved_final.Rdata and Alt_evolved_final.Rdata: read counts for each organism. Each file contains the object targets (sample information) and the edgeR DGEList object y, with the following parts:

counts: number of reads per gene (rows, gene IDs) and sample (columns)
samples: group (not used), lib.size (total number of reads per sample) and norm.factors (normalization factors, recalculated in the scripts)
genes: gene information, in the same order as counts

Sample names: A_ = ancestral three-way co-cultures; E_400_ and E_800_ = evolved three-way co-cultures with strains evolved at 400 or 800 ppm pCO2 (E_800_3_3_1 and E_800_3_3_2 are two tubes from the same culture); SS0011, SS0013, SS0015, SS0017, SS0019 and SS0021 = ancestral two-way MIT9312; SRR18272978, SRR18272979, SRR18272980, SRR18272985, SRR18272996 and SRR18272997 = ancestral two-way CC9311 (SRA run numbers), both from our previous studies (Hennon et al. 2018; Barreto Filho et al. 2022); SS0141-SS0152 = evolved two-way CC9311; SS0153-SS0162 = evolved two-way MIT9312. The Alteromonas files include the three-way samples and the samples of both two-way co-cultures (with MIT9312 and with CC9311).

targets_pro.csv, targets_syn.csv, targets_alt.csv, targets_pro_evolved.csv, targets_syn_evolved.csv and targets_alt_evolved.csv: sample information, one row per sample in the same order as the columns of counts in the matching .Rdata file, with the following columns:

file: sample name
condition: single (two-way co-culture) or competing (three-way co-culture)
cyano (Alteromonas files only): cyanobacterium in the culture, pro (MIT9312), syn (CC9311) or both
batch (ancestral files only): sequencing batch
co2 (evolved files only): pCO2 at which the strains were evolved, 400 or 800 ppm

KO_EZ55.csv: KEGG ORTHOLOGY (KO) identifiers for EZ55 genes, needed for the ORA of this organism because it has no KEGG organism code. Obtained from KAAS (https://www.genome.jp/kegg/kaas/). For MIT9312 and CC9311 the KEGG codes are given in the scripts (pmi and syg). The file has the following columns:

GID: EZ55 gene ID
KO: KEGG ORTHOLOGY identifier

all_results files (10 files): DGE results for all genes kept in the analysis, with the following columns:

GID: gene ID
logFC: log2 fold change in three-way relative to two-way co-cultures
logCPM: average log2 counts per million
F: quasi-likelihood F statistic
PValue: p value
FDR: Benjamini-Hochberg adjusted p value
product: gene product

DGE_genes files (10 files): only the differentially expressed genes (FDR <= 0.05 and |logFC| >= 1). Same columns as the all_results files, with the gene product in the column genes. These files are electronic supplementary tables S2-S9: S2 and S6, DGE_genes_pro_competing_vs_single (ancestral and EVOLVED); S3 and S7, DGE_genes_syn_competing_vs_single; S4 and S8, DGE_genes_Alt_comp_vs_single_syn (effect of adding MIT9312); S5 and S9, DGE_genes_Alt_comp_vs_single_pro (effect of adding CC9311).

sig files (10 files): ORA results for all KEGG pathways tested (enrichKEGG, clusterProfiler), with the following columns:

ID: KEGG pathway ID
Description: KEGG pathway name
GeneRatio: differentially expressed genes in the pathway / differentially expressed genes with KEGG annotation
BgRatio: genes in the pathway / genes with KEGG annotation in the genome
pvalue: p value
p.adjust: Benjamini-Hochberg adjusted p value
qvalue: q value
geneID: differentially expressed genes in the pathway, separated by "/" (KO identifiers for EZ55)
Count: number of differentially expressed genes in the pathway

all_results_pro_ancestral.csv, DGE_genes_pro_competing_vs_single.csv and sig_pro_ancestral.csv have an extra first column with row numbers.

df_kegg_overlap_ancestral_evolved.csv: KEGG pathways with pvalue < 0.01 in all four EZ55 comparisons (effect of adding MIT9312 or CC9311, ancestral and evolved), made by ORA_genes_figures_new.R. Same columns as the sig files, plus the following columns:

conclusion: direction of change of the differentially expressed genes in the pathway (increased, decreased or neutral)
effect: MIT9312 A, MIT9312 E, CC9311 A or CC9311 E (effect of adding MIT9312 or CC9311, A = ancestral, E = evolved)
significance: * when pvalue < 0.01

phosphate_nitrogen_transporters_stress.csv: genes selected by hand from the ancestral all_results files, used in additional_figs.R, with the following columns:

GID: gene ID
logFC: log2 fold change in three-way relative to two-way co-cultures
FDR: Benjamini-Hochberg adjusted p value
product: gene product
contrast: comparison the values were taken from
effect: cyanobacterium added, MIT9312 or CC9311
significance: yes (FDR < 0.05) or no
condition: gene group, nutrient, nitrogen, phosphate or stress
