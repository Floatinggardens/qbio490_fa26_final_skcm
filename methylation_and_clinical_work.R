############################################################
# SKCM METHYLATION WORK
############################################################


############################################################
# PART 1: MRGPRF EXPRESSION IN TUMOR VS TUMOR FREE
############################################################

# set working directory
getwd()
setwd("/home1/tleva/490_cluster/final_project")

# load libraries
library(BiocManager)
library(TCGAbiolinks)
library(maftools)
library(SummarizedExperiment)
library(sesame)
library(sesameData)
library(limma)
library(ggplot2)

# download clinical data
clin_query <- GDCquery(project = "TCGA-SKCM",
                       data.category = "Clinical",
                       data.type = "Clinical Supplement",
                       data.format = 'BCR Biotab')
# GDCdownload(clin_query)
clinical.BCRtab.all <- GDCprepare(clin_query)
clinic <- clinical.BCRtab.all$clinical_patient_skcm[-c(1,2),]


# download and prepare methylation data
query <- GDCquery(project = "TCGA-SKCM",
                  data.category = "DNA Methylation",
                  data.type = "Methylation Beta Value",
                  platform = "Illumina Human Methylation 450",
                  data.format = "Dataframe")
# GDCdownload(query)
methylation450 <- GDCprepare(query)


methylation_clinical <- as.data.frame(methylation450@colData)
betas <- as.data.frame(methylation450@assays@data@listData)
cpg_sites <- as.data.frame(methylation450@rowRanges@elementMetadata)

column_mask <- ifelse(colnames(methylation_clinical) %in% c('treatments', 'primary_site', 'disease_type','sites_of_involvement'), F, T)

methylation_clinical <- methylation_clinical[,column_mask]
write.csv(methylation_clinical, 'skcm_methylation_clinical.csv')


site_mask <- !grepl('-', cpg_sites$gene) & !grepl(';', cpg_sites$gene) & !is.na(cpg_sites$gene) & complete.cases(betas)
betas <- betas[site_mask,]
cpg_sites <- cpg_sites[site_mask,]

write.csv(betas, 'skcm_methylation_betas.csv')
write.csv(cpg_sites, 'skcm_cpg_sites.csv')


# Use the code below if you are loading in your data (i.e. you downloaded the data and closed the session, but you are back to continue working)

methylation_clinical <- read.csv('skcm_methylation_clinical.csv', row.names = 1)
betas <- read.csv('skcm_methylation_betas.csv', row.names=1)
cpg_sites <- read.csv('skcm_cpg_sites.csv', row.names = 1)


#################################################################
# Differential Methylation
#################################################################

#masking out NAs
na_mask <- !is.na(methylation_clinical$follow_ups_disease_response)
methylation_clinical <- methylation_clinical[na_mask,]
betas_clean <- betas[,na_mask]


# Check the exact labels and group sizes
table(methylation_clinical$follow_ups_disease_response, useNA = "ifany")

# Keep only the two groups we want to compare
keep <- methylation_clinical$follow_ups_disease_response %in%
  c("WT-With Tumor", "TF-Tumor Free")

clinical_subset <- methylation_clinical[keep, ]
betas_subset <- betas_clean[, keep, drop = FALSE]

# Define comparison and base group:
# 1 = WT-With Tumor (comparison)
# 0 = TF-Tumor Free (base)
clinical_subset$with_tumor <- as.integer(
  clinical_subset$follow_ups_disease_response == "WT-With Tumor"
)

# Convert beta values to M-values
mval <- log2(betas_subset / (1 - betas_subset))

# Fit the model: With Tumor minus Tumor Free
design <- model.matrix(~ with_tumor, data = clinical_subset)

colnames(mval) <- gsub(
  ".", "-", trimws(colnames(mval)), fixed = TRUE
)

rownames(design) <- gsub(
  ".", "-", trimws(rownames(design)), fixed = TRUE
)


common_samples <- intersect(rownames(design), colnames(mval))

# Keep shared samples in the same order
mval <- mval[, common_samples, drop = FALSE]
design <- design[common_samples, , drop = FALSE]

# Fitting
fit <- lmFit(mval, design)
fit2 <- eBayes(fit)

# Extract results for the group comparison
methylation_results <- topTable(
  fit2,
  coef = "with_tumor",
  number = Inf,
  adjust.method = "BH"
)


# Extracting model into dataframe
dat <- data.frame(foldchange = fit[["coefficients"]][,2], logPvalue =  -log10(p.adjust(fit2[["p.value"]][,2],method='BY')), geneName = cpg_sites$gene)
dat$threshold <- as.factor(abs(dat$foldchange) < 1)

# PLOT 1
cols <- c("TRUE" = "grey", "FALSE" = "blue")
ggplot(data=dat, aes(x=foldchange, y = logPvalue, colour = threshold)) +
  geom_point(alpha=.2, size=0.6) +
  scale_colour_manual(values = cols) +
  geom_vline(xintercept = 1, colour="#990000", linetype="dashed") + 
  geom_vline(xintercept = - 1, colour="#990000", linetype="dashed") +
  geom_hline(yintercept = 2, colour = "#990000", linetype="dashed") +
  theme(legend.position="none") +
  xlab("Fold Change") +
  ylab("-log10 p value") +
  theme_bw() +
  theme(legend.position = "none")

ggsave("volcanoplot_tumor_v_tumor_free_nolabels.png")

# Saving results to a .csv file
write.csv(dat, "methylation_results_tumor_v_tumor_free.csv")


# LABELLING MRGPRF

# library
library(ggrepel)

# Finding MRGPRF
mrgprf_dat <- dat[
  !is.na(dat$geneName) &
    grepl(
      "(^|[;,[:space:]])MRGPRF($|[;,[:space:]])",
      dat$geneName,
      ignore.case = TRUE
    ),
  ,
  drop = FALSE
]

#Plot
target_genes <- c("MRGPRF")

dat$plot_label <- vapply(
  strsplit(as.character(dat$geneName), "[;,[:space:]]+"),
  function(x) {
    paste(target_genes[target_genes %in% toupper(x)], collapse = " / ")
  },
  character(1)
)

label_dat <- dat[dat$plot_label != "", , drop = FALSE]

ggplot(data=dat, aes(x=foldchange, y = logPvalue, colour = threshold)) +
  geom_point(alpha=.2, size=0.6) +
  ggrepel::geom_text_repel(
    data = label_dat,
    aes(label = plot_label, colour = plot_label),
    size = 3,
    max.overlaps = Inf,
    seed = 123
  ) +
  scale_colour_manual(
    values = c(
      "TRUE" = "grey",
      "FALSE" = "blue",
      "USP45" = "purple",
      "MRGPRF" = "red",
      "MRGPRF / USP45" = "black"
    )
  ) +
  geom_vline(xintercept = 1, colour="#990000", linetype="dashed") + 
  geom_vline(xintercept = - 1, colour="#990000", linetype="dashed") +
  geom_hline(yintercept = 2, colour = "#990000", linetype="dashed") +
  theme(legend.position="none") +
  xlab("Fold Change") +
  ylab("-log10 p value") +
  theme_bw() +
  theme(legend.position = "none")

ggsave("volcano_plot_tumor_v_tumor_free_mrgprf_labeled.png")




# CPG PLOTTING
# Choose a gene
GENE <- "MRGPRF"

# Find CpG sites annotated to this gene
gene_betas_mask <- !is.na(cpg_sites$gene) &
  grepl(
    paste0("(^|[;,[:space:]])", GENE, "($|[;,[:space:]])"),
    cpg_sites$gene,
    ignore.case = TRUE
  )

gene_betas <- betas_subset[gene_betas_mask, , drop = FALSE]

if (nrow(gene_betas) == 0) {
  stop("No CpG sites were found for this gene.")
}

# patient grouping
tf_mask <- clinical_subset$with_tumor == 0
wt_mask <- clinical_subset$with_tumor == 1

# Average beta methylation at each CpG within each group
mean_TF <- rowMeans(gene_betas[, tf_mask, drop = FALSE], na.rm = TRUE)
mean_WT <- rowMeans(gene_betas[, wt_mask, drop = FALSE], na.rm = TRUE)

# Plot the groups beside each other at each CpG
x <- seq_len(nrow(gene_betas))

png(
  filename = paste0(GENE, "_CpG_plot_tumor_v_tumor_free.png"),
  width = 8,
  height = 5,
  units = "in",
  res = 300
)

plot(
  x - 0.15, mean_TF,
  col = "blue",
  type = "h",
  lwd = 3,
  ylim = c(0, 1),
  xlim = c(0.5, length(x) + 0.5),
  xaxt = "n",
  ylab = "Average Beta",
  xlab = "CpG site index",
  main = paste(GENE, "CpG methylation")
)

lines(
  x + 0.15, mean_WT,
  col = "red",
  type = "h",
  lwd = 3
)

axis(1, at = x, labels = x)

legend(
  "topright",
  legend = c("Tumor Free", "With Tumor"),
  col = c("blue", "red"),
  lwd = 3,
  cex = 0.7,
  bty = "n"
)

dev.off()

#########################################################
# PART 2: MORTALITY RATE OF TRUNK VS EXTREMITIES
#########################################################

site_mask <- clinic$submitted_tumor_site %in% c("Trunk", "Extremities")
cleaned_clinic <- clinic[site_mask, ]


#survival time column
cleaned_clinic$survival_time <- ifelse(cleaned_clinic$vital_status == "Alive",
                                       cleaned_clinic$last_contact_days_to,
                                       cleaned_clinic$death_days_to)


cleaned_clinic$survival_time <- as.numeric(cleaned_clinic$survival_time)

na_mask <- !is.na(cleaned_clinic$survival_time)
cleaned_clinic <- cleaned_clinic[na_mask, ]

cleaned_clinic$death_event <- ifelse(cleaned_clinic$vital_status == "Dead", T, F)

# make survminer object
library(survival)
library(survminer)
library(ggplot2)

survival_object <- Surv(time = cleaned_clinic$survival_time,
                        event = cleaned_clinic$death_event)

fit_object <- survfit(survival_object ~ submitted_tumor_site, data = cleaned_clinic)

# plot
survplot <- ggsurvplot(fit_object,
                       pval=TRUE,
                       ggtheme = theme(plot.margin = unit(c(1,1,1,1), "cm")),
                       legend = 'right')

KM_plot <- survplot$plot + theme_bw() + theme(axis.title = element_text(size=20), 
                                              axis.text = element_text(size=16),
                                              legend.title = element_text(size=14),
                                              legend.text = element_text(size=12))

KM_plot


km_plot <- ggsurvplot(
  fit_object,
  data = cleaned_clinic,
  risk.table = TRUE,
  pval = TRUE,
  legend.title = "Tumor site",
  xlab = "Time (days)",
  ylab = "Overall survival probability"
)

# Save as PNG
png("KM_plot_Trunk_vs_Extremities.png",
    width = 8, height = 8, units = "in", res = 300)

print(km_plot)
dev.off()
