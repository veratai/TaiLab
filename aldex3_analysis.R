<<<<<<< HEAD
=======
library(ALDEx3)
library(phyloseq)


### At the level of amplicon sequence variants (ASVs) with ALDEx3

#from processed metabarcode data, imported into R as a phyloseq object
#e.g. ps_curated


#using scale=0, i.e. assuming no difference in the scale of sequencing between samples
#equivalent to defaults in ALDEx2
#but scale in most other experiments is important to consider

set.seed(42)

#filter data, recommends ~75% sparsity filter of counts
#meaning that asv prevalence is in 75% of samples

#feature abundance data frame, with samples as rows, asvs as columns
Y <- as.data.frame(otu_table(ps_curated))

#ASVs where prevalence is greater than 0.75, where fraction of samples with 0 reads is less than 0.75
keep_names <- row.names(Y[((rowSums(Y==0))/ncol(Y))<=0.75,])
#sum counts for ASVs where prevalence is less than 0.75
other <- colSums(Y[((rowSums(Y==0))/ncol(Y))>0.75,])
other.df <- as.data.frame(t(other))
row.names(other.df) <- "other"

#make dataframe, keeping ASVs with prevalence greater than 0.75, and adding row for sum of ASVs as other
keep_table <- Y[keep_names,]
ps_curated_prev75 <- rbind(keep_table, other.df)

#get metadata as dataframe
metadata = as(sample_data(ps_curated_clr), "data.frame")

# Relative Abundances, by date_group
aldex.ps_curated_prev75 <- aldex(ps_curated_prev75,
                       ~date_group,
                       metadata,
                       nsample=2000,
                       scale=clr.sm,   # CLR assumption
                       gamma=0)        # Gamma=0 no scale uncertainty

aldex.ps_curated_prev75.summary <- summary(aldex.ps_curated_prev75)

#filter results for ASVs with adjusted p-value < 0.05
aldex.ps_curated_prev75_sig <- aldex.ps_curated_prev75.summary[aldex.ps_curated_prev75.summary$p.val.adj<0.05,]




