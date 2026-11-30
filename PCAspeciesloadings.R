
#PCA using CLR-transformed abundances

#convert to long-form dataframe
ps_curated_clr.df <- psmelt(ps_curated_clr)

#samples in rows, abundance of OTUS in columns
ps_curated_clr_4pca <- ps_curated_clr.df %>%
  pivot_wider(id_cols = sample_name, names_from = OTU, values_from = Abundance, values_fill = 0) 
#convert tibble into dataframe 
ps_curated_clr_4pca <- as.data.frame(ps_curated_clr_4pca)
#use sample_name as row names
row.names(ps_curated_clr_4pca) <- ps_curated_clr_4pca$sample_name
ps_curated_clr_4pca$sample_name <- NULL

#calculate PCA
ps_curated_clr.pca <- prcomp(ps_curated_clr_4pca)

summary(ps_curated_clr.pca)

#biplot(ps_curated_clr.pca)

#PLOT PCA
library(ggfortify)
library(ggrepel)

pcaData <- as.data.frame(ps_curated_clr.pca$x[, 1:2]) # extract first two PCs
pcaData <- cbind(pcaData, row.names(pcaData)) # add sample names to df
colnames(pcaData) <- c("PC1", "PC2", "sample_name") # change column names
PC1_perc <- as.character(round(summary(ps_curated_clr.pca)$sdev[1], digits=2))
PC2_perc <- as.character(round(summary(ps_curated_clr.pca)$sdev[2], digits=2))

#Plot PCA
ggplot(pcaData) +
  aes(PC1, PC2, color = sample_name) + # define plot area
  geom_point(size = 5, alpha=0.75) + # adding data points
  coord_fixed() + # fixing coordinates
  scale_color_manual(name="sample", values = colScale.sample_name) +
  xlab(paste("PC1:", PC1_perc, "%" )) + #x axis label text
  ylab(paste("PC2:", PC2_perc, "%" )) + # y axis label text
  #stat_ellipse(geom="polygon", level=0.95, alpha=0.2, aes(fill=sample_name)) + #adding a stat
  theme_bw() + #start with a custom theme
  theme(legend.key = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
  ggtitle ("beta diversity.clr.euc.pca")

#export plot
ggsave("JacobsEng16S_clr_euk_pca.pdf", useDingbats=FALSE)


#Get species loadings
loadings <- as.data.frame(ps_curated_clr.pca$rotation)[1:2]
#find scale, so that loadings are on the same scale as the PC scores
scale <- min(max(abs(pcaData$PC1))/max(abs(loadings$PC1)),
             max(abs(pcaData$PC2))/max(abs(loadings$PC2))) * 0.8

#get scores that are furthest from 0,0
# calculate distances in the two dimensions (x=Axis.1 and y=Axis.2)
# from an origin of x=0, y=0
# this is Pythagorean theorem (c^2 = a^2 + b^2), so solve for c
loadings$distance <- sqrt(loadings$PC1^2 + loadings$PC2^2)

hist(loadings$distance)

#sort based on distances
loadings.sortedtop20 <- loadings[order(loadings$distance, decreasing = TRUE), ]
#get top 20, i.e longest distances, species correlated with explaining greatest variation in samples 
loadings.sortedtop20 <- loadings.sortedtop20[1:20, ]

#get taxa names to label each ASV
taxa.df <- data.frame()

for (asv in row.names(loadings.sortedtop20)){
  i <- which(as.data.frame(row.names(tax_table(ps_curated_clr))) == asv)
  tax <- as.data.frame(tax_table(ps_curated_clr)[i])
  taxa.df <- rbind(taxa.df, tax)
}

#add taxonomy to top20 loadings
loadings.sortedtop20 <- cbind(loadings.sortedtop20, taxa.df)  

label_map <- aes(x = PC1*scale, y = PC2*scale, shape = NULL, color = NULL, label = Species)

colScale.sample_name <- c("#F4C40FFF", "#FE9B00FF", "#AA7AA1FF", "#9F5691FF", "#2B9B81FF", "#92C051FF")

#Plot with loadings
ggplot(pcaData) +
  aes(PC1, PC2, color = sample_name) + # define plot area
  geom_point(size = 5, alpha=0.75) + # adding data points
  coord_fixed() + # fixing coordinates
  scale_color_manual(name = "sample", values = colScale.sample_name) +
  xlab(paste("PC1:", PC1_perc, "%" )) + #x axis label text
  ylab(paste("PC2:", PC2_perc, "%" )) + # y axis label text
  #stat_ellipse(geom="polygon", level=0.95, alpha=0.2, aes(fill=sample_name)) + #adding a stat
  geom_segment(data = loadings.sortedtop20,
               aes(x = 0, y = 0, xend = PC1*scale, yend = PC2*scale),
               color = "red", arrow = arrow(angle = 25, length = unit(3, "mm"))) +
  geom_text_repel( mapping = label_map,  size = 2, data = loadings.sortedtop20, show.legend = FALSE) + 
  #geom_text(data = loadings.sortedtop20, aes(x = PC1*scale, y = PC2*scale, label = loadings.sortedtop20$Species)) +
  theme_bw() + #start with a custom theme
  theme(legend.key = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
  ggtitle ("beta diversity.clr.euc.pca")

#export plot
ggsave("JacobsEng16S_clr_euk_pca_top20loadings.pdf", useDingbats=FALSE)

