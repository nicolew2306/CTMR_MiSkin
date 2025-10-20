library(ANCOMBC)
library(phyloseq)
library(tidyverse)
library(dplyr)
library(DT)
library(mia)
library(caret)
library(microbiome)
library(microViz)
library(patchwork)
library(ggplot2)
library(mixOmics)
library(devtools)
library(vegan)
library(scutr)
library(BiocManager)
library(decontam)
library(mixOmics)
library(compositions)
library(MASS)
library(MLeval)
library(reshape2)
library(gplots)
library(ComplexHeatmap)
library(pheatmap)
library(phangorn)
library(ape)
library(tibble)
library(MatchIt)
library(ALDEx2)
library(lme4)
library(elasticnet)
library(glmnet)
library(mvabund)
library(coefplot)

Miskin_sample_sheet <- read.csv("/PATH/MiSkin_Sample_Sheet.csv",sep=",")
Miskin_sample_sheet_2 <- read.csv("/PATH/MiSkin_Sample_Sheet_2.csv",sep="\t")
Miskin_sample_sheet_3 <- read.csv("/PATH/Miseq_Sample_Sheet_20230307.csv",sep="\t")
Miskin_sample_sheet_4 <- read.csv("/PATH/Miseq_Sample_Sheet_20230307_2.csv",sep=",")
Miskin_participant_information <- read.csv("/PATH/new_participant_metadata.csv",sep=",")
Miskin_silva_output <- read.csv("/PATH/silva_file_updated.csv",sep=",")
Miskin_silva_output <- read.csv("/PATH/silva_file_updated.csv",sep=",")
Antara_skinome_data <- read.csv("/PATH/Antara_summary_skinome.csv",sep=";")
Antara_benchmark_data <- read.csv("/PATH/Antara_summary_benchmark.csv",sep=";")


cheek_skinome_antera <- read.csv("/PATH/Antara_cheecks_skinome.csv",sep=";")
cheek_benchmark_antera <- read.csv("/PATH/Antara_cheecks_benchamrk.csv",sep=";")

antera_skinome_average_cleaned <- read.csv("/PATH/antera_skinome_average_cleaned.csv",sep=",")
antera_benchmark_average_cleaned <- read.csv("/PATH/antera_benchmark_average_cleaned.csv",sep=",")



### let's start by cleaning up the files
Miskin_silva_species <- Miskin_silva_output[c(1:1477),]
Miskin_silva_species[,c(3:58)] <- sapply(Miskin_silva_species[,c(3:58)], function(x) as.numeric(x))
Miskin_silva_species <- na.omit(Miskin_silva_species)
silva_filtered <- Miskin_silva_species[rowSums(Miskin_silva_species[,c(3:58)]) > 50, ]

rownames(silva_filtered) <- silva_filtered[,2]
silva_filtered <- silva_filtered[,-c(1,2)]
silva_filtered_t <- t(silva_filtered)
silva_filtered_t <- data.frame(silva_filtered_t)
## getting rid of the library concentration and other non-microbiome column
silva_filtered_t <- silva_filtered_t[,-c(383,384)] 
                                         

silva_relative_abundance <- t(silva_filtered_t)
silva_relative_abundance <- data.frame(silva_relative_abundance)
for (i in 1:ncol(silva_relative_abundance)) {
    silva_relative_abundance[,i] <- 
    silva_relative_abundance[i]/colSums(silva_relative_abundance[i])
}
silva_relative_abundance_t <- t(silva_relative_abundance)
silva_relative_abundance_t <- data.frame(silva_relative_abundance_t)

silva_relative_abundance_t_2 <- silva_relative_abundance_t + 0.00000001
silva_relative_abundance_clr <- clr(silva_relative_abundance_t_2)
silva_relative_abundance_clr <- data.frame(silva_relative_abundance_clr)

## first skinome
cheek_skinome_antera <- antera_skinome_average_cleaned[,-c(1)]
cheek_skinome_antera <- na.omit(cheek_skinome_antera)

# Number of columns
num_cols <- ncol(cheek_skinome_antera)
# Initialize a new dataframe
cheek_skinome_antara_df_2 <- c(cheek_skinome_antera[,1], cheek_skinome_antera[,1])
cheek_skinome_antara_df_2 <- data.frame(cheek_skinome_antara_df_2)
colnames(cheek_skinome_antara_df_2) <- c("subject")
# Combine every two consecutive columns
for (i in seq(2, num_cols, by = 2)) {
  combined_column <- c(cheek_skinome_antera[, i], cheek_skinome_antera[, i + 1])
  combined_column <- data.frame(combined_column)
  colnames(combined_column) <- colnames(cheek_skinome_antera)[i]
  cheek_skinome_antara_df_2 <- cbind(cheek_skinome_antara_df_2, combined_column)
}

# adding columns and renaming the columns
colnames(cheek_skinome_antara_df_2) <- sub("_Before$", "", colnames(cheek_skinome_antara_df_2))

new_column1 <- rep(paste0(cheek_skinome_antara_df_2$subject[1:26], "_s5"))
new_column2 <- rep(paste0(cheek_skinome_antara_df_2$subject[27:52], "_s8"))
time_points <- rep(c("T1", "T2"), each = 26)

# Add the new columns to the dataframe
cheek_skinome_antara_df_2$sub_detail <- c(new_column1, new_column2)
cheek_skinome_antara_df_2$Timepoint <- time_points

cheek_skinome_antara_df_2 <- cheek_skinome_antara_df_2[, c(ncol(cheek_skinome_antara_df_2) - 1, ncol(cheek_skinome_antara_df_2), 1:(ncol(cheek_skinome_antara_df_2) - 2))]


### now fixing for benchmark
cheek_benchmark_antera <- antera_benchmark_average_cleaned[,-c(1)]

cheek_benchmark_antera <- na.omit(cheek_benchmark_antera)

# Number of columns
num_cols <- ncol(cheek_benchmark_antera)
# Initialize a new dataframe
cheek_benchmark_antara_df_2 <- c(cheek_benchmark_antera[,1], cheek_benchmark_antera[,1])
cheek_benchmark_antara_df_2 <- data.frame(cheek_benchmark_antara_df_2)
colnames(cheek_benchmark_antara_df_2) <- c("subject")
# Combine every two consecutive columns
for (i in seq(2, num_cols, by = 2)) {
  combined_column <- c(cheek_benchmark_antera[, i], cheek_benchmark_antera[, i + 1])
  combined_column <- data.frame(combined_column)
  colnames(combined_column) <- colnames(cheek_benchmark_antera)[i]
  cheek_benchmark_antara_df_2 <- cbind(cheek_benchmark_antara_df_2, combined_column)
}

# adding columns and renaming the columns
colnames(cheek_benchmark_antara_df_2) <- sub("_Before$", "", colnames(cheek_benchmark_antara_df_2))

new_column1 <- rep(paste0(cheek_benchmark_antara_df_2$subject[1:26], "_b5"))
new_column2 <- rep(paste0(cheek_benchmark_antara_df_2$subject[27:52], "_b8"))
time_points <- rep(c("T1", "T2"), each = 26)

# Add the new columns to the dataframe
cheek_benchmark_antara_df_2$sub_detail <- c(new_column1, new_column2)
cheek_benchmark_antara_df_2$Timepoint <- time_points

cheek_benchmark_antara_df_2 <- cheek_benchmark_antara_df_2[, c(ncol(cheek_benchmark_antara_df_2) - 1, ncol(cheek_benchmark_antara_df_2), 1:(ncol(cheek_benchmark_antara_df_2) - 2))]


Miskin_metadata <- Miskin_participant_information[-1,]

### for counts
silva_subject_count <- merge(Miskin_metadata[,c("sample.id","subject_placement")],silva_filtered_t,
                          by.y=0,by.x="sample.id")

silva_subject_count <- silva_subject_count[,-1]


skinome_taxa_count <- silva_subject_count[silva_subject_count$subject_placement 
                                   %in% grep("s", silva_subject_count$subject_placement, value = TRUE),, drop = FALSE]
skinome_taxa_count <- merge(cheek_skinome_antara_df_2[,c("sub_detail","Timepoint")], skinome_taxa_count,
                           by.x="sub_detail",by.y="subject_placement")

benchmark_taxa_count <- silva_subject_count[silva_subject_count$subject_placement 
                                 %in% grep("b", silva_subject_count$subject_placement, value = TRUE),, drop = FALSE]

benchmark_taxa_count <- merge(cheek_benchmark_antara_df_2[,c("sub_detail","Timepoint")], benchmark_taxa_count,
                           by.x="sub_detail",by.y="subject_placement")


### for CLR

silva_subject_clr <- merge(Miskin_metadata[,c("sample.id","subject_placement")],silva_relative_abundance_clr,
                          by.y=0,by.x="sample.id")
silva_subject_clr <- silva_subject_clr[,-1]

skinome_taxa_clr <- silva_subject_clr[silva_subject_clr$subject_placement 
                                   %in% grep("s", silva_subject_clr$subject_placement, value = TRUE),, drop = FALSE]

skinome_taxa_clr <- merge(cheek_skinome_antara_df_2[,c("sub_detail","Timepoint")], skinome_taxa_clr,
                           by.x="sub_detail",by.y="subject_placement")


benchmark_taxa_clr <- silva_subject_clr[silva_subject_clr$subject_placement 
                                 %in% grep("b", silva_subject_clr$subject_placement, value = TRUE),, drop = FALSE]

benchmark_taxa_clr <- merge(cheek_benchmark_antara_df_2[,c("sub_detail","Timepoint")], benchmark_taxa_clr,
                           by.x="sub_detail",by.y="subject_placement")


### for relative abundance 

#silva_relative_abundance_t

silva_subject_ra <- merge(Miskin_metadata[,c("sample.id","subject_placement")],silva_relative_abundance_t,
                          by.y=0,by.x="sample.id")
silva_subject_ra <- silva_subject_ra[,-1]

skinome_taxa_ra <- silva_subject_ra[silva_subject_ra$subject_placement 
                                   %in% grep("s", silva_subject_ra$subject_placement, value = TRUE),, drop = FALSE]

skinome_taxa_ra <- merge(cheek_skinome_antara_df_2[,c("sub_detail","Timepoint")], skinome_taxa_ra,
                           by.x="sub_detail",by.y="subject_placement")


benchmark_taxa_ra <- silva_subject_ra[silva_subject_ra$subject_placement 
                                 %in% grep("b", silva_subject_ra$subject_placement, value = TRUE),, drop = FALSE]

benchmark_taxa_ra <- merge(cheek_benchmark_antara_df_2[,c("sub_detail","Timepoint")], benchmark_taxa_ra,
                           by.x="sub_detail",by.y="subject_placement")



### preparing a matrix of the relative abundance of the metagenomic data

silva_subject_ra_W <- silva_subject_ra[,-1]
rownames(silva_subject_ra_W) <- silva_subject_ra$subject_placement
silva_subject_ra_w_mat <- as.matrix(silva_subject_ra_W)

# Calculate Bray-Curtis dissimilarity
silva_W_dist <- vegdist(silva_subject_ra_w_mat, method="bray")

# Perform hierarchical clustering using Ward's method
silva_w_hclust_result <- hclust(silva_W_dist, method = "ward.D2")

# Plot dendrogram
plot(silva_w_hclust_result, hang = -1, main = "Ward Clustering Dendrogram Silva data", sub = "")

# Cut dendrogram to define clusters
num_clusters <- 6 ## number of clusters I want it cut into
silva_w_clusters <- cutree(silva_w_hclust_result, k = num_clusters)

# Attach cluster assignments to your data
silva_w_data_with_clusters <- cbind(silva_subject_ra_w_mat, Cluster = silva_w_clusters)
# Compute cluster means
silva_cluster_means <- aggregate(silva_subject_ra_w_mat, by = list(Cluster = silva_w_clusters), mean)


silva_w_data_with_clusters_df <- data.frame(silva_w_data_with_clusters)
silva_w_data_with_clusters_df <- silva_w_data_with_clusters_df  %>% relocate(Cluster)

silva_w_data_with_clusters_df_1 <- silva_w_data_with_clusters_df[order(rownames(silva_w_data_with_clusters_df),decreasing=TRUE),]
silva_w_data_with_clusters_df_2 <- silva_w_data_with_clusters_df[order(silva_w_data_with_clusters_df$Cluster,decreasing=TRUE),]

silva_cluster_1 <- filter(silva_w_data_with_clusters_df_2,Cluster==1) ## fixed (see below)-- merged with four
silva_cluster_2 <- filter(silva_w_data_with_clusters_df_2,Cluster==2) ## good
silva_cluster_3 <- filter(silva_w_data_with_clusters_df_2,Cluster==3) ## good
silva_cluster_4 <- filter(silva_w_data_with_clusters_df_2,Cluster==4) ## fixed (see below)-- moved one to 6 so same subject could stay together
silva_cluster_5 <- filter(silva_w_data_with_clusters_df_2,Cluster==5) ## good
silva_cluster_6 <- filter(silva_w_data_with_clusters_df_2,Cluster==6) ## fixed(see below) -- moved subject 15 from 4 here

### combining the clusters
silva_ra_combined_clusters <- rbind(silva_cluster_2,silva_cluster_3,silva_cluster_4,silva_cluster_5,silva_cluster_6)

### making a matrix the way we need it so we can run jsd on it (from the jsd package)
silva_ra_combined_clusters_jsd <- silva_ra_combined_clusters[,-c(1)]

silva_ra_combined_clusters_jsd_mat <- as.matrix(silva_ra_combined_clusters_jsd)

bray_curtis_matrix <- vegdist(silva_ra_combined_clusters_jsd_mat, method = "bray")

# Convert Bray-Curtis dissimilarity to Jensen-Shannon Divergence (will need to visualize this)
ra_combined_clusters_jsd_matrix <- 0.5 * log(1 + bray_curtis_matrix)

#saveRDS(ra_combined_clusters_jsd_matrix,file="/ceph/projects/252_MiSkin/analyses/Dec_2023/clusters/ra_combined_clusters_jsd_matrix.rds")

#saveRDS(bray_curtis_matrix,file="/ceph/projects/252_MiSkin/analyses/Dec_2023/clusters/ra_cluster_combined_clusters_bray_curtis_matrix.rds")


#first let's prepare the distance as a matrix

jsd_distance_matrix <- as.matrix(ra_combined_clusters_jsd_matrix, header = TRUE, row.names = 1)

row_names <- rownames(jsd_distance_matrix)
col_names <- colnames(jsd_distance_matrix)

# Create all combinations of row and column names
combinations <- expand.grid(row = row_names, col = col_names)

# Add distances to the combinations
combinations$distance <- as.vector(jsd_distance_matrix)

### order them alphabetically or numerically

combinations$row <- as.character(combinations$row)
combinations$col <- as.character(combinations$col)
combinations_ordered <- combinations[order(combinations$row,decreasing=TRUE),]

### next building th heatmap
jsd_heatmap <- ggplot(combinations, aes(x = row, y = col, fill = distance)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "blue") +
  labs(title = "Distance Matrix Visualization", x = "Row", y = "Column") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))


ra_cluster_A_2 <- silva_cluster_2[order(rownames(silva_cluster_2)),-c(1)]
ra_cluster_B_2 <- silva_cluster_3[order(rownames(silva_cluster_3)),-c(1)]
ra_cluster_C_2 <- silva_cluster_4[order(rownames(silva_cluster_4)),-c(1)]
ra_cluster_D_2 <- silva_cluster_5[order(rownames(silva_cluster_5)),-c(1)]
ra_cluster_E_2 <- silva_cluster_6[order(rownames(silva_cluster_6)),-c(1)]

## cluster A
##### observed species all case controls
cluster_A_richness <- vegan::specnumber(ra_cluster_A_2)

cluster_A_richness <- data.frame(cluster_A_richness)

#### shannon all case controls

cluster_A_shannon <- vegan::diversity(ra_cluster_A_2)

cluster_A_shannon <- data.frame(cluster_A_shannon)

#### Pielou's evenness for all case controls

cluster_A_pielou <- cluster_A_richness/log(cluster_A_richness)

cluster_A_pielou <- data.frame(cluster_A_pielou)

colnames(cluster_A_pielou) <- c("cluster_A_pielou")

#### inverse simpson all case controls

cluster_A_invsimp <- vegan::diversity(ra_cluster_A_2, index = "invsimpson")

cluster_A_invsimp <- data.frame(cluster_A_invsimp)

#### dataframe for all alpha diversity

cluster_A_alpha <- cbind(cluster_A_richness,cluster_A_shannon,cluster_A_pielou,cluster_A_invsimp)
cluster_A_alpha <- cbind(treatment=c("b5","b8","s5","s8","b5","b8","s5","s8"),cluster_A_alpha)
colnames(cluster_A_alpha) <- c("treatment","richness","shannon","pielou","invsimp")

cluster_A_alpha_b5 <- filter(cluster_A_alpha,treatment %in% "b5")

#########
cluster_A_alpha_b8 <- filter(cluster_A_alpha,treatment %in% "b8")
#########
cluster_A_alpha_s5 <- filter(cluster_A_alpha,treatment %in% "s5")
#########
cluster_A_alpha_s8 <- filter(cluster_A_alpha,treatment %in% "s8")

cluster_A_alpha_b5$treatment <- c("A_b5","A_b5")
cluster_A_alpha_b8$treatment <- c("A_b8","A_b8")
cluster_A_alpha_s5$treatment <- c("A_s5","A_s5")
cluster_A_alpha_s8$treatment <- c("A_s8","A_s8")


## cluster B


##### observed species all case controls
cluster_B_richness <- vegan::specnumber(ra_cluster_B_2)

cluster_B_richness <- data.frame(cluster_B_richness)

#### shannon all case controls

cluster_B_shannon <- vegan::diversity(ra_cluster_B_2)

cluster_B_shannon <- data.frame(cluster_B_shannon)

#### Pielou's evenness for all case controls

cluster_B_pielou <- cluster_B_richness/log(cluster_B_richness)

cluster_B_pielou <- data.frame(cluster_B_pielou)

colnames(cluster_B_pielou) <- c("cluster_B_pielou")

#### inverse simpson all case controls

cluster_B_invsimp <- vegan::diversity(ra_cluster_B_2, index = "invsimpson")

cluster_B_invsimp <- data.frame(cluster_B_invsimp)

#### dataframe for all alpha diversity

cluster_B_alpha <- cbind(cluster_B_richness,cluster_B_shannon,cluster_B_pielou,cluster_B_invsimp)
cluster_B_alpha <- cbind(treatment=c("b5","b8","s5","s8","b5","b8","s5","s8","b5","b8","s5","s8"),cluster_B_alpha)
colnames(cluster_B_alpha) <- c("treatment","richness","shannon","pielou","invsimp")

cluster_B_alpha_b5 <- filter(cluster_B_alpha,treatment %in% "b5")
#########
cluster_B_alpha_b8 <- filter(cluster_B_alpha,treatment %in% "b8")
#########
cluster_B_alpha_s5 <- filter(cluster_B_alpha,treatment %in% "s5")

#########
cluster_B_alpha_s8 <- filter(cluster_B_alpha,treatment %in% "s8")

cluster_B_alpha_b5$treatment <- c("B_b5","B_b5","B_b5")
cluster_B_alpha_b8$treatment <- c("B_b8","B_b8","B_b8")
cluster_B_alpha_s5$treatment <- c("B_s5","B_s5","B_s5")
cluster_B_alpha_s8$treatment <- c("B_s8","B_s8","B_s8")

## cluster C

##### observed species all case controls
cluster_C_richness <- vegan::specnumber(ra_cluster_C_2)

cluster_C_richness <- data.frame(cluster_C_richness)

#### shannon all case controls

cluster_C_shannon <- vegan::diversity(ra_cluster_C_2)

cluster_C_shannon <- data.frame(cluster_C_shannon)

#### Pielou's evenness for all case controls

cluster_C_pielou <- cluster_C_richness/log(cluster_C_richness)

cluster_C_pielou <- data.frame(cluster_C_pielou)

colnames(cluster_C_pielou) <- c("cluster_C_pielou")

#### inverse simpson all case controls

cluster_C_invsimp <- vegan::diversity(ra_cluster_C_2, index = "invsimpson")

cluster_C_invsimp <- data.frame(cluster_C_invsimp)

#### dataframe for all alpha diversity

cluster_C_alpha <- cbind(cluster_C_richness,cluster_C_shannon,cluster_C_pielou,cluster_C_invsimp)
cluster_C_alpha <- cbind(treatment=c("b5","b8","s5","s8","b5","b8","s5","s8","b5","b8","s5","s8"),cluster_C_alpha)
colnames(cluster_C_alpha) <- c("treatment","richness","shannon","pielou","invsimp")

cluster_C_alpha_b5 <- filter(cluster_C_alpha,treatment %in% "b5")
#########
cluster_C_alpha_b8 <- filter(cluster_C_alpha,treatment %in% "b8")
#########
cluster_C_alpha_s5 <- filter(cluster_C_alpha,treatment %in% "s5")

#########
cluster_C_alpha_s8 <- filter(cluster_C_alpha,treatment %in% "s8")

cluster_C_alpha_b5$treatment <- rep(c("C_b5"), each = 6)
cluster_C_alpha_b8$treatment <- rep(c("C_b8"), each = 6)
cluster_C_alpha_s5$treatment <- rep(c("C_s5"), each = 6)
cluster_C_alpha_s8$treatment <- rep(c("C_s8"), each = 6)

## cluster D


##### observed species all case controls
cluster_D_richness <- vegan::specnumber(ra_cluster_D_2)

cluster_D_richness <- data.frame(cluster_D_richness)

#### shannon all case controls

cluster_D_shannon <- vegan::diversity(ra_cluster_D_2)

cluster_D_shannon <- data.frame(cluster_D_shannon)

#### Pielou's evenness for all case controls

cluster_D_pielou <- cluster_D_richness/log(cluster_D_richness)

cluster_D_pielou <- data.frame(cluster_D_pielou)

colnames(cluster_D_pielou) <- c("cluster_D_pielou")

#### inverse simpson all case controls

cluster_D_invsimp <- vegan::diversity(ra_cluster_D_2, index = "invsimpson")

cluster_D_invsimp <- data.frame(cluster_D_invsimp)

#### dataframe for all alpha diversity

cluster_D_alpha <- cbind(cluster_D_richness,cluster_D_shannon,cluster_D_pielou,cluster_D_invsimp)
cluster_D_alpha <- cbind(treatment=c("b5","b8","s5","s8"),cluster_D_alpha)
colnames(cluster_D_alpha) <- c("treatment","richness","shannon","pielou","invsimp")

#
cluster_D_alpha_b5 <- filter(cluster_D_alpha,treatment %in% "b5")
#########
cluster_D_alpha_b8 <- filter(cluster_D_alpha,treatment %in% "b8")
#########
cluster_D_alpha_s5 <- filter(cluster_D_alpha,treatment %in% "s5")
#########
cluster_D_alpha_s8 <- filter(cluster_D_alpha,treatment %in% "s8")

## cluster E


##### observed species all case controls
cluster_E_richness <- vegan::specnumber(ra_cluster_E_2)

cluster_E_richness <- data.frame(cluster_E_richness)

#### shannon all case controls

cluster_E_shannon <- vegan::diversity(ra_cluster_E_2)

cluster_E_shannon <- data.frame(cluster_E_shannon)

#### Pielou's evenness for all case controls

cluster_E_pielou <- cluster_E_richness/log(cluster_E_richness)

cluster_E_pielou <- data.frame(cluster_E_pielou)

colnames(cluster_E_pielou) <- c("cluster_E_pielou")

#### inverse simpson all case controls

cluster_E_invsimp <- vegan::diversity(ra_cluster_E_2, index = "invsimpson")

cluster_E_invsimp <- data.frame(cluster_E_invsimp)

#### dataframe for all alpha diversity

cluster_E_alpha <- cbind(cluster_E_richness,cluster_E_shannon,cluster_E_pielou,cluster_E_invsimp)
cluster_E_alpha <- cbind(treatment=c("b5","b8","s5","s8","b5","b8","s5","s8"),cluster_E_alpha)
colnames(cluster_E_alpha) <- c("treatment","richness","shannon","pielou","invsimp")

cluster_E_alpha_b5 <- filter(cluster_E_alpha,treatment %in% "b5")

#########
cluster_E_alpha_b8 <- filter(cluster_E_alpha,treatment %in% "b8")
#########
cluster_E_alpha_s5 <- filter(cluster_E_alpha,treatment %in% "s5")
#########
cluster_E_alpha_s8 <- filter(cluster_E_alpha,treatment %in% "s8")

cluster_E_alpha_b5$treatment <- c("E_b5","E_b5")
cluster_E_alpha_b8$treatment <- c("E_b8","E_b8")
cluster_E_alpha_s5$treatment <- c("E_s5","E_s5")
cluster_E_alpha_s8$treatment <- c("E_s8","E_s8")

all_clusters_alpha_2 <- all_clusters_alpha
all_clusters_alpha_2$treatment <- rownames(all_clusters_alpha)
all_clusters_alpha_2_richness <- all_clusters_alpha_2[,c(1,2)]
all_clusters_alpha_2_richness_gather <- gather(all_clusters_alpha_2_richness,"alpha","value",-treatment)

all_clusters_alpha_2_shannon <- all_clusters_alpha_2[,c(1,3)]
all_clusters_alpha_2_shannon_gather <- gather(all_clusters_alpha_2_shannon,"alpha","value",-treatment)

all_clusters_alpha_2_pielou <- all_clusters_alpha_2[,c(1,4)]
all_clusters_alpha_2_pielou_gather <- gather(all_clusters_alpha_2_pielou,"alpha","value",-treatment)

all_clusters_alpha_2_invsimp <- all_clusters_alpha_2[,c(1,5)]
all_clusters_alpha_2_invsimp_gather <- gather(all_clusters_alpha_2_invsimp,"alpha","value",-treatment)



### building heatmap
heatmap_plot <- ggplot(all_clusters_alpha_2_richness_gather, aes(x = treatment, y = alpha, fill = value)) +
  geom_tile(width = 1, height = 1, color = "white") +  # Adjust the width and height as needed
  scale_fill_gradient(low = "white", high = "blue") +
  theme_minimal() +
  labs(title = "Richness alpha diversity", x = "Sample", y = "alpha variable") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),axis.text.y = element_text(size = 6)) 
ggsave(filename = "/PATH/alpha_richness_variable_heatmap.pdf", plot = heatmap_plot,bg="white", width = 12, height = 8, dpi = 600)



heatmap_plot <- ggplot(all_clusters_alpha_2_shannon_gather, aes(x = treatment, y = alpha, fill = value)) +
  geom_tile(width = 1, height = 1, color = "white") +  # Adjust the width and height as needed
  scale_fill_gradient(low = "white", high = "red") +
  theme_minimal() +
  labs(title = "Shannon alpha diversity", x = "Sample", y = "alpha variable") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),axis.text.y = element_text(size = 6)) 
ggsave(filename = "/PATH/alpha_shannon_variable_heatmap.pdf", plot = heatmap_plot,bg="white", width = 12, height = 8, dpi = 600)



heatmap_plot <- ggplot(all_clusters_alpha_2_pielou_gather, aes(x = treatment, y = alpha, fill = value)) +
  geom_tile(width = 1, height = 1, color = "white") +  # Adjust the width and height as needed
  scale_fill_gradient(low = "white", high = "green") +
  theme_minimal() +
  labs(title = "Pielou alpha diversity", x = "Sample", y = "alpha variable") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),axis.text.y = element_text(size = 6)) 
ggsave(filename = "/PATH/alpha_pielou_variable_heatmap.pdf", plot = heatmap_plot,bg="white", width = 12, height = 8, dpi = 600)



heatmap_plot <- ggplot(all_clusters_alpha_2_invsimp_gather, aes(x = treatment, y = alpha, fill = value)) +
  geom_tile(width = 1, height = 1, color = "white") +  # Adjust the width and height as needed
  scale_fill_gradient(low = "white", high = "purple") +
  theme_minimal() +
  labs(title = "Invsimp alpha diversity", x = "Sample", y = "alpha variable") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),axis.text.y = element_text(size = 6)) 
ggsave(filename = "/PATH/alpha_invsimp_variable_heatmap.pdf", plot = heatmap_plot,bg="white", width = 12, height = 8, dpi = 600)


### putting all clusters together and writing them up.
all_cluster_alpha_b5_2 <- rbind(cluster_D_alpha_b5,all_cluster_alpha_b5)
all_cluster_alpha_b8_2 <- rbind(cluster_D_alpha_b8,all_cluster_alpha_b8)
all_cluster_alpha_s5_2 <- rbind(cluster_D_alpha_s5,all_cluster_alpha_s5)
all_cluster_alpha_s8_2 <- rbind(cluster_D_alpha_s8,all_cluster_alpha_s8)
all_clusters_alpha <- rbind(all_cluster_alpha_b5_2,all_cluster_alpha_b8_2,all_cluster_alpha_s5_2,all_cluster_alpha_s8_2)
write.csv(all_clusters_alpha,"/PATH/all_clusters_alpha.csv")

cluster_D_alpha_b5$treatment <- c("D_b5")
cluster_D_alpha_b8$treatment <- c("D_b8")
cluster_D_alpha_s5$treatment <- c("D_s5")
cluster_D_alpha_s8$treatment <- c("D_s8")

# binding together dataframes
all_cluster_alpha_b5 <- rbind(cluster_A_alpha_b5,cluster_B_alpha_b5,cluster_C_alpha_b5,cluster_E_alpha_b5)
all_cluster_alpha_b8 <- rbind(cluster_A_alpha_b8,cluster_B_alpha_b8,cluster_C_alpha_b8,cluster_E_alpha_b8)
all_cluster_alpha_s5 <- rbind(cluster_A_alpha_s5,cluster_B_alpha_s5,cluster_C_alpha_s5,cluster_E_alpha_s5)
all_cluster_alpha_s8 <- rbind(cluster_A_alpha_s8,cluster_B_alpha_s8,cluster_C_alpha_s8,cluster_E_alpha_s8)

alpha_between_cluster <- list()

tt1 <- t.test(cluster_C_alpha_b5$shannon,cluster_A_alpha_b5$shannon)

alpha_between_cluster[[1]] <- tt1

tt2 <- t.test(cluster_C_alpha_b5$shannon,cluster_B_alpha_b5$shannon)

alpha_between_cluster[[2]] <- tt2

tt3 <- t.test(cluster_C_alpha_b5$shannon,cluster_E_alpha_b5$shannon)

alpha_between_cluster[[3]] <- tt3

tt4 <- t.test(cluster_A_alpha_b5$shannon,cluster_B_alpha_b5$shannon)

alpha_between_cluster[[4]] <- tt4

tt5 <- t.test(cluster_A_alpha_b5$shannon,cluster_E_alpha_b5$shannon)

alpha_between_cluster[[5]] <- tt5


tt6 <- t.test(cluster_B_alpha_b5$shannon,cluster_E_alpha_b5$shannon)

alpha_between_cluster[[6]] <- tt6


#capture.output(alpha_between_cluster,file="/PATH/between_clusters_shannon_b5.txt")

alpha_between_cluster <- list()

tt1 <- t.test(cluster_C_alpha_s5$shannon,cluster_A_alpha_s5$shannon)

alpha_between_cluster[[1]] <- tt1

tt2 <- t.test(cluster_C_alpha_s5$shannon,cluster_B_alpha_s5$shannon)

alpha_between_cluster[[2]] <- tt2

tt3 <- t.test(cluster_C_alpha_s5$shannon,cluster_E_alpha_s5$shannon)

alpha_between_cluster[[3]] <- tt3

tt4 <- t.test(cluster_A_alpha_s5$shannon,cluster_B_alpha_s5$shannon)

alpha_between_cluster[[4]] <- tt4

tt5 <- t.test(cluster_A_alpha_s5$shannon,cluster_E_alpha_s5$shannon)

alpha_between_cluster[[5]] <- tt5


tt6 <- t.test(cluster_B_alpha_s5$shannon,cluster_E_alpha_s5$shannon)

alpha_between_cluster[[6]] <- tt6


#capture.output(alpha_between_cluster,file="/PATH/between_clusters_shannon_s5.txt")

alpha_between_cluster <- list()

tt1 <- t.test(cluster_C_alpha_b8$shannon,cluster_A_alpha_b8$shannon)

alpha_between_cluster[[1]] <- tt1

tt2 <- t.test(cluster_C_alpha_b8$shannon,cluster_B_alpha_b8$shannon)

alpha_between_cluster[[2]] <- tt2

tt3 <- t.test(cluster_C_alpha_b8$shannon,cluster_E_alpha_b8$shannon)

alpha_between_cluster[[3]] <- tt3

tt4 <- t.test(cluster_A_alpha_b8$shannon,cluster_B_alpha_b8$shannon)

alpha_between_cluster[[4]] <- tt4

tt5 <- t.test(cluster_A_alpha_b8$shannon,cluster_E_alpha_b8$shannon)

alpha_between_cluster[[5]] <- tt5


tt6 <- t.test(cluster_B_alpha_b8$shannon,cluster_E_alpha_b8$shannon)

alpha_between_cluster[[6]] <- tt6


#capture.output(alpha_between_cluster,file="/PATH/between_clusters_shannon_b8.txt")

alpha_between_cluster <- list()

tt1 <- t.test(cluster_C_alpha_s8$shannon,cluster_A_alpha_s8$shannon)

alpha_between_cluster[[1]] <- tt1

tt2 <- t.test(cluster_C_alpha_s8$shannon,cluster_B_alpha_s8$shannon)

alpha_between_cluster[[2]] <- tt2

tt3 <- t.test(cluster_C_alpha_s8$shannon,cluster_E_alpha_s8$shannon)

alpha_between_cluster[[3]] <- tt3

tt4 <- t.test(cluster_A_alpha_s8$shannon,cluster_B_alpha_s8$shannon)

alpha_between_cluster[[4]] <- tt4

tt5 <- t.test(cluster_A_alpha_s8$shannon,cluster_E_alpha_s8$shannon)

alpha_between_cluster[[5]] <- tt5


tt6 <- t.test(cluster_B_alpha_s8$shannon,cluster_E_alpha_s8$shannon)

alpha_between_cluster[[6]] <- tt6


#capture.output(alpha_between_cluster,file="/PATH/between_clusters_shannon_s8.txt")


##### shannon
shannon_alpha_plot<- ggplot(all_cluster_alpha_b5, aes(x = treatment, y = shannon)) +
  geom_violin()+
  geom_boxplot(width=0.1,color="red")+
  theme(axis.text.x=element_text(size=15))
ggsave(filename = "/PATH/clusters_b5_shannon_plot.pdf", plot = shannon_alpha_plot, width = 12, height = 8, dpi = 600)

shannon_alpha_plot<- ggplot(all_cluster_alpha_b8, aes(x = treatment, y = shannon)) +
  geom_violin()+
  geom_boxplot(width=0.1,color="red")+
  theme(axis.text.x=element_text(size=15))
ggsave(filename = "/PATH/clusters_b8_shannon_plot.pdf", plot = shannon_alpha_plot, width = 12, height = 8, dpi = 600)

shannon_alpha_plot<- ggplot(all_cluster_alpha_s5, aes(x = treatment, y = shannon)) +
  geom_violin()+
  geom_boxplot(width=0.1,color="red")+
  theme(axis.text.x=element_text(size=15))
ggsave(filename = "/PATH/clusters_s5_shannon_plot.pdf", plot = shannon_alpha_plot, width = 12, height = 8, dpi = 600)


shannon_alpha_plot<- ggplot(all_cluster_alpha_s8, aes(x = treatment, y = shannon)) +
  geom_violin()+
  geom_boxplot(width=0.1,color="red")+
  theme(axis.text.x=element_text(size=15))
ggsave(filename = "/PATH/clusters_s8_shannon_plot.pdf", plot = shannon_alpha_plot, width = 12, height = 8, dpi = 600)



##### Benchmark

cheek_benchmark_antara_df_2[,c(4:ncol(cheek_benchmark_antara_df_2))] <- sapply(cheek_benchmark_antara_df_2[,c(4:ncol(cheek_benchmark_antara_df_2))],
                                                                               function(x) as.numeric(x))

## first separating into time point 1 and time point 2
cheek_benchmark_antara_T1 <- filter(cheek_benchmark_antara_df_2, Timepoint %in% c("T1"))
cheek_benchmark_antara_T2 <- filter(cheek_benchmark_antara_df_2, Timepoint %in% c("T2"))


## Finding the difference between the two.

cheek_benchmark_antera_deltaT <- cheek_benchmark_antara_T2[,c(4:ncol(cheek_benchmark_antara_T2))]-cheek_benchmark_antara_T1[,c(4:ncol(cheek_benchmark_antara_T1))]
cheek_benchmark_antera_deltaT <- cbind(cheek_benchmark_antara_T2[,c(1,3)],cheek_benchmark_antera_deltaT)


##### Skinome

cheek_skinome_antara_df_2[,c(4:ncol(cheek_skinome_antara_df_2))] <- sapply(cheek_skinome_antara_df_2[,c(4:ncol(cheek_skinome_antara_df_2))],
                                                                               function(x) as.numeric(x))
                                                                               
                                                                               
## first separating into time point 1 and time point 2
cheek_skinome_antara_T1 <- filter(cheek_skinome_antara_df_2, Timepoint %in% c("T1"))
cheek_skinome_antara_T2 <- filter(cheek_skinome_antara_df_2, Timepoint %in% c("T2"))

## Finding the difference between the two.

cheek_skinome_antera_deltaT <- cheek_skinome_antara_T2[,c(4:ncol(cheek_skinome_antara_T2))]-cheek_skinome_antara_T1[,c(4:ncol(cheek_skinome_antara_T1))]
cheek_skinome_antera_deltaT <- cbind(cheek_skinome_antara_T2[,c(1,3)],cheek_skinome_antera_deltaT)



### plot them all

antera_change_plot <- ggplot(cheek_skinome_antara_df_2, aes(x = Timepoint, y = pigmentation_Average)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="blue") +
  ggtitle("Skinome pigmentation p-val = 007291")  +
  theme(axis.text.x = element_text(size = 12)) 
ggsave(filename = "/PATH/violin_pigemntation_time_change_skinome.pdf", plot = antera_change_plot, width = 12, height = 8, dpi = 600)


antera_change_plot <- ggplot(cheek_skinome_antara_df_2, aes(x = Timepoint, y = redness_Average)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="blue") +
  ggtitle("Skinome redness p-val = 0.04075")  +
  theme(axis.text.x = element_text(size = 12)) 
ggsave(filename = "/PATH/violin_redness_time_change_skinome.pdf", plot = antera_change_plot, width = 12, height = 8, dpi = 600)

cheek_skinome_antara_df_3 <- cheek_skinome_antara_df_2[-c(16,42),]
antera_change_plot <- ggplot(cheek_skinome_antara_df_3, aes(x = Timepoint, y = pores_mean_volume_Average)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="blue") +
  ggtitle("Skinome pores mean volume p-val = 0.02043")  +
  theme(axis.text.x = element_text(size = 12)) 
ggsave(filename = "/PATH/violin_pores_mean_volume_time_change_skinome.pdf", plot = antera_change_plot, width = 12, height = 8, dpi = 600)


antera_change_plot <- ggplot(cheek_skinome_antara_df_2, aes(x = Timepoint, y = pores_index_Average)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="blue") +
  ggtitle("Skinome pores index p-val = 0.03572")  +
  theme(axis.text.x = element_text(size = 12)) 
ggsave(filename = "/PATH/violin_pores_index_time_change_skinome.pdf", plot = antera_change_plot, width = 12, height = 8, dpi = 600)


antera_change_plot <- ggplot(cheek_skinome_antara_df_2, aes(x = Timepoint, y = fineliness_count_Average)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="blue") +
  ggtitle("Skinome finelines count index p-val = 0.02736")  +
  theme(axis.text.x = element_text(size = 12)) 
ggsave(filename = "/PATH/violin_finelines_count_time_change_skinome.pdf", plot = antera_change_plot, width = 12, height = 8, dpi = 600)


antera_change_plot <- ggplot(cheek_benchmark_antara_df_2, aes(x = Timepoint, y = pigmentation_Average)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="blue") +
  ggtitle("Benchmark finelines count index p-val = 0.002933")  +
  theme(axis.text.x = element_text(size = 12)) 
ggsave(filename = "/PATH/violin_pigmentation_count_time_change_benchmark.pdf", plot = antera_change_plot, width = 12, height = 8, dpi = 600)


antera_change_plot <- ggplot(cheek_benchmark_antara_df_2, aes(x = Timepoint, y = redness_Average)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="blue") +
  ggtitle("Benchmark texture p-val = 0.01513")  +
  theme(axis.text.x = element_text(size = 12)) 
ggsave(filename = "/PATH/violin_redness_time_change_benchmark.pdf", plot = antera_change_plot, width = 12, height = 8, dpi = 600)


antera_change_plot <- ggplot(cheek_benchmark_antara_df_2, aes(x = Timepoint, y = pores_count_Average)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="blue") +
  ggtitle("Benchmark pores count p-val = 0.002661")  +
  theme(axis.text.x = element_text(size = 12)) 
ggsave(filename = "/PATH/violin_pores_count_Average_time_change_benchmark.pdf", plot = antera_change_plot, width = 12, height = 8, dpi = 600)


antera_change_plot <- ggplot(cheek_benchmark_antara_df_2, aes(x = Timepoint, y = texture_Average)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="blue") +
  ggtitle("Benchmark redness p-val = 0.01401")  +
  theme(axis.text.x = element_text(size = 12)) 
ggsave(filename = "/PATH/violin_texture_Average_time_change_benchmark.pdf", plot = antera_change_plot, width = 12, height = 8, dpi = 600)


antera_change_plot <- ggplot(cheek_benchmark_antara_df_2, aes(x = Timepoint, y = pores_index_Average)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="blue") +
  ggtitle("Benchmark pores index p-val = 0.02915")  +
  theme(axis.text.x = element_text(size = 12)) 
ggsave(filename = "/PATH/violin_pores_index_Average_time_change_benchmark.pdf", plot = antera_change_plot, width = 12, height = 8, dpi = 600)


antera_change_plot <- ggplot(cheek_benchmark_antara_df_2, aes(x = Timepoint, y = fineliness_count_Average)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="blue") +
  ggtitle("Benchmark finelines count p-val = 0.00795")  +
  theme(axis.text.x = element_text(size = 12)) 
ggsave(filename = "/PATH/violin_fineliness_count_Average_time_change_benchmark.pdf", plot = antera_change_plot, width = 12, height = 8, dpi = 600)




## changing the names

remove_last_char_and_add_suffix <- function(x) {
  substr(x, 1, nchar(x) - 1)  # Remove last character
}

cheek_benchmark_antera_deltaT[,1] <- paste0(remove_last_char_and_add_suffix(cheek_benchmark_antera_deltaT[,1]), "")
cheek_skinome_antera_deltaT[,1] <- paste0(remove_last_char_and_add_suffix(cheek_skinome_antera_deltaT[,1]), "")

cheek_skinome_antera_deltaT_2 <- cheek_skinome_antera_deltaT
cheek_skinome_antera_deltaT_2$treatment <- rep(c("Skinome"),each=26)
cheek_skinome_antera_deltaT_2 <- cheek_skinome_antera_deltaT_2 %>%
  relocate(treatment)

cheek_benchmark_antera_deltaT_2 <- cheek_benchmark_antera_deltaT
cheek_benchmark_antera_deltaT_2$treatment <- rep(c("Benchmark"),each=26)
cheek_benchmark_antera_deltaT_2 <- cheek_benchmark_antera_deltaT_2 %>%
  relocate(treatment)

antera_deltaT_combined_2 <- rbind(cheek_skinome_antera_deltaT_2,cheek_benchmark_antera_deltaT_2)

## benchmark

sample_full_names <- cheek_benchmark_antera_deltaT$sub_detail
sample_IDs <- lapply(sample_full_names, function(x) str_split(x,"_"))
sample_IDs <- data.frame(sample_IDs)
                                 
sample_IDs_2 <- t(sample_IDs)
sample_IDs_2 <- data.frame(sample_IDs_2)
                    
cheek_benchmark_antera_deltaT$Treatment <- sample_IDs_2$X2
cheek_benchmark_antera_deltaT <- cheek_benchmark_antera_deltaT %>% relocate(Treatment, .after=subject)
                     
                  
## skinome

sample_full_names <- cheek_skinome_antera_deltaT$sub_detail
sample_IDs <- lapply(sample_full_names, function(x) str_split(x,"_"))
sample_IDs <- data.frame(sample_IDs)
                                 
sample_IDs_2 <- t(sample_IDs)
sample_IDs_2 <- data.frame(sample_IDs_2)
                    
cheek_skinome_antera_deltaT$Treatment <- sample_IDs_2$X2
cheek_skinome_antera_deltaT <- cheek_skinome_antera_deltaT %>% relocate(Treatment, .after=subject)
                         
### combining them.
cheek_antera_deltaT <- rbind(cheek_skinome_antera_deltaT,cheek_benchmark_antera_deltaT)
  
### p value                     
antera_only_t_test <- list()
n <- 0
for (i in 4:ncol(cheek_skinome_antera_deltaT)) {
    n <- n+1
    tt <- t.test(cheek_skinome_antera_deltaT[,i],cheek_benchmark_antera_deltaT[,i],paired=TRUE)
    antera_only_t_test[[n]] <- tt

}                     

#### I'm going to make this more official by using the W value.

grouping_df <- data.frame(sample=c(14,10,4,9,12,1,11,21,15,13,26,16,19,23),
                          group=c("group_1","group_1","group_2","group_2","group_2","group_3","group_3","group_3"
                            ,"group_3","group_3","group_4","group_4","group_4","group_5"))


group_1 <- c(14,10)
group_2 <- c(4,9,12)
group_3 <- c(1,11,21)
group_4 <- c(15,13)
group_5 <- c(26,16,19)
group_6 <- c(group_3,group_4)
#### group 3 is the group 3 and 4 combination in the presentation. We have 5 groups, the final group 5,
## is only subject 23.

group_1_s <- filter(cheek_skinome_antera_deltaT,subject %in% group_1)
group_1_b <- filter(cheek_benchmark_antera_deltaT,subject %in% group_1)

group_1_df <- rbind(group_1_s,group_1_b)

group_2_s <- filter(cheek_skinome_antera_deltaT,subject %in% group_2)
group_2_b <- filter(cheek_benchmark_antera_deltaT,subject %in% group_2)

group_2_df <- rbind(group_2_s,group_2_b)

group_3_s <- filter(cheek_skinome_antera_deltaT,subject %in% group_3)
group_3_b <- filter(cheek_benchmark_antera_deltaT,subject %in% group_3)

group_3_df <- rbind(group_3_s,group_3_b)

group_4_s <- filter(cheek_skinome_antera_deltaT,subject %in% group_4)
group_4_b <- filter(cheek_benchmark_antera_deltaT,subject %in% group_4)

group_4_df <- rbind(group_4_s,group_4_b)

group_5_s <- filter(cheek_skinome_antera_deltaT,subject %in% group_5)
group_5_b <- filter(cheek_benchmark_antera_deltaT,subject %in% group_5)

group_5_df <- rbind(group_5_s,group_5_b)

group_6_s <- filter(cheek_skinome_antera_deltaT,subject %in% group_6)
group_6_b <- filter(cheek_benchmark_antera_deltaT,subject %in% group_6)

group_6_df <- rbind(group_6_s,group_6_b)



group_1_antera_only_t_test <- list()
n <- 0

for (i in 4:ncol(group_1_s)) {
    n <- n+1
    tt <- t.test(group_1_s[,i],group_1_b[,i],paired=TRUE, var.equal = FALSE)
    group_1_antera_only_t_test[[n]] <- colnames(group_1_b[i])
    n <- n +1
    group_1_antera_only_t_test[[n]] <- tt

}

group_2_antera_only_t_test <- list()
n <- 0

for (i in 4:ncol(group_2_s)) {
    n <- n+1
    tt <- t.test(group_2_s[,i],group_2_b[,i],paired=TRUE, var.equal = FALSE)
    group_2_antera_only_t_test[[n]] <- colnames(group_2_b[i])
    n <- n+1
    group_2_antera_only_t_test[[n]] <- tt

}

group_3_antera_only_t_test <- list()
n <- 0

for (i in 4:ncol(group_3_s)) {
    n <- n+1
    tt <- t.test(group_3_s[,i],group_3_b[,i],paired=TRUE, var.equal = FALSE)
    group_3_antera_only_t_test[[n]] <- colnames(group_3_b[i])
    n <- n+1
    group_3_antera_only_t_test[[n]] <- tt

}

group_4_antera_only_t_test <- list()
n <- 0

for (i in 4:ncol(group_4_s)) {
    n <- n+1
    tt <- t.test(group_4_s[,i],group_4_b[,i],paired=TRUE, var.equal = FALSE)
    group_4_antera_only_t_test[[n]] <- colnames(group_4_b[i])
    n <- n+1
    group_4_antera_only_t_test[[n]] <- tt

}

group_5_antera_only_t_test <- list()
n <- 0
for (i in 4:ncol(group_5_s)) {
    n <- n+1
    tt <- t.test(group_5_s[,i],group_5_b[,i],paired=TRUE, var.equal = FALSE)
    group_5_antera_only_t_test[[n]] <- colnames(group_5_b[i])
    n <- n+1
    group_5_antera_only_t_test[[n]] <- tt

}


group_6_antera_only_t_test <- list()
n <- 0
for (i in 4:ncol(group_6_s)) {
    n <- n+1
    tt <- t.test(group_6_s[,i],group_6_b[,i],paired=TRUE, var.equal = FALSE)
    group_6_antera_only_t_test[[n]] <- colnames(group_6_b[i])
    n <- n+1
    group_6_antera_only_t_test[[n]] <- tt

}

### color palette to use

group.colors <- c("pigmentation_Average" = "#db23b3", 
    "pigmentation.uniformity_average" = "#a3398c", 
    "redness_Average" ="#e67873", 
    "redness_uniformity_Average" = "#e03e36", 
    "texture_Average"= "#cfaec0", 
    "volumes_up_volum_Average"="#3767ad",
    "volumes_up_area_Average"="#6a8ec4",
    "volumnes_down_volume_Average"="#0d397a",
    "volumes_down_area_Average"="#597299",
    "pores_mean_volume_Average"="#27b06e",
    "pores_mean_area_Average"="#6da88c",
    "pores_count_Average"="#0c3b24",              
    "pores_index_Average"="#3e6150",
    "fineliness_width_Average"="#d8e619",
    "fineliness_depth_Average"="#949e05",
    "fineliness_count_Average"="#d1d68b", 
    "fineliness_index_Average"="#d6d9ab",
    "wrinkles_width_Average"="#7cebe9",
    "wellness_depth_Average"="#036362",
    "wrinkes_count_Average"="#9fd6d5",
    "wrinkles_index_Average"="#416363",
    "folds_width_Average"="#504163",
    "folds_depth_Average"="#866aab",
    "folds_count_Average"="#3f2c57",
    "folds_indes_Average"="#401775")


## see if the Antera data are different for each of the groups
cheek_antara_df <- rbind(cheek_skinome_antara_df_2,cheek_benchmark_antara_df_2)

## the groupings were done above


group_1_antera <- filter(cheek_antara_df,subject %in% group_1)
group_2_antera <- filter(cheek_antara_df,subject %in% group_2)
group_5_antera <- filter(cheek_antara_df,subject %in% group_5)
group_6_antera <- filter(cheek_antara_df,subject %in% group_6)

group_1_antera <- group_1_antera[,-c(2,3)]
group_2_antera <- group_2_antera[,-c(2,3)]
group_5_antera <- group_5_antera[,-c(2,3)]
group_6_antera <- group_6_antera[,-c(2,3)]

antera_log_group_1 <- gather(group_1_antera,"Antera","abundance",-sub_detail)                    
antera_log_group_2 <- gather(group_2_antera,"Antera","abundance",-sub_detail)                    
antera_log_group_5 <- gather(group_5_antera,"Antera","abundance",-sub_detail)                    
antera_log_group_6 <- gather(group_6_antera,"Antera","abundance",-sub_detail)                    



group_1_antera_plot <- ggplot(antera_log_group_1, aes(x=sub_detail, y=abundance, fill = Antera)) +
 # geom_col() +
  geom_bar(position="fill",stat="identity") +
  labs(title = "Antea variables group A") +
  scale_fill_manual(values = group.colors) +
  theme(
        axis.text.x=element_text(angle = 90, hjust = 1,size=10),
       axis.ticks.x=element_blank())
ggsave(filename = "/PATH/group_A_antera_plot.pdf", plot = group_1_antera_plot, width = 12, height = 8, dpi = 600)

#####################
#####################
group_2_antera_plot <- ggplot(antera_log_group_2, aes(x=sub_detail, y=abundance, fill = Antera)) +
 # geom_col() +
  geom_bar(position="fill",stat="identity") +
  labs(title = "Antea variables gorup B") +
  scale_fill_manual(values = group.colors) +
  theme(
        axis.text.x=element_text(angle = 90, hjust = 1,size=10),
       axis.ticks.x=element_blank())
ggsave(filename = "/PATH/group_B_antera_plot.pdf", plot = group_2_antera_plot, width = 12, height = 8, dpi = 600)

#####################
#####################
group_5_antera_plot <- ggplot(antera_log_group_5, aes(x=sub_detail, y=abundance, fill = Antera)) +
 # geom_col() +
  geom_bar(position="fill",stat="identity") +
  labs(title = "Antea variables group E") +
  scale_fill_manual(values = group.colors) +
  theme(
        axis.text.x=element_text(angle = 90, hjust = 1,size=10),
       axis.ticks.x=element_blank())
ggsave(filename = "/PATH/group_E_antera_plot.pdf", plot = group_5_antera_plot, width = 12, height = 8, dpi = 600)

#####################
#####################
group_6_antera_plot <- ggplot(antera_log_group_6, aes(x=sub_detail, y=abundance, fill = Antera)) +
 # geom_col() +
  geom_bar(position="fill",stat="identity") +
  labs(title = "Antea variables group C") +
  scale_fill_manual(values = group.colors) +
  theme(
        axis.text.x=element_text(angle = 90, hjust = 1,size=10),
       axis.ticks.x=element_blank())
ggsave(filename = "/PATH/group_C_antera_plot.pdf", plot = group_6_antera_plot, width = 12, height = 8, dpi = 600)




## separating into time points
benchmark_taxa_clr_T1 <-  filter(benchmark_taxa_clr, Timepoint %in% c("T1"))
benchmark_taxa_clr_T2 <-  filter(benchmark_taxa_clr, Timepoint %in% c("T2"))

### calculating delta CLR

benchmark_taxa_delta_CLR <- benchmark_taxa_clr_T2[,c(3:ncol(benchmark_taxa_clr_T2))] - benchmark_taxa_clr_T1[,c(3:ncol(benchmark_taxa_clr_T1))]

benchmark_taxa_delta_CLR <- cbind(benchmark_taxa_clr_T2$sub_detail,benchmark_taxa_delta_CLR)
                                  
remove_last_char_and_add_suffix <- function(x) {
  substr(x, 1, nchar(x) - 1)  # Remove last character
}

benchmark_taxa_delta_CLR[,1] <- paste0(remove_last_char_and_add_suffix(benchmark_taxa_delta_CLR[,1]), "")
     

names(benchmark_taxa_delta_CLR)[names(benchmark_taxa_delta_CLR) == 'benchmark_taxa_clr_T2$sub_detail'] <- 'sub_detail'

## is the CLR significant

benchmark_dclr_wilcox_df <- NULL
benchmark_dclr_t_df <- NULL

for (i in 2:ncol(benchmark_taxa_delta_CLR)) {

    wilcoxtest <- wilcox.test(benchmark_taxa_delta_CLR[,i], mu = 0)
    ttest <- t.test(benchmark_taxa_delta_CLR[,i], mu = 0)
    wt <- wilcoxtest$p.value
    tt <- ttest$p.value
    row_w <- c(colnames(benchmark_taxa_delta_CLR)[i],wt)
    row_t <- c(colnames(benchmark_taxa_delta_CLR)[i],tt)

    benchmark_dclr_wilcox_df <- rbind(benchmark_dclr_wilcox_df,row_w)
    benchmark_dclr_t_df <- rbind(benchmark_dclr_t_df,row_t)
}
benchmark_dclr_wilcox_df <- data.frame(benchmark_dclr_wilcox_df)
benchmark_dclr_t_df <- data.frame(benchmark_dclr_t_df)



## separating into time points
skinome_taxa_clr_T1 <-  filter(skinome_taxa_clr, Timepoint %in% c("T1"))
skinome_taxa_clr_T2 <-  filter(skinome_taxa_clr, Timepoint %in% c("T2"))

### calculating delta CLR

skinome_taxa_delta_CLR <- skinome_taxa_clr_T2[,c(3:ncol(skinome_taxa_clr_T2))] - skinome_taxa_clr_T1[,c(3:ncol(skinome_taxa_clr_T1))]

skinome_taxa_delta_CLR <- cbind(skinome_taxa_clr_T2$sub_detail,skinome_taxa_delta_CLR)
                                  
remove_last_char_and_add_suffix <- function(x) {
  substr(x, 1, nchar(x) - 1)  # Remove last character
}

skinome_taxa_delta_CLR[,1] <- paste0(remove_last_char_and_add_suffix(skinome_taxa_delta_CLR[,1]), "")
     

names(skinome_taxa_delta_CLR)[names(skinome_taxa_delta_CLR) == 'skinome_taxa_clr_T2$sub_detail'] <- 'sub_detail'

## is the CLR significant

skinome_dclr_wilcox_df <- NULL
skinome_dclr_t_df <- NULL

for (i in 2:ncol(skinome_taxa_delta_CLR)) {

    wilcoxtest <- wilcox.test(skinome_taxa_delta_CLR[,i], mu = 0)
    ttest <- t.test(skinome_taxa_delta_CLR[,i], mu = 0)
    wt <- wilcoxtest$p.value
    tt <- ttest$p.value
    row_w <- c(colnames(skinome_taxa_delta_CLR)[i],wt)
    row_t <- c(colnames(skinome_taxa_delta_CLR)[i],tt)

    skinome_dclr_wilcox_df <- rbind(skinome_dclr_wilcox_df,row_w)
    skinome_dclr_t_df <- rbind(skinome_dclr_t_df,row_t)
}
skinome_dclr_wilcox_df <- data.frame(skinome_dclr_wilcox_df)
skinome_dclr_t_df <- data.frame(skinome_dclr_t_df)



### will use these at a later point in the analysis.
sig_dclr_skinome_wilcox <- which(skinome_dclr_wilcox_df$X2 < 0.05)
sig_dclr_benchmark_wilcox <- which(benchmark_dclr_wilcox_df$X2 < 0.05)

## building this dataframe with all entries as numeric and changing the sample name to row names so this way
## we will have a numeric dataframe after transposing.
skinome_taxa_delta_CLR_2 <- skinome_taxa_delta_CLR[,-c(1,2,3)]
rownames(skinome_taxa_delta_CLR_2) <- skinome_taxa_delta_CLR[,1]

### transposing
skinome_taxa_delta_CLR_t <- t(skinome_taxa_delta_CLR_2)
skinome_taxa_delta_CLR_t <- data.frame(skinome_taxa_delta_CLR_t)


## summing the rows
skinome_taxa_delta_CLR_t$sum_species <- rowSums(skinome_taxa_delta_CLR_t[,1:ncol(skinome_taxa_delta_CLR_t)])
skinome_taxa_delta_CLR_t <- skinome_taxa_delta_CLR_t[order(skinome_taxa_delta_CLR_t$sum_species, decreasing = TRUE),]

## top 20
skinome_taxa_delta_CLR_top_20 <- skinome_taxa_delta_CLR_t[1:20,]

## bottom 20
skinome_taxa_delta_CLR_bottom_20 <- skinome_taxa_delta_CLR_t[362:382,]

## combining them
skinome_taxa_delta_CLR_most_changed <- rbind(skinome_taxa_delta_CLR_top_20,skinome_taxa_delta_CLR_bottom_20)

## removing the sum_species column



skinome_taxa_delta_CLR_most_changed <- skinome_taxa_delta_CLR_most_changed[ , -which(names(skinome_taxa_delta_CLR_most_changed) %in% c("sum_species"))]

### shortening the names so they are not too long

species_names <- rownames(skinome_taxa_delta_CLR_most_changed)

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    

                    
rownames(skinome_taxa_delta_CLR_most_changed) <- sample_ID_t$X2
                    
                    

### turning into long format for plotting

skinome_taxa_delta_CLR_most_changed$species <- rownames(skinome_taxa_delta_CLR_most_changed)
skinome_delta_clr_changed_gather <- gather(skinome_taxa_delta_CLR_most_changed,"subject","delta_clr",-species)

### building heatmap
heatmap_plot <- ggplot(skinome_delta_clr_changed_gather, aes(x = subject, y = species, fill = delta_clr)) +
  geom_tile(height=1,width = 1,color="white") +
  scale_fill_gradient(low = "white", high = "blue") +  # Adjust the color scale as needed
  theme_minimal() +
  labs(title = "skinome most changed spcies", x = "Sample", y = "Taxon") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),axis.text.y = element_text(size = 6)) 
#ggsave(filename = "/PATH/skinome_delta_clr_changed_heatmap.pdf", plot = heatmap_plot, bg="white",width = 12, height = 8, dpi = 600)



## building this dataframe with all entries as numeric and changing the sample name to row names so this way
## we will have a numeric dataframe after transposing.
benchmark_taxa_delta_CLR_2 <- benchmark_taxa_delta_CLR[,-c(1,2,3)]
rownames(benchmark_taxa_delta_CLR_2) <- benchmark_taxa_delta_CLR[,1]

### transposing
benchmark_taxa_delta_CLR_t <- t(benchmark_taxa_delta_CLR_2)
benchmark_taxa_delta_CLR_t <- data.frame(benchmark_taxa_delta_CLR_t)

## summing the rows
benchmark_taxa_delta_CLR_t$sum_species <- rowSums(benchmark_taxa_delta_CLR_t[,1:ncol(benchmark_taxa_delta_CLR_t)])
benchmark_taxa_delta_CLR_t <- benchmark_taxa_delta_CLR_t[order(benchmark_taxa_delta_CLR_t$sum_species, decreasing = TRUE),]

## top 20
benchmark_taxa_delta_CLR_top_20 <- benchmark_taxa_delta_CLR_t[1:20,]

## bottom 20
benchmark_taxa_delta_CLR_bottom_20 <- benchmark_taxa_delta_CLR_t[362:382,]

## combining them
benchmark_taxa_delta_CLR_most_changed <- rbind(benchmark_taxa_delta_CLR_top_20,benchmark_taxa_delta_CLR_bottom_20)

## removing the sum_species column


benchmark_taxa_delta_CLR_most_changed <- benchmark_taxa_delta_CLR_most_changed[ , -which(names(benchmark_taxa_delta_CLR_most_changed) %in% c("sum_species"))]


### fixing up the names so they're not long

species_names <- rownames(benchmark_taxa_delta_CLR_most_changed)

sample_ID <- lapply(species_names, function(x) str_split(x,"g__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
                    
rownames(benchmark_taxa_delta_CLR_most_changed) <- sample_ID_t$X2
                    

### turning into long format for plotting

benchmark_taxa_delta_CLR_most_changed$species <- rownames(benchmark_taxa_delta_CLR_most_changed)
benchmark_delta_clr_changed_gather <- gather(benchmark_taxa_delta_CLR_most_changed,"subject","delta_clr",-species)
benchmark_delta_clr_changed_gather

### building heatmap
heatmap_plot <- ggplot(benchmark_delta_clr_changed_gather, aes(x = subject, y = species, fill = delta_clr)) +
  geom_tile(width = 1, height = 1, color = "white") +  # Adjust the width and height as needed
  scale_fill_gradient(low = "white", high = "blue") +
  theme_minimal() +
  labs(title = "Benchmark Most Changed Species", x = "Sample", y = "Taxon") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),axis.text.y = element_text(size = 6)) 
#ggsave(filename = "/PATH/benchmark_delta_clr_changed_heatmap.pdf", plot = heatmap_plot,bg="white", width = 12, height = 8, dpi = 600)


## benchmark

sample_full_names <- benchmark_taxa_delta_CLR$sub_detail
sample_IDs <- lapply(sample_full_names, function(x) str_split(x,"_"))
sample_IDs <- data.frame(sample_IDs)
                                 
sample_IDs_2 <- t(sample_IDs)
sample_IDs_2 <- data.frame(sample_IDs_2)

benchmark_taxa_delta_CLR$subject <-  sample_IDs_2$X1
benchmark_taxa_delta_CLR <- benchmark_taxa_delta_CLR %>% relocate(subject, .after=sub_detail)                     
                     
benchmark_taxa_delta_CLR$Treatment <- sample_IDs_2$X2
benchmark_taxa_delta_CLR <- benchmark_taxa_delta_CLR %>% relocate(Treatment, .after=subject)

                     
## skinome

sample_full_names <- skinome_taxa_delta_CLR$sub_detail
sample_IDs <- lapply(sample_full_names, function(x) str_split(x,"_"))
sample_IDs <- data.frame(sample_IDs)
                                 
sample_IDs_2 <- t(sample_IDs)
sample_IDs_2 <- data.frame(sample_IDs_2)

skinome_taxa_delta_CLR$subject <-  sample_IDs_2$X1
skinome_taxa_delta_CLR <- skinome_taxa_delta_CLR %>% relocate(subject, .after=sub_detail)                     
                     
skinome_taxa_delta_CLR$Treatment <- sample_IDs_2$X2
skinome_taxa_delta_CLR <- skinome_taxa_delta_CLR %>% relocate(Treatment, .after=subject)


                     
                     
### combining them.
taxa_deltaCLR <- rbind(skinome_taxa_delta_CLR,benchmark_taxa_delta_CLR)

cheek_antera_deltaT_2 <- cheek_antera_deltaT[,c(1,4:28)]

taxa_antera_CLR_dT <- merge(taxa_deltaCLR,cheek_antera_deltaT_2,by="sub_detail")
                     

### choosing the samples that are together

skinome_dclr_wilcox_sig_species <- skinome_dclr_wilcox_df[sig_dclr_skinome_wilcox,]

benchmark_dclr_wilcox_sig_species <- benchmark_dclr_wilcox_df[sig_dclr_benchmark_wilcox,]

### extracting the organisms that are relatively abundance different between the two


benchmark_sig_list <- c("sub_detail","Timepoint",benchmark_dclr_wilcox_sig_species$X1)
benchmark_taxa_ra_sig <- benchmark_taxa_ra[,benchmark_sig_list]
benchmark_taxa_clr_sig <- benchmark_taxa_clr[,benchmark_sig_list]


skinome_sig_list <- c("sub_detail","Timepoint",skinome_dclr_wilcox_sig_species$X1)
skinome_taxa_ra_sig <- skinome_taxa_ra[,skinome_sig_list]
skinome_taxa_clr_sig <- skinome_taxa_clr[,skinome_sig_list]



### skinome
### fixing the taxa names
skinome_taxa_ra_sig_2 <- skinome_taxa_ra_sig
species_names <- colnames(skinome_taxa_ra_sig)

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
colnames(skinome_taxa_ra_sig_2) <- sample_ID_t$X2
                    
skinome_taxa_ra_sig_2 <- skinome_taxa_ra_sig_2[,-2]
                    
### prepping dataframe
                    
skinome_taxa_ra_sig_gather <- gather(skinome_taxa_ra_sig_2,taxon,relative_abundance,-sub_detail)
                    

### benchmark
### fixing the taxa names
benchmark_taxa_ra_sig_2 <- benchmark_taxa_ra_sig
species_names <- colnames(benchmark_taxa_ra_sig)

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
colnames(benchmark_taxa_ra_sig_2) <- sample_ID_t$X2
                    
benchmark_taxa_ra_sig_2 <- benchmark_taxa_ra_sig_2[,-2]
                    
### prepping dataframe
                    
benchmark_taxa_ra_sig_gather <- gather(benchmark_taxa_ra_sig_2,taxon,relative_abundance,-sub_detail)
                                        

## bubble
bubble_plot <- ggplot(skinome_taxa_ra_sig_gather, aes(x = sub_detail, y = taxon, size = relative_abundance, color = taxon)) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 8)) +  # Adjust the size range as needed
#  scale_color_manual(values = c("black","orange","green")) +  # Set colors for negative and positive
  labs(title = "skinome significantly changed species", x = "Sample", y = "Taxa", size = "relative abundance") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),axis.text.y = element_text(size = 6))
ggsave(filename = "/PATH/wilcox_significant_deltaCLR_ra_skinome_bubbleplot.png", plot = bubble_plot, width = 12, height = 8, dpi = 600)

### heatmap
heatmap_plot <- ggplot(skinome_taxa_ra_sig_gather, aes(x = sub_detail, y = taxon, fill = relative_abundance)) +
  geom_tile(width = 3,color="white") +
  scale_fill_gradient(low = "light blue", high = "black") +  # Adjust the color scale as needed
  theme_minimal() +
  labs(title = "skinome significantly changed species", x = "Sample", y = "Taxon") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),axis.text.y = element_text(size = 6)) 
ggsave(filename = "/PATH/wilcox_significant_deltaCLR_ra_skinome_heatmap.png", plot = heatmap_plot, width = 12, height = 8, dpi = 600)


bubble_plot <- ggplot(benchmark_taxa_ra_sig_gather, aes(x = sub_detail, y = taxon, size = relative_abundance, color = taxon)) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 8)) +  # Adjust the size range as needed
#  scale_color_manual(values = c("black","orange","green")) +  # Set colors for negative and positive
  labs(title = "benchmark significantly changed species", x = "Sample", y = "Taxa", size = "relative abundance") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),axis.text.y = element_text(size = 12))
ggsave(filename = "/PATH/wilcox_significant_deltaCLR_ra_benchmark_bubbleplot.png", plot = bubble_plot, width = 12, height = 8, dpi = 600)
 
### heatmap
heatmap_plot <- ggplot(benchmark_taxa_ra_sig_gather, aes(x = sub_detail, y = taxon, fill = relative_abundance)) +
  geom_tile(width = 3,color="white") +
  scale_fill_gradient(low = "light blue", high = "black") +  # Adjust the color scale as needed
  theme_minimal() +
  labs(title = "benchmark significantly changed species", x = "Sample", y = "Taxon") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/wilcox_significant_deltaCLR_ra_benchmark_heatmap.png", plot = heatmap_plot, width = 12, height = 8, dpi = 600)



### skinome
### fixing the taxa names
skinome_taxa_clr_sig_2 <- skinome_taxa_clr_sig
species_names <- colnames(skinome_taxa_clr_sig)

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
colnames(skinome_taxa_clr_sig_2) <- sample_ID_t$X2
                    
skinome_taxa_clr_sig_2 <- skinome_taxa_clr_sig_2[,-2]
                    
### prepping datafclrme
                    
skinome_taxa_clr_sig_gather <- gather(skinome_taxa_clr_sig_2,taxon,relative_abundance,-sub_detail)
                    

### benchmark
### fixing the taxa names
benchmark_taxa_clr_sig_2 <- benchmark_taxa_clr_sig
species_names <- colnames(benchmark_taxa_clr_sig)

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
colnames(benchmark_taxa_clr_sig_2) <- sample_ID_t$X2
                    
benchmark_taxa_clr_sig_2 <- benchmark_taxa_clr_sig_2[,-2]
                    
### prepping datafclrme
                    
benchmark_taxa_clr_sig_gather <- gather(benchmark_taxa_clr_sig_2,taxon,relative_abundance,-sub_detail)
                                        

#skinome
bubble_plot <- ggplot(skinome_taxa_clr_sig_gather, aes(x = sub_detail, y = taxon, size = relative_abundance, color = taxon)) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
#  scale_color_manual(values = c("black","orange","green")) +  # Set colors for negative and positive
  labs(title = "skinome significantly changed species", x = "Sample", y = "Taxa", size = "relative abundance") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),axis.text.y = element_text(size = 6))
#ggsave(filename = "/PATH/wilcox_significant_deltaCLR_clr_skinome_bubbleplot.png", plot = bubble_plot, width = 12, height = 8, dpi = 600)
 
# benchmark
bubble_plot <- ggplot(benchmark_taxa_clr_sig_gather, aes(x = sub_detail, y = taxon, size = relative_abundance, color = taxon)) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
#  scale_color_manual(values = c("black","orange","green")) +  # Set colors for negative and positive
  labs(title = "benchmark significantly changed species", x = "Sample", y = "Taxa", size = "relative abundance") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),axis.text.y = element_text(size = 12))
#ggsave(filename = "/PATH/wilcox_significant_deltaCLR_clr_benchmark_bubbleplot.png", plot = bubble_plot, width = 12, height = 8, dpi = 600)


### heatmap
heatmap_plot <- ggplot(benchmark_taxa_clr_sig_gather, aes(x = sub_detail, y = taxon, fill = relative_abundance)) +
  geom_tile(width = 3,color="white") +
  scale_fill_gradient(low = "light blue", high = "black") +  # Adjust the color scale as needed
  theme_minimal() +
  labs(title = "benchmark significantly changed species", x = "Sample", y = "Taxon") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/wilcox_significant_deltaCLR_clr_benchmark_heatmap.png", plot = heatmap_plot, width = 12, height = 8, dpi = 600)



benchmark_taxa_count_ancombc <- benchmark_taxa_count[,-c(1,2)]
rownames(benchmark_taxa_count_ancombc) <- benchmark_taxa_ra$sub_detail
benchmark_taxa_count_ancombc <- as.matrix(benchmark_taxa_count_ancombc)

cheek_benchmark_antara_df_2_ancombc <- cheek_benchmark_antara_df_2[,-c(1)]
rownames(cheek_benchmark_antara_df_2_ancombc) <- cheek_benchmark_antara_df_2[,1]

SMP_b <- sample_data(cheek_benchmark_antara_df_2_ancombc)
OTU_b <- otu_table(benchmark_taxa_count_ancombc, taxa_are_rows = FALSE) 
      
b_phylo_object <- phyloseq(SMP_b,OTU_b)

### Now, building the tree summarized experiment from the phyloseq 
## object that I made in the previous sections of this file.

b_tse = mia::makeTreeSummarizedExperimentFromPhyloseq(b_phylo_object)


output_ancombc2_b_pigmentation_average = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "pigmentation_average + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_pigmentation_average$res,"/PATH/output_ancombc2_b_pigmentation_average.csv")

output_ancombc2_b_pigmentation_uniformity = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "pigmentation_uniformity + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_pigmentation_uniformity$res,"/PATH/output_ancombc2_b_pigmentation_uniformity.csv")

output_ancombc2_b_Redness_Average = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "Redness_Average + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                 alpha = 0.1)
write.csv(output_ancombc2_b_Redness_Average$res,"/PATH/output_ancombc2_b_Redness_Average.csv")

output_ancombc2_b_Redness_uniformity = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "Redness_uniformity + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_Redness_uniformity$res,"/PATH/output_ancombc2_b_Redness_uniformity.csv")

output_ancombc2_b_texture = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "texture + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_texture$res,"/PATH/output_ancombc2_b_texture.csv")

output_ancombc2_b_volumes_up_volume = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "volumes_up_volume + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_volumes_up_volume$res,"/PATH/output_ancombc2_b_volumes_up_volume.csv")

output_ancombc2_b_volumes_up_area = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "volumes_up_area + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_volumes_up_area$res,"/PATH/output_ancombc2_b_volumes_up_area.csv")

output_ancombc2_b_volumes_down_volume = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "volumes_down_volume + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_volumes_down_volume$res,"/PATH/output_ancombc2_b_volumes_down_volume.csv")

output_ancombc2_b_volumes_down_area = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "volumes_down_area + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_volumes_down_area$res,"/PATH/output_ancombc2_b_volumes_down_area.csv")

output_ancombc2_b_pores_mean_volume = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "pores_mean_volume + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_pores_mean_volume$res,"/PATH/output_ancombc2_b_pores_mean_volume.csv")

output_ancombc2_b_pores_mean_area = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "pores_mean_area + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_pores_mean_area$res,"/PATH/output_ancombc2_b_pores_mean_area.csv")

output_ancombc2_b_pores_count = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "pores_count + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_pores_count$res,"/PATH/output_ancombc2_b_pores_count.csv")

output_ancombc2_b_pores_index = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "pores_index + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_pores_index$res,"/PATH/output_ancombc2_b_pores_index.csv")

output_ancombc2_b_fineliness_width = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "fineliness_width + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_fineliness_width$res,"/PATH/output_ancombc2_b_fineliness_width.csv")

output_ancombc2_b_fineliness_Depth = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "fineliness_Depth + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_fineliness_Depth$res,"/PATH/output_ancombc2_b_fineliness_Depth.csv")

output_ancombc2_b_fineliness_count = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "fineliness_count + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_fineliness_count$res,"/PATH/output_ancombc2_b_fineliness_count.csv")

output_ancombc2_b_fineliness_index = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "fineliness_index + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_fineliness_index$res,"/PATH/output_ancombc2_b_fineliness_index.csv")

output_ancombc2_b_wrinkles_width = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "wrinkles_width + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_wrinkles_width$res,"/PATH/output_ancombc2_b_wrinkles_width.csv")

output_ancombc2_b_wrinkles_depth = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "wrinkles_depth + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_wrinkles_depth$res,"/PATH/output_ancombc2_b_wrinkles_depth.csv")

output_ancombc2_b_wrinkles_count = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "wrinkles_count + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_wrinkles_count$res,"/PATH/output_ancombc2_b_wrinkles_count.csv")

output_ancombc2_b_wrinkles_index = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "wrinkles_index + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_wrinkles_index$res,"/PATH/output_ancombc2_b_wrinkles_index.csv")

output_ancombc2_b_folds_width = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "folds_width + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_folds_width$res,"/PATH/output_ancombc2_b_folds_width.csv")

output_ancombc2_b_folds_depth = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "folds_depth + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_folds_depth$res,"/PATH/output_ancombc2_b_folds_depth.csv")

output_ancombc2_b_folds_count = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "folds_count + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_folds_count$res,"/PATH/output_ancombc2_b_folds_count.csv")

output_ancombc2_b_folds_index = ancombc2(data = b_tse, assay_name = "counts",
                  fix_formula = "folds_index + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)
write.csv(output_ancombc2_b_folds_index$res,"/PATH/output_ancombc2_b_folds_index.csv")



skinome_taxa_ra_ancombc <- skinome_taxa_ra[,-c(1,2)]
rownames(skinome_taxa_ra_ancombc) <- skinome_taxa_ra$sub_detail
skinome_taxa_ra_ancombc <- as.matrix(skinome_taxa_ra_ancombc)

cheek_skinome_antara_df_2_ancombc <- cheek_skinome_antara_df_2[,-c(1)]
rownames(cheek_skinome_antara_df_2_ancombc) <- cheek_skinome_antara_df_2[,1]

SMP_s <- sample_data(cheek_skinome_antara_df_2_ancombc)
OTU_s <- otu_table(skinome_taxa_ra_ancombc, taxa_are_rows = FALSE) 
      
s_phylo_object <- phyloseq(SMP_s,OTU_s)

### Now, building the tree summarized experiment from the phyloseq 
## object that I made in the previous sections of this file.

s_tse = mia::makeTreeSummarizedExperimentFromPhyloseq(s_phylo_object)

output_ancombc2_s_pigmentation_average = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "pigmentation_average + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_pigmentation_average$res,"/PATH/output_ancombc2_s_pigmentation_average.csv")

output_ancombc2_s_pigmentation_uniformity = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "pigmentation_uniformity + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_pigmentation_uniformity$res,"/PATH/output_ancombc2_s_pigmentation_uniformity.csv")


output_ancombc2_s_Redness_Average = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "Redness_Average + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_Redness_Average$res,"/PATH/output_ancombc2_s_Redness_Average.csv")

output_ancombc2_s_Redness_uniformity = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "Redness_uniformity + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_Redness_uniformity$res,"/PATH/output_ancombc2_s_Redness_uniformity.csv")


output_ancombc2_s_texture = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "texture + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_texture$res,"/PATH/output_ancombc2_s_texture.csv")


output_ancombc2_s_volumes_up_volume = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "volumes_up_volume + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_volumes_up_volume$res,"/PATH/output_ancombc2_s_volumes_up_volume.csv")


output_ancombc2_s_volumes_up_area = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "volumes_up_area + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_volumes_up_area$res,"/PATH/output_ancombc2_s_volumes_up_area.csv")


output_ancombc2_s_volumes_down_volume = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "volumes_down_volume + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_volumes_down_volume$res,"/PATH/output_ancombc2_s_volumes_down_volume.csv")


output_ancombc2_s_volumes_down_area = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "volumes_down_area + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_volumes_down_area$res,"/PATH/output_ancombc2_s_volumes_down_area.csv")


output_ancombc2_s_pores_mean_volume = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "pores_mean_volume + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_pores_mean_volume$res,"/PATH/output_ancombc2_s_pores_mean_volume.csv")


output_ancombc2_s_pores_mean_area = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "pores_mean_area + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_pores_mean_area$res,"/PATH/output_ancombc2_s_pores_mean_area.csv")


output_ancombc2_s_pores_count = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "pores_count + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_pores_count$res,"/PATH/output_ancombc2_s_pores_count.csv")


output_ancombc2_s_pores_index = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "pores_index + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_pores_index$res,"/PATH/output_ancombc2_s_pores_index.csv")


output_ancombc2_s_fineliness_width = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "fineliness_width + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_fineliness_width$res,"/PATH/output_ancombc2_s_fineliness_width.csv")


output_ancombc2_s_fineliness_Depth = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "fineliness_Depth + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_fineliness_Depth$res,"/PATH/output_ancombc2_s_fineliness_Depth.csv")


output_ancombc2_s_fineliness_count = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "fineliness_count + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_fineliness_count$res,"/PATH/output_ancombc2_s_fineliness_count.csv")


output_ancombc2_s_fineliness_index = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "fineliness_index + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_fineliness_index$res,"/PATH/output_ancombc2_s_fineliness_index.csv")


output_ancombc2_s_wrinkles_width = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "wrinkles_width + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_wrinkles_width$res,"/PATH/output_ancombc2_s_wrinkles_width.csv")


output_ancombc2_s_wrinkles_depth = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "wrinkles_depth + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_wrinkles_depth$res,"/PATH/output_ancombc2_s_wrinkles_depth.csv")


output_ancombc2_s_wrinkles_count = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "wrinkles_count + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_wrinkles_count$res,"/PATH/output_ancombc2_s_wrinkles_count.csv")


output_ancombc2_s_wrinkles_index = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "wrinkles_index + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_wrinkles_index$res,"/PATH/output_ancombc2_s_wrinkles_index.csv")


output_ancombc2_s_folds_width = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "folds_width + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_folds_width$res,"/PATH/output_ancombc2_s_folds_width.csv")


output_ancombc2_s_folds_depth = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "folds_depth + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_folds_depth$res,"/PATH/output_ancombc2_s_folds_depth.csv")


output_ancombc2_s_folds_count = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "folds_count + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_folds_count$res,"/PATH/output_ancombc2_s_folds_count.csv")


output_ancombc2_s_folds_index = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "folds_index + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_s_folds_index$res,"/PATH/output_ancombc2_s_folds_index.csv")

output_ancombc2_s_pores_index = ancombc2(data = s_tse, assay_name = "counts",
                  fix_formula = "pores_index + Timepoint + subject", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

### reading in the ancombc files for all of them files
 

ancombc_input_files_csv <- list.files(path="/PATH", pattern=".csv", all.files=T, full.names=T)

for (files in ancombc_input_files_csv) {
    
    file_name <-  str_split(files,"/")
    file_name <- data.frame(file_name)
    file_name_2 <- str_split(file_name[8,],".csv")
    file_name_2 <- data.frame(file_name_2)
    name <- paste(file_name_2[1,],"",sep="")
    print(name)
    csv_file <- read.csv(files,sep=",")
    csv_file <- csv_file[,-c(1)]
    assign(name,csv_file)
}



silva_ra_combined_clusters_2 <- silva_ra_combined_clusters
silva_ra_combined_clusters_2$X <- rownames(silva_ra_combined_clusters_2)

# Reordering columns to have 'RowNames' at the beginning
silva_ra_combined_clusters_2 <- silva_ra_combined_clusters_2[c('X', names(silva_ra_combined_clusters_2)[names(silva_ra_combined_clusters_2) != 'X'])]

silva_ra_combined_clusters_2 <- silva_ra_combined_clusters_2[order(silva_ra_combined_clusters_2$X,decreasing=TRUE),]

silva_ra_combined_clusters_2$treatment <- str_extract(silva_ra_combined_clusters_2$X, "[bs]")

# Print the result
silva_ra_combined_clusters_2 <- silva_ra_combined_clusters_2 %>%
  mutate(timepoint = case_when(
    str_detect(X, "8") ~ "T2",
    str_detect(X, "5") ~ "T1",
    TRUE ~ NA_character_
  ))

combined_combined_clusters_otu <- silva_ra_combined_clusters_2[,-c(1,2,385,386)]
rownames(combined_combined_clusters_otu) <- silva_ra_combined_clusters_2$X
combined_combined_clusters_otu <- as.matrix(combined_combined_clusters_otu)

combined_combined_clusters_smp <- silva_ra_combined_clusters_2[,c(385,386)]
rownames(combined_combined_clusters_smp) <- silva_ra_combined_clusters_2$X

SMP_b_s <- sample_data(combined_combined_clusters_smp)
OTU_b_s <- otu_table(combined_combined_clusters_otu, taxa_are_rows = FALSE) 
      
bs_phylo_object <- phyloseq(SMP_b_s,OTU_b_s)

### Now, building the tree summarized experiment from the phyloseq 
## object that I made in the previous sections of this file.

bs_tse = mia::makeTreeSummarizedExperimentFromPhyloseq(bs_phylo_object)

output_ancombc2_bs_timepoint = ancombc2(data = bs_tse, assay_name = "counts",
                  fix_formula = "timepoint + treatment", verbose = TRUE, p_adj_method="BH",group = NULL,struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.1)

write.csv(output_ancombc2_bs_timepoint$res,"/PATH/output_ancombc2_b_s_timepoint_treatment_combined_clusters.csv")



output_ancombc2_bs_timepoint_A <- read.csv("/PATH/output_ancombc2_b_s_timepoint_treatment_cluster_A.csv",sep=",")
output_ancombc2_bs_timepoint_B <- read.csv("/PATH/output_ancombc2_b_s_timepoint_treatment_cluster_B.csv",sep=",")
output_ancombc2_bs_timepoint_C <- read.csv("/PATH/output_ancombc2_b_s_timepoint_treatment_cluster_C.csv",sep=",")
output_ancombc2_bs_timepoint_E <- read.csv("/PATH/output_ancombc2_b_s_timepoint_treatment_cluster_E.csv",sep=",")


output_ancombc2_bs_timepoint_clusters_combined <- rbind(output_ancombc2_bs_timepoint_A,output_ancombc2_bs_timepoint_B,
                                                        output_ancombc2_bs_timepoint_C,output_ancombc2_bs_timepoint_E)

lfc_high_low <- output_ancombc2_bs_timepoint_clusters_combined[which(output_ancombc2_bs_timepoint_clusters_combined$lfc_treatments < -1.5 | output_ancombc2_bs_timepoint_clusters_combined$lfc_treatments > 1.5),]
lfc_high_low_sig <- lfc_high_low[which(lfc_high_low$p_treatments < 0.05),]

unique_data <- distinct(lfc_high_low, taxon, .keep_all = TRUE)



## first changing names
taxon_names <- unique_data[,c(2)]
taxon_names <- data.frame(taxon_names)
tax_IDs <- lapply(taxon_names, function(x) str_split(x,".g__"))
tax_IDs <- data.frame(tax_IDs)
tax_IDs_t <- t(tax_IDs)
tax_IDs_t <- data.frame(tax_IDs_t)   
unique_data$species <- tax_IDs_t$X2

volcano_plot <- ggplot(unique_data, aes(x = lfc_treatments, y = -log10(p_treatments), color = p_treatments < 0.05)) +
     geom_point() +
     scale_color_manual(values = c("red", "black")) +
     labs(title = "Volcano Plot differentially abundant between skinome and benchmark",
          x = "Log Fold Change",
          y = "-log10(p-value)") +
     theme(legend.position = "none") +  
     geom_text(data = subset(unique_data, p_treatments < 0.05),
                   aes(label = species), nudge_y = 0.5, nudge_x = -0.5, color = "blue",size=3)

ggsave(filename = "/PATH/output_ancombc2_bs_timepoint_clusters_combined_volcano.pdf", plot = volcano_plot, width = 12, height = 8, dpi = 600)



### taken the change into consideration

taxa_antera_species <- taxa_antera_CLR_dT[,c(4:385)]

taxa_antera_species <- as.matrix(taxa_antera_species)

taxa_antera_metadata <- taxa_antera_CLR_dT[,c(386:410)]
taxa_antera_metadata <- as.matrix(taxa_antera_metadata)


#### gonna do a spearman for each separately.
cheek_skinome_antara_T1 <- filter(cheek_skinome_antara_df_2, Timepoint %in% c("T1"))
cheek_skinome_antara_T2 <- filter(cheek_skinome_antara_df_2, Timepoint %in% c("T2"))

cheek_benchmark_antara_T1 <- filter(cheek_benchmark_antara_df_2, Timepoint %in% c("T1"))
cheek_benchmark_antara_T2 <- filter(cheek_benchmark_antara_df_2, Timepoint %in% c("T2"))


### skinome

### skinome

spearman_skinome_antera_dt <- NULL

for (i in 4:ncol(cheek_skinome_antara_T1)) {
        
   
        sp_test <- cor.test(cheek_skinome_antara_T2[,i], cheek_skinome_antara_T1[,i], method = 'spearman')
        p_adjusted <-  p.adjust(sp_test$p.value, method = "bonferroni")

        spearman_skinome_antera_dt <- rbind(spearman_skinome_antera_dt,c(colnames(cheek_skinome_antara_T2[i]),colnames(cheek_skinome_antara_T1[i]),sp_test$estimate,sp_test$p.value,p_adjusted))
   
}
spearman_skinome_antera_dt <- data.frame(spearman_skinome_antera_dt)
colnames(spearman_skinome_antera_dt) <- c("TP2","TP1","rho","p_val","p_adjusted")

### benchmark

spearman_benchmark_antera_dt <- NULL

for (i in 4:ncol(cheek_benchmark_antara_T1)) {

 
        sp_test <- cor.test(cheek_benchmark_antara_T2[,i], cheek_benchmark_antara_T1[,i], method = 'spearman')
        p_adjusted <-  p.adjust(sp_test$p.value, method = "bonferroni")

        spearman_benchmark_antera_dt <- rbind(spearman_benchmark_antera_dt,c(colnames(cheek_benchmark_antara_T2[i]),colnames(cheek_benchmark_antara_T1[i]),sp_test$estimate,sp_test$p.value,p_adjusted))
   
}
spearman_benchmark_antera_dt <- data.frame(spearman_benchmark_antera_dt)
colnames(spearman_benchmark_antera_dt) <- c("TP2","TP1","rho","p_val","p_adjusted")

spearman_benchmark_antera_dt[,c(3,4)] <- sapply(spearman_benchmark_antera_dt[,c(3,4)], function(x) as.numeric(x))
spearman_skinome_antera_dt[,c(3,4)] <- sapply(spearman_skinome_antera_dt[,c(3,4)], function(x) as.numeric(x))



taxa_antera_skinome <- filter(taxa_antera_CLR_dT, Treatment %in% c("s"))
taxa_antera_benchmark <- filter(taxa_antera_CLR_dT, Treatment %in% c("b"))

### skinome

spearman_skinome_df_clr <- NULL

for (i in 386:410) {

    for (j in 4:385) {
        sp_test <- cor.test(taxa_antera_skinome[,i], taxa_antera_skinome[,j], method = 'spearman')
        p_adjusted <-  p.adjust(sp_test$p.value, method = "BH")

        spearman_skinome_df_clr <- rbind(spearman_skinome_df_clr,c(colnames(taxa_antera_skinome[i]),colnames(taxa_antera_skinome[j]),sp_test$estimate,sp_test$p.value,p_adjusted))
    }
}
spearman_skinome_df_clr <- data.frame(spearman_skinome_df_clr)
colnames(spearman_skinome_df_clr) <- c("condition","taxa","rho","p_val","p_adjusted")

### benchmark

spearman_benchmark_df_clr <- NULL

for (i in 386:410) {

    for (j in 4:385) {
        sp_test <- cor.test(taxa_antera_benchmark[,i], taxa_antera_benchmark[,j], method = 'spearman')
        p_adjusted <-  p.adjust(sp_test$p.value, method = "BH")
        spearman_benchmark_df_clr <- rbind(spearman_benchmark_df_clr,c(colnames(taxa_antera_benchmark[i]),colnames(taxa_antera_benchmark[j]),sp_test$estimate,sp_test$p.value,p_adjusted))
    }
}
spearman_benchmark_df_clr <- data.frame(spearman_benchmark_df_clr)
colnames(spearman_benchmark_df_clr) <- c("condition","taxa","rho","p_val","p_adjusted")

spearman_benchmark_df_clr <- na.omit(spearman_benchmark_df_clr)
spearman_skinome_df_clr <- na.omit(spearman_skinome_df_clr)

### all of them, add the treatment and then combine

spearman_skinome_df_clr$treatment <- rep("skinome",each=nrow(spearman_skinome_df_clr))
spearman_benchmark_df_clr$treatment <- rep("benchmark",each=nrow(spearman_benchmark_df_clr))
spearman_df_clr_all <- rbind(spearman_skinome_df_clr,spearman_benchmark_df_clr)
spearman_df_clr_all[,c(3:5)] <- sapply(spearman_df_clr_all[,c(3:5)],function(x) as.numeric(x))


### finding the rhos that are significant. 

spearman_skinome_df_clr_sig <- filter(spearman_skinome_df_clr, p_val<0.05)
spearman_benchmark_df_clr_sig <- filter(spearman_benchmark_df_clr, p_val<0.05)
spearman_benchmark_df_clr_sig[,c(3:5)] <- sapply(spearman_benchmark_df_clr_sig[,c(3:5)],function(x) as.numeric(x))
spearman_skinome_df_clr_sig[,c(3:5)] <- sapply(spearman_skinome_df_clr_sig[,c(3:5)],function(x) as.numeric(x))

                                               
spearman_df_clr_sig <- rbind(spearman_skinome_df_clr_sig,spearman_benchmark_df_clr_sig)
                                               
                                            

### doing it for all of them

spearman_df_clr_all_pigmentation_average <- spearman_df_clr_all %>% filter(str_detect(condition, "pigmentation_Average"))
spearman_df_clr_all_pigmentation_uniformity <- spearman_df_clr_all %>% filter(str_detect(condition, "pigmentation.uniformity_average"))

spearman_df_clr_all_redness_Average <- spearman_df_clr_all %>% filter(str_detect(condition, "redness_Average"))
spearman_df_clr_all_redness_uniformity_Average <- spearman_df_clr_all %>% filter(str_detect(condition, "redness_uniformity_Average"))

spearman_df_clr_all_texture <- spearman_df_clr_all %>% filter(str_detect(condition, "texture_Average"))

spearman_df_clr_all_vol_up_vol <- spearman_df_clr_all %>% filter(str_detect(condition, "volumes_up_volum_Average"))
spearman_df_clr_all_vol_up_area <- spearman_df_clr_all %>% filter(str_detect(condition, "volumes_up_area_Average"))
spearman_df_clr_all_vol_down_vol <- spearman_df_clr_all %>% filter(str_detect(condition, "volumnes_down_volume_Average"))
spearman_df_clr_all_vol_down_area <- spearman_df_clr_all %>% filter(str_detect(condition, "volumes_down_area_Average"))


spearman_df_clr_all_pores_mean_vol <- spearman_df_clr_all %>% filter(str_detect(condition, "pores_mean_volume_Average"))
spearman_df_clr_all_pores_mean_area <- spearman_df_clr_all %>% filter(str_detect(condition, "pores_mean_area_Average"))
spearman_df_clr_all_pores_count <- spearman_df_clr_all %>% filter(str_detect(condition, "pores_count_Average"))
spearman_df_clr_all_pores_index <- spearman_df_clr_all %>% filter(str_detect(condition, "pores_index_Average"))



spearman_df_clr_all_finelines_width <- spearman_df_clr_all %>% filter(str_detect(condition, "fineliness_width_Average"))
spearman_df_clr_all_finelines_depth <- spearman_df_clr_all %>% filter(str_detect(condition, "fineliness_depth_Average"))
spearman_df_clr_all_finelines_count <- spearman_df_clr_all %>% filter(str_detect(condition, "fineliness_count_Average"))
spearman_df_clr_all_finelines_index <- spearman_df_clr_all %>% filter(str_detect(condition, "fineliness_index_Average"))


spearman_df_clr_all_wrinkles_width <- spearman_df_clr_all %>% filter(str_detect(condition, "wrinkles_width_Average"))
spearman_df_clr_all_wrinkles_index <- spearman_df_clr_all %>% filter(str_detect(condition, "wrinkles_index_Average"))

spearman_df_clr_all_folds_width <- spearman_df_clr_all %>% filter(str_detect(condition, "folds_width_Average"))
spearman_df_clr_all_folds_depth <- spearman_df_clr_all %>% filter(str_detect(condition, "folds_depth_Average"))
spearman_df_clr_all_folds_count <- spearman_df_clr_all %>% filter(str_detect(condition, "folds_count_Average"))
spearman_df_clr_all_folds_index <- spearman_df_clr_all %>% filter(str_detect(condition, "folds_indes_Average"))


### doing it for the significant ones first

spearman_df_clr_sig_pigmentation_average <- spearman_df_clr_sig %>% filter(str_detect(condition, "pigmentation_Average"))
spearman_df_clr_sig_pigmentation_uniformity <- spearman_df_clr_sig %>% filter(str_detect(condition, "pigmentation.uniformity_average"))

spearman_df_clr_sig_redness_Average <- spearman_df_clr_sig %>% filter(str_detect(condition, "redness_Average"))
spearman_df_clr_sig_redness_uniformity_Average <- spearman_df_clr_sig %>% filter(str_detect(condition, "redness_uniformity_Average"))

spearman_df_clr_sig_texture <- spearman_df_clr_sig %>% filter(str_detect(condition, "texture_Average"))

spearman_df_clr_sig_vol_up_vol <- spearman_df_clr_sig %>% filter(str_detect(condition, "volumes_up_volum_Average"))
spearman_df_clr_sig_vol_up_area <- spearman_df_clr_sig %>% filter(str_detect(condition, "volumes_up_area_Average"))
spearman_df_clr_sig_vol_down_vol <- spearman_df_clr_sig %>% filter(str_detect(condition, "volumnes_down_volume_Average"))
spearman_df_clr_sig_vol_down_area <- spearman_df_clr_sig %>% filter(str_detect(condition, "volumes_down_area_Average"))


spearman_df_clr_sig_pores_mean_vol <- spearman_df_clr_sig %>% filter(str_detect(condition, "pores_mean_volume_Average"))
spearman_df_clr_sig_pores_mean_area <- spearman_df_clr_sig %>% filter(str_detect(condition, "pores_mean_area_Average"))
spearman_df_clr_sig_pores_count <- spearman_df_clr_sig %>% filter(str_detect(condition, "pores_count_Average"))
spearman_df_clr_sig_pores_index <- spearman_df_clr_sig %>% filter(str_detect(condition, "pores_index_Average"))



spearman_df_clr_sig_finelines_width <- spearman_df_clr_sig %>% filter(str_detect(condition, "fineliness_width_Average"))
spearman_df_clr_sig_finelines_depth <- spearman_df_clr_sig %>% filter(str_detect(condition, "fineliness_depth_Average"))
spearman_df_clr_sig_finelines_count <- spearman_df_clr_sig %>% filter(str_detect(condition, "fineliness_count_Average"))
spearman_df_clr_sig_finelines_index <- spearman_df_clr_sig %>% filter(str_detect(condition, "fineliness_index_Average"))


spearman_df_clr_sig_wrinkles_width <- spearman_df_clr_sig %>% filter(str_detect(condition, "wrinkles_width_Average"))
spearman_df_clr_sig_wrinkles_index <- spearman_df_clr_sig %>% filter(str_detect(condition, "wrinkles_index_Average"))

spearman_df_clr_sig_folds_width <- spearman_df_clr_sig %>% filter(str_detect(condition, "folds_width_Average"))
spearman_df_clr_sig_folds_depth <- spearman_df_clr_sig %>% filter(str_detect(condition, "folds_depth_Average"))
spearman_df_clr_sig_folds_count <- spearman_df_clr_sig %>% filter(str_detect(condition, "folds_count_Average"))
spearman_df_clr_sig_folds_index <- spearman_df_clr_sig %>% filter(str_detect(condition, "folds_indes_Average"))


#spearman_skinome_df_clr[,c(3:5)] <- sapply(spearman_skinome_df_clr[,c(3:5)],function(x) as.numeric(x))
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "pigmentation_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "pigmentation_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- t.test(condition_skinome$rho,condition_benchmark$rho)
title <- paste0("pigmentation_average p_value = ",t$p.value)                                       
spearman_plot <- ggplot(spearman_df_clr_all_pigmentation_average, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_pigmentation_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)
                                       
                                       

p_vector <- numeric(0)
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "pigmentation_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "pigmentation_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)                                       
title <- paste0("pigmentation_average p_value = ",t$p.value)                                       
spearman_plot <- ggplot(spearman_df_clr_all_pigmentation_average, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_pigmentation_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)
                                       

####
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "pigmentation.uniformity_average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "pigmentation.uniformity_average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("pigmentation.uniformity_average p_value = ",t$p.value)                                       
                                       
spearman_plot <- ggplot(spearman_df_clr_all_pigmentation_uniformity, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_pigmentation_uniformity_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)


####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "redness_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "redness_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("redness_Average p_value = ",t$p.value)                                       
                                       
spearman_plot <- ggplot(spearman_df_clr_all_redness_Average, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_redness_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)
                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "redness_uniformity_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "redness_uniformity_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("redness_uniformity_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_redness_uniformity_Average, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_redness_uniformity_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "texture_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "texture_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("texture_Average p_value = ",t$p.value)                                       


spearman_plot <- ggplot(spearman_df_clr_all_texture, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_texture_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)
                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "volumes_up_volum_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "volumes_up_volum_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("volumes_up_volum_Average p_value = ",t$p.value)                                       


spearman_plot <- ggplot(spearman_df_clr_all_vol_up_vol, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_volumes_up_volum_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "volumes_up_area_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "volumes_up_area_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("volumes_up_area_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_vol_up_area, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_volumes_up_area_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "volumnes_down_volume_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "volumnes_down_volume_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("volumnes_down_volume_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_vol_down_vol, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_volumnes_down_volume_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "volumes_down_area_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "volumes_down_area_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("volumes_down_area_Average p_value = ",t$p.value)                                       


spearman_plot <- ggplot(spearman_df_clr_all_vol_down_area, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_volumes_down_area_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "pores_mean_volume_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "pores_mean_volume_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("pores_mean_volume_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_pores_mean_vol, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_pores_mean_volume_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "pores_mean_area_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "pores_mean_area_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("pores_mean_area_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_pores_mean_area, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_pores_mean_area_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "pores_count_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "pores_count_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("pores_count_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_pores_count, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_pores_count_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "pores_index_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "pores_index_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("pores_index_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_pores_index, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_pores_index_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "fineliness_width_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "fineliness_width_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("fineliness_width_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_finelines_width, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_fineliness_width_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "fineliness_depth_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "fineliness_depth_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("fineliness_depth_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_finelines_depth, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_fineliness_depth_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "fineliness_count_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "fineliness_count_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("fineliness_count_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_finelines_count, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_fineliness_count_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "fineliness_index_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "fineliness_index_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("fineliness_index_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_finelines_index, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_fineliness_index_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "wrinkles_width_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "wrinkles_width_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("wrinkles_width_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_wrinkles_width, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_wrinkles_width_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "wrinkles_index_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "wrinkles_index_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("wrinkles_index_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_wrinkles_index, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_wrinkles_index_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "folds_width_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "folds_width_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("folds_width_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_folds_width, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
ggsave(filename = "/PATH/spearman_violin_all_folds_width_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "folds_depth_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "folds_depth_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("folds_depth_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_folds_depth, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
ggsave(filename = "/PATH/spearman_violin_all_folds_depth_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "folds_count_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "folds_count_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("folds_count_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_folds_count, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_folds_count_Average_with_jitter.png", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
####                                       
condition_skinome <- spearman_skinome_df_clr %>% filter(str_detect(condition, "folds_indes_Average"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr %>% filter(str_detect(condition, "folds_indes_Average"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))

t <- wilcox.test(condition_skinome$rho,condition_benchmark$rho,paired=TRUE)
p_vector <- c(p_vector,t$p.value)
title <- paste0("folds_index_Average p_value = ",t$p.value)                                       

spearman_plot <- ggplot(spearman_df_clr_all_folds_index, aes(x = treatment, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle(title) 
#ggsave(filename = "/PATH/spearman_violin_all_folds_indes_Average_with_jitter.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)



### fine lines

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "fineliness"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "fineliness"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


spearman_plot <- ggplot(condition_skinome, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("skinome finelines") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_skinome_violin_all_fineliness_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
spearman_plot <- ggplot(condition_benchmark, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("benchmark finelines") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_benchmark_violin_all_fineliness_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)
 
       
### wrinkles                                       
                                       
condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "wrinkles"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "wrinkles"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


spearman_plot <- ggplot(condition_skinome, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("skinome wrinkles") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_skinome_violin_all_wrinkles_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
spearman_plot <- ggplot(condition_benchmark, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("benchmark wrinkles") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_benchmark_violin_all_wrinkles_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)
                                         
                                       
### folds

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "folds"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "folds"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


spearman_plot <- ggplot(condition_skinome, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("skinome folds") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_skinome_violin_all_folds_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
spearman_plot <- ggplot(condition_benchmark, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("benchmark folds") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_benchmark_violin_all_folds_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)
 
                                        
### pores

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "pores"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "pores"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


spearman_plot <- ggplot(condition_skinome, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("skinome pores") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_skinome_violin_all_pores_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
spearman_plot <- ggplot(condition_benchmark, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("benchmark pores") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_benchmark_violin_all_pores_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)
 
                                       
                                        
### volumes

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "vol"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "vol"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


spearman_plot <- ggplot(condition_skinome, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("skinome volume") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_skinome_violin_all_volume_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
spearman_plot <- ggplot(condition_benchmark, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("benchmark volume") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_benchmark_violin_all_volume_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)
      
                                       
                                        
### texture

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "texture"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "texture"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


spearman_plot <- ggplot(condition_skinome, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("skinome texture") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_skinome_violin_all_texture_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
spearman_plot <- ggplot(condition_benchmark, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("benchmark texture") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_benchmark_violin_all_texture_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)
                                         
                                   
### pigmentation

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "pigment"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "pigment"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


spearman_plot <- ggplot(condition_skinome, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("skinome pigmentation") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_skinome_violin_all_pigmentation_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
spearman_plot <- ggplot(condition_benchmark, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("benchmark pigmentation") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_benchmark_violin_all_pigmentation_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)
                                         

                                        
### redness

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "redness"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "redness"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


spearman_plot <- ggplot(condition_skinome, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("skinome redness") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_skinome_violin_all_redness_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)

                                       
spearman_plot <- ggplot(condition_benchmark, aes(x = condition, y = rho)) +
  geom_violin()+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")+
  ggtitle("benchmark redness") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),axis.text.y = element_text(size = 12)) 
ggsave(filename = "/PATH/spearman_benchmark_violin_all_redness_with_jitter_sig.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)
                                         
                                       

spearman_plot <- ggplot(spearman_df_clr_sig_pigmentation_average, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_pigmentation_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_pigmentation_uniformity, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_pigmentation_uniformity.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_redness_Average, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_redness_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_redness_uniformity_Average, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_redness_uniformity_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_texture, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_texture_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_vol_up_vol, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_volumes_up_volum_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_vol_up_area, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_volumes_up_area_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_vol_down_vol, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_volumnes_down_volume_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_vol_down_area, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_volumes_down_area_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_pores_mean_vol, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_pores_mean_volume_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_pores_mean_area, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_pores_mean_area_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)

spearman_plot <- ggplot(spearman_df_clr_sig_pores_count, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_pores_count_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_pores_index, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_pores_index_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_finelines_width, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_fineliness_width_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_finelines_depth, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_fineliness_depth_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_finelines_count, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_fineliness_count_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_finelines_index, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_fineliness_index_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_wrinkles_width, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_wrinkles_width_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_wrinkles_index, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_wrinkles_index_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_folds_width, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_folds_width_Average.pdf", plot = spearman_plot, width = 12, height = 8, dpi = 600)


spearman_plot <- ggplot(spearman_df_clr_sig_folds_depth, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_folds_depth_Average.pdf", plot = spearman_plot, width = 12, height = 8)


spearman_plot <- ggplot(spearman_df_clr_sig_folds_count, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_folds_count_Average.pdf", plot = spearman_plot, width = 12, height = 8)


spearman_plot <- ggplot(spearman_df_clr_sig_folds_index, aes(x = treatment, y = rho)) +
  geom_violin()+
#  geom_jitter(shape=16, position=position_jitter(0.2))+
  geom_boxplot(width=0.1,color="purple")
ggsave(filename = "/PATH/spearman_violin_sig_folds_indes_Average.pdf", plot = spearman_plot, width = 12, height = 8)



species_names <- spearman_benchmark_df_clr_sig$taxa

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
spearman_benchmark_df_clr_sig$taxon <- sample_ID_t$X2
  
###                     
species_names <- spearman_skinome_df_clr_sig$taxa

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
spearman_skinome_df_clr_sig$taxon <- sample_ID_t$X2

### separating the spearman skinome into different metadta conditions


spearman_skinome_df_clr_sig_pig_avg <- spearman_skinome_df_clr_sig[c(1:43),]
spearman_skinome_df_clr_sig_pig_uni <- spearman_skinome_df_clr_sig[c(44:55),]
spearman_skinome_df_clr_sig_red_avg <- spearman_skinome_df_clr_sig[c(56:83),]
spearman_skinome_df_clr_sig_red_uni <- spearman_skinome_df_clr_sig[c(84:125),]
spearman_skinome_df_clr_sig_texture <- spearman_skinome_df_clr_sig[c(126:147),]
spearman_skinome_df_clr_sig_vol_up_vol <- spearman_skinome_df_clr_sig[c(148:238),]
spearman_skinome_df_clr_sig_vol_up_area <- spearman_skinome_df_clr_sig[c(239:281),]
spearman_skinome_df_clr_sig_vol_down_vol <- spearman_skinome_df_clr_sig[c(282:291),]
spearman_skinome_df_clr_sig_vol_down_area <- spearman_skinome_df_clr_sig[c(292:299),]
spearman_skinome_df_clr_sig_pores_mean_vol <- spearman_skinome_df_clr_sig[c(300:310),]
spearman_skinome_df_clr_sig_pores_mean_area  <- spearman_skinome_df_clr_sig[c(311:324),]
spearman_skinome_df_clr_sig_pores_count <- spearman_skinome_df_clr_sig[c(325:345),]
spearman_skinome_df_clr_sig_pores_index <- spearman_skinome_df_clr_sig[c(346:364),]
spearman_skinome_df_clr_sig_fine_width <- spearman_skinome_df_clr_sig[c(365:381),]
spearman_skinome_df_clr_sig_fine_depth <- spearman_skinome_df_clr_sig[c(382:395),]
spearman_skinome_df_clr_sig_fine_count <- spearman_skinome_df_clr_sig[c(396:410),]
spearman_skinome_df_clr_sig_fine_index <- spearman_skinome_df_clr_sig[c(411:423),]
spearman_skinome_df_clr_sig_wrinkles_width <- spearman_skinome_df_clr_sig[c(424:425),]
spearman_skinome_df_clr_sig_wrinkles_depth <- spearman_skinome_df_clr_sig[c(426:427),]
spearman_skinome_df_clr_sig_wrinkles_count <- spearman_skinome_df_clr_sig[c(428:429),]
spearman_skinome_df_clr_sig_wrinkles_index <- spearman_skinome_df_clr_sig[c(430:431),]
spearman_skinome_df_clr_sig_folds_width <- spearman_skinome_df_clr_sig[c(432:440),]
spearman_skinome_df_clr_sig_folds_depth  <-  spearman_skinome_df_clr_sig[c(441:451),]
spearman_skinome_df_clr_sig_folds_count <- spearman_skinome_df_clr_sig[c(452:464),]
spearman_skinome_df_clr_sig_folds_index <- spearman_skinome_df_clr_sig[c(464:475),]

### separating the spearman benchmark into different metadta conditions


spearman_benchmark_df_clr_sig_pig_avg <- spearman_benchmark_df_clr_sig[c(1:3),]
spearman_benchmark_df_clr_sig_pig_uni <- spearman_benchmark_df_clr_sig[c(4:25),]
spearman_benchmark_df_clr_sig_red_avg <- spearman_benchmark_df_clr_sig[c(26:33),]
spearman_benchmark_df_clr_sig_red_uni <- spearman_benchmark_df_clr_sig[c(34:45),]
spearman_benchmark_df_clr_sig_texture <- spearman_benchmark_df_clr_sig[c(46:49),]
spearman_benchmark_df_clr_sig_vol_up_vol <- spearman_benchmark_df_clr_sig[c(50:69),]
spearman_benchmark_df_clr_sig_vol_up_area <- spearman_benchmark_df_clr_sig[c(70:74),]
spearman_benchmark_df_clr_sig_pores_mean_vol <- spearman_benchmark_df_clr_sig[c(75:78),]
spearman_benchmark_df_clr_sig_pores_mean_area  <- spearman_benchmark_df_clr_sig[c(79:82),]
spearman_benchmark_df_clr_sig_pores_count <- spearman_benchmark_df_clr_sig[c(83:87),]
spearman_benchmark_df_clr_sig_pores_index <- spearman_benchmark_df_clr_sig[c(88:89),]
spearman_benchmark_df_clr_sig_fine_width <- spearman_benchmark_df_clr_sig[c(90:100),]
spearman_benchmark_df_clr_sig_fine_depth <- spearman_benchmark_df_clr_sig[c(101:103),]
spearman_benchmark_df_clr_sig_fine_count <- spearman_benchmark_df_clr_sig[c(104:142),]
spearman_benchmark_df_clr_sig_fine_index <- spearman_benchmark_df_clr_sig[c(143:144),]
spearman_benchmark_df_clr_sig_wrinkles_width <- spearman_benchmark_df_clr_sig[c(145:148),]
spearman_benchmark_df_clr_sig_wrinkles_depth <- spearman_benchmark_df_clr_sig[c(149:150),]
spearman_benchmark_df_clr_sig_wrinkles_count <- spearman_benchmark_df_clr_sig[c(151:157),]
spearman_benchmark_df_clr_sig_wrinkles_index <- spearman_benchmark_df_clr_sig[c(158:159),]
spearman_benchmark_df_clr_sig_folds_width <- spearman_benchmark_df_clr_sig[c(160:164),]
spearman_benchmark_df_clr_sig_folds_depth  <-  spearman_benchmark_df_clr_sig[c(165:171),]
spearman_benchmark_df_clr_sig_folds_count <- spearman_benchmark_df_clr_sig[c(172:175),]
spearman_benchmark_df_clr_sig_folds_index <- spearman_benchmark_df_clr_sig[c(176:182),]



heat_plot <- ggplot(spearman_benchmark_df_clr_sig, aes(x = condition, y = taxa, fill = rho)) +
 geom_tile() +  # Adjust the width and height as needed
  scale_fill_gradient(low = "light blue", high = "black") +
  theme_minimal() +
  labs(title = "Rho benchmark", x = "Sample", y = "Taxon") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),axis.text.y = element_text(size = 0.05))
#ggsave(filename = "/PATH/benchmark_rho_heat.png", plot = heat_plot, width = 12, height = 8, dpi = 600)
 

species_names <- spearman_benchmark_df_clr_sig$taxa

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
spearman_benchmark_df_clr_sig$taxon <- sample_ID_t$X2
  
###                     
species_names <- spearman_skinome_df_clr_sig$taxa

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
spearman_skinome_df_clr_sig$taxon <- sample_ID_t$X2

### fine lines

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "fineliness"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "fineliness"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


plot <- ggplot(condition_skinome, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "fineles skinome (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))
ggsave(filename = "/PATH/bubble_skinome_finelines.pdf", plot = plot, width = 12, height = 8)
 
                                       
plot <- ggplot(condition_benchmark, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "finelines benchmark (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))

ggsave(filename = "/PATH/bubble_benchmark_finelines.pdf", plot = plot, width = 12, height = 8)
                                                
      
### wrinkles                                       
                                       
condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "wrinkles"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "wrinkles"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


plot <- ggplot(condition_skinome, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "wrinkles skinome (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))
ggsave(filename = "/PATH/bubble_skinome_wrinkles.pdf", plot = plot, width = 12, height = 8)
 
                                       
plot <- ggplot(condition_benchmark, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "wrinkles benchmark (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))

ggsave(filename = "/PATH/bubble_benchmark_wrinkles.pdf", plot = plot, width = 12, height = 8)
                                                
                                       
### folds

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "folds"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "folds"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


plot <- ggplot(condition_skinome, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "folds skinome (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))
ggsave(filename = "/PATH/bubble_skinome_folds.pdf", plot = plot, width = 12, height = 8)
 
                                       
plot <- ggplot(condition_benchmark, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "folds benchmark (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))

ggsave(filename = "/PATH/bubble_benchmark_folds.pdf", plot = plot, width = 12, height = 8)
                                                
                                                
### pores

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "pores"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "pores"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


plot <- ggplot(condition_skinome, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "pores skinome (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))
ggsave(filename = "/PATH/bubble_skinome_pores.pdf", plot = plot, width = 12, height = 8)
 
                                       
plot <- ggplot(condition_benchmark, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "pores benchmark (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))

ggsave(filename = "/PATH/bubble_benchmark_pores.pdf", plot = plot, width = 12, height = 8)
                                                
                                        
### volumes

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "vol"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "vol"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


plot <- ggplot(condition_skinome, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "volume skinome (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))
ggsave(filename = "/PATH/bubble_skinome_volume.pdf", plot = plot, width = 12, height = 8)
 
                                       
plot <- ggplot(condition_benchmark, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "volume benchmark (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))

ggsave(filename = "/PATH/bubble_benchmark_volume.pdf", plot = plot, width = 12, height = 8)
                                                
                                        
### texture

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "texture"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "texture"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


plot <- ggplot(condition_skinome, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "texture skinome (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))
ggsave(filename = "/PATH/bubble_skinome_texture.pdf", plot = plot, width = 12, height = 8)
 
                                       
plot <- ggplot(condition_benchmark, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "texture benchmark (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))

ggsave(filename = "/PATH/bubble_benchmark_texture.pdf", plot = plot, width = 12, height = 8)
                                                
                                        
                                      
### pigmentation

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "pigment"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "pigment"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


plot <- ggplot(condition_skinome, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "pigment skinome (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))
ggsave(filename = "/PATH/bubble_skinome_pigment.pdf", plot = plot, width = 12, height = 8)
 
                                       
plot <- ggplot(condition_benchmark, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "pigment benchmark (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=6))

ggsave(filename = "/PATH/bubble_benchmark_pigment.pdf", plot = plot, width = 12, height = 8)
                                                
                                        
### redness

condition_skinome <- spearman_skinome_df_clr_sig %>% filter(str_detect(condition, "redness"))
condition_skinome[,c(3:5)] <- sapply(condition_skinome[,c(3:5)],function(x) as.numeric(x))

condition_benchmark <- spearman_benchmark_df_clr_sig %>% filter(str_detect(condition, "redness"))
condition_benchmark[,c(3:5)] <- sapply(condition_benchmark[,c(3:5)],function(x) as.numeric(x))


plot <- ggplot(condition_skinome, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "redness skinome (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=5))
ggsave(filename = "/PATH/bubble_skinome_redness.pdf", plot = plot, width = 12, height = 8)
 
                                       
plot <- ggplot(condition_benchmark, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "purple", ifelse(rho < 0, "light blue", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","light blue","black")) +  # Set colors for negative and positive
  labs(title = "redness benchmark (purple +, blue -)", x = "Antera", y = "taxon", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=5))

ggsave(filename = "/PATH/bubble_benchmark_redness.pdf", plot = plot, width = 12, height = 8)
                                                
                                       

bubble_plot <- ggplot(spearman_benchmark_df_clr_sig, aes(x = condition, y = taxon, size = abs(rho), color = ifelse(rho > 0, "yellow", ifelse(rho < 0, "purple", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("yellow","purple","black")) +  # Set colors for negative and positive
  labs(title = "Rho benchmark (yellow positive, purple negative)", x = "Antera", y = "Taxa", size = "rho") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8),axis.text.y = element_text(size=3))
#ggsave(filename = "/PATH/benchmark_rho_bubble.png", plot = bubble_plot, width = 12, height = 8, dpi = 600)

plot <- ggplot(spearman_benchmark_df_clr_sig, aes(x = condition, y = rho)) +
  geom_violin(fill = "skyblue", color = "blue", alpha = 0.5) +
  geom_boxplot(width = 0.1, color = "blue") +
  labs(x = "benchmark Antera", y = "rho") +
  theme_minimal()+
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,size=8))
ggsave(filename = "/PATH/benchmark_rho_violin.png", plot = plot, width = 12, height = 8, dpi = 600)

### fineliness depth
#### choose organisms based on ANCOMBC results
ancombc_b_fine_depth_lfc <- 
    filter(output_ancombc2_b_fineliness_Depth,lfc_fineliness_Depth < -2 | lfc_fineliness_Depth > 2 )
ancombc_b_fine_depth_lfc_filter <- filter(ancombc_b_fine_depth_lfc,p_fineliness_Depth < 0.05)


ancombc_s_fine_depth_lfc <- 
    filter(output_ancombc2_s_fineliness_Depth,lfc_fineliness_Depth < -2 | lfc_fineliness_Depth > 2 )
ancombc_s_fine_depth_lfc_filter <- filter(ancombc_s_fine_depth_lfc,p_fineliness_Depth < 0.05)




species_names <- ancombc_b_fine_depth_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_fine_depth_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_s_fine_depth_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_fine_depth_lfc_filter$taxon <- sample_ID_t$X2   

 #####
                    
ancombc_b_fine_depth_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_fine_depth_lfc_filter))                
                    
ancombc_s_fine_depth_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_fine_depth_lfc_filter))                

ancombc_fine_depth_lfc_filter <- rbind(ancombc_b_fine_depth_lfc_filter,ancombc_s_fine_depth_lfc_filter)
                    
                    
                    
### folds_count

ancombc_b_folds_count_lfc <- 
    filter(output_ancombc2_b_folds_count,lfc_folds_count < -2 | lfc_folds_count > 2 )
ancombc_b_folds_count_lfc_filter <- filter(ancombc_b_folds_count_lfc,p_folds_count < 0.05)

ancombc_s_folds_count_lfc <- 
    filter(output_ancombc2_s_folds_count,lfc_folds_count < -2 | lfc_folds_count > 2 )
ancombc_s_folds_count_lfc_filter <- filter(ancombc_s_folds_count_lfc,p_folds_count < 0.05)


species_names <- ancombc_b_folds_count_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_folds_count_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_s_folds_count_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_folds_count_lfc_filter$taxon <- sample_ID_t$X2 

 #####
                    
ancombc_b_folds_count_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_folds_count_lfc_filter))                
                    
ancombc_s_folds_count_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_folds_count_lfc_filter))                

ancombc_folds_count_lfc_filter <- rbind(ancombc_b_folds_count_lfc_filter,ancombc_s_folds_count_lfc_filter)
                    
                      
                    
### folds_depth

ancombc_b_folds_depth_lfc <- 
    filter(output_ancombc2_b_folds_depth,lfc_folds_depth < -2 | lfc_folds_depth > 2 )
ancombc_b_folds_depth_lfc_filter <- filter(ancombc_b_folds_depth_lfc,p_folds_depth < 0.05)

ancombc_s_folds_depth_lfc <- 
    filter(output_ancombc2_s_folds_depth,lfc_folds_depth < -2 | lfc_folds_depth > 2 )
ancombc_s_folds_depth_lfc_filter <- filter(ancombc_s_folds_depth_lfc,p_folds_depth < 0.05)


###
species_names <- ancombc_s_folds_depth_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_folds_depth_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_b_folds_depth_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_folds_depth_lfc_filter$taxon <- sample_ID_t$X2 
                    
 #####
                    
ancombc_b_folds_depth_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_folds_depth_lfc_filter))                
                    
ancombc_s_folds_depth_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_folds_depth_lfc_filter))                

ancombc_folds_depth_lfc_filter <- rbind(ancombc_b_folds_depth_lfc_filter,ancombc_s_folds_depth_lfc_filter)
                    
                     
                    
                    
### pores_index

ancombc_b_pores_index_lfc <- 
    filter(output_ancombc2_b_pores_index,lfc_pores_index < -2 | lfc_pores_index > 2 )
ancombc_b_pores_index_lfc_filter <- filter(ancombc_b_pores_index_lfc,p_pores_index < 0.05)

ancombc_s_pores_index_lfc <- 
    filter(output_ancombc2_s_pores_index,lfc_pores_index < -2 | lfc_pores_index > 2 )
ancombc_s_pores_index_lfc_filter <- filter(ancombc_s_pores_index_lfc,p_pores_index < 0.05)

###
species_names <- ancombc_s_pores_index_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_pores_index_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_b_pores_index_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_pores_index_lfc_filter$taxon <- sample_ID_t$X2 
                    
                    
 #####
                    
ancombc_b_pores_index_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_pores_index_lfc_filter))                
                    
ancombc_s_pores_index_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_pores_index_lfc_filter))                

ancombc_pores_index_lfc_filter <- rbind(ancombc_b_pores_index_lfc_filter,ancombc_s_pores_index_lfc_filter)
                    
                    
                     
                    

### pores_mean_area

ancombc_b_pores_mean_area_lfc <- 
    filter(output_ancombc2_b_pores_mean_area,lfc_pores_mean_area < -2 | lfc_pores_mean_area > 2 )
ancombc_b_pores_mean_area_lfc_filter <- filter(ancombc_b_pores_mean_area_lfc,p_pores_mean_area < 0.05)

ancombc_s_pores_mean_area_lfc <- 
    filter(output_ancombc2_s_pores_mean_area,lfc_pores_mean_area < -2 | lfc_pores_mean_area > 2 )
ancombc_s_pores_mean_area_lfc_filter <- filter(ancombc_s_pores_mean_area_lfc,p_pores_mean_area < 0.05)

##
species_names <- ancombc_b_pores_mean_area_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_pores_mean_area_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_s_pores_mean_area_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_pores_mean_area_lfc_filter$taxon <- sample_ID_t$X2 

 #####
                    
ancombc_b_pores_mean_area_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_pores_mean_area_lfc_filter))                
                    
ancombc_s_pores_mean_area_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_pores_mean_area_lfc_filter))                

ancombc_pores_mean_area_lfc_filter <- rbind(ancombc_b_pores_mean_area_lfc_filter,ancombc_s_pores_mean_area_lfc_filter)
                    
                    
                    
### pores_mean_volume

ancombc_b_pores_mean_volume_lfc <- 
    filter(output_ancombc2_b_pores_mean_volume,lfc_pores_mean_volume < -2 | lfc_pores_mean_volume > 2 )
ancombc_b_pores_mean_volume_lfc_filter <- filter(ancombc_b_pores_mean_volume_lfc,p_pores_mean_volume < 0.05)

ancombc_s_pores_mean_volume_lfc <- 
    filter(output_ancombc2_s_pores_mean_volume,lfc_pores_mean_volume < -2 | lfc_pores_mean_volume > 2 )
ancombc_s_pores_mean_volume_lfc_filter <- filter(ancombc_s_pores_mean_volume_lfc,p_pores_mean_volume < 0.05)

##
species_names <- ancombc_b_pores_mean_volume_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_pores_mean_volume_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_s_pores_mean_volume_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_pores_mean_volume_lfc_filter$taxon <- sample_ID_t$X2 
                    
                    
 #####
                    
ancombc_b_pores_mean_volume_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_pores_mean_volume_lfc_filter))                
                    
ancombc_s_pores_mean_volume_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_pores_mean_volume_lfc_filter))                

ancombc_pores_mean_volume_lfc_filter <- rbind(ancombc_b_pores_mean_volume_lfc_filter,ancombc_s_pores_mean_volume_lfc_filter)
                    
                    

### texture

ancombc_b_texture_lfc <- 
    filter(output_ancombc2_b_texture,lfc_texture < -2 | lfc_texture > 2 )
ancombc_b_texture_lfc_filter <- filter(ancombc_b_texture_lfc,p_texture < 0.05)

ancombc_s_texture_lfc <- 
    filter(output_ancombc2_s_texture,lfc_texture < -2 | lfc_texture > 2 )
ancombc_s_texture_lfc_filter <- filter(ancombc_s_texture_lfc,p_texture < 0.05)

##
species_names <- ancombc_b_texture_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_texture_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_s_texture_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_texture_lfc_filter$taxon <- sample_ID_t$X2 


 #####
                    
ancombc_b_texture_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_texture_lfc_filter))                
                    
ancombc_s_texture_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_texture_lfc_filter))                

ancombc_texture_lfc_filter <- rbind(ancombc_b_texture_lfc_filter,ancombc_s_texture_lfc_filter)
                    
                    
                    
                    
                    
### volumes_down_volume

ancombc_b_volumes_down_volume_lfc <- 
    filter(output_ancombc2_b_volumes_down_volume,lfc_volumes_down_volume < -2 | lfc_volumes_down_volume > 2 )
ancombc_b_volumes_down_volume_lfc_filter <- filter(ancombc_b_volumes_down_volume_lfc,p_volumes_down_volume < 0.05)

ancombc_s_volumes_down_volume_lfc <- 
    filter(output_ancombc2_s_volumes_down_volume,lfc_volumes_down_volume < -2 | lfc_volumes_down_volume > 2 )
ancombc_s_volumes_down_volume_lfc_filter <- filter(ancombc_s_volumes_down_volume_lfc,p_volumes_down_volume < 0.05)


##
species_names <- ancombc_b_volumes_down_volume_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_volumes_down_volume_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_s_volumes_down_volume_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_volumes_down_volume_lfc_filter$taxon <- sample_ID_t$X2 

 #####
                    
ancombc_b_volumes_down_volume_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_volumes_down_volume_lfc_filter))                
                    
ancombc_s_volumes_down_volume_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_volumes_down_volume_lfc_filter))                

ancombc_volumes_down_volume_lfc_filter <- rbind(ancombc_b_volumes_down_volume_lfc_filter,ancombc_s_volumes_down_volume_lfc_filter)
                    
                    
                  
### volumes_up_volume

ancombc_b_volumes_up_volume_lfc <- 
    filter(output_ancombc2_b_volumes_up_volume,lfc_volumes_up_volume < -2 | lfc_volumes_up_volume > 2 )
ancombc_b_volumes_up_volume_lfc_filter <- filter(ancombc_b_volumes_up_volume_lfc,p_volumes_up_volume < 0.05)

ancombc_s_volumes_up_volume_lfc <- 
    filter(output_ancombc2_s_volumes_up_volume,lfc_volumes_up_volume < -2 | lfc_volumes_up_volume > 2 )
ancombc_s_volumes_up_volume_lfc_filter <- filter(ancombc_s_volumes_up_volume_lfc,p_volumes_up_volume < 0.05)


##
species_names <- ancombc_b_volumes_up_volume_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_volumes_up_volume_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_s_volumes_up_volume_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_volumes_up_volume_lfc_filter$taxon <- sample_ID_t$X2 

 #####
                    
ancombc_b_volumes_up_volume_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_volumes_up_volume_lfc_filter))                
                    
ancombc_s_volumes_up_volume_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_volumes_up_volume_lfc_filter))                

ancombc_volumes_up_volume_lfc_filter <- rbind(ancombc_b_volumes_up_volume_lfc_filter,ancombc_s_volumes_up_volume_lfc_filter)
                    
                     
                  


### wrinkles_count

ancombc_b_wrinkles_count_lfc <- 
    filter(output_ancombc2_b_wrinkles_count,lfc_wrinkles_count < -2 | lfc_wrinkles_count > 2 )
ancombc_b_wrinkles_count_lfc_filter <- filter(ancombc_b_wrinkles_count_lfc,p_wrinkles_count < 0.05)

ancombc_s_wrinkles_count_lfc <- 
    filter(output_ancombc2_s_wrinkles_count,lfc_wrinkles_count < -2 | lfc_wrinkles_count > 2 )
ancombc_s_wrinkles_count_lfc_filter <- filter(ancombc_s_wrinkles_count_lfc,p_wrinkles_count < 0.05)



##
species_names <- ancombc_s_wrinkles_count_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_wrinkles_count_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_b_wrinkles_count_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_wrinkles_count_lfc_filter$taxon <- sample_ID_t$X2 

 #####
                    
ancombc_b_wrinkles_count_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_wrinkles_count_lfc_filter))                
                    
ancombc_s_wrinkles_count_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_wrinkles_count_lfc_filter))                

ancombc_wrinkles_count_lfc_filter <- rbind(ancombc_b_wrinkles_count_lfc_filter,ancombc_s_wrinkles_count_lfc_filter)
                    
                   
 #####
                    
ancombc_b_wrinkles_count_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_wrinkles_count_lfc_filter))                
                    
ancombc_s_wrinkles_count_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_wrinkles_count_lfc_filter))                

ancombc_wrinkles_count_lfc_filter <- rbind(ancombc_b_wrinkles_count_lfc_filter,ancombc_s_wrinkles_count_lfc_filter)
                    
                   
                    
                  

### wrinkles_depth

ancombc_b_wrinkles_depth_lfc <- 
    filter(output_ancombc2_b_wrinkles_depth,lfc_wrinkles_depth < -2 | lfc_wrinkles_depth > 2 )
ancombc_b_wrinkles_depth_lfc_filter <- filter(ancombc_b_wrinkles_depth_lfc,p_wrinkles_depth < 0.05)

ancombc_s_wrinkles_depth_lfc <- 
    filter(output_ancombc2_s_wrinkles_depth,lfc_wrinkles_depth < -2 | lfc_wrinkles_depth > 2 )
ancombc_s_wrinkles_depth_lfc_filter <- filter(ancombc_s_wrinkles_depth_lfc,p_wrinkles_depth < 0.05)


##
species_names <- ancombc_b_wrinkles_depth_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_wrinkles_depth_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_s_wrinkles_depth_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_wrinkles_depth_lfc_filter$taxon <- sample_ID_t$X2 

 #####
                    
ancombc_b_wrinkles_depth_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_wrinkles_depth_lfc_filter))                
                    
ancombc_s_wrinkles_depth_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_wrinkles_depth_lfc_filter))                

ancombc_wrinkles_depth_lfc_filter <- rbind(ancombc_b_wrinkles_depth_lfc_filter,ancombc_s_wrinkles_depth_lfc_filter)
                    
                   
                  
                    
                  


### wrinkles_width

ancombc_b_wrinkles_width_lfc <- 
    filter(output_ancombc2_b_wrinkles_width,lfc_wrinkles_width < -2 | lfc_wrinkles_width > 2 )
ancombc_b_wrinkles_width_lfc_filter <- filter(ancombc_b_wrinkles_width_lfc,p_wrinkles_width < 0.05)

ancombc_s_wrinkles_width_lfc <- 
    filter(output_ancombc2_s_wrinkles_width,lfc_wrinkles_width < -2 | lfc_wrinkles_width > 2 )
ancombc_s_wrinkles_width_lfc_filter <- filter(ancombc_s_wrinkles_width_lfc,p_wrinkles_width < 0.05)



##
species_names <- ancombc_b_wrinkles_width_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_wrinkles_width_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_s_wrinkles_width_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_wrinkles_width_lfc_filter$taxon <- sample_ID_t$X2 

 #####
                    
ancombc_b_wrinkles_width_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_wrinkles_width_lfc_filter))                
                    
ancombc_s_wrinkles_width_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_wrinkles_width_lfc_filter))                

ancombc_wrinkles_width_lfc_filter <- rbind(ancombc_b_wrinkles_width_lfc_filter,ancombc_s_wrinkles_width_lfc_filter)
                    
                   
                  


### wrinkles_depth

ancombc_b_wrinkles_depth_lfc <- 
    filter(output_ancombc2_b_wrinkles_depth,lfc_wrinkles_depth < -2 | lfc_wrinkles_depth > 2 )
ancombc_b_wrinkles_depth_lfc_filter <- filter(ancombc_b_wrinkles_depth_lfc,p_wrinkles_depth < 0.05)

ancombc_s_wrinkles_depth_lfc <- 
    filter(output_ancombc2_s_wrinkles_depth,lfc_wrinkles_depth < -2 | lfc_wrinkles_depth > 2 )
ancombc_s_wrinkles_depth_lfc_filter <- filter(ancombc_s_wrinkles_depth_lfc,p_wrinkles_depth < 0.05)
                    
                    



##
species_names <- ancombc_b_wrinkles_depth_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_b_wrinkles_depth_lfc_filter$taxon <- sample_ID_t$X2
  
###                     
species_names <- ancombc_s_wrinkles_depth_lfc_filter$taxon

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
ancombc_s_wrinkles_depth_lfc_filter$taxon <- sample_ID_t$X2 

#####
                    
ancombc_b_wrinkles_depth_lfc_filter$treatment <- rep(c("b"), each = nrow(ancombc_b_wrinkles_depth_lfc_filter))                
                    
ancombc_s_wrinkles_depth_lfc_filter$treatment <- rep(c("s"), each = nrow(ancombc_s_wrinkles_depth_lfc_filter))                

ancombc_wrinkles_depth_lfc_filter <- rbind(ancombc_b_wrinkles_depth_lfc_filter,ancombc_s_wrinkles_depth_lfc_filter)
                    
                    

ancombc_barplot <- ggplot(ancombc_wrinkles_count_lfc_filter, aes(x = reorder(taxon,-lfc_wrinkles_count), y = lfc_wrinkles_count, fill = treatment)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "lfc wrinkles count") +
  scale_fill_manual(values = c("s" = "purple", "b" = "pink")) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  geom_text(aes(label = taxon), position = position_stack(vjust = 0.35), hjust = 0.5, size = 4) +
  coord_flip()
ggsave(filename = "/PATH/lfc_wrinkles_count.png", plot = ancombc_barplot, width = 12, height = 8, dpi = 600)

ancombc_barplot <- ggplot(ancombc_fine_depth_lfc_filter, aes(x = reorder(taxon,-lfc_fineliness_Depth), y = lfc_fineliness_Depth, fill = treatment)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "lfc fineliness depth") +
  scale_fill_manual(values = c("s" = "purple", "b" = "pink")) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  geom_text(aes(label = taxon), position = position_stack(vjust = 0.5), hjust = 0.5, size = 4) +
  coord_flip()
ggsave(filename = "/PATH/lfc_fine_depth.png", plot = ancombc_barplot, width = 12, height = 8, dpi = 600)

ancombc_barplot <- ggplot(ancombc_folds_count_lfc_filter, aes(x = reorder(taxon,-lfc_folds_count), y = lfc_folds_count, fill = treatment)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "lfc folds count") +
  scale_fill_manual(values = c("s" = "purple", "b" = "pink")) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  geom_text(aes(label = taxon), position = position_stack(vjust = 0.35), hjust = 0.5, size = 4) +
  coord_flip()
ggsave(filename = "/PATH/lfc_folds_count.png", plot = ancombc_barplot, width = 12, height = 8, dpi = 600)

ancombc_barplot <- ggplot(ancombc_folds_depth_lfc_filter, aes(x = reorder(taxon,-lfc_folds_depth), y = lfc_folds_depth, fill = treatment)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "lfc folds depth") +
  scale_fill_manual(values = c("s" = "purple", "b" = "pink")) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  geom_text(aes(label = taxon), position = position_stack(vjust = 0.35), hjust = 0.5, size = 4) +
  coord_flip()
ggsave(filename = "/PATH/lfc_folds_depth.png", plot = ancombc_barplot, width = 12, height = 8, dpi = 600)

ancombc_barplot <- ggplot(ancombc_pores_index_lfc_filter, aes(x = reorder(taxon,-lfc_pores_index), y = lfc_pores_index, fill = treatment)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "lfc pores index") +
  scale_fill_manual(values = c("s" = "purple", "b" = "pink")) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  geom_text(aes(label = taxon), position = position_stack(vjust = 0.35), hjust = 0.5, size = 4) +
  coord_flip()
ggsave(filename = "/PATH/lfc_pores_index.png", plot = ancombc_barplot, width = 12, height = 8, dpi = 600)

ancombc_barplot <- ggplot(ancombc_pores_mean_area_lfc_filter, aes(x = reorder(taxon,-lfc_pores_mean_area), y = lfc_pores_mean_area, fill = treatment)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "lfc pores mean aea") +
  scale_fill_manual(values = c("s" = "purple", "b" = "pink")) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  geom_text(aes(label = taxon), position = position_stack(vjust = 0.35), hjust = 0.5, size = 4) +
  coord_flip()
ggsave(filename = "/PATH/lfc_pores_mean_area.png", plot = ancombc_barplot, width = 12, height = 8, dpi = 600)


ancombc_pores_mean_volume_lfc_filter$taxon_2 <- paste0(ancombc_pores_mean_volume_lfc_filter$taxon,ancombc_pores_mean_volume_lfc_filter$treatment)

ancombc_barplot <- ggplot(ancombc_pores_mean_volume_lfc_filter, aes(x = reorder(taxon_2,-lfc_pores_mean_volume), y = lfc_pores_mean_volume,fill=treatment)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "lfc pores mean volume") +
  scale_fill_manual(values = c("s" = "purple", "b" = "pink")) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +

 geom_text(aes(label = paste(taxon, round(lfc_pores_mean_volume, 2))), position = position_dodge(width = 0.8), hjust = -0.5, size = 1) +  # Label for positive values
  geom_text(aes(label = paste(taxon, round(lfc_pores_mean_volume, 2))), position = position_dodge(width = 0.8), hjust = 0.5, size = 1) +  # Label for negative values

 # geom_text(aes(label = taxon), position = position_stack(vjust = 0.35), hjust = 0.5, size = 1) +
  coord_flip() 
ggsave(filename = "/PATH/lfc_pores_mean_volume.png", plot = ancombc_barplot, width = 12, height = 8, dpi = 600)

ancombc_barplot <- ggplot(ancombc_volumes_down_volume_lfc_filter, aes(x = reorder(taxon,-lfc_volumes_down_volume), y = lfc_volumes_down_volume, fill = treatment)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "lfc wrinkles count") +
  scale_fill_manual(values = c("s" = "purple", "b" = "pink")) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  geom_text(aes(label = taxon), position = position_stack(vjust = 0.35), hjust = 0.5, size = 4) +
  coord_flip()
ggsave(filename = "/PATH/lfc_volumes_down_volume.png", plot = ancombc_barplot, width = 12, height = 8, dpi = 600)

ancombc_barplot <- ggplot(ancombc_volumes_up_volume_lfc_filter, aes(x = reorder(taxon,-lfc_volumes_up_volume), y = lfc_volumes_up_volume, fill = treatment)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "lfc wrinkles count") +
  scale_fill_manual(values = c("s" = "purple", "b" = "pink")) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  geom_text(aes(label = taxon), position = position_stack(vjust = 0.35), hjust = 0.5, size = 4) +
  coord_flip()
ggsave(filename = "/PATH/lfc_volumes_up_volume.png", plot = ancombc_barplot, width = 12, height = 8, dpi = 600)

ancombc_barplot <- ggplot(ancombc_wrinkles_depth_lfc_filter, aes(x = reorder(taxon,-lfc_wrinkles_depth), y = lfc_wrinkles_depth, fill = treatment)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "lfc wrinkles count") +
  scale_fill_manual(values = c("s" = "purple", "b" = "pink")) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  geom_text(aes(label = taxon), position = position_stack(vjust = 0.35), hjust = 0.5, size = 4) +
  coord_flip()
ggsave(filename = "/PATH/lfc_wrinkles_depth.png", plot = ancombc_barplot, width = 12, height = 8, dpi = 600)

ancombc_barplot <- ggplot(ancombc_wrinkles_width_lfc_filter, aes(x = reorder(taxon,-lfc_wrinkles_width), y = lfc_wrinkles_width, fill = treatment)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "lfc wrinkles count") +
  scale_fill_manual(values = c("s" = "purple", "b" = "pink")) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  geom_text(aes(label = taxon), position = position_stack(vjust = 0.35), hjust = 0.5, size = 4) +
  coord_flip()
ggsave(filename = "/PATH/lfc_wrinkles_width.png", plot = ancombc_barplot, width = 12, height = 8, dpi = 600)


### color palette to use

group.colors <- c("Propionibacteriaceae.g__Cutibacterium.__" = "#db23b3", 
    "Neisseriaceae.g__uncultured.s__uncultured_bacterium" = "#A3E4D7", 
    "Corynebacteriaceae.g__Corynebacterium.s__Corynebacterium_kroppenstedtii" ="#6D9F06", 
    "Streptococcaceae.g__Streptococcus.__" = "#4E7705", 
    "Staphylococcaceae.g__Staphylococcus.__"= "#CC79A7", 
    "Micrococcaceae.g__Micrococcus.__"="#EFB6D6",
    "Corynebacteriaceae.g__Corynebacterium.__"="#F09163",
    "Moraxellaceae.g__Moraxella.__"="#56B4E9",
    "Pasteurellaceae.g__Haemophilus.__"="#4991BA",
    "Micrococcaceae.g__Rothia.__"="#154a69",
    "Corynebacteriaceae.g__Corynebacterium.s__Corynebacterium_bovis"="#C17754",
    "Chloroplast.g__Chloroplast.__"="#e36f39",              
    "Corynebacteriaceae.g__Lawsonella.__"="#854E01",
    "Actinomycetaceae.g__Actinomyces.__"="#B85509",
    "Lactobacillaceae.g__Lactobacillus.s__Lactobacillus_iners"="#f28735",
    "Moraxellaceae.g__Enhydrobacter.__"="#9D654C", 
    "Neisseriaceae.g__Neisseria.__"="#B80F09",
    "Veillonellaceae.g__Veillonella.__"="#FAF373",
    "Streptococcaceae.g__Lactococcus.__"="#A9D453",
    "Micrococcaceae.g__Kocuria.__"="#D5E3D7","other.species"="#9a9c9a")
#microshades_cvd_palettes


combined_taxa <- rbind(skinome_taxa_ra, benchmark_taxa_ra)


combined_treatments_taxa <- combined_taxa[,-c(1:2)]
rownames(combined_treatments_taxa) <- combined_taxa$sub_detail
combined_treatments_taxa_t <- t(combined_treatments_taxa)

combined_treatments_taxa_t <- data.frame(combined_treatments_taxa_t)

####
combined_treatments_taxa_t$sum_species <- rowSums(combined_treatments_taxa_t[,1:ncol(combined_treatments_taxa_t)])
combined_treatments_taxa_t <- combined_treatments_taxa_t[order(combined_treatments_taxa_t$sum_species, 
                                                               decreasing = TRUE),]
combined_treatments_taxa_top_20 <- combined_treatments_taxa_t[1:20,]

## removing the sum_species column

combined_treatments_taxa_top_20 <- combined_treatments_taxa_top_20[ , -which(names(combined_treatments_taxa_top_20)
                                                                             %in% c("sum_species"))]
### adding a row for all other that top 20 species
other_species_value <- NULL
                    
for (i in 1:ncol(combined_treatments_taxa_top_20)) {
  other_species_value <-cbind(other_species_value,(1-sum(combined_treatments_taxa_top_20[,i])))
}

other_species_value <- data.frame(other_species_value)
colnames(other_species_value) <- colnames(combined_treatments_taxa_top_20)
combined_treatments_taxa_top_20 <- rbind(combined_treatments_taxa_top_20,other_species_value)
row.names(combined_treatments_taxa_top_20)[row.names(combined_treatments_taxa_top_20) == "1"] <- "other.species"


### shortening the names

species_names <- rownames(combined_treatments_taxa_top_20)

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
combined_treatments_taxa_top_20$taxonomy <- sample_ID_t$X2

###combining to make it good for plotting based on abundance

rownames(combined_treatments_taxa_top_20) <- combined_treatments_taxa_top_20$taxonomy
combined_treatments_taxa_top_20 <- combined_treatments_taxa_top_20[ , -which(names(combined_treatments_taxa_top_20)
                                                                   %in% c("taxonomy"))]

combined_treatments_taxa_top_20_t <- t(combined_treatments_taxa_top_20)
combined_treatments_taxa_top_20_t <- data.frame(combined_treatments_taxa_top_20_t)

top_20_rearranged <- combined_treatments_taxa_top_20_t %>% 
  mutate(row_name = rownames(combined_treatments_taxa_top_20_t)) %>% ### adds a column with the row names
  relocate(row_name) %>%
  gather('species', 'abundance', 2:(ncol(combined_treatments_taxa_top_20_t)+1)) %>% #### collects the 4 columns into a single column
  group_by(row_name) %>% #### I guess here we focus on each id, so the following functions are gonna focus on each row and what is going on there
  mutate(dominant_species = species[which.max(abundance)],##### now we're going to add two columns here. first new column will be in row 1 which one of the 4 columns in the initial table has the max value
         dominant_species_abunance = max(abundance)) %>% ##### the second column is going to be what the value for the max at this row is
  arrange(dominant_species, desc(dominant_species_abunance)) %>% ##### here we just sort it based on the max value at each max assigned probablity, so which of the initial 4 columns is most present
  ungroup() %>%  #### I guess get rid of the focusing on working on each id, meaning row separately
  mutate(row_name = forcats::fct_inorder(factor(row_name))) ### turning row_nums into factors





#### plotting all the samples

all_top_species_silva_plot <- ggplot(top_20_rearranged, aes(x=row_name, y=abundance, fill = species)) +
  geom_col() +
  geom_bar(position="fill", stat="identity") +
  labs(title = "all samples top species for case") +
  scale_fill_manual(values = group.colors) +
  theme(
        axis.text.x=element_text(angle = 90, hjust = 1,size=6),
       axis.ticks.x=element_blank())

all_top_species_silva_plot
ggsave(filename = "/PATH/all_top_species_silva_plot.pdf", plot = all_top_species_silva_plot, width = 12, height = 8)


subject_23_taxa_top_20 <- combined_treatments_taxa_top_20[,c("X23_b5","X23_b8","X23_s5","X23_s8","taxonomy")]

ra_subject_23_long <- gather(subject_23_taxa_top_20,"sample","abundance",-taxonomy)                    

ra_cluster_sample_23_20_plot <- ggplot(ra_subject_23_long, aes(x=sample, y=abundance, fill = taxonomy)) +
  geom_col() +
  geom_bar(position="fill", stat="identity") +
  labs(title = "Top 20 samples for subject 23") +
  scale_fill_manual(values = group.colors) +
  theme(
        axis.text.x=element_text(angle = 90, hjust = 1,size=10),
       axis.ticks.x=element_blank())
ggsave(filename = "/PATH/average_ra_subject_23_20_plot_2.pdf", plot = ra_cluster_sample_23_20_plot, width = 12, height = 8)

ra_cluster_sample_23_20_plot


### looping so I can plot individually -- this is 14 graphs

for (i in seq(1, 53, by = 4)) {
  print(i)
  df <- top_20_rearranged_2[c(i:(i+3)),]
  sample_ID <- lapply(df$row_name, function(x) str_split(x,"_"))
  sample_ID <- data.frame(sample_ID)
                    sample_ID
  name <- paste0("subject_",sample_ID[1,1])
  print(name)
  rearranged_df <- df %>% 
  gather('species', 'abundance', 2:21) 
  comp_plot <- ggplot(rearranged_df, aes(x=row_name, y=abundance, fill = species)) +
  geom_col() +
  geom_bar(position="fill", stat="identity") +
  labs(title = name) +
  scale_fill_manual(values = group.colors) +
  theme(axis.text.x=element_text(angle = 90, hjust = 1,size=8),
       axis.ticks.x=element_blank())
  file_name <- paste("/PATH/species_composition_",name,".png",sep="")
#  ggsave(filename = file_name, plot = comp_plot, width = 12, height = 8, dpi = 600) 
}


taxa_combined_dCLR <- rbind(skinome_taxa_delta_CLR,benchmark_taxa_delta_CLR)

## picking top 20 to add to the species that are spearman/ANCOMBC2 selected

top_20_taxa <- combined_treatments_taxa_t[1:20,]

## removing the sum_species column

top_20_taxa <- top_20_taxa[ , -which(names(top_20_taxa) %in% c("sum_species"))]

## picking the taxa to focus on

taxa_to_focus_on <- c(ancombc_spearman_skinome_taxa_uniq,ancombc_spearman_benchmark_taxa_uniq,rownames(top_20_taxa))
taxa_to_focus_on <- unique(taxa_to_focus_on)

### fixing the taxa names

selected_taxa_combined_dCLR <- taxa_combined_dCLR[,taxa_to_focus_on]
selected_taxa_combined_dCLR_2 <- selected_taxa_combined_dCLR

species_names <- colnames(selected_taxa_combined_dCLR)

sample_ID <- lapply(species_names, function(x) str_split(x,"f__"))
sample_ID <- data.frame(sample_ID)

sample_ID_t <- t(sample_ID)
sample_ID_t <- data.frame(sample_ID_t)
                    
colnames(selected_taxa_combined_dCLR_2) <- sample_ID_t$X2
                    
selected_taxa_combined_dCLR_2 <- cbind(taxa_combined_dCLR[,c(1:3)],selected_taxa_combined_dCLR_2)
                    
## ordering using subject detail

selected_taxa_combined_dCLR_2 <- selected_taxa_combined_dCLR_2[order(selected_taxa_combined_dCLR_2$sub_detail,
                                                                     decreasing=FALSE),]

### prepping dataframe
                    
selected_taxa_combined_dCLR_3 <- selected_taxa_combined_dCLR_2[,-c(2,3)]
selected_taxa_combined_dCLR_gather <- gather(selected_taxa_combined_dCLR_3,taxon,deltaCLR,-sub_detail)                    

### heatmap
heatmap_plot <- ggplot(selected_taxa_combined_dCLR_gather, aes(x = sub_detail, y = taxon, fill = deltaCLR)) +
  geom_tile(width = 2) +
  scale_fill_gradient(low = "blue", high = "yellow") +  # Adjust the color scale as needed
  theme_minimal() +
  labs(title = "Delta CLR", x = "Sample", y = "Taxon") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) 
ggsave(filename = "/PATH/deltaCLR_heatmap.png", plot = heatmap_plot, width = 12, height = 8, dpi = 600)



### bubble plot
bubble_plot <- ggplot(selected_taxa_combined_dCLR_gather, aes(x = sub_detail, y = taxon, size = abs(deltaCLR), color = ifelse(deltaCLR > 0, "yellow", ifelse(deltaCLR < 0, "purple", "black")))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 5)) +  # Adjust the size range as needed
  scale_color_manual(values = c("purple","yellow","black")) +  # Set colors for negative and positive
  labs(title = "Delta CLR Taxa", x = "Sample", y = "Taxa", size = "Absolute Delta CLR") +
  theme(legend.position = "none",axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave(filename = "/PATH/deltaCLR_bubbleplot.png", plot = bubble_plot, width = 12, height = 8, dpi = 600)
bubble_plot 

