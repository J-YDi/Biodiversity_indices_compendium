#_______________________________________________________________________________
# Title              : 06_Beta_index_analysis.r
# Date               : 24/11/2026
# Object             : Script to analyze beta biodiversity indices
# Authors            : Jean-Yves Dias
# R version          : 4.5.0
# Github link        : 
# Reproducibility: package versions are recorded in renv.lock.
# Run install.packages("renv") if needed, then renv::restore() before running this script.
#_______________________________________________________________________________

#_______________________________ Packages_______________________________________####

# Function to install packages if not present and/or load them
loadpackages <- function(packages){
  for (pkg in packages){
    if (!requireNamespace(pkg,quietly = T)){
      install.packages(pkg)
      library(pkg,character.only = T)
    }else{
      library(pkg,character.only = T)
    }
  }
}

packages_needed <- c("readr","dplyr","tidyr","stringr","dendextend","ggplot2",
                     "tidyverse","dendextend","circlize","corrplot","cowplot",
                     "factoextra","FactoMineR","viridis","GGally","cluster",
                     "clValid","vegan","ggrepel","forcats","ggcorrplot","mclust")

loadpackages(packages_needed)

#_____________________________Useful functions__________________________________####
cluster_quality <- function(data, k_min = 2, k_max = 8,
                            indices = c("silhouette", "dunn", "elbow"),
                            hc_method = "ward.D2",dist_meth = "euclidean",
                            return_table = TRUE) {
  
  k_values <- k_min:k_max
  results <- data.frame()
  
  # Distance pour les indices nécessitant dist
  d <- dist(data,dist_meth)
  
  for (k in k_values) {
    # Clustering hiérarchique
    hc <- hclust(d, method = hc_method)
    clusters <- cutree(hc, k = k)
    
    # Silhouette
    if ("silhouette" %in% indices) {
      sil <- silhouette(clusters, d)
      results <- rbind(results,
                       data.frame(k = k,
                                  method = "silhouette",
                                  value = mean(sil[, "sil_width"])))
    }
    
    # Dunn
    if ("dunn" %in% indices) {
      dunn_val <- dunn(d, clusters)
      results <- rbind(results,
                       data.frame(k = k,
                                  method = "dunn",
                                  value = dunn_val))
    }
    
    # Elbow / WCSS
    if ("elbow" %in% indices) {
      wcss <- sum(sapply(unique(clusters), function(cl) {
        pts <- data[clusters == cl, , drop = FALSE]
        sum(rowSums((pts - colMeans(pts))^2))
      }))
      results <- rbind(results,
                       data.frame(k = k,
                                  method = "elbow",
                                  value = wcss))
    }
  }
  
  # Graphiques
  par(mfrow = c(1, length(indices)))
  for (m in indices) {
    sub <- results[results$method == m, ]
    plot(sub$k, sub$value, type = "b",
         xlab = "Nombre de clusters",
         ylab = m,
         main = paste(m, "index"))
  }
  par(mfrow = c(1,1))
  
  if (return_table) return(results)
  invisible(NULL)
}
# Indices PA #####
#__________________________________Loading data_________________________________####

data <- read_csv("data/beta/beta_values_mite_wide_mite_P.csv")
data_long <- read_csv("data/beta/beta_values_mite_long_mite_P.csv")

#___________________________Detect synonyms and discard them____________________####

# Correlation
mat <- data_long |> 
  tidyr::pivot_wider(names_from = index, values_from = value) |> 
  dplyr::select(-Sample)

cor_full <- cor(mat, use = "pairwise.complete.obs")

ggcorrplot(cor_full, hc.order = TRUE, type = "lower",
           outline.color = "white", tl.cex = 8)

idx <- which(abs(cor_full) >= 0.9999 & upper.tri(cor_full), arr.ind = TRUE)
syn <- unique(c(rownames(cor_full)[idx[, 1]], colnames(cor_full)[idx[, 2]]))
cor_syn <- cor_full[syn, syn]

# Ordre sur |r| pour que les corrélations à -1 soient regroupées avec leur bloc
ord <- hclust(as.dist(1 - abs(cor_syn)))$order
cor_syn <- cor_syn[ord, ord]

mask <- ifelse(abs(cor_syn) >= 0.9999, 0, 1)

ggcorrplot(cor_syn, type = "lower", show.diag = FALSE,
           p.mat = mask, sig.level = 0.5, insig = "blank",
           lab = TRUE, lab_size = 3,legend.title = "Correlation",
           outline.color = "white", tl.cex = 9) +
  theme(panel.grid = element_blank())
ggsave('correlations_beta_P_0.9999_indices.png', path = "output/fig/beta/indices/", dpi = 900, width = 150, height = 150, units = 'mm')

# Lit of synonyms
grp <- cutree(hclust(as.dist(1 - abs(cor_full))), h = 1e-4)
syn_groups <- split(names(grp), grp)
syn_groups <- syn_groups[lengths(syn_groups) > 1]
syn_groups



#______________________Some basic representations of the data___________________####

# # All
# ggplot(data_long)+
#   geom_line(aes(x=Sample,y=value))+
#   facet_wrap(~index,scale = "free_y")

# We do not consider some synonyms for the lollipop plot
data_long <- data_long |>
  filter(!index %in% c("1_P","50_P","102_P","109_P","113_P","117_P","118_P",
                       "119_P","5_P","104_P","110_P","79_P","39_P","107_P","43_P"))

data_long[data_long$index == "80_P", "index"] <- "80_P = 1-1_P"
data_long[data_long$index == "48_P", "index"] <- "48_P = 1-50_P = 2*101_P"
data_long[data_long$index == "85_P", "index"] <- "85_P = 102_P = 109_P = 113_P = 117_P = 118_P+1"
data_long[data_long$index == "40_P", "index"] <- "40_P = 119_P = 5_P/log(2) = 2*104_P = 2*110_P = S*(1-79_P) = (RICH/2)(1-39_P)"
data_long[data_long$index == "105_P", "index"] <- "105_P = 107_P = 1-43_P"
data_long[data_long$index == "108_P", "index"] <- "108_P = 2*92_P"
data_long[data_long$index == "87_P", "index"] <- "87_P = 116_P"

data_long[data_long$index == "101_P", "index"] <- "101_P = 48_P/2 = 1-50_P/2"
data_long[data_long$index == "116_P", "index"] <- "116_P = 87_P"
data_long[data_long$index == "92_P", "index"] <- "92_P = 108_P/2"



# Calculate some stats to the plot
data_stats <- data_long |> 
  group_by(index) |> 
  arrange(Sample, .by_group = TRUE) |> 
  mutate(diff_value = abs(value - lag(value)) / mean(value, na.rm = TRUE)) |> 
  filter(!is.na(diff_value)) |> 
  summarise(mean_value = mean(diff_value),
            sd_value   = sd(diff_value)/mean_value,
            .groups = "drop")

# PA indices

levels_index <- data_long$index %>%
  unique() %>%
  .[order(as.numeric(str_extract(., "\\d+")))]

data_long$index <- factor(data_long$index, levels = levels_index)

levels_index <- data_stats$index %>%
  unique() %>%
  .[order(as.numeric(str_extract(., "\\d+")))]

data_stats$index <- factor(data_stats$index, levels = levels_index)

data_long <- data_long %>%
  mutate(
    Sample_num = as.numeric(str_extract(Sample, "^[0-9]+")),
    Sample = fct_reorder(Sample, Sample_num)
  )

data_long_P <- filter(data_long, !index %in% c("87_P = 116_P","88_P","89_P","90_P","91_P","92_P = 108_P/2",
                                               "45_P","46_P","48_P = 2*101_P = 1-50_P","49_P","51_P","52_P","48_P = 1-50_P = 2*101_P") )
data_stats_P <- filter(data_stats, !index %in% c("87_P = 116_P","88_P","89_P","90_P","91_P","92_P = 108_P/2",
                                               "45_P","46_P","48_P = 2*101_P = 1-50_P","49_P","51_P","52_P","48_P = 1-50_P = 2*101_P") )

ggplot(data_long_P) +
  geom_segment(aes(x = Sample,y=0, yend = value), col = "indianred1",
               linewidth = 1, alpha = 0.4) +
  geom_point(aes(x = Sample, y = value), col = "indianred1", size = 1.7) +
  geom_label(data = filter(data_stats_P),
             aes(x = 17, y = 0.02, label = paste0("Δ = ", round(mean_value * 100), " % ; CVΔ = ", round(sd_value, 2))),
             color = "black", size = 4,alpha=0.5,linewidth=0) +
  facet_wrap(~ index, scales = "free_y", ncol = 6,
             labeller = label_wrap_gen(width = 37))+
  labs(x = "Sample", y = "Index value") +
  theme(strip.text = element_text(face = "bold", color = "white",
                                  hjust = 0, size = 12),
        strip.background = element_rect(fill = "indianred1"),
        axis.title = element_text(size = 15),
        axis.text.y = element_text(size = 12,face = "bold"),
        axis.text.x = element_text(size = 3.7,angle=90,hjust = 1,vjust = 0.5))
ggsave('values_beta_P_indices.png', path = "output/fig/beta/indices/", dpi = 900, width = 600, height = 300, units = 'mm')

# ggplot(filter(data_stats_P, mean_value <= 1 & mean_value >= 0)) +
#   geom_point(aes(x = reorder(index, mean_value), y = mean_value)) +
#   geom_errorbar(aes(
#     x = reorder(index, mean_value),
#     ymin = mean_value - sd_value,
#     ymax = mean_value + sd_value
#   ), width = 0.2)+
#   labs(x = "Index", y = "Mean index value") +
#   theme(axis.text.x = element_text(size = 12, angle=90,hjust = 1,vjust = 0.5), 
#         axis.text.y = element_text(size = 12,face = "bold"),
#         axis.title = element_text(size = 15))
# ggsave('mean_values_beta_P_indices.png', path = "output/fig/beta/indices/", dpi = 900, width = 250, height = 150, units = 'mm')

# ggplot(filter(data_stats_P)) +
#   geom_point(aes(x = reorder(index, abs(sd_value/mean_value)), y = abs(sd_value/mean_value))) +
#   labs(x = "Index", y = "Mean index value") +
#   theme(axis.text.x = element_text(size = 12, angle=90,hjust = 1,vjust = 0.5), 
#         axis.text.y = element_text(size = 12,face = "bold"),
#         axis.title = element_text(size = 15))

levels_index <- data_long$index %>%
  unique() %>%
  .[order(as.numeric(str_extract(., "\\d+")),decreasing = T)]

data_long$index <- factor(data_long$index, levels = levels_index)

zeros <- ggplot(filter(data_long, value == 0 & !index %in% c("87_P = 116_P","88_P","89_P","90_P","91_P","92_P = 108_P/2",
                                                            "45_P","46_P","48_P = 2*101_P = 1-50_P","49_P","51_P","52_P","48_P = 1-50_P = 2*101_P"))) +
  geom_point(aes(x = Sample, y = index),size=10,shape=15) +
  labs(x = "Samples", y = "Index with 0") +
  theme(axis.text.x = element_text(size = 8), 
        axis.text.y = element_text(size = 12,face = "bold"),
        axis.title = element_text(size = 15))
zeros
# ones <- ggplot(filter(data_long, value == 1 & !index %in% c("87_P = 116_P","88_P","89_P","90_P","91_P","92_P = 108_P/2",
#                                                             "45_P","46_P","48_P = 2*101_P = 1-50_P","49_P","51_P","52_P","48_P = 1-50_P = 2*101_P"))) +
#   geom_point(aes(x = Sample, y = index),size=12,shape=15) +
#   labs(x = "Samples", y = "Index with 1") +
#   theme(axis.text.x = element_text(size = 8), 
#         axis.text.y = element_text(size = 12,face = "bold"),
#         axis.title = element_text(size = 15))
# plot_grid(zeros,ones,rel_widths = c(3,1))
ggsave('extreme_values_beta_P_indices.png', path = "output/fig/beta/indices/", dpi = 900, width = 220, height = 100, units = 'mm')



data_long_Pdec <- filter(data_long, index %in% c("87_P = 116_P","88_P","89_P","90_P","91_P","92_P = 108_P/2",
                                                  "45_P","46_P","48_P = 2*101_P = 1-50_P","49_P","51_P","52_P","48_P = 1-50_P = 2*101_P") )
data_stats_Pdec <- filter(data_stats, index %in% c("87_P = 116_P","88_P","89_P","90_P","91_P","92_P = 108_P/2",
                                                   "45_P","46_P","48_P = 2*101_P = 1-50_P","49_P","51_P","52_P","48_P = 1-50_P = 2*101_P") )

ggplot(data_long_Pdec) +
  geom_segment(aes(x = Sample,y=0, yend = value), col = "turquoise3",
               linewidth = 1, alpha = 0.4) +
  geom_point(aes(x = Sample, y = value), col = "turquoise3", size = 1.7) +
  geom_label(data = filter(data_stats_Pdec),
             aes(x = 17.5, y = 0, label = paste0("Δ = ", round(mean_value * 100), " % ; CVΔ = ", round(sd_value, 2))),
             color = "black", size = 4,alpha=0.5,linewidth=0) +
  facet_wrap(~ index,scale = "free_y",ncol = 3) +
  labs(x = "Sample", y = "Index value") +
  theme(strip.text = element_text(face = "bold", color = "white",
                                  hjust = 0, size = 10),
        strip.background = element_rect(fill = "turquoise3"),
        axis.title = element_text(size = 15),
        axis.text.y = element_text(size = 12,face = "bold"),
        axis.text.x = element_text(size = 3.7,angle=90,hjust = 1,vjust = 0.5))
ggsave('values_beta_Pdec_indices.png', path = "output/fig/beta/indices/", dpi = 900, width = 300, height = 200, units = 'mm')




# ALL VARIABLES SELECT #############____________________________________________
#________________________________________PCA____________________________________####
data_pca <- select(data,-Sample)

data_pca <- select(data_pca,-c("80_P", "101_P","50_P","102_P","109_P","113_P","117_P","118_P",
                               "119_P","5_P","104_P","110_P","79_P","39_P",
                               "105_P","107_P","108_P","116_P"))

PCA_results <- PCA(data_pca)
PCA_results_t <- PCA(t(data_pca))

fviz_screeplot(PCA_results) # Screeplot

# PCA viz with colour arrows

# Create the color code
group_PC <- names(data_pca)[names(data_pca) %in% c("87_P","88_P","89_P","90_P","91_P","92_P",
                                          "45_P","46_P","48_P","49_P","50_P","51_P","52_P")]
group_P <-  names(data_pca)[!names(data_pca) %in% c("87_P","88_P","89_P","90_P","91_P","92_P",
                                           "45_P","46_P","48_P","49_P","50_P","51_P","52_P")]


# Distinguishing the dimensions
color_vector <- rep("Misrepresented", length(colnames(data_pca)))
names(color_vector) <- colnames(data_pca)
color_vector[group_PC] <- "PC"
color_vector[group_P] <- "P"


# PCA viz with colour arrows

PCA <- fviz_pca_var(PCA_results, axes = c(1, 2), repel = T ,col.var = color_vector, legend = "none", 
                    palette = c("indianred1","turquoise3"),title="", ggtheme = theme_minimal()) +
  theme(
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12)
  )
PCA
ggsave('PCA_beta_P_all.png', path = "output/fig/beta/indices/", dpi = 1200, width = 250, height = 250, units = 'mm')

fviz_contrib(PCA_results, choice = "var", axes = 1)
fviz_contrib(PCA_results, choice = "var", axes = 2)

corrplot(t(PCA_results$var$contrib),
         is.corr = FALSE,
         method = "pie",col = viridis(200),number.cex = 0.5)

# To check for a spatial dissimilarity we check by see the individuals position by region
fviz_pca_ind(PCA_results_t,addEllipses = F,repel = T,col.ind = "indianred1"
             ,title="", ggtheme = theme_minimal(),legend = "none")

#______________________Clusterings______________________________________________####
data <- read_csv("data/beta/beta_values_mite_wide_mite_P.csv")

data_clust <- select(data,-c(Sample,"80_P", "101_P","50_P","102_P","109_P","113_P","117_P","118_P",
                                             "119_P","5_P","104_P","110_P","79_P","39_P",
                                             "105_P","107_P","108_P","116_P"))

wcss <- function(X, cl) sum(sapply(unique(cl), function(g){ p <- X[cl == g, , drop = FALSE]; sum(sweep(p, 2, colMeans(p))^2) }))

data_mat <- as.matrix(data_clust)

data_scaled <- t(scale(data_mat))
dist_data <- dist(data_scaled)
hc <- hclust(dist_data, "ward.D2")

tab <- t(sapply(2:10, function(k) {
  cl <- cutree(hc, k)
  c(k = k, sil = mean(silhouette(cl, dist_data)[, "sil_width"]), dunn = dunn(dist_data, cl), wcss = wcss(data_scaled, cl))
}))
wcss_derivative  <- c(NA, diff(tab[, "wcss"], differences = 2), NA)
k_sel <- tab[which.max(wcss_derivative), "k"]


set.seed(1)
ari <- sapply(2:6, function(k) {
  cl0 <- cutree(hc, k)
  mean(replicate(200, {
    i <- sample(nrow(data_mat), replace = TRUE); xb <- scale(data_mat[i, ]); xb[is.na(xb)] <- 0
    adjustedRandIndex(cl0, cutree(hclust(dist(t(xb)), "ward.D2"), k))
  }))
})
print(round(cbind(tab, wcss_derivative = wcss_derivative), 3))
cat("ARI bootstrap k=2..6 :", round(ari, 3), "\n")
k_ARI <- which.max(round(ari, 3)) + 1
round(ari, 3)
if (k_sel != k_ARI) warning("Le coude (k = ", k_sel, ") differe du k stable selon ARI (k = ", k_ARI, ").")

## Dendrogramme
codes <- c("87_P","88_P","89_P","90_P","91_P","92_P",
           "45_P","46_P","48_P","49_P","50_P","51_P","52_P")

fam <- function(l) {
  ifelse(l %in% codes, "turquoise3", "indianred1")
}

cl <- cutree(hc, k_sel); dend <- as.dendrogram(hc); lab <- labels(dend)
grp_order  <- unique(cl[lab])

dend <- color_branches(dend, k = k_sel,col = c("#008585", "#4DAF4A", "magenta4"))
dend <- color_labels(dend, col = fam(lab)); dend <- set(dend, "branches_lwd", 3); dend <- set(dend, "labels_cex", 0.95)
png("output/fig/beta/indices/Fig_Clustering_beta_P_wardD2.png", width = 1500, height = 1500, res = 150); par(mar = c(3, 1, 1, 7))
plot(dend, horiz = TRUE, axes = TRUE); dev.off()
cat("Figure ecrite :", "output/fig/beta/indices/Fig_Clustering_beta_P_wardD2.png", "\n")
cat("Groupes (k =", k_sel, ") :\n"); for (g in sort(unique(cl))) cat("  groupe", g, ":", paste(names(cl)[cl == g], collapse = ", "), "\n")

cl <- cutree(hc, k_ARI); dend <- as.dendrogram(hc); lab <- labels(dend)
grp_order  <- unique(cl[lab])

dend <- color_branches(dend, k = k_ARI,col = c("#008585", "#4DAF4A", "magenta4","navy","maroon1"))
dend <- color_labels(dend, col = fam(lab)); dend <- set(dend, "branches_lwd", 3); dend <- set(dend, "labels_cex", 0.95)
png("output/fig/beta/indices/Fig_Clustering_beta_P_wardD2_ARI.png", width = 1500, height = 1500, res = 150); par(mar = c(3, 1, 1, 7))
plot(dend, horiz = TRUE, axes = TRUE); dev.off()
cat("Figure ecrite :", "output/fig/beta/indices/Fig_Clustering_beta_P_wardD2_ARI.png", "\n")
cat("Groupes (k =", k_sel, ") :\n"); for (g in sort(unique(cl))) cat("  groupe", g, ":", paste(names(cl)[cl == g], collapse = ", "), "\n")

# NMDS 
cluster_quality(data_pca_scaled, return_table = TRUE)
nmds <- metaMDS(dist(t(data_pca_scaled)), k = 4, trymax = 999)

scores_df <- as.data.frame(scores(nmds))  # x,y
scores_df$Sample <- rownames(scores_df)

clusters <- cutree(hclust(dist(t(data_pca_scaled)), method = "ward.D2"), k = 3)
scores_df$Cluster <- factor(clusters)

NMDS <- ggplot(scores_df, aes(x = NMDS1, y = NMDS2, color = Cluster)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = Sample), max.overlaps = Inf, box.padding = 0.5) +
  theme_minimal() +
  geom_label(aes(x=-5,y=-10,label = paste("Stress:",round(nmds$stress,4))),
             color = "black",linewidth = 0)+
  theme(legend.position = "none")+
  labs(title = NULL,
       x = "NMDS1", y = "NMDS2")+
  scale_color_discrete(palette = c("red", "blue", "green2", "orange","magenta"))
NMDS
ggsave('NMDS_k3_beta_P_all.png', path = "output/fig/beta/indices/", dpi = 1200, width = 250, height = 150, units = 'mm')


# Indices A #####
#__________________________________Loading data_________________________________####

data <- read_csv("data/beta/beta_values_mite_wide_mite_A.csv")
data_long <- read_csv("data/beta/beta_values_mite_long_mite_A.csv")

#___________________________Detect synonyms and discard them____________________####

# Correlation
mat <- data_long |> 
  tidyr::pivot_wider(names_from = index, values_from = value) |> 
  dplyr::select(-Sample)

cor_full <- cor(mat, use = "pairwise.complete.obs")

ggcorrplot(cor_full, hc.order = TRUE, type = "lower",
           outline.color = "white", tl.cex = 8)

idx <- which(abs(cor_full) >= 0.9999 & upper.tri(cor_full), arr.ind = TRUE)
syn <- unique(c(rownames(cor_full)[idx[, 1]], colnames(cor_full)[idx[, 2]]))
cor_syn <- cor_full[syn, syn]

# Ordre sur |r| pour que les corrélations à -1 soient regroupées avec leur bloc
ord <- hclust(as.dist(1 - abs(cor_syn)))$order
cor_syn <- cor_syn[ord, ord]

mask <- ifelse(abs(cor_syn) >= 0.9999, 0, 1)

ggcorrplot(cor_syn, type = "lower", show.diag = FALSE,
           p.mat = mask, sig.level = 0.5, insig = "blank",
           lab = TRUE, lab_size = 3,legend.title = "Correlation",
           outline.color = "white", tl.cex = 9) +
  theme(panel.grid = element_blank())
ggsave('correlations_beta_A_0.9999_indices.png', path = "output/fig/beta/indices/", dpi = 900, width = 150, height = 150, units = 'mm')

# Lit of synonyms
grp <- cutree(hclust(as.dist(1 - abs(cor_full))), h = 1e-4)
syn_groups <- split(names(grp), grp)
syn_groups <- syn_groups[lengths(syn_groups) > 1]
syn_groups


#______________________Some basic representations of the data___________________####

# # All
# ggplot(data_long)+
#   geom_line(aes(x=Sample,y=value))+
#   facet_wrap(~index,scale = "free_y")

# We do not consider some synonyms for the lollipop plot
data_long <- data_long |>
  filter(!index %in% c("10_A","100_A","14_A","21_A","77_A","30_A","66_2_A",
                       "40_A","55_A","66_1_A","9_A"))

data_long[data_long$index == "11_A", "index"] <- "11_A = 10_A/RICH"
data_long[data_long$index == "7_A", "index"] <- "7_A = 200(1-100_A)"
data_long[data_long$index == "13_A", "index"] <- "13_A = 14_A/ln(10)"
data_long[data_long$index == "22_A", "index"] <- "22_A = 2*21_A"
data_long[data_long$index == "32_A", "index"] <- "32_A = 77_A = 30_A/sqrt(RICH) = 66_2_A/sqrt(RICH)"
data_long[data_long$index == "41_A", "index"] <- "41_A = 40_A/RICH"
data_long[data_long$index == "95_A", "index"] <- "95_A = 2*55_A"
data_long[data_long$index == "61_A", "index"] <- "61_A = 66_1_A"
data_long[data_long$index == "69_A", "index"] <- "69_A = (1+9_A)/2"



# Calculate some stats to the plot
data_stats <- data_long |> 
  group_by(index) |> 
  arrange(Sample, .by_group = TRUE) |> 
  mutate(diff_value = abs(value - lag(value)) / mean(value, na.rm = TRUE)) |> 
  filter(!is.na(diff_value)) |> 
  summarise(mean_value = mean(diff_value),
            sd_value   = sd(diff_value)/mean_value,
            .groups = "drop")

# A indices

levels_index <- data_long$index %>%
  unique() %>%
  .[order(as.numeric(str_extract(., "\\d+")))]

data_long$index <- factor(data_long$index, levels = levels_index)

levels_index <- data_stats$index %>%
  unique() %>%
  .[order(as.numeric(str_extract(., "\\d+")))]

data_stats$index <- factor(data_stats$index, levels = levels_index)

data_long_A <- filter(data_long, !index %in% c("87_A","88_A","89_A","90_A","91_A","92_A",
                                               "45_A","46_A","48_A","49_A","50_A","51_A","52_A") )
data_stats_A <- filter(data_stats, !index %in% c("87_A","88_A","89_A","90_A","91_A","92_A",
                                                 "45_A","46_A","48_A","49_A","50_A","51_A","52_A") )


data_stats_A <- data_stats_A %>%
  left_join(
    data_long_A %>%
      group_by(index) %>%
      summarise(
        y_label = max(value, na.rm = TRUE) * 0.4
      ),
    by = "index"
  )

ggplot(data_long_A) +
  geom_segment(
    aes(x = Sample, y = 0, yend = value),
    color = "royalblue",
    linewidth = 1,
    alpha = 0.4
  ) +
  
  geom_point(
    aes(x = Sample, y = value),
    color = "royalblue",
    size = 1.7
  ) +

  geom_label(
    data = data_stats_A,
    aes(
      x = 69/2,
      y = y_label,
      label = paste0("Δ = ", round(mean_value * 100), " % ; CVΔ = ", round(sd_value, 2))
    ),
    hjust = 0.5,
    vjust = 1,
    size = 4,
    alpha = 0.5,
    linewidth = 0
  ) +
  
  facet_wrap(~ index, scales = "free_y", ncol = 6,
             labeller = label_wrap_gen(width = 37))+
  
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  
  labs(
    x = "Sample",
    y = "Index value"
  ) +
  
  theme(
    strip.text = element_text(
      face = "bold",
      color = "white",
      hjust = 0,
      size = 10
    ),
    strip.background = element_rect(
      fill = "royalblue"
    ),
    axis.title = element_text(size = 15),
    axis.text.y = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 3.7,
      angle = 90,
      hjust = 1,
      vjust = 0.5
    )
  )

ggsave('values_beta_A_indices.png', path = "output/fig/beta/indices/", dpi = 300, width = 600, height = 300, units = 'mm')

# ggplot(filter(data_stats_A, mean_value <= 1 & mean_value >= 0)) +
#   geom_point(aes(x = reorder(index, mean_value), y = mean_value)) +
#   geom_errorbar(aes(
#     x = reorder(index, mean_value),
#     ymin = mean_value - sd_value,
#     ymax = mean_value + sd_value
#   ), width = 0.2)+
#   labs(x = "Index", y = "Mean index value") +
#   theme(axis.text.x = element_text(size = 12, angle=90,hjust = 1,vjust = 0.5), 
#         axis.text.y = element_text(size = 12,face = "bold"),
#         axis.title = element_text(size = 15))
# ggsave('mean_values_beta_A_indices.png', path = "output/fig/beta/indices/", dpi = 300, width = 250, height = 150, units = 'mm')

# ggplot(filter(data_stats_A)) +
#   geom_point(aes(x = reorder(index, abs(sd_value/mean_value)), y = abs(sd_value/mean_value))) +
#   labs(x = "Index", y = "Mean index value") +
#   theme(axis.text.x = element_text(size = 12, angle=90,hjust = 1,vjust = 0.5), 
#         axis.text.y = element_text(size = 12,face = "bold"),
#         axis.title = element_text(size = 15))

levels_index <- data_long$index %>%
  unique() %>%
  .[order(as.numeric(str_extract(., "\\d+")),decreasing = T)]

levels_sample <- data_long$Sample %>%
  unique() %>%
  .[order(as.numeric(str_extract(., "\\d+")))]

data_long$Sample <- factor(data_long$Sample, levels = levels_sample)

data_long$index <- factor(data_long$index, levels = levels_index)

ggplot(filter(data_long, value == 0 & !index %in% c("87_A","88_A","89_A","90_A","91_A","92_A",
                                                             "45_A","46_A","48_A","49_A","50_A","51_A","52_A"))) +
  geom_point(aes(x = Sample, y = index),size=25,shape=15) +
  labs(x = "Samples", y = "Index with 0") +
  theme(axis.text.x = element_text(size = 8), 
        axis.text.y = element_text(size = 12,face = "bold"),
        axis.title = element_text(size = 15))
ggsave('extreme_values_beta_A_indices.png', path = "output/fig/beta/indices/", dpi = 300, width = 200, height = 100, units = 'mm')



data_long_Adec <- filter(data_long, index %in% c("87_A","88_A","89_A","90_A","91_A","92_A",
                                                 "45_A","46_A","48_A","49_A","50_A","51_A","52_A") )
data_stats_Adec <- filter(data_stats, index %in% c("87_A","88_A","89_A","90_A","91_A","92_A",
                                                   "45_A","46_A","48_A","49_A","50_A","51_A","52_A"))
ggplot(data_long_Adec) +
  geom_segment(aes(x = Sample,y=0, yend = value), col = "turquoise3",
               linewidth = 1, alpha = 0.4) +
  geom_point(aes(x = Sample, y = value), col = "turquoise3", size = 1.7) +
  geom_label(data = filter(data_stats_Adec),
             aes(x = 17, y = 0.02, label = paste0("Δ = ", round(mean_value * 100), " % ; CVΔ = ", round(sd_value, 2))),
             color = "black", size = 4,alpha=0.5,linewidth=0) +
  facet_wrap(~ index,scale = "free_y",ncol = 3) +
  labs(x = "Sample", y = "Index value") +
  theme(strip.text = element_text(face = "bold", color = "white",
                                  hjust = 0, size = 10),
        strip.background = element_rect(fill = "turquoise3"),
        axis.title = element_text(size = 15),
        axis.text.y = element_text(size = 12,face = "bold"),
        axis.text.x = element_text(size = 3.7,angle=90,hjust = 1,vjust = 0.5))
ggsave('values_beta_Adec_indices.png', path = "output/fig/beta/indices/", dpi = 900, width = 300, height = 200, units = 'mm')

# ALL VARIABLES SELECT #############____________________________________________
#________________________________________PCA____________________________________####
data_pca <- select(data,-Sample)

data_pca <- select(data_pca,-c("10_A","100_A","14_A","21_A","77_A","30_A","66_2_A",
                               "40_A","55_A","66_1_A","9_A","60_A"))

PCA_results <- PCA(data_pca)
PCA_results_t <- PCA(t(data_pca))

fviz_screeplot(PCA_results) # Screeplot

# Create the color code
group_PC <- names(data_pca)[names(data_pca) %in% c("87_A","88_A","89_A","90_A","91_A","92_A",
                                                   "45_A","46_A","48_A","49_A","50_A","51_A","52_A")]
group_P <-  names(data_pca)[!names(data_pca) %in% c("87_A","88_A","89_A","90_A","91_A","92_A",
                                                    "45_A","46_A","48_A","49_A","50_A","51_A","52_A")]


# Distinguishing the dimensions
color_vector <- rep("Misrepresented", length(colnames(data_pca)))
names(color_vector) <- colnames(data_pca)
color_vector[group_PC] <- "PC"
color_vector[group_P] <- "P"


# PCA viz with colour arrows

PCA <- fviz_pca_var(PCA_results, axes = c(1, 2), repel = T ,col.var = color_vector, legend = "none", 
                    palette = c("royalblue","turquoise3"),title="", ggtheme = theme_minimal()) +
  theme(
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12)
  )
PCA
ggsave('PCA_beta_A_all.png', path = "output/fig/beta/indices/", dpi = 1200, width = 250, height = 250, units = 'mm')

fviz_contrib(PCA_results, choice = "var", axes = 1)
fviz_contrib(PCA_results, choice = "var", axes = 2)
fviz_contrib(PCA_results, choice = "var", axes = 3)

corrplot(t(PCA_results$var$contrib),
         is.corr = FALSE,
         method = "pie",col = viridis(200),number.cex = 0.5)

# To check for a spatial dissimilarity we check by see the individuals position by region
fviz_pca_ind(PCA_results_t,addEllipses = F,repel = T,col.ind = "royalblue"
             ,title="", ggtheme = theme_minimal(),legend = "none")

#______________________Clusterings______________________________________________####

data <- read_csv("data/beta/beta_values_mite_wide_mite_A.csv")

data_clust <- select(data,-c(Sample,"10_A","100_A","14_A","21_A","77_A","30_A","66_2_A",
                               "40_A","55_A","66_1_A","9_A","60_A"))

wcss <- function(X, cl) sum(sapply(unique(cl), function(g){ p <- X[cl == g, , drop = FALSE]; sum(sweep(p, 2, colMeans(p))^2) }))

data_mat <- as.matrix(data_clust)

data_scaled <- t(scale(data_mat))
dist_data <- dist(data_scaled)
hc <- hclust(dist_data, "ward.D2")

tab <- t(sapply(2:10, function(k) {
  cl <- cutree(hc, k)
  c(k = k, sil = mean(silhouette(cl, dist_data)[, "sil_width"]), dunn = dunn(dist_data, cl), wcss = wcss(data_scaled, cl))
}))
wcss_derivative  <- c(NA, diff(tab[, "wcss"], differences = 2), NA)
k_sel <- tab[which.max(wcss_derivative), "k"]


set.seed(1)
ari <- sapply(2:6, function(k) {
  cl0 <- cutree(hc, k)
  mean(replicate(200, {
    i <- sample(nrow(data_mat), replace = TRUE); xb <- scale(data_mat[i, ]); xb[is.na(xb)] <- 0
    adjustedRandIndex(cl0, cutree(hclust(dist(t(xb)), "ward.D2"), k))
  }))
})
print(round(cbind(tab, wcss_derivative = wcss_derivative), 3))
cat("ARI bootstrap k=2..6 :", round(ari, 3), "\n")
k_ARI <- which.max(round(ari, 3)) + 1
round(ari, 3)
if (k_sel != k_ARI) warning("Le coude (k = ", k_sel, ") differe du k stable selon ARI (k = ", k_ARI, ").")

## Dendrogramme
codes <- c("87_A","88_A","89_A","90_A","91_A","92_A",
  "45_A","46_A","48_A","49_A","50_A","51_A","52_A")

fam <- function(l) {
  ifelse(l %in% codes, "turquoise3", "royalblue")
}

cl <- cutree(hc, k_sel); dend <- as.dendrogram(hc); lab <- labels(dend)
grp_order  <- unique(cl[lab])

dend <- color_branches(dend, k = k_sel,col = c("gold", "limegreen", "coral3"))
dend <- color_labels(dend, col = fam(lab)); dend <- set(dend, "branches_lwd", 3); dend <- set(dend, "labels_cex", 0.95)
png("output/fig/beta/indices/Fig_Clustering_beta_A_wardD2.png", width = 1500, height = 1500, res = 150); par(mar = c(3, 1, 1, 7))
plot(dend, horiz = TRUE, axes = TRUE); dev.off()
cat("Figure ecrite :", "output/fig/beta/indices/Fig_Clustering_beta_A_wardD2.png", "\n")
cat("Groupes (k =", k_sel, ") :\n"); for (g in sort(unique(cl))) cat("  groupe", g, ":", paste(names(cl)[cl == g], collapse = ", "), "\n")

cl <- cutree(hc, k_ARI); dend <- as.dendrogram(hc); lab <- labels(dend)
grp_order  <- unique(cl[lab])

dend <- color_branches(dend, k = k_ARI,col = c("gold", "limegreen", "coral3","maroon2","navy"))
dend <- color_labels(dend, col = fam(lab)); dend <- set(dend, "branches_lwd", 3); dend <- set(dend, "labels_cex", 0.95)
png("output/fig/beta/indices/Fig_Clustering_beta_A_wardD2_ARI.png", width = 1500, height = 1500, res = 150); par(mar = c(3, 1, 1, 7))
plot(dend, horiz = TRUE, axes = TRUE); dev.off()
cat("Figure ecrite :", "output/fig/beta/indices/Fig_Clustering_beta_A_wardD2_ARI.png", "\n")
cat("Groupes (k =", k_sel, ") :\n"); for (g in sort(unique(cl))) cat("  groupe", g, ":", paste(names(cl)[cl == g], collapse = ", "), "\n")

# NMDS 
cluster_quality(data_pca_scaled, return_table = TRUE)
nmds <- metaMDS(dist(t(data_pca_scaled)), k = 3, trymax = 999)

scores_df <- as.data.frame(scores(nmds))  # x,y
scores_df$Sample <- rownames(scores_df)

clusters <- cutree(hclust(dist(t(data_pca_scaled)), method = "ward.D2"), k = 3)
scores_df$Cluster <- factor(clusters)

NMDS <- ggplot(scores_df, aes(x = NMDS1, y = NMDS2, color = Cluster)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = Sample), max.overlaps = Inf, box.padding = 0.5) +
  theme_minimal() +
  geom_label(aes(x=-5,y=-8,label = paste("Stress:",round(nmds$stress,4))),
             color = "black",linewidth = 0)+
  theme(legend.position = "none")+
  labs(title = NULL,
       x = "NMDS1", y = "NMDS2")+
  scale_color_discrete(palette = c("red", "blue", "green2", "orange","magenta"))
NMDS
ggsave('NMDS_k3_beta_A_all.png', path = "output/fig/beta/indices/", dpi = 1200, width = 250, height = 150, units = 'mm')

# Tranformations #####
data <- read_csv("data/beta/beta_values_mite_wide_mite_A_relat.csv")

data_pca <- select(data,-Sample)

data_pca <- select(data_pca,-c("10_A","100_A","14_A","21_A","77_A","30_A","66_2_A",
                               "40_A","55_A","66_1_A","9_A","60_A"))


PCA_results <- PCA(data_pca)
PCA_results_t <- PCA(t(data_pca))

fviz_screeplot(PCA_results) # Screeplot

# Create the color code
group_PC <- names(data_pca)[names(data_pca) %in% c("87_A","88_A","89_A","90_A","91_A","92_A",
                                                   "45_A","46_A","48_A","49_A","50_A","51_A","52_A")]
group_P <-  names(data_pca)[!names(data_pca) %in% c("87_A","88_A","89_A","90_A","91_A","92_A",
                                                    "45_A","46_A","48_A","49_A","50_A","51_A","52_A")]


# Distinguishing the dimensions
color_vector <- rep("Misrepresented", length(colnames(data_pca)))
names(color_vector) <- colnames(data_pca)
color_vector[group_PC] <- "PC"
color_vector[group_P] <- "P"


# PCA viz with colour arrows

PCA_relat <- fviz_pca_var(PCA_results, axes = c(1, 2), repel = T ,col.var = color_vector, legend = "none", 
                    palette = c("royalblue","turquoise3"),title="", ggtheme = theme_minimal()) +
  theme(
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12)
  )+
  labs(title = "Relative abundance transformation")
PCA_relat

# Hellinger ###
data <- read_csv("data/beta/beta_values_mite_wide_mite_A_hellinger.csv")

data_pca <- select(data,-Sample)

data_pca <- select(data_pca,-c("10_A","100_A","14_A","21_A","77_A","30_A","66_2_A",
                               "40_A","55_A","66_1_A","9_A","60_A"))

PCA_results <- PCA(data_pca)
PCA_results_t <- PCA(t(data_pca))

fviz_screeplot(PCA_results) # Screeplot

# Create the color code
group_PC <- names(data_pca)[names(data_pca) %in% c("87_A","88_A","89_A","90_A","91_A","92_A",
                                                   "45_A","46_A","48_A","49_A","50_A","51_A","52_A")]
group_P <-  names(data_pca)[!names(data_pca) %in% c("87_A","88_A","89_A","90_A","91_A","92_A",
                                                    "45_A","46_A","48_A","49_A","50_A","51_A","52_A")]


# Distinguishing the dimensions
color_vector <- rep("Misrepresented", length(colnames(data_pca)))
names(color_vector) <- colnames(data_pca)
color_vector[group_PC] <- "PC"
color_vector[group_P] <- "P"


# PCA viz with colour arrows

PCA_hellinger <- fviz_pca_var(PCA_results, axes = c(1, 2), repel = T ,col.var = color_vector, legend = "none", 
                    palette = c("royalblue","turquoise3"),title="", ggtheme = theme_minimal()) +
  theme(
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12)
  )+
  labs(title = "Hellinger transformation")

plot_grid(PCA_relat,PCA_hellinger,labels = "AUTO",nrow = 2)
ggsave('PCA_beta_A_transfo_indices.png', path = "output/fig/beta/indices/", dpi = 300, width = 250, height = 500, units = 'mm')


#______________________Some basic representations of the data___________________####

data_long <- read_csv("data/beta/beta_values_mite_long_mite_A_relat.csv")



# # All
# ggplot(data_long)+
#   geom_line(aes(x=Sample,y=value))+
#   facet_wrap(~index,scale = "free_y")

# Calculate some stats to the plot
data_stats <- data_long |> 
  group_by(index) |> 
  summarise(mean_value = mean(value),
            sd_value = sd(value))

# A indices

levels_index <- data_long$index %>%
  unique() %>%
  .[order(as.numeric(str_extract(., "\\d+")))]

data_long$index <- factor(data_long$index, levels = levels_index)

levels_index <- data_stats$index %>%
  unique() %>%
  .[order(as.numeric(str_extract(., "\\d+")))]

data_stats$index <- factor(data_stats$index, levels = levels_index)

data_long_A <- data_long
data_stats_A <- data_stats


data_stats_A <- data_stats_A %>%
  left_join(
    data_long_A %>%
      group_by(index) %>%
      summarise(
        y_label = max(value, na.rm = TRUE) * 0.4
      ),
    by = "index"
  )

ggplot(data_long_A) +
  geom_segment(
    aes(x = Sample, y = 0, yend = value),
    color = "royalblue",
    linewidth = 1,
    alpha = 0.4
  ) +
  
  geom_point(
    aes(x = Sample, y = value),
    color = "royalblue",
    size = 1.7
  ) +
  
  geom_label(
    data = data_stats_A,
    aes(
      x = 69/2,
      y = y_label,
      label = paste0(
        round(mean_value, 3), " \u00B1 ", round(sd_value, 3)
      )
    ),
    hjust = 0.5,
    vjust = 1,
    size = 4,
    alpha = 0.5,
    linewidth = 0
  ) +
  
  facet_wrap(~ index, scales = "free_y", ncol = 5) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  
  labs(
    x = "Sample",
    y = "Index value"
  ) +
  
  theme(
    strip.text = element_text(
      face = "bold",
      color = "white",
      hjust = 0,
      size = 10
    ),
    strip.background = element_rect(
      fill = "royalblue"
    ),
    axis.title = element_text(size = 15),
    axis.text.y = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 3.7,
      angle = 90,
      hjust = 1,
      vjust = 0.5
    )
  )

ggsave('values_beta_A_relat_indices.png', path = "output/fig/beta/indices/", dpi = 300, width = 600, height = 300, units = 'mm')

data_long <- read_csv("data/beta/beta_values_mite_long_mite_A_hellinger.csv")



# # All
# ggplot(data_long)+
#   geom_line(aes(x=Sample,y=value))+
#   facet_wrap(~index,scale = "free_y")

# Calculate some stats to the plot
data_stats <- data_long |> 
  group_by(index) |> 
  summarise(mean_value = mean(value),
            sd_value = sd(value))

# A indices

levels_index <- data_long$index %>%
  unique() %>%
  .[order(as.numeric(str_extract(., "\\d+")))]

data_long$index <- factor(data_long$index, levels = levels_index)

levels_index <- data_stats$index %>%
  unique() %>%
  .[order(as.numeric(str_extract(., "\\d+")))]

data_stats$index <- factor(data_stats$index, levels = levels_index)

data_long_A <- data_long
data_stats_A <- data_stats


data_stats_A <- data_stats_A %>%
  left_join(
    data_long_A %>%
      group_by(index) %>%
      summarise(
        y_label = max(value, na.rm = TRUE) * 0.4
      ),
    by = "index"
  )

ggplot(data_long_A) +
  geom_segment(
    aes(x = Sample, y = 0, yend = value),
    color = "royalblue",
    linewidth = 1,
    alpha = 0.4
  ) +
  
  geom_point(
    aes(x = Sample, y = value),
    color = "royalblue",
    size = 1.7
  ) +
  
  geom_label(
    data = data_stats_A,
    aes(
      x = 69/2,
      y = y_label,
      label = paste0(
        round(mean_value, 3), " \u00B1 ", round(sd_value, 3)
      )
    ),
    hjust = 0.5,
    vjust = 1,
    size = 4,
    alpha = 0.5,
    linewidth = 0
  ) +
  
  facet_wrap(~ index, scales = "free_y", ncol = 5) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  
  labs(
    x = "Sample",
    y = "Index value"
  ) +
  
  theme(
    strip.text = element_text(
      face = "bold",
      color = "white",
      hjust = 0,
      size = 10
    ),
    strip.background = element_rect(
      fill = "royalblue"
    ),
    axis.title = element_text(size = 15),
    axis.text.y = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 3.7,
      angle = 90,
      hjust = 1,
      vjust = 0.5
    )
  )

ggsave('values_beta_A_hellinger_indices.png', path = "output/fig/beta/indices/", dpi = 300, width = 600, height = 300, units = 'mm')

