library(igraph)
library(tidyverse)
library(factoextra)
library(vegan)
library(ggrepel)

renseq <- read.csv("renseq_binary_summary.csv")
pedigree <- read.table("full_ammended_wageningen_pedigree.helium",
                       sep = "\t",
                       header = T)

colnames(renseq)

renseq <- rename(renseq,
                 lineName = cultivar)

not_in_pedigree <- setdiff(renseq$lineName,
                           pedigree$lineName)

not_in_pedigree[order(names(setNames(not_in_pedigree, not_in_pedigree)))]

# format issue
renseq$lineName <- gsub("VR 808", "VR_808", renseq$lineName)
renseq$lineName <- gsub("BAKE_KING", "BAKE-KING", renseq$lineName)
renseq$lineName <- gsub("INCA_STAR", "INCASTAR", renseq$lineName)

# In the database but no known parents:
# Belle_de_fontanay
# BLUE_GREY
# catriona
# dominion
# doon castle
# doon eire
# doon pearl
# edzell blue
# EUROVIVA
# FORTYFOLD
# Irish queen
# ISABELIA
# LOCHAR
# LUMPER
# LYMM_GRAY
# MEGUSTA
# NORTHERN_STAR
# PAROLI
# RATTE
# ROCKS
# SHAMROCK
# SKERRY_BLUE
# TALENT
# TITAN
# ULSTER_GLEN
# VENUS
# VITELOTTE_NOIRE
# WOODSTOCK_KIDNEY

# the rest are just not recorded in the database

# check duplicates are genuine
duplicates <- renseq %>%
  count(lineName) %>%
  filter(n > 1)

combined <- merge(renseq,
                  pedigree,
                  by = "lineName")

colnames(combined)

# separate metadata for plotting on the helium platform https://helium.hutton.ac.uk/
metadata <- combined[,c(1:24)]

write.table(metadata,
            "RenseqPedigreeMetadata.helium",
            row.names = F,
            sep = "\t")

heliuminput <- combined[,c(1,25)]
colnames(heliuminput)

# get all direct upstream relations, parents, great grand parents etc. ---------
pedigree <- pedigree[!is.na(pedigree$Parent),]
all_rows <- heliuminput
valid_lines <- unique(pedigree$lineName)

repeat {
  parents <- all_rows$Parent
  newrecs <- setdiff(parents, all_rows$lineName)
  newrecs <- newrecs[newrecs %in% valid_lines]
  
  if(length(newrecs) == 0) break
  
  new_rows <- pedigree[pedigree$lineName %in% newrecs, ]
  all_rows <- rbind(all_rows, new_rows)
}

pedigree_renseq <- all_rows

write.table(pedigree_renseq,
            "RenseqPedigree.helium",
            row.names = F)

# convert renseq pedigree into a DAG and compute stats -------------------------

# Create a graph from pedigree edge list
g <- graph_from_data_frame(pedigree_renseq[, c("Parent",
                                               "lineName")],
                           directed = TRUE)

# Compute eigenvector centrality
ec <- eigen_centrality(g)$vector
eigenvectorc <- as.data.frame(ec)
eigenvectorc$lineName <- row.names(eigenvectorc)

# Compute betweenness
btw <- betweenness(g, directed = TRUE)

# Add to vertex attributes
V(g)$betweenness <- btw

betweennessc <- as.data.frame(btw)
betweennessc$lineName <- row.names(betweennessc)

# Compute out_degree
out_deg <- degree(g, mode = "out")

# Add to vertex attributes
V(g)$out_degree <- out_deg

# combine measures of relatedness
out_deg_ped <- as.data.frame(out_deg)
out_deg_ped$lineName <- row.names(out_deg_ped)

merged <- merge(eigenvectorc,
                betweennessc,
                by = "lineName")

merged <- merge(merged,
                out_deg_ped,
                by = "lineName")

# plot
Fig4a <- ggplot(merged, aes(x = out_deg,
                            y = ec)) +
  geom_point(alpha = 0.6,
             aes(size = btw,
                 colour = btw)) +
  theme_minimal() +
  labs(x = "Out-Degree (Number of Direct Descendants)",
       y = "Eigenvector Centrality (Influence of Variety and Descendants)",
       size = "Betweenness (Bridge Importance)",
       colour = "Betweenness (Bridge Importance)") +
  geom_text(data = merged[merged$out_deg > 30,],
            aes(label = lineName),
            size = 2,
            nudge_y = 0.04) +
  scale_colour_viridis_c(option = 7,
                         end = 0.9) +
  theme_cowplot(font_size = 6) +
  theme(legend.position = "bottom")
Fig4a

Fig4b <- ggplot(merged, aes(x = out_deg, y = ec)) +
  geom_point(alpha = 0.6,
             aes(size = btw,
                 colour = btw)) +
  theme_minimal() +
  labs(
    x = "Out-Degree (Number of Direct Descendants)",
    y = "Eigenvector Centrality (Influence of Variety and Descendants)",
    size = "Betweenness (Bridge Importance)",
    colour = "Betweenness (Bridge Importance)"
  ) +
  geom_text_repel(
    data = merged[merged$out_deg > 10 | merged$ec > 0.2, ],
    aes(label = lineName),
    size = 2,
    min.segment.length = 0
  ) +
  scale_colour_viridis_c(option = 7, end = 0.9) +
  theme_cowplot(font_size = 6) +
  theme(legend.position = "bottom") +
  coord_cartesian(xlim = c(0, 30), ylim = c(0, 0.3))

Fig4b

plot_grid(ncol = 1,
          labels = "auto",
          Fig4a,
          Fig4b)

ggsave("Fig4ab.svg",
       height = 160,
       width = 180,
       units = "mm")

