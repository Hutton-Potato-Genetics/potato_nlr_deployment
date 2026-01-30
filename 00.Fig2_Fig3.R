library(tidyverse)
library(cowplot)
library(ggbreak)
library(ggcorrplot)
library(viridis)
library(eulerr)

# updated list of alleles and cultivars
renseq <- read.csv("TableS2.csv")

# cut out alleles not observed (<95% coverage) --------------------------------
names(renseq)
renseq_cut <- cbind(renseq[c(1:8)],
                    Filter(function(x) any(x >= 95),
                           renseq[-c(1:8)]))

# check for missing alleles
setdiff(names(renseq),
        names(renseq_cut))

# write.csv(renseq_cut,
#          "renseq_trimmed.csv",
#          row.names = F)

# collapse alleles into binary matrix
colnames(renseq_cut)

Rpi_R2f <- names(renseq_cut[,10:13])
Rpi_R3b <- names(renseq_cut[,15:18])
Rpi_R8 <- names(renseq_cut[,19:20])
Rpi_vnt1 <- names(renseq_cut[,25:27])
Rpi_chcf <- names(renseq_cut[,23:24])
Gpa5 <- names(renseq_cut[,30:38])
H1 <- names(renseq_cut[,40:45])
Gpa2 <- names(renseq_cut[,28:29])

renseq_summarised <-  renseq_cut

renseq_summarised <- renseq_summarised %>%
  rowwise %>%
  mutate(Rpi_R2f_collapsed = max(ifelse(across(Rpi_R2f, ~ .x >= 95), 1, 0)))

renseq_summarised <- renseq_summarised %>%
  rowwise %>%
  mutate(Rpi_R3b_collapsed = max(ifelse(across(Rpi_R3b, ~ .x >= 95), 1, 0)))

renseq_summarised <- renseq_summarised %>%
  rowwise %>%
  mutate(Rpi_R8_collapsed = max(ifelse(across(Rpi_R8, ~ .x >= 95), 1, 0)))

renseq_summarised <- renseq_summarised %>%
  rowwise %>%
  mutate(Rpi_vnt1_collapsed = max(ifelse(across(Rpi_vnt1, ~ .x >= 95), 1, 0)))

renseq_summarised <- renseq_summarised %>%
  rowwise %>%
  mutate(Rpi_chcf_collapsed = max(ifelse(across(Rpi_chcf, ~ .x >= 95), 1, 0)))

renseq_summarised <- renseq_summarised %>%
  rowwise %>%
  mutate(Gpa5_collapsed = max(ifelse(across(Gpa5, ~ .x >= 95), 1, 0)))

renseq_summarised <- renseq_summarised %>%
  rowwise %>%
  mutate(H1_collapsed = max(ifelse(across(H1, ~ .x >= 95), 1, 0)))

renseq_summarised <- renseq_summarised %>%
  rowwise %>%
  mutate(Gpa2_collapsed = max(ifelse(across(Gpa2, ~ .x >= 95), 1, 0)))

colnames(renseq_summarised)

# re-order, remove redundant columns
renseq_summarised <- renseq_summarised[,c(1, # cultivar
                                          2:8, # metadata
                                          9,49,14,50,51,21,22,52,53, # blight
                                          54:56,39,  # PCN
                                          46:48)] # viruses

# make remaining columns binary
colnames(renseq_summarised)
nonbin <- sapply(renseq_summarised,
                 range) > 1

nonbin[2,1:8] = "FALSE"
nonbin <- c(nonbin[2,])
nonbin <- as.logical(nonbin)

renseq_summarised[,nonbin] <- ifelse(renseq_summarised[,nonbin] >= 95,
                                                      1,
                                                      0)
# save the output
write.csv(renseq_summarised,
         "renseq_binary_summary.csv",
         row.names = F)

# Generate an upset plot of R gene combinations (Rpi-only) --------------------
library(UpSetR) # breaks some code above (across) if loaded earlier

renseq_summarised <- as.data.frame(renseq_summarised)

names(renseq_summarised) <- str_replace_all(names(renseq_summarised),
                                    "_collapsed",
                                    "")
# add a column for no Rpi R gene
renseq_summarised$rpisum <- rowSums(renseq_summarised[,9:17])

renseq_summarised$no_Rpi_gene <- ifelse(renseq_summarised$rpisum == 0,
                                        1,
                                        0)

colnames(renseq_summarised)

rpi <- names(renseq_summarised[,c(26,9:17)])

rpi_upset <- upset(renseq_summarised,
      nsets = NA,
      sets = rpi,
      nintersects = NA,
      text.scale = 1,
      point.size = 1.5,
      order.by = "freq",
      decreasing = TRUE)
rpi_upset_gg <- ggplotify::as.ggplot(rpi_upset)
rpi_upset_gg

ggsave("Fig2ci.svg",
       width = 180,
       height = 120,
       units = "mm")

# make a venn diagram of Rpi-resistance effectiveness --------------------------
names(renseq_summarised)

renseq_summarised$at.risk <- ifelse(renseq_summarised$Rpi_R2f == 1 |
                                      renseq_summarised$Rpi_R8 == 1,
                                    1,
                                    0)

renseq_summarised$overcome <- ifelse(renseq_summarised$Rpi_R1 == 1 |
                                       renseq_summarised$Rpi_R3a == 1 |
                                       renseq_summarised$Rpi_R3b == 1,
                                    1,
                                    0)

renseq_summarised$effective <- ifelse(renseq_summarised$Rpi_R9a == 1 |
                                        renseq_summarised$Rpi_blb2 == 1 |
                                        renseq_summarised$Rpi_vnt1 == 1 |
                                        renseq_summarised$Rpi_chcf == 1,
                                     1,
                                     0)

names(renseq_summarised)

fit <- euler(renseq_summarised[,27:29])
rpi_euler <- plot(fit,
     labels = list(
       fontsize = 6,
       fontface = "bold",
       col = "black"),
     quantities = list(
       fontsize = 6,
       col = "black"),
     fills = list(
       fill = c("#1b9e77", "#d95f02", "#7570b3"),
       alpha = 0.6))

rpi_euler_gg <- ggplotify::as.ggplot(rpi_euler)
rpi_euler

ggsave("Fig3cii.svg",
       width = 60,
       height = 60,
       units = "mm")

# generate a data frame reflecting accumulation of R genes over time ----------
varieties <- renseq_summarised[,1:24]

# order by year
varieties$Year <- as.numeric(varieties$Year)

varieties <- varieties %>% arrange(Year)
colnames(varieties)

# calculate cumulative sum of resistances over time
rcols <- names(varieties[,9:24])

for (name in rcols) {
  varieties[,paste(name, "cumulative", sep="_")] <- cumsum(varieties[,name])
}

colnames(varieties)
range(varieties[,25:40])

colnames(varieties)

# calculate and plot R gene correlation ---------------------------------------
rgenecormat <- cor(varieties[,9:24])

nlrcorplot <- ggcorrplot(rgenecormat,
                         type = "lower",
                         outline.col = "white",
                         tl.cex = 6,
                         tl.srt = 90,
                         show.legend = T) + 
  scale_fill_gradientn(colors = viridis(256, option = 'C'))
nlrcorplot

ggsave("Fig2A.svg",
       width = 89,
       height = 89,
       units = "mm")

# plot a timeline of R gene accumulation in the dataset -----------------------
colnames(varieties)
varieties_cumulative <- varieties[,c(1:8,25:40)]

# combine Rx and Gpa2
colnames(varieties_cumulative)
varieties_cumulative$Rx.and.Gpa2 <- varieties_cumulative$Rx_cumulative
varieties_cumulative <- varieties_cumulative[,-c(20,24)]

colnames(varieties_cumulative)

varieties_cumulative_long <- pivot_longer(varieties_cumulative,
                          9:23,
                          names_to = "resistance",
                          values_to = "cumulative_total")

# for ease of plotting, subset the NLRs that turn up frequently
colnames(varieties_cumulative)
# get the total for each r gene
totals <- varieties_cumulative[nrow(varieties_cumulative),9:23]
common <- varieties_cumulative[nrow(varieties_cumulative),9:23] > 20

broad_use <- names(varieties_cumulative[,c(rep(TRUE,8), common)])
broad_use <- varieties_cumulative_long[varieties_cumulative_long$resistance %in% broad_use, ]

broad_use$n_varieties <- cumsum(!duplicated(broad_use$cultivar))

broad_use$resistance <- gsub("_cumulative", "", broad_use$resistance)


timeline_labels <- data_frame(x = c(1845,
                           1852,
                           1925,
                           1948,
                           1952,
                           1955,
                           1963,
                           1967,
                           1968,
                           1971,
                           1986,
                           1989,
                           1994,
                           2002,
                           2006,
                           2011,
                           2013),
                     label = c("Irish famine starts",
                               "Irish famine ends",
                               "Beginning of wild species and landrace collection expeditions",
                               "Craigs Snow White (Rpi-R1)",
                               "Pentland Ace (Rpi-R3a+b)",
                               "Giewont (Rpi-R2f, Rysto",
                               "Maris Piper (H1)",
                               "Rpi-R1, Rpi-R2f, and Rpi-R3a+b overcome in Pentland Dell",
                               "Ulster Concorde (Rpi-R8)",
                               "Maris Anchor (Gpa2, Rx)",
                               "Teena (Rychc)",
                               "First molecular markers",
                               "Erasmus, Olivia, and Seresta (GpaV)",
                               "First NLR cloned",
                               "Toluca (Rpi-blb2)",
                               "Fidelia (Rpi-ber1)",
                               "Avito (Rpi-R9a) + Alouette (Rpi-vnt1)"),
                     y = c(25,
                           25,
                         50,
                         75,
                         75,
                         85,
                         100,
                         110,
                         115,
                         125,
                         200,
                     225,
                     250,
                     350,
                     375,
                     450,
                     475))

# varieties (plus most significant events)
ggplot(broad_use) +
  geom_area(aes(Year,
                n_varieties),
            alpha = 0.1,
            position = "identity") +
  geom_line(aes(Year,
                cumulative_total,
                colour = resistance),
            linewidth = 1.2) +
  scale_color_brewer(palette = "Paired",
                     name = "NLR") + 
  scale_fill_brewer(palette = "Paired", 
                    name = "NLR") + 
  ylab("Number of varieties") +
  xlab("Year") +
  geom_segment(data = timeline_labels,
              aes(x = x,
                  xend = x,
                  y = 0,
                  yend = y),
              linetype = "dashed") +
  geom_text(data = timeline_labels,
            aes(x = x, y = y, label = label),
            angle = 90,
            vjust = 0.5,
            hjust = 0) + 
  theme_cowplot(font_size = 6,
                font_family = "Arial") +
  theme(legend.position = "bottom") +
  scale_x_break(c(1855, 1925)) +
  xlim(1845, 2025) + 
  ylim(0,1000) +
  theme(
    axis.text.x = element_text(size = 6),
    axis.text.y = element_text(size = 6),
    axis.title.x = element_text(size = 6),
    axis.title.y = element_text(size = 6),
    legend.text = element_text(size = 6)
  )

ggsave("Fig2_raw.svg",
       width = 180,
       height = 100,
       units = "mm")

# plot the co-occurrence of R genes --------------------------------------------
varieties_fyor <- varieties[!is.na(varieties$Year),]
colnames(varieties_fyor)
varieties_cumulative_fyor <- varieties_fyor[,1:24]
varieties_cumulative_fyor <- varieties_cumulative_fyor %>%
  arrange(Year)

varieties_cumulative <- varieties[,1:24]
varieties_cumulative <- varieties_cumulative %>%
  arrange(Year)

varieties_cumulative$concurrent_NLRs <- rowSums(varieties_cumulative[,9:24])
varieties_cumulative_fyor$concurrent_NLRs <- rowSums(varieties_cumulative_fyor[,9:24])

# concurrent resistances vs time
ggplot(varieties_cumulative_fyor,
       aes(Year,
           concurrent_NLRs,
           colour = concurrent_NLRs)) + 
  geom_point(position = position_jitterdodge(jitter.height = 0.25)) +
  xlim(1945, 2022) +
  scale_colour_viridis(option = "inferno",
                       end = 0.85) +
  theme_cowplot(font_size = 6) +
  ylab("Concurrent NLRs")

ggsave("Fig2Bi.svg",
       width = 88,
       height = 88,
       units = "mm")

# concurrent resistances vs number of varieties -------------------------------
ggplot(varieties_cumulative,
       aes(y = concurrent_NLRs,
           fill = concurrent_NLRs,
           group = concurrent_NLRs)) + 
 geom_histogram(stat = "count") +
 scale_fill_viridis(option = "inferno",
                       end = 0.85) +
  theme_cowplot(font_size = 6) +
  xlab("Number of Varieties") +
  ylab("Concurrent NLRs")

ggsave("Fig2Bii.svg",
       width = 88,
       height = 88,
       units = "mm")
