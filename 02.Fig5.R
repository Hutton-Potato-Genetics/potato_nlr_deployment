library(tidyverse)
library(cowplot)
library(viridis)
library(ggcorrplot)

# colour blind friendly palettes
IBM <- c("#648FFF",
         "#785EF0",
         "#DC267F",
         "#FE6100",
         "#FFB000")

Tol <- c("#332288",
         "#117733",
         "#44AA99",
         "#88CCEE",
         "#DDCC77",
         "#CC6677",
         "#AA4499",
         "#882255")

# join all sasa data
sasa_dat01 <- read.csv("SASA_DATA/seed_scotland_2001-2002.csv")
sasa_dat02 <- read.csv("SASA_DATA/seed_scotland_2003-2004.csv")
sasa_dat03 <- read.csv("SASA_DATA/seed_scotland_2005-2006.csv")
sasa_dat04 <- read.csv("SASA_DATA/seed_scotland_2007-2008.csv")
sasa_dat05 <- read.csv("SASA_DATA/seed_scotland_2009-2010.csv")
sasa_dat06 <- read.csv("SASA_DATA/seed_scotland_2011-2012.csv")
sasa_dat07 <- read.csv("SASA_DATA/seed_scotland_2013-2014.csv")
sasa_dat08 <- read.csv("SASA_DATA/seed_scotland_2015-2016.csv")
sasa_dat09 <- read.csv("SASA_DATA/seed_scotland_2017-2018.csv")
sasa_dat10 <- read.csv("SASA_DATA/seed_scotland_2019-2020.csv")
sasa_dat11 <- read.csv("SASA_DATA/seed_scotland_2021-2022.csv")
sasa_dat12 <- read.csv("SASA_DATA/seed_scotland_2023-2024.csv")

merged <- merge(sasa_dat01,
               sasa_dat02,
               by = "Variety",
               all.x = T,
               all.y = T)

merged <- merge(merged,
                sasa_dat03,
                by = "Variety",
                all.x = T,
                all.y = T)

merged <- merge(merged,
                sasa_dat04,
                by = "Variety",
                all.x = T,
                all.y = T)

merged <- merge(merged,
                sasa_dat05,
                by = "Variety",
                all.x = T,
                all.y = T)

merged <- merge(merged,
                sasa_dat06,
                by = "Variety",
                all.x = T,
                all.y = T)

merged <- merge(merged,
                sasa_dat07,
                by = "Variety",
                all.x = T,
                all.y = T)

merged <- merge(merged,
                sasa_dat08,
                by = "Variety",
                all.x = T,
                all.y = T)

merged <- merge(merged,
                sasa_dat09,
                by = "Variety",
                all.x = T,
                all.y = T)

merged <- merge(merged,
                sasa_dat10,
                by = "Variety",
                all.x = T,
                all.y = T)

merged <- merge(merged,
                sasa_dat11,
                by = "Variety",
                all.x = T,
                all.y = T)

merged <- merge(merged,
                sasa_dat12,
                by = "Variety",
                all.x = T,
                all.y = T)

# make a column containing the 2024 proportion of land (hectares) for each variety
names(merged) <- gsub(x = names(merged), pattern = "Total.", replacement = "")
merged <- rename(merged,
                 "cultivar" = "Variety")
merged$'2024' <- as.numeric(merged$`2024`)

merged$prop24 <- merged$`2024`/(sum(merged$`2024`,
                                   na.rm = T))
# order varieties by 2024 land proportion
merged <- arrange(merged, 
        desc(prop24))

# plot land coverage by number of varieties for 2024
merged$accumulated_total <- cumsum(merged$prop24)

hist(merged$accumulated_total,
     breaks = 100)
# remove varieties that make no contribution
merged <- merged[!is.na(merged$accumulated_total),]

# merge sasa and renseq data ---------------------------------------------------
renseq <- read.csv("renseq_binary_summary.csv")

names(renseq) <- str_replace_all(names(renseq),
                                 "_collapsed",
                                 "")

colnames(renseq)
colnames(merged)

# set hectares per year as numeric
merged[,2:25] <- lapply(merged[,2:25], as.numeric)

# tidy up sasa names for mathcing
merged$cultivar <- gsub(" ", "_", merged$cultivar)
merged$cultivar <- gsub("'", "", merged$cultivar)
merged$cultivar <- gsub("VR_808", "VR 808", merged$cultivar)

# check which planted cultivars aren't in the data
missing_cultivars <- setdiff(merged$cultivar,
                             renseq$cultivar)

missing_cultivars[order(names(setNames(missing_cultivars, missing_cultivars)))]

# 161 out of 252 varieties in renseq data, AMANDA appears twice,
# not specified which but it's solana Amanda (2006) in 
# the field
sasa_complete <- merge(merged,
                       renseq,
                       by = "cultivar")

# remove Amanda (1986; Swedish)
sasa_complete <- sasa_complete[-9,]

# calculate land coverage of varieties in dataset
sum(sasa_complete[,2:25], na.rm = T)/sum(merged[,2:25], na.rm = T)

# dataset accounts for 97.4% of land coverage

# convert the dataframe to long format for each year
colnames(sasa_complete)
sasa_complete_long <- pivot_longer(sasa_complete,
                                   2:25,
                                   names_to = "year",
                                   values_to = "hectares")

colnames(sasa_complete_long)

#re-order the dataframe cultivar, year, hectares, all R genes 
sasa_complete_long <- sasa_complete_long[,c(1,27,28,11:26)]

colnames(sasa_complete_long)

# plot hectares with each resistance per year, by variety ----------------------

# convert R gene presence to hectares by multiplying binary by hectares
for (i in 4:19) {
  sasa_complete_long[,i] <- sasa_complete_long[,i]*sasa_complete_long[,3]
}

colnames(sasa_complete_long)

# convert to coverage figures for resistance by year (sum R gene hectares and 
# merge)

r1 <- sasa_complete_long %>%
    group_by(year) %>%
    summarise(Rpi_R1 = sum(Rpi_R1,
                         na.rm = T))
r2f <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Rpi_R2f = sum(Rpi_R2f,
                       na.rm = T))
r3a <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(RpiR3a = sum(Rpi_R3a,
                       na.rm = T))
r3b <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Rpi_R3b = sum(Rpi_R3b,
                       na.rm = T))
r8 <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Rpi_R8 = sum(Rpi_R8,
                       na.rm = T))
vnt1 <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Rpi_vnt1 = sum(Rpi_vnt1,
                       na.rm = T))
chcf <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Rpi_chcf = sum(Rpi_chcf,
                       na.rm = T))
r9 <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Rpi_R9a = sum(Rpi_R9a,
                       na.rm = T))
blb2 <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Rpi_blb2 = sum(Rpi_blb2,
                       na.rm = T))
gpa5 <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Gpa5 = sum(Gpa5,
                       na.rm = T))
gpa2 <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Gpa2 = sum(Gpa2,
                       na.rm = T))
gro <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Gro1.4 = sum(Gro1.4,
                       na.rm = T))
h1 <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(H1 = sum(H1,
                       na.rm = T))
rx <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Rx = sum(Rx,
                       na.rm = T))
rysto <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Ry_sto = sum(Ry_sto,
                       na.rm = T))
rychc <- sasa_complete_long %>%
  group_by(year) %>%
  summarise(Ry_chc = sum(Ry_chc,
                       na.rm = T))

merged_hect <- merge(r1,
                     r2f,
                     by = "year")
merged_hect <- merge(merged_hect,
                     r3a,
                     by = "year")
merged_hect <- merge(merged_hect,
                     r3b,
                     by = "year")
merged_hect <- merge(merged_hect,
                     r8,
                     by = "year")
merged_hect <- merge(merged_hect,
                     blb2,
                     by = "year")
merged_hect <- merge(merged_hect,
                     r9,
                     by = "year")
merged_hect <- merge(merged_hect,
                     gpa5,
                     by = "year")
merged_hect <- merge(merged_hect,
                     gpa2,
                     by = "year")
merged_hect <- merge(merged_hect,
                     gro,
                     by = "year")
merged_hect <- merge(merged_hect,
                     h1,
                     by = "year")
merged_hect <- merge(merged_hect,
                     rx,
                     by = "year")
merged_hect <- merge(merged_hect,
                     rysto,
                     by = "year")
merged_hect <- merge(merged_hect,
                     rychc,
                     by = "year")

# get total planted hectares per year from SASA data
total_hectares <- data.frame(colSums(merged[,2:25],
                             na.rm = T))
total_hectares$year <- row.names(total_hectares)
total_hectares$total_hectares <- total_hectares[,1]
total_hectares <- total_hectares[,-1]

# combine with resistance coverage per year
merged_hect <- merge(merged_hect,
                     total_hectares,
                     by = "year")

# convert coverage in hectares to proportion of total land planted
merged_hect_proportion <- merged_hect
names(merged_hect_proportion)

for (i in 2:15) {
  merged_hect_proportion[,i] <- (merged_hect_proportion[,i]/merged_hect_proportion[,16])*100
}

# transmute the data so that resistances are rows and years columns
merged_hect_proportion_trans <- t(merged_hect_proportion[-1])
# add years as colnames and convert to dataframe
colnames(merged_hect_proportion_trans) <- merged_hect_proportion$year
merged_hect_proportion_trans <- as.data.frame(merged_hect_proportion_trans)
# calculate the change in land coverage for resistances between 2001 and 2024
merged_hect_proportion_trans$diff <- round((merged_hect_proportion_trans$'2024' - merged_hect_proportion_trans$'2001'), 2)
# store as a list
change_sasa <- data.frame(row.names(merged_hect_proportion_trans),merged_hect_proportion_trans[, 25])

# pivot R gene proportional planted land coverage to long format
names(merged_hect_proportion)
merged_hect_proportion_long <- pivot_longer(merged_hect_proportion,
                                 2:15,
                                 names_to = "NLR",
                                 values_to = "Percent_Hectares")

# filter resistances that cover more than 1000 hectares cumulative in the period
# from 2001 to 2024
merged_hect_appreciable <- merged_hect[,c(TRUE,colSums(merged_hect[,2:16]) > 1000)]

# set yaer as numeric (so that it's on a continuous scale)
merged_hect_proportion_long$year <- as.numeric(merged_hect_proportion_long$year)

# Plot proportion of hectares covered by resistance genes over time
Fig5a <- ggplot(merged_hect_proportion_long[merged_hect_proportion_long$NLR %in% names(merged_hect_appreciable), ],
               aes(x=year,
                   y=Percent_Hectares,
                   colour = NLR,
                   group = NLR)) +
  geom_line(alpha = 0.6) +
  geom_point(alpha = 0.6) +
  theme_cowplot(font_size = 6) +
  xlab("Year") +
  ylab("% Total Hectares") +
  scale_colour_manual(values = c(Tol, "black")) + 
  ylim(0,100) + 
  guides(colour = guide_legend(title = "R gene"))
Fig5a

# plot the hectares planted with 2024's top 5 varieties from 2001 to 2024 ------

# Extract the top 5 varieties by hectares planted in 2024
top_5 <- merged %>% top_n(5,
                          prop24)
top_5[,2:25] <- lapply(top_5[,2:25], as.numeric)

# how much land do these account for from 2001 to 2024
colSums(top_5[,2:25],
        na.rm = T)

colnames(sasa_complete)

top_5_long <- pivot_longer(top_5,
                          2:25,
                          names_to = "seed_year",
                          values_to = "hectares")

sasa_complete_long <- pivot_longer(sasa_complete,
                                  35:50,
                                  names_to = "resistance",
                                  values_to = "presabs")


top_5_long$cultivar <- fct_reorder(top_5_long$cultivar,
                                   top_5_long$prop24,
                                   .desc = T)
levels(top_5_long$cultivar)

top_5_long$seed_year <- as.numeric(top_5_long$seed_year)

Fig5c <- ggplot(top_5_long,
       aes(x=seed_year,
           y=hectares,
           colour = cultivar,
           group = cultivar,
           shape = cultivar)) +
  geom_point() +
  geom_line(size = 1) +
  theme_cowplot(font_size = 6) +
  xlab("Year") +
  ylab("Hectares") +
  scale_color_manual(values = IBM)
Fig5c

# plot the presence or absence of resistances in varieties accounting for at 
# least 1% of planted land in 2024
sasa_complete_long$presabs <- ifelse(sasa_complete_long$presabs == 1,
                                     "Present",
                                     "Absent")
sasa_complete_long$presabs <- as.factor(sasa_complete_long$presabs)

# order variety names for plotting by 2024 % land planted
sasa_complete_long$cultivar <- fct_reorder(sasa_complete_long$cultivar,
                                           sasa_complete_long$'2024')
sasa_complete_long_one <- sasa_complete_long[sasa_complete_long$prop24 >= 0.01,]

Fig5di <- ggplot(sasa_complete_long_one,
       aes(x=resistance,
           y=cultivar,
           fill = presabs,
           group = cultivar)) +
  geom_tile() +
  scale_fill_manual(values = c(Tol[8],Tol[4])) +
  theme_cowplot(font_size = 6) +
  theme(legend.position = "top",
        legend.justification.top = "centre",
        axis.text.x = element_text(angle = 90,
                                   vjust = 0.5)) +
  xlab("Resistance") + 
  ylab("Cultivar") + 
  guides(fill = guide_legend(title = "R gene"))
Fig5di

sasa_complete_long$prop24 = sasa_complete_long$prop24*100

Fig5dii <- ggplot(sasa_complete_long_one,
               aes(x=1,
                   y=cultivar,
                   fill = prop24,
                   group = cultivar)) +
  geom_tile() +
  scale_fill_viridis(option = "B",
                     end = 0.9) +
  theme_cowplot(font_size = 6) +
  theme(axis.text = element_blank()) +
  xlab("") + 
  ylab("")
Fig5dii 

Fig5d <- plot_grid(Fig5di,
                   Fig5dii,
                   rel_widths = c(2,1))
Fig5d

# make a plot of the effective resistance of land area -------------------------

sasa_complete <- merge(merged,
                       renseq,
                       by = "cultivar")
sasa_complete <- sasa_complete[-9,]

sum(sasa_complete[,2:25], na.rm = T)/sum(merged[,2:25], na.rm = T)


colnames(sasa_complete)
sasa_complete[,2:25] <- lapply(sasa_complete[,2:25], as.numeric)

sasa_concurrent <- sasa_complete
colnames(sasa_concurrent)
sasa_concurrent$concurrent_NLRs <- rowSums(sasa_concurrent[,35:50])
sasa_concurrent$concurrent_NLRs_Rpi <- rowSums(sasa_concurrent[,c(35:43)])
# defeated R1, R3a, R3b
sasa_concurrent$concurrent_defeated_Rpi <- rowSums(sasa_concurrent[,c(35,37,38)])
# at risk R2f, R8
sasa_concurrent$concurrent_at_risk_Rpi <- sasa_concurrent[,c(36,39)]
# effective remaining Rpr-R genes
sasa_concurrent$concurrent_effective_Rpi <- rowSums(sasa_concurrent[,c(40:43)])

colnames(sasa_concurrent)

# need a column which classifies as strong resistance, some resistance, and no-resistance to blight 
sasa_concurrent$effective_blight_resistance <- ifelse(sasa_concurrent$concurrent_effective_Rpi > 0,
                                                      "resistant",
                                                      ifelse(sasa_concurrent$concurrent_at_risk_Rpi > 0,
                                                             "some_resistance",
                                                             "susceptible"))

sasa_concurrent$effective_ros_resistance <- ifelse(sasa_concurrent$H1 > 0,
                                                   "resistant",
                                                   "susceptible")

sasa_concurrent$effective_pal_resistance <- ifelse(sasa_concurrent$Gpa5 > 0,
                                                   "resistant",
                                                   "susceptible")

sasa_concurrent$effective_pvy_resistance <- ifelse(sasa_concurrent$Ry_sto > 0,
                                                   "resistant",
                                                   ifelse(sasa_concurrent$Ry_chc > 0,
                                                          "resistant",
                                                   "susceptible"))

Rpi_effect_sum <- sasa_concurrent %>%
  group_by(pick(concurrent_NLRs_Rpi, concurrent_defeated_Rpi, concurrent_at_risk_Rpi, concurrent_effective_Rpi)) %>%
  summarise(total = n_distinct(cultivar))

Rpi_effect_sum <- sasa_concurrent %>%
  group_by(effective_blight_resistance) %>%
  summarise(blight_total = sum(prop24))

names(Rpi_effect_sum) <- c("effect", "blight_total")

ros_effect_sum <- sasa_concurrent %>%
  group_by(effective_ros_resistance) %>%
  summarise(ros_total = sum(prop24))

names(ros_effect_sum) <- c("effect", "ros_total")

pal_effect_sum <- sasa_concurrent %>%
  group_by(effective_pal_resistance) %>%
  summarise(pal_total = sum(prop24))

names(pal_effect_sum) <- c("effect", "pal_total")

pvy_effect_sum <- sasa_concurrent %>%
  group_by(effective_pvy_resistance) %>%
  summarise(pvy_total = sum(prop24))

names(pvy_effect_sum) <- c("effect", "pvy_total")

effective_sasa <- merge(Rpi_effect_sum,
                        ros_effect_sum,
                        by = "effect",
                        all.x = T)

effective_sasa <- merge(effective_sasa,
                        pal_effect_sum,
                        by  = "effect",
                        all.x = T)

effective_sasa <- merge(effective_sasa,
                        pvy_effect_sum,
                        by  = "effect",
                        all.x = T)

effective_sasa <- pivot_longer(effective_sasa,
                               2:5,
                               names_to = "pest",
                               values_to = "prop24")

Fig5b <- ggplot(effective_sasa,
       aes(pest,
           prop24,
           fill = effect)) +
  geom_bar(stat = "identity") +
  theme_cowplot(font_size = 6) +
  xlab("Pathogen") +
  ylab("Proportion of 2024 Hectares") +
  coord_flip() + 
  scale_fill_manual(values = IBM[c(1,4,3)]) +
  guides(fill = guide_legend(title = "Effective resistance"))
Fig5b

plot_grid(Fig5a,
          Fig5b,
          Fig5c,
          Fig5d,
          labels = "auto")

ggsave("Fig5_raw.svg",
       width = 180,
       height = 185,
       units = "mm",
       dpi = 600)
