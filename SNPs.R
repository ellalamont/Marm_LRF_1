# Analyze the SNPs
# E. Lamont
# 12/7/26

# Lance wants to know how many SNPs are in each lesion type

# source("Import_data.R")

# Plot basics
my_plot_themes <- theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
  theme(legend.position = "right", legend.text=element_text(size=10),
        legend.title = element_blank(),
        plot.title = element_text(size=10), 
        axis.title.x = element_blank(), 
        axis.text.x = element_text(angle = 0, size=10, vjust=0, hjust=0.5),
        # axis.text.x = element_text(angle = 45, size=10, vjust=1, hjust=1),
        axis.title.y = element_text(size=10),
        axis.text.y = element_text(size=10), 
        plot.subtitle = element_text(size=9), 
        plot.margin = margin(2, 2, 2, 2))



# ####################################################### #
###################### ORGANIZE DATA ######################

my_SNPs <- AllSNPs

# To only look at believable SNPs, start with these filters:
# SCORE & QUAL >= 100
# DEPTH >= 10
# PCT_REF < 50

my_SNPs <- my_SNPs %>% 
  filter(SCORE >= 100 & QUAL >= 100) %>%
  filter(DEPTH >= 10) %>%
  filter(PCT_REF < 50)

# ####################################################### #
####################### COUNT SNPs ########################

# Summarize how many rows are each SampleID (how many SNPs that sample has)
SNP_Summary <- my_SNPs %>%
  dplyr::count(SampleID, name = "SNP_count")
  
# ####################################################### #
##################### ADD METADATA ########################

# Removing any sample that has <60% coverage



M60_SNP_Summary <- SNP_Summary %>%
  inner_join(GoodSamples60_pipeSummary %>% dplyr::select(SampleID, Cavity_score, Only._caseum, Only_Cellular, Days.post.treatment, Txn_Coveragef), by = "SampleID") %>%
  mutate(CaseumCellular = case_when(Only_Cellular == 1 ~ "Cellular",
                                    Only_Cellular == "H37Rv" ~ "H37Rv",
                                    Only._caseum == 1 ~ "Caseum",
                                    Only_Cellular == 0 & Only._caseum == 0 ~ "BothZero")) %>%
  mutate(DrugTreated = case_when(Days.post.treatment == "untreated" ~ "Untreated",
                                 Days.post.treatment == "H37Rv" ~ "H37Rv",
                                 TRUE ~ "Treated"))




# ####################################################### #
################### SNP COUNT BOXPLOT #####################


plot1 <- M60_SNP_Summary %>%
  ggplot(aes(as.factor(Cavity_score), y = SNP_count)) +
  geom_boxplot(fill="grey", width = 0.6, outlier.size = 0.9, alpha = 0.2) + 
  geom_point(alpha = 0.8, size = 1.2, position = position_jitter(0.2)) + 
  labs(title = "Number of SNPs in each lesion type (GoodSamples60)",
       subtitle = "SNPs: SCORE & QUAL >= 100; DEPTH >= 10; PCT_REF < 50", 
       x = "Lesion Type", 
       y = "SNP number") + 
  scale_y_continuous(limits = c(0,2800), breaks = seq(0, 2800, 500)) + 
  stat_compare_means(method = "anova") +
  # stat_compare_means(method = "kruskal.test") +
  my_plot_themes
plot1
# ggsave(plot1,
#        file = paste0("GM60_SNP_Count_v1.pdf"),
#        path = "Figures/SNPs",
#        width = 7, height = 4, units = "in")


# Drug Treated colors
colors1 <- c("H37Rv" = "#808080", "Treated" = "#C76B6B", "Untreated" = "#3979B7")
plot2 <- M60_SNP_Summary %>%
  ggplot(aes(as.factor(Cavity_score), y = SNP_count, color = DrugTreated, fill = DrugTreated)) +
  geom_boxplot(width = 0.6, outlier.size = 0.9, alpha = 0.2) + 
  geom_point(alpha = 0.8, size = 1.2, position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.6)) + 
  labs(title = "Number of SNPs in each lesion type (GoodSamples60)",
       subtitle = "SNPs: SCORE & QUAL >= 100; DEPTH >= 10; PCT_REF < 50", 
       x = "Lesion Type", 
       y = "SNP number") + 
  scale_color_manual(values = colors1) + 
  scale_fill_manual(values = colors1) +
  scale_y_continuous(limits = c(0,2800), breaks = seq(0, 2800, 500)) + 
  my_plot_themes
plot2
# ggsave(plot2,
#        file = paste0("GM60_SNP_Count_Drug_v1.pdf"),
#        path = "Figures/SNPs",
#        width = 7, height = 4, units = "in")

# Cellular/Caseum colors
colors1 <- c("H37Rv" = "#808080", "Caseum" = "#4A9B8E", "Cellular" = "#C49A45", "BothZero" = "#8B78A6")
plot2 <- M60_SNP_Summary %>%
  ggplot(aes(as.factor(Cavity_score), y = SNP_count, color = CaseumCellular, fill = CaseumCellular)) +
  geom_boxplot(width = 0.6, outlier.size = 0.9, alpha = 0.2) + 
  geom_point(alpha = 0.8, size = 1.2, position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.6)) + 
  labs(title = "Number of SNPs in each lesion type (GoodSamples60)",
       subtitle = "SNPs: SCORE & QUAL >= 100; DEPTH >= 10; PCT_REF < 50", 
       x = "Lesion Type", 
       y = "SNP number") + 
  scale_color_manual(values = colors1) + 
  scale_fill_manual(values = colors1) +
  scale_y_continuous(limits = c(0,2800), breaks = seq(0, 2800, 500)) + 
  my_plot_themes
plot2
# ggsave(plot2,
#        file = paste0("GM60_SNP_Count_CaseumCellular_v1.pdf"),
#        path = "Figures/SNPs",
#        width = 7, height = 4, units = "in")

# Transcriptional Coverage
plot1 <- M60_SNP_Summary %>%
  ggplot(aes(as.factor(Cavity_score), y = SNP_count, color = Txn_Coveragef)) +
  geom_boxplot(fill="grey", width = 0.6, outlier.size = 0.9, alpha = 0.2) + 
  geom_point(alpha = 0.8, size = 2, position = position_jitter(0.2)) + 
  labs(title = "Number of SNPs in each lesion type (GoodSamples60)",
       subtitle = "SNPs: SCORE & QUAL >= 100; DEPTH >= 10; PCT_REF < 50", 
       x = "Lesion Type", 
       y = "SNP number") + 
  scale_y_continuous(limits = c(0,2800), breaks = seq(0, 2800, 500)) + 
  # stat_compare_means(method = "anova") +
  # stat_compare_means(method = "kruskal.test") +
  my_plot_themes
plot1
ggsave(plot1,
       file = paste0("GM60_SNP_Count_TxnCov_v1.pdf"),
       path = "Figures/SNPs",
       width = 7, height = 4, units = "in")


# ####################################################### #
################ DIVIDING BY READ COUNT ###################
# 12/9/26


M60_SNP_Summary <- SNP_Summary %>%
  inner_join(GoodSamples60_pipeSummary %>% dplyr::select(SampleID, Cavity_score, Only._caseum, Only_Cellular, Days.post.treatment, Txn_Coveragef, N_Genomic), by = "SampleID") %>%
  mutate(CaseumCellular = case_when(Only_Cellular == 1 ~ "Cellular",
                                    Only_Cellular == "H37Rv" ~ "H37Rv",
                                    Only._caseum == 1 ~ "Caseum",
                                    Only_Cellular == 0 & Only._caseum == 0 ~ "BothZero")) %>%
  mutate(DrugTreated = case_when(Days.post.treatment == "untreated" ~ "Untreated",
                                 Days.post.treatment == "H37Rv" ~ "H37Rv",
                                 TRUE ~ "Treated")) %>%
  mutate(SNPtoNGenomic_Ratio = SNP_count / N_Genomic)


plot1 <- M60_SNP_Summary %>%
  ggplot(aes(as.factor(Cavity_score), y = SNPtoNGenomic_Ratio)) +
  geom_boxplot(fill="grey", width = 0.6, outlier.size = 0.9, alpha = 0.2) + 
  geom_point(alpha = 0.8, size = 1.2, position = position_jitter(0.2)) + 
  labs(title = "SNP Count / N_Genomic in each lesion type (GoodSamples60)",
       subtitle = "SNPs: SCORE & QUAL >= 100; DEPTH >= 10; PCT_REF < 50", 
       x = "Lesion Type", 
       y = "SNP Count / N_Genomic") + 
  # scale_y_continuous(limits = c(0,2800), breaks = seq(0, 2800, 500)) + 
  stat_compare_means(method = "anova") +
  # stat_compare_means(method = "kruskal.test") +
  my_plot_themes
plot1
# ggsave(plot1,
#        file = paste0("GM60_SNP.ratio_v1.pdf"),
#        path = "Figures/SNPs",
#        width = 7, height = 4, units = "in")

# Drug Treated colors
colors1 <- c("H37Rv" = "#808080", "Treated" = "#C76B6B", "Untreated" = "#3979B7")
plot2 <- M60_SNP_Summary %>%
  ggplot(aes(as.factor(Cavity_score), y = SNPtoNGenomic_Ratio, color = DrugTreated, fill = DrugTreated)) +
  geom_boxplot(width = 0.6, outlier.size = 0.9, alpha = 0.2) + 
  geom_point(alpha = 0.8, size = 1.2, position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.6)) + 
  labs(title = "SNP Count / N_Genomic in each lesion type (GoodSamples60)",
       subtitle = "SNPs: SCORE & QUAL >= 100; DEPTH >= 10; PCT_REF < 50", 
       x = "Lesion Type", 
       y = "SNP Count / N_Genomic") + 
  scale_color_manual(values = colors1) + 
  scale_fill_manual(values = colors1) +
  my_plot_themes
plot2
# ggsave(plot2,
#        file = paste0("GM60_SNP.ratio_Drug_v1.pdf"),
#        path = "Figures/SNPs",
#        width = 7, height = 4, units = "in")

# Cellular/Caseum colors
colors1 <- c("H37Rv" = "#808080", "Caseum" = "#4A9B8E", "Cellular" = "#C49A45", "BothZero" = "#8B78A6")
plot2 <- M60_SNP_Summary %>%
  ggplot(aes(as.factor(Cavity_score), y = SNPtoNGenomic_Ratio, color = CaseumCellular, fill = CaseumCellular)) +
  geom_boxplot(width = 0.6, outlier.size = 0.9, alpha = 0.2) + 
  geom_point(alpha = 0.8, size = 1.2, position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.6)) + 
  labs(title = "SNP Count / N_Genomic in each lesion type (GoodSamples60)",
       subtitle = "SNPs: SCORE & QUAL >= 100; DEPTH >= 10; PCT_REF < 50", 
       x = "Lesion Type", 
       y = "SNP Count / N_Genomic") + 
  scale_color_manual(values = colors1) + 
  scale_fill_manual(values = colors1) +
  my_plot_themes
plot2
# ggsave(plot2,
#        file = paste0("GM60_SNP.ratio_Caseum_v1.pdf"),
#        path = "Figures/SNPs",
#        width = 7, height = 4, units = "in")
 

# ####################################################### #
####################### ANIMAL ID #########################
# 12/10/26

M60_SNP_Summary <- SNP_Summary %>%
  inner_join(GoodSamples60_pipeSummary %>% dplyr::select(SampleID, Cavity_score, Only._caseum, Only_Cellular, Days.post.treatment, Txn_Coveragef, N_Genomic, Animal_ID), by = "SampleID") %>%
  mutate(CaseumCellular = case_when(Only_Cellular == 1 ~ "Cellular",
                                    Only_Cellular == "H37Rv" ~ "H37Rv",
                                    Only._caseum == 1 ~ "Caseum",
                                    Only_Cellular == 0 & Only._caseum == 0 ~ "BothZero")) %>%
  mutate(DrugTreated = case_when(Days.post.treatment == "untreated" ~ "Untreated",
                                 Days.post.treatment == "H37Rv" ~ "H37Rv",
                                 TRUE ~ "Treated")) %>%
  mutate(SNPtoNGenomic_Ratio = SNP_count / N_Genomic)

plot2 <- M60_SNP_Summary %>%
  ggplot(aes(as.factor(Animal_ID), y = SNPtoNGenomic_Ratio)) +
  geom_boxplot(width = 0.6, outlier.size = 0.9, alpha = 0.2) + 
  geom_point(aes(color = Cavity_score), alpha = 0.8, size = 2, position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.6)) + 
  labs(title = "SNP Count / N_Genomic in each animal (GoodSamples60)",
       subtitle = "SNPs: SCORE & QUAL >= 100; DEPTH >= 10; PCT_REF < 50", 
       x = "Animal ID", 
       y = "SNP Count / N_Genomic") + 
  # scale_color_manual(values = colors1) + 
  # scale_fill_manual(values = colors1) +
  my_plot_themes
plot2
# ggsave(plot2,
#        file = paste0("GM60_SNP.ratio_AnimalID_v1.pdf"),
#        path = "Figures/SNPs",
#        width = 11, height = 4, units = "in")



# ####################################################### #
################### NONSYNONYMOUS SNPS ####################
# 12/10/26

my_SNPs <- AllSNPs
my_SNPs <- my_SNPs %>% 
  filter(SCORE >= 100 & QUAL >= 100) %>%
  filter(DEPTH >= 10) %>%
  filter(PCT_REF < 50)

NS_SNPs <- my_SNPs %>%
  filter(ALT_AA != "")

NS_SNP_Summary <- NS_SNPs %>%
  dplyr::count(SampleID, name = "SNP_count")

M60_SNP_Summary <- NS_SNP_Summary %>%
  inner_join(GoodSamples60_pipeSummary %>% dplyr::select(SampleID, Cavity_score, Only._caseum, Only_Cellular, Days.post.treatment, Txn_Coveragef, N_Genomic, Animal_ID), by = "SampleID") %>%
  mutate(CaseumCellular = case_when(Only_Cellular == 1 ~ "Cellular",
                                    Only_Cellular == "H37Rv" ~ "H37Rv",
                                    Only._caseum == 1 ~ "Caseum",
                                    Only_Cellular == 0 & Only._caseum == 0 ~ "BothZero")) %>%
  mutate(DrugTreated = case_when(Days.post.treatment == "untreated" ~ "Untreated",
                                 Days.post.treatment == "H37Rv" ~ "H37Rv",
                                 TRUE ~ "Treated")) %>%
  mutate(SNPtoNGenomic_Ratio = SNP_count / N_Genomic)


