#Diversity Stats and Coverage Stats
####expected, observed, and fis
library(ggplot2)
library(dplyr)
#use output from 3.1_vcftools_pi.sh

###nucleotide diversity - population level ####
#reading in output files
ranch_pi <- read.table("./results/diversity/ranch-nucleotide.windowed.pi", header = TRUE)
refuge_pi <- read.table("./results/diversity/refuge-nucleotide.windowed.pi", header = TRUE)
#adding population columns
ranch_pi$pop <- "Ranch"
refuge_pi$pop <- "Refuge"

#combine the two files
all_pi <- rbind(ranch_pi, refuge_pi)

#average pi per chromosome per population - weighted to reduce the affect of windows with low sites
chrom_pi <- all_pi %>%
  group_by(pop, CHROM) %>%
  summarise(mean_pi = weighted.mean(PI, N_VARIANTS, na.rm = TRUE),
            sd_pi = sd(PI, na.rm = TRUE),
            n_windows = n())
write.csv(chrom_pi, "./results/diversity/chrom_pi_by_pop_weighted.csv")

#plot
ggplot(chrom_pi, aes(x = factor(CHROM), y = mean_pi, fill = pop)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7)) + 
  scale_y_continuous(labels = scales::number_format(accuracy = 0.00001),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = c("Ranch" = "#D55E00", "Refuge" = "#0072B2")) +
  labs(x = "Chromosome",
       y = "Mean π (Weighted)",
       fill = "Population") +
  theme_classic() +
  theme(axis.text.x = element_text(size = 13.5),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 12))

ggsave("./figures/weighted_pi.png", dpi = 1200)

#looking at it with SD; don't think these are that different tbh
ggplot() +
  # Add population means with error bars
  geom_point(data = chrom_pi, aes(x = factor(CHROM), y = mean_pi, color = pop), 
             size = 4, shape = 18, position = position_dodge(width = 0.75)) +
  geom_errorbar(data = chrom_pi, 
                aes(x = factor(CHROM), y = mean_pi, color = pop,
                    ymin = mean_pi - 1*sd_pi, ymax = mean_pi + 1*sd_pi), #updated to 1SD per comments-ALC9/9/2026
                width = 0.2, size = 1,
                position=position_dodge(width=0.75)
                ) +
  labs(x = "Chromosome",
       y = "Mean π (Weighted)",
       color = "Population")+
  scale_color_manual(values = c("Ranch" = "#D55E00", "Refuge" = "#0072B2"))+
  theme_minimal() +
  theme(axis.text.x = element_text(size = 13.5),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 12))

ggsave("./figures/weighted_pi_with_error.png", dpi = 1200)

#weighted genome wide pi -- weighted to reduce the affect of windows with low sites

genome_pi_weighted <- all_pi %>%
  group_by(pop) %>%
  summarise(mean_pi = weighted.mean(PI, N_VARIANTS, na.rm = TRUE),
            Count = n(),
            StdDev = sd(PI, na.rm = TRUE),
            StdError = (sd(PI, na.rm = TRUE)/sqrt(n())))
write.csv(genome_pi_weighted,"./results/diversity/weighted_genome_pi.csv")
