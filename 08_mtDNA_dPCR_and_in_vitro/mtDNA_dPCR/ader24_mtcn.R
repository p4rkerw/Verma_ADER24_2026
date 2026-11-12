library(data.table)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(stringr)

df <- fread("H:/scratch/ader24_mtcn/ADER24_MITO_chr1_chrM_summary.csv") %>%
  as.data.frame() 
colnames(df) <- make.unique(colnames(df))

df <- df %>%
  filter(!(str_detect(Sample, "QCF"))) %>%
  filter(Sample != "EMPTY") %>%
  filter(Well != "Average")

df <- df %>%
  mutate(is_adenine = str_sub(Sample, 1, 1))

toplot <- df %>%
  group_by(Sample) %>%
  summarize(chr1 = mean(Conc.), Nd1 = mean(Conc..1), Nd4 = mean(Conc..3), is_adenine=is_adenine) %>%
  distinct()

# visualize the probe in first column by sample group
toplot %>%
  ggplot(aes(is_adenine, Nd1 / chr1)) +
  geom_boxplot()

toplot %>%
  ggplot(aes(is_adenine, Nd4 / chr1)) +
  geom_boxplot()


library(openxlsx)
meta <- read.xlsx("H:/scratch/ADER 2024 (2).xlsx")
animal_ids <- c(paste0(meta$Animal.ID,"1"), paste0(meta$Animal.ID,"2"))
time <- c(meta$TIME.MONTHS, meta$TIME.MONTHS)
diet <- c(meta$DIET, meta$DIET)
meta <- data.frame(animal_id = animal_ids, time=time, diet=diet)
meta <- meta %>%
  mutate(Sample = paste0(animal_id, "_KYC"))
df <- df %>%
  left_join(meta, by = "Sample")

# calculate a ratio between mito probe and chr1 reference probe
df %>%
  ggplot(aes(Sample, Nd1 / chr1)) +
  geom_boxplot() +
  geom_point()


toplot <- df %>%
  group_by(Sample) %>%
  summarize(chr1 = mean(Conc.), Nd1 = mean(Conc..1), Nd4 = mean(Conc..3), is_adenine=is_adenine, diet=diet, time=as.factor(time)) %>%
  distinct()

toplot %>%
  ggplot(aes(time, Nd1 / chr1, fill=is_adenine)) +
  geom_boxplot()




