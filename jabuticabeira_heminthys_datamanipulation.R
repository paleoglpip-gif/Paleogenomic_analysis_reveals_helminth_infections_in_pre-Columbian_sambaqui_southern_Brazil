#Data manipulating for Jabuticabeira's helminthys Blastn results  
#Necessary packages

library(tidyverse)
library(readxl)
library(viridis)

#Importing data

arquivos <- list.files("C:/Users/BAZAR/Desktop/helmintos_jab/", #insert data path
                       pattern = ".xlsx",
                       full.names = TRUE)   

#Separating the tables

for (tab in arquivos){
  partes <- strsplit(basename(tab), "_")[[1]]
  nome_tab <- paste0(partes[1], "_", partes[3])
  df <- read_excel(tab)
  
  assign(nome_tab, df)
}

#Grouping by "top1" and "top5" 

jab_top1 <- rbind(jab3_top1.xlsx, jab4_top1.xlsx,
                  jab17_top1.xlsx, jab30_top1.xlsx)

jab_top5 <- rbind(jab3_top5.xlsx, jab4_top5.xlsx,
                  jab17_top5.xlsx, jab30_top5.xlsx)


jab_top1_agrupado <- jab_top1 %>%
  group_by(amostra, Species) %>%
  summarise(quantidade = n(), .groups = "drop")

jab_top5_agrupado <- jab_top5 %>%
  group_by(amostra, Species) %>%
  summarise(quantidade = n(), .groups = "drop")

#Data cleaning for Anisakis sp.

anisakis_17 <- jab17_top5.xlsx %>%
  filter(Family == "Anisakidae") %>%
  group_by(qseqid) %>%
  slice_max(order_by = pident, n = 1, with_ties = FALSE) %>%
  ungroup()
View(anisakis_17)


#Remove Anisakis sp. reads

top1_sem_anisakis <- jab17_top1.xlsx %>%
  anti_join(anisakis_17, by = "qseqid")

#Combine Anisakis sp. with table without Anisakis sp. reads

jab17_top1_refinado <- bind_rows(top1_sem_anisakis, anisakis_17)

#Manipulating Anisakis sp. reads for all samples

anisakis_tudo <- jab_top5 %>%
  filter(Family == "Anisakidae") %>%
  group_by(qseqid) %>%
  slice_max(order_by = pident, n = 1, with_ties = FALSE) %>%
  ungroup()

#Removing in the initial table reads in refined table

top1_sem_anisakis_tudo <- jab_top1 %>%
  anti_join(anisakis_tudo, by = "qseqid")

#Combine Anisakis sp. table

top1_refinado <- bind_rows(top1_sem_anisakis_tudo, anisakis_tudo)

top1_refinado_agrupado <- top1_refinado %>%
  group_by(amostra, Species) %>%
  summarise(quantidade = n(), .groups = "drop") %>%
  group_by(amostra) %>%
  mutate(total_reads = sum(quantidade)) %>%
  ungroup() %>%
  arrange(desc(total_reads)) %>%
  mutate(amostra = factor(amostra, levels = unique(amostra)))

#Removing or replacing few species whitout Jabuticabeira context
#Removing loa loa

jab_tudo_1 <- top1_refinado %>% filter(top1_refinado$Species != "Loa loa")
View(jab_tudo_1)

#Replace Calicophoron microbothrioides reads for Rhinebothrium reydai reads

jab_tudo_top5_rank <- jab_top5 %>%
  group_by(qseqid) %>%
  arrange(desc(bitscore), evalue, .by_group = TRUE) %>%
  mutate(rank = row_number()) %>%
  ungroup()
View(jab_tudo_top5_rank)

#Identifying Calicophoron microbothrioides in top5 tables

calicophoron_tudo <- jab_tudo_top5_rank %>% filter(rank == 1, Species == "Calicophoron microbothrioides") %>%
  pull(qseqid)

#Identifying Rhinebothrium reydai reads where Calicophoron microbothrioides in top1 in the same reads

rhine_reads <- jab_top5 %>%
  filter(qseqid %in% calicophoron_tudo, Species == "Rhinebothrium reydai") %>%
  pull(qseqid)

#Replacing informations 

jab_tudo_2 <- jab_tudo_1 %>%
  mutate(Species = ifelse(qseqid %in% rhine_reads &
                            Species == "Calicophoron microbothrioides",
                          "Rhinebothrium reynai",
                          Species))

#remove species with few reads

jab_tudo_3 <- jab_tudo_2 %>% filter(Species != "Dipetalonema graciliformis")

jab_tudo_3 <- jab_tudo_3 %>% filter(Species != "Rhinebothrium reydai")

jab_tudo_3_1 <- jab_tudo_3 %>% filter(Species != "Taenia multiceps")


jab_tudo_3_1 <- jab_tudo_3_1 %>% mutate(Species = if_else(Species == "Rhinebothrium reynai", 
                                                          "Calicophoron microbothrioides",
                                                          Species))
  
write_csv(jab_tudo_3_1, "helmintos_jab_todas_species_corrigido.csv")

jab_tudo_5 <- jab_tudo_5 %>% mutate(Species = if_else(Species == "Echinococcus multilocularis",
                                                      "Cestoda",
                                                      Species))

#resumo numerico quantidade de reads

jab_final_helmintos <- jab_tudo_5 %>% 
  group_by(amostra, Species) %>%
  summarise(qtd = n(), .groups = "drop")


#medium identity

media_id_anisakis <- jab_tudo_5 %>%
  filter(Species == "Anisakis simplex") %>% 
  group_by(amostra) %>%
  summarise(media = mean(pident, na.rm = TRUE))

media_id_ascaris <- jab_tudo_5 %>%
  filter(Species == "Ascaris lumbricoides") %>% 
  group_by(amostra) %>%
  summarise(media = mean(pident, na.rm = TRUE))

media_id_ascaris

media_id_contracaecum <- jab_tudo_5 %>%
  filter(Species == "Contracaecum osculatum") %>% 
  group_by(amostra) %>%
  summarise(media = mean(pident, na.rm = TRUE))

media_id_contracaecum


#medium coverage

media_len_anisakis <- jab_tudo_5 %>%
  filter(Species == "Anisakis simplex") %>% 
  group_by(amostra) %>%
  summarise(media = mean(lenght, na.rm = TRUE))

media_len_anisakis

media_len_ascaris <- jab_tudo_5 %>%
  filter(Species == "Ascaris lumbricoides") %>% 
  group_by(amostra) %>%
  summarise(media = mean(lenght, na.rm = TRUE))

media_len_ascaris

media_len_contracaecum <- jab_tudo_5 %>%
  filter(Species == "Contracaecum osculatum") %>% 
  group_by(amostra) %>%
  summarise(media = mean(lenght, na.rm = TRUE))

media_len_contracaecum

write.csv(jab_tudo_5, "helmintos_blastn_jabuticabeira_tratado.csv")

#initial == jab_tudo_3_1
#remove species without sense in the jabuticabeira context

jab_tudo_3_2 <- jab_tudo_3_1 %>% filter(Species != "Heterodera cardiolata")

jab_tudo_3_3 <- jab_tudo_3_2 %>% filter(Species != "Echinococcus multilocularis")

jab_tudo_3_4 <- jab_tudo_3_3 %>% filter(Species != "Caenorhabditis wallacei")

jab_tudo_3_5 <- jab_tudo_3_4 %>% filter(Species != "Paramphistomoidea sp. RS-2020")

jab_tudo_3_6 <- jab_tudo_3_5 %>% filter(Species != "Paradiplozoon opsariichthydis")

jab_tudo_3_7 <- jab_tudo_3_6 %>% filter(Species != "Strigea falconis")

jab_tudo_3_8 <- jab_tudo_3_7 %>% mutate(if_else(Species == "Moniezia benedeni",
                                         "Moniezia sp.",
                                         Species))

jab_tudo_3_9 <- jab_tudo_3_8 %>% mutate(Species = if_else(
  (Species == "Brachydistomum sp. PakPr2") | (Species == "Brachylecithum sp. PakAb2"),
  "Dicrocoellidae",
  Species))

jab_tudo_3_9$`if_else(Species == "Moniezia benedeni", "Moniezia sp.", Species)` <- NULL                              


jab_tudo_3_10 <- jab_tudo_3_9 %>% mutate(if_else(Species == "Calicophoron microbothrioides",
                                                                 "Paramphistomidae",
                                                                 Species))

jab_tudo_3_12$Specie <- NULL

jab_tudo_3_11 <- rename(Species = `if_else(...)`)

jab_tudo_3_12 <- jab_tudo_3_11 %>% mutate(if_else(Specie == "Moniezia benedeni",
                                                  "Moniezia sp.",
                                                  Specie))

#Insert sample names

jab_tudo_3_12 <- jab_tudo_3_10 %>% 
  mutate(amostra = str_to_upper(amostra),
         amostra = str_replace(amostra, "^JAB(\\d+)$", function(x) {
           num <- str_extract(x, "\\d+")               
           str_c("JABII", str_pad(num, width = 2, pad = "0"))  
         }))

#Barplot 

jab_tudo_3_12_prop <- jab_tudo_3_12 %>%
  group_by(amostra, Species) %>%
  summarise(quantidade = n(), .groups = "drop") %>%
  group_by(amostra) %>%
  mutate(total_reads = sum(quantidade)) %>%
  ungroup() %>%
  arrange(desc(total_reads)) %>%
  mutate(amostra = factor(amostra, levels = unique(amostra)))

graph_hel <- ggplot(jab_tudo_3_12_prop, aes(x = amostra, y = quantidade, fill = Species)) +
  geom_bar(stat = "identity") +
  scale_fill_viridis_d(
    option = "turbo",
    labels = c(
      "Anisakis simplex" = expression(italic("Anisakis simplex")),
      "Ascaris lumbricoides" = expression(italic("Ascaris lumbricoides")),
      "Contracaecum osculatum" = expression(italic("Contracaecum osculatum")),
      "Moniezia sp." = expression(italic("Moniezia sp.")),
      "Paramphistomidae" = "Paramphistomidae",
      "Dicrocoellidae" = "Dicrocoellidae"
    )
  ) +
  theme_minimal() +
  labs(
    x = "Samples",
    y = "Reads count",
    fill = "Helminth taxonomic identification"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(
    legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 8)
  )

graph_hel

ggsave("helmintos_jab_final.tif", plot = graph_hel, width = 8,
       height = 5, units = "in", dpi = 300)

#Dataframe manipulation for final table 
#null for colicophorn

jab_tudo_3_13 <- jab_tudo_3_12 %>% mutate(Species = if_else(Species == "Paramphistomidae", NA_character_, Species))

jab_tudo_3_14 <- jab_tudo_3_13 %>% mutate(Genus = if_else(Genus == "Calicophoron", NA_character_, Genus))

jab_tudo_3_15 <- jab_tudo_3_14 %>% mutate(Species = if_else(Species == "Dicrocoellidae", NA_character_, Species))

jab_tudo_3_16 <- jab_tudo_3_15 %>% mutate(Genus = if_else(Genus == "Brachydistomum", NA_character_, Genus))

jab_tudo_3_17 <- jab_tudo_3_16 %>% mutate(Genus = if_else(Genus == "Brachylecithum", NA_character_, Genus))

jab_tudo_3_18 <- jab_tudo_3_17 %>% mutate(Species = if_else(Species == "Moniezia sp.", NA_character_, Species))

unique(jab_tudo_3_18$Family)

View(jab_tudo_3_18)

#save final table

write.csv(jab_tudo_3_18, "blastn_helmintos_jab_final.csv")
