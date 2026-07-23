# Set working directory to the script's directory if running in RStudio
if (Sys.getenv("RSTUDIO") == "1") {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# ==============================================================================
# SYSTEMATIC REVIEW – Stress Indicators in Bioarchaeology
# Script 02: Analisi Indicatori (co-occorrenza, combinazioni, trends)
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. LIBRERIE E SETUP
# ------------------------------------------------------------------------------

if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  readxl, dplyr, tidyr, ggplot2, stringr, forcats,
  ggrepel, scales
)

theme_pub <- function(base_size = 13) {
  theme_bw(base_size = base_size) %+replace%
    theme(
      panel.grid.major  = element_line(color = "grey90", linewidth = 0.2),
      panel.grid.minor  = element_blank(),
      axis.title        = element_text(face = "bold", size = rel(1.05)),
      axis.text         = element_text(color = "black"),
      legend.position   = "bottom",
      legend.title      = element_text(face = "bold"),
      plot.title        = element_text(face = "bold", size = rel(1.15), hjust = 0),
      plot.subtitle     = element_text(size = rel(0.85), color = "grey30")
    )
}

COL_MAIN   <- "#2171b5"
COL_ACCENT <- "#cb181d"

pal_dot5  <- c("0%" = "#f7fbff", "1–25%" = "#c6dbef",
               "26–50%" = "#6baed6", "51–75%" = "#2171b5",
               "76–100%" = "#08306b")
size_dot5 <- c("0%" = 2.5, "1–25%" = 5.0, "26–50%" = 8.0,
               "51–75%" = 11.0, "76–100%" = 14.0)

# ------------------------------------------------------------------------------
# 1. CARICAMENTO
# ------------------------------------------------------------------------------

XLSX_IND <- "data/Review_stress_table_updated_esclusioni_fatte - DATABASE_INDICATORI.xlsx"

df_ind <- read_excel(XLSX_IND)

LABEL_IND <- c(
  "Height/Growth", "Fractures", "Harris lines",
  "Cribra orbitalia", "Porotic hyperostosis/Cribra cranii",
  "Cribra femoralia", "Cribra humeri", "Periostitis",
  "LEH", "Tuberculosis", "Thalassemia",
  "Endocranial lesions", "New bone formation",
  "Rickets", "Scurvy", "Vertebral lesions",
  "Caries", "Maxillary sinusitis", "Respiratory disease",
  "Leprosy", "Meningeal diseases", "Ear infections",
  "Alveolar bone disease", "Arthritis", "Osteoarthritis",
  "Osteomyelitis", "Malformations", "Osteoporosis"
)

names(df_ind) <- make.names(names(df_ind), unique = TRUE)
INDICATORI <- names(df_ind)[13:40]

df_ind <- df_ind %>%
  mutate(
    n_tot   = as.numeric(Dimensione.del.campione),
    anno_pub = Anno.pubblicazione,
    q_start  = floor(anno_pub / 5) * 5,
    quinquennio = paste0(q_start, "–", q_start + 4),
    paese_short = str_trim(str_extract(Paese, "^[^,]+")),
    study_label = paste0(anno_pub, " – ", paese_short)
  ) %>%
  rowwise() %>%
  mutate(n_ind = sum(c_across(all_of(INDICATORI)), na.rm = TRUE)) %>%
  ungroup()

# ==============================================================================
# 2. BUBBLE CHART: frequenza indicatore vs dimensione campione mediana
# ==============================================================================

df_bubble <- df_ind %>%
  filter(!is.na(n_tot) & n_tot > 0) %>%
  select(n_tot, all_of(INDICATORI)) %>%
  pivot_longer(all_of(INDICATORI), names_to = "ind_code", values_to = "val") %>%
  group_by(ind_code) %>%
  summarise(
    n_studi = sum(as.numeric(val) == 1, na.rm = TRUE),
    med_n   = median(n_tot[as.numeric(val) == 1], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(label = LABEL_IND[match(ind_code, INDICATORI)]) %>%
  filter(n_studi > 0)

fig_bubble <- ggplot(df_bubble, aes(x = n_studi, y = med_n, label = label)) +
  geom_vline(xintercept = median(df_bubble$n_studi), color = "grey70", linetype = "dashed") +
  geom_hline(yintercept = median(df_bubble$med_n, na.rm = TRUE), color = "grey70", linetype = "dashed") +
  geom_point(shape = 21, size = 6, fill = COL_MAIN, color = "black", alpha = 0.7) +
  geom_text_repel(size = 3.8, box.padding = 0.7, force = 3) +
  scale_y_log10(labels = comma) +
  labs(title = "Indicator Frequency vs. Median Sample Size",
       x = "Number of Studies", y = "Median Sample Size (log scale)") +
  theme_pub()

# ==============================================================================
# 3. MATRICE DI CO-OCCORRENZA (Jaccard)
# ==============================================================================

mat_bin <- df_ind %>%
  select(all_of(INDICATORI)) %>%
  mutate(across(everything(), as.numeric))

n_ind <- length(INDICATORI)
jaccard_mat <- matrix(0, n_ind, n_ind, dimnames = list(LABEL_IND, LABEL_IND))

for (i in 1:n_ind) {
  for (j in 1:n_ind) {
    a <- sum(mat_bin[[i]] == 1 & mat_bin[[j]] == 1, na.rm = TRUE)
    b <- sum(mat_bin[[i]] == 1 | mat_bin[[j]] == 1, na.rm = TRUE)
    jaccard_mat[i, j] <- ifelse(b == 0, 0, a / b)
  }
}

ord <- hclust(as.dist(1 - jaccard_mat))$order
jac_long <- as.data.frame(as.table(jaccard_mat)) %>%
  rename(Ind1 = Var1, Ind2 = Var2, Jaccard = Freq) %>%
  mutate(Ind1 = factor(Ind1, levels = LABEL_IND[ord]),
         Ind2 = factor(Ind2, levels = LABEL_IND[ord]))

fig_jaccard <- ggplot(jac_long, aes(x = Ind1, y = Ind2, fill = Jaccard)) +
  geom_tile(color = "white") +
  scale_fill_distiller(palette = "Blues", direction = 1, name = "Jaccard Index") +
  labs(title = "Co-occurrence of Stress Indicators (Jaccard Similarity)",
       x = NULL, y = NULL) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y = element_text(size = 9))

# ==============================================================================
# 4. MATRICE PRESENZA/ASSENZA (studio × indicatore)
# ==============================================================================

pa_long <- df_ind %>%
  arrange(anno_pub) %>%
  select(study_label, all_of(INDICATORI)) %>%
  pivot_longer(all_of(INDICATORI), names_to = "ind_code", values_to = "presente") %>%
  mutate(label = LABEL_IND[match(ind_code, INDICATORI)],
         presente = as.numeric(presente))

fig_matrix <- ggplot(pa_long, aes(x = label, y = fct_rev(study_label),
                                   fill = factor(presente))) +
  geom_tile(color = "white", linewidth = 0.1) +
  scale_fill_manual(values = c("0" = "#f5f5f5", "1" = COL_MAIN),
                    labels = c("Absent", "Present"), name = NULL) +
  labs(title = "Indicator Presence/Absence Matrix", x = NULL, y = NULL) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 7),
        panel.grid = element_blank())

# ==============================================================================
# 5. DOT-MATRIX: indicatore × paese (paesi con ≥2 studi)
# ==============================================================================

geo_long <- df_ind %>%
  mutate(study_id = row_number()) %>%
  separate_rows(Paese, sep = ",") %>%
  mutate(Paese = str_trim(Paese),
         Paese = recode(Paese, "UK" = "England"))

ind_paese <- geo_long %>%
  select(Paese, study_id, all_of(INDICATORI)) %>%
  pivot_longer(all_of(INDICATORI), names_to = "ind_code", values_to = "val") %>%
  group_by(Paese, ind_code) %>%
  summarise(pct = sum(as.numeric(val) == 1, na.rm = TRUE) / n() * 100,
            n_studi = n(), .groups = "drop") %>%
  filter(n_studi >= 2) %>%
  mutate(
    label = LABEL_IND[match(ind_code, INDICATORI)],
    pct_cat = cut(pct, breaks = c(-Inf, 0.1, 25, 50, 75, 101),
                  labels = names(pal_dot5), right = FALSE)
  )

fig_dots_paese <- ggplot(ind_paese,
       aes(x = Paese, y = fct_reorder(label, pct, mean),
           fill = pct_cat, size = pct_cat)) +
  geom_point(shape = 21, color = "black", stroke = 0.5) +
  scale_fill_manual(values = pal_dot5, name = "% of studies") +
  scale_size_manual(values = size_dot5, name = "% of studies") +
  labs(title = "Indicator Prevalence by Country",
       subtitle = "Countries with ≥ 2 studies",
       x = NULL, y = NULL) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ==============================================================================
# 6. HEATMAP TEMPORALE: indicatore × quinquennio
# ==============================================================================

trend_ind <- df_ind %>%
  select(quinquennio, q_start, all_of(INDICATORI)) %>%
  group_by(quinquennio, q_start) %>%
  summarise(n_studi = n(),
            across(all_of(INDICATORI), ~ sum(as.numeric(.x), na.rm = TRUE)),
            .groups = "drop") %>%
  pivot_longer(-c(quinquennio, q_start, n_studi),
               names_to = "ind_code", values_to = "n") %>%
  mutate(label = LABEL_IND[match(ind_code, INDICATORI)],
         pct = n / n_studi * 100)

fig_temporal <- ggplot(trend_ind,
       aes(x = fct_reorder(quinquennio, q_start),
           y = fct_reorder(label, pct, mean), fill = pct)) +
  geom_tile(color = "white") +
  scale_fill_distiller(palette = "Blues", direction = 1, name = "% Studies") +
  labs(title = "Temporal Trend of Stress Indicators",
       subtitle = "Percentage of studies per 5-year period",
       x = "Publication Period", y = NULL) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ==============================================================================
# 7. DISTRIBUZIONE N INDICATORI PER STUDIO
# ==============================================================================

fig_n_ind <- ggplot(df_ind, aes(x = n_ind)) +
  geom_histogram(binwidth = 1, fill = COL_MAIN, color = "white") +
  geom_vline(xintercept = median(df_ind$n_ind), linetype = "dashed", color = COL_ACCENT) +
  annotate("text", x = median(df_ind$n_ind) + 0.5,
           y = Inf, vjust = 1.5, hjust = 0,
           label = paste0("Median = ", median(df_ind$n_ind)),
           color = COL_ACCENT, fontface = "bold") +
  labs(title = "Number of Indicators per Study",
       x = "N indicators studied", y = "Count") +
  theme_pub()

# ==============================================================================
# 8. STAMPA
# ==============================================================================

print(fig_bubble)
print(fig_jaccard)
print(fig_matrix)
print(fig_dots_paese)
print(fig_temporal)
print(fig_n_ind)

message("\n--- Script 02 completato: 6 figure indicatori ---")
