# Set working directory to the script's directory if running in RStudio
if (Sys.getenv("RSTUDIO") == "1") {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# ==============================================================================
# SYSTEMATIC REVIEW – Stress Indicators in Bioarchaeology
# Script 03: Test Statistici e Analisi Inferenziali
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. LIBRERIE
# ------------------------------------------------------------------------------

if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  readxl, dplyr, tidyr, ggplot2, stringr,
  scales, vegan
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

# ------------------------------------------------------------------------------
# 1. CARICAMENTO
# ------------------------------------------------------------------------------

XLSX_IND <- "data/Review_stress_table_updated_esclusioni_fatte - DATABASE_INDICATORI.xlsx"

df_ind <- read_excel(XLSX_IND)

names(df_ind) <- make.names(names(df_ind), unique = TRUE)
INDICATORI <- names(df_ind)[13:40]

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

df_ind <- df_ind %>%
  mutate(
    n_tot    = as.numeric(Dimensione.del.campione),
    anno_pub = Anno.pubblicazione,
    q_start  = floor(anno_pub / 5) * 5,
    quinquennio = paste0(q_start, "–", q_start + 4)
  ) %>%
  rowwise() %>%
  mutate(n_ind = sum(c_across(all_of(INDICATORI)), na.rm = TRUE)) %>%
  ungroup()

# Parsing periodi
parse_periodo <- function(s) {
  s <- str_trim(s)
  m <- str_match(s, "^(\\d+)\\s*(AC|DC|BCE|CE)?\\s*-\\s*(\\d+)\\s*(AC|DC|BCE|CE)?$")
  if (!is.na(m[1])) {
    era1 <- ifelse(is.na(m[3]) | m[3] %in% c("CE", "DC"), 1, -1)
    era2 <- ifelse(is.na(m[5]) | m[5] %in% c("CE", "DC"), 1, -1)
    inizio <- as.numeric(m[2]) * era1
    fine   <- as.numeric(m[4]) * era2
    return(c(inizio, fine))
  }
  m_single <- str_match(s, "^(\\d+)\\s*(AC|DC|BCE|CE)?$")
  if (!is.na(m_single[1])) {
    era <- ifelse(is.na(m_single[3]) | m_single[3] %in% c("CE", "DC"), 1, -1)
    val <- as.numeric(m_single[2]) * era
    century_start <- (val - 1) * 100 + 1
    century_end   <- val * 100
    return(c(century_start, century_end))
  }
  return(c(NA, NA))
}

periodi <- t(sapply(df_ind$Periodo.cronologico, parse_periodo))
df_ind$anno_centro <- (periodi[, 1] + periodi[, 2]) / 2

df_ind$macro_periodo <- factor(
  case_when(
    df_ind$anno_centro <    1 ~ "Pre-Roman",
    df_ind$anno_centro <  300 ~ "Roman",
    df_ind$anno_centro <  500 ~ "Late Antique",
    df_ind$anno_centro < 1000 ~ "Early Medieval",
    df_ind$anno_centro < 1500 ~ "Medieval",
    TRUE                      ~ "Post-Medieval"
  ),
  levels = c("Pre-Roman", "Roman", "Late Antique",
             "Early Medieval", "Medieval", "Post-Medieval")
)

# ==============================================================================
# 2. TEST: N indicatori per studio nel tempo (Kruskal-Wallis)
# ==============================================================================

cat("\n=== TEST T1: N indicatori ~ quinquennio (Kruskal-Wallis) ===\n")
kw_ind_tempo <- kruskal.test(n_ind ~ quinquennio, data = df_ind)
print(kw_ind_tempo)

fig_box_tempo <- ggplot(df_ind, aes(x = quinquennio, y = n_ind)) +
  geom_boxplot(fill = COL_MAIN, alpha = 0.5, outlier.shape = 21) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 2, color = COL_MAIN) +
  labs(title = "Number of Indicators per Study over Time",
       subtitle = sprintf("Kruskal-Wallis: χ² = %.2f, p = %.4f",
                          kw_ind_tempo$statistic, kw_ind_tempo$p.value),
       x = "Publication Period", y = "N indicators") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ==============================================================================
# 3. TEST: N indicatori ~ macro-periodo storico (Kruskal-Wallis)
# ==============================================================================

df_test_period <- df_ind %>% filter(!is.na(macro_periodo))
cat("\n=== TEST T2: N indicatori ~ macro-periodo (Kruskal-Wallis) ===\n")
kw_ind_period <- kruskal.test(n_ind ~ macro_periodo, data = df_test_period)
print(kw_ind_period)

fig_box_period <- ggplot(df_test_period, aes(x = macro_periodo, y = n_ind)) +
  geom_boxplot(fill = COL_MAIN, alpha = 0.5, outlier.shape = 21) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 2, color = COL_MAIN) +
  labs(title = "Number of Indicators by Historical Period",
       subtitle = sprintf("Kruskal-Wallis: χ² = %.2f, p = %.4f",
                          kw_ind_period$statistic, kw_ind_period$p.value),
       x = "Period", y = "N indicators") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

# ==============================================================================
# 4. TEST: Dimensione campione ~ contesto insediativo (Wilcoxon)
# ==============================================================================

df_ind <- df_ind %>%
  mutate(contesto = case_when(
    contesto_urbano == 1 & contesto_non_urbano == 0 ~ "Urban",
    contesto_non_urbano == 1 & contesto_urbano == 0 ~ "Non-urban",
    contesto_urbano == 1 & contesto_non_urbano == 1 ~ "Both",
    TRUE ~ NA_character_
  ))

df_ctx_test <- df_ind %>% filter(contesto %in% c("Urban", "Non-urban") & !is.na(n_tot))
cat("\n=== TEST T3: Dimensione campione ~ contesto (Wilcoxon) ===\n")
wilcox_ctx <- wilcox.test(n_tot ~ contesto, data = df_ctx_test)
print(wilcox_ctx)

fig_ctx_size <- ggplot(df_ctx_test, aes(x = contesto, y = n_tot)) +
  geom_boxplot(fill = COL_MAIN, alpha = 0.5) +
  geom_jitter(width = 0.1, alpha = 0.5, color = COL_MAIN) +
  scale_y_log10(labels = comma) +
  labs(title = "Sample Size by Settlement Context",
       subtitle = sprintf("Wilcoxon: W = %.0f, p = %.4f",
                          wilcox_ctx$statistic, wilcox_ctx$p.value),
       x = "Context", y = "Total sample size (log)") +
  theme_pub()

# ==============================================================================
# 5. CORRELAZIONE: anno pubblicazione vs N indicatori (Spearman)
# ==============================================================================

cat("\n=== TEST T4: Correlazione anno ~ n_indicatori (Spearman) ===\n")
cor_test <- cor.test(df_ind$anno_pub, df_ind$n_ind, method = "spearman")
print(cor_test)

fig_cor <- ggplot(df_ind, aes(x = anno_pub, y = n_ind)) +
  geom_jitter(width = 0.3, height = 0.2, alpha = 0.6, size = 2.5,
              color = COL_MAIN) +
  geom_smooth(method = "lm", se = TRUE, color = COL_ACCENT, linewidth = 0.9) +
  labs(title = "Publication Year vs. Number of Indicators",
       subtitle = sprintf("Spearman ρ = %.3f, p = %.4f", cor_test$estimate, cor_test$p.value),
       x = "Year of publication", y = "N indicators studied") +
  theme_pub()

# ==============================================================================
# 6. CHI-QUADRATO: indicatori più comuni per periodo
# ==============================================================================

cat("\n=== TEST T5: Chi-quadrato indicatori top × periodo ===\n")

top5_ind <- df_ind %>%
  select(all_of(INDICATORI)) %>%
  summarise(across(everything(), ~ sum(as.numeric(.x), na.rm = TRUE))) %>%
  pivot_longer(everything(), names_to = "ind", values_to = "n") %>%
  slice_max(n, n = 5) %>%
  pull(ind)

chi_results <- lapply(top5_ind, function(ind) {
  tbl <- table(df_test_period$macro_periodo, df_test_period[[ind]])
  if (ncol(tbl) == 2) {
    test <- chisq.test(tbl, simulate.p.value = TRUE, B = 2000)
    data.frame(
      Indicator = LABEL_IND[match(ind, INDICATORI)],
      Chi2 = test$statistic,
      p_value = test$p.value,
      stringsAsFactors = FALSE
    )
  } else {
    NULL
  }
}) %>% bind_rows()

print(chi_results)

# ==============================================================================
# 7. ANALISI MULTIVARIATA: Clustering studi per profilo indicatori
# ==============================================================================

cat("\n=== Cluster Analysis (Ward's method on Jaccard distance) ===\n")

mat_ind <- df_ind %>%
  select(all_of(INDICATORI)) %>%
  mutate(across(everything(), as.numeric))

dist_jac <- vegdist(mat_ind, method = "jaccard", binary = TRUE)
hc <- hclust(dist_jac, method = "ward.D2")

df_ind$cluster <- cutree(hc, k = 4)

cat("Distribuzione studi per cluster:\n")
print(table(df_ind$cluster))

fig_cluster <- ggplot(df_ind, aes(x = factor(cluster), y = n_ind, fill = factor(cluster))) +
  geom_boxplot(alpha = 0.6, show.legend = FALSE) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 2, color = "grey40", show.legend = FALSE) +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Study Clusters by Indicator Profile",
       subtitle = "Ward's clustering on Jaccard distance (k=4)",
       x = "Cluster", y = "N indicators") +
  theme_pub()

# ==============================================================================
# 8. STAMPA
# ==============================================================================

print(fig_box_tempo)
print(fig_box_period)
print(fig_ctx_size)
print(fig_cor)
print(fig_cluster)

message("\n--- Script 03 completato: test statistici e cluster ---")

# ==============================================================================
# 9. RIEPILOGO RISULTATI
# ==============================================================================

cat("\n\n========================================")
cat("\n  RIEPILOGO TEST STATISTICI")
cat("\n========================================\n")
cat(sprintf("T1 - N ind ~ quinquennio: χ²=%.2f, p=%.4f\n",
            kw_ind_tempo$statistic, kw_ind_tempo$p.value))
cat(sprintf("T2 - N ind ~ periodo storico: χ²=%.2f, p=%.4f\n",
            kw_ind_period$statistic, kw_ind_period$p.value))
cat(sprintf("T3 - Campione ~ contesto: W=%.0f, p=%.4f\n",
            wilcox_ctx$statistic, wilcox_ctx$p.value))
cat(sprintf("T4 - Anno ~ N ind (Spearman): ρ=%.3f, p=%.4f\n",
            cor_test$estimate, cor_test$p.value))
cat("T5 - Chi² indicatori top × periodo: vedi tabella sopra\n")
cat("========================================\n")
