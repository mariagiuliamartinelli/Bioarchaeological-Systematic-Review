# Set working directory to the script's directory if running in RStudio
if (Sys.getenv("RSTUDIO") == "1") {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# ==============================================================================
# SYSTEMATIC REVIEW – Stress Indicators in Bioarchaeology
# Script 01: Analisi Descrittive
# ==============================================================================

if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  readxl, dplyr, tidyr, ggplot2, stringr, forcats,
  scales, sf, rnaturalearth, rnaturalearthdata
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
df_ind   <- read_excel(XLSX_IND)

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

names(df_ind) <- make.names(names(df_ind), unique = TRUE)
INDICATORI_clean <- names(df_ind)[13:40]

df_ind <- df_ind %>%
  mutate(
    n_tot    = as.numeric(Dimensione.del.campione),
    anno_pub = Anno.pubblicazione
  )

cat(sprintf("\n=== DATABASE INDICATORI: %d studi (%d–%d) ===\n",
            nrow(df_ind),
            min(df_ind$anno_pub, na.rm = TRUE),
            max(df_ind$anno_pub, na.rm = TRUE)))

# ------------------------------------------------------------------------------
# 2. DISTRIBUZIONE GEOGRAFICA
# ------------------------------------------------------------------------------

geo_long <- df_ind %>%
  mutate(study_id = row_number()) %>%
  select(study_id, Paese) %>%
  separate_rows(Paese, sep = ",") %>%
  mutate(Paese = str_trim(Paese),
         Paese = recode(Paese, "UK" = "England"))

geo_count <- geo_long %>% count(Paese, name = "n_studi") %>% arrange(desc(n_studi))

fig_geo_bar <- ggplot(geo_count, aes(x = n_studi, y = fct_reorder(Paese, n_studi))) +
  geom_col(fill = COL_MAIN, width = 0.7) +
  geom_text(aes(label = n_studi), hjust = -0.2, size = 4) +
  labs(title = "Geographic Distribution of Studies",
       x = "Number of studies", y = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_pub()

# Mappa Europa
world_sf <- ne_countries(scale = "medium", returnclass = "sf")
geo_count <- geo_count %>%
  mutate(name_long = case_when(
    Paese == "England" ~ "United Kingdom",
    Paese == "Czech Republic" ~ "Czechia",
    TRUE ~ Paese
  ))

europe_sf <- world_sf %>%
  filter(continent %in% c("Europe", "Asia") | name_long %in% geo_count$name_long) %>%
  left_join(geo_count, by = "name_long")

bbox <- st_as_sfc(st_bbox(c(xmin = -13, ymin = 34, xmax = 42, ymax = 70), crs = 4326))
europe_crop <- suppressMessages(st_intersection(europe_sf, bbox))

centroids <- europe_crop %>%
  filter(!is.na(n_studi)) %>%
  {suppressMessages(st_point_on_surface(.))} %>%
  mutate(lon = st_coordinates(.)[,1], lat = st_coordinates(.)[,2])

fig_geo_map <- ggplot() +
  geom_sf(data = europe_crop, fill = "#f9f9f9", color = "grey60", linewidth = 0.4) +
  geom_point(data = centroids, aes(x = lon, y = lat, size = n_studi),
             shape = 21, fill = COL_MAIN, color = "white", alpha = 0.85, stroke = 0.8) +
  geom_text(data = centroids, aes(x = lon, y = lat, label = n_studi),
            size = 3.5, fontface = "bold", color = "white") +
  scale_size_area(max_size = 18, name = "N studies") +
  coord_sf(expand = FALSE) +
  labs(title = "Geographic Distribution", x = NULL, y = NULL) +
  theme_pub() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

# ------------------------------------------------------------------------------
# 3. DISTRIBUZIONE CRONOLOGICA
# ------------------------------------------------------------------------------

parse_periodo <- function(s) {
  s <- str_trim(s)
  m <- str_match(s, "^(\\d+)\\s*(AC|DC|BCE|CE)?\\s*-\\s*(\\d+)\\s*(AC|DC|BCE|CE)?$")
  if (!is.na(m[1])) {
    era1 <- ifelse(is.na(m[3]) | m[3] %in% c("CE", "DC"), 1, -1)
    era2 <- ifelse(is.na(m[5]) | m[5] %in% c("CE", "DC"), 1, -1)
    return(c(as.numeric(m[2]) * era1, as.numeric(m[4]) * era2))
  }
  m_s <- str_match(s, "^(\\d+)\\s*(AC|DC|BCE|CE)?$")
  if (!is.na(m_s[1])) {
    era <- ifelse(is.na(m_s[3]) | m_s[3] %in% c("CE", "DC"), 1, -1)
    val <- as.numeric(m_s[2]) * era
    return(c((val - 1) * 100 + 1, val * 100))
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

fig_periodo <- df_ind %>%
  filter(!is.na(macro_periodo)) %>%
  count(macro_periodo) %>%
  ggplot(aes(x = macro_periodo, y = n)) +
  geom_col(fill = COL_MAIN, width = 0.6) +
  geom_text(aes(label = n), vjust = -0.4, size = 4) +
  labs(title = "Chronological Distribution: Historical Periods",
       x = "Period", y = "Number of studies") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

fig_pub_year <- df_ind %>%
  count(anno_pub) %>%
  ggplot(aes(x = anno_pub, y = n)) +
  geom_col(fill = COL_MAIN, width = 0.8) +
  geom_smooth(method = "loess", se = TRUE, color = COL_ACCENT,
              linewidth = 0.8, fill = COL_ACCENT, alpha = 0.12) +
  labs(title = "Publication Year Distribution",
       subtitle = "Bars = papers per year | Red = LOESS trend",
       x = "Year of publication", y = "Number of studies") +
  scale_x_continuous(breaks = seq(1990, 2025, 5)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme_pub()

# ------------------------------------------------------------------------------
# 4. FREQUENZA INDICATORI DI STRESS
# ------------------------------------------------------------------------------

freq_ind <- df_ind %>%
  select(all_of(INDICATORI_clean)) %>%
  summarise(across(everything(), ~ sum(as.numeric(.x), na.rm = TRUE))) %>%
  pivot_longer(everything(), names_to = "ind_code", values_to = "n") %>%
  mutate(
    label = LABEL_IND[match(ind_code, INDICATORI_clean)],
    pct = n / nrow(df_ind) * 100
  ) %>%
  arrange(desc(n))

fig_freq_ind <- ggplot(freq_ind, aes(x = n, y = fct_reorder(label, n))) +
  geom_col(fill = COL_MAIN, width = 0.7) +
  geom_text(aes(label = sprintf("%d (%.0f%%)", n, pct)),
            hjust = -0.05, size = 3.5) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(title = "Frequency of Stress Indicators",
       x = "Number of Studies", y = NULL) +
  theme_pub()

# ------------------------------------------------------------------------------
# 5. CONTESTO INSEDIATIVO
# ------------------------------------------------------------------------------

fig_contesto <- df_ind %>%
  summarise(
    Urban = sum(contesto_urbano, na.rm = TRUE),
    `Non-urban` = sum(contesto_non_urbano, na.rm = TRUE),
    `Not specified` = sum(contesto_non_specificato, na.rm = TRUE)
  ) %>%
  pivot_longer(everything(), names_to = "Context", values_to = "n") %>%
  ggplot(aes(x = n, y = fct_reorder(Context, n))) +
  geom_col(fill = COL_MAIN, width = 0.5) +
  geom_text(aes(label = n), hjust = -0.3, size = 4) +
  labs(title = "Settlement Context",
       x = "Number of Studies", y = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_pub()

# ------------------------------------------------------------------------------
# 6. METODI DI ANALISI
# ------------------------------------------------------------------------------

metodi_cols <- c("Imaging", "Microscopia", "analisi_chimica", "Biomolecolare")

fig_metodi <- df_ind %>%
  summarise(across(all_of(metodi_cols), ~ sum(as.numeric(.x), na.rm = TRUE))) %>%
  pivot_longer(everything(), names_to = "Method", values_to = "n") %>%
  mutate(Method = recode(Method,
    "analisi_chimica" = "Chemical analysis",
    "Biomolecolare" = "Biomolecular",
    "Microscopia" = "Microscopy")) %>%
  ggplot(aes(x = n, y = fct_reorder(Method, n))) +
  geom_col(fill = COL_MAIN, width = 0.5) +
  geom_text(aes(label = n), hjust = -0.3, size = 4) +
  labs(title = "Analytical Methods Used",
       x = "Number of Studies", y = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_pub()

# ------------------------------------------------------------------------------
# 7. STAMPA
# ------------------------------------------------------------------------------

print(fig_geo_bar)
print(fig_geo_map)
print(fig_periodo)
print(fig_pub_year)
print(fig_freq_ind)
print(fig_contesto)
print(fig_metodi)

message("\n--- Script 01 completato: 7 figure ---")
