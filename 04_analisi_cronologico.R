# Set working directory to the script's directory if running in RStudio
if (Sys.getenv("RSTUDIO") == "1") {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# ==============================================================================
# SYSTEMATIC REVIEW – Stress Indicators in Bioarchaeology
# Script 04: Analisi DATABASE_CRONOLOGICO_SCORPORATO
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

XLSX_CRONO <- "data/Review_stress_table_updated_esclusioni_fatte - DATABASE_CRONOLOGICO_SCORPORATO.xlsx"
df_raw <- read_excel(XLSX_CRONO)

df <- df_raw %>%
  filter(is.na(Esclusi) | Esclusi == 0) %>%
  mutate(
    n_tot      = as.numeric(Popolazione_Totale),
    n_nonadult = as.numeric(Non_adulti),
    n_adulti   = as.numeric(Adulti),
    pct_nonadult = ifelse(!is.na(n_tot) & n_tot > 0 & !is.na(n_nonadult),
                          n_nonadult / n_tot * 100, NA)
  )

cat(sprintf("Entries totali: %d | Escluse: %d | Incluse: %d\n",
            nrow(df_raw),
            sum(df_raw$Esclusi == 1, na.rm = TRUE),
            nrow(df)))

# Parsing periodo
parse_periodo <- function(s) {
  s <- str_trim(s)
  m <- str_match(s, "^(\\d+)\\s*(BCE|CE|AC|DC)?\\s*-\\s*(\\d+)\\s*(BCE|CE|AC|DC)?$")
  if (!is.na(m[1])) {
    era1 <- ifelse(is.na(m[3]) | m[3] %in% c("CE", "DC"), 1, -1)
    era2 <- ifelse(is.na(m[5]) | m[5] %in% c("CE", "DC"), 1, -1)
    return(c(as.numeric(m[2]) * era1, as.numeric(m[4]) * era2))
  }
  m_s <- str_match(s, "^(\\d+)\\s*(BCE|CE|AC|DC)?$")
  if (!is.na(m_s[1])) {
    era <- ifelse(is.na(m_s[3]) | m_s[3] %in% c("CE", "DC"), 1, -1)
    val <- as.numeric(m_s[2]) * era
    return(c((val - 1) * 100 + 1, val * 100))
  }
  return(c(NA, NA))
}

periodi <- t(sapply(df$Periodo_cronologico, parse_periodo))
df$anno_centro <- (periodi[, 1] + periodi[, 2]) / 2

df$macro_periodo <- factor(
  case_when(
    df$anno_centro <    1 ~ "Pre-Roman",
    df$anno_centro <  300 ~ "Roman",
    df$anno_centro <  500 ~ "Late Antique",
    df$anno_centro < 1000 ~ "Early Medieval",
    df$anno_centro < 1500 ~ "Medieval",
    TRUE                  ~ "Post-Medieval"
  ),
  levels = c("Pre-Roman", "Roman", "Late Antique",
             "Early Medieval", "Medieval", "Post-Medieval")
)

cat(sprintf("\n=== DATABASE CRONOLOGICO: %d entries ===\n", nrow(df)))

# ==============================================================================
# 2. ENTRIES PER PERIODO STORICO
# ==============================================================================

fig_periodo <- df %>%
  filter(!is.na(macro_periodo)) %>%
  count(macro_periodo) %>%
  ggplot(aes(x = macro_periodo, y = n)) +
  geom_col(fill = COL_MAIN, width = 0.6) +
  geom_text(aes(label = n), vjust = -0.4, size = 4) +
  labs(title = "Entries per Historical Period (Chronological DB)",
       x = "Period", y = "N entries") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

# ==============================================================================
# 3. PROPORZIONE NON-ADULTI PER PERIODO
# ==============================================================================

fig_pct_nonadult <- df %>%
  filter(!is.na(macro_periodo) & !is.na(pct_nonadult)) %>%
  ggplot(aes(x = macro_periodo, y = pct_nonadult)) +
  geom_boxplot(fill = COL_MAIN, alpha = 0.5, outlier.shape = 21) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 2, color = COL_MAIN) +
  labs(title = "Proportion of Non-adults by Period",
       x = "Period", y = "% Non-adults") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

# ==============================================================================
# 4. DIMENSIONE CAMPIONE PER PERIODO
# ==============================================================================

fig_sample_periodo <- df %>%
  filter(!is.na(macro_periodo) & !is.na(n_tot)) %>%
  ggplot(aes(x = macro_periodo, y = n_tot)) +
  geom_boxplot(fill = COL_MAIN, alpha = 0.5, outlier.shape = 21) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 2, color = COL_MAIN) +
  scale_y_log10(labels = comma) +
  labs(title = "Sample Size by Historical Period",
       x = "Period", y = "Total population (log)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

# ==============================================================================
# 5. DISTRIBUZIONE GEOGRAFICA
# ==============================================================================

geo_long <- df %>%
  mutate(entry_id = row_number()) %>%
  separate_rows(Paese, sep = ",") %>%
  mutate(Paese = str_trim(Paese),
         Paese = recode(Paese, "UK" = "England"))

geo_count <- geo_long %>% count(Paese, name = "n_entries") %>% arrange(desc(n_entries))

fig_geo_bar <- ggplot(geo_count, aes(x = n_entries, y = fct_reorder(Paese, n_entries))) +
  geom_col(fill = COL_MAIN, width = 0.7) +
  geom_text(aes(label = n_entries), hjust = -0.2, size = 4) +
  labs(title = "Entries per Country (Chronological DB)",
       x = "N entries", y = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_pub()

# ==============================================================================
# 6. MAPPA GEO-CRONOLOGICA
# ==============================================================================

world_sf <- ne_countries(scale = "medium", returnclass = "sf")

geo_period <- geo_long %>%
  filter(!is.na(macro_periodo)) %>%
  count(Paese, macro_periodo, name = "n_entries")

geo_count_map <- geo_count %>%
  mutate(name_long = case_when(
    Paese == "England" ~ "United Kingdom",
    Paese == "Czech Republic" ~ "Czechia",
    TRUE ~ Paese
  ))

geo_centroids <- world_sf %>%
  filter(name_long %in% geo_count_map$name_long) %>%
  {suppressMessages(st_point_on_surface(.))} %>%
  mutate(lon = st_coordinates(.)[,1], lat = st_coordinates(.)[,2]) %>%
  as.data.frame() %>%
  select(name_long, lon, lat)

geo_period_map <- geo_period %>%
  mutate(name_long = case_when(
    Paese == "England" ~ "United Kingdom",
    Paese == "Czech Republic" ~ "Czechia",
    TRUE ~ Paese
  )) %>%
  left_join(geo_centroids, by = "name_long") %>%
  filter(!is.na(lon))

if (nrow(geo_period_map) > 0) {
  bbox <- st_as_sfc(st_bbox(c(xmin = -13, ymin = 34, xmax = 42, ymax = 70), crs = 4326))
  europe_crop <- suppressMessages(
    st_intersection(world_sf %>% filter(continent == "Europe"), bbox)
  )

  fig_geo_period <- ggplot() +
    geom_sf(data = europe_crop, fill = "#f9f9f9", color = "grey60") +
    geom_point(data = geo_period_map,
               aes(x = lon, y = lat, size = n_entries, fill = macro_periodo),
               shape = 21, alpha = 0.7, stroke = 0.5) +
    scale_size_area(max_size = 12, name = "N entries") +
    scale_fill_brewer(palette = "Set1", name = "Period") +
    coord_sf(expand = FALSE) +
    labs(title = "Geographic & Chronological Distribution", x = NULL, y = NULL) +
    theme_pub() +
    theme(axis.text = element_blank(), axis.ticks = element_blank())

  print(fig_geo_period)
}

# ==============================================================================
# 7. STAMPA
# ==============================================================================

print(fig_periodo)
print(fig_pct_nonadult)
print(fig_sample_periodo)
print(fig_geo_bar)

message("\n--- Script 04 completato ---")
