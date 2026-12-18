library(tidyverse)
library(vegan)
PHYTO_FILE <- "data/lake_environmental_data/phytoplankton/caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv"
CALDOR_START <- as.Date("2021-08-14")
SIMPER_RECOVERY_END <- c(Surface="2022-03-08",Deep="2022-04-06")
clean_ltp <- read_csv(PHYTO_FILE, show_col_types = FALSE) %>%
  transmute(
    station_id = as.character(station_id),
    event_id = as.character(event_id),
    date = as.Date(date),
    depth_m = as.numeric(depth_num),
    taxon = str_squish(as.character(taxon)),
    abundance = replace_na(as.numeric(abundance), 0),
    biovolume = replace_na(as.numeric(biovolume), 0) * 1e6
  ) %>%
  filter(
    station_id == "LTP", !is.na(date), !is.na(taxon), taxon != "",
    !is.na(depth_m), year(date) >= 2005L, year(date) <= 2025L
  )

add_site_label <- function(dat, site_label) {
  dat %>%
    mutate(site = site_label,
           depth_raw = as.character(depth_m),
           depth_num = parse_number(as.character(depth_m))) %>%
    select(site, date, taxon, abundance, biovolume, depth_raw, depth_num)
}

add_depth_bin <- function(dat) {
  dat %>%
    mutate(depth_bin = case_when(
      site == "LTP"  & depth_num >= 0  & depth_num <= 40  ~ "Surface",
      site == "LTP"  & depth_num >= 60 & depth_num <= 105 ~ "Deep",
      site == "MLTP" & depth_raw == "0-100"              ~ "Surface",
      site == "MLTP" & depth_raw == "150-450"            ~ "Deep",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(depth_bin))
}

ltp_site  <- add_site_label(clean_ltp,  "LTP")

build_simper_table <- function(comm, top_n = 8L) {
  map_dfr(split(comm, comm$line_group), function(grp_comm) {
    group_name <- unique(grp_comm$line_group)
    meta <- grp_comm %>% select(site, depth_bin, date, line_group)
    taxa <- setdiff(names(grp_comm), names(meta))
    M <- grp_comm %>% select(all_of(taxa)) %>% as.matrix()
    keep_taxa <- colSums(M, na.rm = TRUE) > 0
    M <- M[, keep_taxa, drop = FALSE]
    if (ncol(M) == 0) return(tibble())

    depth_name <- unique(meta$depth_bin)
    post_end <- as.Date(unname(SIMPER_RECOVERY_END[depth_name]))
    post_dates <- meta$date[meta$date >= CALDOR_START & meta$date <= post_end]
    if (length(post_dates) < 2) return(tibble())

    post_months <- sort(unique(month(post_dates)))
    sample_status <- meta %>%
      mutate(comparison_group = case_when(
        date < CALDOR_START & month(date) %in% post_months ~ "Month-matched pre-fire",
        date >= CALDOR_START & date <= post_end ~ "Post-fire through recovery",
        TRUE ~ NA_character_
      )) %>%
      filter(!is.na(comparison_group))

    idx <- match(sample_status$date, meta$date)
    ok <- !is.na(idx)
    sample_status <- sample_status[ok, , drop = FALSE]
    idx <- idx[ok]
    group_fac <- factor(sample_status$comparison_group,
                        levels = c("Month-matched pre-fire", "Post-fire through recovery"))
    counts <- table(group_fac)
    if (length(counts) < 2 || any(counts < 2)) return(tibble())

    H <- decostand(M, method = "hellinger")[idx, , drop = FALSE]
    set.seed(42)
    sim <- vegan::simper(H, group_fac, permutations = 999)
    if (length(sim) == 0) return(tibble())
    sim_df <- as.data.frame(sim[[1]])
    if (nrow(sim_df) == 0) return(tibble())

    taxa_out <- rownames(sim_df)
    pre_matrix <- H[group_fac == "Month-matched pre-fire", , drop = FALSE]
    pre_mean <- colMeans(pre_matrix)
    pre_sd <- apply(pre_matrix, 2, sd, na.rm = TRUE)
    post_matrix <- H[group_fac == "Post-fire through recovery", , drop = FALSE]
    post_mean <- colMeans(post_matrix)
    post_sd <- apply(post_matrix, 2, sd, na.rm = TRUE)
    total_average <- sum(sim_df$average, na.rm = TRUE)

    tibble(
      site = unique(meta$site),
      depth_bin = unique(meta$depth_bin),
      line_group = group_name,
      taxon = taxa_out,
      taxon_label = lo_abbreviate_taxon(taxa_out),
      average_contribution = sim_df$average,
      contribution_pct = 100 * sim_df$average / total_average,
      simper_p = sim_df$p,
      prefire_mean = unname(pre_mean[taxa_out]),
      prefire_sd = unname(pre_sd[taxa_out]),
      postfire_mean = unname(post_mean[taxa_out]),
      postfire_sd = unname(post_sd[taxa_out]),
      higher_in = if_else(postfire_mean >= prefire_mean,
                          "Higher post-fire", "Higher pre-fire"),
      n_prefire = unname(counts["Month-matched pre-fire"]),
      n_postfire = unname(counts["Post-fire through recovery"]),
      postfire_start = min(post_dates),
      postfire_end = max(post_dates),
      postfire_duration_months = ceiling(as.numeric(max(post_dates) - CALDOR_START) / 30.4375),
      matched_months = paste(month.abb[post_months], collapse = ", ")
    ) %>%
      arrange(desc(average_contribution)) %>%
      mutate(rank = row_number(),
             cumulative_pct = cumsum(contribution_pct)) %>%
      slice_head(n = top_n)
  })
}
comm <- ltp_site %>%
    add_depth_bin() %>%
    group_by(site, depth_bin, date, taxon) %>%
    summarise(val = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = taxon, values_from = val, values_fill = 0) %>%
    arrange(depth_bin, date) %>%
    mutate(line_group = paste(site, depth_bin, sep = " | "))
simper <- build_simper_table(comm)
