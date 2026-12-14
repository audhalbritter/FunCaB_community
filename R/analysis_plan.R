# data analysis plan
analysis_plan <- list(

  ## PART 1: Effect of removed fg on standing biomass

  # functional group richness
  tar_target(
    name = fg_richness_analysis,
    command = {
      # prepare data
      dat <- standing_biomass_22 |>
        # sum biomass by fg_removed and remaining
        group_by(siteID, blockID, plotID, fg_removed, fg_remaining, fg_richness, fg_status, temperature_level, precipitation_level, temperature_scaled, precipitation_scaled) |>
        tidylog::summarise(standing_biomass = sum(biomass), .groups = "drop")

      # compare full vs 2-way model
      results <- compare_full_vs_2way_glmmTMB(
        data = dat,
        response = "standing_biomass",
        predictor = "fg_richness"
      )
    }
  ),

  # tidy richness model results
  tar_target(
    name = fg_richness_tidy,
    command = clean_model_terms(tidy_model(fg_richness_analysis$model_2way))
  ),


# Effect of factorial functional group removal on total standing biomass
tar_target(
  name = mod_total_comp,
  command = glmmTMB(
    total_biomass ~
      (G_treat + F_treat + B_treat)^2 +
      temperature_scaled * precipitation_scaled +
      (G_treat + F_treat + B_treat):(temperature_scaled + precipitation_scaled) +
      (1 | siteID/blockID),
    family = Gamma(link = "log"),
    data = standing_biomass_22_wide
  )
),

tar_target(
  name = total_comp_model_results,
  command = broom.mixed::tidy(
    mod_total_comp,
    effects = "fixed",
    conf.int = TRUE
    ) |>
      clean_comp_model_terms() |>
      mutate(
        estimate = round(estimate, 3),
        std.error = round(std.error, 3),
        statistic = round(statistic, 3),
        conf.low = round(conf.low, 3),
        conf.high = round(conf.high, 3),
        p.value = round(p.value, 3)
      ) |>
      select(-effect, -component)
),

tar_target(
  name = total_comp_emm_mean_climate,
  command = emmeans(
    mod_total_comp,
    ~ G_treat * F_treat * B_treat,
    type = "response",
    at = list(
      temperature_scaled = 1.05,
      precipitation_scaled = 2.21
    )
  )
),

tar_target(
  name = total_comp_contrasts_mean_climate,
  command = contrast(
    total_comp_emm_mean_climate,
    method = "trt.vs.ctrl",
    ref = 1,
    adjust = "holm"
  )
),

tar_target(
  name = total_comp_contrasts_mean_climate_table,
  command = {
    contrast_levels <- c(
      "Graminoids",
      "Forbs",
      "Bryophytes",
      "Graminoids + Forbs",
      "Graminoids + Bryophytes",
      "Forbs + Bryophytes",
      "Graminoids + Forbs + Bryophytes"
    )

    contrasts_df <- summary(total_comp_contrasts_mean_climate, infer = c(TRUE, TRUE)) |>
      tibble() |>
      mutate(
        contrast = clean_comp_contrast_labels(contrast),
        contrast = factor(contrast, levels = contrast_levels),
        ratio = round(ratio, 2),
        SE = round(SE, 2),
        asymp.LCL = round(asymp.LCL, 2),
        asymp.UCL = round(asymp.UCL, 2),
        z.ratio = round(z.ratio, 2),
        p_numeric = p.value,
        p.value = format.pval(p.value, digits = 3, eps = 0.001)
      ) |>
      arrange(contrast)

    contrasts_df |>
      select(contrast, ratio, SE, asymp.LCL, asymp.UCL, z.ratio, p.value) |>
      gt() |>
      cols_label(
        contrast = "Functional group removal (vs none)",
        ratio = "Biomass ratio",
        SE = "SE",
        asymp.LCL = "Lower 95% CI",
        asymp.UCL = "Upper 95% CI",
        z.ratio = "z",
        p.value = md("*p*-value")
      ) |>
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_body(rows = contrasts_df$p_numeric < 0.05)
      )
  }
),

###
# PART 2: Single group effects

  # ------------------------------------------------------------
  # Analysis data: B retained and present
  # ------------------------------------------------------------
  tar_target(
    name = B_comp_dat,
    command = standing_biomass_22_cover_15 |>
      filter(B_treat == 0, B > 0)
  ),

  # ------------------------------------------------------------
  # Full bryophyte compensation model
  # ------------------------------------------------------------
  tar_target(
    name = mod_B_comp,
    command = glmmTMB(
      B ~
        G_treat * F_treat * temperature_scaled +
        G_treat * F_treat * precipitation_scaled +
        temperature_scaled:precipitation_scaled +
        (1 | siteID/blockID),
      family = Gamma(link = "log"),
      data = B_comp_dat
    )
  ),

  # ------------------------------------------------------------
  # Full-model coefficient table
  # ------------------------------------------------------------
  tar_target(
    name = B_comp_model_results,
    command = broom.mixed::tidy(
      mod_B_comp,
      effects = "fixed",
      conf.int = TRUE
    ) |>
      clean_comp_model_terms() |>
      mutate(
        estimate = round(estimate, 3),
        std.error = round(std.error, 3),
        statistic = round(statistic, 3),
        conf.low = round(conf.low, 3),
        conf.high = round(conf.high, 3),
        p.value = round(p.value, 3)
      ) |>
      select(-effect, -component)
  ),

  tar_target(
    name = B_comp_model_results_table,
    command = {
      results_df <- B_comp_model_results |>
        mutate(p.value = format.pval(p.value, digits = 3, eps = 0.001))

      results_df |>
        gt() |>
        cols_label(
          term = "Model term",
          estimate = "Estimate",
          std.error = "SE",
          conf.low = "Lower 95% CI",
          conf.high = "Upper 95% CI",
          p.value = md("*p*-value")
        ) |>
        tab_style(
          style = cell_text(weight = "bold"),
          locations = cells_body(rows = B_comp_model_results$p.value < 0.05)
        ) |>
        tab_style(
          style = cell_text(style = "italic"),
          locations = cells_body(
            rows = B_comp_model_results$p.value >= 0.05 &
              B_comp_model_results$p.value <= 0.07
          )
        )
    }
  ),

  # ------------------------------------------------------------
  # DHARMa diagnostics
  # ------------------------------------------------------------
  tar_target(
    name = B_comp_dharma,
    command = {
      set.seed(123)
      simulateResiduals(
        fittedModel = mod_B_comp,
        n = 1000
      )
    }
  ),

  # This target returns the diagnostic plot
  tar_target(
    name = B_comp_dharma_plot,
    command = plot(B_comp_dharma)
  ),


  # ------------------------------------------------------------
  # Temperature-dependent contrasts
  # Precipitation held at its mean
  # ------------------------------------------------------------
  tar_target(
    name = B_comp_emm_temperature,
    command = emmeans(
      mod_B_comp,
      ~ G_treat * F_treat | temperature_scaled,
      at = list(
        temperature_scaled = c(0.78, 1.05, 1.27),
        precipitation_scaled = 2.21
      )
    ) |>
      # transform back to the response unit scale
      regrid(transform = "response")
  ),

  tar_target(
    name = B_comp_contrasts_temperature,
    command = {
      primary_comparisons <- list(
           "G removal vs control (F remains)"  = c(-1,  1,  0,  0),
           "F removal vs control (G remains)"  = c(-1,  0,  1,  0),
           "GF removal vs control"        = c(-1,  0,  0,  1)
        )

      factorial_comparisons <- list(
        "GF removal vs F removal" = c( 0,  0, -1,  1),
        "GF removal vs G removal" = c( 0, -1,  0,  1),
        "(GF removal - F removal) - (G removal - control)" = c( 1, -1, -1,  1)
        )

      primary_contrast <- contrast(
      B_comp_emm_temperature,
      method = primary_comparisons,
      by = "temperature_scaled",
      adjust = "holm") |>
      summary(
        type = "response",
        infer = c(TRUE, TRUE)
      ) |>
      tibble()

      factorial_contrast <- contrast(
        B_comp_emm_temperature,
        method = factorial_comparisons,
        by = "temperature_scaled",
        adjust = "holm") |>
        summary(
          type = "response",
          infer = c(TRUE, TRUE)
        ) |>
        tibble()

      full_join(primary_contrast, factorial_contrast) |>
        arrange(temperature_scaled) |>
        mutate(category = case_when(
          contrast %in% c("G removal vs control (F remains)", "F removal vs control (G remains)", "GF removal vs control") ~ "Primary contrasts",
          TRUE ~ "Factorial contrasts"
        ))

      }
  ),

  tar_target(
    name = B_comp_contrasts_temperature_results,
    command =
      B_comp_contrasts_temperature |>
      select(contrast, temperature_scaled, estimate, SE, asymp.LCL, asymp.UCL, z.ratio, p.value) |>
      mutate(
        estimate = round(estimate, 3),
        SE = round(SE, 3),
        asymp.LCL = round(asymp.LCL, 3),
        asymp.UCL = round(asymp.UCL, 3),
        z.ratio = round(z.ratio, 3),
        p.value = round(p.value, 3)
      ) |>
      gt() |>
     cols_label(
       contrast = "Functional group removal (vs none)",
       estimate = "Estimate",
       temperature_scaled = "Temperature",
       SE = "SE",
       asymp.LCL = "Lower 95% CI",
       asymp.UCL = "Upper 95% CI",
       z.ratio = "z",
       p.value = md("*p*-value")
     ) |>
     tab_style(
       style = cell_text(weight = "bold"),
       locations = cells_body(rows = p.value < 0.05)
     )

  ),



  # ------------------------------------------------------------
  # Precipitation-dependent contrasts
  # Temperature held at its mean
  # ------------------------------------------------------------
  tar_target(
    name = B_comp_emm_precipitation,
    command = emmeans(
      mod_B_comp,
      ~ G_treat * F_treat | precipitation_scaled,
      at = list(
        precipitation_scaled = c(1.15, 1.5, 2.56, 3.65), # these are the mean precipitation values for each precipitation level: would we rather use a min or max?
        temperature_scaled = 1.05
      )
    ) |>
      # transform back to the response unit scale
      regrid(transform = "response")
  ),

  tar_target(
    name = B_comp_contrasts_precipitation,
    command = {
      primary_comparisons <- list(
        "G removal vs control (F remains)"  = c(-1,  1,  0,  0),
        "F removal vs control (G remains)"  = c(-1,  0,  1,  0),
        "GF removal vs control"        = c(-1,  0,  0,  1)
      )

      factorial_comparisons <- list(
        "GF removal vs F removal" = c( 0,  0, -1,  1),
        "GF removal vs G removal" = c( 0, -1,  0,  1),
        "(GF removal - F removal) - (G removal - control)" = c( 1, -1, -1,  1)
      )

      primary_contrast <- contrast(
        B_comp_emm_precipitation,
        method = primary_comparisons,
        by = "precipitation_scaled",
        adjust = "holm") |>
        summary(
          type = "response",
          infer = c(TRUE, TRUE)
        ) |>
        tibble()

      factorial_contrast <- contrast(
        B_comp_emm_precipitation,
        method = factorial_comparisons,
        by = "precipitation_scaled",
        adjust = "holm") |>
        summary(
          type = "response",
          infer = c(TRUE, TRUE)
        ) |>
        tibble()

      full_join(primary_contrast, factorial_contrast) |>
        arrange(precipitation_scaled) |>
        mutate(category = case_when(
          contrast %in% c("G removal vs control (F remains)", "F removal vs control (G remains)", "GF removal vs control") ~ "Primary contrasts",
          TRUE ~ "Factorial contrasts"
        ))

    }
  ),

  tar_target(
    name = B_comp_contrasts_precipitation_results,
    command =
      B_comp_contrasts_precipitation |>
      select(contrast, precipitation_scaled, estimate, SE, asymp.LCL, asymp.UCL, z.ratio, p.value) |>
      mutate(
        estimate = round(estimate, 3),
        SE = round(SE, 3),
        asymp.LCL = round(asymp.LCL, 3),
        asymp.UCL = round(asymp.UCL, 3),
        z.ratio = round(z.ratio, 3),
        p.value = round(p.value, 3)
      ) |>
      gt() |>
      cols_label(
        contrast = "Functional group removal (vs none)",
        estimate = "Estimate",
        precipitation_scaled = "Precipitation",
        SE = "SE",
        asymp.LCL = "Lower 95% CI",
        asymp.UCL = "Upper 95% CI",
        z.ratio = "z",
        p.value = md("*p*-value")
      ) |>
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_body(rows = p.value < 0.05)
      )
  ),



# ============================================================
# F FUNCTIONAL-GROUP COMPENSATION MODEL
# F retained; effects of G and B removal
# ============================================================

tar_target(
  F_comp_dat,
  standing_biomass_22_cover_15 |>
    filter(F_treat == 0, F > 0)

),

tar_target(
  name = mod_F_comp,
  command = glmmTMB(
    F ~
      G_treat * B_treat * temperature_scaled +
      G_treat * B_treat * precipitation_scaled +
      temperature_scaled:precipitation_scaled +
      (1 | siteID/blockID),
    family = Gamma(link = "log"),
    data = F_comp_dat
  )

),

# ------------------------------------------------------------
# Full-model coefficient table
# ------------------------------------------------------------
tar_target(
  name = F_comp_model_results,
  command = broom.mixed::tidy(
    mod_F_comp,
    effects = "fixed",
    conf.int = TRUE
  ) |>
    clean_comp_model_terms() |>
    mutate(
      estimate = round(estimate, 3),
      std.error = round(std.error, 3),
      statistic = round(statistic, 3),
      conf.low = round(conf.low, 3),
      conf.high = round(conf.high, 3),
      p.value = round(p.value, 3)
    ) |>
    select(-effect, -component)

),

tar_target(
  name = F_comp_model_results_table,
  command = {
    results_df <- F_comp_model_results |>
      mutate(p.value = format.pval(p.value, digits = 3, eps = 0.001))

    results_df |>
      gt() |>
      cols_label(
        term = "Model term",
        estimate = "Estimate",
        std.error = "SE",
        conf.low = "Lower 95% CI",
        conf.high = "Upper 95% CI",
        p.value = md("*p*-value")
      ) |>
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_body(rows = F_comp_model_results$p.value < 0.05)
      ) |>
      tab_style(
        style = cell_text(style = "italic"),
        locations = cells_body(
          rows = F_comp_model_results$p.value >= 0.05 &
            F_comp_model_results$p.value <= 0.07
        )
      )
  }

),

# ------------------------------------------------------------
# DHARMa diagnostics
tar_target(
  name = F_comp_dharma,
  command = {
    set.seed(123)
    DHARMa::simulateResiduals(
      fittedModel = mod_F_comp,
      n = 1000
    )
  }

),

tar_target(
  name = F_comp_dharma_plot,
  command = plot(F_comp_dharma)

),


# ------------------------------------------------------------
# Temperature-dependent contrasts
# Precipitation held at its mean
# ------------------------------------------------------------
tar_target(
  name = F_comp_emm_temperature,
  command = emmeans::emmeans(
    mod_F_comp,
    ~ G_treat * B_treat | temperature_scaled,
    at = list(
      temperature_scaled = c(0.78, 1.05, 1.27),
      precipitation_scaled = 2.21
    )
  ) |>
    # transform back to the response unit scale
    regrid(transform = "response")

),

tar_target(
  name = F_comp_contrasts_temperature,
  command = {
    primary_comparisons <- list(
      "G removal vs control (B remains)"  = c(-1,  1,  0,  0),
      "B removal vs control (G remains)"  = c(-1,  0,  1,  0),
      "GB removal vs control"        = c(-1,  0,  0,  1)
    )

    factorial_comparisons <- list(
      "GB removal vs B removal" = c( 0,  0, -1,  1),
      "GB removal vs G removal" = c( 0, -1,  0,  1),
      "(GB removal - B removal) - (G removal - control)" = c( 1, -1, -1,  1)
    )

    primary_contrast <- contrast(
      F_comp_emm_temperature,
      method = primary_comparisons,
      by = "temperature_scaled",
      adjust = "holm") |>
      summary(
        type = "response",
        infer = c(TRUE, TRUE)
      ) |>
      tibble()

    factorial_contrast <- contrast(
      F_comp_emm_temperature,
      method = factorial_comparisons,
      by = "temperature_scaled",
      adjust = "holm") |>
      summary(
        type = "response",
        infer = c(TRUE, TRUE)
      ) |>
      tibble()

    full_join(primary_contrast, factorial_contrast) |>
      arrange(temperature_scaled) |>
      mutate(category = case_when(
        contrast %in% c("G removal vs control (B remains)", "B removal vs control (G remains)", "GB removal vs control") ~ "Primary contrasts",
        TRUE ~ "Factorial contrasts"
      ))

  }
),

  tar_target(
    name = F_comp_contrasts_temperature_results,
    command =
      F_comp_contrasts_temperature |>
      select(contrast, temperature_scaled, estimate, SE, asymp.LCL, asymp.UCL, z.ratio, p.value) |>
      mutate(
        estimate = round(estimate, 3),
        SE = round(SE, 3),
        asymp.LCL = round(asymp.LCL, 3),
        asymp.UCL = round(asymp.UCL, 3),
        z.ratio = round(z.ratio, 3),
        p.value = round(p.value, 3)
      ) |>
      gt() |>
      cols_label(
        contrast = "Functional group removal (vs none)",
        estimate = "Estimate",
        temperature_scaled = "Temperature",
        SE = "SE",
        asymp.LCL = "Lower 95% CI",
        asymp.UCL = "Upper 95% CI",
        z.ratio = "z",
        p.value = md("*p*-value")
      ) |>
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_body(rows = p.value < 0.05)
      )
  ),



# Precipitation-dependent contrasts; temperature fixed at mean
tar_target(
  name = F_comp_emm_precipitation,
  command = emmeans::emmeans(
    mod_F_comp,
    ~ G_treat * B_treat | precipitation_scaled,
    at = list(
      precipitation_scaled = c(1.15, 1.5, 2.56, 3.65),
      temperature_scaled = 1.05
    )
  ) |>
    # transform back to the response unit scale
    regrid(transform = "response")

),

tar_target(
  name = F_comp_contrasts_precipitation,
  command =  {
    primary_comparisons <- list(
      "G removal vs control (B remains)"  = c(-1,  1,  0,  0),
      "B removal vs control (G remains)"  = c(-1,  0,  1,  0),
      "GB removal vs control"        = c(-1,  0,  0,  1)
    )

    factorial_comparisons <- list(
      "GB removal vs B removal" = c( 0,  0, -1,  1),
      "GB removal vs G removal" = c( 0, -1,  0,  1),
      "(GB removal - B removal) - (G removal - control)" = c( 1, -1, -1,  1)
    )

    primary_contrast <- contrast(
      F_comp_emm_precipitation,
      method = primary_comparisons,
      by = "precipitation_scaled",
      adjust = "holm") |>
      summary(
        type = "response",
        infer = c(TRUE, TRUE)
      ) |>
      tibble()

    factorial_contrast <- contrast(
      F_comp_emm_precipitation,
      method = factorial_comparisons,
      by = "precipitation_scaled",
      adjust = "holm") |>
      summary(
        type = "response",
        infer = c(TRUE, TRUE)
      ) |>
      tibble()

    full_join(primary_contrast, factorial_contrast) |>
      arrange(precipitation_scaled) |>
      mutate(category = case_when(
        contrast %in% c("G removal vs control (B remains)", "B removal vs control (G remains)", "GB removal vs control") ~ "Primary contrasts",
        TRUE ~ "Factorial contrasts"
      ))

  }

),
  tar_target(
    name = F_comp_contrasts_precipitation_results,
    command =
      F_comp_contrasts_precipitation |>
      select(contrast, precipitation_scaled, estimate, SE, asymp.LCL, asymp.UCL, z.ratio, p.value) |>
      mutate(
        estimate = round(estimate, 3),
        SE = round(SE, 3),
        asymp.LCL = round(asymp.LCL, 3),
        asymp.UCL = round(asymp.UCL, 3),
        z.ratio = round(z.ratio, 3),
        p.value = round(p.value, 3)
      ) |>
      gt() |>
      cols_label(
        contrast = "Functional group removal (vs none)",
        estimate = "Estimate",
        precipitation_scaled = "Precipitation",
        SE = "SE",
        asymp.LCL = "Lower 95% CI",
        asymp.UCL = "Upper 95% CI",
        z.ratio = "z",
        p.value = md("*p*-value")
      ) |>
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_body(rows = p.value < 0.05)
      )
  ),




# ============================================================
# G FUNCTIONAL-GROUP COMPENSATION MODEL
# G retained; effects of F and B removal
# ============================================================

tar_target(
  G_comp_dat,
  standing_biomass_22_cover_15 |>
    filter(G_treat == 0, G > 0)

),

tar_target(
  name = mod_G_comp,
  command = glmmTMB(
    G ~
      F_treat * B_treat * temperature_scaled +
      F_treat * B_treat * precipitation_scaled +
      temperature_scaled:precipitation_scaled +
      (1 | siteID/blockID),
    family = Gamma(link = "log"),
    data = G_comp_dat
  )

),

# ------------------------------------------------------------
# Full-model coefficient table

tar_target(
  name = G_comp_model_results,
  command = broom.mixed::tidy(
    mod_G_comp,
    effects = "fixed",
    conf.int = TRUE
  ) |>
    clean_comp_model_terms() |>
    mutate(
      estimate = round(estimate, 3),
      std.error = round(std.error, 3),
      statistic = round(statistic, 3),
      conf.low = round(conf.low, 3),
      conf.high = round(conf.high, 3),
      p.value = round(p.value, 3)
    ) |>
    select(-effect, -component)

),

tar_target(
  name = G_comp_model_results_table,
  command = {
    results_df <- G_comp_model_results |>
      mutate(p.value = format.pval(p.value, digits = 3, eps = 0.001))

    results_df |>
      gt() |>
      cols_label(
        term = "Model term",
        estimate = "Estimate",
        std.error = "SE",
        conf.low = "Lower 95% CI",
        conf.high = "Upper 95% CI",
        p.value = md("*p*-value")
      ) |>
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_body(rows = G_comp_model_results$p.value < 0.05)
      ) |>
      tab_style(
        style = cell_text(style = "italic"),
        locations = cells_body(
          rows = G_comp_model_results$p.value >= 0.05 &
            G_comp_model_results$p.value <= 0.07
        )
      )
  }

),

# ------------------------------------------------------------
# DHARMa diagnostics

tar_target(
  name = G_comp_dharma,
  command = {
    set.seed(123)
    DHARMa::simulateResiduals(
      fittedModel = mod_G_comp,
      n = 1000
    )
  }

),

tar_target(
  name = G_comp_dharma_plot,
  command = plot(G_comp_dharma)

),


# Temperature-dependent contrasts; precipitation fixed at mean
tar_target(
  name = G_comp_emm_temperature,
  command = emmeans::emmeans(
    mod_G_comp,
    ~ F_treat * B_treat | temperature_scaled,
    at = list(
      temperature_scaled = c(0.78, 1.05, 1.27),
      precipitation_scaled = 2.21
    )
  ) |>
    # transform back to the response unit scale
    regrid(transform = "response")

),

tar_target(
  name = G_comp_contrasts_temperature,
  command = {
    primary_comparisons <- list(
      "F removal vs control (B remains)"  = c(-1,  1,  0,  0),
      "B removal vs control (F remains)"  = c(-1,  0,  1,  0),
      "FB removal vs control"        = c(-1,  0,  0,  1)
    )

    factorial_comparisons <- list(
      "FB removal vs B removal" = c( 0,  0, -1,  1),
      "FB removal vs F removal" = c( 0, -1,  0,  1),
      "(FB removal - B removal) - (F removal - control)" = c( 1, -1, -1,  1)
    )

    primary_contrast <- contrast(
      G_comp_emm_temperature,
      method = primary_comparisons,
      by = "temperature_scaled",
      adjust = "holm") |>
      summary(
        type = "response",
        infer = c(TRUE, TRUE)
      ) |>
      tibble()

    factorial_contrast <- contrast(
      G_comp_emm_temperature,
      method = factorial_comparisons,
      by = "temperature_scaled",
      adjust = "holm") |>
      summary(
        type = "response",
        infer = c(TRUE, TRUE)
      ) |>
      tibble()

    full_join(primary_contrast, factorial_contrast) |>
      arrange(temperature_scaled) |>
      mutate(category = case_when(
        contrast %in% c("F removal vs control (B remains)", "B removal vs control (F remains)", "FB removal vs control") ~ "Primary contrasts",
        TRUE ~ "Factorial contrasts"
      ))

  }

),

  tar_target(
    name = G_comp_contrasts_temperature_results,
    command =
      G_comp_contrasts_temperature |>
      select(contrast, temperature_scaled, estimate, SE, asymp.LCL, asymp.UCL, z.ratio, p.value) |>
      mutate(
        estimate = round(estimate, 3),
        SE = round(SE, 3),
        asymp.LCL = round(asymp.LCL, 3),
        asymp.UCL = round(asymp.UCL, 3),
        z.ratio = round(z.ratio, 3),
        p.value = round(p.value, 3)
      ) |>
      gt() |>
      cols_label(
        contrast = "Functional group removal (vs none)",
        estimate = "Estimate",
        temperature_scaled = "Temperature",
        SE = "SE",
        asymp.LCL = "Lower 95% CI",
        asymp.UCL = "Upper 95% CI",
        z.ratio = "z",
        p.value = md("*p*-value")
      ) |>
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_body(rows = p.value < 0.05)
      )
  ),




# Precipitation-dependent contrasts; temperature fixed at mean
tar_target(
  name = G_comp_emm_precipitation,
  command = emmeans::emmeans(
    mod_G_comp,
    ~ F_treat * B_treat | precipitation_scaled,
    at = list(
      precipitation_scaled = c(1.15, 1.5, 2.56, 3.65),
      temperature_scaled = 1.05
    )
  ) |>
    # transform back to the response unit scale
    regrid(transform = "response")

),

tar_target(
  name = G_comp_contrasts_precipitation,
  command = {
    primary_comparisons <- list(
      "F removal vs control (B remains)"  = c(-1,  1,  0,  0),
      "B removal vs control (F remains)"  = c(-1,  0,  1,  0),
      "FB removal vs control"        = c(-1,  0,  0,  1)
    )

    factorial_comparisons <- list(
      "FB removal vs B removal" = c( 0,  0, -1,  1),
      "FB removal vs F removal" = c( 0, -1,  0,  1),
      "(FB removal - B removal) - (F removal - control)" = c( 1, -1, -1,  1)
    )

    primary_contrast <- contrast(
      G_comp_emm_precipitation,
      method = primary_comparisons,
      by = "precipitation_scaled",
      adjust = "holm") |>
      summary(
        type = "response",
        infer = c(TRUE, TRUE)
      ) |>
      tibble()

    factorial_contrast <- contrast(
      G_comp_emm_precipitation,
      method = factorial_comparisons,
      by = "precipitation_scaled",
      adjust = "holm") |>
      summary(
        type = "response",
        infer = c(TRUE, TRUE)
      ) |>
      tibble()

    full_join(primary_contrast, factorial_contrast) |>
      arrange(precipitation_scaled) |>
      mutate(category = case_when(
        contrast %in% c("F removal vs control (B remains)", "B removal vs control (F remains)", "FB removal vs control") ~ "Primary contrasts",
        TRUE ~ "Factorial contrasts"
      ))

  }
),

  tar_target(
    name = G_comp_contrasts_precipitation_results,
    command =
      G_comp_contrasts_precipitation |>
      select(contrast, precipitation_scaled, estimate, SE, asymp.LCL, asymp.UCL, z.ratio, p.value) |>
      mutate(
        estimate = round(estimate, 3),
        SE = round(SE, 3),
        asymp.LCL = round(asymp.LCL, 3),
        asymp.UCL = round(asymp.UCL, 3),
        z.ratio = round(z.ratio, 3),
        p.value = round(p.value, 3)
      ) |>
      gt() |>
      cols_label(
        contrast = "Functional group removal (vs none)",
        estimate = "Estimate",
        precipitation_scaled = "Precipitation",
        SE = "SE",
        asymp.LCL = "Lower 95% CI",
        asymp.UCL = "Upper 95% CI",
        z.ratio = "z",
        p.value = md("*p*-value")
      ) |>
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_body(rows = p.value < 0.05)
      )
  ),


# ------------------------------------------------------------
## root biomass

  tar_target(
    name = root_biomass_model,
    command = glmmTMB(
      root_biomass ~
        fg_removed*temperature_scaled +
        fg_removed*precipitation_scaled +
        (1 | siteID/blockID),
      family = Gamma(link = "log"),
      data = root_analysis
    )

  ),

# Full-model coefficient table

tar_target(
  name = root_biomass_model_results,
  command = broom.mixed::tidy(
    root_biomass_model,
    effects = "fixed",
    conf.int = TRUE
  ) |>
    clean_comp_model_terms() |>
    mutate(
      estimate = round(estimate, 3),
      std.error = round(std.error, 3),
      statistic = round(statistic, 3),
      conf.low = round(conf.low, 3),
      conf.high = round(conf.high, 3),
      p.value = round(p.value, 3)
    ) |>
    select(-effect, -component)

),

tar_target(
  name = root_biomass_model_results_table,
  command = {
    results_df <- root_biomass_model_results |>
      mutate(p.value = format.pval(p.value, digits = 3, eps = 0.001))

    results_df |>
      gt() |>
      cols_label(
        term = "Model term",
        estimate = "Estimate",
        std.error = "SE",
        conf.low = "Lower 95% CI",
        conf.high = "Upper 95% CI",
        p.value = md("*p*-value")
      ) |>
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_body(rows = root_biomass_model_results$p.value < 0.05)
      ) |>
      tab_style(
        style = cell_text(style = "italic"),
        locations = cells_body(
          rows = root_biomass_model_results$p.value >= 0.05 &
            root_biomass_model_results$p.value <= 0.07
        )
      )
  }

),


# DHARMa diagnostics

tar_target(
  name = root_biomass_dharma,
  command = {
    set.seed(123)
    DHARMa::simulateResiduals(
      fittedModel = mod_G_comp,
      n = 1000
    )
  }

),

tar_target(
  name = root_biomass_dharma_plot,
  command = plot(root_biomass_dharma)

),

# ------------------------------------------------------------
# Root dry matter content

  tar_target(
    name = rdmc_model,
    command =
      {
        root_analysiszero <- root_analysis |>
          filter(root_dry_matter_content >=0)

      glmmTMB(
      root_dry_matter_content ~
        fg_removed*temperature_scaled +
        fg_removed*precipitation_scaled +
        (1 | siteID/blockID),
      family = Gamma(link = "log"),
      data = root_analysiszero
    )}

  ),

# Full-model coefficient table

tar_target(
  name = rdmc_model_results,
  command = broom.mixed::tidy(
    rdmc_model,
    effects = "fixed",
    conf.int = TRUE
  ) |>
    clean_comp_model_terms() |>
    mutate(
      estimate = round(estimate, 3),
      std.error = round(std.error, 3),
      statistic = round(statistic, 3),
      conf.low = round(conf.low, 3),
      conf.high = round(conf.high, 3),
      p.value = round(p.value, 3)
    ) |>
    select(-effect, -component)

),

tar_target(
  name = rdmc_model_results_table,
  command = {
    results_df <- rdmc_model_results |>
      mutate(p.value = format.pval(p.value, digits = 3, eps = 0.001))

    results_df |>
      gt() |>
      cols_label(
        term = "Model term",
        estimate = "Estimate",
        std.error = "SE",
        conf.low = "Lower 95% CI",
        conf.high = "Upper 95% CI",
        p.value = md("*p*-value")
      ) |>
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_body(rows = rdmc_model_results$p.value < 0.05)
      ) |>
      tab_style(
        style = cell_text(style = "italic"),
        locations = cells_body(
          rows = rdmc_model_results$p.value >= 0.05 &
            rdmc_model_results$p.value <= 0.07
        )
      )
  }

),

# DHARMa diagnostics

tar_target(
  name = rdmc_dharma,
  command = {
    set.seed(123)
    DHARMa::simulateResiduals(
      fittedModel = rdmc_model,
      n = 1000
    )
  }

),

tar_target(
  name = rdmc_dharma_plot,
  command = plot(rdmc_dharma)

),


### Is this stuff still needed?


    # Create a long dataset for each focal functional group present in fg_remaining
  tar_target(
    name = standing_biomass_by_focal_fg,
    command = {
      fgs <- c("G" = "graminoids", "F" = "forbs", "B" = "bryophytes")
      purrr::map_dfr(names(fgs), function(fg_code) {
        standing_biomass_22 %>%
          filter(str_detect(fg_remaining, fg_code)) %>%
          mutate(focal_fg = fgs[[fg_code]]) %>%
          group_by(siteID, blockID, plotID, fg_removed, fg_remaining, fg_richness, fg_status, temperature_level, precipitation_level, temperature_scaled, precipitation_scaled, focal_fg) %>%
          summarise(standing_biomass = sum(biomass), .groups = "drop")
      })
    }
  ),

  # functional group richness by focal group (graminoids, forbs, bryophytes)
  tar_target(
    name = fg_richness_focal_analysis,
    command = {
      split_data <- split(standing_biomass_by_focal_fg, standing_biomass_by_focal_fg$focal_fg)
      purrr::imap(split_data, function(dat, fg) {
        compare_full_vs_2way_glmmTMB(
          data = dat,
          response = "standing_biomass",
          predictor = "fg_richness"
        )
      })
    }
  ),

  tar_target(
    name = fg_richness_focal_tidy,
    command = {
      purrr::imap_dfr(fg_richness_focal_analysis, function(res, fg) {
        clean_model_terms(tidy_model(res$model_2way)) %>%
          dplyr::mutate(focal_fg = fg)
      })
    }
  )

)
