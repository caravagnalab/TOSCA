# In-vitro cell-colony models ("CellColonies")
#
# Experimental design: a single cell is isolated at t = 0 and grown in either
# a control medium (e.g. DMSO, "C") or a mutagenic medium (e.g. ganciclovir,
# "G") until the first sample (S1). A single cell picked at S1 founds a new
# culture, grown in either medium until the second sample (S2). This gives
# four scenarios: CC, GG, CG, GC (medium before S1, medium after S1).
#
# Input conventions (see also inst/examples/example_CellColonies.R):
#   * Samples: three rows - the single-cell isolation (time origin), the first
#     and the second sample. All times are expressed in DAYS from isolation.
#   * Therapies: the exposure to the mutagenic medium, Class "Mutagenic"
#     (none for CC). The scenario is read off these periods.
#   * Mutations: Types "clock-like primary", "clock-like relapse" and, when
#     the mutagenic medium is used, "<drug> primary" / "<drug> relapse"
#     (e.g. "GCV primary"), counting the private clonal mutations of each
#     sample attributed to the medium signature.
#   * Three variants of each scenario, chosen by fit():
#       ""         (default)                omega inferred, mu_clock fixed
#       "mu"       fixed_growth_rate = TRUE  omega fixed ("omega" or derived
#                                            from N_min / N_max), mu_clock
#                                            inferred
#       "mu_omega" infer_mu = TRUE           both inferred, and the ECA is
#                                            pinned at the isolation (t_eca = 0)
#   * Parameters: phi_clock, N_min / N_max (Index = second sample), plus
#     mu_clock (variant "") or mu_clock_alpha / mu_clock_beta (variants "mu"
#     and "mu_omega"; by default mean "mu_clock", shape 2), optionally
#     omega_alpha / omega_beta (per day) and, for scenarios with the mutagenic
#     medium, phi_gcv and rho_gcv_alpha / rho_gcv_beta (gamma prior on
#     rho_gcv = mu_gcv / mu_clock).
#   * The "mu_omega" variant needs N_min / N_max for BOTH samples: with both
#     rates free the mutation counts only see their product omega * mu_clock,
#     so omega is identified by the two population-size penalties.

COLONY_MODELS = c(
  "CC" = "CC_CellColonies.stan",
  "GG" = "GG_CellColonies.stan",
  "CG" = "CG_CellColonies.stan",
  "GC" = "GC_CellColonies.stan"
)

# TRUE once fit(model_name = "CellColonies") has set the time origin.
is_colony_model = function(x){
  !is.null(x$Input$Time_origin)
}

get_colony_samples = function(x){
  s = x$Input$Samples %>% dplyr::arrange(as.Date(Date))
  if (nrow(s) != 3) stop(
    "The CellColonies model needs three entries in 'samples': the single-cell isolation ",
    "(time origin), the first sample and the second sample.", call. = FALSE)
  s %>% dplyr::mutate(Date = as.character(Date))
}

get_colony_time_origin = function(x){
  get_colony_samples(x)$Date[1]
}

# Name of the mutagenic medium (NULL when only the control medium is used)
get_colony_drug = function(x){
  if (is.null(x$Input$Therapies)) return(NULL)
  drugs = x$Input$Therapies %>% dplyr::filter(Class == "Mutagenic") %>% dplyr::pull(Name) %>% unique()
  if (length(drugs) > 1) stop(
    "The CellColonies model supports a single mutagenic medium, found: ",
    paste(drugs, collapse = ", "), call. = FALSE)
  if (length(drugs) == 0) NULL else drugs
}

#' Scenario of a cell-colony experiment
#'
#' The medium before and after the first sample is read off the "Mutagenic"
#' therapies: "C" (control) when no mutagenic exposure overlaps the period,
#' "G" otherwise.
#'
#' @param x TOSCA obj
#'
#' @return one of "CC", "GG", "CG", "GC"
#' @export
get_colony_scenario = function(x){
  s = get_colony_samples(x)
  s1 = as.Date(s$Date[2])
  drug = get_colony_drug(x)
  if (is.null(drug)) return("CC")
  th = x$Input$Therapies %>% dplyr::filter(Name == drug)
  before = any(as.Date(th$Start) < s1)
  after = any(as.Date(th$End) > s1)
  paste0(if (before) "G" else "C", if (after) "G" else "C")
}

# Suffix of the stan file for a given combination of fit() flags:
#   ""         omega inferred, mu_clock given as data
#   "mu"       omega given as data, mu_clock inferred
#   "mu_omega" both inferred (and t_eca pinned at 0)
# fixed_growth_rate wins over infer_mu: fixing omega already implies inferring
# mu_clock, which is exactly the "mu" variant.
# A fifth variant, "single_mu_omega", keeps the free rates and the ECA pinned at
# 0, but models only the mutations private to the clone sequenced at the second
# sample, on the single branch t_eca -> t_mrca.
colony_variant = function(fixed_growth_rate = FALSE, infer_mu = FALSE, single_branch = FALSE){
  v = if (isTRUE(fixed_growth_rate)) "mu" else if (isTRUE(infer_mu)) "mu_omega" else ""
  if (isTRUE(single_branch)){
    if (v != "mu_omega") stop(
      "single_branch = TRUE is only available together with infer_mu = TRUE ",
      "and fixed_growth_rate = FALSE", call. = FALSE)
    v = "single_mu_omega"
  }
  v
}

# Variant a fitted (or being-fitted) object uses. Falls back on
# Fixed_growth_rate so that objects fitted before "mu_omega" existed still work.
get_colony_variant = function(x){
  v = x$Input$Colony_variant
  if (!is.null(v)) return(v)
  if (isTRUE(x$Input$Fixed_growth_rate)) "mu" else ""
}

# TRUE when the colony model is fitted with fixed omega and inferred mu_clock
is_colony_fixed_growth = function(x){
  is_colony_model(x) && get_colony_variant(x) == "mu"
}

# TRUE when only the mutations private to the second sample's clone are modelled
is_colony_single_branch = function(x){
  is_colony_model(x) && get_colony_variant(x) == "single_mu_omega"
}

# Fixed division rate (per day): parameter "omega" if given, otherwise the
# growth from a single cell at S1 to sqrt(N_min * N_max) cells at S2
get_colony_fixed_omega = function(x){
  omega = x$Input$Parameters %>% dplyr::filter(Name == "omega") %>% dplyr::pull(Value) %>% as.double()
  if (length(omega) == 1) return(omega)
  s = get_colony_samples(x)
  n = get_N(x, "min")[2] * get_N(x, "max")[2]
  days = as.numeric(as.Date(s$Date[3]) - as.Date(s$Date[2]))
  log(sqrt(n)) / days
}

# Default gamma prior on mu_clock when fitting with fixed omega:
# mean = "mu_clock" (if given), shape 2 (CV ~ 0.7)
get_colony_mu_clock_prior = function(x){
  mu = x$Input$Parameters %>% dplyr::filter(Name == "mu_clock") %>% dplyr::pull(Value) %>% as.double()
  if (length(mu) != 1) return(list("alpha" = numeric(0), "beta" = numeric(0)))
  list("alpha" = 2, "beta" = 2 / mu)
}

get_colony_growth_rate_prior = function(x){
  # Mean: growth from a single cell at S1 to sqrt(N_min * N_max) cells at S2
  s = get_colony_samples(x)
  n = get_N(x, "min")[2] * get_N(x, "max")[2]
  if (is.na(n)) stop("N_min and N_max of the second sample are required by the CellColonies model", call. = FALSE)
  days = as.numeric(as.Date(s$Date[3]) - as.Date(s$Date[2]))
  E = log(sqrt(n)) / days
  list("alpha" = 4, "beta" = 4 / E)   # gamma prior with mean E, CV 0.5
}

get_inference_data_colonies = function(x){

  scenario = get_colony_scenario(x)
  drug = get_colony_drug(x)

  required = function(value, what){
    if (length(value) != 1 || is.na(value)) stop("CellColonies model: missing or duplicated ", what, call. = FALSE)
    value
  }

  variant = get_colony_variant(x)

  data = list()
  if (variant == "single_mu_omega"){
    # single branch: only the mutations private to the clone sequenced at S2.
    # The private mutations of the first sample are deliberately not used.
    data[['m_clock']] = required(get_mutation(x, type = "clock-like relapse"),
                                 "mutations of Type 'clock-like relapse'")
    if (scenario != "CC")
      data[['m_gcv']] = required(get_mutation(x, type = paste(drug, "relapse")),
                                 paste0("mutations of Type '", drug, " relapse'"))
  } else {
    data[['m_clock_primary']] = required(get_mutation(x, type = "clock-like primary"), "mutations of Type 'clock-like primary'")
    data[['m_clock_relapse']] = required(get_mutation(x, type = "clock-like relapse"), "mutations of Type 'clock-like relapse'")
    if (scenario %in% c("GG", "GC"))
      data[['m_gcv_primary']] = required(get_mutation(x, type = paste(drug, "primary")),
                                         paste0("mutations of Type '", drug, " primary'"))
    if (scenario != "CC")
      data[['m_gcv_relapse']] = required(get_mutation(x, type = paste(drug, "relapse")),
                                         paste0("mutations of Type '", drug, " relapse'"))
  }

  data[['l_diploid']] = required(get_length(x), "diploid genome length (Karyotype '1:1')")
  mu_prior_msg = "prior on mu_clock: give 'mu_clock_alpha' and 'mu_clock_beta', or 'mu_clock' as prior mean"
  if (variant == "mu"){
    data[['omega']] = required(get_colony_fixed_omega(x), "parameter 'omega' (or N_min / N_max)")
    data[['mu_clock_alpha']] = required(get_parameter(x, "mu_clock_alpha"), mu_prior_msg)
    data[['mu_clock_beta']] = required(get_parameter(x, "mu_clock_beta"), "parameter 'mu_clock_beta'")
  } else if (variant %in% c("mu_omega", "single_mu_omega")){
    data[['omega_alpha']] = required(get_parameter(x, "omega_alpha"), "parameter 'omega_alpha'")
    data[['omega_beta']] = required(get_parameter(x, "omega_beta"), "parameter 'omega_beta'")
    data[['mu_clock_alpha']] = required(get_parameter(x, "mu_clock_alpha"), mu_prior_msg)
    data[['mu_clock_beta']] = required(get_parameter(x, "mu_clock_beta"), "parameter 'mu_clock_beta'")
  } else {
    data[['mu_clock']] = required(get_mutation_rate(x, type = "clock"), "parameter 'mu_clock'")
    data[['omega_alpha']] = get_parameter(x, "omega_alpha")
    data[['omega_beta']] = get_parameter(x, "omega_beta")
  }

  data[['Sample_1']] = get_sample(x, sample = 1)
  data[['Sample_2']] = get_sample(x, sample = 2)

  if (variant %in% c("mu_omega", "single_mu_omega")){
    # both rates free: omega is identified by the penalties at S1 and at S2.
    # In "single_mu_omega" the S1 one is the whole colony grown from the founding
    # cell, in "mu_omega" it is the clone descending from t_mrca_primary; for a
    # bulk sample these are the same counted number.
    data[['N_min_S1']] = required(get_N(x, which = "min")[1], "parameter 'N_min' of the first sample")
    data[['N_max_S1']] = required(get_N(x, which = "max")[1], "parameter 'N_max' of the first sample")
    data[['N_min_S2']] = required(get_N(x, which = "min")[2], "parameter 'N_min' of the second sample")
    data[['N_max_S2']] = required(get_N(x, which = "max")[2], "parameter 'N_max' of the second sample")
  } else {
    data[['N_min']] = required(get_N(x, which = "min")[2], "parameter 'N_min' of the second sample")
    data[['N_max']] = required(get_N(x, which = "max")[2], "parameter 'N_max' of the second sample")
  }

  # Where to look for the medium change, in the single-branch C>G / G>C models.
  # Default: inside the branch, which is the only region the counts speak about.
  if (variant == "single_mu_omega" && scenario %in% c("CG", "GC")){
    default_to = function(name, fallback){
      v = get_parameter(x, name)
      if (length(v) == 1 && !is.na(v)) v else fallback
    }
    data[['switch_in_branch']] = as.integer(default_to("switch_in_branch", 1))
    data[['t_switch_min']] = default_to("t_switch_min", 0)
    data[['t_switch_max']] = default_to("t_switch_max", data[['Sample_2']])
  }

  data[['phi_clock']] = required(get_phi(x, "clock"), "parameter 'phi_clock'")

  if (scenario != "CC"){
    data[['rho_gcv_alpha']] = get_parameter(x, "rho_gcv_alpha")
    data[['rho_gcv_beta']] = get_parameter(x, "rho_gcv_beta")
    data[['phi_gcv']] = required(get_parameter(x, "phi_gcv"), "parameter 'phi_gcv'")
  }

  data
}

# ---- Names and colours used in the colony plots ----

# In chronological order: the names define the order of the timing panels, and
# only the ones present in the posterior are used, so the same vector serves
# the two-branch models (t_mrca_primary, t_seed, t_mrca_relapse) and the
# single-branch ones (t_switch, t_mrca).
get_colony_timing_labels = function(x){
  s = get_colony_samples(x)
  c(
    "t_eca" = "ECA",
    "t_mrca_primary" = paste0("MRCA ", s$Name[2]),
    "t_seed" = "Seeding (medium switch)",
    "t_switch" = "Medium switch",
    "t_mrca" = paste0("MRCA ", s$Name[3]),
    "t_mrca_relapse" = paste0("MRCA ", s$Name[3])
  )
}

COLONY_TIMING_COLORS = c(
  "t_eca" = "#E64B35FF",
  "t_mrca_primary" = "#4DBBD5FF",
  "t_seed" = "#F0A030FF",
  "t_switch" = "#F0A030FF",
  "t_mrca" = "#00A087FF",
  "t_mrca_relapse" = "#00A087FF"
)

COLONY_MEDIUM_COLORS = c("control" = "#2F5D9E", "mutagenic" = "#C0392B")

# Medium per phase, as a data.frame with Start/End in days and the colour
get_colony_media = function(x, control_name = "DMSO"){
  scenario = get_colony_scenario(x)
  drug = get_colony_drug(x)
  s1 = get_sample(x, 1)
  s2 = get_sample(x, 2)
  phase = strsplit(scenario, "")[[1]]
  data.frame(
    Start = c(0, s1),
    End = c(s1, s2),
    Medium = ifelse(phase == "G", drug %||% "Mutagenic", control_name),
    color = ifelse(phase == "G", COLONY_MEDIUM_COLORS[["mutagenic"]], COLONY_MEDIUM_COLORS[["control"]])
  )
}

# Posterior draws of the timing variables in days from isolation (long format)
get_colony_timing_draws = function(x){
  labels = get_colony_timing_labels(x)
  posterior = get_inferred_parameters(x)
  vars = intersect(names(labels), colnames(posterior))
  dplyr::bind_rows(lapply(vars, function(v){
    data.frame(variable = v, label = labels[[v]], value = as.numeric(posterior[[v]]),
               color = COLONY_TIMING_COLORS[[v]])
  })) %>% dplyr::mutate(label = factor(label, levels = labels[vars]))
}

colony_title = function(x, control_name = "DMSO"){
  media = get_colony_media(x, control_name = control_name)
  paste0(x$Input$Sample_name, " - scenario ", get_colony_scenario(x), ": ",
         media$Medium[1], " -> ", media$Medium[2])
}

# ---- Plots ----

plot_timing_colonies = function(x, control_name = "DMSO"){

  draws = get_colony_timing_draws(x)
  media = get_colony_media(x, control_name = control_name)
  samples = get_colony_samples(x)
  endpoints = data.frame(Date = c(0, get_sample(x, 1), get_sample(x, 2)), Name = samples$Name)

  hist_only = ggplot2::ggplot(draws, ggplot2::aes(value, y = ggplot2::after_stat(density), group = label)) +
    ggplot2::geom_histogram(bins = 150)
  ymax = max(ggplot2::ggplot_build(hist_only)$data[[1]]$y)

  times_colors = stats::setNames(COLONY_TIMING_COLORS[unique(as.character(draws$variable))],
                                 levels(draws$label)[levels(draws$label) %in% draws$label])
  media_colors = stats::setNames(media$color, media$Medium)
  media_colors = media_colors[!duplicated(names(media_colors))]

  ggplot2::ggplot() +
    ggplot2::geom_rect(data = media, ggplot2::aes(xmin = Start, xmax = End, fill = color),
                       ymin = 0, ymax = Inf, alpha = .15, colour = "white") +
    ggplot2::geom_histogram(data = draws,
                            ggplot2::aes(value, y = ggplot2::after_stat(density), fill = color, group = label),
                            bins = 150, position = "identity", colour = "white", linewidth = .12, alpha = .9) +
    ggplot2::geom_vline(xintercept = endpoints$Date, linetype = "dashed", colour = "grey40", linewidth = .3) +
    ggplot2::geom_point(data = endpoints, ggplot2::aes(x = Date, y = 0), size = 3) +
    ggrepel::geom_label_repel(
      data = endpoints, ggplot2::aes(x = Date, y = 0, label = Name),
      nudge_y = ymax * 1.18, direction = "x", segment.color = "grey40", segment.linetype = "22",
      min.segment.length = 0, size = 3, seed = 1, box.padding = .3) +
    ggplot2::geom_hline(yintercept = 0) +
    ggplot2::scale_fill_identity() +
    dummy_guide(labels = c(names(times_colors), names(media_colors)),
                fill = c(unname(times_colors), unname(media_colors)),
                alpha = c(rep(1, length(times_colors)), rep(.2, length(media_colors))),
                colour = NA, title = NULL, key = ggplot2::draw_key_polygon,
                min_value_time = 0) +
    ggplot2::scale_x_continuous(breaks = scales::breaks_pretty(n = 10)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, .35))) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = paste0("Days from ", samples$Name[1]), y = "Posterior density",
                  title = colony_title(x, control_name)) +
    my_ggplot_theme() +
    ggplot2::theme(legend.position = "bottom",
                   panel.grid = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank(),
                   axis.line.y = ggplot2::element_blank())
}

plot_timing_MAP_colonies = function(x, control_name = "DMSO"){

  draws = get_colony_timing_draws(x)
  media = get_colony_media(x, control_name = control_name)
  samples = get_colony_samples(x)
  endpoints = data.frame(Date = c(0, get_sample(x, 1), get_sample(x, 2)), Name = samples$Name)

  stats_df = draws %>% dplyr::group_by(label, color) %>%
    dplyr::summarise(map = { d = stats::density(value, n = 2048); d$x[which.max(d$y)] },
                     q_low = stats::quantile(value, .05), q_high = stats::quantile(value, .95),
                     .groups = "drop")
  # earliest event on top
  draws$label = factor(draws$label, levels = rev(levels(draws$label)))
  stats_df$label = factor(stats_df$label, levels = levels(draws$label))
  media_fill = stats::setNames(media$color, media$Medium)
  media_fill = media_fill[!duplicated(names(media_fill))]

  # one violin layer per event, so that the fill scale stays free for the media
  violins = lapply(levels(draws$label), function(l){
    d = draws %>% dplyr::filter(label == l)
    see::geom_violinhalf(data = d, ggplot2::aes(x = label, y = value),
                         fill = d$color[1], colour = "black", scale = "width")
  })

  ggplot2::ggplot() +
    ggplot2::geom_rect(data = media, ggplot2::aes(ymin = Start, ymax = End, fill = Medium),
                       xmin = -Inf, xmax = Inf, alpha = .12) +
    ggplot2::scale_fill_manual(name = "Medium", values = media_fill) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::geom_hline(yintercept = endpoints$Date, linetype = "dashed", colour = "grey40", linewidth = .3) +
    violins +
    ggplot2::geom_linerange(data = stats_df, ggplot2::aes(x = label, ymin = q_low, ymax = q_high),
                            linewidth = .6) +
    ggplot2::geom_point(data = stats_df, ggplot2::aes(x = label, y = map, shape = "MAP (90% CI)"), size = 2.2) +
    ggplot2::scale_shape_manual(name = NULL, values = c("MAP (90% CI)" = 16)) +
    ggplot2::annotate("text", x = Inf, y = endpoints$Date, label = endpoints$Name,
                      vjust = -.4, hjust = .5, size = 3.2) +
    ggplot2::scale_y_continuous(breaks = scales::breaks_pretty(n = 10)) +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::labs(x = NULL, y = paste0("Days from ", samples$Name[1]),
                  title = colony_title(x, control_name)) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank(),
                   axis.line.x = ggplot2::element_line(),
                   legend.position = "bottom",
                   plot.title = ggplot2::element_text(margin = ggplot2::margin(b = 18)),
                   text = ggplot2::element_text(size = 12))
}

# Joint posterior predictive checks, as plot_ppc() does for the other models:
# each panel is the 2D posterior predictive distribution of two mutation
# groups, with the observed pair on top. Pairs: clock vs medium signature of
# the same sample when both exist, otherwise clock primary vs clock relapse.
# Pairs of mutation groups to show jointly. The single-branch models only have
# m_clock (and m_gcv), so they give one pair, or none at all in C>C -- there
# plot_ppc_colonies falls back on the 1-D check.
get_colony_ppc_pairs = function(vars){
  pairs = list()
  if ("m_gcv" %in% vars) return(list(c("m_clock", "m_gcv")))
  if ("m_clock" %in% vars) return(list())
  if ("m_gcv_primary" %in% vars) pairs[[length(pairs) + 1]] = c("m_clock_primary", "m_gcv_primary")
  if ("m_gcv_relapse" %in% vars) pairs[[length(pairs) + 1]] = c("m_clock_relapse", "m_gcv_relapse")
  if (!("m_gcv_primary" %in% vars)) pairs = c(list(c("m_clock_primary", "m_clock_relapse")), pairs)
  pairs
}

plot_ppc_colonies = function(x){
  observed = get_inference_data(x, model = "CellColonies")
  vars = names(observed)[startsWith(names(observed), "m_")]
  pairs = get_colony_ppc_pairs(vars)
  plots = if (length(pairs) > 0){
    lapply(pairs, function(p){
      plot_ppc_single_mut(x, observed[[p[1]]], observed[[p[2]]],
                          paste0(p[1], "_rep"), paste0(p[2], "_rep"))
    })
  } else {
    # only one count to check (single-branch C>C): 1-D posterior predictive
    lapply(vars, function(v) plot_ppc_single_mut_1d(x, observed[[v]], paste0(v, "_rep")))
  }
  ggpubr::annotate_figure(
    ggpubr::ggarrange(plotlist = plots, nrow = 1, ncol = length(plots)),
    top = ggpubr::text_grob("Posterior Predictive Checks", size = 12))
}
