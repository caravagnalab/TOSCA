# Plot Prior vs Posterior - all parameters
get_prior_distribution_type = function(par){
  prior_distributions = data.frame(
    'parameter'= c("t_eca","t_driver","t_mrca", "mrca", "omega", "mu_driver","s"),
    'prior_distribution' = c("uniform", "uniform", "uniform", "beta", "gamma", "gamma","beta")
  )

  prior_distributions %>% dplyr::filter(parameter == par) %>% dplyr::pull(prior_distribution)

}

eplot = function (){
  ggplot2::ggplot(data = data.frame(x = 0, y = 0, label = "X"),
                  ggplot2::aes(x = x, y = y, label = label)) + my_ggplot_theme() +
    ggplot2::theme(panel.border = ggplot2::element_rect(colour = "black",
                                                        fill = NA, linetype = "dashed"), panel.background = ggplot2::element_rect(fill = "gainsboro"),
                   axis.title = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(), axis.line = ggplot2::element_blank()
                   )
}

# MAP (maximum a posteriori) for a numeric sample: the value at the peak of
# its kernel density estimate. Used by plot_timing_MAP() to annotate each
# ridge with its actual point estimate, since a density's shape alone
# doesn't tell you which x it peaks at.
compute_map_date = function(values) {
  values = as.numeric(values)
  d = stats::density(values, n = 2048)
  as.Date(d$x[which.max(d$y)], origin = "1970-01-01")
}

my_ggplot_theme = function (cex = 1)
{
  ggplot2::theme_light(base_size = 10 * cex) +
    ggplot2::theme(legend.position = "bottom",
                   legend.key.size = ggplot2::unit(0.3 * cex, "cm"),
                   panel.background = ggplot2::element_rect(fill = "white"))
}

# Shared theme for the MCMC/bayesplot-based diagnostics plots (trace, pairs,
# rhat, ESS, autocorrelation, energy): the base theme with panel border,
# minor grid and facet strip background removed.
my_diagnostics_theme = function (cex = 1)
{
 my_ggplot_theme(cex = cex) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank()
    )
}

convert_timing_names = function(timing_estimates){
  cna_times = colnames(timing_estimates)[grepl("t_cna", colnames(timing_estimates))]
  new_names = sapply(cna_times, function(c){
    if (grepl("\\[", c)) new_name = paste0("Copy Number (", strsplit(strsplit(c, "\\[")[[1]][2], "\\]")[[1]], ")") else new_name = "CNA"
    new_name
  })
  # Define mapping
  name_map <- c(
    t_eca = "Early Common Ancestor (ECA)",
    t_mrca = "Most Recent Common Ancestor (MRCA)",
    t_mrca_primary = "MRCA first sample",
    #"t_cna[1]" = "CNA 1",
    t_dormancy_end = "Dormancy end",
    t_driver = "Driver",
    new_names
  )

  # Apply
  colnames(timing_estimates) <- name_map[colnames(timing_estimates)]
  timing_estimates
}

# Fixed, name-keyed colors for timing categories: every category always maps
# to the same color regardless of which other categories happen to be
# present in a given call. Previously colors were assigned by encounter
# order (1st unique category -> palette color 1, etc.), so plot_timing()
# and plot_timing_MAP() could (and did) assign different colors to the same
# category, since plot_timing_MAP() includes "Dormancy end" as an extra
# category which shifted every later color by one position.
TIMING_CATEGORY_COLORS = c(
  "Early Common Ancestor (ECA)"        = "#E64B35FF",
  "MRCA first sample"                  = "#4DBBD5FF",
  "Most Recent Common Ancestor (MRCA)" = "#00A087FF",
  "Driver"                             = "#3C5488FF",
  "Dormancy end"                       = "#8491B4FF"
)
CNA_COLOR_POOL = c("#3C5488FF", "#F39B7FFF", "#91D1C2FF")

assign_timing_category_colors = function(category_names) {
  colors = character(length(category_names))
  names(colors) = category_names
  cna_idx = 0
  for (nm in category_names) {
    if (nm %in% names(TIMING_CATEGORY_COLORS)) {
      colors[nm] = TIMING_CATEGORY_COLORS[[nm]]
    } else if (grepl("^Copy Number", nm)) {
      cna_idx = cna_idx + 1
      colors[nm] = CNA_COLOR_POOL[((cna_idx - 1) %% length(CNA_COLOR_POOL)) + 1]
    } else {
      colors[nm] = "grey50"
    }
  }
  colors
}

# Therapy names are free text (drug names), so they can't be pre-enumerated
# like the timing categories above. Sorting alphabetically before assigning
# colors keeps them stable across calls on the same patient (the therapy
# name set doesn't change between plot_timing() and plot_timing_MAP()),
# while drawing from a separate palette family than the timing categories
# so the two never collide.
assign_therapy_colors = function(therapy_names) {
  u = sort(unique(therapy_names))
  pool = ggsci::pal_jco()(10)
  cols = pool[((seq_along(u) - 1) %% length(pool)) + 1]
  names(cols) = u
  cols[therapy_names]
}

# Common data preparation shared by plot_timing and plot_timing_MAP: fetches
# the inferred timing/therapy data, assigns a shared color palette to timing
# variables and therapies, and (when the model includes dormancy) computes
# the dormancy start/end dates. drop_dormancy_end drops the t_dormancy_end
# timing variable from the returned timing_estimates (kept as a separate
# background rectangle instead of a plotted category) - plot_timing_MAP
# keeps it as its own category instead, so passes FALSE.
# Returns a list with timing_estimates, endpoints, therapies, times_colors,
# clinical_colors, dormancy_start, dormancy_end (last two NULL outside
# dormancy models).
prepare_timing_plot_data = function(x, drop_dormancy_end = TRUE){
  estimates = get_inferred_parameters(x)

  endpoints = x$Input$Samples
  if (nrow(endpoints) > 2) endpoints = (endpoints %>% dplyr::arrange(as.Date(Date)))[2:3, ]
  endpoints = endpoints %>% dplyr::mutate(Date = as.Date(Date))

  therapies = x$Input$Therapies

  timing_estimates = estimates %>% dplyr::select(dplyr::starts_with('t_'))

  dormancy_start = NULL
  dormancy_end = NULL
  if (x$Fit$model_info$dormancy) {
    # convert_date_real() returns a formatted date string, not a Date
    dormancy_start = as.Date( convert_date_real(date = get_start_therapy(x, class = "Chemotherapy inducing dormancy"), x = x))
    dormancy_end = as.Date( convert_date_real(date = timing_estimates %>% dplyr::pull(t_dormancy_end) %>% mean(), x = x))

    drop_cols = c("t_mrca_tr", colnames(timing_estimates)[grepl("t_cna_tr", colnames(timing_estimates))])
    if (drop_dormancy_end) drop_cols = c("t_dormancy_end", drop_cols)
    timing_estimates = timing_estimates %>% dplyr::select(!dplyr::all_of(drop_cols))
  }

  timing_estimates = timing_estimates %>%
    apply(2,   convert_date_real, x = x) %>%
    dplyr::as_tibble()

  timing_estimates = convert_timing_names(timing_estimates)

  for (i in seq_len(ncol(timing_estimates))) {
    timing_estimates[[i]] = as.Date(timing_estimates[[i]])
  }

  timing_estimates = timing_estimates %>% reshape2::melt() %>% dplyr::as_tibble()

  times = timing_estimates$variable %>% unique() %>% as.character()
  therapy_names = therapies$Name %>% unique()
  times_colors = assign_timing_category_colors(times)
  clinical_colors = assign_therapy_colors(therapy_names)
  times_colors_df = data.frame("variable" = names(times_colors), "color" = times_colors)
  timing_estimates = dplyr::left_join(timing_estimates, times_colors_df, by = "variable")

  list(
    timing_estimates = timing_estimates,
    endpoints = endpoints,
    therapies = therapies,
    times_colors = times_colors,
    clinical_colors = clinical_colors,
    dormancy_start = dormancy_start,
    dormancy_end = dormancy_end
  )
}

# plot_timing needs one legend covering both the timing-variable colors and
# the therapy colors, which live on different aesthetics (fill for the
# histogram/rects, implicit color for therapy segments). This adds an
# invisible zero-alpha point layer plus a matching discrete scale/guide so
# those colors show up together in one legend.
dummy_guide = function(
    labels = NULL,
    ...,
    title = NULL,
    key   = ggplot2::draw_key_point,
    guide_args = list(),
    min_value_time
) {
  aesthetics <- list(...)
  n <- max(lengths(aesthetics), 0)
  labels <- labels %||% seq_len(n)

  aesthetics$alpha <- aesthetics$alpha %||% rep(1, n)

  guide_args$override.aes <- guide_args$override.aes %||% aesthetics
  guide <- do.call(ggplot2::guide_legend, guide_args)

  ggplot2::update_geom_defaults("point", list(dummy = "x"))

  dummy_geom <- ggplot2::geom_point(
    data = data.frame(
      x = rep(min_value_time, n),
      y = rep(Inf, n),
      dummy = factor(labels, levels = labels)   # preserve order!
    ),
    ggplot2::aes(x, y, dummy = dummy),
    alpha = 0,
    key_glyph = key
  )

  fills <- aesthetics$fill

  dummy_scale <- ggplot2::discrete_scale(
    "dummy", "dummy_scale",
    palette = function(x) {
      stats::setNames(fills, labels)[x]
    },
    name = title,
    guide = guide
  )

  list(dummy_geom, dummy_scale)
}
