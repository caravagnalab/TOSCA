#' Plot clinical timeline + posterior times with histogram
#'
#' @param x TOSCA obj
#' @param days_from optional reference date (string, "YYYY-mm-dd"); if given,
#'   the x-axis is expressed as days from this date instead of calendar dates.
#' @param event_name label for the reference date marker, used only when
#'   \code{days_from} is provided.
#' @param control_name "CellColonies" model only: name of the control medium (default "DMSO").
#'   For this model the x-axis is in days from the single-cell isolation and the
#'   background shows the medium of each phase.
#'
#' @return posterior distributions of the inferred timing variables on the clinical timeline
#' @export
#'
#' @examples
#' data("exampleFit")
#' plot_timing(exampleFit)
plot_timing = function(x, days_from = NULL, event_name = NULL, control_name = "DMSO")
{
  if (is_colony_model(x)) return(plot_timing_colonies(x, control_name = control_name))

  d = prepare_timing_plot_data(x, drop_dormancy_end = TRUE)
  timing_estimates = d$timing_estimates
  endpoints = d$endpoints
  therapies = d$therapies
  times_colors = d$times_colors
  clinical_colors = d$clinical_colors
  dormancy_start = d$dormancy_start
  dormancy_end = d$dormancy_end

  shifted = !is.null(days_from)
  if (shifted) {
    timing_estimates = timing_estimates %>% dplyr::mutate(value = value - as.Date(days_from))
    endpoints = endpoints %>% dplyr::mutate(Date = Date - as.Date(days_from))
    if (!is.null(dormancy_start)) {
      dormancy_start = dormancy_start - as.Date(days_from)
      dormancy_end = dormancy_end - as.Date(days_from)
    }
  }

  # 1. compute the histogram's y-range up front (used to position endpoint labels),
  # from a standalone minimal plot so it doesn't depend on layer order below.
  hist_only = ggplot2::ggplot() +
    ggplot2::geom_histogram(
      data = timing_estimates %>% dplyr::rename(Date = value),
      ggplot2::aes(Date, y = ..density..),
      inherit.aes = FALSE, bins = 150
    )
  ymax = max(ggplot2::ggplot_build(hist_only)$data[[1]]$y)
  # labels sit well above the tallest bar (not just a small fraction of it),
  # with headroom reserved above via scale_y_continuous(expand=...) below
  ylab_pos = ymax * 1.18

  posterior_plot = ggplot2::ggplot()

  if (!is.null(therapies)) {
    therapies = therapies %>%
      dplyr::mutate(Duration = as.Date(End) - as.Date(Start)) %>%
      dplyr::mutate(short = Duration < 30)
    new_col = data.frame(Name = names(clinical_colors), colors = clinical_colors)
    therapies = dplyr::left_join(therapies, new_col, by = "Name")
    therapies = therapies %>% dplyr::mutate(Start = as.Date(Start), End = as.Date(End))
    if (shifted) {
      therapies = therapies %>% dplyr::mutate(Start = Start - as.Date(days_from), End = End - as.Date(days_from))
    }

    # background layers first, so they render behind the histogram
    posterior_plot = posterior_plot +
      ggplot2::geom_rect(
        data = therapies %>% dplyr::filter(!short),
        ggplot2::aes(xmin = Start, xmax = End, fill = colors),
        ymin = 0, ymax = Inf, colour = "white", linewidth = 0.5, alpha = .5
      ) +
      ggplot2::geom_segment(
        data = therapies %>% dplyr::filter(short),
        ggplot2::aes(x = Start, xend = Start, y = 0, yend = Inf),
        color = therapies %>% dplyr::filter(short) %>% dplyr::pull(colors), alpha = 1
      ) +
      ggplot2::guides(color = "none")
  }

  if (x$Fit$model_info$dormancy) {
    dormancy_df = data.frame(Start = dormancy_start, End = dormancy_end)
    posterior_plot = posterior_plot +
      ggplot2::geom_rect(
        data = dormancy_df,
        ggplot2::aes(xmin = Start, xmax = End),
        ymin = 0, ymax = Inf, color = "white", fill = "#c0c0c0ff", alpha = .5
      )
  }

  posterior_plot = posterior_plot +
    ggplot2::geom_histogram(
      data = timing_estimates %>% dplyr::rename(Date = value),
      ggplot2::aes(Date, fill = color, y = ..density..),
      inherit.aes = FALSE, bins = 150, color = "white", linewidth = 0.12
    ) +
    ggplot2::geom_point(
      data = endpoints,
      ggplot2::aes(x = Date, y = 0),
      inherit.aes = FALSE, size = 3
    )

  # Combine sample-date endpoints and (if present) the days_from reference
  # point into ONE label layer below, so ggrepel can push them apart from
  # each other and draw its own leader line to wherever it ends up placing
  # each label (rather than a separately-drawn segment that could miss the
  # label once ggrepel moved it).
  label_df = endpoints %>% dplyr::transmute(Date = Date, Name = Name)
  if (shifted) {
    posterior_plot = posterior_plot +
      ggplot2::geom_point(
        data = data.frame(Date = 0),
        ggplot2::aes(x = Date, y = 0),
        inherit.aes = FALSE, size = 3, color = "black"
      )
    label_df = rbind(label_df, data.frame(Date = 0, Name = event_name))
  }

  posterior_plot = posterior_plot +
 my_ggplot_theme() +
    ggplot2::theme(legend.position = 'bottom',
                   axis.line.y = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank(),
                   plot.margin = ggplot2::unit(c(0.5, 1.5, 0.5, 1.5), "cm")) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::scale_fill_identity() +
    # reserve headroom above the tallest bar so labels never sit on top of it
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.35)))

  if (shifted) {
    posterior_plot = posterior_plot +
      ggplot2::scale_x_continuous(breaks = scales::breaks_pretty(n = 10))
  } else {
    posterior_plot = posterior_plot +
      ggplot2::scale_x_date(date_breaks = "6 months", date_labels = "%Y-%m")
  }

  if (!is.null(therapies)) {
    posterior_plot = posterior_plot +
 dummy_guide(
        labels = c(names(times_colors), names(clinical_colors)),
        fill   = c(times_colors, clinical_colors),
        colour = NA,
        title  = "Inferred times and treatments",
        key = ggplot2::draw_key_polygon,
        min_value_time = min(timing_estimates$value, na.rm = TRUE)
      )
  } else {
    posterior_plot = posterior_plot +
 dummy_guide(
        labels = names(times_colors),
        fill   = times_colors,
        colour = NA,
        title  = "Inferred times",
        key = ggplot2::draw_key_polygon,
        min_value_time = min(timing_estimates$value, na.rm = TRUE)
      )
  }

  # Anchor each label to the REAL point (Date, 0); nudge the initial guess
  # upward, then let ggrepel both separate colliding labels and draw its own
  # segment from the true point to wherever it ends up placing the label.
  posterior_plot = posterior_plot +
    ggrepel::geom_label_repel(
      data = label_df,
      ggplot2::aes(x = Date, y = 0, label = Name),
      nudge_y = ylab_pos,
      direction = "x",
      segment.color = "grey40",
      segment.linetype = "22",
      min.segment.length = 0,
      size = 3, seed = 1, box.padding = 0.3
    )

  posterior_plot + ggplot2::geom_hline(yintercept = 0, color = "black")
}

#' Plot clinical timeline + posterior times with MAP
#'
#' @param x TOSCA obj
#' @param control_name "CellColonies" model only: name of the control medium (default "DMSO").
#'
#' @return posterior distributions of the inferred timing variables on the clinical timeline (alternative visualisation)
#' @export
#'
#' @examples
#' data("exampleFit")
#' plot_timing_MAP(exampleFit)
plot_timing_MAP = function(x, control_name = "DMSO")
{
  if (is_colony_model(x)) return(plot_timing_MAP_colonies(x, control_name = control_name))

  d = prepare_timing_plot_data(x, drop_dormancy_end = FALSE)
  timing_estimates = d$timing_estimates
  endpoints = d$endpoints
  therapies = d$therapies
  times_colors = d$times_colors
  clinical_colors = d$clinical_colors
  dormancy_start = d$dormancy_start
  dormancy_end = d$dormancy_end

  # Compute medians (for ordering) and MAP (posterior density peak) per variable
  medians_df <- timing_estimates %>%
    dplyr::group_by(variable) %>%
    dplyr::summarise(median = median(value), map = compute_map_date(value), .groups = "drop")

  # Reorder factor levels of 'variable' by descending median (convert Date -> numeric)
  timing_estimates <- timing_estimates %>%
    dplyr::mutate(variable = factor(variable,
                             levels = medians_df$variable[order(-as.numeric(medians_df$median))]))

  # Also reorder medians_df to match
  medians_df <- medians_df %>%
    dplyr::mutate(variable = factor(variable,
                             levels = levels(timing_estimates$variable)))

  all_dates <- c(
    as.Date(therapies$Start),
    as.Date(therapies$End),
    timing_estimates$value,
    as.Date(endpoints$Date)
  )
  xlims <- range(all_dates, na.rm = TRUE)
  xlims <- xlims + c(-10, 10)

  timing_plot2 <- ggplot2::ggplot(timing_estimates) +
    see::geom_violinhalf(ggplot2::aes(x = variable, y = value, fill = variable),
                color = "black",
                alpha = 1, scale = "width") +
    # Explicit MAP annotation: a point at each ridge's density peak, with a
    # single legend entry explaining what it is (rather than repeating a
    # text label on every ridge).
    ggplot2::geom_point(
      data = medians_df,
      ggplot2::aes(x = variable, y = map, shape = "MAP (posterior density peak)"),
      inherit.aes = FALSE, size = 2.2, color = "black"
    ) +
    ggplot2::scale_shape_manual(name = NULL, values = c("MAP (posterior density peak)" = 16)) +
    ggplot2::scale_color_manual(values = times_colors) +
    ggplot2::scale_fill_manual(values = times_colors) +
    ggplot2::theme_bw() +
    ggplot2::labs(y = 'Date', x = '') +
    ggplot2::guides(fill = "none", color = "none") +
    # IMPORTANT: set the date limits with scale_y_date because 'value' is on y
    ggplot2::ylim(xlims[1], xlims[2]) +
    ggplot2::coord_flip() +
    ggplot2::theme(
      # Clean theme: no grid, no border
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor.x = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      # Hide x-axis labels (we keep only bottom one)
      axis.title.x = ggplot2::element_blank(),
      axis.text.x  = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      # Remove y axis line (keep only x at bottom plot)
      axis.line.x = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_line(),
      legend.position = "top",
      legend.justification = "left",
      text = ggplot2::element_text(size = 14, face = "plain"),
      plot.margin = ggplot2::unit(c(0, 1, 0, 0), "cm") # top, right, bottom, left
    )

  # Clinical plot
  therapies = therapies %>% dplyr::mutate(Duration = as.Date(End) - as.Date(Start)) %>%
    dplyr::mutate(short = Duration < 30) %>% dplyr::mutate(Drug = Name)
  new_col = data.frame(Name = names(clinical_colors), colors = clinical_colors)
  therapies = dplyr::left_join(therapies, new_col, by = "Name")

  dates = data.frame(x = seq.Date(from = xlims[1], to = xlims[2], length.out = 7))
  clinical_plot = ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = therapies,
      ggplot2::aes(xmin = as.Date(Start), xmax = as.Date(End), fill = Drug),
      ymin = 1, ymax = 1.1, colour = "white", linewidth = 0.5, alpha = 1
    ) +
    ggplot2::scale_fill_manual(values = clinical_colors) +
    ggplot2::xlab("Date") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      # Remove everything related to y-axis
      axis.title.y = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.line.y  = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      axis.text.x  = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.line.x  = ggplot2::element_blank(),

      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor.x = ggplot2::element_blank(),

      legend.position = "bottom",
      plot.margin = ggplot2::unit(c(0.5, 1.5, 0.5, 1.5), "cm"), # top, right, bottom, left
      legend.title = ggplot2::element_text(size = 10),  # legend title size
      legend.text  = ggplot2::element_text(size = 10)
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    # Force x-axis line at y=0
    ggplot2::scale_y_continuous(expand = c(0, 0))

  if (x$Fit$model_info$dormancy) {
    dormancy_df = data.frame("event" = c("Dormancy"), "Start" = c(dormancy_start), "End" = c(dormancy_end))

    clinical_plot = clinical_plot +
      ggplot2::geom_rect(
        data = dormancy_df,
        ggplot2::aes(xmin = as.Date(Start), xmax = as.Date(End)),
        ymin = 1, ymax = 1.1, color = "white", fill = "#c0c0c0ff", alpha = .5
      )
  }

  endpoints$shape = "1"
  medians_df$shape = "2"
  endpoints$color = c("S1", "S2")
  times_colors_df = data.frame("variable" = names(times_colors), "color" = times_colors)
  times_colors_df$variable = rownames(times_colors_df)
  medians_df = dplyr::left_join(medians_df, times_colors_df)
  endpoints2 = rbind(
    endpoints %>% dplyr::select(Name, Date, shape, color) %>% dplyr::mutate(Date = as.character(Date)),
    medians_df %>% dplyr::rename(Name = variable, Date = median) %>%
      dplyr::mutate(Date = as.character(Date), color = as.character(Name)) %>%
      dplyr::select(Name, Date, shape, color)
  )
  times_colors2 = c(times_colors, "S1" = "black", "S2" = "black")

  clinical_plot <- clinical_plot +
    ggplot2::geom_hline(yintercept = 1, color = "black") + ggplot2::ylim(.8, 1.1) +
    ggplot2::geom_point(data = dates, ggplot2::aes(x = x, y = 1)) +
    ggplot2::geom_text(data = dates %>% dplyr::mutate(d = format(x, "%m-%Y")),
              ggplot2::aes(x = x, y = 0.95, label = d),
              size = 4) +
    ggplot2::geom_point(
      data = endpoints2,
      ggplot2::aes(x = as.Date(Date), y = 1, color = color, shape = shape, size = shape)
    ) + ggplot2::scale_color_manual(values = times_colors2) +
    ggplot2::scale_shape_manual(values = c("1" = 16, "2" = 18)) +
    ggplot2::scale_size_manual(values = c("1" = 3.7, "2" = 3)) +
    # Anchor each label to the real point (Date, 1) and let ggrepel push
    # colliding labels apart and draw its own leader line to wherever it
    # ends up placing the label (same fix as plot_timing()'s labels).
    ggrepel::geom_label_repel(
      data = endpoints,
      ggplot2::aes(x = as.Date(Date), y = 1, label = Name),
      nudge_y = -.15,
      direction = "x",
      segment.color = "grey40",
      min.segment.length = 0,
      size = 4, seed = 1, box.padding = 0.3
    ) + ggplot2::xlim(xlims[1], xlims[2]) + ggplot2::guides(color = "none", shape = "none", size = "none")

  combined <- timing_plot2 / clinical_plot + patchwork::plot_layout(heights = c(1, .7))
  combined
}

#' Plot clinical timeline + posterior times with histogram in days from a chosen date
#'
#' @param x TOSCA obj
#' @param days_from date from which to compute the distance from for times. If
#'   \code{NULL}, defaults to the earliest sample date.
#' @param event_name label for the reference date marker
#'
#' @return posterior distributions of the inferred timing variables on the clinical timeline (alternative visualisation)
#' @export
#'
#' @examples
#' data("exampleFit")
#' plot_timing_days(exampleFit)
plot_timing_days = function(x, days_from = NULL, event_name = "Custom zero")
{
  .Deprecated("plot_timing", package = "TOSCA",
              msg = "plot_timing_days() is deprecated; use plot_timing(x, days_from = ..., event_name = ...) instead.")

  if (is.null(days_from)) {
    ordered_samples = x$Input$Samples %>% dplyr::arrange(as.Date(Date))
    days_from = (ordered_samples %>% dplyr::pull(Date))[1]
    event_name = (ordered_samples %>% dplyr::pull(Name))[1]
  }

  plot_timing(x, days_from = days_from, event_name = event_name)
}
