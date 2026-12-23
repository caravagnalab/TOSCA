#' Posterior distribution of the number of cells collected in the first and second samples.
#'
#' @param x TOSCA object
#'
#' @return Posterior distribution of the number of cells collected in the first and second samples, considering the growth rate (omega) and the time of birth of the MRCA (t_mrca) of each sample.
#' @export
plot_expected_N = function(x){

  posterior = get_inferred_parameters(x) %>% dplyr::as_tibble()
  t_mrca = if ("t_mrca" %in% colnames(posterior)) posterior$t_mrca else posterior$t_mrca_relapse
  if (!("omega" %in% colnames(posterior))) posterior$omega = get_colony_fixed_omega(x)
  N_rel = exp(posterior$omega*( get_sample(x, sample =2)-t_mrca))
  # In the single-branch colony model there is no MRCA for the first sample:
  # what the penalty constrains there is the whole colony grown from the
  # founding cell, i.e. the expansion over the whole interval 0 -> Sample_1.
  N_pre = if ("t_mrca_primary" %in% colnames(posterior))
    exp(posterior$omega*( get_sample(x, sample =1)-posterior$t_mrca_primary))
  else
    exp(posterior$omega * get_sample(x, sample = 1))

  if (nrow(x$Input$Samples)>2) i = 1 else i=0
  primary_name = (x$Input$Samples %>% pull(Name))[1+i] #%>% dplyr::filter(Clinical.name == "Sample", Clinical.type == "1") %>% dplyr::pull(Clinical.original.name)
  relapse_name = (x$Input$Samples %>% pull(Name))[2+i] #x$clinical_records %>% dplyr::filter(Clinical.name == "Sample", Clinical.type == "2") %>% dplyr::pull(Clinical.original.name)

  # observed cell-number range, when given, to check the size penalty
  N_range = function(index){
    r = c(get_N(x, which = "min")[index], get_N(x, which = "max")[index])
    if (anyNA(r)) NULL else log(r, base = 10)
  }

  one_panel = function(values, name, range){
    p = ggplot2::ggplot() + my_ggplot_theme() +
      ggplot2::geom_histogram(ggplot2::aes(x = log(values, base = 10)), bins = 60)
    if (!is.null(range))
      p = p + ggplot2::geom_vline(xintercept = range, linetype = "dashed",
                                  colour = "indianred3", linewidth = .5)
    p + ggplot2::xlab(paste0("Tumor size at ", name, "\n(log10-scale)"))
  }

  ggpubr::ggarrange(plotlist = list(
    one_panel(N_pre, primary_name, N_range(1)),
    one_panel(N_rel, relapse_name, N_range(2))
  ), nrow = 1)
}
