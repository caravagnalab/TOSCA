get_name_mu_step = function(x, index){
  mu_alpha = x$Input$Parameters %>% dplyr::filter(Name=="alpha_th_step")
  mu_alpha = dplyr::left_join(
    x$Input$Therapies %>% filter(Class=="Mutagenic"),
    mu_alpha %>% dplyr::rename(par_name = Name, Name = Index), by = "Name") %>%
    dplyr::arrange(as.Date(Start))
  names = mu_alpha %>%
    dplyr::group_by(Name) %>%
    dplyr::slice_min(as.Date(Start, format="%Y-%m-%d"), with_ties = FALSE) %>%
    dplyr::arrange(as.Date(Start)) %>%
    dplyr::pull(Name)
  names[index]
}

#' Prior vs Posterior distribution of inferred parameter
#'
#' @param x TOSCA object
#' @param parameter parameter name
#'
#' @return ggplot
#' @export
plot_prior_vs_posterior_single_parameter = function(x, parameter){

  posterior = get_inferred_parameters(x) %>% dplyr::select(parameter)
  colnames(posterior) = "par"

  if (parameter=="omega"){
    alpha = get_parameter(x, "omega_alpha")
    beta = get_parameter(x, "omega_beta")
  }
  if (parameter=="mu_clock"){
    alpha = get_parameter(x, "mu_clock_alpha")
    beta = get_parameter(x, "mu_clock_beta")
  }
  if (parameter=="rho_gcv"){
    alpha = get_parameter(x, "rho_gcv_alpha")
    beta = get_parameter(x, "rho_gcv_beta")
  }
  name_mu_step = ""
  if (grepl("mu_th_step", parameter)){
    index = as.integer(strsplit(strsplit(parameter, "\\[")[[1]][2], "\\]")[[1]][1])
    alpha = get_mutation_rate(x, type = "th_step")[["alpha"]][index]
    beta = get_mutation_rate(x, type = "th_step")[["beta"]][index]
    name_mu_step = get_name_mu_step(x, index)
  }
  if (grepl("mu_driver", parameter)){
    alpha = get_mutation_rate(x, type = "driver")[["alpha"]]
    beta = get_mutation_rate(x, type = "driver")[["beta"]]
  }

  draws = stats::rgamma(1000000, alpha, beta)

  lb = min(min(draws), min(posterior$par))
  ub = max(max(draws), max(posterior$par))

  if (lb < 1e-10 & ub>2){
    density_post_vs_prior = ggplot2::ggplot() +
 my_ggplot_theme() +
      ggplot2::geom_histogram(data= posterior, ggplot2::aes(x= par, y = ..density..),
                              bins = 100,
                              alpha= .6)+
      ggplot2::geom_vline(
        xintercept = mean(posterior$par),
        color = 'indianred3',
        linetype = 'dashed',
        linewidth = 1
      )
  }else{
    density_post_vs_prior = ggplot2::ggplot() +
      ggplot2::geom_density(ggplot2::aes(x = draws), alpha=.6, color= 'white', fill= 'grey') +
      # ggplot2::theme_bw() +
 my_ggplot_theme() +
      ggplot2::geom_histogram(data= posterior, ggplot2::aes(x= par, y = ..density..),
                              bins = 100,
                              alpha= .6)+
      ggplot2::geom_vline(
        xintercept = mean(posterior$par),
        color = 'indianred3',
        linetype = 'dashed',
        linewidth = 1
      )
  }

  if (parameter == "omega"){
    density_post_vs_prior = density_post_vs_prior +
      ggplot2::scale_x_continuous(name=bquote(.(rlang::sym(parameter))), breaks = scales::pretty_breaks(n=3) )
  }
  if (parameter == "mu_clock") {
    density_post_vs_prior = density_post_vs_prior +
      ggplot2::scale_x_continuous(name=bquote(mu[clock]~"(per bp per division)"), breaks = scales::pretty_breaks(n=3) )
  }
  if (parameter == "rho_gcv") {
    drug = get_colony_drug(x)
    density_post_vs_prior = density_post_vs_prior +
      ggplot2::scale_x_continuous(name=bquote(rho[.(drug)] == mu[.(drug)] / mu[clock]),
                                  breaks = scales::pretty_breaks(n=3) )
  }
  if (parameter == "mu_driver") {
    density_post_vs_prior = density_post_vs_prior +
      ggplot2::scale_x_continuous(name=bquote(mu[.("driver")]), breaks = scales::pretty_breaks(n=3) )
  }
  if (name_mu_step!=""){
    density_post_vs_prior = density_post_vs_prior +
      ggplot2::scale_x_continuous(name=bquote(mu[.(name_mu_step)]), breaks = scales::pretty_breaks(n=3) )
  }

  return(density_post_vs_prior)
}

#' Produce collective plot of prior vs posterior for all inferred parameters
#'
#' @param x TOSCA obj
#'
#' @return plot of prior versus posterior distribution for all rate parameters
#' @export
#'
#' @examples
#' data("exampleFit")
#' plot_prior_vs_posterior(exampleFit)
plot_prior_vs_posterior = function(x){
  parameters = c()
  posterior = get_inferred_parameters(x)

  is_omega = grepl("omega", colnames(posterior)) %>% sum()
  is_mu_driver = grepl("mu_driver", colnames(posterior)) %>% sum()
  if (is_omega >= 1) parameters = c("omega", parameters)
  if (is_mu_driver == 1) parameters = c("mu_driver", parameters)
  if (is_colony_infer_mu(x)) parameters = c("mu_clock", parameters)
  # rho_gcv is not informed by the data in the control-only scenario (CC)
  if ("rho_gcv" %in% colnames(posterior) && !(is_colony_model(x) && get_colony_scenario(x) == "CC"))
    parameters = c(parameters, "rho_gcv")

  n_mu_th = grepl("mu_th_step", colnames(posterior)) %>% sum()
  n_scales = grepl("scales_th_cauchy", colnames(posterior)) %>% sum()

  if (n_mu_th > 0){
    for (n in 1:n_mu_th){
      parameters = c(parameters, paste0("mu_th_step[",n,"]"))
    }
  }

  if (n_scales > 0){
    for (n in 1:n_scales){
      parameters = c(parameters, paste0("scales_th_cauchy[",n,"]"))
    }
  }

  parameter_plots = lapply(parameters, function(p){
 plot_prior_vs_posterior_single_parameter(x, p)
    })

  ggpubr::ggarrange(plotlist = parameter_plots, nrow=1, ncol = length(parameters))
}
