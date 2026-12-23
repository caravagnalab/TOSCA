# Posterior Predictive checks
#' Posterior Predictive checks
#'
#' @param x TOSCA object
#'
#' @return dataframe with columns: name, the name of the mutation cluster, pass: whether the ppc test was passed, i.e. the real number of mutations falls within 1 sd from the mean of the posterior predictive distribution
check_ppc = function(x){

  posterior = get_inferred_parameters(x)#x$tosca_fit$posterior
  m_rep_draws = colnames(posterior)[grepl('_rep', colnames(posterior))]
  training_data = get_inference_data(x,
                                     model = x$Fit$model_info$model_name,
                                     #fixed_omega = x$tosca_fit$model_info$fixed_omega,
                                     #fixed_mu = x$tosca_fit$model_info$fixed_mu,
                                     dormancy = x$Fit$model_info$dormancy
  )
  variables = names(training_data)[grepl("m_", names(training_data))]

  ppc_df = data.frame()

  for (v in variables){
    # print(v)

    true_value = training_data[[v]]

    if (length(true_value)>0){

      if (v %in% c("m_th_step", "m_alpha", "m_beta") & !x$Fit$model_info$dormancy){ # "m_alpha", "m_beta"

        for (i in 1:length(true_value)){
          # print(i)
          rep_draws = posterior[[paste0(v,"_rep[",i,"]")]]
          coverage <- mean(true_value[i] > (rep_draws - 2*sd(rep_draws)) &
                             true_value[i] < (rep_draws + 2*sd(rep_draws)))
          # cat(paste0(v, '_', i,':'))
          # cat(sprintf("Approximate posterior predictive coverage: %.1f%%\n", coverage * 100))
          # cat('\n')
          original_name = get_original_mutation_name(x, name = v, index = i)
          ppc_df = rbind(ppc_df,
                         data.frame(
                           "name" = original_name,
                           "variable" = paste0(v,"_",i),
                           "true_value"=true_value[i],
                           "ppc_coverage"=coverage,
                           "pass" = coverage > .6
                         ))
        }

      }else{

        if (v %in% c("m_th_step", "m_alpha", "m_beta") & x$Fit$model_info$dormancy){
          for (i in 1:length(true_value)){
            # print(i)
            rep_draws = posterior[[paste0(v,"_rep[",i,"]")]]
            coverage <- mean(true_value[i] > (rep_draws - 2*sd(rep_draws)) &
                               true_value[i] < (rep_draws + 2*sd(rep_draws)))
            # cat(paste0(v, '_', i,':'))
            # cat(sprintf("Approximate posterior predictive coverage: %.1f%%\n", coverage * 100))
            # cat('\n')
            original_name = get_original_mutation_name(x, name = v, index = i)
            ppc_df = rbind(ppc_df,
                           data.frame(
                             "name" = original_name,
                             "variable" = paste0(v,"_",i),
                             "true_value"=true_value[i],
                             "ppc_coverage"=coverage,
                             "pass" = coverage > .6
                           ))
          }
        }else{

        rep_draws = posterior[[paste0(v, "_rep")]]
        coverage <- mean(true_value > (rep_draws - 2*sd(rep_draws)) &
                           true_value < (rep_draws + 2*sd(rep_draws)))
        # cat(paste0(v, ':'))
        # cat(sprintf("Approximate posterior predictive coverage: %.1f%%\n", coverage * 100))
        # cat('\n')

        original_name = get_original_mutation_name(x, name = v, index = NA)

        ppc_df = rbind(ppc_df,
                       data.frame(
                         "name" = original_name,
                         "variable" = v,
                         "true_value"=true_value,
                         "ppc_coverage"=coverage,
                         "pass" = coverage > .6
                       ))
        }

      }
    }
  }

  return(ppc_df %>% dplyr::select(name, pass))

}

#' Plot the posterior predictive distribution and compares it to the real number of mutations
#'
#' @param x TOSCA object
#' @param mut1_real real value of the first mutation type of interest
#' @param mut2_real real value of the second mutation type of interest
#' @param rep_name1 name of the posterior predictive variable corresponding to the first mutation type of interest, as reported in the model
#' @param rep_name2 name of the posterior predictive variable corresponding to the second mutation type of interest, as reported in the model
#'
#' @return plot
#' @export
plot_ppc_single_mut = function(x, mut1_real, mut2_real, rep_name1, rep_name2){

  estimates = get_inferred_parameters(x)
  ppc = estimates %>% dplyr::select(rep_name1, rep_name2)

  n1 = strsplit(rep_name1, "_rep")[[1]][1]
  n2 = strsplit(rep_name2, "_rep")[[1]][1]
  if (grepl("\\[", rep_name1)) index1 = strsplit(strsplit(rep_name1, "\\[")[[1]][2], "\\]")[[1]][1] else index1 = NA
  if (grepl("\\[", rep_name2)) index2 = strsplit(strsplit(rep_name2, "\\[")[[1]][2], "\\]")[[1]][1] else index2 = NA
  original_name_1 = get_original_mutation_name(x, n1, as.integer(index1))
  original_name_2 = get_original_mutation_name(x, n2, index2)

  ppc = ppc %>% dplyr::rename('m_rep_1' = rep_name1, 'm_rep_2' = rep_name2)

  # Joint (2D) posterior predictive density, binned rather than plotted as
  # raw overlapping points -- a real, legended density encoding instead of
  # thousands of overplotted draws. The observed pair is marked with a red
  # point (labeled "Observed" in the legend) and a dashed crosshair.
  ggplot2::ggplot(ppc, ggplot2::aes(m_rep_1, m_rep_2)) +
    ggplot2::geom_bin2d(bins = 30) +
    ggplot2::scale_fill_gradient(name = "Posterior\npredictive\ndraws", low = "grey85", high = "#3C5488FF") +
    ggplot2::geom_vline(xintercept = mut1_real, color = "#E64B35FF", linetype = "dashed", linewidth = .5) +
    ggplot2::geom_hline(yintercept = mut2_real, color = "#E64B35FF", linetype = "dashed", linewidth = .5) +
    ggplot2::geom_point(
      data = data.frame(x = mut1_real, y = mut2_real, lab = "Observed"),
      ggplot2::aes(x = x, y = y, shape = lab),
      inherit.aes = FALSE, color = "#E64B35FF", size = 3
    ) +
    ggplot2::scale_shape_manual(name = NULL, values = c("Observed" = 16)) +
    ggplot2::xlab(original_name_1) + ggplot2::ylab(original_name_2) +
 my_ggplot_theme() +
    ggplot2::theme(legend.position = "right", legend.key.size = ggplot2::unit(0.4, "cm"))

}

# 1-D posterior predictive check, for models with a single mutation group (the
# single-branch C>C colony model): histogram of the replicated counts with the
# observed one marked.
plot_ppc_single_mut_1d = function(x, mut_real, rep_name){

  draws = get_inferred_parameters(x) %>% dplyr::select(dplyr::all_of(rep_name))
  colnames(draws) = "m_rep"

  n = strsplit(rep_name, "_rep")[[1]][1]
  original_name = get_original_mutation_name(x, n, NA)
  p_value = mean(draws$m_rep >= mut_real)

  ggplot2::ggplot(draws, ggplot2::aes(x = m_rep)) +
    ggplot2::geom_histogram(bins = 40, fill = "#3C5488FF", colour = "white", linewidth = .15) +
    ggplot2::geom_vline(xintercept = mut_real, colour = "#E64B35FF", linetype = "dashed", linewidth = .5) +
    ggplot2::geom_point(
      data = data.frame(x = mut_real, y = 0, lab = "Observed"),
      ggplot2::aes(x = x, y = y, shape = lab),
      inherit.aes = FALSE, colour = "#E64B35FF", size = 3
    ) +
    ggplot2::scale_shape_manual(name = NULL, values = c("Observed" = 16)) +
    ggplot2::xlab(original_name) +
    ggplot2::ylab("Posterior predictive draws") +
    ggplot2::labs(subtitle = sprintf("P(rep >= observed) = %.3f", p_value)) +
    my_ggplot_theme() +
    ggplot2::theme(legend.position = "right", legend.key.size = ggplot2::unit(0.4, "cm"))
}

#' Plot posterior predictive checks
#'
#' @param x TOSCA object
#'
#' @return plot of the posterior predictive distribution versus the real value of all mutation groups provided in input
#' @export
#'
#' @examples
#' data("exampleFit")
#' plot_ppc(exampleFit)
plot_ppc = function(x){

  if (is_colony_model(x)) return(plot_ppc_colonies(x))

  posterior = get_inferred_parameters(x)
  m_rep_draws = colnames(posterior)[grepl('_rep', colnames(posterior))]
  training_data = get_inference_data(x, model = x$Fit$model_info$model_name,
                                     #fixed_omega = x$tosca_fit$model_info$fixed_omega,
                                     #fixed_mu = x$tosca_fit$model_info$fixed_mu,
                                     dormancy = x$Fit$model_info$dormancy)
  variables = names(training_data)[grepl("m_", names(training_data))]

  ppc_plot_list = list()
  seen = c()

  for (v1 in variables){
    #print(paste0("v1: ", v1))
    for (v2 in variables){
     #print(paste0("v2: ",v2))

      if (v1 != v2){

        true_value1 = training_data[[v1]]
        true_value2 = training_data[[v2]]

        if (!(v1 %in% seen)){

          if (length(true_value1)==1 & length(true_value2)==1){

            rep_name1 = paste0(v1, "_rep")
            rep_name2 = paste0(v2, "_rep")

            #if (x$Fit$model_info$dormancy){

              if (rep_name1 == "m_alpha_rep") rep_name1 = "m_alpha_rep[1]"
              if (rep_name1 == "m_beta_rep") rep_name1 = "m_beta_rep[1]"
              if (rep_name2 == "m_alpha_rep") rep_name2 = "m_alpha_rep[1]"
              if (rep_name2 == "m_beta_rep") rep_name2 = "m_beta_rep[1]"
            if (rep_name1 == "m_th_step_rep") rep_name1 = "m_th_step_rep[1]"
            if (rep_name2 == "m_th_step_rep") rep_name2 = "m_th_step_rep[1]"
            #}

            ppc_plot = plot_ppc_single_mut(x, true_value1, true_value2, rep_name1, rep_name2)
            ppc_plot_list[[length(ppc_plot_list)+1]] = ppc_plot


          }else{

            if (length(true_value1)>1 & length(true_value2)==1){
              for (i in 1:length(true_value1)){
                rep_name1 = paste0(v1,"_rep[",i,"]")
                rep_name2 = paste0(v2, "_rep")
                ppc_plot = plot_ppc_single_mut(x, true_value1[i], true_value2, rep_name1, rep_name2)
                #mut1_real, mut2_real, rep_name1, rep_name2
                ppc_plot_list[[length(ppc_plot_list)+1]] = ppc_plot
              }
            }

            if (length(true_value1)==1 & length(true_value2)>1){
              for (i in 1:length(true_value2)){
                rep_name2 = paste0(v2,"_rep[",i,"]")
                rep_name1 = paste0(v1, "_rep")
                ppc_plot = plot_ppc_single_mut(x, true_value1, true_value2[i], rep_name1, rep_name2)
                ppc_plot_list[[length(ppc_plot_list)+1]] = ppc_plot
              }
            }

          }

          seen = c(seen, v1, v2)

        }

      }


    }

  }

  ncol = round(length(ppc_plot_list)/2,1)
  if (ncol > round(length(ppc_plot_list)/2)) ncol = round(length(ppc_plot_list)/2) +1 else ncol = round(length(ppc_plot_list)/2)

  ggpubr::ggarrange(plotlist = ppc_plot_list, nrow = 2, ncol=ncol) + ggplot2::ggtitle("Posterior Predictive Checks")


}
