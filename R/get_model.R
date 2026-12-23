get_model <- function(model_name='Driver', dormancy=F, scenario=NULL, fixed_growth_rate=FALSE,
                      infer_mu=FALSE, single_branch=FALSE) {

  if (model_name=='CNA' & dormancy) model_name = "CNA_dormancy"
  if (model_name=='CellColonies'){
    if (is.null(scenario) || !(scenario %in% names(COLONY_MODELS))) stop("Unknown CellColonies scenario")
    variant = colony_variant(fixed_growth_rate = fixed_growth_rate, infer_mu = infer_mu,
                             single_branch = single_branch)
    model_name = paste0(scenario, "_CellColonies", if (variant == "") "" else paste0("_", variant))
  }

  all_paths <- list(
    "Driver" = "Driver.stan",
    "CNA" = "CNA.stan",
    "CNA_dormancy" = "CNA_dormancy.stan", # "CNA_with_dormancy.stan"
    "CC_CellColonies" = "CC_CellColonies.stan",
    "GG_CellColonies" = "GG_CellColonies.stan",
    "CG_CellColonies" = "CG_CellColonies.stan",
    "GC_CellColonies" = "GC_CellColonies.stan",
    "CC_CellColonies_mu" = "CC_CellColonies_mu.stan",
    "GG_CellColonies_mu" = "GG_CellColonies_mu.stan",
    "CG_CellColonies_mu" = "CG_CellColonies_mu.stan",
    "GC_CellColonies_mu" = "GC_CellColonies_mu.stan",
    "CC_CellColonies_mu_omega" = "CC_CellColonies_mu_omega.stan",
    "GG_CellColonies_mu_omega" = "GG_CellColonies_mu_omega.stan",
    "CG_CellColonies_mu_omega" = "CG_CellColonies_mu_omega.stan",
    "GC_CellColonies_mu_omega" = "GC_CellColonies_mu_omega.stan",
    "CC_CellColonies_single_mu_omega" = "CC_CellColonies_single_mu_omega.stan",
    "GG_CellColonies_single_mu_omega" = "GG_CellColonies_single_mu_omega.stan",
    "CG_CellColonies_single_mu_omega" = "CG_CellColonies_single_mu_omega.stan",
    "GC_CellColonies_single_mu_omega" = "GC_CellColonies_single_mu_omega.stan"
  )

  if (!(model_name) %in% names(all_paths)) stop("model_name not recognized")

  if (!requireNamespace("cmdstanr", quietly = TRUE))
    stop("Package 'cmdstanr' is required to fit TOSCA models. Install it with:\n  install.packages('cmdstanr', repos = c('https://mc-stan.org/r-packages/', getOption('repos')))\n  cmdstanr::install_cmdstan()", call. = FALSE)

  model_path <- system.file("stan", all_paths[[model_name]], package = "TOSCA", mustWork = T)
  tmp <- utils::capture.output(suppressMessages(model <- cmdstanr::cmdstan_model(model_path)))
  model
}

#### Getters for inferred data
get_inferred_parameters = function(x){
  x$Fit$posteriors$stan_posterior
}

get_inferred_times_colors = function(){
  c("t_eca"="#ae4532ff", "t_driver"="#d48b3eff", "t_mrca"="#7876adff",
    "t_cna"="#dc5895ff", "t_wgd"="#438455ff")
}

get_original_mutation_name = function(x, name, index){
  if (name == "m_clock_primary") original_name = x$Input$Mutations %>% dplyr::filter(Type=="clock-like primary") %>% pull(Name)
  if (name == "m_clock") original_name = x$Input$Mutations %>% dplyr::filter(Type=="clock-like relapse") %>% pull(Name)
  if (name == "m_clock_relapse") original_name = x$Input$Mutations %>% dplyr::filter(Type=="clock-like relapse") %>% pull(Name)
  if (name %in% c("m_gcv_primary", "m_gcv_relapse", "m_gcv")){
    # "m_gcv" is the single-branch models' name for the relapse-side count
    type = paste(get_colony_drug(x), if (name == "m_gcv_primary") "primary" else "relapse")
    original_name = x$Input$Mutations %>% dplyr::filter(Type==type) %>% pull(Name)
  }

  # if (name %in% c("m_alpha", "m_beta") & x$Fit$model_info$dormancy){
  #   if (name == "m_alpha") original_name = (x$Input$Mutations %>% dplyr::filter(Type=="alpha") %>% dplyr::arrange(Length) %>% dplyr::pull(Name))
  #   if (name == "m_beta") original_name = (x$Input$Mutations %>% dplyr::filter(Type=="beta") %>% dplyr::arrange(Length) %>% dplyr::pull(Name))
  # }else{
    if (name == "m_alpha") original_name = (x$Input$Mutations %>% dplyr::filter(Type=="alpha") %>% dplyr::arrange(Length) %>% dplyr::pull(Name))[index]
    if (name == "m_beta") original_name = (x$Input$Mutations %>% dplyr::filter(Type=="beta") %>% dplyr::arrange(Length) %>% dplyr::pull(Name))[index]
  #}

  if (name == "m_th_step") {
    drugs = x$Input$Therapies %>% dplyr::filter(Class == "Mutagenic") %>% dplyr::pull(Name) %>% unique()
    original_name = (dplyr::left_join(
      x$Input$Mutations %>% dplyr::filter(Type %in% drugs) %>% dplyr::rename(OR_name = Name, Name = Type),
      x$Input$Therapies %>% filter(Class == "Mutagenic"), by="Name") %>% dplyr::arrange(as.Date(Start)) %>%
      dplyr::select(OR_name) %>% unique() %>% dplyr::pull(OR_name))[index]
  }

  if (name == "m_th_cauchy") {
    drugs = x$Input$Therapies %>% filter(Class == "Mutagenic cauchy") %>% dplyr::pull(Name) %>% unique()
    original_name = (dplyr::left_join(
      x$Input$Mutations %>% filter(Type %in% drugs) %>% dplyr::rename(OR_name = Name, Name = Type),
      x$Input$Therapies %>% filter(Class == "Mutagenic cauchy"), by = "Name") %>% dplyr::arrange(as.Date(Start)) %>%
        dplyr::select(OR_name) %>% unique() %>% dplyr::pull(OR_name))[index]
  }

  if (name == "m_driver") original_name = x$Input$Mutations %>% filter(Type=="driver") %>% pull(Name)
  return(original_name)
}
