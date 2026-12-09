get_model <- function(model_name='Driver', dormancy=F, scenario=NULL, infer_mu_clock=FALSE, truncal=FALSE,
                      clonal_structure="M1") {

  if (model_name=='CNA' & dormancy) model_name = "CNA_dormancy"
  if (model_name=='CellColonies'){
    if (is.null(scenario) || !(scenario %in% names(COLONY_MODELS))) stop("Unknown CellColonies scenario")
    model_name = if (clonal_structure == "M2") {
      # one model for the four scenarios (media passed as data); the truncal
      # mutations are an optional likelihood term, switched on in the data
      paste0("CellColonies_M2", if (infer_mu_clock) "_mu" else "")
    } else {
      paste0(scenario, "_CellColonies", if (infer_mu_clock) "_mu" else "", if (truncal) "_tr" else "")
    }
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
    "CC_CellColonies_tr" = "CC_CellColonies_tr.stan",
    "GG_CellColonies_tr" = "GG_CellColonies_tr.stan",
    "CG_CellColonies_tr" = "CG_CellColonies_tr.stan",
    "GC_CellColonies_tr" = "GC_CellColonies_tr.stan",
    "CC_CellColonies_mu_tr" = "CC_CellColonies_mu_tr.stan",
    "GG_CellColonies_mu_tr" = "GG_CellColonies_mu_tr.stan",
    "CG_CellColonies_mu_tr" = "CG_CellColonies_mu_tr.stan",
    "GC_CellColonies_mu_tr" = "GC_CellColonies_mu_tr.stan",
    "CellColonies_M2" = "CellColonies_M2.stan",
    "CellColonies_M2_mu" = "CellColonies_M2_mu.stan"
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
  if (name == "m_clock_truncal") original_name = x$Input$Mutations %>% dplyr::filter(Type=="clock-like truncal") %>% pull(Name)
  if (name %in% c("m_gcv_primary", "m_gcv_relapse", "m_gcv_truncal")){
    type = paste(get_colony_drug(x), sub("^m_gcv_", "", name))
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
