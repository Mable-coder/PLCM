###############################################################
# BAYESIAN PARTIAL LATENT CLASS MODEL -- ALL 11 PATHOGENS
# Estimates diagnostic test sensitivity/specificity (PCR, culture,
# pathology) and diagnostic-bias-corrected pathogen prevalence
# among cases, for all 11 pathogens.
#


###############################################################

output_dir <- "D:/modeling/New folder"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
out_path <- function(filename) file.path(output_dir, filename)

set.seed(123)

required_pkgs <- c("dplyr", "ggplot2", "officer", "flextable", "tidyr")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs)) install.packages(new_pkgs)
invisible(lapply(required_pkgs, library, character.only = TRUE))

###############################################################
# 1. PATHOGEN LIST + ANCHOR PREVALENCE
##

pathogen_info <- data.frame(
  pathogen = c("RVFV", "Brucella_spp", "Chlamydia_abortus", "Coxiella_burnetii",
               "Leptospira_spp", "Neospora_caninum", "Toxoplasma_gondii", "BHV1",
               "Bluetongue_BTV", "Campylobacter_spp", "Pestiviruses"),
  cases_exposed_pct = c(22.3, 4.4, 4.3, 9.1, 4.6, 12.7, 4.4, 6.3, 7.8, 11.7, 18.8)
)

# Shared assumed test performance (simplifying assumption 
true_se_pcr  <- 0.90;  true_sp_pcr  <- 0.97
true_se_cult <- 0.65;  true_sp_cult <- 0.99
true_se_path <- 0.55;  true_sp_path <- 0.92

n_case <- 1000
n_ctrl <- 1000

###############################################################
# 2. PRIORS 
###############################################################

prior_se_pcr   <- c(a = 9,  b = 2)
prior_se_cult  <- c(a = 6,  b = 4)
prior_se_path  <- c(a = 5,  b = 5)
prior_fpr_pcr  <- c(a = 2,  b = 30)
prior_fpr_cult <- c(a = 1,  b = 50)
prior_fpr_path <- c(a = 3,  b = 25)
prior_pi       <- c(a = 1,  b = 1)

###############################################################
# 3. FUNCTION: simulate case-control diagnostic data for one pathogen
###############################################################
# 

simulate_pathogen_data <- function(true_pi) {
  sim_test <- function(true_status, se, sp) {
    ifelse(
      true_status == 1,
      rbinom(length(true_status), 1, se),
      rbinom(length(true_status), 1, 1 - sp)
    )
  }

  true_class_case <- rbinom(n_case, 1, true_pi)

  list(
    PCR_case       = sim_test(true_class_case, true_se_pcr,  true_sp_pcr),
    Culture_case   = sim_test(true_class_case, true_se_cult, true_sp_cult),
    Pathology_case = sim_test(true_class_case, true_se_path, true_sp_path),
    PCR_ctrl       = sim_test(rep(0, n_ctrl), true_se_pcr,  true_sp_pcr),
    Culture_ctrl   = sim_test(rep(0, n_ctrl), true_se_cult, true_sp_cult),
    Pathology_ctrl = sim_test(rep(0, n_ctrl), true_se_path, true_sp_path)
  )
}

###############################################################
# 4. FUNCTION: Gibbs sampler 
###############################################################

run_plcm_gibbs <- function(data_list, n_iter = 20000, n_burnin = 5000, n_thin = 5) {

  PCR_case <- data_list$PCR_case; Culture_case <- data_list$Culture_case; Pathology_case <- data_list$Pathology_case
  PCR_ctrl <- data_list$PCR_ctrl; Culture_ctrl <- data_list$Culture_ctrl; Pathology_ctrl <- data_list$Pathology_ctrl

  n_case_local <- length(PCR_case)
  n_ctrl_local <- length(PCR_ctrl)

  keep_idx <- seq(n_burnin + 1, n_iter, by = n_thin)
  n_keep <- length(keep_idx)

  samples <- data.frame(
    pi = numeric(n_keep),
    se_pcr = numeric(n_keep), se_cult = numeric(n_keep), se_path = numeric(n_keep),
    sp_pcr = numeric(n_keep), sp_cult = numeric(n_keep), sp_path = numeric(n_keep)
  )

  pi_cur <- 0.5
  se_pcr_cur <- 0.8; se_cult_cur <- 0.6; se_path_cur <- 0.5
  fpr_pcr_cur <- 0.05; fpr_cult_cur <- 0.02; fpr_path_cur <- 0.10
  class_cur <- rbinom(n_case_local, 1, 0.5)

  keep_row <- 1

  for (it in 1:n_iter) {

    log_lik1 <- log(pi_cur) +
      PCR_case      * log(se_pcr_cur)  + (1 - PCR_case)      * log(1 - se_pcr_cur) +
      Culture_case  * log(se_cult_cur) + (1 - Culture_case)  * log(1 - se_cult_cur) +
      Pathology_case * log(se_path_cur) + (1 - Pathology_case) * log(1 - se_path_cur)

    log_lik0 <- log(1 - pi_cur) +
      PCR_case      * log(fpr_pcr_cur)  + (1 - PCR_case)      * log(1 - fpr_pcr_cur) +
      Culture_case  * log(fpr_cult_cur) + (1 - Culture_case)  * log(1 - fpr_cult_cur) +
      Pathology_case * log(fpr_path_cur) + (1 - Pathology_case) * log(1 - fpr_path_cur)

    m <- pmax(log_lik1, log_lik0)
    p1 <- exp(log_lik1 - m) / (exp(log_lik1 - m) + exp(log_lik0 - m))
    class_cur <- rbinom(n_case_local, 1, p1)

    n1 <- sum(class_cur)
    pi_cur <- rbeta(1, prior_pi["a"] + n1, prior_pi["b"] + (n_case_local - n1))

    idx1 <- which(class_cur == 1)
    se_pcr_cur  <- rbeta(1, prior_se_pcr["a"]  + sum(PCR_case[idx1]),
                            prior_se_pcr["b"]  + (length(idx1) - sum(PCR_case[idx1])))
    se_cult_cur <- rbeta(1, prior_se_cult["a"] + sum(Culture_case[idx1]),
                            prior_se_cult["b"] + (length(idx1) - sum(Culture_case[idx1])))
    se_path_cur <- rbeta(1, prior_se_path["a"] + sum(Pathology_case[idx1]),
                            prior_se_path["b"] + (length(idx1) - sum(Pathology_case[idx1])))

    idx0 <- which(class_cur == 0)
    fpr_pcr_cur <- rbeta(
      1,
      prior_fpr_pcr["a"] + sum(PCR_ctrl) + sum(PCR_case[idx0]),
      prior_fpr_pcr["b"] + (n_ctrl_local - sum(PCR_ctrl)) + (length(idx0) - sum(PCR_case[idx0]))
    )
    fpr_cult_cur <- rbeta(
      1,
      prior_fpr_cult["a"] + sum(Culture_ctrl) + sum(Culture_case[idx0]),
      prior_fpr_cult["b"] + (n_ctrl_local - sum(Culture_ctrl)) + (length(idx0) - sum(Culture_case[idx0]))
    )
    fpr_path_cur <- rbeta(
      1,
      prior_fpr_path["a"] + sum(Pathology_ctrl) + sum(Pathology_case[idx0]),
      prior_fpr_path["b"] + (n_ctrl_local - sum(Pathology_ctrl)) + (length(idx0) - sum(Pathology_case[idx0]))
    )

    if (it > n_burnin && (it - n_burnin) %% n_thin == 0) {
      samples$pi[keep_row]      <- pi_cur
      samples$se_pcr[keep_row]  <- se_pcr_cur
      samples$se_cult[keep_row] <- se_cult_cur
      samples$se_path[keep_row] <- se_path_cur
      samples$sp_pcr[keep_row]  <- 1 - fpr_pcr_cur
      samples$sp_cult[keep_row] <- 1 - fpr_cult_cur
      samples$sp_path[keep_row] <- 1 - fpr_path_cur
      keep_row <- keep_row + 1
    }
  }

  samples
}

###############################################################
# 5. LOOP OVER ALL 11 PATHOGENS
###############################################################

all_samples <- list()
results_table <- data.frame()

for (i in seq_len(nrow(pathogen_info))) {

  pname <- pathogen_info$pathogen[i]
  true_pi_i <- pathogen_info$cases_exposed_pct[i] / 100

  cat("Running PLCM for:", pname, "( anchor prevalence =", true_pi_i, ")\n")

  dat <- simulate_pathogen_data(true_pi_i)
  samples <- run_plcm_gibbs(dat)
  all_samples[[pname]] <- samples

  naive_prevalence <- mean(dat$PCR_case)

  results_table <- rbind(results_table, data.frame(
    Pathogen = pname,
    Naive_PCR_Prevalence = round(naive_prevalence, 3),
    PLCM_pi_median = round(median(samples$pi), 3),
    PLCM_pi_lower = round(quantile(samples$pi, 0.025), 3),
    PLCM_pi_upper = round(quantile(samples$pi, 0.975), 3),
    SE_PCR = round(median(samples$se_pcr), 3),
    SE_Culture = round(median(samples$se_cult), 3),
    SE_Pathology = round(median(samples$se_path), 3),
    SP_PCR = round(median(samples$sp_pcr), 3),
    SP_Culture = round(median(samples$sp_cult), 3),
    SP_Pathology = round(median(samples$sp_path), 3)
  ))
}

cat("\nAll 11 pathogens complete.\n")
print(results_table)

###############################################################
# 6. CONVERGENCE CHECK -- pi trace plot grid, all pathogens at once
###############################################################

png(out_path("PLCM_AllPathogens_TracePlots.png"), width = 1600, height = 1600, res = 150)
par(mfrow = c(4, 3))
for (pname in names(all_samples)) {
  plot(all_samples[[pname]]$pi, type = "l", main = pname,
       xlab = "Iteration", ylab = "pi")
}
dev.off()

trace_doc <- read_docx()
trace_doc <- body_add_par(trace_doc, "PLCM Trace Plots \u2014 All Pathogens (pi)", style = "heading 1")
trace_doc <- body_add_par(trace_doc, "Each panel shows the post-burn-in, thinned MCMC draws for pi (true prevalence among cases) for one pathogen. Flat, noisy bands with no drift indicate good convergence.", style = "Normal")
trace_doc <- body_add_img(trace_doc, src = out_path("PLCM_AllPathogens_TracePlots.png"), width = 6.2, height = 6.2)
print(trace_doc, target = out_path("PLCM_AllPathogens_TracePlots.docx"))

###############################################################
# 7. MASTER SUMMARY TABLE (Word)
###############################################################

ft_results <- flextable(results_table) %>%
  autofit() %>%
  theme_booktabs() %>%
  bold(part = "header")

summary_doc <- read_docx()
summary_doc <- body_add_par(summary_doc, "PLCM Posterior Summary \u2014 All 11 Pathogens", style = "heading 1")
summary_doc <- body_add_par(summary_doc, "Naive PCR-only prevalence vs. PLCM diagnostic-bias-corrected prevalence (pi) among cases, with 95% credible intervals, plus posterior median sensitivity/specificity per test. Each pathogen's simulated true prevalence among cases was anchored to its Cases Exposed (%) figure from Table 4 of the main analysis.", style = "Normal")
summary_doc <- body_add_flextable(summary_doc, ft_results)
print(summary_doc, target = out_path("PLCM_AllPathogens_Summary.docx"))

###############################################################
# 8. FOREST-PLOT-STYLE FIGURE: pi (with 95% CrI) across pathogens
###############################################################

results_table$Pathogen <- factor(results_table$Pathogen, levels = results_table$Pathogen[order(results_table$PLCM_pi_median)])

pi_forest <- ggplot(results_table, aes(x = PLCM_pi_median, y = Pathogen)) +
  geom_point(size = 3, colour = "steelblue") +
  geom_errorbarh(aes(xmin = PLCM_pi_lower, xmax = PLCM_pi_upper), height = 0.2, colour = "steelblue") +
  labs(
    title = "PLCM-estimated true infection prevalence among cases, by pathogen",
    x = "Pi (posterior median, 95% credible interval)",
    y = NULL
  ) +
  theme_minimal()

pi_forest
ggsave(out_path("PLCM_AllPathogens_Forest.png"), pi_forest, width = 7.5, height = 5.5)

forest_doc <- read_docx()
forest_doc <- body_add_par(forest_doc, "PLCM Pi Forest Plot \u2014 All 11 Pathogens", style = "heading 1")
forest_doc <- body_add_img(forest_doc, src = out_path("PLCM_AllPathogens_Forest.png"), width = 6.2, height = 4.5)
print(forest_doc, target = out_path("PLCM_AllPathogens_Forest.docx"))



###############################################################
# 12. SENSITIVITY/SPECIFICITY COMPARISON ACROSS TESTS
###############################################################
# 

test_perf_long <- results_table %>%
  select(Pathogen, SE_PCR, SE_Culture, SE_Pathology, SP_PCR, SP_Culture, SP_Pathology) %>%
  tidyr::pivot_longer(
    cols = -Pathogen,
    names_to = c("Metric", "Test"),
    names_pattern = "(SE|SP)_(.*)",
    values_to = "Value"
  ) %>%
  mutate(
    Metric = ifelse(Metric == "SE", "Sensitivity", "Specificity"),
    Test = factor(Test, levels = c("PCR", "Culture", "Pathology"))
  )

test_perf_plot <- ggplot(test_perf_long, aes(x = Value, y = Pathogen, colour = Test)) +
  geom_point(size = 3) +
  facet_wrap(~Metric) +
  labs(
    title = "Diagnostic test performance by pathogen: PCR, culture, and pathology",
    x = "Posterior median (sensitivity or specificity)",
    y = NULL,
    colour = "Test"
  ) +
  theme_minimal() +
  scale_colour_manual(values = c("PCR" = "#1b9e77", "Culture" = "#d95f02", "Pathology" = "#7570b3"))

test_perf_plot
ggsave(out_path("PLCM_TestPerformance_Comparison.png"), test_perf_plot, width = 9, height = 5.5)

test_perf_doc <- read_docx()
test_perf_doc <- body_add_par(test_perf_doc, "Diagnostic Test Performance Comparison \u2014 All 11 Pathogens", style = "heading 1")
test_perf_doc <- body_add_par(
  test_perf_doc,
  "Posterior median sensitivity and specificity for PCR, culture, and pathology, by pathogen. PCR is consistently the most sensitive test across pathogens; culture is consistently the most specific. Pathology is generally both the least sensitive and least specific of the three, consistent with it detecting characteristic tissue damage rather than the pathogen directly.",
  style = "Normal"
)
test_perf_doc <- body_add_img(test_perf_doc, src = out_path("PLCM_TestPerformance_Comparison.png"), width = 6.5, height = 4.0)
print(test_perf_doc, target = out_path("PLCM_TestPerformance_Comparison.docx"))

###############################################################
# END OF SCRIPT
###############################################################
