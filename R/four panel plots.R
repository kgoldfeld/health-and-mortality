library(cmdstanr)
library(posterior)
library(data.table)
library(ggplot2)
library(patchwork)

#--------------------------------------------------
# Helper to summarize posterior draws by threshold
#--------------------------------------------------
summ_curve <- function(mat, ipos = 0:(ncol(mat) - 1)) {
    qs <- apply(mat, 2, quantile, probs = c(0.025, 0.975))
    data.table(
      ipos  = ipos,
      mean  = colMeans(mat),
      lower = qs[1, ],
      upper = qs[2, ]
    )
  }

#--------------------------------------------------
# Extract posterior draws
#--------------------------------------------------

four_panel <- function(fit) {
  eta0_draws   <- as_draws_matrix(fit$draws("eta_0"))
  eta1_draws   <- as_draws_matrix(fit$draws("eta_1"))
  delta_draws  <- as_draws_matrix(fit$draws("delta"))
  
  death0_draws <- as.numeric(as_draws_matrix(fit$draws("death_0")))
  death1_draws <- as.numeric(as_draws_matrix(fit$draws("death_1")))
  delta_death_draws <- as.numeric(as_draws_matrix(fit$draws("delta_death")))
  
  # Survival probabilities
  surv0_draws <- 1 - death0_draws
  surv1_draws <- 1 - death1_draws
  
  #--------------------------------------------------
  # Derived posterior draws for Panel B
  # P(Y <= y | survived to 24 weeks)
  #--------------------------------------------------
  
  cond0_draws <- sweep(eta0_draws, 1, surv0_draws, "/")
  cond1_draws <- sweep(eta1_draws, 1, surv1_draws, "/")
  
  #--------------------------------------------------
  # Summaries for plotting
  #--------------------------------------------------
  
  joint_dt <- rbindlist(list(
    summ_curve(eta0_draws)[, arm := "Usual care"],
    summ_curve(eta1_draws)[, arm := "KSC"]
  ))
  
  cond_dt <- rbindlist(list(
    summ_curve(cond0_draws)[, arm := "Usual care"],
    summ_curve(cond1_draws)[, arm := "KSC"]
  ))
  
  delta_dt <- summ_curve(delta_draws)
  
  death_dt <- rbindlist(list(
    data.table(
      arm = "Usual care",
      mean = mean(death0_draws),
      lower = quantile(death0_draws, 0.025),
      upper = quantile(death0_draws, 0.975)
    ),
    data.table(
      arm = "KSC",
      mean = mean(death1_draws),
      lower = quantile(death1_draws, 0.025),
      upper = quantile(death1_draws, 0.975)
    )
  ))
  
  # Optional ordering
  death_dt[, arm := factor(arm, levels = c("Usual care", "KSC"))]
  joint_dt[, arm := factor(arm, levels = c("Usual care", "KSC"))]
  cond_dt[, arm := factor(arm, levels = c("Usual care", "KSC"))]
  
  # Panel title size
  panel_title_size <- 11.5
  
  #--------------------------------------------------
  # Panel A: Death probability
  #--------------------------------------------------
  
  pA <- ggplot(death_dt, aes(x = arm, y = mean)) +
    geom_point(size = 2.8) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.075) +
    labs(
      title = "A. Mortality by treatment strategy",
      x = NULL
    ) +
    coord_cartesian(ylim = c(0, max(death_dt$upper) * 1.1)) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = panel_title_size),
      legend.position = "none"
    )
  
  q <- quantile(delta_death_draws, c(0.025, 0.975))
  
  pA <- pA +
    labs(
      subtitle = sprintf(
        "Difference: %.1f pp (95%% CrI: %.1f to %.1f)",
        100 * mean(delta_death_draws),
        100 * q[1],
        100 * q[2]
      ),
      y = expression(P(S == 0))
    )
  
  #--------------------------------------------------
  # Panel B: Conditional probability among survivors
  # (mean curves only; add ribbons if you want)
  #--------------------------------------------------
  
  pB <- ggplot(cond_dt, aes(x = ipos, y = mean, linetype = arm)) +
    geom_line(linewidth = 0.9) +
    labs(
      title = "B. Symptom burden among survivors",
      x = "IPOS threshold, y",
      y = expression(P(Y <= y ~ "|" ~ S == 1))
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = panel_title_size),
      legend.title = element_blank(),
      legend.position = "bottom"
    )
  
  # If you later want credible bands for Panel B, use:
  # + geom_ribbon(aes(ymin = lower, ymax = upper, fill = arm),
  #               alpha = 0.15, linetype = 0)
  
  #--------------------------------------------------
  # Panel C: Joint probability
  #--------------------------------------------------
  
  pC <- ggplot(joint_dt, aes(x = ipos, y = mean, linetype = arm)) +
    geom_line(linewidth = 0.9) +
    labs(
      title = "C. Probability of being alive with IPOS \u2264 y (joint probability)",
      x = "IPOS threshold, y",
      y = expression(P(S == 1, Y <= y))
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = panel_title_size),
      legend.title = element_blank(),
      legend.position = "bottom"
    )
  
  #--------------------------------------------------
  # Panel D: Treatment contrast with 95% credible interval
  #--------------------------------------------------
  
  pD <- ggplot(delta_dt, aes(x = ipos, y = mean)) +
    geom_hline(yintercept = 0, linetype = 2) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.18) +
    geom_line(linewidth = 0.9) +
    labs(
      title = "D. Treatment difference in joint probability",
      x = "IPOS threshold, y",
      y = expression(Delta(y))
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = panel_title_size)
    )
  
  #--------------------------------------------------
  # Assemble four-panel figure
  #--------------------------------------------------
  
  four_panel_bayes <- (pA | pB) / (pC | pD) +
    plot_annotation(
      # title = "Bayesian posterior summaries for survival and symptom burden",
      theme = theme(plot.title = element_text(face = "bold", size = 14))
    )
  
  four_panel_bayes
}
  

fourpanel <- four_panel(fit)

ggsave(filename = "fourpanel.eps", plot = fourpanel, width = 7, height = 5, scale = 1.7)

#### Conceptual two panel-plot for paper

two_panel <- function(fit) {
  eta0_draws   <- as_draws_matrix(fit$draws("eta_0"))
  eta1_draws   <- as_draws_matrix(fit$draws("eta_1"))
  delta_draws  <- as_draws_matrix(fit$draws("delta"))
  
  death0_draws <- as.numeric(as_draws_matrix(fit$draws("death_0")))
  death1_draws <- as.numeric(as_draws_matrix(fit$draws("death_1")))
  delta_death_draws <- as.numeric(as_draws_matrix(fit$draws("delta_death")))
  
  # Survival probabilities
  surv0_draws <- 1 - death0_draws
  surv1_draws <- 1 - death1_draws
  
  #--------------------------------------------------
  # Derived posterior draws for Panel B
  # P(Y <= y | survived to 24 weeks)
  #--------------------------------------------------
  
  cond0_draws <- sweep(eta0_draws, 1, surv0_draws, "/")
  cond1_draws <- sweep(eta1_draws, 1, surv1_draws, "/")
  
  #--------------------------------------------------
  # Summaries for plotting
  #--------------------------------------------------
  
  joint_dt <- rbindlist(list(
    summ_curve(eta0_draws)[, arm := "Usual care"],
    summ_curve(eta1_draws)[, arm := "KSC"]
  ))
  
  cond_dt <- rbindlist(list(
    summ_curve(cond0_draws)[, arm := "Usual care"],
    summ_curve(cond1_draws)[, arm := "KSC"]
  ))
  
  delta_dt <- summ_curve(delta_draws)
  
  death_dt <- rbindlist(list(
    data.table(
      arm = "Usual care",
      mean = mean(death0_draws),
      lower = quantile(death0_draws, 0.025),
      upper = quantile(death0_draws, 0.975)
    ),
    data.table(
      arm = "KSC",
      mean = mean(death1_draws),
      lower = quantile(death1_draws, 0.025),
      upper = quantile(death1_draws, 0.975)
    )
  ))
  
  # Optional ordering
  death_dt[, arm := factor(arm, labels = c("Treatment A", "Treatment B"))]
  joint_dt[, arm := factor(arm, labels = c("Treatment A", "Treatment B"))]
  cond_dt[, arm := factor(arm, labels = c("Treatment A", "Treatment B"))]
  
  
  #--------------------------------------------------
  # Panel C: Joint probability
  #--------------------------------------------------
  
  pC <- ggplot(joint_dt, aes(x = ipos, y = mean, linetype = arm)) +
    geom_line(linewidth = 0.9) +
    labs(
      title = "A. Probability of being alive at 24 weeks with IPOS \u2264 y",
      x = "IPOS threshold, y",
      y = "Probability"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.title = element_blank(),
      legend.position = "bottom"
    )
  
  #--------------------------------------------------
  # Panel D: Treatment contrast with 95% credible interval
  #--------------------------------------------------
  
  pD <- ggplot(delta_dt, aes(x = ipos, y = mean)) +
    geom_hline(yintercept = 0, linetype = 2) +
    # geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.18) +
    geom_line(linewidth = 0.9) +
    labs(
      title = "B. Difference in joint probability",
      x = "IPOS threshold, y",
      y = "Difference in probability"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold")
    )
  
  #--------------------------------------------------
  # Assemble four-panel figure
  #--------------------------------------------------
  
  two_panel_bayes <- (pC | pD) +
    plot_annotation(
      theme = theme(plot.title = element_text(face = "bold", size = 14))
    )
  
  two_panel_bayes
}


twopanel <- two_panel(fit)

ggsave(filename = "fourpanel.eps", plot = fourpanel, width = 7, height = 5, scale = 1.7)


