# Coding-only counterpart of synonymous_figure_2.R.
# For the exact MLE and null-model comparison, export this additional CSV:
# pd.DataFrame({"null_loglik": [null_fit.llf], "w_mle": [w_mle.x],
#               "mle_loglik": [mle_l]}).to_csv(
#     ".../data/download/ns_coding_p_mix_fit_summary.csv", index=False)
# Without it, the figure explicitly uses the grid maximum and omits the null.
library(tidyverse)
library(cowplot)

figures_dir <- '.'
input_dir <- Sys.getenv('NS_CODING_INPUT_DIR', unset = figures_dir)
output_dir <- Sys.getenv('NS_CODING_OUTPUT_DIR', unset = figures_dir)

theme_Publication <- function(base_size = 11) {
    theme_bw(base_size = base_size) +
        theme(
            panel.border = element_blank(),
            axis.line = element_line(colour = 'black'),
            panel.grid.minor = element_blank(),
            plot.margin = grid::unit(c(10, 5, 5, 5), 'mm')
        )
}

# The notebook currently exports the same grid under two filenames.
grid_names <- c(
    'ns_coding_p_mix_params_ge.002_in_either_afr_eur.csv',
    'coding_ns_p_mix_params_ge.002_in_either_afr_eur.csv'
)
grid_paths <- file.path(input_dir, grid_names)
grid_paths <- grid_paths[file.exists(grid_paths)]
if (!length(grid_paths)) stop('Missing coding-only mixture-weight grid in ', input_dir)
read_grid <- function(path) {
    result <- readr::read_csv(path, show_col_types = FALSE, name_repair = 'unique_quiet')
    columns <- c('w', 'l', 'beta', 'beta_se')
    if (!all(columns %in% names(result))) stop('Missing mixture-grid columns in ', path)
    result %>% select(all_of(columns)) %>% arrange(w)
}
grid_data <- read_grid(grid_paths[1])
if (length(grid_paths) > 1 && !isTRUE(all.equal(grid_data, read_grid(grid_paths[2])))) {
    stop('The two coding-only grid exports differ; retain only the intended version.')
}
if (!nrow(grid_data) || any(!is.finite(as.matrix(grid_data))) ||
    anyDuplicated(grid_data$w) || any(grid_data$w < 0 | grid_data$w > 1) ||
    any(grid_data$beta_se < 0)) stop('Invalid mixture-weight grid.')
if (!all(c(0, 1) %in% grid_data$w)) stop('The grid must contain w=0 and w=1.')
grid_data <- grid_data %>% mutate(
    beta_lower = beta - 1.96 * beta_se,
    beta_upper = beta + 1.96 * beta_se
)
best_index <- which.max(grid_data$l)
best_w <- grid_data$w[best_index]
best_loglik <- grid_data$l[best_index]
best_label <- 'w[grid]'
null_loglik <- NA_real_

summary_path <- file.path(input_dir, 'ns_coding_p_mix_fit_summary.csv')
if (file.exists(summary_path)) {
    fit_summary <- readr::read_csv(summary_path, show_col_types = FALSE)
    columns <- c('null_loglik', 'w_mle', 'mle_loglik')
    if (nrow(fit_summary) != 1 || !all(columns %in% names(fit_summary))) {
        stop('Fit summary must have one row with null_loglik, w_mle, and mle_loglik.')
    }
    if (any(!is.finite(as.matrix(fit_summary[, columns]))) ||
        fit_summary$w_mle < 0 || fit_summary$w_mle > 1 ||
        fit_summary$mle_loglik < best_loglik - 1e-4 ||
        fit_summary$null_loglik > min(grid_data$l) + 1e-4) {
        stop('Fit summary is inconsistent with the coding-only likelihood grid.')
    }
    best_w <- fit_summary$w_mle
    best_loglik <- fit_summary$mle_loglik
    best_label <- 'w[MLE]'
    null_loglik <- fit_summary$null_loglik
} else {
    message('No exact fit summary: plotting w_grid=', best_w,
            ' and omitting the null-model comparison. See export instructions at the top of this script.')
}

comparison <- tibble(
    model = c('w==0', 'w==1', best_label),
    loglik = c(grid_data$l[grid_data$w == 0], grid_data$l[grid_data$w == 1], best_loglik)
)
if (is.finite(null_loglik)) {
    comparison <- bind_rows(tibble(model = 'gamma==0', loglik = null_loglik), comparison)
}
comparison <- comparison %>% mutate(model = factor(model, levels = model))
likelihood_limits <- range(c(-grid_data$l, -comparison$loglik))
padding <- max(diff(likelihood_limits) * .03, 1)
likelihood_limits <- likelihood_limits + c(-padding, padding)

loglikelihood_plot <- ggplot(grid_data, aes(w, -l)) +
    geom_line() +
    geom_vline(xintercept = best_w, colour = 'red') +
    coord_cartesian(ylim = likelihood_limits) +
    labs(x = 'w (mixture weight)', y = 'Negative log-likelihood') +
    theme_Publication()

loss_points <- ggplot(comparison, aes(model, -loglik)) +
    geom_point() +
    scale_x_discrete(labels = function(x) parse(text = x)) +
    coord_cartesian(ylim = likelihood_limits) +
    labs(x = NULL, y = 'Negative log-likelihood') +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

beta_plot <- ggplot(grid_data, aes(w, beta)) +
    geom_ribbon(aes(ymin = beta_lower, ymax = beta_upper), fill = 'grey70') +
    geom_line() +
    geom_vline(xintercept = best_w, colour = 'red') +
    labs(x = 'w (mixture weight)', y = 'Slope\n(effect of log MAF on log odds)') +
    theme_Publication()

combined <- plot_grid(loglikelihood_plot, loss_points, beta_plot,
                      nrow = 1, labels = c('a', 'b', 'c'))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(output_dir, 'non_synonymous_coding_figure_2.pdf'), combined,
       width = 180, height = 70, units = 'mm', bg = 'white')
message('Reference weight: ', best_w, ' (', best_label, ')')
