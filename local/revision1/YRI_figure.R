figure_inputs <- Sys.getenv('ALPHAMIX_PLOT_INPUTS', unset = '.')
figure_outputs <- Sys.getenv('ALPHAMIX_PLOT_OUTPUTS', unset = '.')

library(tidyverse)
library(cowplot)
library(latex2exp)
library(ggthemes)

# Corrected YRI-only fit for Supplementary Figure 17.
yri_dir <- figure_inputs
profile <- read_tsv(
    file.path(yri_dir, 'yri_corrected_w_unconstrained.alpha_mix_varying_w.txt'),
    show_col_types = FALSE
)
yri_fit <- read_tsv(
    file.path(yri_dir, 'yri_corrected_w_unconstrained.alpha_mix.txt'),
    show_col_types = FALSE
)
yri_point_estimate <- yri_fit$w_point_estimate
MAIN_POINT_ESTIMATE <- 0.9608306748172475

# Match the original YRI panel styling in chapter_3_figures/figure_4.R.
theme_Publication <- function(base_size = 11, base_family = 'sans') {
    theme_foundation(base_size = base_size, base_family = base_family) +
        theme_bw() +
        theme(
            plot.title = element_text(face = 'bold', size = rel(1.2), hjust = .5,
                                      margin = margin(0, 0, 20, 0)),
            text = element_text(),
            panel.background = element_rect(colour = NA),
            plot.background = element_rect(colour = NA),
            panel.border = element_rect(colour = NA),
            axis.title = element_text(size = rel(1)),
            axis.title.y = element_text(angle = 90, vjust = 2),
            axis.title.x = element_text(vjust = -.2),
            axis.text = element_text(),
            axis.line.x = element_line(colour = 'black'),
            axis.line.y = element_line(colour = 'black'),
            axis.ticks = element_line(),
            panel.grid.minor = element_blank(),
            legend.key = element_rect(colour = NA),
            legend.position = 'bottom',
            legend.direction = 'horizontal',
            legend.box = 'vertical',
            legend.key.size = grid::unit(.5, 'cm'),
            plot.margin = grid::unit(c(10, 5, 5, 5), 'mm'),
            strip.background = element_rect(colour = '#f0f0f0', fill = '#f0f0f0'),
            strip.text = element_text(face = 'bold')
        )
}

loss_plot <- ggplot(profile, aes(w, loss_point_estimate)) +
    geom_line() +
    theme_Publication() +
    labs(y = 'Weighted Scaled MSE', x = 'w (mixture weight)') +
    geom_vline(xintercept = MAIN_POINT_ESTIMATE, colour = 'red') +
    geom_vline(xintercept = yri_point_estimate, colour = 'blue')

alpha_plot <- profile %>%
    mutate(alpha_lower = alpha_mean - 1.96 * alpha_se,
           alpha_upper = alpha_mean + 1.96 * alpha_se) %>%
    ggplot(aes(w, alpha_mean)) +
    geom_ribbon(aes(ymin = alpha_lower, ymax = alpha_upper), alpha = .25) +
    geom_line() +
    theme_Publication() +
    labs(x = 'w (mixture weight)', y = TeX('$\\alpha_{mix}$')) +
    geom_vline(xintercept = MAIN_POINT_ESTIMATE, colour = 'red') +
    geom_vline(xintercept = yri_point_estimate, colour = 'blue') +
    theme(axis.title.y = element_text(size = 13))

combined <- plot_grid(loss_plot, alpha_plot, nrow = 1, labels = c('a', 'b'))
figures_dir <- figure_outputs
ggsave(file.path(figures_dir, 'yri_fig.pdf'), combined, width = 180, height = 80, units = 'mm')
