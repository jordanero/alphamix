figure_inputs <- Sys.getenv('ALPHAMIX_PLOT_INPUTS', unset = '.')
figure_outputs <- Sys.getenv('ALPHAMIX_PLOT_OUTPUTS', unset = '.')

require(tidyverse)
require(cowplot)
require(latex2exp)

theme_Publication <- function(base_size=11, base_family="sans") {
    library(grid)
    library(ggthemes)
    (theme_foundation(base_size=base_size, base_family=base_family) +
            theme_bw() +
            theme(plot.title = element_text(face = "bold",
                                            size = rel(1.2), hjust = 0.5, margin = margin(0,0,20,0)),
                  text = element_text(),
                  panel.background = element_rect(colour = NA),
                  plot.background = element_rect(colour = NA),
                  panel.border = element_rect(colour = NA),
                  #axis.title = element_text(face = "bold",size = rel(1)),
                  axis.title = element_text(size = rel(1)),
                  axis.title.y = element_text(angle=90,vjust =2),
                  axis.title.x = element_text(vjust = -0.2),
                  axis.text = element_text(),
                  axis.line.x = element_line(colour="black"),
                  axis.line.y = element_line(colour="black"),
                  axis.ticks = element_line(),
                  #panel.grid.major = element_line(colour="#f0f0f0"),
                  panel.grid.minor = element_blank(),
                  legend.key = element_rect(colour = NA),
                  legend.position = "bottom",
                  legend.direction = "horizontal",
                  legend.box = "vetical",
                  legend.key.size= unit(0.5, "cm"),
                  #legend.margin = unit(0, "cm"),
                  #legend.title = element_text(size = rel(1), face="italic"),
                  plot.margin=unit(c(10,5,5,5),"mm"),
                  strip.background=element_rect(colour="#f0f0f0",fill="#f0f0f0"),
                  strip.text = element_text(face="bold")
            ))

}

MAIN_POINT_ESTIMATE <- 0.6351738408915977

#### main fig ----

pmix_params_varying_w <- data.table::fread(file.path(figure_inputs, 'joint_w_unconstrained.alpha_mix_varying_w.txt'), data.table = F)

# Panel b compares jackknife mean losses for all four models.
NULL_VALUE <- 1.196359945298289
loss_df <- data.frame(
    params = c('$\\alpha=0$', '$\\alpha_{eas}$', '$\\alpha_{afr}$', '$\\alpha_{mix}$'),
    loss = c(NULL_VALUE,
             pmix_params_varying_w$loss_mean[pmix_params_varying_w$w == 0],
             pmix_params_varying_w$loss_mean[pmix_params_varying_w$w == 1],
             1.126017882773314) / NULL_VALUE) %>%
    dplyr::mutate(
        params = factor(params, levels = params)
    )

LOSS_LOWER_AXIS_LIMIT <- 0.75
loss_plot <- pmix_params_varying_w %>%
    dplyr::mutate(loss_lower = loss_point_estimate - 1.96 * loss_se, loss_upper = loss_point_estimate + 1.96 * loss_se) %>%
    dplyr::mutate(loss_point_estimate = loss_point_estimate / NULL_VALUE) %>%
    ggplot(aes(x = w, y = loss_point_estimate)) +
    #geom_ribbon(aes(ymin = loss_lower, ymax = loss_upper), fill = 'grey70') +
    geom_line() +
    theme_Publication() +
    labs(y = 'Weighted Scaled MSE', x = 'w (mixture weight)') +
    geom_vline(aes(xintercept = MAIN_POINT_ESTIMATE), color = 'red') +
    lims(y = c(LOSS_LOWER_AXIS_LIMIT, 1))

loss_bars <- loss_df %>%
    ggplot(aes(x = params, y = loss)) +
    #geom_col(color = 'black') +
    geom_point() +
    theme_Publication() +
    scale_x_discrete(labels = TeX) +
    labs(y = 'Weighted scaled MSE', x = 'Model') +
    lims(y = c(LOSS_LOWER_AXIS_LIMIT, 1))



alpha_plot <- pmix_params_varying_w %>%
    dplyr::mutate(alpha_lower = alpha_mean - 1.96 * alpha_se, alpha_upper = alpha_mean + 1.96 * alpha_se) %>%
    ggplot(aes(x = w, y = alpha_mean)) +
    geom_ribbon(aes(ymin = alpha_lower, ymax = alpha_upper), fill = 'grey70') +
    geom_line() +
    theme_Publication() +
    labs(x = 'w (mixture weight)', y = TeX("$\\alpha_{mix}$")) +
    geom_vline(aes(xintercept = MAIN_POINT_ESTIMATE), color = 'red') +
    theme(axis.title.y =element_text(size=13))

combined <- cowplot::plot_grid(
    loss_plot,
    loss_bars,
    alpha_plot,
    nrow = 1,
    labels = c('a', 'b', 'c')
)

ggsave(
    file.path(figure_outputs, 'figure_eas.pdf'),
    combined,
    width = 180,
    height = 70,
    units = 'mm'
)

# Reported tests use the full-data estimates and jackknife SEs.
eas_w <- 0.6352341924540524
eas_w_se <- 0.17506879082107324
eur_w <- 0.9608306748172475
eur_w_se <- 0.103789608110797
print(c(
    eas_w_vs_zero = 2 * pnorm(abs(eas_w / eas_w_se), lower.tail = FALSE),
    eas_w_vs_eur = 2 * pnorm(abs((eas_w - eur_w) / sqrt(eas_w_se^2 + eur_w_se^2)),
                             lower.tail = FALSE)
))

#
##### supplementary table ----
pmix_params_varying_w %>%
    dplyr::select(w, alpha_point_estimate, alpha_se, loss_point_estimate, loss_se) %>%
    mutate(across(where(is.numeric), ~ format(round(., 14), scientific = FALSE))) %>%
    readr::write_csv(file.path(figure_outputs, 'alpha_mix_stats_eas.csv'))
