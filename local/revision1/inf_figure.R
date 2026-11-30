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

MAIN_POINT_ESTIMATE <- 0.9608306748172475


#### supplementary figure using random effects meta analysis across traits ----
pmix_params_varying_w_inf <- data.table::fread(file.path(figure_inputs, 'inf_joint_w_unconstrained.alpha_mix_varying_w.txt'), data.table = F) %>%
    dplyr::filter(w != 1)

w_hat_inf <- 0.94786
loss_plot <- pmix_params_varying_w_inf %>%
    ggplot(aes(x = w, y = loss_point_estimate)) +
    #geom_ribbon(aes(ymin = loss_lower, ymax = loss_upper), fill = 'grey70') +
    geom_line() +
    theme_Publication() +
    labs(y = 'Weighted Scaled MSE', x = 'w (mixture weight)') +
    geom_vline(aes(xintercept = w_hat_inf), color = 'blue') +
    geom_vline(aes(xintercept = MAIN_POINT_ESTIMATE), color = 'red')

alpha_plot <- pmix_params_varying_w_inf %>%
    dplyr::mutate(ci_low = alpha_mean - 1.96* alpha_se, ci_upp = alpha_mean + 1.96 * alpha_se) %>%
    ggplot(aes(x = w, y = alpha_mean)) +
    geom_ribbon(aes(ymin = ci_low, ymax = ci_upp), fill = 'grey70') +
    geom_line() +
    theme_Publication() +
    labs(x = 'w (mixture weight)', y = TeX("$\\alpha_{mix}$")) +
    geom_vline(aes(xintercept = w_hat_inf), color = 'blue') +
    geom_vline(aes(xintercept = MAIN_POINT_ESTIMATE), color = 'red') +
    theme(axis.title.y =element_text(size=13))

combined <- cowplot::plot_grid(
    loss_plot,
    alpha_plot,
    nrow = 1,
    labels = c('a', 'b')
)

ggsave(
    file.path(figure_outputs, 'inf_fig.pdf'),
    combined,
    width = 180,
    height = 80,
    units = 'mm'
)
