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

confusion_matrix_counts <- data.table::fread(
    file.path(figure_inputs, 'confusion_matrices.csv'),
    data.table = F
)

plot_df <- confusion_matrix_counts %>%
    transmute(
        pop,
        threshold,
        binary_pred = as.logical(as.character(binary_pred)),
        non_synonymous = as.integer(as.character(non_synonymous)),
        count) %>%
    group_by(pop, threshold) %>%
    complete(
        binary_pred = c(TRUE, FALSE),
        non_synonymous = c(1L, 0L),
        fill = list(count = 0)) %>%
    mutate(
        percentage = 100 * count / sum(count),
        label = paste0(
            if_else(non_synonymous == as.integer(binary_pred), "T", "F"),
            if_else(binary_pred, "P", "N"),
            "\n",
            sprintf("%.3f%%", percentage)
        ),
        pop = factor(pop, levels = c('eur', 'afr', 'mix'))) %>%
    ungroup()

plot <- ggplot(
    plot_df,
    aes(
        x = factor(non_synonymous, levels = c(1, 0)),
        y = factor(binary_pred, levels = c(FALSE, TRUE))
    )
) +
geom_tile(fill = "white", color = "black", linewidth = 0.5) +
geom_text(aes(label = label), size = 4, lineheight = 1.2) +
facet_grid(
    pop ~ threshold,
    labeller = labeller(
        pop = c(
            afr = "African MAF",
            eur = "European MAF",
            mix = "Mixture"
        ),
        threshold = function(x) paste0("Threshold = ", x)
    )
) +
scale_x_discrete(
    labels = c("1" = "Positive", "0" = "Negative"),
    expand = c(0, 0)
) +
scale_y_discrete(
    labels = c("FALSE" = "Negative", "TRUE" = "Positive"),
    expand = c(0, 0)
) +
coord_fixed() +
labs(x = "Actual class", y = "Predicted class") +
theme_minimal(base_size = 12) +
theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    strip.text = element_text(face = "bold"),
    strip.text.y = element_text(angle = 0),
    panel.spacing = grid::unit(1, "lines")
) + theme_Publication()

ggsave(
    file.path(figure_outputs, 'confusion_matrices.pdf'),
    plot,
    width = 180,
    height = 180,
    units = 'mm'
)

mcc <- confusion_matrix_counts %>%
    group_by(pop, threshold) %>%
    summarise(
        TP = sum(count[binary_pred & non_synonymous == 1]),
        TN = sum(count[!binary_pred & non_synonymous == 0]),
        FP = sum(count[binary_pred & non_synonymous == 0]),
        FN = sum(count[!binary_pred & non_synonymous == 1]),
        .groups = "drop"
    ) %>%
    mutate(
        MCC = (TP * TN - FP * FN) /
            sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
    )

mcc
