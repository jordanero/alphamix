# Coding-only counterpart of synonymous_figure.R.
# Inputs are exported by the "Conditioned on being coding" notebook section.
library(tidyverse)
library(cowplot)

figures_dir <- '.'
input_dir <- Sys.getenv('NS_CODING_INPUT_DIR', unset = figures_dir)
output_dir <- Sys.getenv('NS_CODING_OUTPUT_DIR', unset = figures_dir)

read_output <- function(filename, required) {
    path <- file.path(input_dir, filename)
    if (!file.exists(path)) stop('Missing coding-only notebook output: ', path)
    result <- readr::read_csv(path, show_col_types = FALSE)
    missing <- setdiff(required, names(result))
    if (length(missing)) stop(filename, ': missing columns ', paste(missing, collapse = ', '))
    result
}

theme_Publication <- function(base_size = 11) {
    theme_bw(base_size = base_size) +
        theme(
            panel.border = element_blank(),
            axis.line = element_line(colour = 'black'),
            panel.grid.minor = element_blank(),
            legend.position = 'bottom',
            legend.direction = 'horizontal',
            legend.box = 'vertical',
            legend.key.size = grid::unit(0.5, 'cm'),
            plot.margin = grid::unit(c(10, 5, 5, 5), 'mm')
        )
}

# Parse bounds rather than relying on pandas' interval-string formatting.
interval_bounds <- function(x) {
    matches <- stringr::str_match(
        x, '^\\s*[\\[(]\\s*([^,]+),\\s*([^\\])]+)[\\])]\\s*$'
    )
    tibble(lower = as.numeric(matches[, 2]), upper = as.numeric(matches[, 3]))
}

bin_color_mapping <- c(
    'MAF < 0.005' = '#377EB8',
    '0.005 <= MAF < 0.05' = '#984EA3',
    'MAF >= 0.05' = '#E41A1C'
)

coarse_bin <- function(x) {
    bounds <- interval_bounds(x)
    value <- case_when(
        near(bounds$upper, .005) ~ names(bin_color_mapping)[1],
        near(bounds$lower, .005) & near(bounds$upper, .05) ~ names(bin_color_mapping)[2],
        near(bounds$lower, .05) ~ names(bin_color_mapping)[3],
        TRUE ~ NA_character_
    )
    if (anyNA(value)) stop('Unrecognized MAF stratum: ', paste(unique(x[is.na(value)]), collapse = ', '))
    # Older notebook exports used right-closed point bins, while fitted models
    # used left-closed strata. Mapping labels cannot repair that membership.
    if (any(startsWith(x, '('))) warning(
        'Point summaries contain right-closed MAF bins. Regenerate with right=False ',
        'and a final edge above 0.5 to match the regression strata.', call. = FALSE
    )
    factor(value, levels = names(bin_color_mapping))
}

heatmap_data <- read_output(
    'non_synonymous_coding_eur_afr_maf_props.csv',
    c('eur_maf_bin', 'afr_maf_bin', 'non_synonymous', 'n')
)
fine_edges <- c(0, .002, .005, .05, .1, .17, .26, .38, .5)
fine_labels <- paste0('[', head(fine_edges, -1), ', ', tail(fine_edges, -1), ')')
# The notebook's original right=False export excludes MAF=0.5. Show that
# honestly; updated exports whose last upper edge exceeds 0.5 include it.
fine_bounds <- interval_bounds(c(heatmap_data$afr_maf_bin, heatmap_data$eur_maf_bin))
if (any(fine_bounds$upper > .5, na.rm = TRUE)) fine_labels[8] <- '[0.38, 0.5]'
fine_bin <- function(x) {
    index <- match(interval_bounds(x)$lower, head(fine_edges, -1))
    if (anyNA(index)) stop('Unrecognized heatmap MAF bin.')
    factor(index, levels = seq_len(8), labels = fine_labels)
}

heatmap_data <- heatmap_data %>%
    mutate(
        afr_bin_index = match(interval_bounds(afr_maf_bin)$lower, head(fine_edges, -1)),
        eur_bin_index = match(interval_bounds(eur_maf_bin)$lower, head(fine_edges, -1)),
        afr_maf_bin = fine_bin(afr_maf_bin),
        eur_maf_bin = fine_bin(eur_maf_bin)
    ) %>%
    filter(afr_bin_index > 1 | eur_bin_index > 1, n > 0, !is.na(non_synonymous)) %>%
    mutate(proportion_label = sprintf('%.1f%%', 100 * non_synonymous))

box_offset <- .44
grid_plot <- ggplot(heatmap_data, aes(eur_maf_bin, afr_maf_bin, fill = non_synonymous)) +
    geom_tile(colour = 'black') +
    geom_text(aes(label = proportion_label), size = 2.8) +
    coord_equal() +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    scale_fill_distiller(palette = 'RdYlBu', labels = scales::label_percent(accuracy = 1)) +
    guides(fill = guide_legend(
        title = 'Proportion of coding SNPs\nthat are non-synonymous',
        position = 'right', direction = 'vertical'
    )) +
    labs(x = 'European MAF bin', y = 'African MAF bin') +
    theme_bw(base_size = 11) +
    theme(
        axis.line = element_blank(), panel.border = element_blank(),
        panel.grid = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    ) +
    annotate('rect', xmin = .5, xmax = 2 + box_offset, ymin = 1.5, ymax = 8.5,
             fill = NA, colour = '#377EB8', linewidth = 1.5) +
    annotate('rect', xmin = 3 - box_offset, xmax = 3 + box_offset, ymin = 1.5, ymax = 8.5,
             fill = NA, colour = '#984EA3', linewidth = 1.5) +
    annotate('rect', xmin = 4 - box_offset, xmax = 8.5, ymin = 1.5, ymax = 8.5,
             fill = NA, colour = '#E41A1C', linewidth = 1.5)

read_predictions <- function(population, conditioning_column) {
    result <- read_output(
        paste0('ns_coding_', population, '_maf_logistic_predictions.csv'),
        c('p_non_synonymous', 'ci_lower', 'ci_upper', 'log_maf', 'query')
    ) %>% filter(query != 'index==index')
    queries <- c(
        paste0(conditioning_column, ' < .005'),
        paste0('.005 <= ', conditioning_column, ' < .05'),
        paste0('.05 <= ', conditioning_column)
    )
    index <- match(result$query, queries)
    if (anyNA(index)) stop('Unrecognized regression query in ', population, ' predictions.')
    result %>% mutate(
        MAF = exp(log_maf),
        stratum = factor(names(bin_color_mapping)[index], levels = names(bin_color_mapping))
    ) %>% arrange(stratum, MAF)
}

read_points <- function(population, other_population, maf_column, bin_column) {
    read_output(
        paste0('prop_ns_coding_by_', population, '_maf_', other_population, '_maf_stratified.csv'),
        c(maf_column, bin_column, 'non_synonymous')
    ) %>%
        filter(.data[[bin_column]] != 'all') %>%
        transmute(
            MAF = .data[[maf_column]],
            p_non_synonymous = non_synonymous,
            stratum = coarse_bin(.data[[bin_column]])
        )
}

afr_predictions <- read_predictions('afr', 'MAF_eur70346')
eur_predictions <- read_predictions('eur', 'MAF_afr_unadmixed')
afr_points <- read_points('afr', 'eur', 'MAF_afr_unadmixed', 'eur_maf_bin')
eur_points <- read_points('eur', 'afr', 'MAF_eur70346', 'afr_maf_bin')

# Use both fitted confidence bands when choosing the shared plotting range.
y_limits <- range(c(
    afr_predictions$ci_lower, afr_predictions$ci_upper,
    eur_predictions$ci_lower, eur_predictions$ci_upper,
    afr_points$p_non_synonymous, eur_points$p_non_synonymous
), finite = TRUE)
if (y_limits[1] <= 0 || y_limits[2] > 1) stop('Invalid probability range for log-scale panels.')

logistic_panel <- function(predictions, points, population, other_population, linetype) {
    # Keep both endpoints and thin the vector paths used to draw the fit and band.
    plot_predictions <- predictions %>%
        group_by(stratum) %>%
        slice(round(seq(1, n(), length.out = min(1000L, n())))) %>%
        ungroup()
    ggplot(plot_predictions, aes(MAF, p_non_synonymous, colour = stratum, fill = stratum)) +
        geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = .25, colour = NA) +
        geom_point(data = points, size = 1.5, alpha = .5) +
        geom_line(linetype = linetype) +
        scale_x_log10() +
        scale_y_log10(labels = scales::label_percent(accuracy = 1)) +
        coord_cartesian(ylim = y_limits) +
        scale_colour_manual(values = bin_color_mapping, drop = FALSE) +
        scale_fill_manual(values = bin_color_mapping, drop = FALSE) +
        guides(
            colour = guide_legend(title = paste0(other_population, '\nMAF'), nrow = 2, byrow = TRUE),
            fill = guide_legend(title = paste0(other_population, '\nMAF'), nrow = 2, byrow = TRUE)
        ) +
        labs(x = paste(population, 'MAF'), y = 'Probability that a coding SNP\nis non-synonymous') +
        theme_Publication()
}

afr_plot <- logistic_panel(afr_predictions, afr_points, 'African', 'European', 'solid')
eur_plot <- logistic_panel(eur_predictions, eur_points, 'European', 'African', 'dashed')
row2 <- plot_grid(
    afr_plot + theme(legend.position = 'none'), eur_plot + theme(legend.position = 'none'),
    nrow = 1, labels = c('b', 'c')
)
row3 <- plot_grid(get_legend(afr_plot), get_legend(eur_plot), nrow = 1)
combined <- plot_grid(grid_plot, row2, row3, ncol = 1, labels = 'a',
                      rel_heights = c(.7, .43, .095))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(output_dir, 'non_synonymous_coding_grid.pdf'), combined,
       width = 180, height = 180, units = 'mm', bg = 'white')
