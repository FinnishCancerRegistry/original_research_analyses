# =============================================================================
# Plotting helpers: shared theme, facet labeller and forest plot
# =============================================================================

library(data.table)
library(ggplot2)
library(ggnewscale)
library(grid)
library(Epi)   # ci.lin()

`%||%` <- function(a, b) if (is.null(a)) b else a


# --- Shared theme used by all figures -----------------------------------------
theme_pub <- function(base_size = 16, legend_position = "right") {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid       = element_blank(),
      panel.border     = element_blank(),
      axis.line        = element_line(colour = "black"),
      axis.text        = element_text(size = base_size - 2),
      axis.title       = element_text(size = base_size, face = "bold"),
      strip.background = element_blank(),
      strip.text       = element_text(size = base_size - 1, face = "bold"),
      strip.placement  = "outside",
      legend.position  = legend_position,
      legend.text      = element_text(size = base_size - 3),
      legend.title     = element_text(size = base_size - 2, face = "bold")
    )
}

# --- Facet labeller: prefixes panels with a), b), c), ... ----------------------
tag_labeller <- function(labels) {
  lab <- as.character(labels[[1]])
  list(paste0(letters[seq_along(lab)], ") ", lab))
}

# --- Save figure as 600 dpi LZW-compressed TIFF --------------------------------
save_tiff <- function(plot, file, width, height) {
  ggsave(file, plot, device = "tiff", width = width, height = height,
         units = "in", dpi = 600, compression = "lzw")
}


# =============================================================================
# Forest plot
# =============================================================================

# Order of coefficients (top to bottom) within each model cluster
variable_order <- c(
  "primary_log",
  "sex_factorMale",
  "scr_agegroup_factor60", "scr_agegroup_factor62",
  "scr_agegroup_factor66", "scr_agegroup_factor68"
)

# Coefficient groups. Each group gets its own colour legend:
#   match       regex for the coefficient names in the group
#   label_fn    coefficient name -> legend label
#   legend_name legend title (NULL = no title)
#   colors      named colour vector, or
#   ramp        two colours to interpolate (for ordinal groups such as age)
group_config <- list(
  list(match = "^primary_log$",
       label_fn = function(v) "FIT score",
       legend_name = NULL,
       colors = c("FIT score" = "#FC8D62")),
  list(match = "^sex_factor",
       label_fn = function(v) sub("sex_factor", "", v),
       legend_name = "Sex (ref: Female)",
       colors = c("Male" = "#66C2A5")),
  list(match = "^scr_agegroup_factor",
       label_fn = function(v) sub("scr_agegroup_factor", "", v),
       legend_name = "Age (ref: 64)",
       ramp = c("#DCE9F5", "#3B6FA0"))
)

# Combine the coefficients (log-odds, 95% CI; intercept dropped) of a named list
# of models into one table
prepare_model_est <- function(models) {
  est <- rbindlist(lapply(names(models), function(nm) {
    ci <- ci.lin(models[[nm]])[-1, , drop = FALSE]
    data.table(variable = rownames(ci), ci, model = nm)
  }))
  est[, model := factor(model, levels = names(models))]
  est[]
}

build_forest_plot <- function(model_est,
                              variable_order = get("variable_order", envir = globalenv()),
                              group_config   = get("group_config",   envir = globalenv()),
                              dodge_width = 0.7, point_size = 2.5,
                              linewidth = 0.7, base_size = 16) {

  est <- copy(model_est)
  est[, variable := factor(variable, levels = rev(variable_order))]

  # Vertical position of each coefficient within its model cluster
  n_lev <- nlevels(est$variable)
  est[, x_pos := as.numeric(model) +
        (as.numeric(variable) - (n_lev + 1) / 2) * (dodge_width / n_lev)]

  # Legend key: horizontal line instead of the default vertical one
  draw_key_hline <- function(data, params, size) {
    segmentsGrob(0, 0.5, 1, 0.5,
                 gp = gpar(col = data$colour %||% "black",
                           lwd = (data$linewidth %||% linewidth) * .pt))
  }

  p <- ggplot(est, aes(y = Estimate))

  for (i in seq_along(group_config)) {
    g <- group_config[[i]]
    sub_dt <- est[grepl(g$match, variable)]
    sub_dt[, grp_label := g$label_fn(as.character(variable))]

    colors <- g$colors %||% {
      labs <- g$label_fn(grep(g$match, variable_order, value = TRUE))
      setNames(colorRampPalette(g$ramp)(length(labs)), labs)
    }

    p <- p +
      geom_point(data = sub_dt, aes(x = x_pos, colour = grp_label), size = point_size) +
      geom_linerange(data = sub_dt,
                     aes(x = x_pos, ymin = `2.5%`, ymax = `97.5%`, colour = grp_label),
                     linewidth = linewidth, key_glyph = draw_key_hline) +
      scale_colour_manual(values = colors, breaks = names(colors), name = g$legend_name,
                          guide = guide_legend(order = i))

    if (i < length(group_config)) p <- p + new_scale_colour()
  }

  p +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    scale_x_continuous(breaks = seq_len(nlevels(est$model)), labels = levels(est$model)) +
    coord_flip() +
    labs(x = NULL, y = "Estimate") +
    theme_pub(base_size) +
    theme(legend.key.size = unit(1, "lines"))
}
