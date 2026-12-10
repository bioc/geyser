#' @title exp_plot
#'
#' @description Internal Shiny wrapper around geyser_boxplot
#'
#' @keywords internal
#' @import SummarizedExperiment
#' @import ggplot2
#' 
.exp_plot <- function(input, rse, data_source_name) {
  if (length(input$features) < 1 || length(input$groupings) < 1) {
    showModal(modalDialog(
      title = "Box Plot Error",
      "Have you specified at least one grouping and one feature?",
      easyClose = TRUE,
      footer = NULL
    ))
    stop()
  }
  
  # Call the exported worker function
  res <- geyser_boxplot(
    rse = rse,
    features = input$features,
    groupings = input$groupings,
    slot = if (!is.null(input$slot)) input$slot else "counts",
    feature_col = if (!is.null(input$feature_col)) input$feature_col else "row names",
    color_by = if (!is.null(input$color_by)) input$color_by else "",
    label_by = if (!is.null(input$label_by)) input$label_by else "",
    expression_scale = if (!is.null(input$expression_scale)) input$expression_scale else TRUE,
    point_size = if (!is.null(input$point_size)) input$point_size else 1.5,
    show_points = if (!is.null(input$show_points)) input$show_points else TRUE,
    color_palette = if (!is.null(input$color_palette)) input$color_palette else "okabe",
    subset_rows = input$table_rows_selected,
    data_source_name = data_source_name,
    facet_ncol = if (!is.null(input$facet_ncol)) input$facet_ncol else 1
  )
  
  # Calculate grouping length for Shiny plot sizing
  grouping_length <- length(unique(res$data$geyser_group))
  
  list(
    plot = res$plot,
    grouping_length = grouping_length
  )
}

#' @title Generate Geyser Box Plot (for both Command Line and App)
#'
#' @description Generates the expression box plot directly from a SummarizedExperiment object, 
#' returning the ggplot object, the underlying data, and the code to recreate it.
#'
#' @param rse SummarizedExperiment object
#' @param features Character vector of features to plot
#' @param groupings Character vector of colData columns to group by
#' @param slot Character, assay name to use (default: 'counts')
#' @param feature_col Character, column in rowData to match features, or 'row names' (default: 'row names')
#' @param color_by Character, colData column to color by (default: '')
#' @param label_by Character, colData column to label points by (default: '')
#' @param expression_scale Logical, apply log2(x + 1) scaling? (default: TRUE)
#' @param show_points Logical, show individual points? (default: TRUE)
#' #' @param show_points Numeric, point size (default: 1.5)
#' @param color_palette Character, name of color palette (default: 'okabe')
#' @param subset_rows Integer vector of row indices to subset samples (default: NULL)
#' @param data_source_name Character, name of data source for caption (default: '')
#' @param facet_ncol Integer, number of columns for facet_wrap layout (default: 1)
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{plot}: The ggplot2 object
#'   \item \code{data}: The data.frame used to construct the plot
#'   \item \code{code}: A character string of the ggplot2 code to recreate the plot from the \code{data}
#' }
#' @export
#'
#' @import SummarizedExperiment
#' @import ggplot2
#' @import pals
#' @import RColorBrewer
#' @importFrom ggbeeswarm geom_quasirandom position_quasirandom
#' @importFrom ggrepel geom_text_repel
#' @importFrom dplyr filter left_join mutate pull row_number select
#' @importFrom magrittr "%>%"
#' @importFrom tidyr all_of pivot_longer pivot_wider unite
#' @importFrom tibble rownames_to_column
#' @importFrom grDevices colorRampPalette
#' @importFrom utils head
#' @importFrom stats setNames
#' @importFrom rlang sym
geyser_boxplot <- function(rse, 
                           features, 
                           groupings, 
                           slot = 'counts', 
                           feature_col = 'row names',
                           color_by = '', 
                           label_by = '',
                           expression_scale = TRUE,
                           point_size = 1.5,
                           show_points = TRUE,
                           color_palette = 'okabe',
                           subset_rows = NULL,
                           data_source_name = '',
                           facet_ncol = 1) {
  
  if (length(features) < 1 || length(groupings) < 1) {
    stop("Must specify at least one grouping and one feature.")
  }
  
  # Match features
  if (feature_col != 'row names' && ncol(rowData(rse)) > 0) {
    feature_logical <- rowData(rse)[, feature_col] %in% features
  } else {
    feature_logical <- rownames(rse) %in% features
  }
  
  # Pull feature counts 
  pdata <- assay(rse, slot)[feature_logical, , drop = FALSE] %>%
    as.matrix() %>% 
    data.frame(check.names=FALSE) %>% 
    rownames_to_column('rse_row_id') %>% 
    pivot_longer(-rse_row_id, values_to = 'counts', names_to = 'sample_unique_id')
  
  # Create dynamic facet labels
  if (feature_col != 'row names' && ncol(rowData(rse)) > 0) {
    row_meta <- rowData(rse) %>% 
      data.frame(check.names=FALSE) %>% 
      rownames_to_column('rse_row_id') %>% 
      dplyr::select(rse_row_id, !!sym(feature_col))
    
    pdata <- pdata %>% 
      left_join(row_meta, by = 'rse_row_id') %>% 
      mutate(facet_label = paste0(.data[[feature_col]], " (", rse_row_id, ")"))
  } else {
    pdata <- pdata %>% mutate(facet_label = rse_row_id)
  }
  
  # Join with colData slot 
  pfdata <- pdata %>%
    left_join(colData(rse) %>%
                data.frame(check.names=FALSE) %>% 
                rownames_to_column('sample_unique_id') %>% 
                mutate(rowid = row_number()),
              by = 'sample_unique_id')
  
  if (!is.null(subset_rows)) {
    pfdata <- pfdata %>% filter(rowid %in% subset_rows)
  } 
  
  # log2 scaling 
  if (expression_scale) {
    pfdata$counts <- log2(pfdata$counts + 1)
    ylab_text <- paste0("log2(", slot, ")")
  } else {
    ylab_text <- slot
  }
  
  # Data Preparation
  if (length(groupings) == 1) {
    pfdata$geyser_group <- pfdata[,groupings] %>% pull(1)
  } else {
    pfdata <- pfdata %>%
      unite("geyser_group", all_of(groupings), remove = FALSE, sep = " | ")
  }
  
  if (color_by != '') {
    pfdata$geyser_color_by <- as.factor(pfdata[,color_by] %>% pull(1))
  }
  
  if (label_by != '') {
    pfdata$geyser_label_by <- pfdata[, label_by] %>% pull(1)
  }
  
  # Generate Plot
  pos <- position_quasirandom(dodge.width = 0.75) 
  
  if (color_by != '') {
    p <- ggplot(pfdata, aes(y=geyser_group, x=counts, color = geyser_color_by, group = geyser_group))
  } else {
    p <- ggplot(pfdata, aes(y=geyser_group, x=counts, group = geyser_group))
  }
  
  p <- p + geom_boxplot(alpha = 0.5, outlier.shape = NA)
  
  if (show_points) {
    p <- p + geom_quasirandom(position = pos, orientation = 'y', size = point_size)
  }
  
  if (label_by != '') {
    p <- p + geom_text_repel(
      aes(label = geyser_label_by),
      position = pos,
      max.overlaps = Inf,
      box.padding = 0.6,
      min.segment.length = 0,
      size = 3.5,
      direction = "both"
    )
  }
  
  p <- p +
    labs(caption = paste0("geyser\n", data_source_name)) +
    ylab(paste0(groupings, collapse = ' | ')) +
    xlab(ylab_text) +
    theme_linedraw(base_size = 16) +
    facet_wrap(~facet_label, ncol = facet_ncol)
  
  custom_colors <- NULL
  if (color_by != '') {
    p <- p + guides(col = guide_legend(title = color_by))
    if (!is.null(color_palette) && color_palette != 'Default') {
      the_levels <- levels(pfdata$geyser_color_by)
      num_colors <- length(the_levels)
      pals_palettes <- c("polychrome", "glasbey", "kelly",  "okabe", "watlington", "stepped", "tol", "trubetskoy")
      brewer_palettes <- c("Set1", "Set2", "Set3", "Paired", "Accent", "Dark2", "Pastel1", "Pastel2")
      unnamed_colors <- NULL
      if (color_palette %in% brewer_palettes) {
        palette_info <- RColorBrewer::brewer.pal.info[color_palette, ]
        max_colors <- palette_info$maxcolors
        if (num_colors <= max_colors) {
          if (num_colors < 3) {
            base_colors <- RColorBrewer::brewer.pal(3, color_palette)
            unnamed_colors <- head(base_colors, num_colors)
          } else {
            unnamed_colors <- RColorBrewer::brewer.pal(num_colors, color_palette)
          }
        } else {
          base_colors <- RColorBrewer::brewer.pal(max_colors, color_palette)
          color_func <- grDevices::colorRampPalette(base_colors)
          unnamed_colors <- color_func(num_colors)
        }
      } else if (color_palette %in% pals_palettes) {
        palette_func <- get(color_palette, asNamespace("pals"))
        base_colors <- palette_func(num_colors)
        if (length(base_colors) < num_colors) {
          color_func <- grDevices::colorRampPalette(base_colors)
          unnamed_colors <- color_func(num_colors)
        } else {
          unnamed_colors <- base_colors
        }
      }
      if (!is.null(unnamed_colors)) {
        custom_colors <- setNames(unnamed_colors, the_levels)
        p <- p + scale_color_manual(values = custom_colors)
      }
    }
  }
  
  # Generate Code String for reproducibility
  code_lines <- c(
    "library(ggplot2)",
    "library(ggbeeswarm)",
    "library(ggrepel)",
    "",
    "pos <- position_quasirandom(dodge.width = 0.75)",
    paste0("p <- ggplot(data, aes(y = geyser_group, x = counts, group = geyser_group",
           if (color_by != '') ", color = geyser_color_by" else "",
           ")) +"),
    "  geom_boxplot(alpha = 0.5, outlier.shape = NA)"
  )
  
  if (show_points) {
    code_lines <- c(
      code_lines, 
      paste0("p <- p + geom_quasirandom(position = pos, orientation = 'y', size = ", point_size, ")") 
    )
  }
  
  if (label_by != '') {
    code_lines <- c(code_lines,
                    "p <- p + geom_text_repel(",
                    "  aes(label = geyser_label_by),",
                    "  position = pos,",
                    "  max.overlaps = Inf,",
                    "  box.padding = 0.6,",
                    "  min.segment.length = 0,",
                    "  size = 3.5,",
                    "  direction = 'both'",
                    ")"
    )
  }
  
  code_lines <- c(code_lines,
                  "p <- p +",
                  paste0("  labs(caption = 'geyser\\n", data_source_name, "') +"),
                  paste0("  ylab('", paste0(groupings, collapse = ' | '), "') +"),
                  paste0("  xlab('", ylab_text, "') +"),
                  "  theme_linedraw(base_size = 16) +",
                  paste0("  facet_wrap(~facet_label, ncol = ", facet_ncol, ")")
  )
  
  if (color_by != '') {
    code_lines <- c(code_lines, paste0("p <- p + guides(col = guide_legend(title = '", color_by, "'))"))
    if (!is.null(custom_colors)) {
      color_vec_str <- paste0("c(", paste(paste0("'", names(custom_colors), "' = '", custom_colors, "'"), collapse = ", "), ")")
      code_lines <- c(code_lines, paste0("p <- p + scale_color_manual(values = ", color_vec_str, ")"))
    }
  }
  
  code_str <- paste(code_lines, collapse = "\n")
  
  return(list(
    plot = p,
    data = pfdata,
    code = code_str
  ))
}