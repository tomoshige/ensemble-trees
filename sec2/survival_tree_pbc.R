# Rscript survival_tree_pbc.R [出力先ディレクトリ]
# データ: survival::pbc。イベントは死亡または肝移植のうち先に起きたもの。
library(survival)

args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args)) args[[1L]] else "."
stopifnot(dir.exists(output_dir))

data(pbc, package = "survival")
predictors <- c("age", "bili", "albumin", "protime", "edema")
observations <- na.omit(pbc[c("time", "status", predictors)])
observations$event <- observations$status != 0L
year_days <- 365.25
horizon_years <- 3
horizon <- horizon_years * year_days

set.seed(2026L, kind = "Mersenne-Twister", sample.kind = "Rejection")
train_rows <- sample.int(nrow(observations), floor(0.70 * nrow(observations)))
train <- observations[train_rows, ]
test <- observations[-train_rows, ]

# 固定した二群に対するログランク統計量で分割候補を比較する。
split_candidates <- function(data, variable, min_n, min_events) {
  x <- data[[variable]]
  values <- sort(unique(x))
  cutoffs <- (head(values, -1L) + tail(values, -1L)) / 2
  scores <- vapply(cutoffs, function(cutoff) {
    left <- x <= cutoff
    left_n <- sum(left)
    left_events <- sum(data$event[left])
    right_events <- sum(data$event[!left])
    if (min(left_n, nrow(data) - left_n) < min_n ||
        min(left_events, right_events) < min_events) return(-Inf)
    survdiff(Surv(time, event) ~ left, data = data, rho = 0)$chisq
  }, numeric(1L))
  data.frame(variable = rep(variable, length(cutoffs)), cutoff = cutoffs, score = scores)
}

grow_tree <- function(data, depth = 0L, id = 1L) {
  node <- list(id = id, n = nrow(data), events = sum(data$event))
  if (depth == 2L) return(node)

  candidates <- do.call(rbind, lapply(predictors, function(variable) {
    split_candidates(data, variable, min_n = 35L, min_events = 8L)
  }))
  if (!nrow(candidates)) return(node)
  best <- candidates[which.max(candidates$score), ]
  if (best$score <= 0) return(node)

  left <- data[[best$variable]] <= best$cutoff
  c(node, list(variable = best$variable, cutoff = best$cutoff, score = best$score,
               left = grow_tree(data[left, ], depth + 1L, 2L * id),
               right = grow_tree(data[!left, ], depth + 1L, 2L * id + 1L)))
}

predict_leaf <- function(tree, data) {
  if (is.null(tree$variable)) return(rep.int(tree$id, nrow(data)))
  left <- data[[tree$variable]] <= tree$cutoff
  ids <- integer(nrow(data))
  ids[left] <- predict_leaf(tree$left, data[left, ])
  ids[!left] <- predict_leaf(tree$right, data[!left, ])
  ids
}

fit_km <- function(data, leaves) {
  lapply(split(data, leaves), function(leaf) survfit(Surv(time, event) ~ 1, data = leaf))
}

print_tree <- function(node, indent = "") {
  if (is.null(node$variable)) {
    cat(sprintf("%sLeaf %d: n = %d, events = %d\n", indent, node$id, node$n, node$events))
    return(invisible(NULL))
  }
  cat(sprintf("%sNode %d: %s <= %.6g (log-rank = %.4f)\n",
              indent, node$id, node$variable, node$cutoff, node$score))
  print_tree(node$left, paste0(indent, "  L "))
  print_tree(node$right, paste0(indent, "  R "))
}

tree <- grow_tree(train)
train_leaf <- predict_leaf(tree, train)
test_leaf <- predict_leaf(tree, test)
km_train <- fit_km(train, train_leaf)
km_test <- fit_km(test, test_leaf)
leaf_ids <- names(km_train)
survival_at_horizon <- function(fit) summary(fit, times = horizon)$surv
leaf_summary <- data.frame(
  leaf = as.integer(leaf_ids),
  training_n = as.integer(table(train_leaf)[leaf_ids]),
  training_km_3y = vapply(km_train, survival_at_horizon, numeric(1L)),
  test_n = as.integer(table(test_leaf)[leaf_ids]),
  test_km_3y = vapply(km_test[leaf_ids], survival_at_horizon, numeric(1L)),
  row.names = NULL
)

cat(sprintf("Complete records: %d training; %d test\n", nrow(train), nrow(test)))
cat("Status: 0 = censored; 1 = transplant; 2 = death\n")
print(table(observations$status))
print_tree(tree)
cat("\nThree-year transplant-free survival by leaf\n")
print(leaf_summary, digits = 5, row.names = FALSE)

draw_example <- function() {
  ink <- "#182C37"
  muted <- "#536B77"
  edge <- "#A7B9C0"
  guide <- "#DFE7EA"
  ids <- names(km_train)
  colors <- setNames(c("#086582", "#1C6B51", "#A64E27", "#76528D")[seq_along(ids)], ids)
  line_types <- setNames(c(1, 2, 4, 5)[seq_along(ids)], ids)
  leaf_x <- setNames((seq_along(ids) - 0.5) / length(ids) * 0.86 + 0.07, ids)
  time_limit <- 6
  rule <- function(node) {
    labels <- c(age = "Age", bili = "Bilirubin", albumin = "Albumin",
                protime = "Prothrombin time", edema = "Edema")
    bquote(bold(.(labels[[node$variable]])) <= .(node$cutoff))
  }

  grid::grid.newpage()
  grid::pushViewport(grid::viewport(gp = grid::gpar(fontfamily = "sans", col = ink)))

  position <- function(node, depth = 0L) {
    if (is.null(node$variable)) {
      node$x <- leaf_x[[as.character(node$id)]]
    } else {
      node$left <- position(node$left, depth + 1L)
      node$right <- position(node$right, depth + 1L)
      node$x <- mean(c(node$left$x, node$right$x))
    }
    node$y <- 0.932 - 0.142 * depth
    node
  }

  draw_branches <- function(node) {
    if (is.null(node$variable)) return(invisible(NULL))
    child_x <- c(node$left$x, node$right$x)
    top <- function(child) child$y + if (is.null(child$variable)) 0.0405 else 0.0335
    child_top <- c(top(node$left), top(node$right))
    junction_y <- node$y - 0.066
    grid::grid.segments(node$x, node$y, node$x, junction_y, gp = grid::gpar(col = edge))
    grid::grid.segments(child_x[1L], junction_y, child_x[2L], junction_y,
                        gp = grid::gpar(col = edge))
    grid::grid.segments(child_x, junction_y, child_x, child_top,
                        gp = grid::gpar(col = edge))
    draw_branches(node$left)
    draw_branches(node$right)
  }

  draw_node <- function(node) {
    if (is.null(node$variable)) {
      key <- as.character(node$id)
      color <- colors[[key]]
      grid::grid.roundrect(node$x, node$y, 0.181, 0.081, r = grid::unit(1.4, "mm"),
                           gp = grid::gpar(fill = adjustcolor(color, alpha.f = 0.075), col = color))
      grid::grid.segments(node$x - 0.067, node$y + 0.014, node$x - 0.040, node$y + 0.014,
                          gp = grid::gpar(col = color, lwd = 2, lty = line_types[[key]]))
      grid::grid.text(paste("Leaf", key), node$x + 0.013, node$y + 0.014,
                      gp = grid::gpar(col = color, fontsize = 13, fontface = "bold"))
      grid::grid.text(sprintf("n = %s", format(node$n, big.mark = ",")), node$x, node$y - 0.016,
                      gp = grid::gpar(col = muted, fontsize = 11))
      return(invisible(NULL))
    }
    box_width <- if (node$variable == "protime") 0.302 else 0.231
    grid::grid.roundrect(node$x, node$y, box_width, 0.067, r = grid::unit(1.4, "mm"),
                         gp = grid::gpar(fill = "#F0F4F6", col = edge))
    grid::grid.text(rule(node), node$x, node$y,
                    gp = grid::gpar(fontsize = 13, fontface = "bold"))
    draw_node(node$left)
    draw_node(node$right)
  }
  placed <- position(tree)
  draw_branches(placed)
  draw_node(placed)
  grid::grid.segments(0.075, 0.571, 0.970, 0.571, gp = grid::gpar(col = guide, lwd = 0.8))

  grid::pushViewport(grid::viewport(x = 0.537, y = 0.319, width = 0.865, height = 0.383,
                                     xscale = c(0, time_limit), yscale = c(0, 1), clip = "off"))
  tick_y <- grid::unit(seq(0, 1, by = 0.25), "native")
  time_ticks <- seq(0, time_limit, by = 1.5)
  tick_x <- grid::unit(time_ticks, "native")
  tick_style <- grid::gpar(col = muted, fontsize = 11, fontface = "bold")
  grid::grid.rect(gp = grid::gpar(fill = "#FBFCFD", col = NA))
  grid::grid.segments(0, tick_y, 1, tick_y, gp = grid::gpar(col = guide))
  grid::grid.segments(grid::unit(horizon_years, "native"), 0,
                      grid::unit(horizon_years, "native"), 1,
                      gp = grid::gpar(col = edge, lty = 3))

  for (key in ids) {
    fit <- km_train[[key]]
    times <- fit$time / year_days
    end <- min(max(times), time_limit)
    show <- times <= end
    grid::grid.lines(c(0, rep(times[show], each = 2), end),
                     rep(c(1, fit$surv[show]), each = 2),
                     default.units = "native",
                     gp = grid::gpar(col = colors[[key]], lwd = 2.2, lty = line_types[[key]]))
    if (end >= horizon_years) {
      grid::grid.points(horizon_years, survival_at_horizon(fit),
                        default.units = "native", pch = 19, size = grid::unit(1.5, "mm"),
                        gp = grid::gpar(col = colors[[key]]))
    }
  }

  grid::grid.rect(gp = grid::gpar(fill = NA, col = edge, lwd = 0.75))
  grid::grid.segments(tick_x, 0, tick_x, grid::unit(-1.1, "mm"), gp = grid::gpar(col = edge))
  grid::grid.segments(0, tick_y, grid::unit(-1.1, "mm"), tick_y, gp = grid::gpar(col = edge))
  grid::grid.text(as.character(time_ticks), tick_x, grid::unit(-3.6, "mm"), gp = tick_style)
  grid::grid.text(paste0(seq(0, 100, 25), "%"), grid::unit(-2.1, "mm"), tick_y,
                  just = "right", gp = tick_style)
  grid::popViewport()
  grid::grid.text("Transplant-free survival", 0.022, 0.319, rot = 90,
                  gp = grid::gpar(fontsize = 11, fontface = "bold"))
  grid::grid.text("Years since enrollment", 0.537, 0.047,
                  gp = grid::gpar(fontsize = 12, fontface = "bold"))
  grid::popViewport()
}

pdf(file.path(output_dir, "survival_tree_pbc.pdf"), width = 8.4, height = 6.2,
    family = "Helvetica", useDingbats = FALSE)
tryCatch(draw_example(), finally = invisible(dev.off()))

png(file.path(output_dir, "survival_tree_pbc.png"), width = 8.4, height = 6.2,
    units = "in", res = 180)
tryCatch(draw_example(), finally = invisible(dev.off()))
