# 生存木の例。実行方法: Rscript survival_tree_flchain.R [出力先ディレクトリ]
# 使用データ: survival パッケージに収録された flchain。
library(survival)

args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args)) args[[1L]] else "."
stopifnot(dir.exists(output_dir))

data(flchain, package = "survival")
observations <- data.frame(
  futime = flchain$futime,
  death = flchain$death,
  age = flchain$age,
  sex = as.integer(flchain$sex == "M"),
  flc = flchain$kappa + flchain$lambda
)
stopifnot(all(complete.cases(observations)))
predictors <- c("age", "sex", "flc")
horizon <- 5 * 365.25

set.seed(2026L, kind = "Mersenne-Twister", sample.kind = "Rejection")
train_rows <- sample.int(nrow(observations), floor(0.75 * nrow(observations)))
train <- observations[train_rows, ]
test <- observations[-train_rows, ]

# 追跡時刻をそろえ、親ノードのリスク集合とイベント数を一度だけ計算する。
logrank_risk_sets <- function(data) {
  time_order <- order(data$futime)
  same_time <- rle(data$futime[time_order])$lengths
  end <- cumsum(same_time)
  start <- end - same_time + 1L
  death <- data$death[time_order]
  event_count <- diff(c(0, cumsum(death)[end]))
  has_event <- event_count > 0L
  end <- end[has_event]
  start <- start[has_event]
  event_count <- event_count[has_event]
  at_risk <- nrow(data) - start + 1L
  variance_weight <- numeric(length(at_risk))
  use <- at_risk > 1L
  variance_weight[use] <- event_count[use] * (at_risk[use] - event_count[use]) /
    (at_risk[use]^2 * (at_risk[use] - 1L))
  list(order = time_order, death = death, start = start, end = end,
       at_risk = at_risk, event_count = event_count, variance_weight = variance_weight)
}

logrank_score <- function(left, risk) {
  left_in_time_order <- left[risk$order]
  left_before <- c(0L, cumsum(left_in_time_order))
  left_deaths <- c(0, cumsum(left_in_time_order * risk$death))
  left_at_risk <- sum(left) - left_before[risk$start]
  left_events <- left_deaths[risk$end + 1L] - left_deaths[risk$start]
  u <- sum(left_events - risk$event_count * left_at_risk / risk$at_risk)
  v <- sum(risk$variance_weight * left_at_risk * (risk$at_risk - left_at_risk))
  if (v > 0) u^2 / v else -Inf
}

grow_tree <- function(data, depth = 0L, id = 1L, max_depth = 2L,
                      min_n = 250L, min_events = 30L) {
  n <- nrow(data)
  events <- sum(data$death)
  node <- list(id = id, n = n, events = events)
  if (depth >= max_depth || n < 2L * min_n || events < 2L * min_events) return(node)

  risk <- logrank_risk_sets(data)
  candidates <- lapply(predictors, function(variable) {
    x <- data[[variable]]
    x_order <- order(x)
    x_sorted <- x[x_order]
    left_events <- cumsum(data$death[x_order])
    k <- which(diff(x_sorted) > 0)
    k <- k[k >= min_n & n - k >= min_n &
             left_events[k] >= min_events & events - left_events[k] >= min_events]
    # 隣り合う異なる値の中点を閾値とする。
    cutoff <- (x_sorted[k] + x_sorted[k + 1L]) / 2
    score <- vapply(cutoff, function(c) logrank_score(x <= c, risk), numeric(1L))
    data.frame(variable = rep(variable, length(cutoff)), cutoff = cutoff, score = score)
  })
  candidates <- do.call(rbind, candidates)
  if (!nrow(candidates)) return(node)
  best <- candidates[which.max(candidates$score), ]
  if (best$score <= 0) return(node)

  left <- data[[best$variable]] <= best$cutoff
  reference <- survdiff(Surv(futime, death) ~ left, data = data)$chisq
  stopifnot(isTRUE(all.equal(best$score, reference, tolerance = 1e-10)))
  c(node, list(variable = best$variable, cutoff = best$cutoff, score = best$score,
               left = grow_tree(data[left, ], depth + 1L, 2L * id, max_depth, min_n, min_events),
               right = grow_tree(data[!left, ], depth + 1L, 2L * id + 1L, max_depth, min_n, min_events)))
}

predict_leaf <- function(tree, data) {
  if (is.null(tree$variable)) return(rep.int(tree$id, nrow(data)))
  left <- data[[tree$variable]] <= tree$cutoff
  ids <- integer(nrow(data))
  ids[left] <- predict_leaf(tree$left, data[left, ])
  ids[!left] <- predict_leaf(tree$right, data[!left, ])
  ids
}

fit_km <- function(data, ids) {
  lapply(split(data, ids), function(leaf) survfit(Surv(futime, death) ~ 1, data = leaf))
}

print_tree <- function(tree, indent = "") {
  if (is.null(tree$variable)) {
    cat(sprintf("%sLeaf %d: n = %d, deaths = %d\n", indent, tree$id, tree$n, tree$events))
    return(invisible(NULL))
  }
  cat(sprintf("%sNode %d: %s <= %.10g (log-rank = %.4f; n = %d, deaths = %d)\n",
              indent, tree$id, tree$variable, tree$cutoff, tree$score, tree$n, tree$events))
  print_tree(tree$left, paste0(indent, "  L "))
  print_tree(tree$right, paste0(indent, "  R "))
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
  n_train = as.integer(table(train_leaf)[leaf_ids]),
  events_train = as.integer(tapply(train$death, train_leaf, sum)[leaf_ids]),
  s5_train = vapply(km_train, survival_at_horizon, numeric(1L)),
  n_test = as.integer(table(test_leaf)[leaf_ids]),
  events_test = as.integer(tapply(test$death, test_leaf, sum)[leaf_ids]),
  s5_test = vapply(km_test[leaf_ids], survival_at_horizon, numeric(1L)),
  row.names = NULL
)

cat(sprintf("Total n = %d; training n = %d; test n = %d\n",
            nrow(observations), nrow(train), nrow(test)))
print_tree(tree)
cat("\n5-year Kaplan-Meier survival estimates by leaf\n")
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
  years <- 365.25
  time_limit <- 10
  rule <- function(node) {
    switch(node$variable,
           age = bquote(bold(Age) <= bold(.(node$cutoff))),
           sex = "Sex = female",
           flc = bquote(bold(FLC) <= bold(.(node$cutoff))))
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
    grid::grid.roundrect(node$x, node$y, 0.175, 0.067, r = grid::unit(1.4, "mm"),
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
  tick_x <- grid::unit(seq(0, time_limit, by = 2.5), "native")
  tick_style <- grid::gpar(col = muted, fontsize = 11, fontface = "bold")
  grid::grid.rect(gp = grid::gpar(fill = "#FBFCFD", col = NA))
  grid::grid.segments(0, tick_y, 1, tick_y, gp = grid::gpar(col = guide))
  grid::grid.segments(grid::unit(5, "native"), 0, grid::unit(5, "native"), 1,
                      gp = grid::gpar(col = edge, lty = 3))

  for (key in ids) {
    fit <- km_train[[key]]
    end <- min(max(fit$time) / years, time_limit)
    show <- fit$time / years <= end
    grid::grid.lines(c(0, rep(fit$time[show] / years, each = 2), end),
                     rep(c(1, fit$surv[show]), each = 2),
                     default.units = "native",
                     gp = grid::gpar(col = colors[[key]], lwd = 2.2, lty = line_types[[key]]))
    if (end >= 5) {
      s5 <- summary(fit, times = 5 * years)$surv
      grid::grid.points(5, s5, default.units = "native", pch = 19, size = grid::unit(1.5, "mm"),
                        gp = grid::gpar(col = colors[[key]]))
    }
  }

  grid::grid.rect(gp = grid::gpar(fill = NA, col = edge, lwd = 0.75))
  grid::grid.segments(tick_x, 0, tick_x, grid::unit(-1.1, "mm"), gp = grid::gpar(col = edge))
  grid::grid.segments(0, tick_y, grid::unit(-1.1, "mm"), tick_y, gp = grid::gpar(col = edge))
  grid::grid.text(c("0", "2.5", "5", "7.5", "10"), tick_x, grid::unit(-3.6, "mm"), gp = tick_style)
  grid::grid.text(paste0(seq(0, 100, 25), "%"), grid::unit(-2.1, "mm"), tick_y,
                  just = "right", gp = tick_style)
  grid::popViewport()
  grid::grid.text("Survival probability", 0.022, 0.319, rot = 90,
                  gp = grid::gpar(fontsize = 11, fontface = "bold"))
  grid::grid.text("Years since baseline", 0.537, 0.047,
                  gp = grid::gpar(fontsize = 12, fontface = "bold"))
  grid::popViewport()
}

pdf(file.path(output_dir, "survival_tree_flchain.pdf"), width = 8.4, height = 6.2,
    family = "Helvetica", useDingbats = FALSE)
tryCatch(draw_example(), finally = invisible(dev.off()))

png(file.path(output_dir, "survival_tree_flchain.png"), width = 8.4, height = 6.2,
    units = "in", res = 180)
tryCatch(draw_example(), finally = invisible(dev.off()))
