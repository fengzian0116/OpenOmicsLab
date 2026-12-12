# Independent base R lesson / 独立示例，无需先运行基础课。
# Rscript --vanilla 03-spatial/advanced.R
local({
  out <- file.path("results", "advanced", "03-spatial")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_table <- function(x, filename) write.csv(x, file.path(out, filename), row.names = FALSE)
  set.seed(3301)
  # User settings / 可调参数。Exact enumeration grows rapidly / 穷举开销随人数快速上升。
  per_group <- 6L
  sections_each <- 2L
  side <- 10L
  extra_gradient <- 0.60
  stopifnot(per_group %in% 3:8, sections_each %in% 1:5, side %in% 6:25,
            is.finite(extra_gradient), extra_gradient >= 0)

  # Two sections from the same person share a gradient strength.
  # 同一人的多张切片共享梯度强度。各切片共享坐标范围，不能跨片连边。
  donors <- data.frame(donor = sprintf("D%02d", seq_len(2 * per_group)),
                       group = rep(c("control", "case"), each = per_group))
  latent <- 0.55 + rnorm(nrow(donors), sd = 0.28) +
            extra_gradient * (donors$group == "case")
  grid <- expand.grid(x = seq_len(side), y = seq_len(side))
  gradient <- as.numeric(scale(grid$x))
  pieces <- lapply(seq_len(nrow(donors)), function(i) {
    do.call(rbind, lapply(seq_len(sections_each), function(j) {
      id <- paste0(donors$donor[i], "-S", j)
      # Standardized feature score. Both groups have the same expected section mean.
      # 模拟连续特征得分。不同组的期望切片均值相同。
      score <- (latent[i] + rnorm(1, sd = 0.08)) * gradient + rnorm(nrow(grid))
      data.frame(donor = donors$donor[i], group = donors$group[i], section = id,
                 spot = paste0(id, "-", seq_len(nrow(grid))), grid, score = score)
    }))
  })
  spots <- do.call(rbind, pieces)
  save_table(spots, "spots.csv")

  # Keep all graph construction local to a section / 建图函数拒绝多张切片。
  make_edges <- function(d, diagonal = FALSE) {
    if (length(unique(d$section)) != 1L) stop("Build one graph per section")
    if (anyDuplicated(d[c("x", "y")])) stop("Duplicate position in section")
    stopifnot(all(is.finite(d$x)), all(is.finite(d$y)), !anyDuplicated(d$spot),
              all(d$x == round(d$x)), all(d$y == round(d$y)))
    offsets <- expand.grid(dx = -1:1, dy = -1:1)
    steps <- abs(offsets$dx) + abs(offsets$dy)
    offsets <- offsets[if (diagonal) steps > 0 else steps == 1, ]
    id <- paste(d$x, d$y)
    edges <- do.call(rbind, lapply(seq_len(nrow(offsets)), function(i) {
      to <- match(paste(d$x + offsets$dx[i], d$y + offsets$dy[i]), id)
      data.frame(from = which(!is.na(to)), to = to[!is.na(to)])
    }))
    if (any(tabulate(edges$from, nbins = nrow(d)) == 0)) stop("Isolated spot")
    stopifnot(!any(edges$from == edges$to),
              setequal(paste(edges$from, edges$to), paste(edges$to, edges$from)))
    edges
  }
  moran <- function(score, edges) {
    z <- score - mean(score)
    if (!all(is.finite(z)) || sum(z^2) == 0) stop("Missing or constant feature")
    length(z) / nrow(edges) * sum(z[edges$from] * z[edges$to]) / sum(z^2)
  }

  # Compute both graph definitions and one shuffled control for each section.
  # 每张切片分别计算四邻接、八邻接及一次打乱表达的负对照。
  groups <- split(spots, spots$section)
  sections <- do.call(rbind, lapply(groups, function(d) {
    stopifnot(length(unique(d$donor)) == 1, length(unique(d$group)) == 1)
    four <- make_edges(d)
    eight <- make_edges(d, TRUE)
    data.frame(section = d$section[1], donor = d$donor[1], group = d$group[1],
               n = nrow(d), edges4 = nrow(four), edges8 = nrow(eight),
               average = mean(d$score), primary = moran(d$score, four),
               diagonal = moran(d$score, eight), shuffled = moran(sample(d$score), four))
  }))
  save_table(sections, "sections.csv")
  # Give every donor one vote even if several sections are present.
  # 每位供者先在自己的切片内平均，供者间等权。
  means <- aggregate(cbind(average, primary, diagonal, shuffled) ~ donor + group, sections, mean)
  means <- means[order(means$donor), ]
  save_table(means, "donors.csv")

  # Exact two-sided test. Enumerate ALL assignments, observed assignment included.
  # 穷举等规模的供者分组，包含原分组。禁止把切片当作独立样本传入。
  exact_test <- function(d, column) {
    if (anyDuplicated(d$donor)) stop("Repeated donor in group test")
    stopifnot(!anyNA(d), setequal(d$group, c("control", "case")), all(table(d$group) >= 2))
    y <- d[[column]]
    case <- which(d$group == "case")
    stopifnot(length(y) == nrow(d), all(is.finite(y)))
    difference <- function(ids) mean(y[ids]) - mean(y[-ids])
    observed <- difference(case)
    perm <- combn(nrow(d), length(case), FUN = difference)
    extreme <- sum(abs(perm) >= abs(observed) - 1e-12)
    data.frame(measure = column, case_minus_control = observed, extreme = extreme,
               assignments = length(perm), p_two_sided = extreme / length(perm))
  }
  tests <- do.call(rbind, lapply(c("primary", "diagonal", "shuffled", "average"), function(key) {
    exact_test(means, key)
  }))
  save_table(tests, "tests.csv")
  # Sensitivity only. Never choose whom to exclude by the resulting effect.
  # 逐人留一检查只用于描述稳定性，不凭结果选择性删除供者。
  influence <- do.call(rbind, lapply(means$donor, function(id) {
    d <- means[means$donor != id, ]
    delta <- with(d, mean(primary[group == "case"]) - mean(primary[group == "control"]))
    data.frame(omitted = id, case_minus_control = delta, change = delta - tests$case_minus_control[1])
  }))
  save_table(influence, "leave-one-out.csv")
  # Primary analysis should be invariant to a common offset or scale change.
  # 给整张切片加常数或整体缩放不应改变 Moran's I。
  one <- groups[[1]]
  e <- make_edges(one)
  stopifnot(abs(moran(one$score, e) - moran(5 + 3 * one$score, e)) < 1e-10,
            all(sections$edges4 == 4 * side * (side - 1)),
            all(sections$edges8 == sections$edges4 + 4 * (side - 1)^2),
            all(tests$assignments == choose(2 * per_group, per_group)),
            nrow(means) == 2 * per_group, all(tests$p_two_sided > 0 & tests$p_two_sided <= 1))
  # Negative tests / 故意破坏数据，确认脚本会拒绝输入。
  reject <- function(expr) tryCatch({ force(expr); "MISSED" }, error = conditionMessage)
  bad <- c(cross_section = reject(make_edges(rbind(one, groups[[2]]))),
           duplicate = reject(make_edges(rbind(one, one[1, ]))),
           constant = reject(moran(rep(1, nrow(one)), e)),
           extra_donor_row = reject(exact_test(rbind(means, means[1, ]), "primary")))
  stopifnot(!any(bad == "MISSED"))
  save_table(data.frame(problem = names(bad), reason = bad), "rejected-inputs.csv")

  draw <- function() {
    pdf(file.path(out, "sections.pdf"), width = 10, height = 8)
    on.exit(dev.off())
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 2))
    limit <- max(abs(spots$score))
    pal <- hcl.colors(41, palette = "Blue-Red 3")
    for (g in c("control", "case")) {
      d <- groups[[which(sections$group == g)[1]]]
      image(seq_len(side), seq_len(side), matrix(d$score, side), zlim = c(-limit, limit),
            ylim = c(side+.5, .5), asp = 1, xlab = "x (grid)", ylab = "y (grid)", col = pal,
            main = paste(g, d$section[1]), xaxt = "n")
      axis(1, unique(round(seq(1, side, length.out = 5))))
      mtext(sprintf("Score: blue = %.1f, white = 0, red = %.1f", -limit, limit), side = 3,
            cex = .72, line = .15)
    }
    cols <- c(control = "#00675F", case = "#AD4E23")
    limits <- extendrange(c(sections$primary, sections$diagonal), f = .1)
    x <- seq_len(nrow(means))
    plot(x, means$primary, type = "n", ylim = limits, xaxt = "n", main = "Sections and donor means",
         xlab = "", ylab = "Moran's I, four neighbors")
    axis(1, x, means$donor, cex.axis = .72, las = 2)
    strip <- match(sections$donor, means$donor)
    points(strip, sections$primary, col = "grey45", pch = 1)
    points(x, means$primary, col = cols[means$group], pch = 16, cex = 1.1)
    mtext("Open = section     Filled = donor average", side = 1, line = 2.8, cex = .76)
    plot(means$primary, means$diagonal, xlim = limits, ylim = limits,
         main = "Change the neighborhood", xlab = "Four neighbors", ylab = "Eight neighbors",
         col = cols[means$group], pch = 16, cex = 1.15)
    abline(a = 0, b = 1, col = "grey45", lty = 2)
    legend("topleft", names(cols), col = cols, pch = 16, bty = "n", cex = .85)
  }
  draw()
  writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
  print(tests, row.names = FALSE)
  message("OK: ", out)
})
