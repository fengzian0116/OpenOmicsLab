# After lab("install", 5), run the CPU labs from the repository root.
# 安装好第五章环境后从仓库根目录复跑，在 R 中核对 Python 输出。
source("lab.R", encoding="UTF-8")
local({
  out <- lab("run", 5)
  tab <- function(...) read.csv(file.path(out, ...), stringsAsFactors = FALSE)
  ref <- tab("md", "dt1.csv")
  alt <- tab("md", "dt4.csv")
  err <- function(x) max(abs(x$total_kJ_mol - x$total_kJ_mol[1])) / x$kinetic_kJ_mol[1]
  # Floating-point time stamps can differ after summing different step sizes.
  # 不同步长累加后末位可能不同，按原测试的 1e-10 ps 容差分别核对计划时间。
  times <- (0:50) * .02
  stopifnot(nrow(ref) == 51L, nrow(alt) == 51L,
            max(abs(ref$time_ps - times)) < 1e-10, max(abs(alt$time_ps - times)) < 1e-10,
            err(ref) < err(alt), err(alt) < .01)
  ranks <- tab("similarity", "ranking.csv")
  stopifnot(nrow(ranks) == 11L, !anyDuplicated(ranks$id), ranks$id[1] == "butanol",
            abs(ranks$score[1] - 7/12) < 1e-10, sum(ranks$rank != ranks$alt_rank) == 2L)
  best <- function(x) {
    stopifnot(all(as.logical(x$converged)), all(is.finite(x$total_Eh)))
    x$r_A[which.min(x$total_Eh)]
  }
  stopifnot(best(tab("h2", "coarse.csv")) == .75, best(tab("h2", "fine.csv")) == .71)
  message("PASS: aligned MD times, two changed ranks and both H2 minima.")
})
