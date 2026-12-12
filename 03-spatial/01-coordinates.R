# One artificial section with square grid coordinates / 建立一张模拟方格切片。
set.seed(301)
out <- file.path("results", "03-spatial")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_table <- function(x, file) write.csv(x, file.path(out, file), row.names = FALSE)
loc <- expand.grid(x = 1:20, y = 1:16)
loc$barcode <- sprintf("S%03d", seq_len(nrow(loc)))
loc$in_tissue <- with(loc, ((x - 10.5) / 10)^2 + ((y - 8.5) / 8)^2 <= 1)
# Define smooth mixtures of three source profiles / 三种不同来源的 RNA 比例平滑变化。
d2 <- function(cx, cy) (loc$x - cx)^2 + (loc$y - cy)^2
p <- exp(-cbind(A = d2(5, 6), B = d2(15, 6), C = d2(10, 13)) / 42)
p <- p / rowSums(p)
save_table(data.frame(barcode = loc$barcode, p), "answer-key.csv")
# Each profile sums to one, so p is an RNA fraction / 参考谱各列和为 1。
genes <- c(paste0("Band", 1:60), paste0("Base", 1:120))
ref <- matrix(1, nrow = length(genes), ncol = 3, dimnames = list(genes, colnames(p)))
for (j in 1:3) ref[1:20 + (j - 1) * 20, j] <- 9
ref <- sweep(ref, 2, colSums(ref), "/")
save_table(data.frame(gene = genes, ref), "reference.csv")
depth <- rlnorm(nrow(loc), log(1600), 0.3)
depth[!loc$in_tissue] <- 40
depth[c(70, 110, 130)] <- 90
lambda <- sweep(ref %*% t(p), 2, depth, "*")
counts <- matrix(rpois(length(lambda), lambda), nrow = nrow(ref),
                 dimnames = list(genes, loc$barcode))
save_table(data.frame(gene = genes, counts), "counts.csv")
save_table(loc[sample(nrow(loc)), ], "positions.csv")

# A deliberate row shuffle above makes positional joins fail / 拒绝按行号直接拼接。
align_spots <- function(counts, loc) {
  stopifnot(is.numeric(counts), all(is.finite(counts)), all(counts >= 0),
            all(counts == round(counts)), !is.null(rownames(counts)), !is.null(colnames(counts)),
            !anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)),
            all(c("barcode", "x", "y", "in_tissue") %in% names(loc)),
            !anyNA(loc), !anyDuplicated(loc$barcode), !anyDuplicated(loc[c("x", "y")]),
            is.logical(loc$in_tissue), all(is.finite(loc$x)), all(is.finite(loc$y)),
            setequal(colnames(counts), loc$barcode))
  loc <- loc[match(colnames(counts), loc$barcode), ]
  rownames(loc) <- loc$barcode
  loc
}

counts <- as.matrix(read.csv(file.path(out, "counts.csv"), row.names = 1, check.names = FALSE))
loc <- align_spots(counts, read.csv(file.path(out, "positions.csv")))
loc$total <- colSums(counts)
loc$genes <- colSums(counts > 0)
loc$pass <- with(loc, in_tissue & total >= 300 & genes >= 80)
save_table(loc, "qc.csv")
spe <- SpatialExperiment::SpatialExperiment(
  assays = list(counts = counts), colData = S4Vectors::DataFrame(loc),
  spatialCoords = as.matrix(loc[c("x", "y")]), sample_id = "section1"
)
saveRDS(spe, file.path(out, "section.rds"))
stopifnot(identical(colnames(spe), loc$barcode), sum(spe$pass) > 20)
