# Reference values of the tests in tests/reference.rs.
# SKAT 2.2.5; run in this folder.
library(SKAT)
read <- function(f) as.matrix(read.table(f))
X <- read("ex_data_x"); Z <- read("ex_data_z"); y <- read("ex_data_yb")[, 1]
grid <- 0:10 / 10

obj <- SKAT_Null_Model(y ~ X, out_type = "D")
SKAT(Z, obj, r.corr = c(0.1, 0.3, 0.5, 0.7, 0.9), method = "optimal")$p.value
SKAT(Z, obj, r.corr = grid, method = "optimal")$p.value
SKAT(Z, obj, method = "SKATO")$p.value

# strong signal: carriers of variants 10 to 19 become cases
y_strong <- ifelse(rowSums(Z[, 10:19]) > 0, 1, y)
obj <- SKAT_Null_Model(y_strong ~ X, out_type = "D")
SKAT(Z, obj, r.corr = grid, method = "optimal")$p.value

# small sample: every tenth individual
i <- seq(1, 2000, 10); ys <- y[i]; Xs <- X[i, ]
obj <- SKAT_Null_Model_MomentAdjust(ys ~ Xs, is_kurtosis_adj = FALSE)
SKAT(Z[i, ], obj, r.corr = grid, method = "optimal.adj")$p.value
obj <- SKAT_Null_Model(ys ~ Xs, out_type = "D") # with 10,000 simulated traits
SKAT(Z[i, ], obj, r.corr = grid, method = "optimal.adj")$p.value
