# Regenerate the 168 drawn values (12 runif columns x 13 rows, plus 12 of the 13 Age values) from R's own generator. Base R only.
# The derived columns are checked by replay.py. Exits non-zero on any mismatch.
pub <- read.csv("PeerJ-2026-PMC13064673-10.7717--peerj.21122-nsclc-blood-markers.csv",
                check.names = FALSE, encoding = "UTF-8")
rows <- pub[pub$sheet_row >= 256 & pub$sheet_row <= 268, ]

# column, 0-based stream offset, a, b (value = a + b * u), printed decimals
cols <- list(
  list("WBC", 6767, 4, 6, 2), list("NEUT", 7267, 2, 5, 2), list("LY", 7767, 1, 2, 2),
  list("MOMO", 8267, 0.2, 0.6, 2), list("HGB", 8767, 110, 50, 0), list("PLT", 9267, 100, 200, 0),
  list("CRP", 9767, 0.1, 9.9, 2), list("ALB", 10267, 35, 15, 0), list("CHO", 10767, 150, 100, 0),
  list("HBDH", 11767, 100, 150, 0), list("ALP", 12267, 40, 80, 0),
  list("tumor diameter", 13589, 1, 14, 1))

set.seed(123)
u <- runif(13602)
ok <- 0; n <- 0
for (cl in cols) {
  name <- cl[[1]]; off <- cl[[2]]; a <- cl[[3]]; b <- cl[[4]]; dec <- cl[[5]]
  g <- a + b * u[(off + 1):(off + 13)]                       # R indices are 1-based
  printed <- floor(g * 10^dec + 0.5 + 1e-7) / 10^dec          # rounded half up, as printed
  hit <- abs(printed - rows[[name]]) < 1e-9
  cat(sprintf("%s: %d of 13 reproduced\n", name, sum(hit)))
  ok <- ok + sum(hit); n <- n + 13
}
# Age: a separate run of the same seed, normals by inversion; ID 260 prints 82 where 61 + 10 z = 83.93, not claimed
set.seed(123)
z <- rnorm(272)
g <- 61 + 10 * z[260:272]
printed <- floor(g + 0.5 + 1e-7)
hit <- abs(printed - rows[["Age"]]) < 1e-9
cat(sprintf("Age: %d of 13 reproduced (%d not claimed: %s)\n", sum(hit), sum(!hit),
            paste(sprintf("ID %d published %g, 61 + 10 z = %.2f", rows$ID[!hit], rows$Age[!hit], g[!hit]), collapse = "; ")))
ok <- ok + sum(hit); n <- n + sum(hit)

cat(sprintf("\n%d of %d claimed values reproduced in R.\n", ok, n))
quit(status = if (ok == n) 0 else 1)
