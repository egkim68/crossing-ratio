# scale_example.R
# Revision analysis: crossing ratio for the five Big Five scale scores (bfi, psychTools).
# Each scale is the sum of five six-category items (reverse-keyed items recoded), scores 5 to 30.
# Run by copy and paste into the R console after setting the working folder to the study folder.

source("crossing_ratio.R")
out_dir <- "out2"; dir.create(out_dir, showWarnings = FALSE)
data(bfi, package = "psychTools")
bfi <- bfi[!is.na(bfi$age) & bfi$age >= 18, ]

scales <- list(Agreeableness = c("-A1", "A2", "A3", "A4", "A5"),
               Conscientiousness = c("C1", "C2", "C3", "-C4", "-C5"),
               Extraversion = c("-E1", "-E2", "E3", "E4", "E5"),
               Neuroticism = c("N1", "N2", "N3", "N4", "N5"),
               Openness = c("O1", "-O2", "O3", "O4", "-O5"))
score <- function(items) {
  m <- sapply(items, function(it) {
    rev <- startsWith(it, "-"); v <- bfi[[sub("^-", "", it)]]
    if (rev) 7 - v else v
  })
  ifelse(rowSums(is.na(m)) == 0, rowSums(m), NA)   # complete responses only
}
groups <- list(gender = ifelse(bfi$gender == 2, "B", "A"),
               age    = ifelse(bfi$age >= 30, "B", "A"),
               degree = ifelse(bfi$education >= 4, "B", "A"))

res <- do.call(rbind, lapply(names(scales), function(sc) {
  y <- score(scales[[sc]])
  do.call(rbind, lapply(names(groups), function(g) {
    gr <- groups[[g]]; ok <- !is.na(y) & !is.na(gr)
    r <- crossing_ratio(y[ok], gr[ok], seed = 606, categories = 5:30)
    tt <- t.test(y[ok][gr[ok] == "B"], y[ok][gr[ok] == "A"])
    data.frame(scale = sc, grouping = g, nA = r$n[["A"]], nB = r$n[["B"]],
               categories = length(r$categories), mean_diff = round(r$mean_difference, 3),
               p_t = signif(tt$p.value, 3), cr = round(r$crossing_ratio, 2),
               lb = round(r$lower_bound, 2), reading = r$reading)
  }))
}))
write.csv(res, file.path(out_dir, "scale_example.csv"), row.names = FALSE)
print(res, row.names = FALSE)
