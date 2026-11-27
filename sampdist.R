# sampdist.R: sampling distribution of the estimated crossing ratio (Table A2)
# Reads the per-sample output (out2/cellsA.csv, out2/repsA*) written by sim2_crossing.R.
# Run by copy and paste into the R console from the study folder.
c <- read.csv("out2/cellsA.csv")
f <- list.files("out2", pattern = "^repsA", full.names = TRUE)
r <- do.call(rbind, lapply(f, function(x) read.csv(gzfile(x))[, c("cell", "cr", "lb")]))
sel <- subset(c, dist == "normal" & K == 5 & pattern == 1 & nA == nB & nA %in% c(30, 100, 300, 1000) &
                 ((delta == 0.2 & sdr %in% c(2, 1.5, 1.25)) | (delta == 0.5 & sdr == 1.5)))
out <- do.call(rbind, lapply(seq_len(nrow(sel)), function(i) {
  s <- sel[i, ]; x <- r$cr[r$cell == s$cell]; lb <- r$lb[r$cell == s$cell]
  q <- quantile(x, c(.05, .5, .95), type = 1)
  data.frame(delta = s$delta, sdr = s$sdr, pop_cr = round(s$pop_cr, 2), n = s$nA,
             p05 = round(q[1], 2), median = round(q[2], 2), p95 = ifelse(is.finite(q[3]), round(q[3], 2), Inf),
             share_inf = round(mean(!is.finite(x)), 3), lb_le_pop = round(mean(lb <= s$pop_cr), 3), reps = length(x))
}))
out <- out[order(out$pop_cr, out$n), ]
write.csv(out, "out2/sampling_distribution.csv", row.names = FALSE)
print(out, row.names = FALSE)
