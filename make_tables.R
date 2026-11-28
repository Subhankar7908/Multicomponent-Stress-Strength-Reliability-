## make_tables.R -- LaTeX rows of Tables 1 and 2 from results/config_XX.csv
files <- sort(list.files("results", pattern = "^config_.*\\.csv$", full.names = TRUE))
r <- do.call(rbind, lapply(files, read.csv))
r <- r[order(r$alpha, r$s, r$m), ]
f4 <- function(x) sprintf("%.4f", x)

t1 <- t2 <- character(0)
prev_a <- NA; prev_s <- NA
for (i in seq_len(nrow(r))) {
  x <- r[i, ]
  fp <- !identical(x$alpha, prev_a); fsk <- fp || x$s != prev_s
  if (fsk && !fp) { t1[length(t1)] <- paste0(t1[length(t1)], "[4pt]"); t2[length(t2)] <- paste0(t2[length(t2)], "[4pt]") }
  prev_a <- x$alpha; prev_s <- x$s
  lab <- paste(if (fp) sprintf("(%g, %g, %g)", x$alpha, x$beta, x$lambda) else "",
               if (fsk) sprintf("(%d, %d)", x$s, x$k) else "", x$m, sep = " & ")
  t1 <- c(t1, paste0(lab, " & ", paste(f4(c(x$MLE_AB, x$MLE_MSE, x$SE_AB, x$SE_MSE,
                                             x$LF1_AB, x$LF1_MSE, x$GR_mean)), collapse = " & "), " \\\\"))
  t2 <- c(t2, paste0(lab, " & ", paste(f4(c(x$ACI_AW, x$ACI_CP, x$BOOT_AW, x$BOOT_CP,
                                             x$HPD_AW, x$HPD_CP)), collapse = " & "), " \\\\"))
}
writeLines(t1, "table1_rows.tex"); writeLines(t2, "table2_rows.tex")

## quantities quoted in the text
cat("MLE MSE range:", range(r$MLE_MSE), "\n")
cat("ACI CP at m=10:", r$ACI_CP[r$m == 10], "\n")
cat("HPD CP range:", range(r$HPD_CP), " HPD AW range:", range(r$HPD_AW), "\n")
cat("ACI AW range:", range(r$ACI_AW), "\n")
cat("GR mean range:", range(r$GR_mean), " GR max:", max(r$GR_max), "\n")
cat("boundary MLE at m=10:", r$boundary_mle[r$m == 10], "\n")
cat("acceptance range:", range(c(r$acc_alpha, r$acc_lambda, r$acc_beta)), "\n")
cat("AB <= sqrt(MSE) everywhere:", all(r$MLE_AB <= sqrt(r$MLE_MSE)) && all(r$SE_AB <= sqrt(r$SE_MSE)), "\n")
cat("max |LINEX(0.05) AB - SELF AB|:", max(abs(r$LF005_AB - r$SE_AB)), "\n")
cat("LINEX(1) AB > SELF AB in all rows:", all(r$LF1_AB > r$SE_AB), "\n")
cat("Boot-p CP > ACI CP in", sum(r$BOOT_CP > r$ACI_CP), "of", nrow(r), "rows\n")
