## Piecewise MLR (and quadratic) calibration of PAM PM2.5 against the POPS,
## and QDM transfer of the calibration to the 2023 field data.
##
## QDM follows manuscript Equations 3-4 (multiplicative QDM, Cannon et al. 2015),
## applied separately within each concentration regime k:
##   tau      = F_uf(x_uf)                         empirical CDF of the raw field data
##   x_cf     = F_cs^-1(tau) * x_uf / F_us^-1(tau)
## MBC::QDM argument roles:
##   o.c = F_cs : calibrated shed data   (target distribution)
##   m.c = F_us : uncalibrated shed PAM data
##   m.p = x_uf : uncalibrated field PAM data
##   ratio = TRUE : multiplicative form (Delta is a ratio)
##
## Changes from the original script:
##   1. o.c and m.c were swapped (o.c was the raw shed PAM, m.c the MLR fit).
##   2. ratio = TRUE added (QDM's default, ratio = FALSE, is the additive form).
##   3. Regimes now match Equation 2 (<=100, 100-1000, >1000; was <100, <1000, >=1000).
##   4. The field PM2.5 column is selected by name, not position (was column 7).
##   5. Repeated code moved into functions; fits, coefficient tables and plots unchanged.
##   6. The direct piecewise-MLR field prediction (PM_MLR_calibrated) is written to the
##      same output, so raw, MLR and QDM-MLR field values come from one run.

## install any missing packages into the user library (first run only)
pkgs <- c("dplyr", "MBC", "gridExtra", "readxl")
lib  <- Sys.getenv("R_LIBS_USER")
if (!dir.exists(lib)) dir.create(lib, recursive = TRUE)
.libPaths(c(lib, .libPaths()))
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, lib = lib, repos = "https://cloud.r-project.org")

library(dplyr)
library(MBC)          # quantile delta mapping
library(gridExtra)
library(grid)

## ----------------------------- settings ----------------------------------
project_home <- "/cephfs/volumes/hpc_data_prj/nmes_fire_modelling/2abf2756-38f8-4f46-9bff-213fb3e32a82/mdauner/fds/CSTAR"
setwd(project_home)
options(bitmapType = "cairo")   # PNG output on a server without a display

field_file  <- "2023_fire_activities_master(in).csv"   # raw 2023 field data
pm_col      <- "PM2.5_ug/m^3"   # raw field PM2.5 column (column 7 of the field file)
t_col       <- "Temp_C"         # field temperature
rh_col      <- "RH_%"           # field relative humidity
out_file    <- "2023_fire_activities_calibrated_master_QM_v2.csv"

## Target distribution for QDM (F_cs in Equation 3):
##   "MLR"  = MLR-calibrated shed values (the piecewise MLR fitted values), as in Equation 3
##   "POPS" = the POPS reference values in the shed
qdm_target  <- "MLR"

ids         <- c(1150, 1152, 1154, 1155, 1156, 1157, 1159)   # PAMs with 2025 shed data
pooled_ids  <- c(1151, 1158)                                  # field PAMs using pooled fits
eq1 <- POPS_PM25 ~ PAM_PM25 + TempC + RH                      # piecewise MLR (Equation 2)
eq2 <- POPS_PM25 ~ PAM_PM25 + I(PAM_PM25^2) + TempC + RH      # piecewise quadratic (Equation S1)

## ----------------------------- functions ---------------------------------
read_regimes <- function(s) {
  f <- paste0("PAMs_Regime_Bins_Updated/PAM", s, "_Regime_Bins.xlsx")
  list(readxl::read_excel(f, sheet = "0-100"),
       readxl::read_excel(f, sheet = "100-1000"),
       readxl::read_excel(f, sheet = ">1000"))
}

fit_regimes <- function(pw) {
  list(lin  = list(lm(eq1, pw[[1]]), lm(eq1, pw[[2]]), lm(eq1, pw[[3]])),
       quad = list(lm(eq1, pw[[1]]), lm(eq2, pw[[2]]), lm(eq2, pw[[3]])))   # regime 1 is linear in both
}

regime_of <- function(x) ifelse(x <= 100, 1L, ifelse(x <= 1000, 2L, 3L))  # Equation 2 boundaries

apply_qdm <- function(fits, field_pm, target = qdm_target) {
  out <- rep(NA_real_, length(field_pm))
  reg <- regime_of(field_pm)
  for (k in 1:3) {
    idx <- which(reg == k)                       # which() skips NA field values
    if (length(idx) == 0) next
    fit <- fits[[k]]
    o_c <- if (target == "MLR") fit$fitted.values else fit$model$POPS_PM25   # F_cs
    m_c <- fit$model$PAM_PM25                                                  # F_us
    out[idx] <- QDM(o.c = o_c, m.c = m_c, m.p = field_pm[idx], ratio = TRUE)$mhat.p
  }
  out
}

print.stat.lm <- function(x) {
  mab  <- mean(abs(x$model[, 1] - x$model[, 2]))
  mapb <- 100 * mab / mean(x$model[, 2])
  r2   <- cor(x$model[, 1], x$model[, 2])^2
  b    <- x$coefficients[2]
  c(paste0("y=", format(round(x$coefficients[1], 0), nsmall = 0), ifelse(b > 0, "+", "-"),
           format(abs(round(b, 2)), nsmall = 2), "x; R-sq=", format(round(r2, 2), nsmall = 2)),
    paste0("MAB=", format(round(mab, 1), nsmall = 1), ", MAPB=", format(round(mapb, 1), nsmall = 1), "%"))
}

panel <- function(x, y, lim) {
  plot(x, y, xlim = lim, ylim = lim, xlab = "", ylab = "", main = "",
       col = rgb(0.5, 0.5, 0.5, 0.5), pch = 20)
  mod <- lm(y ~ x)
  abline(a = 0, b = 1, lty = 3, lwd = 2)
  abline(mod, col = 2, lty = 2, lwd = 2)
  legend("bottomright", print.stat.lm(mod), text.col = 2, lty = 0, bty = "n", ncol = 1)
}

plot_regimes <- function(fits, tag, ylab_text) {
  lims <- list(c(-10, 100), c(100, 1000), c(1000, 5000))
  for (k in 1:3) {
    png(paste0("pm_sensor", tag, "_pw", k, ".png"), height = 3, width = 7.5, units = "in", res = 400)
    par(mar = c(2, 1.8, 0.5, 1.5), las = 1, oma = c(2, 2.5, 1.5, 0), mfrow = c(1, 3))
    lin <- fits$lin[[k]]
    panel(lin$model[, 1], lin$model[, 2], lims[[k]])          # (a) raw data: PAM vs POPS
    panel(lin$model[, 1], lin$fitted.values, lims[[k]])       # (b) linear regression
    if (k > 1) panel(lin$model[, 1], fits$quad[[k]]$fitted.values, lims[[k]])   # (c) quadratic
    at3 <- if (k == 1) c(0.175, 0.5) else c(0.165, 0.5, 0.835)
    lab <- c("(a) raw data", "(b) linear regression", "(c) quadratic regression")[seq_along(at3)]
    for (j in seq_along(at3)) mtext(lab[j], side = 3, line = 0, outer = TRUE, at = at3[j])
    mtext(expression(paste("POPS Referenced ", PM[2.5], " [", mu, "g/", m^3, "]", sep = "")),
          side = 1, line = 1, outer = TRUE, cex = 0.9)
    par(las = 0)
    mtext(ylab_text, side = 2, line = 1.3, outer = TRUE, cex = 0.9)
    dev.off()
  }
}

apply_mlr <- function(fits, field_pm, temp, rh) {
  # direct piecewise-MLR prediction (Equation 2) for the field data, regime by raw PM
  out <- rep(NA_real_, length(field_pm))
  reg <- regime_of(field_pm)
  for (k in 1:3) {
    idx <- which(reg == k)
    if (length(idx) == 0) next
    nd <- data.frame(PAM_PM25 = field_pm[idx], TempC = temp[idx], RH = rh[idx])
    out[idx] <- predict(fits[[k]], newdata = nd)
  }
  out
}

correct_sensor <- function(ft, s, fits) {
  sensor <- ft[ft$sensor == s, ]
  pm <- as.numeric(sensor[[pm_col]])
  sensor$PM_MLR_calibrated   <- apply_mlr(fits$lin, pm, as.numeric(sensor[[t_col]]), as.numeric(sensor[[rh_col]]))
  sensor$PM_lin_QMcalibrated <- apply_qdm(fits$lin,  pm)
  sensor$PM_qua_QMcalibrated <- apply_qdm(fits$quad, pm)
  sensor
}

## ----------------------------- run ---------------------------------------
if (!file.exists(field_file)) stop("Field file not found in ", getwd(), ": ", field_file)
hdr <- readLines(field_file, n = 1)
ft  <- read.csv(field_file, sep = if (grepl("\t", hdr)) "\t" else ",",
                check.names = FALSE, stringsAsFactors = FALSE)   # keeps "PM2.5_ug/m^3", "RH_%"
message("Field rows read: ", nrow(ft))

shed_files <- paste0("PAMs_Regime_Bins_Updated/PAM", ids, "_Regime_Bins.xlsx")
if (any(!file.exists(shed_files)))
  stop("Missing shed regime files:\n", paste(shed_files[!file.exists(shed_files)], collapse = "\n"))
for (cc in c(pm_col, t_col, rh_col)) {
  if (!cc %in% names(ft)) stop("Column '", cc, "' not found. Columns: ", paste(names(ft), collapse = ", "))
}

rn   <- c(paste0("sensor", ids, "_0_100"), paste0("sensor", ids, "_100_1000"),
          paste0("sensor", ids, "_over_1000"), "pooled_0_100", "pooled_100_1000", "pooled_over_1000")
tab  <- matrix(NA, ncol = 4, nrow = 24, dimnames = list(rn, c("intercept", "PM_raw", "Temp", "RH")))
tab2 <- matrix(NA, ncol = 5, nrow = 24, dimnames = list(rn, c("intercept", "PM_raw", "PM_raw_sq", "Temp", "RH")))

output <- list()
all_pw <- list()
for (s in ids) {
  k  <- which(ids == s)
  pw <- read_regimes(s);  all_pw[[k]] <- pw
  fits <- fit_regimes(pw)
  for (r in 1:3) tab[k + (r - 1) * length(ids), ] <- coefficients(fits$lin[[r]])
  for (r in 2:3) tab2[k + (r - 1) * length(ids), ] <- coefficients(fits$quad[[r]])
  plot_regimes(fits, s, paste("PAM Sensor", s))
  if (s %in% unique(ft$sensor)) output[[length(output) + 1]] <- correct_sensor(ft, s, fits)
  message("Sensor = ", s)
}

# pooled fits for field PAMs without 2025 shed data
pooled_pw <- lapply(1:3, function(r) bind_rows(lapply(all_pw, `[[`, r)))
pooled    <- fit_regimes(pooled_pw)
for (r in 1:3) tab[21 + r, ] <- coefficients(pooled$lin[[r]])
for (r in 2:3) tab2[21 + r, ] <- coefficients(pooled$quad[[r]])
plot_regimes(pooled, "_pooled", "Pooled PAM Sensors")
for (s in pooled_ids) output[[length(output) + 1]] <- correct_sensor(ft, s, pooled)

output <- bind_rows(output)
write.csv(output, out_file, row.names = FALSE)

# quick check of the corrected field data
print(output %>% group_by(sensor) %>%
        summarise(n = n(),
                  pct_le0_raw = 100 * mean(.data[[pm_col]] <= 0, na.rm = TRUE),
                  pct_le0_qdm = 100 * mean(PM_lin_QMcalibrated <= 0, na.rm = TRUE),
                  max_raw = max(.data[[pm_col]], na.rm = TRUE),
                  max_qdm = max(PM_lin_QMcalibrated, na.rm = TRUE)))

png("reg_table.png", height = 7.5, width = 6, units = "in", res = 350)
grid.arrange(tableGrob(round(tab, 2)),
             top = textGrob("linear regression coefficients by sensors and segments",
                            gp = gpar(fontsize = 14, fontface = "bold", col = "darkblue")))
dev.off()
png("quareg_table.png", height = 7.5, width = 8, units = "in", res = 350)
grid.arrange(tableGrob(round(tab2, 6)),
             top = textGrob("quadratic regression coefficients by sensors and segments",
                            gp = gpar(fontsize = 14, fontface = "bold", col = "darkblue")))
dev.off()