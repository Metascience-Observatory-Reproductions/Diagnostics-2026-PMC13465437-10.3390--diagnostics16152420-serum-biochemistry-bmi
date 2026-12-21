# Base-R replay of the NumPy recipe (see replay.py). R's own Mersenne Twister is the same
# MT19937 as NumPy's; loading NumPy's seed-42 state (mt19937_seed42_state.txt: the 624 words of
# np.random.RandomState(42).get_state()[1]) into .Random.seed makes runif() return NumPy's 32-bit
# words / 2^32. From them we build NumPy's 53-bit doubles and its polar-method normal draws.
# Run: Rscript replay.R

words_from_state <- function() {
  mt <- as.numeric(readLines("mt19937_seed42_state.txt"))
  mt <- ifelse(mt >= 2^31, mt - 2^32, mt)            # as signed 32-bit integers
  RNGkind("Mersenne-Twister", "Inversion")
  assign(".Random.seed", c(10403L, 624L, as.integer(mt)), envir = .GlobalEnv)
}

numpy_normal <- function(n) {                         # n draws of np.random.standard_normal
  u53 <- function() {
    w <- round(runif(2) * 2^32)
    (floor(w[1] / 32) * 67108864 + floor(w[2] / 64)) / 2^53
  }
  out <- numeric(0)
  while (length(out) < n) {
    repeat {
      x1 <- 2 * u53() - 1
      x2 <- 2 * u53() - 1
      r2 <- x1 * x1 + x2 * x2
      if (r2 < 1 && r2 != 0) break
    }
    f <- sqrt(-2 * log(r2) / r2)
    out <- c(out, f * x2, f * x1)                     # NumPy returns f*x2 first, then f*x1
  }
  out[1:n]
}

d <- read.csv("dataset_s1_data.csv", stringsAsFactors = FALSE)
n <- 60

words_from_state()
bmi <- 25 + 3 * numpy_normal(n)                       # draws 0-59
words_from_state()                                    # reseeded
z <- numpy_normal(240)
ferritin <- 250 + 60 * z[1:60]                        # draws 0-59
albumin <- 4.2 + 0.3 * z[61:120]                      # draws 60-119
crp <- 2 + 1 * z[121:180]                             # draws 120-179
creatinine <- 0.9 + 0.2 * z[181:240]                  # draws 180-239
bmi[c(6, 9, 14, 27)] <- bmi[c(6, 9, 14, 27)] + 10     # rows printed as draw + 10

ckd <- function(scr, age, female) {
  kappa <- ifelse(female, 0.7, 0.9)
  alpha <- ifelse(female, -0.241, -0.302)
  142 * pmin(scr / kappa, 1)^alpha * pmax(scr / kappa, 1)^-1.2 * 0.9938^age * ifelse(female, 1.012, 1)
}
egfr <- ckd(round(creatinine, 1), d$Age, d$Sex == "Female")

gen <- list(BMI = bmi, Ferritin = ferritin, Albumin = albumin, CRP = crp,
            Creatinine = creatinine, eGFR = egfr)
ok <- 0
total <- 0
for (col in names(gen)) {
  k <- sum(abs(d[[col]] - gen[[col]]) <= 0.05 + 1e-9)
  cat(sprintf("  %-10s %d of %d cells reproduced\n", col, k, n))
  ok <- ok + k
  total <- total + n
}
cat(sprintf("%d of %d cells reproduced at the printed precision.\n", ok, total))
quit(status = if (ok == total) 0 else 1)
