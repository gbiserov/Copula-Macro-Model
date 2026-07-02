# ============================================================
#   QUARTERLY MACRO MODEL

# ============================================================
#   PLEASE LOOK AT PHASE 3 ~ 633 ROW TO FIND THE COPULA PART
# ============================================================

# --- 0) Packages ---
library(tidyverse)
library(lubridate)
library(dynlm)
library(lmtest)
library(sandwich)
library(urca)
library(vars)
library(strucchange)
library(rugarch)
library(tseries)
library(depmixS4)
library(copula)

# --- 1) Helper: daily -> quarterly mean ---
daily_to_quarterly <- function(df, colname) {
  col_sym <- rlang::sym(colname)
  df %>%
    mutate(year = year(date), q = quarter(date)) %>%
    group_by(year, q) %>%
    summarise(!!col_sym := mean(.data[[colname]], na.rm = TRUE),
              .groups = "drop")
}


# --- 2) Read + prep series  ---

setwd("C:/Work/math/econometrics/deflationary_model_var/data")

# GDP (Quarterly)
gdp <- read_csv("GDPC1.csv") %>%
  dplyr::rename(date = observation_date, gdp = GDPC1) %>%
  dplyr::mutate(
    date = as.Date(date),
    year = lubridate::year(date),
    q = lubridate::quarter(date)
  ) %>%
  dplyr::select(year, q, gdp)

# VIX (Daily)
vix <- read_csv("VIXCLS.csv") %>%
  rename(date = observation_date, vix = VIXCLS) %>%
  mutate(date = as.Date(date),
         vix = as.numeric(vix)) %>%
  filter(!is.na(vix))
vix_q <- daily_to_quarterly(vix, "vix")

# Gold Volatility (Daily) - explored but not in final model
gvz <- read_csv("GVZCLS.csv") %>%
  rename(date = observation_date, gvz = GVZCLS) %>%
  mutate(date = as.Date(date),
         gvz = as.numeric(gvz)) %>%
  filter(!is.na(gvz))
gvz_q <- daily_to_quarterly(gvz, "gvz")

# Oil WTI (Daily)
oil <- read_csv("DCOILWTICO.csv") %>%
  rename(date = observation_date, wti = DCOILWTICO) %>%
  mutate(date = as.Date(date),
         wti = as.numeric(wti)) %>%
  filter(!is.na(wti))
oil_q <- daily_to_quarterly(oil, "wti")

# EUR/USD (FRED DEXUSEU) (Daily)  — USD per EUR
eur <- read_csv("DEXUSEU.csv") %>%
  rename(date = observation_date, useu = DEXUSEU) %>%
  mutate(date = as.Date(date),
         useu = as.numeric(useu)) %>%
  filter(!is.na(useu))
eur_q <- daily_to_quarterly(eur, "useu")

# GBP/USD (FRED DEXUSUK) (Daily) — USD per GBP
gbp <- read_csv("DEXUSUK.csv") %>%
  rename(date = observation_date, usuk = DEXUSUK) %>%
  mutate(date = as.Date(date),
         usuk = as.numeric(usuk)) %>%
  filter(!is.na(usuk))
gbp_q <- daily_to_quarterly(gbp, "usuk")

# Fed Funds (Daily)
fed <- read_csv("FEDFUNDS.csv") %>%
  rename(date = observation_date, fedfunds = FEDFUNDS) %>%
  mutate(date = as.Date(date),
         fedfunds = as.numeric(fedfunds)) %>%
  filter(!is.na(fedfunds))
fed_q <- daily_to_quarterly(fed, "fedfunds")

# Corporate Spread (BAA10Y) (Daily)
baa <- read_csv("BAA10Y.csv") %>%
  rename(date = observation_date, baa10y = BAA10Y) %>%
  mutate(date = as.Date(date),
         baa10y = as.numeric(baa10y)) %>%
  filter(!is.na(baa10y))
baa_q <- daily_to_quarterly(baa, "baa10y")

# Commodity Index (CRB proxy) (Daily)
crb <- read_csv("PALLFNFINDEXM.csv") %>%
  rename(date = observation_date, crb = PALLFNFINDEXM) %>%
  mutate(date = as.Date(date),
         crb = as.numeric(crb)) %>%
  filter(!is.na(crb))
crb_q <- daily_to_quarterly(crb, "crb")

# Assets: Total Assets: Total Assets (Less Eliminations from Consolidation) (Weekly)
wal <- read_csv("WALCL.csv") %>%
  rename(date = observation_date, wal = WALCL) %>%
  mutate(date = as.Date(date),
         wal = as.numeric(wal)) %>%
  filter(!is.na(wal))

wal_q <- daily_to_quarterly(wal, "wal") %>%
  arrange(year, q) %>%
  mutate(
    lwal = log(wal),
    qe = lwal - lag(lwal)
  )

# --- 3) Merge to quarterly panel (GDP backbone) ---
data_q <- gdp %>%
  dplyr::left_join(vix_q, by = c("year", "q")) %>%
  dplyr::left_join(gvz_q, by = c("year", "q")) %>%
  dplyr::left_join(oil_q, by = c("year", "q")) %>%
  dplyr::left_join(eur_q, by = c("year", "q")) %>%
  dplyr::left_join(gbp_q, by = c("year", "q")) %>%
  dplyr::left_join(fed_q, by = c("year", "q")) %>%
  dplyr::left_join(baa_q, by = c("year", "q")) %>%
  dplyr::left_join(crb_q, by = c("year", "q")) %>%
  dplyr::left_join(wal_q, by = c("year", "q")) %>%
  dplyr::mutate(
    year = as.integer(year),
    q = as.integer(q)
  ) %>%
  dplyr::arrange(year, q) %>%
  dplyr::mutate(
    month = (q - 1) * 3 + 1,
    date = as.Date(sprintf("%04d-%02d-01", year, month))
  ) %>%
  dplyr::select(-month)

cat("Rows in data_q:", nrow(data_q), "\n")
glimpse(data_q)

# --- 4) Build regression dataset (GDP growth + predictor logs) ---
data_reg <- data_q %>%
  arrange(date) %>%
  mutate(
    # quarterly GDP growth (log diff)
    lgdp = log(gdp),
    g_gdp = log(gdp) - lag(log(gdp)),
    
    # log levels 
    lgvz = log(gvz),
    lvix = log(vix),
    lwti = log(wti),
    leur = log(useu),
    lgbp = log(usuk),
    lcrb = log(crb),
    lwal = log(wal),
    fed = fedfunds,
    baa = baa10y
  )


# Keep only rows where these core variables exist 
reg_df <- data_reg %>%
  filter(if_all(c(lgvz, lgdp, g_gdp, lvix, lwti, leur, lgbp, lcrb, baa, fed, lwal, qe), is.finite))

cat("Rows in reg_df (pre-lag):", nrow(reg_df), "\n")
cat("Date range:", format(min(reg_df$date)), "to", format(max(reg_df$date)), "\n")

# --- differences
dat_diff <- data_reg %>%
  arrange(date) %>%
  mutate(
    # First differences of log variables
    d_lgvz  = lgvz  - lag(lgvz),
    d_lgdp  = lgdp  - lag(lgdp),
    d_lvix  = lvix  - lag(lvix),
    d_lwti  = lwti  - lag(lwti),
    d_leur  = leur  - lag(leur),
    d_lgbp  = lgbp  - lag(lgbp),
    d_lcrb  = lcrb  - lag(lcrb),
    d_lwal  = lwal  - lag(lwal),
    
    # First differences of level variables
    d_baa   = baa   - lag(baa),
    d_fed   = fed   - lag(fed),
    
    # QE already behaves like a difference/flow
    d_qe    = qe    - lag(qe)
  )

start_year <- min(dat_diff$year)
start_q <- min(dat_diff$q[dat_diff$year == start_year])

ts_dat_diff <- ts(
  dat_diff %>%
    dplyr::select(
      g_gdp,
      d_lgvz,
      d_lvix,
      d_lwti,
      d_leur,
      d_lgbp,
      d_lcrb,
      d_baa,
      d_fed,
      d_lwal,
      qe,
      d_qe
    ),
  start = c(start_year, start_q),
  frequency = 4
)
# --- 5) Convert to quarterly ts ---
ts_dat <- ts(
  reg_df %>% dplyr::select(lgvz, lgdp, g_gdp, lvix, lwti, leur, lgbp, lcrb, baa, fed, lwal, qe),
  start = c(start_year, start_q),
  frequency = 4
)

# --- 6) Plot variables and analyse them ---
vars_to_plot <- c("lgvz","lgdp", "g_gdp", "lvix", "lwti", "leur", "lgbp", "lcrb", "baa", "fed", "lwal", "qe")

# Separately
plot_df <- reg_df %>%
  dplyr::select(date, dplyr::all_of(vars_to_plot)) %>%
  tidyr::pivot_longer(
    cols = -date,
    names_to = "series",
    values_to = "value"
  ) %>%
  dplyr::filter(is.finite(value))

ggplot(plot_df, aes(x = date, y = value)) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~ series, scales = "free_y", ncol = 2) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Quarterly macro series (levels/growth) — visual scan for structural breaks",
    x = NULL, y = NULL
  )

# Joined
plot_df_z <- reg_df %>%
  dplyr::select(date, dplyr::all_of(vars_to_plot)) %>%
  dplyr::mutate(dplyr::across(dplyr::all_of(vars_to_plot), ~ as.numeric(scale(.x)))) %>%
  tidyr::pivot_longer(cols = -date, names_to = "series", values_to = "z") %>%
  dplyr::filter(is.finite(z))

ggplot(plot_df_z, aes(x = date, y = z, color = series)) +
  geom_line(linewidth = 0.5) +
  theme_minimal(base_size = 12) +
  labs(
    title = "All variables on one plot (z-scored) — breaks show as joint shifts",
    x = NULL, y = "z-score"
  )



# --- 7) VAR Model
cat("\n========================================\n")
cat("MODEL SELECTION\n")
cat("========================================\n")

#n1 - not good first equation p-value
n1 <- ts_dat[, c("g_gdp", "lcrb", "baa", "fed", "qe")]
var_n1 <- VAR(n1, p=2, type = "const")
summary(var_n1)

#n2 - not good first equation p-value
n2 <- ts_dat[, c("g_gdp", "lcrb", "baa", "fed")]
var_n2 <- VAR(n2, p=2, type = "const")
summary(var_n2)

#n3 - overfit r squared - try varx
n3 <- ts_dat[, c("g_gdp", "baa", "fed")]
var_n3 <- VAR(n3, p=2, type = "const")
summary(var_n3)

#n4 - not good first equation p-value
n4 <- na.omit(ts_dat_diff[, c("g_gdp","d_lcrb", "d_baa", "d_fed", "d_qe")])
var_n4 <- VAR(n4, p=2, type = "const")
summary(var_n4)

#n5 VARX - actual good results
varx_df <- as.data.frame(ts_dat_diff[, c(
  "g_gdp", "d_lcrb", "d_baa", "d_qe", "d_fed"
)])
varx_df$d_wal_exo <- dplyr::lag(varx_df$d_qe, 1)
varx_df <- na.omit(varx_df)
n5 <- varx_df[, c("g_gdp", "d_lcrb", "d_baa", "d_fed")]
qe_exo <- as.matrix(varx_df[, c("d_wal_exo")])
colnames(qe_exo) <- "d_wal_exo"
var_n5 <- vars::VAR(n5, p = 2, type = "const", exogen = qe_exo)

summary(var_n5)

#n6 varx - update the varx - lvix, lwti, lgvz is BAD, fx destroyes gdp variable's p-value
varx_df2 <- as.data.frame(ts_dat_diff[, c(
  "g_gdp", "d_lcrb", "d_lwal", "d_fed"
)])
varx_df2$d_wal_exo <- dplyr::lag(varx_df2$d_lwal, 1)
varx_df2 <- na.omit(varx_df2)
n6 <- varx_df2[, c("g_gdp", "d_lcrb", "d_fed")]
wal_exo2 <- as.matrix(varx_df2[, c("d_wal_exo")])
colnames(wal_exo2) <- "d_wal_exo"
var_n6 <- vars::VAR(n6, p = 2, type = "const", exogen = wal_exo2)

summary(var_n6)

model <- var_n6
# --- 8) Final Output
cat("\n========================================\n")
cat("FINAL MODEL (for Optimal Control Constraint)\n")
cat("========================================\n")
cat("\n=== Summary ===\n")

# LE FINALE
varx_df2 <- as.data.frame(ts_dat_diff[, c(
  "g_gdp", "d_lcrb", "d_lwal", "d_fed"
)])
varx_df2$d_wal_exo <- dplyr::lag(varx_df2$d_lwal, 1)
varx_df2 <- na.omit(varx_df2)
n6 <- varx_df2[, c("g_gdp", "d_lcrb", "d_fed")]
wal_exo2 <- as.matrix(varx_df2[, c("d_wal_exo")])
colnames(wal_exo2) <- "d_wal_exo"
var_n6 <- vars::VAR(n6, p = 2, type = "const", exogen = wal_exo2)

model <- var_n6
summary(model)

# --- 9) Diagnostics  ---
cat("\n========================================\n")
cat("DIAGNOSTIC TESTS\n")
cat("========================================\n")

#9.0 Check for stationarity
var_series <- list(
  g_gdp  = n6[, "g_gdp"],
  d_lcrb = n6[, "d_lcrb"],
  d_fed  = n6[, "d_fed"]
)

cat("========================================\n")
cat("ADF TESTS (H0: unit root)\n")
cat("========================================\n")

for (nm in names(var_series)) {
  cat("\n---", nm, "---\n")
  adf <- ur.df(var_series[[nm]], type = "drift", selectlags = "AIC")
  print(summary(adf))
}

cat("========================================\n")
cat("KPSS TESTS (H0: stationary)\n")
cat("========================================\n")

for (nm in names(var_series)) {
  cat("\n---", nm, "---\n")
  kpss <- ur.kpss(var_series[[nm]], type = "mu", lags = "short")
  print(summary(kpss))
}

#9.1 First i would like to test with auto-lag mechanism

VARselect(n6,
          lag.max = 4,
          type = "const")

#and with exogenous QE:

VARselect(n6,
          lag.max = 4,
          type = "const",
          exogen = wal_exo2)

#result: VARX(2) is the best, approving my intuition

#9.2 Run Granger Causality test on all variables:

var_base <- model

causality(var_base, cause = "d_lcrb")
causality(var_base, cause = "d_fed")
causality(var_base, cause = "g_gdp")

# ------------------------------------------------------------

#9.3 Stability / roots

roots(model)
plot(roots(model), main = "VAR Stability Roots")

#9.4 Serial correlation of the residuals

serial.test(model, lags.pt = 12, type = "PT.asymptotic")
serial.test(model, lags.pt = 12, type = "PT.adjusted")
serial.test(model, lags.bg = 5, type = "BG")

#9.5 ARCH or Conditional Heteroscedasticity

arch.test(model, lags.multi = 5)

#9.6 Residuals Normality Test

normality.test(model)

#9.7 CUSUM Stability Test

stability_model <- stability(model, type = "OLS-CUSUM")
plot(stability_model)

#9.8 Impulse Response

#create dummy for the exo variable wal:
future_exo <-matrix(0, nrow = 8, ncol =1)
colnames(future_exo) <- "d_wal_exo"

irf_fed_gdp <- irf(model,
                   impulse = "d_fed",
                   response = "g_gdp",
                   n.ahead = 8,
                   runs = 2000,
                   boot = TRUE)

plot(irf_fed_gdp)

irf_lcrb_gdp <- irf(model,
                    impulse = "d_lcrb",
                    response = "g_gdp",
                    n.ahead = 8,
                    runs = 2000,
                    boot = TRUE)

plot(irf_lcrb_gdp)

#together
impulses <- c("d_fed", "d_lcrb")

irfs <- lapply(impulses, function(x) {
  irf(model,
      impulse = x,
      response = "g_gdp",
      n.ahead = 8,
      boot = TRUE,
      runs = 2000)
})

names(irfs) <- impulses

y <- sapply(impulses, function(x) irfs[[x]]$irf[[x]][, "g_gdp"])

matplot(
  0:8, y,
  type = "l",
  lty = 1:3,
  xlab = "Quarters",
  ylab = "GDP response",
  main = "Impulse responses to GDP"
)

legend(
  "topright",
  legend = c("Fed -> GDP", "CRB -> GDP"),
  lty = 1:3,
  bty = "n"
)

#numerical check
check_irf_sig <- function(irf_obj, impulse, response = "g_gdp") {
  data.frame(
    horizon = 0:8,
    irf = irf_obj$irf[[impulse]][, response],
    lower = irf_obj$Lower[[impulse]][, response],
    upper = irf_obj$Upper[[impulse]][, response]
  ) %>%
    mutate(significant = lower > 0 | upper < 0)
}

check_irf_sig(irf_fed_gdp, "d_fed")
check_irf_sig(irf_lcrb_gdp, "d_lcrb")

#9.9 Error Forecast

fevd_model <- fevd(model, n.ahead = 8)
print(fevd_model)
plot(fevd_model)


#9.10 Forecast Check

future_wal <- matrix(0, nrow = 8, ncol = 1)
colnames(future_wal) <- "d_wal_exo"

forecast_model <- predict(
  model,
  n.ahead = 8,
  ci = 0.95,
  dumvar = future_wal
)

plot(forecast_model)


#9.11 Residuals

resid_model <- residuals(model)

plot(resid_model)
dev.off()
acf(resid_model[, "g_gdp"], main = "ACF residuals: GDP growth")
pacf(resid_model[, "g_gdp"], main = "PACF residuals: GDP growth")


#9.12 Ljung-Box

Box.test(resid_model[, "g_gdp"], lag = 8, type = "Ljung-Box")
Box.test(resid_model[, "d_lcrb"], lag = 8, type = "Ljung-Box")
Box.test(resid_model[, "d_fed"], lag = 8, type = "Ljung-Box")

#9.13 Coefficients Matrices

Acoef(model)
coef(model)


# ============================================================
# End of phase 1
# ============================================================

# ============================================================
# Start of phase 2
# ============================================================

# First I will build the fed funds variable as a Maekov state transition matrix, since it behaved
# like a regime shift variable
# Then I will use gjr/e GARCH to correct for hidden/clustered volatility
# that led to heteroskedasticity and non-normality in my VAR model

# --- Isolate residuals
res <- residuals(model)
head(res)

# --- Fit Markov Switching for the Fed Variable ---
fed_df <- data.frame(fed_res = res[, "d_fed"])
ms_spec <- depmix(fed_res ~ 1, data = fed_df, nstates = 2, family = gaussian())
ms_fit  <- fit(ms_spec, verbose = FALSE)

# For the Fed variable, we extract the structural residuals from the Markov fit 
# and map them uniformly to its cumulative distribution function (CDF)
assigned_states <- posterior(ms_fit)[, 1]
state_means     <- summary(ms_fit, which = "response")
fitted_values   <- ifelse(assigned_states == 1, state_means[1, 1], state_means[2, 1])

fed_residuals   <- fed_df$fed_res - fitted_values
u_fed           <- pobs(fed_residuals)

# --- GARCH specification ---
sgarch_spec_gdp <- ugarchspec(
  variance.model = list(
    model = "eGARCH",
    garchOrder = c(1, 1)
  ),
  mean.model = list(          
    armaOrder = c(0, 0),
    include.mean = FALSE
  ),
  distribution.model = "sstd"
)

sgarch_spec_crb <- ugarchspec(
  variance.model = list(
    model = "sGARCH",
    garchOrder = c(1, 0)
  ),
  mean.model = list(
    armaOrder = c(0, 0),
    include.mean = FALSE
  ),
  distribution.model = "sstd"
)


garch_gdp <- ugarchfit(sgarch_spec_gdp, res[, "g_gdp"],  solver = "nloptr")
garch_crb <- ugarchfit(sgarch_spec_crb, res[, "d_lcrb"], solver = "nloptr")

# --- Final volatility model object ---
garch_corrected <- list(
  g_gdp  = garch_gdp,
  d_lcrb = garch_crb
)

lapply(garch_corrected, show)

# --- Final corrected standardized residuals ---
z_corrected <- data.frame(
  g_gdp  = as.numeric(residuals(garch_gdp, standardize = TRUE)),
  d_lcrb = as.numeric(residuals(garch_crb, standardize = TRUE))
)

head(z_corrected)

# --- The rest of the u's
u_gdp <- pobs(z_corrected$g_gdp)
u_crb <- pobs(z_corrected$d_lcrb)

# --- Final post-GARCH heteroskedasticity checks ---
Box.test(z_corrected$g_gdp^2,  lag = 8, type = "Ljung-Box")
Box.test(z_corrected$d_lcrb^2, lag = 8, type = "Ljung-Box")

# --- Conditional volatilities ---
vol_corrected <- data.frame(
  g_gdp  = as.numeric(sigma(garch_gdp)),
  d_lcrb = as.numeric(sigma(garch_crb))
)

head(vol_corrected)

# --- Final model objects ---
# Mean law of motion: model
# Volatility correction: garch_corrected
# Standardized shocks: z_corrected
# Conditional volatility paths: vol_corrected
# RESIDUALS STILL VERY FAT AND NON NORMAL

# ============================================================
# Phase 3: Copula modelling 
# ============================================================

# 1. Convert standardized residuals to pseudo-observations U(0,1)
u <- cbind(u_gdp, u_crb, u_fed)

colnames(u) <- c("g_gdp", "d_lcrb", "d_fed")

head(u)

# 2. Fit Gaussian copula
fit_gaussian <- fitCopula(
  normalCopula(dim = ncol(u), dispstr = "un"),
  data = u,
  method = "ml"
)

# 3. Fit Student-t copula
fit_t <- fitCopula(
  tCopula(dim = ncol(u), dispstr = "un", df = 4, df.fixed = FALSE),
  data = u,
  method = "ml"
)

# 4. Compare
summary(fit_gaussian)
summary(fit_t)

AIC(fit_gaussian)
AIC(fit_t)
BIC(fit_gaussian)
BIC(fit_t)

#pairwise
pairs <- combn(colnames(u), 2, simplify = FALSE)

pair_results <- lapply(pairs, function(p) {
  
  u_pair <- u[, p]
  
  fit_norm <- fitCopula(
    normalCopula(dim = 2),
    data = u_pair,
    method = "ml"
  )
  
  fit_t_pair <- fitCopula(
    tCopula(dim = 2, df = 4, df.fixed = FALSE),
    data = u_pair,
    method = "ml"
  )
  
  data.frame(
    pair = paste(p, collapse = " - "),
    AIC_gaussian = AIC(fit_norm),
    AIC_t = AIC(fit_t_pair),
    preferred = ifelse(AIC(fit_t_pair) < AIC(fit_norm), "t-copula", "Gaussian")
  )
})

pair_results <- do.call(rbind, pair_results)

pair_results


library(VineCopula)

n_obs <- nrow(u)   # 87
n_dim <- ncol(u)   # 3

# ============================================================
# A) FULL ARCHIMEDEAN FAMILY BATTERY (joint 3-dim)
# ============================================================

cat("\n--- Archimedean Copulas (3-dim exchangeable) ---\n")

fit_clayton     <- fitCopula(claytonCopula(dim = 3),          data = u, method = "ml")
fit_gumbel      <- fitCopula(gumbelCopula(dim = 3),           data = u, method = "ml")
fit_frank       <- fitCopula(frankCopula(dim = 3),            data = u, method = "ml")
fit_joe         <- fitCopula(joeCopula(dim = 3),              data = u, method = "ml")
fit_clay_rot    <- fitCopula(rotCopula(claytonCopula(dim=3)), data = u, method = "ml")
fit_gumbel_rot  <- fitCopula(rotCopula(gumbelCopula(dim=3)), data = u, method = "ml")

# ============================================================
# B) UNIFIED COMPARISON TABLE
# ============================================================

cat("\n--- Full Model Comparison ---\n")

all_models <- list(
  Gaussian       = fit_gaussian,    
  t_free         = fit_t,            
  Clayton        = fit_clay_rot,     
  Clayton_lower  = fit_clayton,     
  Gumbel         = fit_gumbel,
  Gumbel_rot     = fit_gumbel_rot,
  Frank          = fit_frank,
  Joe            = fit_joe
)

# param counts
n_params <- c(
  Gaussian      = 3,   # 3 rho params (d*(d-1)/2, d=3)
  t_free        = 4,   # 3 rho + df
  Clayton       = 1,
  Clayton_lower = 1,
  Gumbel        = 1,
  Gumbel_rot    = 1,
  Frank         = 1,
  Joe           = 1
)

comp <- do.call(rbind, lapply(names(all_models), function(nm) {
  ll  <- as.numeric(logLik(all_models[[nm]]))
  k   <- n_params[nm]
  data.frame(
    Model   = nm,
    LogLik  = round(ll, 3),
    k       = k,
    AIC     = round(-2*ll + 2*k, 3),
    BIC     = round(-2*ll + log(n_obs)*k, 3)
  )
}))

comp <- comp[order(comp$AIC), ]
comp$dAIC <- round(comp$AIC - min(comp$AIC), 3)
comp$dBIC <- round(comp$BIC - min(comp$BIC), 3)

print(comp, row.names = FALSE)

# ============================================================
# C) PAIRWISE SELECTION VIA VineCopula (all families)
# ============================================================

cat("\n--- Pairwise Best Copula (BiCopSelect) ---\n")

# Family codes: 1=Gaussian, 2=t, 3=Clayton, 4=Gumbel, 5=Frank,
#               6=Joe, 13=rot.Clayton(180), 14=rot.Gumbel(180),
#               16=rot.Joe(180), 23=rot.Clayton(90), 33=rot.Clayton(270)
families <- c(1, 2, 3, 4, 5, 6, 13, 14, 16, 23, 33)

pair_idx   <- combn(seq_len(n_dim), 2)
pair_names <- combn(colnames(u), 2, paste, collapse = " - ")

pairwise_vine <- do.call(rbind, lapply(seq_len(ncol(pair_idx)), function(k) {
  i  <- pair_idx[1, k];  j <- pair_idx[2, k]
  bc <- BiCopSelect(u[,i], u[,j], familyset = families,
                    selectioncrit = "AIC", indeptest = TRUE, level = 0.05)
  bc_bic <- BiCopSelect(u[,i], u[,j], familyset = families,
                        selectioncrit = "BIC", indeptest = TRUE, level = 0.05)
  data.frame(
    pair        = pair_names[k],
    AIC_family  = bc$familyname,
    BIC_family  = bc_bic$familyname,
    tau         = round(bc$tau, 4),
    lambda_L    = round(bc$taildep$lower, 4),
    lambda_U    = round(bc$taildep$upper, 4),
    AIC         = round(bc$AIC, 4)
  )
}))

print(pairwise_vine, row.names = FALSE)

# ============================================================
# D) VINE COPULAS (R-vine, C-vine, D-vine)
# ============================================================

# ============================================================
# D) VINE COPULAS
# ============================================================

cat("\n--- Vine Copulas ---\n")

# R-vine (general, automatic structure)
RVM <- RVineStructureSelect(u, familyset = families, type = 0,
                            selectioncrit = "AIC", indeptest = TRUE, level = 0.05)

# C-vine: fix the root node order manually (all trees star-shaped)
# With 3 dims there are 3 possible root orderings for C-vine
c_aic_best <- Inf
CVM <- NULL
for (root in 1:3) {
  order_vec <- c(root, setdiff(1:3, root))
  mat <- C2RVine(order_vec, 
                 family = RVM$family[upper.tri(RVM$family)],
                 par    = RVM$par[upper.tri(RVM$par)],
                 par2   = RVM$par2[upper.tri(RVM$par2)])
  # refit with BiCopSelect on this fixed structure
  cvm_try <- RVineCopSelect(u, familyset = families, Matrix = mat$Matrix,
                            selectioncrit = "AIC", indeptest = TRUE, level = 0.05)
  aic_try <- RVineAIC(u, cvm_try)$AIC
  if (aic_try < c_aic_best) {
    c_aic_best <- aic_try
    CVM <- cvm_try
  }
}

# D-vine: path-structured, enumerate all 3! / 2 = 3 unique orderings
d_aic_best <- Inf
DVM <- NULL
orderings <- list(c(1,2,3), c(1,3,2), c(2,1,3))
for (ord in orderings) {
  mat <- D2RVine(ord,
                 family = RVM$family[upper.tri(RVM$family)],
                 par    = RVM$par[upper.tri(RVM$par)],
                 par2   = RVM$par2[upper.tri(RVM$par2)])
  dvm_try <- RVineCopSelect(u, familyset = families, Matrix = mat$Matrix,
                            selectioncrit = "AIC", indeptest = TRUE, level = 0.05)
  aic_try <- RVineAIC(u, dvm_try)$AIC
  if (aic_try < d_aic_best) {
    d_aic_best <- aic_try
    DVM <- dvm_try
  }
}

vine_comp <- data.frame(
  Type = c("R-vine", "C-vine", "D-vine"),
  AIC  = c(RVineAIC(u, RVM)$AIC, RVineAIC(u, CVM)$AIC, RVineAIC(u, DVM)$AIC),
  BIC  = c(RVineBIC(u, RVM)$BIC, RVineBIC(u, CVM)$BIC, RVineBIC(u, DVM)$BIC)
)
print(vine_comp, row.names = FALSE)

cat("\nR-vine structure:\n")
print(RVM)

# ============================================================
# E) GOODNESS-OF-FIT — top 3 models by AIC
# ============================================================

cat("\n--- GoF Tests (Rosenblatt, N=199 bootstrap) ---\n")

# Map model names back to fitted copula objects for GoF
# gofCopula needs the copula slot, not the fitCopula object
top3_names <- comp$Model[1:3]

gof_list <- lapply(top3_names, function(nm) {
  fit <- all_models[[nm]]
  cat("Testing:", nm, "... ")
  result <- tryCatch(
    gofCopula(fit@copula, u, N = 199, method = "Rosenblatt", simulation = "pb"),
    error = function(e) { cat("failed:", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(result)) {
    cat("stat =", round(result$statistic, 4), " p =", round(result$p.value, 4), "\n")
    data.frame(Model = nm, Statistic = round(result$statistic, 4),
               p_value = round(result$p.value, 4))
  } else {
    data.frame(Model = nm, Statistic = NA, p_value = NA)
  }
})

gof_df <- do.call(rbind, gof_list)
cat("\nGoF summary:\n")
print(gof_df, row.names = FALSE)

# ============================================================
# F) RANK CORRELATION + TAIL DEPENDENCE SUMMARY
# ============================================================

cat("\n--- Rank Correlations ---\n")
cat("Kendall tau:\n");   print(round(cor(u, method = "kendall"),  4))
cat("Spearman rho:\n");  print(round(cor(u, method = "spearman"), 4))

# ===========================  Draw  =================================
bc_gdp_crb_plot <- BiCopSelect(
  u[, "g_gdp"],
  u[, "d_lcrb"],
  familyset = families,
  selectioncrit = "AIC",
  indeptest = TRUE,
  level = 0.05
)

theta_hat <- bc_gdp_crb_plot$par
tau_hat   <- bc_gdp_crb_plot$tau

cat("Plot Clayton theta =", theta_hat, "\n")
cat("Plot Kendall tau =", tau_hat, "\n")

clay <- claytonCopula(param = theta_hat, dim = 2)

set.seed(123)
sim <- rCopula(1500, clay)

sim <- as.data.frame(sim)
names(sim) <- c("u1","u2")

tail_cut <- 0.20

sim$group <- "Normal"
sim$group[sim$u1 < tail_cut &
            sim$u2 < tail_cut] <- "Lower tail"
sim_u <- rCopula(1500, clay)
library(ggplot2)
library(dplyr)

plot_df <- data.frame(
  u1 = sim_u[,1],
  u2 = sim_u[,2]
) %>%
  mutate(
    tail = u1 < 0.20 & u2 < 0.20
  )

ggplot(plot_df, aes(u1, u2)) +
  geom_point(
    data = subset(plot_df, !tail),
    colour = "grey55",
    size = 1.6,
    alpha = 0.7
  ) +
  geom_point(
    data = subset(plot_df, tail),
    colour = "#F2A93B",
    size = 1.8,
    alpha = 0.95
  ) +
  coord_equal() +
  labs(
    x = expression(U[1]),
    y = expression(U[2]),
    title = "Simulated Clayton Copula",
    subtitle = "Amber points indicate joint lower-tail events"
  ) +
  theme_minimal(base_size = 13)

# ============================================================
# G) EXPORT
# ============================================================

write.csv(comp,          "copula_full_comparison.csv",   row.names = FALSE)
write.csv(pairwise_vine, "copula_pairwise_vine.csv",     row.names = FALSE)
write.csv(vine_comp,     "copula_vine_structures.csv",   row.names = FALSE)
write.csv(gof_df,        "copula_gof_tests.csv",         row.names = FALSE)

cat("\nDone. All CSVs written.\n")
