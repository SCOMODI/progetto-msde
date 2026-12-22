# =============================================================================
#  Progetto VAR-VECM - Gruppo "Scomodi" - Terna C, Stati Uniti
#  Laboratorio 1 - Specificazione e stima del VAR in differenze
#  Working directory: la cartella che contiene dati_USA_terna_C.csv
# =============================================================================

for (pk in c("vars", "forecast"))
  if (!requireNamespace(pk, quietly = TRUE)) install.packages(pk)
library(vars)
library(forecast)
source("lingua.R")   # lingua delle figure (LAB_LANG = it / en)
FIG <- cartella_fig("lab1")

for (cartella in c(FIG, "lab1/tabelle", "oggetti"))
  dir.create(cartella, recursive = TRUE, showWarnings = FALSE)

# tempo di un ts trimestrale -> etichetta, es. 2020.25 -> "2020Q2"
etichetta <- function(tt) {
  anno <- floor(tt + 1e-8)
  paste0(anno, "Q", round((tt - anno) * 4) + 1)
}
fmt    <- function(x, k = 3) formatC(x, format = "f", digits = k)
fmt_p  <- function(p) ifelse(p < 0.001, "$<$0.001", fmt(p))
scrivi <- function(righe, file) writeLines(righe, file.path("lab1/tabelle", file))

col    <- c(comp = "#1b6ca8", cpi = "#d1495b", prod = "#2a9d8f")
lab    <- trad(c(comp = "Compenso orario", cpi = "CPI", prod = "Produttivita' oraria"))
nome_v <- trad(c(comp = "Compenso", cpi = "CPI", prod = "Produttivita'"))


# -----------------------------------------------------------------------------
# 1. Import, controlli, divisione training/test
# -----------------------------------------------------------------------------
d <- read.csv("dati_USA_terna_C.csv")
d$date <- as.Date(d$date)
n <- nrow(d)

stopifnot(!anyNA(d), all(d[, c("comp", "cpi", "prod")] > 0))
# date a inizio trimestre e consecutive
stopifnot(format(d$date[1], "%d") == "01",
          format(d$date[1], "%m") %in% c("01", "04", "07", "10"),
          d$date == seq(d$date[1], by = "quarter", length.out = n))
cat("Campione completo:", format(min(d$date)), "-", format(max(d$date)), " n =", n, "\n")

anno0 <- as.numeric(format(d$date[1], "%Y"))
trim0 <- (as.numeric(format(d$date[1], "%m")) - 1) %/% 3 + 1
X <- ts(log(as.matrix(d[, c("comp", "cpi", "prod")])),
        start = c(anno0, trim0), frequency = 4)

n_test  <- 12
n_train <- n - n_test
X_train <- window(X, end   = time(X)[n_train])
X_test  <- window(X, start = time(X)[n_train + 1])
cat("Training:", etichetta(time(X_train)[1]), "-", etichetta(tail(time(X_train), 1)),
    "(", nrow(X_train), "trimestri )\n")
cat("Test    :", etichetta(time(X_test)[1]), "-", etichetta(tail(time(X_test), 1)),
    "(", nrow(X_test), "trimestri )\n")

DX       <- 100 * diff(X)
DX_train <- 100 * diff(X_train)

dummy_covid <- function(serie) {
  tt <- time(serie)
  ts(cbind(d2020Q2 = as.numeric(abs(tt - 2020.25) < 1e-6),
           d2020Q3 = as.numeric(abs(tt - 2020.50) < 1e-6)),
     start = start(serie), frequency = 4)
}
covid       <- dummy_covid(DX)
covid_train <- dummy_covid(DX_train)

saveRDS(list(d = d, X = X, DX = DX,
             X_train = X_train, X_test = X_test, DX_train = DX_train,
             n = n, n_train = n_train, n_test = n_test,
             covid = covid, covid_train = covid_train),
        "oggetti/dati_split.rds")


# -----------------------------------------------------------------------------
# 2. Grafici e statistiche descrittive (training)
# -----------------------------------------------------------------------------
pdf(file.path(FIG, "fig1_serie.pdf"), width = 7.5, height = 4.6)
layout(matrix(c(1, 1, 1, 2, 2, 2,
                3, 3, 4, 4, 5, 5), nrow = 2, byrow = TRUE))
par(mar = c(2.5, 4, 2, 0.8), las = 1, bty = "l", cex.main = 0.95, cex.axis = 0.8)

ts.plot(X_train, col = col, lwd = 1.8, ylab = trad("log (indice 2017 = 100)"),
        main = trad("(a) Log-livelli"))
grid(nx = NA, ny = NULL, col = "grey90")
legend("topleft", lab, col = col, lwd = 2, bty = "n", cex = 0.8)

realcomp <- X_train[, "comp"] - X_train[, "cpi"]
ts.plot(cbind(realcomp, X_train[, "prod"]), col = c("#6a4c93", col["prod"]),
        lwd = 1.8, ylab = trad("log (indice)"), main = trad("(b) Compenso reale e produttivita'"))
grid(nx = NA, ny = NULL, col = "grey90")
legend("topleft", trad(c("log compenso reale (x1 - x2)", "log produttivita' (x3)")),
       col = c("#6a4c93", col["prod"]), lwd = 2, bty = "n", cex = 0.8)

pannello <- c(comp = "(c)", cpi = "(d)", prod = "(e)")
for (v in colnames(DX_train)) {
  plot(DX_train[, v], col = col[v], lwd = 1, ylab = trad("100 x diff. log"),
       main = paste0(pannello[v], " ", lab[v], trad(": diff.")))
  abline(h = mean(DX_train[, v]), col = "grey30", lty = 2)
  abline(h = 0, col = "grey70")
  abline(v = c(2020.25, 2020.5), col = "orange", lty = 3)
}
dev.off()

data_di <- function(f) sapply(colnames(DX_train), function(v) etichetta(time(DX_train)[f(DX_train[, v])]))
descr <- data.frame(
  media     = colMeans(DX_train),
  sd        = apply(DX_train, 2, sd),
  sd_pre84  = apply(window(DX_train, end = c(1983, 4)), 2, sd),
  sd_post84 = apply(window(DX_train, start = c(1984, 1)), 2, sd),
  min       = apply(DX_train, 2, min),
  max       = apply(DX_train, 2, max),
  data_min  = data_di(which.min),
  data_max  = data_di(which.max)
)
print(descr)


# -----------------------------------------------------------------------------
# 3. ACF e PACF (livelli e differenze)
# -----------------------------------------------------------------------------
L <- 20
pdf(file.path(FIG, "fig2_acf_pacf.pdf"), width = 7.5, height = 3.9)
par(mfrow = c(3, 4), mar = c(2.2, 2.6, 1.8, 0.5), las = 1, cex.main = 0.8,
    cex.axis = 0.7, mgp = c(1.5, 0.4, 0))
# as.numeric(): lag in trimestri invece che in anni
grafico <- function(f, z, titolo) {
  f(as.numeric(z), lag.max = L, main = "", xlab = "", ylab = "")
  title(main = titolo, line = 0.5)
}
for (v in colnames(X_train)) {
  grafico(acf,  X_train[, v],  paste(nome_v[v], trad("- ACF log-livelli")))
  grafico(pacf, X_train[, v],  paste(nome_v[v], trad("- PACF log-livelli")))
  grafico(acf,  DX_train[, v], paste(nome_v[v], trad("- ACF differenze")))
  grafico(pacf, DX_train[, v], paste(nome_v[v], trad("- PACF differenze")))
}
dev.off()

banda <- 1.96 / sqrt(nrow(DX_train))
sintesi_acf <- t(sapply(colnames(X_train), function(v) {
  a_liv <- acf(X_train[, v],  lag.max = L, plot = FALSE)$acf[-1]   # senza lag 0
  a_dif <- acf(DX_train[, v], lag.max = L, plot = FALSE)$acf[-1]
  p_dif <- pacf(DX_train[, v], lag.max = L, plot = FALSE)$acf
  c(liv_r1 = a_liv[1], liv_r20 = a_liv[20],
    dif_r1 = a_dif[1], dif_r4 = a_dif[4], dif_r8 = a_dif[8],
    pacf_ultimo = max(c(0, which(abs(p_dif[1:12]) > banda))),
    LB12_p = Box.test(DX_train[, v], lag = 12, type = "Ljung-Box")$p.value)
}))
print(round(sintesi_acf, 3))

scrivi(c("\\begin{tabular}{lrrrrrrr}", "\\toprule",
         " & \\multicolumn{2}{c}{ACF log-livelli} & \\multicolumn{3}{c}{ACF differenze} & PACF diff. & LB(12) \\\\",
         "\\cmidrule(lr){2-3}\\cmidrule(lr){4-6}",
         "Serie & lag 1 & lag 20 & lag 1 & lag 4 & lag 8 & ultimo lag sign. & p-value \\\\", "\\midrule",
         sprintf("%s & %s & %s & %s & %s & %s & %d & %s \\\\",
                 c(comp = "Compenso", cpi = "CPI", prod = "Produttivit\\`a")[rownames(sintesi_acf)],
                 fmt(sintesi_acf[, "liv_r1"], 2), fmt(sintesi_acf[, "liv_r20"], 2),
                 fmt(sintesi_acf[, "dif_r1"], 2), fmt(sintesi_acf[, "dif_r4"], 2),
                 fmt(sintesi_acf[, "dif_r8"], 2), as.integer(sintesi_acf[, "pacf_ultimo"]),
                 fmt_p(sintesi_acf[, "LB12_p"])),
         "\\bottomrule", "\\end{tabular}"), "tab1_acf.tex")


# -----------------------------------------------------------------------------
# 3b. Cross-correlazioni grezze e sbiancate (differenze)
# -----------------------------------------------------------------------------
# Sbiancamento: ARMA(p, q), p <= 10, q <= 3, con costante e dummy COVID;
# fra i modelli con LB(12) e LB(24) > 0.05 si sceglie quello con AIC minimo.
sbianca <- function(z) {
  candidati <- list()
  for (q in 0:3) for (p in 0:10) {
    m <- try(Arima(z, order = c(p, 0, q), xreg = covid_train, method = "ML"), silent = TRUE)
    if (inherits(m, "try-error")) next
    k <- p + q
    candidati[[length(candidati) + 1]] <- list(
      m = m, p = p, q = q, aic = m$aic,
      # con k >= 12 il test a 12 lag non ha gradi di liberta'
      lb12 = if (k < 12) Box.test(resid(m), lag = 12, type = "Ljung-Box", fitdf = k)$p.value else NA,
      lb24 = Box.test(resid(m), lag = 24, type = "Ljung-Box", fitdf = k)$p.value)
  }
  aic  <- sapply(candidati, `[[`, "aic")
  lb12 <- sapply(candidati, `[[`, "lb12")
  lb24 <- sapply(candidati, `[[`, "lb24")
  bianchi <- which(lb12 > 0.05 & lb24 > 0.05)
  # se nessun modello ha residui bianchi si tiene quello con LB(24) piu' alto
  if (length(bianchi)) candidati[[bianchi[which.min(aic[bianchi])]]]
  else candidati[[which.max(lb24)]]
}
filtri <- list()
for (v in colnames(DX_train)) filtri[[v]] <- sbianca(DX_train[, v])
E_sb <- sapply(filtri, function(f) as.numeric(resid(f$m)))
for (v in names(filtri))
  cat("Sbiancamento", v, ": ARMA(", filtri[[v]]$p, ",", filtri[[v]]$q, ")  LB12 p =",
      round(filtri[[v]]$lb12, 3), " LB24 p =", round(filtri[[v]]$lb24, 3), "\n")

# ccf(x, y) al lag k stima corr(x_{t+k}, y_t)
coppie <- list(c("comp", "cpi"), c("comp", "prod"), c("cpi", "prod"))
ccf_tab <- list()
for (cp in coppie) {
  grezza <- ccf(as.numeric(DX_train[, cp[1]]), as.numeric(DX_train[, cp[2]]),
                lag.max = 12, plot = FALSE)
  sbianc <- ccf(E_sb[, cp[1]], E_sb[, cp[2]], lag.max = 12, plot = FALSE)
  ccf_tab[[paste(cp, collapse = "_")]] <-
    data.frame(lag = drop(grezza$lag), grezza = drop(grezza$acf), sbiancata = drop(sbianc$acf))
}
banda_ccf <- 1.96 / sqrt(nrow(E_sb))
lag_sign <- sapply(ccf_tab, function(tab) paste(tab$lag[abs(tab$sbiancata) > banda_ccf], collapse = ", "))
print(lag_sign)

pdf(file.path(FIG, "fig4_ccf.pdf"), width = 7.5, height = 3.4)
par(mfrow = c(2, 3), mar = c(2.4, 2.6, 1.8, 0.5), las = 1, cex.main = 0.8,
    cex.axis = 0.7, mgp = c(1.4, 0.4, 0))
titolo_tipo <- trad(c(grezza = "Grezza", sbiancata = "Sbiancata"))
for (tipo in c("grezza", "sbiancata")) for (nm in names(ccf_tab)) {
  tab <- ccf_tab[[nm]]
  cp  <- strsplit(nm, "_")[[1]]
  plot(tab$lag, tab[[tipo]], type = "h", lwd = 2, ylim = c(-0.5, 0.5),
       col = ifelse(tab$lag == 0, "grey50", "black"), xlab = trad("lag k (trimestri)"), ylab = "",
       main = sprintf("%s: corr(%s[t+k], %s[t])", titolo_tipo[tipo], cp[1], cp[2]))
  abline(h = 0)
  abline(h = c(-1, 1) * banda_ccf, lty = 2, col = "blue")
}
dev.off()


# -----------------------------------------------------------------------------
# 4. Specificazione: ritardo massimo e criteri informativi
# -----------------------------------------------------------------------------
K     <- ncol(DX_train)
n_det <- 1 + ncol(covid_train)      # regressori deterministici per equazione
p_max <- 8
sel <- VARselect(DX_train, lag.max = p_max, type = "const", exogen = covid_train)
print(sel$selection)
crit <- sel$criteria

p_aic <- unname(sel$selection["AIC(n)"])
p_hq  <- unname(sel$selection["HQ(n)"])
p_bic <- unname(sel$selection["SC(n)"])     # in vars il BIC si chiama SC

# robustezza: p_max = 12 e modello senza dummy
sel12     <- VARselect(DX_train, lag.max = 12, type = "const", exogen = covid_train)$selection
sel_nodum <- VARselect(DX_train, lag.max = p_max, type = "const")$selection
print(rbind(pmax8 = sel$selection, pmax12 = sel12, senza_dummy = sel_nodum))

grassetto <- function(x) {
  s <- fmt(x)
  i <- which.min(x)
  s[i] <- paste0("\\textbf{", s[i], "}")
  s
}
q <- 1:p_max
scrivi(c("\\begin{tabular}{ccrrr}", "\\toprule",
         "$q$ & param. (eq./tot.) & AIC & HQ & BIC \\\\", "\\midrule",
         sprintf("%d & %d / %d & %s & %s & %s \\\\", q, K * q + n_det, K * (K * q + n_det),
                 grassetto(crit["AIC(n)", ]), grassetto(crit["HQ(n)", ]), grassetto(crit["SC(n)", ])),
         "\\bottomrule", "\\end{tabular}"), "tab2_criteri.tex")


# -----------------------------------------------------------------------------
# 5. Stima di due ordini su un campione effettivo comune
# -----------------------------------------------------------------------------
# ordine del BIC e ordine dell'AIC (BIC + 1 se coincidono)
p_lo <- p_bic
p_hi <- max(p_aic, p_bic + 1)

# il modello con p < p_hi scarta le prime p_hi - p osservazioni
stima_var <- function(p, exogen = covid_train) {
  inizio <- p_hi - p + 1
  y  <- window(DX_train, start = time(DX_train)[inizio])
  ex <- if (!is.null(exogen)) window(exogen, start = time(exogen)[inizio])
  VAR(y, p = p, type = "const", exogen = ex)
}
var_lo <- stima_var(p_lo)
var_hi <- stima_var(p_hi)
T_eff <- var_lo$obs
cat("Campione effettivo comune:", etichetta(time(DX_train)[p_hi + 1]), "-",
    etichetta(tail(time(DX_train), 1)), " T =", T_eff, "\n")

# log|Sigma| di massima verosimiglianza
logdet <- function(m) log(det(crossprod(resid(m)) / nrow(resid(m))))

confronto <- function(m) {
  k  <- K * length(coef(m$varresult[[1]]))        # coefficienti stimati in totale
  ll <- as.numeric(logLik(m))
  r2 <- sapply(summary(m)$varresult, `[[`, "r.squared")
  c(p = m$p, k = k, logdet = logdet(m), logLik = ll,
    AIC = -2 * ll + 2 * k, BIC = -2 * ll + log(m$obs) * k,
    max_radice = max(roots(m)),
    PT12_p = unname(serial.test(m, lags.pt = 12, type = "PT.adjusted")$serial$p.value),
    R2_comp = r2[["comp"]], R2_cpi = r2[["cpi"]], R2_prod = r2[["prod"]])
}
tab_conf <- rbind(lo = confronto(var_lo), hi = confronto(var_hi))
print(round(tab_conf, 3))

# LR con correzione per piccoli campioni (Sims): (T - c)(log|S_lo| - log|S_hi|),
# c = regressori per equazione del modello grande
gdl  <- K^2 * (p_hi - p_lo)
LR   <- (T_eff - (K * p_hi + n_det)) * (tab_conf["lo", "logdet"] - tab_conf["hi", "logdet"])
LR_p <- pchisq(LR, df = gdl, lower.tail = FALSE)
cat("LR =", round(LR, 2), " gdl =", gdl, " p-value =", signif(LR_p, 3), "\n")

scrivi(c("\\begin{tabular}{lrr}", "\\toprule",
         sprintf(" & VAR(%d) & VAR(%d) \\\\", p_lo, p_hi), "\\midrule",
         sprintf("Parametri $K(Kq+3)$ & %d & %d \\\\", tab_conf[1, "k"], tab_conf[2, "k"]),
         sprintf("$\\log|\\hat\\Sigma|$ & %s & %s \\\\", fmt(tab_conf[1, "logdet"]), fmt(tab_conf[2, "logdet"])),
         sprintf("$\\ell$ (log-verosim.) & %s & %s \\\\", fmt(tab_conf[1, "logLik"], 1), fmt(tab_conf[2, "logLik"], 1)),
         sprintf("AIC & %s & %s \\\\", fmt(tab_conf[1, "AIC"], 1), fmt(tab_conf[2, "AIC"], 1)),
         sprintf("BIC & %s & %s \\\\", fmt(tab_conf[1, "BIC"], 1), fmt(tab_conf[2, "BIC"], 1)),
         "\\midrule",
         sprintf("\\multicolumn{3}{l}{LR: %s (%d g.d.l.), p-value %s} \\\\",
                 fmt(LR, 1), gdl, fmt_p(LR_p)),
         "\\bottomrule", "\\end{tabular}"), "tab3_confronto.tex")


# -----------------------------------------------------------------------------
# 6. Scelta provvisoria, equazione del compenso, controlli rapidi
# -----------------------------------------------------------------------------
p_scelto   <- if (LR_p < 0.05) p_hi else p_lo
var_scelto <- if (p_scelto == p_hi) var_hi else var_lo
cat("Ordine scelto provvisoriamente: q =", p_scelto, "\n")

eq <- summary(var_scelto)$varresult$comp
coef_eq <- coef(eq)            # Estimate, Std. Error, t value, Pr(>|t|)
print(round(coef_eq, 3))
nomi <- rownames(coef_eq)
# "cpi.l1" -> "\Delta \text{cpi}_{t-1}"
nomi_tex <- sub("^(comp|cpi|prod)\\.l([0-9]+)$", "\\\\Delta \\\\text{\\1}_{t-\\2}", nomi)
nomi_tex[nomi == "const"]   <- "\\text{costante}"
nomi_tex[nomi == "d2020Q2"] <- "D2020Q2_t"
nomi_tex[nomi == "d2020Q3"] <- "D2020Q3_t"
scrivi(c("\\begin{tabular}{lrrrr}", "\\toprule",
         "Regressore & Stima & E.S. & $t$ & p-value \\\\", "\\midrule",
         sprintf("$%s$ & %s & %s & %s & %s \\\\", nomi_tex, fmt(coef_eq[, 1]), fmt(coef_eq[, 2]),
                 fmt(coef_eq[, 3], 2), fmt_p(coef_eq[, 4])),
         "\\midrule",
         sprintf("\\multicolumn{5}{l}{$R^2$ = %s; \\; $T$ = %d; \\; dev. std. residui = %s} \\\\",
                 fmt(eq$r.squared), T_eff, fmt(eq$sigma)),
         "\\bottomrule", "\\end{tabular}"), "tab4_equazione.tex")

# equazione per esteso: una riga per ritardo, errore standard sotto il coefficiente
termine <- function(nm, testo)
  sprintf("%s \\underset{(%s)}{%s}\\,%s", ifelse(coef_eq[nm, 1] < 0, "-", "+"),
          fmt(coef_eq[nm, 2]), fmt(abs(coef_eq[nm, 1])), testo)
righe_eq <- sapply(1:p_scelto, function(j) {
  termini <- sapply(c("comp", "cpi", "prod"), function(v)
    termine(paste0(v, ".l", j), sprintf("\\Delta\\text{%s}_{t-%d}", v, j)))
  paste(termini, collapse = " ")
})
scrivi(c("\\begin{align*}",
         sprintf("\\widehat{\\Delta\\text{comp}}_t = {} & \\underset{(%s)}{%s} %s \\\\",
                 fmt(coef_eq["const", 2]), fmt(coef_eq["const", 1]), righe_eq[1]),
         if (p_scelto > 1) paste0("& ", righe_eq[-1], " \\\\"),
         paste("&", termine("d2020Q2", "D2020Q2_t"), termine("d2020Q3", "D2020Q3_t")),
         "\\end{align*}"), "eq_comp.tex")

# somma dei coefficienti dei ritardi di ciascuna variabile
somma_coef <- sapply(c("comp", "cpi", "prod"), function(v)
  sum(coef_eq[startsWith(nomi, paste0(v, ".l")), 1]))
print(round(somma_coef, 3))

# stabilita', correlazioni dei residui, residui oltre 4 dev. std., curtosi
radici <- roots(var_scelto)
stopifnot(max(radici) < 1)
cor_res <- cor(resid(var_scelto))
print(round(cor_res, 2))
Z <- scale(resid(var_scelto))
t_res <- time(DX_train)[(p_hi + 1):nrow(DX_train)]
anomali <- which(abs(Z) > 4, arr.ind = TRUE)
anomali_txt <- if (nrow(anomali)) paste0(etichetta(t_res[anomali[, 1]]), " (",
                                         colnames(Z)[anomali[, 2]], ")") else "nessuno"
print(anomali_txt)
curtosi <- colMeans(Z^4)
print(round(curtosi, 1))

# confronto con lo stesso VAR senza dummy COVID
var_scelto_nodum <- stima_var(p_scelto, exogen = NULL)
gdl_dum  <- K * ncol(covid_train)
LR_dum   <- (T_eff - (K * p_scelto + n_det)) * (logdet(var_scelto_nodum) - logdet(var_scelto))
LR_dum_p <- pchisq(LR_dum, df = gdl_dum, lower.tail = FALSE)
# massima variazione dei coefficienti comuni ai due modelli
diff_coef <- max(sapply(colnames(DX_train), function(v) {
  b1 <- coef(var_scelto$varresult[[v]])
  b0 <- coef(var_scelto_nodum$varresult[[v]])
  max(abs(b1[names(b0)] - b0))
}))

Z0 <- scale(resid(var_scelto_nodum))
curtosi_nodum <- colMeans(Z0^4)
cor_res_nodum <- cor(resid(var_scelto_nodum))
z_covid <- Z0[t_res %in% c(2020.25, 2020.5), ]
rownames(z_covid) <- c("2020Q2", "2020Q3")
print(round(z_covid, 1))
cat("LR dummy =", round(LR_dum, 1), " gdl =", gdl_dum, " p =", signif(LR_dum_p, 3),
    "; max |diff coeff.| =", round(diff_coef, 3), "\n")

pdf(file.path(FIG, "fig3_residui.pdf"), width = 7.5, height = 1.9)
par(mfrow = c(1, 3), mar = c(2.2, 3, 1.6, 0.5), las = 1, cex.main = 0.85, cex.axis = 0.75,
    mgp = c(1.6, 0.4, 0))
for (v in colnames(Z)) {
  plot(t_res, Z[, v], type = "h", col = col[v], xlab = "", ylab = "",
       main = paste0(nome_v[v], trad(": residui std., VAR("), p_scelto, ")"))
  abline(h = c(-2, 2), lty = 3, col = "grey40")
}
dev.off()

# grafici diagnostici dei residui (non inclusi nel report);
# con file = NULL vanno sul dispositivo grafico aperto
diagnostica <- function(m, file = NULL) {
  E  <- resid(m)
  Zm <- scale(E)
  tm <- tail(time(DX_train), nrow(E))
  tit <- paste0("VAR(", m$p, ")")
  if (!is.null(file)) pdf(file, width = 8, height = 6)

  par(mfrow = c(3, 1), mar = c(2.5, 4, 2, 1), las = 1)
  for (v in colnames(Zm)) {
    plot(tm, Zm[, v], type = "l", col = col[v], xlab = "", ylab = "res. std.",
         main = paste0(nome_v[v], ": residui standardizzati, ", tit, " con dummy"))
    abline(h = 0, col = "grey60")
    abline(h = c(-2, 2), lty = 3)
    abline(h = c(-4, 4), lty = 2, col = "red")
  }

  par(mfrow = c(2, 3), mar = c(3, 3, 3.5, 1), las = 1, mgp = c(1.8, 0.5, 0), cex.main = 0.95)
  for (v in colnames(E))
    acf(as.numeric(E[, v]), lag.max = 20, main = paste0(nome_v[v], " - ACF residui, ", tit))
  for (v in colnames(E))
    acf(as.numeric(E[, v])^2, lag.max = 20, main = paste0(nome_v[v], " - ACF residui^2, ", tit))

  par(mfrow = c(2, 3), mar = c(3, 3, 3.5, 1), las = 1, mgp = c(1.8, 0.5, 0), cex.main = 0.95)
  for (v in colnames(Zm)) {
    hist(Zm[, v], breaks = 40, freq = FALSE, col = adjustcolor(col[v], 0.4), border = "white",
         main = paste0(nome_v[v], " - istogramma, ", tit), xlab = "res. std.")
    curve(dnorm(x), add = TRUE, lwd = 2)
  }
  for (v in colnames(Zm)) {
    qqnorm(Zm[, v], main = paste0(nome_v[v], " - QQ-plot, ", tit),
           pch = 16, cex = 0.5, col = col[v])
    qqline(Zm[, v])
  }

  acf(E, lag.max = 12, mar = c(3, 3, 2.5, 1))
  if (!is.null(file)) dev.off()
}
diagnostica(var_hi, file.path(FIG, sprintf("diagnostica_residui_VAR%d.pdf", p_hi)))
diagnostica(var_lo, file.path(FIG, sprintf("diagnostica_residui_VAR%d.pdf", p_lo)))
diagnostica(var_hi)
diagnostica(var_lo)


# -----------------------------------------------------------------------------
# 7. Numeri citati nel report (macro LaTeX in numeri.tex) e salvataggio
# -----------------------------------------------------------------------------
macro <- function(nome, valore) sprintf("\\newcommand{\\%s}{%s}", nome, valore)
ccf_k <- function(coppia, tipo, k) ccf_tab[[coppia]][[tipo]][ccf_tab[[coppia]]$lag == k]

# coefficienti e p-value dell'equazione del compenso:
# \cfcpiA = coeff. di Delta cpi_{t-1}, \pvcpiA il suo p-value (A = lag 1, B = lag 2, ...)
macro_coef <- unlist(lapply(grep("\\.l[0-9]+$", nomi, value = TRUE), function(nm) {
  v <- sub("\\.l[0-9]+$", "", nm)
  j <- as.integer(sub("^.*\\.l", "", nm))
  c(macro(paste0("cf", v, LETTERS[j]), fmt(coef_eq[nm, 1])),
    macro(paste0("pv", v, LETTERS[j]), fmt_p(coef_eq[nm, 4])))
}))
macro_arma <- unlist(lapply(names(filtri), function(v) c(
  macro(paste0("arma", v), sprintf("ARMA(%d,%d)", filtri[[v]]$p, filtri[[v]]$q)),
  macro(paste0("lbDodici", v), fmt_p(filtri[[v]]$lb12)))))

scrivi(c(
  macro("nTot", n), macro("nTrain", n_train), macro("nTest", n_test),
  macro("inizioTrain", etichetta(time(X_train)[1])),
  macro("fineTrain", etichetta(tail(time(X_train), 1))),
  macro("inizioTest", etichetta(time(X_test)[1])),
  macro("fineTest", etichetta(tail(time(X_test), 1))),
  macro("Tdiff", nrow(DX_train)), macro("Teff", T_eff),
  macro("inizioEff", etichetta(time(DX_train)[p_hi + 1])),
  macro("pMax", p_max), macro("pAIC", p_aic), macro("pHQ", p_hq), macro("pBIC", p_bic),
  macro("pAICdodici", sel12["AIC(n)"]), macro("pBICdodici", sel12["SC(n)"]),
  macro("pAICnodum", sel_nodum["AIC(n)"]), macro("pBICnodum", sel_nodum["SC(n)"]),
  macro("parEq", K * p_scelto + n_det), macro("parEqMax", K * p_max + n_det),
  macro("pLo", p_lo), macro("pHi", p_hi), macro("pScelto", p_scelto),
  macro("LRstat", fmt(LR, 1)), macro("LRgdl", gdl), macro("LRp", fmt_p(LR_p)),
  macro("mediaComp", fmt(descr["comp", "media"], 2)), macro("mediaCpi", fmt(descr["cpi", "media"], 2)),
  macro("mediaProd", fmt(descr["prod", "media"], 2)),
  macro("sdPreComp", fmt(descr["comp", "sd_pre84"], 2)), macro("sdPostComp", fmt(descr["comp", "sd_post84"], 2)),
  macro("sdPreCpi", fmt(descr["cpi", "sd_pre84"], 2)), macro("sdPostCpi", fmt(descr["cpi", "sd_post84"], 2)),
  macro("sdPreProd", fmt(descr["prod", "sd_pre84"], 2)), macro("sdPostProd", fmt(descr["prod", "sd_post84"], 2)),
  macro("maxRadice", fmt(max(radici))),
  macro("corCompCpi", fmt(cor_res["comp", "cpi"], 2)), macro("corCompProd", fmt(cor_res["comp", "prod"], 2)),
  macro("corCpiProd", fmt(cor_res["cpi", "prod"], 2)),
  macro("anomali", anomali_txt[1]), macro("nAnomali", nrow(anomali)),
  macro("anomaliTutti", paste(anomali_txt, collapse = ", ")),
  macro("curtComp", fmt(curtosi["comp"], 1)), macro("curtCpi", fmt(curtosi["cpi"], 1)),
  macro("curtProd", fmt(curtosi["prod"], 1)),
  macro("sommaComp", fmt(somma_coef["comp"], 2)), macro("sommaCpi", fmt(somma_coef["cpi"], 2)),
  macro("sommaProd", fmt(somma_coef["prod"], 2)),
  macro("costComp", fmt(coef_eq["const", 1])), macro("Rdue", fmt(eq$r.squared, 2)),
  macro("sigmaComp", fmt(eq$sigma)),
  macro_coef,
  macro("aicLo", fmt(tab_conf["lo", "AIC"], 1)), macro("aicHi", fmt(tab_conf["hi", "AIC"], 1)),
  macro("bicLo", fmt(tab_conf["lo", "BIC"], 1)), macro("bicHi", fmt(tab_conf["hi", "BIC"], 1)),
  macro("kLo", tab_conf["lo", "k"]), macro("kHi", tab_conf["hi", "k"]),
  macro("ptLo", fmt_p(tab_conf["lo", "PT12_p"])), macro("ptHi", fmt_p(tab_conf["hi", "PT12_p"])),
  macro("radLo", fmt(tab_conf["lo", "max_radice"])), macro("radHi", fmt(tab_conf["hi", "max_radice"])),
  macro("acfCpiUno", fmt(sintesi_acf["cpi", "dif_r1"], 2)),
  macro("acfCompUno", fmt(sintesi_acf["comp", "dif_r1"], 2)),
  macro("lbProd", fmt_p(sintesi_acf["prod", "LB12_p"])),
  macro("cfDdue", fmt(coef_eq["d2020Q2", 1], 2)), macro("cfDtre", fmt(coef_eq["d2020Q3", 1], 2)),
  macro("cfDdueProd", fmt(coef(var_scelto$varresult$prod)["d2020Q2"], 2)),
  macro("cfDdueCpi", fmt(coef(var_scelto$varresult$cpi)["d2020Q2"], 2)),
  macro("zCovidComp", fmt(z_covid["2020Q2", "comp"], 1)), macro("zCovidProd", fmt(z_covid["2020Q2", "prod"], 1)),
  macro("zCovidCpi", fmt(z_covid["2020Q2", "cpi"], 1)), macro("zCovidCompTre", fmt(z_covid["2020Q3", "comp"], 1)),
  macro("LRdum", fmt(LR_dum, 1)), macro("LRdumGdl", gdl_dum), macro("LRdumP", fmt_p(LR_dum_p)),
  macro("diffCoefDum", fmt(diff_coef)),
  macro("curtCompNodum", fmt(curtosi_nodum["comp"], 1)), macro("curtProdNodum", fmt(curtosi_nodum["prod"], 1)),
  macro("corCompProdNodum", fmt(cor_res_nodum["comp", "prod"], 2)),
  macro("ptNodum", fmt_p(serial.test(var_scelto_nodum, lags.pt = 12, type = "PT.adjusted")$serial$p.value)),
  macro_arma,
  macro("bandaCcf", fmt(banda_ccf, 2)),
  macro("ccfCompCpiPiuUno",     fmt(ccf_k("comp_cpi", "sbiancata", 1), 2)),
  macro("ccfCompCpiMenoUno",    fmt(ccf_k("comp_cpi", "sbiancata", -1), 2)),
  macro("ccfCompCpiZeroGrezza", fmt(ccf_k("comp_cpi", "grezza", 0), 2)),
  macro("ccfCompCpiMinGrezza",  fmt(min(ccf_tab$comp_cpi$grezza), 2)),
  macro("ccfCompCpiMaxGrezza",  fmt(max(ccf_tab$comp_cpi$grezza), 2)),
  macro("ccfCpiProdZeroGrezza", fmt(ccf_k("cpi_prod", "grezza", 0), 2)),
  macro("ccfCpiProdZero",       fmt(ccf_k("cpi_prod", "sbiancata", 0), 2)),
  macro("ccfCompProdMenoTre",   fmt(ccf_k("comp_prod", "sbiancata", -3), 2)),
  macro("lbVentiquattrocomp",   fmt_p(filtri$comp$lb24)),
  macro("ccfCompProdZero",      fmt(ccf_k("comp_prod", "sbiancata", 0), 2)),
  macro("ccfCpiProdMenoUno",    fmt(ccf_k("cpi_prod", "sbiancata", -1), 2)),
  macro("ccfCpiProdMenoDue",    fmt(ccf_k("cpi_prod", "sbiancata", -2), 2))
), "numeri.tex")

saveRDS(list(p_max = p_max, selezione = sel, selezione_pmax12 = sel12,
             selezione_senza_dummy = sel_nodum, covid_train = covid_train,
             var_scelto_senza_dummy = var_scelto_nodum,
             LR_dummy = c(stat = LR_dum, gdl = gdl_dum, p = LR_dum_p),
             var_lo = var_lo, var_hi = var_hi, p_lo = p_lo, p_hi = p_hi,
             p_scelto = p_scelto, var_scelto = var_scelto,
             confronto = tab_conf, LR = c(stat = LR, gdl = gdl, p = LR_p),
             sintesi_acf = sintesi_acf, descrittive = descr,
             filtri_sbiancamento = filtri, residui_sbiancati = E_sb,
             ccf = ccf_tab),
        "oggetti/lab1_risultati.rds")

cat("\nFatto. Figure in", FIG, ", tabelle in lab1/tabelle, oggetti in oggetti/.\n")

