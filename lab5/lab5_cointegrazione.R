# =============================================================================
#  Progetto VAR-VECM - Gruppo "Scomodi" - Terna C, Stati Uniti
#  Laboratorio 5 - Radici unitarie e cointegrazione (ADF, KPSS, Engle-Granger)
#  Working directory: la cartella che contiene dati_USA_terna_C.csv e oggetti/
#  Tutte le analisi sono sul training set del Lab. 4 (1947Q1-2013Q3)
# =============================================================================

for (pk in c("urca", "lmtest"))
  if (!requireNamespace(pk, quietly = TRUE)) install.packages(pk)
library(urca)
library(lmtest)
source("lingua.R")   # lingua delle figure (LAB_LANG = it / en)
FIG <- cartella_fig("lab5")

for (cartella in c(FIG, "lab5/tabelle", "oggetti"))
  dir.create(cartella, recursive = TRUE, showWarnings = FALSE)

etichetta <- function(tt) {
  anno <- floor(tt + 1e-8)
  paste0(anno, "Q", round((tt - anno) * 4) + 1)
}
# numeri per LaTeX: il segno meno va in modo matematico
fmt    <- function(x, k = 3) {
  s <- formatC(x, format = "f", digits = k)
  ifelse(substr(s, 1, 1) == "-", paste0("\\ensuremath{", s, "}"), s)
}
fmt_p  <- function(p) ifelse(p < 0.001, "$<$0.001", fmt(p))
scrivi <- function(righe, file) writeLines(unlist(righe), file.path("lab5/tabelle", file))

col         <- c(comp = "#1b6ca8", cpi = "#d1495b", prod = "#2a9d8f")
nome_esteso <- c(comp = "Compenso", cpi = "CPI", prod = "Produttivit\\`a")


# -----------------------------------------------------------------------------
# 0. Dati: stessa divisione del Lab. 4 (test set = ultimi 48 trimestri)
# -----------------------------------------------------------------------------
d <- read.csv("dati_USA_terna_C.csv")
d$date <- as.Date(d$date)
n <- nrow(d)
stopifnot(!anyNA(d), d$date == seq(d$date[1], by = "quarter", length.out = n))

X <- ts(log(as.matrix(d[, c("comp", "cpi", "prod")])), start = c(1947, 1), frequency = 4)
variabili <- colnames(X)

n_test   <- 48
n_train  <- n - n_test
X_train  <- window(X, end = time(X)[n_train])
DX_train <- diff(X_train)      # differenze dei log: le statistiche ADF e KPSS non dipendono dalla scala
cat("Training:", etichetta(time(X)[1]), "-", etichetta(time(X)[n_train]), "(", n_train, "trimestri )\n")


# -----------------------------------------------------------------------------
# 1. ADF sui log-livelli e sulle differenze prime
# -----------------------------------------------------------------------------
# Deterministici: i log-livelli crescono nel tempo, quindi sotto l'alternativa
# sarebbero stazionari attorno a un trend -> costante e trend; le differenze
# hanno media positiva ma nessun trend (Lab. 1) -> solo costante.
# Ritardi: AIC con m_max = 8 (due anni, come q_max del VAR nel Lab. 1), poi
# controllo dell'autocorrelazione dei residui della regressione ausiliaria.
m_max <- 8

adf <- function(z, tipo, m = NULL, crit = "AIC") {
  a  <- if (is.null(m)) ur.df(z, type = tipo, lags = m_max, selectlags = crit) else ur.df(z, type = tipo, lags = m)
  co <- a@testreg$coefficients
  righe_lag <- grep("diff.lag", rownames(co))
  T_eff <- length(a@res)
  stat  <- a@teststat[1, ]
  list(tipo = tipo, m = length(righe_lag), m_camp = if (is.null(m)) m_max else m,
       T = T_eff, tau = stat[[1]], altre = stat[-1],
       cval = a@cval, res = a@res,
       # p-value di MacKinnon (1996) per la statistica tau
       p = punitroot(stat[[1]], N = T_eff, trend = c(none = "nc", drift = "c", trend = "ct")[[tipo]]),
       lb12 = Box.test(a@res, lag = 12, type = "Ljung-Box")$p.value,
       t_ultimo = if (length(righe_lag)) co[tail(righe_lag, 1), 3] else NA)
}

# Stessa regressione ausiliaria di ur.df con lm(), per il test LM di Breusch-Godfrey
# (il Ljung-Box non tiene conto che fra i regressori c'e' la variabile ritardata)
bg_adf <- function(z, ris, ordine) {
  z  <- as.numeric(z)
  dz <- diff(z)
  k  <- ris$m_camp
  E  <- embed(dz, k + 1)
  dati <- data.frame(dz = E[, 1], z1 = z[(k + 1):length(dz)], tt = (k + 1):length(dz))
  if (ris$m > 0) dati <- cbind(dati, setNames(as.data.frame(E[, 1 + seq_len(ris$m), drop = FALSE]),
                                             paste0("dz", seq_len(ris$m))))
  formula <- switch(ris$tipo, none = dz ~ . - 1 - tt, drift = dz ~ . - tt, trend = dz ~ .)
  fit <- lm(formula, data = dati)
  stopifnot(abs(coef(summary(fit))["z1", 3] - ris$tau) < 1e-8)    # stessa tau di ur.df
  bgtest(fit, order = ordine)$p.value
}

esito <- function(tau, cv) {     # cv: valori critici al 1%, 5%, 10% (negativi)
  if (tau < cv[1]) "rif. 1\\%" else if (tau < cv[2]) "rif. 5\\%" else if (tau < cv[3]) "rif. 10\\%" else "non rif."
}

livelli    <- lapply(setNames(variabili, variabili), function(v) adf(X_train[, v], "trend"))
differenze <- lapply(setNames(variabili, variabili), function(v) adf(DX_train[, v], "drift"))

# Procedura sequenziale del corso sui log-livelli: se phi3 (gamma = b = 0) non
# rifiuta, sotto H0 il trend non serve e si ripete il test con la sola costante
# (tau2; phi1: gamma = a = 0)
sequenziale <- lapply(setNames(variabili, variabili), function(v) {
  tr <- livelli[[v]]
  dr <- adf(X_train[, v], "drift")
  data.frame(variabile = v, m_trend = tr$m, phi3 = tr$altre[["phi3"]], togli_trend = tr$altre[["phi3"]] < tr$cval["phi3", "5pct"],
             m_drift = dr$m, tau2 = dr$tau, p_tau2 = dr$p, phi1 = dr$altre[["phi1"]],
             drift = dr$altre[["phi1"]] > dr$cval["phi1", "5pct"],
             # diagnostica della specificazione adottata (sola costante)
             lm4_drift = bg_adf(X_train[, v], dr, 4), lb12_drift = dr$lb12)
})
sequenziale <- do.call(rbind, sequenziale)
print(sequenziale, digits = 3)

# Autocorrelazione residua: Ljung-Box a 12 ritardi e LM di Breusch-Godfrey a 4 e 8
diagnostica <- do.call(rbind, lapply(variabili, function(v) rbind(
  data.frame(variabile = v, trasf = "livello", lb12 = livelli[[v]]$lb12,
             bg4 = bg_adf(X_train[, v], livelli[[v]], 4), bg8 = bg_adf(X_train[, v], livelli[[v]], 8)),
  data.frame(variabile = v, trasf = "diff", lb12 = differenze[[v]]$lb12,
             bg4 = bg_adf(DX_train[, v], differenze[[v]], 4), bg8 = bg_adf(DX_train[, v], differenze[[v]], 8)))))
print(diagnostica, digits = 3)

# Con il BIC i ritardi sono meno e per il compenso resta autocorrelazione a 12 ritardi
con_bic <- do.call(rbind, lapply(variabili, function(v) {
  a <- adf(X_train[, v], "trend", crit = "BIC")
  b <- adf(DX_train[, v], "drift", crit = "BIC")
  data.frame(variabile = v, m_liv = a$m, tau_liv = a$tau, lb12_liv = a$lb12,
             m_diff = b$m, tau_diff = b$tau, lb12_diff = b$lb12)
}))
print(con_bic, digits = 3)


# -----------------------------------------------------------------------------
# 2. Ordine di integrazione: KPSS e approfondimenti sul compenso
# -----------------------------------------------------------------------------
# KPSS: H0 = stazionarieta' (attorno a un trend per i livelli, a una media per le
# differenze). Finestra di Bartlett "short" (5 ritardi) e, come controllo, "long" (15)
kpss <- function(z, tipo, lags) {
  k <- ur.kpss(z, type = tipo, lags = lags)
  c(stat = k@teststat, k@cval[1, ], lag = k@lag)
}
kpss_tab <- do.call(rbind, lapply(variabili, function(v) rbind(
  data.frame(variabile = v, trasf = "livello", t(kpss(X_train[, v], "tau", "short")),
             long = kpss(X_train[, v], "tau", "long")[["stat"]], check.names = FALSE),
  data.frame(variabile = v, trasf = "diff", t(kpss(DX_train[, v], "mu", "short")),
             long = kpss(DX_train[, v], "mu", "long")[["stat"]], check.names = FALSE))))
print(kpss_tab, digits = 3)

esito_kpss <- function(stat, cv) {   # cv: 10%, 5%, 2.5%, 1%
  if (stat > cv[4]) "rif. 1\\%" else if (stat > cv[2]) "rif. 5\\%" else if (stat > cv[1]) "rif. 10\\%" else "non rif."
}

# Sensibilita' dell'ADF sulle differenze al numero di ritardi (ognuno sul proprio campione)
m_sens <- 1:12
sens <- lapply(setNames(variabili, variabili), function(v) {
  r <- lapply(m_sens, function(m) adf(DX_train[, v], "drift", m = m))
  data.frame(m = m_sens, tau = sapply(r, `[[`, "tau"), p = sapply(r, `[[`, "p"),
             lb12 = sapply(r, `[[`, "lb12"), t_ultimo = sapply(r, `[[`, "t_ultimo"),
             lm4 = sapply(r, function(a) bg_adf(DX_train[, v], a, 4)),
             lm8 = sapply(r, function(a) bg_adf(DX_train[, v], a, 8)))
})
print(sens$comp, digits = 3)
print(sens$cpi, digits = 3)

# Nei livelli del compenso la radice unitaria non e' rifiutata per nessun m
liv_comp_m   <- lapply(m_sens, function(m) adf(X_train[, "comp"], "trend", m = m))
tau_liv_comp <- sapply(liv_comp_m, `[[`, "tau")
lm_liv_comp  <- sapply(liv_comp_m, function(a) bg_adf(X_train[, "comp"], a, 4))
print(round(rbind(tau = tau_liv_comp, lm4 = lm_liv_comp), 3))

# phi1 (gamma = a = 0) nei livelli del compenso, solo costante, per ogni m da 1 a 12:
# con m = 8 rifiuta, ma i residui sono puliti (ne' LM(4) ne' LB(12) rifiutano) solo per
# m = 9 e m = 12, dove phi1 non rifiuta al 5% (sez. 1 del report)
liv_comp_dr <- lapply(m_sens, function(m) adf(X_train[, "comp"], "drift", m = m))
phi1_liv_comp <- data.frame(m = m_sens,
  phi1 = sapply(liv_comp_dr, function(a) a$altre[["phi1"]]),
  lm4  = sapply(liv_comp_dr, function(a) bg_adf(X_train[, "comp"], a, 4)),
  lb12 = sapply(liv_comp_dr, `[[`, "lb12"))
phi1_liv_comp$puliti <- phi1_liv_comp$lm4 >= 0.05 & phi1_liv_comp$lb12 >= 0.05
print(phi1_liv_comp, digits = 3)
cat("phi1 (livelli comp, costante) con residui puliti: m =", phi1_liv_comp$m[phi1_liv_comp$puliti],
    " phi1 =", round(phi1_liv_comp$phi1[phi1_liv_comp$puliti], 2), "\n")

# Delta(comp - cpi) per ogni m da 1 a 12 (sez. 2 del report)
tau_reale_m <- sapply(m_sens, function(m) adf(diff(X_train[, "comp"] - X_train[, "cpi"]), "drift", m = m)$tau)
print(round(tau_reale_m, 2))

# Da generale a specifico (Ng-Perron, come nelle slide): da m_max si toglie
# l'ultimo ritardo finche' non e' significativo al 5%
da_gen_a_spec <- function(z, tipo) {
  for (m in m_max:1) {
    a <- adf(z, tipo, m = m)
    if (abs(a$t_ultimo) > qnorm(0.975)) return(a)
  }
  adf(z, tipo, m = 0)
}
gts_comp <- da_gen_a_spec(DX_train[, "comp"], "drift")
gts_comp$lm4 <- bg_adf(DX_train[, "comp"], gts_comp, 4)
cat("Dcomp, da generale a specifico: m =", gts_comp$m, " tau =", round(gts_comp$tau, 3),
    " p =", round(gts_comp$p, 3), " LM(4) p =", round(gts_comp$lm4, 3), "\n")

# Il compenso nominale e' la somma di compenso reale e prezzi:
# Delta comp = Delta(comp - cpi) + Delta cpi
reale    <- X_train[, "comp"] - X_train[, "cpi"]
adf_reale  <- adf(diff(reale), "drift")
adf_reale$lm4 <- bg_adf(diff(reale), adf_reale, 4)
kpss_reale <- kpss(diff(reale), "mu", "short")
cat("Delta(comp - cpi): tau =", round(adf_reale$tau, 3), " m =", adf_reale$m, " LM(4) p =", round(adf_reale$lm4, 3),
    " KPSS =", round(kpss_reale[["stat"]], 3), "\n")

# Medie per decennio delle crescite trimestrali (x 100): la media non e' costante
medie_decennio <- aggregate(as.data.frame(100 * DX_train), by = list(decennio = 10 * floor(time(DX_train) / 10)), mean)
print(medie_decennio, digits = 3)

# Zivot-Andrews: radice unitaria contro stazionarieta' con un salto nella media
# in una data stimata dai dati
za <- lapply(c(differenze$comp$m, gts_comp$m), function(m) ur.za(DX_train[, "comp"], model = "intercept", lag = m))
za_tab <- data.frame(m = c(differenze$comp$m, gts_comp$m), stat = sapply(za, function(z) z@teststat),
                     rottura = sapply(za, function(z) etichetta(time(DX_train)[z@bpoint])))
print(za_tab)
print(za[[1]]@cval)

# Cambio di regime 1973-1982 (shock petroliferi, alta inflazione, disinflazione
# di Volcker fino al 1982): i cambiamenti di regime riducono la potenza dei test
dcomp <- DX_train[, "comp"]
# (a) ADF sulle differenze anche con costante e trend
adf_tr_dcomp <- adf(dcomp, "trend")
t_trend_dcomp <- ur.df(dcomp, type = "trend", lags = m_max, selectlags = "AIC")@testreg$coefficients["tt", 3]
# (b) ADF fuori dal regime: prima del 1973 e dal 1983
d_pre  <- window(dcomp, end = c(1972, 4))
d_post <- window(dcomp, start = c(1983, 1))
adf_pre  <- adf(d_pre, "drift");  adf_pre$lm4  <- bg_adf(d_pre, adf_pre, 4)
adf_post <- adf(d_post, "drift"); adf_post$lm4 <- bg_adf(d_post, adf_post, 4)
# (c) ADF sull'intero campione dopo aver tolto la media del regime (dummy con date
#     fissate a priori; con la dummy i valori critici non sono quelli ordinari)
regime  <- as.numeric(time(dcomp) >= 1973 & time(dcomp) < 1983)
u_reg   <- ts(residuals(lm(dcomp ~ regime)), start = start(dcomp), frequency = 4)
adf_reg <- adf(u_reg, "none"); adf_reg$lm4 <- bg_adf(u_reg, adf_reg, 4)
kpss_reg <- kpss(u_reg, "mu", "short")
# (d) ACF della crescita e della differenza seconda: un ACF(1) vicino a -0.5
#     nella differenza seconda indica una differenziazione di troppo
acf_dcomp  <- acf(dcomp, lag.max = 20, plot = FALSE)$acf[-1]
acf_d2comp <- acf(diff(dcomp), lag.max = 20, plot = FALSE)$acf[-1]
# medie della crescita di compenso e CPI nei tre periodi (x 100)
periodo <- cut(time(DX_train), c(1947, 1973, 1983, 2014), right = FALSE)
medie_regime <- 100 * sapply(c("comp", "cpi"), function(v) tapply(DX_train[, v], periodo, mean))
print(rbind(trend = unlist(adf_tr_dcomp[c("m", "tau", "p", "lb12")]),
            pre = unlist(adf_pre[c("m", "tau", "p", "lb12")]), post = unlist(adf_post[c("m", "tau", "p", "lb12")]),
            regime = c(unlist(adf_reg[c("m", "tau")]), NA, adf_reg$lb12)), digits = 3)
print(round(medie_regime, 2))


# -----------------------------------------------------------------------------
# 3. Relazione di lungo periodo stimata con OLS sui log-livelli
# -----------------------------------------------------------------------------
# Equazione principale: compenso nominale in funzione di prezzi e produttivita'.
# Le altre due normalizzazioni servono per il punto 5.
dati_lp <- as.data.frame(X_train)
lungo <- lapply(setNames(variabili, variabili), function(dip) {
  fit <- lm(reformulate(setdiff(variabili, dip), dip), data = dati_lp)
  u   <- ts(resid(fit), start = start(X_train), frequency = 4)
  b   <- coef(fit)
  # vettore (dip = 1, altre = -b) riscritto con il compenso normalizzato a 1
  beta <- setNames(c(1, -b[-1]), c(dip, names(b)[-1]))[variabili]
  list(fit = fit, u = u, coef = b, R2 = summary(fit)$r.squared,
       DW = sum(diff(u)^2) / sum(u^2), acf = acf(u, lag.max = 20, plot = FALSE)$acf[-1],
       su_comp = c(cpi = -beta[["cpi"]] / beta[["comp"]], prod = -beta[["prod"]] / beta[["comp"]]))
})
print(sapply(lungo, function(l) c(l$coef, R2 = l$R2, DW = l$DW)), digits = 3)
print(sapply(lungo, `[[`, "su_comp"), digits = 3)

# Stessa regressione sulle differenze: se il legame nei livelli fosse solo
# l'effetto dei trend comuni, nelle differenze R2 e coefficienti cambiano molto
fit_diff <- lm(comp ~ cpi + prod, data = as.data.frame(DX_train))
print(summary(fit_diff)$coefficients, digits = 3)
cat("R2 in differenze:", round(summary(fit_diff)$r.squared, 3), "\n")

# chi e' sopra e chi e' sotto la relazione stimata
u_comp <- lungo$comp$u
cat("Residuo comp: max", etichetta(time(u_comp)[which.max(u_comp)]), round(100 * max(u_comp), 1),
    " min", etichetta(time(u_comp)[which.min(u_comp)]), round(100 * min(u_comp), 1), "\n")


# -----------------------------------------------------------------------------
# 4-5. Engle-Granger: ADF sui residui, senza intercetta e senza trend
# -----------------------------------------------------------------------------
# Valori critici di MacKinnon indicati nella consegna (3 variabili, 100 oss.,
# regressione di cointegrazione con intercetta): non quelli dell'ADF ordinario
cv_eg <- c("1pct" = -4.443, "5pct" = -3.828, "10pct" = -3.515)

eg <- lapply(setNames(variabili, variabili), function(dip) {
  u <- lungo[[dip]]$u
  a <- adf(u, "none")
  # robustezza: tutti i ritardi da 0 a m_max
  tau_m <- sapply(0:m_max, function(m) adf(u, "none", m = m)$tau)
  data.frame(dipendente = dip, m = a$m, T = a$T, tau = a$tau, lb12 = a$lb12,
             bg4 = bg_adf(u, a, 4), tau_min_m = min(tau_m), tau_max_m = max(tau_m),
             esito = esito(a$tau, cv_eg))
})
eg <- do.call(rbind, eg)
print(eg, digits = 3)

# Vettore suggerito dalla domanda di ricerca, (1, -1, -1): compenso reale
# (deflazionato col CPI) meno produttivita'. Con beta noto si usano i valori
# critici ordinari dell'ADF; costante perche' la combinazione ha media non nulla
quota   <- X_train[, "comp"] - X_train[, "cpi"] - X_train[, "prod"]
adf_quota <- adf(quota, "drift")
cat("comp - cpi - prod: tau =", round(adf_quota$tau, 3), " m =", adf_quota$m, " p =", round(adf_quota$p, 3), "\n")
cat("massimo", etichetta(time(quota)[which.max(quota)]), " minimo", etichetta(time(quota)[which.min(quota)]),
    " calo", round(100 * (max(quota) - min(quota)), 1), "punti log\n")
# fra il massimo e il minimo: crescita del compenso reale e della produttivita'
i_inizio <- which.max(quota)
i_fine   <- which.min(quota)
cat("compenso reale +", round(100 * (reale[i_fine] - reale[i_inizio]), 1),
    " produttivita' +", round(100 * (X_train[i_fine, "prod"] - X_train[i_inizio, "prod"]), 1), "punti log\n")


# -----------------------------------------------------------------------------
# 6. Figura: residui delle tre regressioni di lungo periodo e loro ACF
# -----------------------------------------------------------------------------
titolo <- c(comp = "comp ~ cpi + prod", cpi = "cpi ~ comp + prod", prod = "prod ~ comp + cpi")
pdf(file.path(FIG, "fig1_residui.pdf"), width = 7.5, height = 3.9)
par(mfrow = c(2, 3), mar = c(2.4, 3.1, 1.8, 0.6), las = 1,
    cex.main = 0.9, cex.axis = 0.75, cex.lab = 0.8, mgp = c(1.9, 0.45, 0))
lim <- range(sapply(lungo, function(l) 100 * range(l$u)))
for (dip in variabili) {
  u <- lungo[[dip]]$u
  plot(100 * u, ylim = lim, col = col[dip], lwd = 1.4, xlab = "",
       ylab = if (dip == "comp") trad("100 \u00d7 residuo") else "", main = titolo[dip])
  abline(h = 0, col = "grey60")
}
banda <- 1.96 / sqrt(n_train)
for (dip in variabili) {
  plot(1:20, lungo[[dip]]$acf, type = "h", lwd = 2, col = col[dip], ylim = c(-0.2, 1),
       xlab = "", ylab = if (dip == "comp") "ACF" else "", main = paste(trad("ACF dei residui,"), dip))
  abline(h = 0, col = "grey60")
  abline(h = c(-1, 1) * banda, lty = 2, col = "grey40")
  mtext(trad("ritardo (trimestri)"), side = 1, line = 1.4, cex = 0.55)
}
dev.off()


# -----------------------------------------------------------------------------
# 7. Tabelle LaTeX, numeri citati nel report e salvataggio
# -----------------------------------------------------------------------------
cv_tau <- function(r) r$cval[1, c("1pct", "5pct", "10pct")]
riga_adf <- function(v, trasf) {
  r <- if (trasf == "livello") livelli[[v]] else differenze[[v]]
  k <- kpss_tab[kpss_tab$variabile == v & kpss_tab$trasf == trasf, ]
  g <- diagnostica[diagnostica$variabile == v & diagnostica$trasf == trasf, ]
  sprintf("%s & %s & %s & %d & %s & %s & %s & %s & %s & %s & %s & %s \\\\",
          if (trasf == "livello") nome_esteso[v] else "",
          if (trasf == "livello") "log-livello" else "diff. prima",
          if (trasf == "livello") "c, t ($\\tau_3$)" else "c ($\\tau_2$)",
          r$m, fmt(r$tau, 2), fmt(cv_tau(r)[2], 2), fmt_p(r$p), fmt_p(g$bg4), fmt(r$lb12, 2),
          esito(r$tau, cv_tau(r)), fmt(k$stat, 2),
          esito_kpss(k$stat, unlist(k[c("10pct", "5pct", "2.5pct", "1pct")])))
}
righe_seq <- sprintf("%s & %d & %s & %s & %d & %s & %s & %s \\\\", nome_esteso[sequenziale$variabile],
                     sequenziale$m_trend, fmt(sapply(livelli, `[[`, "tau")[sequenziale$variabile], 2),
                     fmt(sequenziale$phi3, 2), sequenziale$m_drift,
                     fmt(sequenziale$tau2, 2), fmt_p(sequenziale$p_tau2), fmt(sequenziale$phi1, 2))
cv_seq <- livelli$comp$cval
cv_dr  <- adf(X_train[, "comp"], "drift")$cval
scrivi(c("\\begin{tabular}{llcrrrrrrlrl}", "\\toprule",
         "\\multicolumn{12}{l}{\\textit{Pannello A -- Test ADF e KPSS}} \\\\",
         " & & \\multicolumn{8}{c}{ADF ($H_0$: radice unitaria)} & \\multicolumn{2}{c}{KPSS ($H_0$: stazionariet\\`a)} \\\\",
         "\\cmidrule(lr){3-10}\\cmidrule(lr){11-12}",
         "Serie & Trasformazione & Modello & $m$ & $\\tau$ & VC 5\\% & p-value & LM(4) & LB(12) & Esito & $\\eta$ & Esito \\\\",
         "\\midrule",
         unlist(lapply(variabili, function(v) c(riga_adf(v, "livello"), riga_adf(v, "diff"),
                                                 if (v != tail(variabili, 1)) "\\addlinespace"))),
         "\\bottomrule", "\\end{tabular}",
         "", "\\vspace{2mm}", "",
         "\\begin{tabular}{lrrrrrrr}", "\\toprule",
         "\\multicolumn{8}{l}{\\textit{Pannello B -- Procedura sequenziale sui log-livelli}} \\\\",
         " & \\multicolumn{3}{c}{(i)--(ii) Costante e trend} & \\multicolumn{4}{c}{(iii) Solo costante} \\\\",
         "\\cmidrule(lr){2-4}\\cmidrule(lr){5-8}",
         "Serie & $m$ & $\\tau_3$ & $\\phi_3$ & $m$ & $\\tau_2$ & p-value & $\\phi_1$ \\\\",
         " & & $\\gamma=0$ & $\\gamma=b=0$ & & $\\gamma=0$ & & $\\gamma=a=0$ \\\\", "\\midrule",
         righe_seq,
         sprintf("\\addlinespace VC 5\\%% & & %s & %s & & %s & & %s \\\\",
                 fmt(cv_seq["tau3", "5pct"], 2), fmt(cv_seq["phi3", "5pct"], 2),
                 fmt(cv_dr["tau2", "5pct"], 2), fmt(cv_dr["phi1", "5pct"], 2)),
         "\\bottomrule", "\\end{tabular}"), "tab1_adf.tex")

eq_tex <- function(dip) {
  b <- lungo[[dip]]$coef
  altre <- names(b)[-1]
  segno <- function(x) if (x < 0) "-" else "+"
  sprintf("$\\mathrm{%s} = %s %s %s\\,\\mathrm{%s} %s %s\\,\\mathrm{%s}$", dip, fmt(b[1], 2), segno(b[2]),
          fmt(abs(b[2]), 2), altre[1], segno(b[3]), fmt(abs(b[3]), 2), altre[2])
}
righe_eg <- sapply(variabili, function(dip) {
  l <- lungo[[dip]]
  e <- eg[eg$dipendente == dip, ]
  sprintf("%s & %s & %s & %s & %s & %s & %d & %s & %s & %s & %s \\\\", nome_esteso[dip], eq_tex(dip),
          fmt(l$R2, 3), fmt(l$DW, 3), fmt(l$su_comp[["cpi"]], 2), fmt(l$su_comp[["prod"]], 2),
          e$m, fmt(e$tau, 2), fmt(e$bg4, 2), fmt(e$lb12, 2), e$esito)
})
scrivi(c("\\begin{tabular}{llrrrrrrrrl}", "\\toprule",
         " & & & & \\multicolumn{2}{c}{Su comp} & \\multicolumn{5}{c}{ADF sui residui} \\\\",
         "\\cmidrule(lr){5-6}\\cmidrule(lr){7-11}",
         "Dipendente & Relazione stimata (OLS) & $R^2$ & DW & cpi & prod & $m$ & $\\tau$ & LM(4) & LB(12) & Esito \\\\",
         "\\midrule", righe_eg, "\\midrule",
         sprintf("\\multicolumn{6}{l}{Vettore imposto $(1,-1,-1)$: comp $-$ cpi $-$ prod, ADF con costante} & %d & %s & %s & %s & %s \\\\",
                 adf_quota$m, fmt(adf_quota$tau, 2), fmt(bg_adf(quota, adf_quota, 4), 2), fmt(adf_quota$lb12, 2),
                 esito(adf_quota$tau, cv_tau(adf_quota))),
         "\\bottomrule", "\\end{tabular}"), "tab2_engle_granger.tex")

macro <- function(nome, valore) sprintf("\\newcommand{\\%s}{%s}", nome, valore)
Nome_v <- c(comp = "Comp", cpi = "Cpi", prod = "Prod")
macro_adf <- unlist(lapply(variabili, function(v) {
  L <- livelli[[v]]; D <- differenze[[v]]; s <- sequenziale[sequenziale$variabile == v, ]
  b <- con_bic[con_bic$variabile == v, ]
  k <- kpss_tab[kpss_tab$variabile == v, ]
  c(macro(paste0("mLiv", Nome_v[v]), L$m), macro(paste0("tauLiv", Nome_v[v]), fmt(L$tau, 2)),
    macro(paste0("mDiff", Nome_v[v]), D$m), macro(paste0("tauDiff", Nome_v[v]), fmt(D$tau, 2)),
    macro(paste0("pDiff", Nome_v[v]), fmt_p(D$p)), macro(paste0("pLiv", Nome_v[v]), fmt_p(L$p)),
    macro(paste0("phiTre", Nome_v[v]), fmt(s$phi3, 2)), macro(paste0("tauDue", Nome_v[v]), fmt(s$tau2, 2)),
    macro(paste0("phiUno", Nome_v[v]), fmt(s$phi1, 2)),
    macro(paste0("lmDrift", Nome_v[v]), fmt_p(s$lm4_drift)), macro(paste0("lbDrift", Nome_v[v]), fmt_p(s$lb12_drift)),
    macro(paste0("mBicLiv", Nome_v[v]), b$m_liv), macro(paste0("lbBicLiv", Nome_v[v]), fmt_p(b$lb12_liv)),
    macro(paste0("mBicDiff", Nome_v[v]), b$m_diff), macro(paste0("tauBicDiff", Nome_v[v]), fmt(b$tau_diff, 2)),
    macro(paste0("lbBicDiff", Nome_v[v]), fmt_p(b$lb12_diff)),
    macro(paste0("kpssLiv", Nome_v[v]), fmt(k$stat[k$trasf == "livello"], 2)),
    macro(paste0("kpssDiff", Nome_v[v]), fmt(k$stat[k$trasf == "diff"], 2)),
    macro(paste0("kpssLongLiv", Nome_v[v]), fmt(k$long[k$trasf == "livello"], 2)),
    macro(paste0("kpssLongDiff", Nome_v[v]), fmt(k$long[k$trasf == "diff"], 2)),
    macro(paste0("coef", Nome_v[v]), fmt(lungo[[v]]$coef, 2)[1]),
    macro(paste0("rDue", Nome_v[v]), fmt(lungo[[v]]$R2, 3)), macro(paste0("dw", Nome_v[v]), fmt(lungo[[v]]$DW, 3)),
    macro(paste0("acfUno", Nome_v[v]), fmt(lungo[[v]]$acf[1], 2)),
    macro(paste0("acfVenti", Nome_v[v]), fmt(lungo[[v]]$acf[20], 2)),
    macro(paste0("cpiSuComp", Nome_v[v]), fmt(lungo[[v]]$su_comp[["cpi"]], 2)),
    macro(paste0("prodSuComp", Nome_v[v]), fmt(lungo[[v]]$su_comp[["prod"]], 2)),
    macro(paste0("mEg", Nome_v[v]), eg$m[eg$dipendente == v]),
    macro(paste0("tauEg", Nome_v[v]), fmt(eg$tau[eg$dipendente == v], 2)),
    macro(paste0("lbEg", Nome_v[v]), fmt(eg$lb12[eg$dipendente == v], 2)))
}))

# Delta comp: l'ADF rifiuta al 5% per m = 1, ..., m_rif e non rifiuta piu' dopo
cv5_drift <- differenze$comp$cval["tau2", "5pct"]
rif   <- sens$comp$tau < cv5_drift
m_rif <- which.min(rif) - 1
stopifnot(all(rif[1:m_rif]), !any(rif[-(1:m_rif)]))
# ritardi con residui puliti (ne' LM(4) ne' LB(12) rifiutano al 5%): l'ADF non rifiuta
puliti <- sens$comp$m[sens$comp$lm4 >= 0.05 & sens$comp$lb12 >= 0.05]
stopifnot(!any(rif[puliti]))
elenco <- function(x) if (length(x) == 1) as.character(x) else paste(paste(head(x, -1), collapse = ", "), "e", tail(x, 1))
b_comp <- lungo$comp$coef

scrivi(c(
  macro("nTrain", n_train), macro("fineTrain", etichetta(time(X)[n_train])), macro("mMax", m_max),
  macro("Tliv", livelli$comp$T), macro("Tdiff", differenze$comp$T),
  macro_adf,
  macro("cvDriftCinque", fmt(cv5_drift, 2)), macro("cvPhiUno", fmt(cv_dr["phi1", "5pct"], 2)),
  macro("cvKpssTau", fmt(kpss_tab[1, "5pct"], 3)), macro("cvKpssMu", fmt(kpss_tab[2, "5pct"], 3)),
  macro("mRifComp", m_rif),
  macro("mGtsComp", gts_comp$m), macro("pGtsComp", fmt_p(gts_comp$p)),
  macro("tauRealeDiff", fmt(adf_reale$tau, 2)), macro("mRealeDiff", adf_reale$m),
  macro("kpssRealeDiff", fmt(kpss_reale[["stat"]], 2)),
  macro("zaStat", fmt(za_tab$stat[1], 2)), macro("zaStatGts", fmt(za_tab$stat[2], 2)), macro("zaRottura", za_tab$rottura[1]),
  macro("zaCvCinque", fmt(za[[1]]@cval[2], 2)), macro("zaCvDieci", fmt(za[[1]]@cval[3], 2)),
  macro("bZero", fmt(b_comp[1], 2)), macro("bCpi", fmt(b_comp[["cpi"]], 2)), macro("bProd", fmt(b_comp[["prod"]], 2)),
  macro("rDueDiff", fmt(summary(fit_diff)$r.squared, 2)),
  macro("bCpiDiff", fmt(coef(fit_diff)[["cpi"]], 2)), macro("bProdDiff", fmt(coef(fit_diff)[["prod"]], 2)),
  macro("uMaxData", etichetta(time(u_comp)[which.max(u_comp)])), macro("uMax", fmt(100 * max(u_comp), 1)),
  macro("uMinData", etichetta(time(u_comp)[which.min(u_comp)])), macro("uMin", fmt(100 * min(u_comp), 1)),
  macro("egTauPiuNeg", fmt(min(eg$tau_min_m), 2)),
  macro("tauQuota", fmt(adf_quota$tau, 2)),
  macro("quotaMaxData", etichetta(time(quota)[i_inizio])), macro("quotaMinData", etichetta(time(quota)[i_fine])),
  macro("crescitaComp", fmt(100 * mean(DX_train[, "comp"]), 2)), macro("crescitaCpi", fmt(100 * mean(DX_train[, "cpi"]), 2)),
  macro("crescitaProd", fmt(100 * mean(DX_train[, "prod"]), 2)),
  macro("tauLivCompMin", fmt(min(tau_liv_comp), 2)), macro("tauLivCompMax", fmt(max(tau_liv_comp), 2)),
  macro("lmGtsComp", fmt_p(gts_comp$lm4)),
  macro("lmLivComp", fmt_p(diagnostica$bg4[1])), macro("lmDiffComp", fmt_p(diagnostica$bg4[2])),
  macro("tauRealeMenoNeg", fmt(max(tau_reale_m), 2)),
  macro("nLmDiffComp", sum(sens$comp$lm4 < 0.05)), macro("nLmLivComp", sum(lm_liv_comp < 0.05)),
  macro("bEqCpiComp", fmt(lungo$cpi$coef[["comp"]], 2)), macro("bEqCpiProd", fmt(lungo$cpi$coef[["prod"]], 2)),
  macro("crescitaRealeSessantaDieci", fmt(100 * (reale[i_fine] - reale[i_inizio]), 0)),
  macro("crescitaProdSessantaDieci", fmt(100 * (X_train[i_fine, "prod"] - X_train[i_inizio, "prod"]), 0)),
  macro("mediaCompSessanta", fmt(medie_decennio$comp[medie_decennio$decennio == 1960], 2)),
  macro("mediaCompSettanta", fmt(medie_decennio$comp[medie_decennio$decennio == 1970], 2)),
  macro("mediaCompNovanta", fmt(medie_decennio$comp[medie_decennio$decennio == 1990], 2)),
  macro("mPulitiDiffComp", elenco(puliti)),
  # cambio di regime 1973-1982 (sez. 2)
  macro("mTrDComp", adf_tr_dcomp$m), macro("tauTrDComp", fmt(adf_tr_dcomp$tau, 2)),
  macro("pTrDComp", fmt_p(adf_tr_dcomp$p)), macro("tTrendDComp", fmt(t_trend_dcomp, 2)),
  # trend nelle differenze: phi3 (gamma = b = 0), non la t del trend, che sotto H0 non e' una t usuale
  macro("phiTreDComp", fmt(adf_tr_dcomp$altre[["phi3"]], 2)), macro("cvPhiTreCinque", fmt(adf_tr_dcomp$cval["phi3", "5pct"], 2)),
  macro("mPre", adf_pre$m), macro("tauPre", fmt(adf_pre$tau, 2)), macro("pPre", fmt_p(adf_pre$p)),
  macro("lmPre", fmt_p(adf_pre$lm4)), macro("lbPre", fmt_p(adf_pre$lb12)),
  macro("mPost", adf_post$m), macro("tauPost", fmt(adf_post$tau, 2)), macro("pPost", fmt_p(adf_post$p)),
  macro("lmPost", fmt_p(adf_post$lm4)),
  macro("mReg", adf_reg$m), macro("tauReg", fmt(adf_reg$tau, 2)),
  macro("lmReg", fmt_p(adf_reg$lm4)), macro("lbReg", fmt_p(adf_reg$lb12)),
  macro("kpssReg", fmt(kpss_reg[["stat"]], 2)),
  macro("cvDriftUno", fmt(differenze$comp$cval["tau2", "1pct"], 2)),
  macro("acfDCompUno", fmt(acf_dcomp[1], 2)), macro("acfDCompMax", fmt(max(acf_dcomp), 2)),
  macro("acfDCompVenti", fmt(acf_dcomp[20], 2)), macro("acfDDCompUno", fmt(acf_d2comp[1], 2)),
  macro("mediaPre", fmt(medie_regime[1, "comp"], 2)), macro("mediaReg", fmt(medie_regime[2, "comp"], 2)),
  macro("mediaPost", fmt(medie_regime[3, "comp"], 2)),
  macro("mediaCpiPre", fmt(medie_regime[1, "cpi"], 2)), macro("mediaCpiReg", fmt(medie_regime[2, "cpi"], 2)),
  macro("mediaCpiPost", fmt(medie_regime[3, "cpi"], 2))
), "numeri.tex")

saveRDS(list(X_train = X_train, m_max = m_max, adf_livelli = livelli, adf_differenze = differenze,
             sequenziale = sequenziale, diagnostica = diagnostica, con_bic = con_bic, kpss = kpss_tab,
             sensibilita_ritardi = sens, da_gen_a_spec_comp = gts_comp, adf_comp_reale = adf_reale,
             zivot_andrews = za_tab,
             regime = list(adf_trend = adf_tr_dcomp, pre = adf_pre, post = adf_post, depurata = adf_reg,
                           kpss_depurata = kpss_reg, medie = medie_regime, acf_dcomp = acf_dcomp, acf_d2comp = acf_d2comp),
             lungo_periodo = lungo, regressione_differenze = fit_diff,
             engle_granger = eg, adf_vettore_imposto = adf_quota),
        "oggetti/lab5_risultati.rds")


cat("\nFatto. Figure in", FIG, ", tabelle in lab5/tabelle, oggetti in oggetti/.\n")
