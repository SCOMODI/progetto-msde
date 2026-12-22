# =============================================================================
#  Progetto VAR-VECM - Gruppo "Scomodi" - Terna C, Stati Uniti
#  Laboratorio 4 - Previsioni del VAR contro benchmark ARIMA univariati
#  Working directory: la cartella che contiene dati_USA_terna_C.csv e oggetti/
# =============================================================================

for (pk in c("vars", "forecast"))
  if (!requireNamespace(pk, quietly = TRUE)) install.packages(pk)
library(vars)
library(forecast)
source("lingua.R")   # lingua delle figure (LAB_LANG = it / en)
FIG <- cartella_fig("lab4")

for (cartella in c(FIG, "lab4/tabelle", "oggetti"))
  dir.create(cartella, recursive = TRUE, showWarnings = FALSE)

etichetta <- function(tt) {
  anno <- floor(tt + 1e-8)
  paste0(anno, "Q", round((tt - anno) * 4) + 1)
}
fmt    <- function(x, k = 3) formatC(x, format = "f", digits = k)
fmt_p  <- function(p) ifelse(p < 0.001, "$<$0.001", fmt(p))
scrivi <- function(righe, file) writeLines(unlist(righe), file.path("lab4/tabelle", file))

col      <- c(comp = "#1b6ca8", cpi = "#d1495b", prod = "#2a9d8f")
nome_tex <- c(comp = "comp", cpi = "cpi", prod = "prod")
nome_v   <- trad(c(comp = "Compenso", cpi = "CPI", prod = "Produttivit\u00e0"))


# -----------------------------------------------------------------------------
# 1. Nuova divisione training/test
# -----------------------------------------------------------------------------
# Il test set passa da 12 a 48 trimestri: piu' previsioni da valutare e il COVID
# cade nel test, quindi nel training non servono piu' le dummy D2020Q2 e D2020Q3.
d <- read.csv("dati_USA_terna_C.csv")
d$date <- as.Date(d$date)
n <- nrow(d)
stopifnot(!anyNA(d), d$date == seq(d$date[1], by = "quarter", length.out = n))

anno0 <- as.numeric(format(d$date[1], "%Y"))
trim0 <- (as.numeric(format(d$date[1], "%m")) - 1) %/% 3 + 1
X <- ts(log(as.matrix(d[, c("comp", "cpi", "prod")])), start = c(anno0, trim0), frequency = 4)
variabili <- colnames(X)
K <- length(variabili)

n_test  <- 48
n_train <- n - n_test
X_train  <- window(X, end = time(X)[n_train])
DX       <- 100 * diff(X)
DX_train <- 100 * diff(X_train)
cat("Training:", etichetta(time(X)[1]), "-", etichetta(time(X)[n_train]), "(", n_train, "trimestri )\n")
cat("Test    :", etichetta(time(X)[n_train + 1]), "-", etichetta(time(X)[n]), "(", n_test, "trimestri )\n")

# file nuovo: i laboratori 1-3 continuano a leggere dati_split.rds
saveRDS(list(d = d, X = X, DX = DX, X_train = X_train, DX_train = DX_train,
             n = n, n_train = n_train, n_test = n_test),
        "oggetti/dati_split_lab4.rds")


# -----------------------------------------------------------------------------
# 2. VAR sul nuovo training: stessa procedura del Lab. 1, senza dummy
# -----------------------------------------------------------------------------
p_max <- 8
sel   <- VARselect(DX_train, lag.max = p_max, type = "const")
sel12 <- VARselect(DX_train, lag.max = 12, type = "const")$selection
print(rbind(pmax8 = sel$selection, pmax12 = sel12))

p_aic <- unname(sel$selection["AIC(n)"])
p_hq  <- unname(sel$selection["HQ(n)"])
p_bic <- unname(sel$selection["SC(n)"])
p_lo  <- p_bic
p_hi  <- max(p_aic, p_bic + 1)

# i due ordini sullo stesso campione effettivo, cosi' AIC, BIC e LR sono confrontabili
stima_var <- function(q) VAR(window(DX_train, start = time(DX_train)[p_hi - q + 1]), p = q, type = "const")
var_lo <- stima_var(p_lo)
var_hi <- stima_var(p_hi)
T_eff  <- var_hi$obs

logdet <- function(m) log(det(crossprod(resid(m)) / nrow(resid(m))))
confronto <- function(m) {
  k  <- K * length(coef(m$varresult[[1]]))
  ll <- as.numeric(logLik(m))
  c(p = m$p, k = k, logLik = ll, AIC = -2 * ll + 2 * k, BIC = -2 * ll + log(m$obs) * k,
    max_radice = max(roots(m)),
    PT12_p = unname(serial.test(m, lags.pt = 12, type = "PT.adjusted")$serial$p.value))
}
tab_conf <- rbind(lo = confronto(var_lo), hi = confronto(var_hi))
print(round(tab_conf, 3))

# LR con la correzione di Sims, come nel Lab. 1
gdl  <- K^2 * (p_hi - p_lo)
LR   <- (T_eff - (K * p_hi + 1)) * (logdet(var_lo) - logdet(var_hi))
LR_p <- pchisq(LR, df = gdl, lower.tail = FALSE)
cat("LR =", round(LR, 2), " gdl =", gdl, " p-value =", signif(LR_p, 3), "\n")

p <- if (LR_p < 0.05) p_hi else p_lo      # stesso esito del Lab. 1: VAR(3)
var_train <- VAR(DX_train, p = p, type = "const")
stopifnot(max(roots(var_train)) < 1)
cat("VAR scelto: VAR(", p, ") con costante, T =", var_train$obs, "\n")


# -----------------------------------------------------------------------------
# 3. Benchmark ARIMA univariati sul training
# -----------------------------------------------------------------------------
# Stessa trasformazione del VAR: ARMA(p, q) con media su 100 x diff. log, cioe'
# ARIMA(p, 1, q) con drift sul log. Partiamo da ACF e PACF delle differenze
# (come nella Tab. 1 del Lab. 1, ora sul nuovo training).
banda <- 1.96 / sqrt(nrow(DX_train))
sintesi_acf <- t(sapply(variabili, function(v) {
  a  <- acf(as.numeric(DX_train[, v]), lag.max = 12, plot = FALSE)$acf[-1]
  pa <- pacf(as.numeric(DX_train[, v]), lag.max = 12, plot = FALSE)$acf
  c(acf1 = a[1], acf4 = a[4], acf8 = a[8], pacf1 = pa[1],
    pacf_sign_1_8 = sum(abs(pa[1:8]) > banda),
    LB12_p = Box.test(DX_train[, v], lag = 12, type = "Ljung-Box")$p.value)
}))
print(round(sintesi_acf, 3))

# Pochi candidati per serie, suggeriti dai correlogrammi:
#  - comp: ACF bassa ma che si spegne lentamente (0.2-0.4 fino al lag 11) -> ARMA(1,1);
#    PACF significativa fino al lag 4 -> AR(4); ARMA(2,1) e' la scelta di auto.arima
#  - cpi : PACF dominata dal lag 1 (0.73) ma non nulla ai lag 3-4 -> AR(1), ARMA(1,1), ARMA(3,1)
#  - prod: differenze quasi rumore bianco gia' nel Lab. 1 -> costante sola, AR(1), AR(2)
candidati <- list(comp = list(c(1, 1), c(2, 1), c(4, 0)),
                  cpi  = list(c(1, 0), c(1, 1), c(3, 1)),
                  prod = list(c(0, 0), c(1, 0), c(2, 0)))
stima_arma <- function(z, pq) Arima(z, order = c(pq[1], 0, pq[2]), include.mean = TRUE)

tab_candidati <- do.call(rbind, lapply(variabili, function(v) do.call(rbind, lapply(candidati[[v]], function(pq) {
  m <- stima_arma(DX_train[, v], pq)
  data.frame(variabile = v, p = pq[1], q = pq[2], loglik = m$loglik, aic = m$aic, bic = m$bic,
             lb12_p = Box.test(resid(m), lag = 12, type = "Ljung-Box", fitdf = sum(pq))$p.value,
             lb24_p = Box.test(resid(m), lag = 24, type = "Ljung-Box", fitdf = sum(pq))$p.value)
}))))
print(tab_candidati, digits = 4)

# LR fra il modello piccolo e quello grande di ciascuna serie
lr_arma <- function(v, piccolo, grande) {
  r  <- tab_candidati[tab_candidati$variabile == v, ]
  ll <- function(pq) r$loglik[r$p == pq[1] & r$q == pq[2]]
  stat <- 2 * (ll(grande) - ll(piccolo))
  c(stat = stat, gdl = sum(grande) - sum(piccolo),
    p = pchisq(stat, sum(grande) - sum(piccolo), lower.tail = FALSE))
}
LR_arma <- rbind(comp = lr_arma("comp", c(1, 1), c(2, 1)),
                 cpi  = lr_arma("cpi",  c(1, 1), c(3, 1)),
                 prod = lr_arma("prod", c(0, 0), c(2, 0)))
print(round(LR_arma, 4))

# Stesso criterio del Lab. 1 per il VAR: parametri in piu' solo se il guadagno e' netto
# e servono a togliere autocorrelazione dai residui.
#  - comp: ARMA(2,1) migliora poco (LR p ~ 0.04) e i residui restano autocorrelati
#          agli stessi ritardi (8, 12, 24) -> ARMA(1,1)
#  - cpi : ARMA(3,1) migliora nettamente ed e' l'unico con residui quasi bianchi -> ARMA(3,1)
#  - prod: i residui sono gia' bianchi con la sola costante -> passeggiata aleatoria con drift
ordini <- list(comp = c(1, 0, 1), cpi = c(3, 0, 1), prod = c(0, 0, 0))
arima_train <- lapply(setNames(variabili, variabili), function(v)
  Arima(DX_train[, v], order = ordini[[v]], include.mean = TRUE))

sintesi_arima <- do.call(rbind, lapply(variabili, function(v) {
  m <- arima_train[[v]]
  data.frame(variabile = v, p = ordini[[v]][1], q = ordini[[v]][3],
             drift = coef(m)[["intercept"]], se_drift = sqrt(diag(m$var.coef))[["intercept"]],
             sigma = sqrt(m$sigma2))
}))
print(sintesi_arima, digits = 3)

# controllo con auto.arima (ricerca completa con l'AIC, d = 0 sulle differenze)
auto <- lapply(setNames(variabili, variabili), function(v)
  auto.arima(DX_train[, v], d = 0, seasonal = FALSE, stepwise = FALSE, approximation = FALSE, ic = "aic"))
ordini_auto <- lapply(auto, function(m) {
  o <- arimaorder(m)
  stopifnot("intercept" %in% names(coef(m)))
  c(o[["p"]], 0, o[["q"]])
})
print(sapply(ordini_auto, function(o) sprintf("ARIMA(%d,1,%d)", o[1], o[3])))


# -----------------------------------------------------------------------------
# 4. Previsioni da origini successive
# -----------------------------------------------------------------------------
# Origini dalla fine del training a n - H: per ognuna si osservano tutti gli
# 8 trimestri successivi. A ogni origine si ristimano i parametri, non gli ordini.
# Finestra principale crescente (dal 1947 all'origine); come controllo, finestra
# mobile di ampiezza fissa pari al training (n_train trimestri).
H <- 8
orizzonti <- c(1, 4, 8)
origini <- n_train:(n - H)
cat("Origini:", length(origini), "(", etichetta(time(X)[origini[1]]), "-",
    etichetta(time(X)[tail(origini, 1)]), ")\n")

prevedi <- function(ampiezza = NULL, ordini_ar = ordini) {
  prev <- vector("list", length(origini))
  for (i in seq_along(origini)) {
    o      <- origini[i]
    inizio <- if (is.null(ampiezza)) 1 else o - ampiezza + 1
    dx  <- window(DX, start = time(X)[inizio + 1], end = time(X)[o])
    x_T <- X[o, ]
    f_var <- predict(VAR(dx, p = p, type = "const"), n.ahead = H)$fcst

    prev[[i]] <- do.call(rbind, lapply(variabili, function(v) {
      m_ar <- Arima(dx[, v], order = ordini_ar[[v]], include.mean = TRUE)
      f_ar <- as.numeric(forecast(m_ar, h = H)$mean)
      # dalle variazioni previste (x 100) ai log-livelli
      data.frame(origine = etichetta(time(X)[o]), h = 1:H,
                 data_prevista = etichetta(time(X)[o + 1:H]), variabile = v,
                 osservato  = X[o + 1:H, v],
                 prev_var   = x_T[[v]] + cumsum(f_var[[v]][, "fcst"]) / 100,
                 prev_arima = x_T[[v]] + cumsum(f_ar) / 100)
    }))
  }
  prev <- do.call(rbind, prev)
  # errori in punti di 100 x log, circa la distanza % dal livello osservato
  prev$err_var   <- 100 * (prev$osservato - prev$prev_var)
  prev$err_arima <- 100 * (prev$osservato - prev$prev_arima)
  # previsioni il cui percorso T+1, ..., T+h contiene 2020Q2 o 2020Q3
  t_origine  <- time(X)[match(prev$origine, etichetta(time(X)))]
  prev$covid <- t_origine + prev$h / 4 >= 2020.25 - 1e-6 & t_origine < 2020.5 - 1e-6
  prev
}
prev       <- prevedi()
prev_fissa <- prevedi(ampiezza = n_train)
prev_auto  <- prevedi(ordini_ar = ordini_auto)

n_prev <- nrow(prev) * 2
cat("Previsioni in tutto:", n_prev, "(", length(origini), "origini x", H, "passi x", K,
    "variabili x 2 modelli )\n")
write.csv(prev, "lab4/tabelle/previsioni_errori.csv", row.names = FALSE)


# -----------------------------------------------------------------------------
# 5. RMSE e test di Diebold-Mariano
# -----------------------------------------------------------------------------
rmse <- function(e) sqrt(mean(e^2))
valuta <- function(dati) do.call(rbind, lapply(variabili, function(v) do.call(rbind, lapply(orizzonti, function(hh) {
  s  <- dati[dati$variabile == v & dati$h == hh, ]
  dm <- dm.test(s$err_var, s$err_arima, alternative = "two.sided", h = hh, power = 2)
  # controllo: varianza di lungo periodo con i pesi di Bartlett
  dm_b <- suppressWarnings(dm.test(s$err_var, s$err_arima, h = hh, power = 2, varestimator = "bartlett"))
  data.frame(variabile = v, h = hh, n = nrow(s),
             rmse_var = rmse(s$err_var), rmse_arima = rmse(s$err_arima),
             rapporto = rmse(s$err_var) / rmse(s$err_arima),
             dm = unname(dm$statistic), p = dm$p.value, p_bartlett = dm_b$p.value)
}))))

decisione <- function(dm, p) ifelse(p >= 0.05, "non rif.", "rif.")   # il segno di dm dice quale modello sbaglia meno
acc       <- valuta(prev)
acc_covid <- suppressWarnings(valuta(prev[!prev$covid, ]))
acc_fissa <- valuta(prev_fissa)
acc_auto  <- valuta(prev_auto)
acc$decisione       <- decisione(acc$dm, acc$p)
acc_covid$decisione <- decisione(acc_covid$dm, acc_covid$p)
acc_fissa$decisione <- decisione(acc_fissa$dm, acc_fissa$p)
acc_auto$decisione  <- decisione(acc_auto$dm, acc_auto$p)
print(acc, digits = 3)
print(acc_covid, digits = 3)

# CPI a h = 8: rapporto fra gli RMSE per sottoperiodi delle date previste
# (fino al 2019Q4: 18 previsioni; dal 2024Q1: 7 previsioni), citati nel report
cpi8 <- prev[prev$variabile == "cpi" & prev$h == 8, ]
cpi8$t_prevista <- time(X)[match(cpi8$data_prevista, etichetta(time(X)))]
sotto <- function(s) c(n = nrow(s), rapporto = rmse(s$err_var) / rmse(s$err_arima))
cat("CPI h = 8, date previste fino al 2019Q4: ", round(sotto(cpi8[cpi8$t_prevista < 2020 - 1e-6, ]), 3), "\n")
cat("CPI h = 8, date previste dal 2024Q1:     ", round(sotto(cpi8[cpi8$t_prevista >= 2024 - 1e-6, ]), 3), "\n")

# controlli: finestra fissa e ARIMA di auto.arima
controlli <- data.frame(acc[, c("variabile", "h")], rapporto = acc$rapporto, decisione = acc$decisione,
                        rapporto_fissa = acc_fissa$rapporto, decisione_fissa = acc_fissa$decisione,
                        rapporto_auto = acc_auto$rapporto, decisione_auto = acc_auto$decisione)
print(controlli, digits = 3)

# errori piu' grandi in valore assoluto, per il commento sugli anomali
grandi <- prev[order(-pmax(abs(prev$err_var), abs(prev$err_arima))), ]
print(head(grandi[grandi$h %in% orizzonti, c("origine", "h", "data_prevista", "variabile",
                                              "err_var", "err_arima")], 8), digits = 3)

# -----------------------------------------------------------------------------
# 6. Grafico: variazione cumulata osservata e prevista a h = 1, 4, 8
# -----------------------------------------------------------------------------
# 100 x (x_{T+h} - x_T): differisce dalla previsione del log-livello solo per x_T,
# noto all'origine, quindi gli errori sono gli stessi ma la scala e' leggibile
pdf(file.path(FIG, "fig1_previsioni.pdf"), width = 7.5, height = 4.8)
par(mfrow = c(3, 3), mar = c(2.3, 2.6, 1.8, 0.5), oma = c(0.5, 1.8, 2.2, 0), las = 1,
    cex.main = 0.9, cex.axis = 0.75, mgp = c(1.8, 0.45, 0))
for (v in variabili) for (hh in orizzonti) {
  s   <- prev[prev$variabile == v & prev$h == hh, ]
  x_T <- X[match(s$origine, etichetta(time(X))), v]
  tt  <- time(X)[match(s$data_prevista, etichetta(time(X)))]
  y   <- 100 * cbind(s$osservato, s$prev_var, s$prev_arima) - 100 * x_T
  plot(tt, y[, 1], type = "n", ylim = range(y), xlab = "", ylab = "",
       main = sprintf("%s, h = %d", nome_v[v], hh))
  abline(v = c(2020.25, 2020.5), col = "orange", lty = 3)
  abline(h = 0, col = "grey80")
  lines(tt, y[, 3], col = "grey45", lwd = 1.3, lty = 2)
  lines(tt, y[, 2], col = col[["comp"]], lwd = 1.6)
  lines(tt, y[, 1], col = "black", lwd = 1.2)
}
mtext(trad("Variazione dall'origine"), side = 2, outer = TRUE, line = 0.4, las = 0, cex = 0.85)
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend("top", c(trad("Osservato"), "VAR(3)", "ARIMA", trad("2020Q2 e 2020Q3")),
       col = c("black", col[["comp"]], "grey45", "orange"),
       lwd = c(1.2, 1.6, 1.3, 1), lty = c(1, 1, 2, 3), horiz = TRUE, bty = "n", cex = 0.8)
dev.off()


# -----------------------------------------------------------------------------
# 7. Tabelle LaTeX, numeri citati nel report e salvataggio
# -----------------------------------------------------------------------------
nome_esteso <- c(comp = "Compenso", cpi = "CPI", prod = "Produttivit\\`a")
riga_var <- function(r) sprintf("VAR(%d) & %d & %s & %s & %s & %s \\\\", tab_conf[r, "p"], tab_conf[r, "k"],
                                 fmt(tab_conf[r, "AIC"], 1), fmt(tab_conf[r, "BIC"], 1),
                                 fmt_p(tab_conf[r, "PT12_p"]), fmt(tab_conf[r, "max_radice"]))
scelto <- function(v, p, q) ordini[[v]][1] == p & ordini[[v]][3] == q
riga_candidati <- unlist(lapply(variabili, function(v) {
  r <- tab_candidati[tab_candidati$variabile == v, ]
  c(sprintf("%s & %s{(%d, %d)}%s & %s & %s & %s & %s \\\\", c(nome_esteso[v], "", ""),
            ifelse(scelto(v, r$p, r$q), "\\textbf", ""), r$p, r$q,
            ifelse(scelto(v, r$p, r$q), "\\,$^*$", ""),
            fmt(r$aic, 1), fmt(r$bic, 1), fmt_p(r$lb12_p), fmt_p(r$lb24_p)),
    if (v != tail(variabili, 1)) "\\addlinespace")
}))
scrivi(c("\\begin{tabular}{lrrrrr}", "\\toprule",
         sprintf("\\multicolumn{6}{l}{\\textit{A. VAR sul training, campione comune (%s--%s, $T=%d$)}} \\\\",
                 etichetta(time(DX_train)[p_hi + 1]), etichetta(time(X)[n_train]), T_eff),
         "Modello & param. & AIC & BIC & p PT(12) & max radice \\\\", "\\midrule",
         riga_var("lo"), riga_var("hi"),
         sprintf("\\multicolumn{6}{l}{LR: %s (%d g.d.l.), p-value %s} \\\\", fmt(LR, 1), gdl, fmt_p(LR_p)),
         "\\bottomrule", "\\end{tabular}",
         "", "\\vspace{2mm}", "",
         "\\begin{tabular}{llrrrr}", "\\toprule",
         "\\multicolumn{6}{l}{\\textit{B. Candidati univariati: ARMA con media su 100 $\\times$ diff. log}} \\\\",
         "Serie & ARMA$(p,q)$ & AIC & BIC & p LB(12) & p LB(24) \\\\", "\\midrule",
         riga_candidati, "\\bottomrule", "\\end{tabular}"), "tab1_modelli.tex")

righe_acc <- unlist(lapply(variabili, function(v) {
  a <- acc[acc$variabile == v, ]
  b <- acc_covid[acc_covid$variabile == v, ]
  c(sprintf("%s & %d & %d & %s & %s & %s & %s & %s & %s & %d & %s & %s \\\\",
            c(nome_esteso[v], "", ""), a$h, a$n, fmt(a$rmse_var, 2), fmt(a$rmse_arima, 2),
            fmt(a$rapporto), fmt(a$dm, 2), fmt_p(a$p), a$decisione,
            b$n, fmt(b$rapporto), fmt_p(b$p)),
    if (v != tail(variabili, 1)) "\\addlinespace")
}))
scrivi(c("\\begin{tabular}{lrrrrrrrlrrr}", "\\toprule",
         " & & & \\multicolumn{2}{c}{RMSE} & & \\multicolumn{3}{c}{Diebold--Mariano} & \\multicolumn{3}{c}{Senza COVID} \\\\",
         "\\cmidrule(lr){4-5}\\cmidrule(lr){7-9}\\cmidrule(lr){10-12}",
         "Variabile & $h$ & $n$ & VAR & ARIMA & Rapporto & stat. & p-value & decisione & $n$ & Rapporto & p-value \\\\",
         "\\midrule", righe_acc, "\\bottomrule", "\\end{tabular}"), "tab2_accuratezza.tex")

macro <- function(nome, valore) sprintf("\\newcommand{\\%s}{%s}", nome, valore)
nome_h <- c("1" = "Uno", "4" = "Quattro", "8" = "Otto")
Nome_v <- c(comp = "Comp", cpi = "Cpi", prod = "Prod")
# es. \rapCpiOtto = rapporto RMSE per il CPI a h = 8, \pCpiOttoNoCovid = p-value DM senza COVID
macro_acc <- unlist(lapply(seq_len(nrow(acc)), function(i) {
  id <- paste0(Nome_v[acc$variabile[i]], nome_h[as.character(acc$h[i])])
  c(macro(paste0("rap", id), fmt(acc$rapporto[i])), macro(paste0("p", id), fmt_p(acc$p[i])),
    macro(paste0("dm", id), fmt(acc$dm[i], 2)), macro(paste0("pB", id), fmt_p(acc$p_bartlett[i])),
    macro(paste0("rmseVar", id), fmt(acc$rmse_var[i], 2)), macro(paste0("rmseAri", id), fmt(acc$rmse_arima[i], 2)),
    macro(paste0("rap", id, "NoCovid"), fmt(acc_covid$rapporto[i])),
    macro(paste0("p", id, "NoCovid"), fmt_p(acc_covid$p[i])))
}))
macro_arima <- unlist(lapply(variabili, function(v) {
  a <- sintesi_arima[sintesi_arima$variabile == v, ]
  c(macro(paste0("arima", Nome_v[v]), sprintf("ARIMA(%d,1,%d)", a$p, a$q)),
    macro(paste0("auto", Nome_v[v]), sprintf("ARIMA(%d,1,%d)", ordini_auto[[v]][1], ordini_auto[[v]][3])),
    macro(paste0("drift", Nome_v[v]), fmt(a$drift, 2)),
    macro(paste0("lrArma", Nome_v[v]), fmt(LR_arma[v, "stat"], 1)),
    macro(paste0("lrArmaP", Nome_v[v]), fmt_p(LR_arma[v, "p"])),
    macro(paste0("acfUno", Nome_v[v]), fmt(sintesi_acf[v, "acf1"], 2)),
    macro(paste0("acfQuattro", Nome_v[v]), fmt(sintesi_acf[v, "acf4"], 2)),
    macro(paste0("lbDiff", Nome_v[v]), fmt_p(sintesi_acf[v, "LB12_p"])))
}))
macro_controlli <- c(
  macro("maxDiffFissa", fmt(max(abs(acc_fissa$rapporto - acc$rapporto)), 3)),
  macro("decUgualiFissa", sum(acc_fissa$decisione == acc$decisione)),
  macro("maxDiffAuto", fmt(max(abs(acc_auto$rapporto - acc$rapporto)), 3)),
  macro("decUgualiAuto", sum(acc_auto$decisione == acc$decisione)),
  macro("pFissaCpiOtto", fmt_p(acc_fissa$p[acc_fissa$variabile == "cpi" & acc_fissa$h == 8])),
  macro("pAutoCpiOtto", fmt_p(acc_auto$p[acc_auto$variabile == "cpi" & acc_auto$h == 8])))
scrivi(c(
  macro("nTot", n), macro("nTrain", n_train), macro("nTest", n_test),
  macro("fineTrain", etichetta(time(X)[n_train])), macro("inizioTest", etichetta(time(X)[n_train + 1])),
  macro("fineTest", etichetta(time(X)[n])),
  macro("pMax", p_max), macro("pAIC", p_aic), macro("pHQ", p_hq), macro("pBIC", p_bic),
  macro("pAICdodici", sel12[["AIC(n)"]]), macro("pBICdodici", sel12[["SC(n)"]]),
  macro("pLo", p_lo), macro("pHi", p_hi), macro("pVar", p), macro("Teff", T_eff),
  macro("Ttrain", var_train$obs), macro("inizioEff", etichetta(time(DX_train)[p_hi + 1])),
  macro("aicLo", fmt(tab_conf["lo", "AIC"], 1)), macro("aicHi", fmt(tab_conf["hi", "AIC"], 1)),
  macro("bicLo", fmt(tab_conf["lo", "BIC"], 1)), macro("bicHi", fmt(tab_conf["hi", "BIC"], 1)),
  macro("LRstat", fmt(LR, 1)), macro("LRgdl", gdl), macro("LRp", fmt_p(LR_p)),
  macro("ptHi", fmt_p(tab_conf["hi", "PT12_p"])), macro("ptLo", fmt_p(tab_conf["lo", "PT12_p"])),
  macro("maxRadice", fmt(max(roots(var_train)))),
  macro("Hmax", H), macro("nOrigini", length(origini)),
  macro("primaOrigine", etichetta(time(X)[origini[1]])),
  macro("ultimaOrigine", etichetta(time(X)[tail(origini, 1)])),
  macro("nPrevModello", nrow(prev)), macro("nPrevTot", n_prev),
  macro("nCovidUno", sum(prev$covid & prev$h == 1 & prev$variabile == "comp")),
  macro("nCovidOtto", sum(prev$covid & prev$h == 8 & prev$variabile == "comp")),
  macro_arima, macro_acc, macro_controlli
), "numeri.tex")

saveRDS(list(origini = etichetta(time(X)[origini]), H = H, orizzonti = orizzonti,
             previsioni = prev, accuratezza = acc, accuratezza_senza_covid = acc_covid,
             var_train = var_train, p = p, selezione = sel, selezione_pmax12 = sel12,
             confronto = tab_conf, LR = c(stat = LR, gdl = gdl, p = LR_p),
             sintesi_acf = sintesi_acf, candidati_arima = tab_candidati, LR_arima = LR_arma,
             arima_train = arima_train, ordini_arima = ordini, ordini_auto_arima = ordini_auto,
             sintesi_arima = sintesi_arima, previsioni_finestra_fissa = prev_fissa,
             previsioni_auto_arima = prev_auto, controlli = controlli),
        "oggetti/lab4_risultati.rds")

cat("\nFatto. Figure in", FIG, ", tabelle in lab4/tabelle, oggetti in oggetti/.\n")
