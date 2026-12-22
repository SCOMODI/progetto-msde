# =============================================================================
#  Progetto VAR-VECM - Gruppo "Scomodi" - Terna C, Stati Uniti
#  Laboratorio 6 - VECM e confronto finale
#  Working directory: la cartella che contiene dati_USA_terna_C.csv,
#  oggetti/ e lab4/tabelle/previsioni_errori.csv (prodotto dal Lab. 4)
# =============================================================================

for (pk in c("vars", "urca"))
  if (!requireNamespace(pk, quietly = TRUE)) install.packages(pk)
library(vars)
library(urca)
source("lingua.R")   # lingua delle figure (LAB_LANG = it / en)
FIG <- cartella_fig("lab6")

for (cartella in c(FIG, "lab6/tabelle", "oggetti"))
  dir.create(cartella, recursive = TRUE, showWarnings = FALSE)

etichetta <- function(tt) {
  anno <- floor(tt + 1e-8)
  paste0(anno, "Q", round((tt - anno) * 4) + 1)
}
# numeri per LaTeX: il segno meno va in modo matematico
fmt <- function(x, k = 3) {
  s <- formatC(x, format = "f", digits = k)
  ifelse(substr(s, 1, 1) == "-", paste0("\\ensuremath{", s, "}"), s)
}
fmt_p  <- function(p) ifelse(p < 0.001, "$<$0.001", fmt(p))
scrivi <- function(righe, file) writeLines(unlist(righe), file.path("lab6/tabelle", file))
macro  <- function(nome, valore) sprintf("\\newcommand{\\%s}{%s}", nome, valore)

col         <- c(comp = "#1b6ca8", cpi = "#d1495b", prod = "#2a9d8f")
nome_esteso <- c(comp = "Compenso", cpi = "CPI", prod = "Produttivit\\`a")


# -----------------------------------------------------------------------------
# 0. Dati: stessa divisione dei Lab. 4-5 (test set = ultimi 48 trimestri)
# -----------------------------------------------------------------------------
# I livelli sono 100 x log: alpha e Gamma si leggono come nel VAR(3) in
# 100 x diff. log e il termine di correzione in punti percentuali (circa)
d <- read.csv("dati_USA_terna_C.csv")
d$date <- as.Date(d$date)
n <- nrow(d)
stopifnot(!anyNA(d), d$date == seq(d$date[1], by = "quarter", length.out = n))

X <- ts(100 * log(as.matrix(d[, c("comp", "cpi", "prod")])), start = c(1947, 1), frequency = 4)
variabili <- colnames(X)
n_test  <- 48
n_train <- n - n_test
X_train <- window(X, end = time(X)[n_train])
cat("Training:", etichetta(time(X)[1]), "-", etichetta(time(X)[n_train]), "(", n_train, "trimestri )\n")


# -----------------------------------------------------------------------------
# 1. Scelta del modello: ritardi, termini deterministici, rango
# -----------------------------------------------------------------------------
# Ordine k del VAR in livelli: criteri informativi con la costante, come nel Lab. 1
sel <- VARselect(X_train, lag.max = 8, type = "const")$selection
print(sel)
k_aic <- unname(sel["AIC(n)"])
k_bic <- unname(sel["SC(n)"])

johansen <- function(k, ecdet = "none", dati = X_train)
  list(trace = ca.jo(dati, type = "trace", ecdet = ecdet, K = k, spec = "transitory"),
       eigen = ca.jo(dati, type = "eigen", ecdet = ecdet, K = k, spec = "transitory"))

# Stesso k = 5 ma con il campione effettivo che parte dal 1949Q1 (come per k = 8):
# la traccia non rifiuta r = 0 (27.38 contro 31.52), citato nel report (sez. 1)
jo_1949 <- johansen(5, dati = window(X_train, start = c(1947, 4)))$trace
cat("Traccia r = 0, k = 5, campione effettivo dal 1949Q1: stat =", round(rev(jo_1949@teststat)[1], 2),
    " VC 5% =", round(rev(jo_1949@cval[, "5pct"])[1], 2), " T =", nrow(jo_1949@x) - 5, "\n")

# rango scelto con la procedura sequenziale: ci si ferma al primo H0 non rifiutato
rango <- function(test, livello = "5pct") {
  stat <- rev(test@teststat)                 # r = 0, r <= 1, r <= 2
  cv   <- rev(test@cval[, livello])
  unname(if (all(stat > cv)) length(stat) else which(stat <= cv)[1] - 1)
}

# Diagnostica dei residui del VECM con r = 1 per k = 2, ..., 8. Con k = AIC resta
# autocorrelazione: aggiungiamo un ritardo (k = 5), che la riduce nettamente
diagnostica_k <- do.call(rbind, lapply(2:8, function(k) {
  j  <- johansen(k)
  vv <- vec2var(j$trace, r = 1)
  data.frame(k = k, r_trace = rango(j$trace), r_eigen = rango(j$eigen),
             trace0 = rev(j$trace@teststat)[1], eigen0 = rev(j$eigen@teststat)[1],
             pt12 = serial.test(vv, lags.pt = 12, type = "PT.adjusted")$serial$p.value,
             pt16 = serial.test(vv, lags.pt = 16, type = "PT.adjusted")$serial$p.value,
             es4  = serial.test(vv, lags.bg = 4, type = "ES")$serial$p.value,
             lb_comp = Box.test(resid(vv)[, 1], lag = 12, type = "Ljung-Box")$p.value,
             lb_cpi  = Box.test(resid(vv)[, 2], lag = 12, type = "Ljung-Box")$p.value,
             lb_prod = Box.test(resid(vv)[, 3], lag = 12, type = "Ljung-Box")$p.value, row.names = NULL)
}))
print(diagnostica_k, digits = 3)

k  <- 5
jo <- johansen(k)
T_eff <- nrow(X_train) - k

# Termini deterministici. (a) Trend lineare nei dati: lttest confronta la costante
# ristretta nella relazione (ecdet = "const") con la costante libera; (b) trend
# nella relazione di cointegrazione: LR fra ecdet = "trend" e ecdet = "none", r = 1
invisible(capture.output(lt <- lttest(jo$trace, r = 1)))   # matrice: statistica e p-value
lt_stat <- lt[1, 1]; lt_p <- lt[1, 2]; lt_gdl <- 3 - 1
jo_trend <- johansen(k, "trend")
LR_trend <- T_eff * log((1 - jo$trace@lambda[1]) / (1 - jo_trend$trace@lambda[1]))
p_trend  <- pchisq(LR_trend, df = 1, lower.tail = FALSE)
cat("lttest: LR =", round(lt_stat, 2), " p =", signif(lt_p, 3), "\n")
cat("trend nella relazione: LR =", round(LR_trend, 2), " p =", round(p_trend, 3), "\n")
print(summary(jo$trace))
print(summary(jo$eigen))

# Robustezza del rango agli altri deterministici, con k = 5
rango_ecdet <- sapply(c("none", "const", "trend"), function(e) {
  j <- johansen(k, e)
  c(trace = rango(j$trace), eigen = rango(j$eigen))
})
print(rango_ecdet)

r <- 1


# -----------------------------------------------------------------------------
# 2. Lungo e breve periodo
# -----------------------------------------------------------------------------
vecm <- cajorls(jo$trace, r = r)                 # beta normalizzato sul compenso
beta <- vecm$beta[, 1]
print(round(beta, 3))
co   <- coef(summary(vecm$rlm))
alpha <- t(sapply(co, function(m) m["ect1", ]))
rownames(alpha) <- variabili
print(round(alpha, 4))

# Restrizioni su beta (LR, chi quadrato): esclusione di ciascuna variabile,
# omogeneita' fra compenso e prezzi (beta_cpi = -1), coefficiente unitario della
# produttivita' e vettore (1, -1, -1) suggerito dalla domanda di ricerca
prova_beta <- function(H) {
  b <- blrtest(jo$trace, H = H, r = r)
  c(stat = b@teststat, gdl = b@pval[2], p = b@pval[1])
}
restr_beta <- rbind(
  esclusione_comp = prova_beta(cbind(c(0, 1, 0), c(0, 0, 1))),
  esclusione_cpi  = prova_beta(cbind(c(1, 0, 0), c(0, 0, 1))),
  esclusione_prod = prova_beta(cbind(c(1, 0, 0), c(0, 1, 0))),
  omogeneita_cpi  = prova_beta(cbind(c(1, -1, 0), c(0, 0, 1))),
  prod_unitaria   = prova_beta(cbind(c(1, 0, -1), c(0, 1, 0))),
  vettore_quota   = prova_beta(matrix(c(1, -1, -1), 3)))
print(round(restr_beta, 3))
# beta stimato con il vincolo di omogeneita' (coefficiente della produttivita')
b_omog <- blrtest(jo$trace, H = cbind(c(1, -1, 0), c(0, 0, 1)), r = r)@V[3, 1]

# Esogeneita' debole: riga di alpha nulla (LR, 1 g.d.l.)
esogeneita <- t(sapply(seq_along(variabili), function(i) {
  a <- alrtest(jo$trace, A = diag(3)[, -i], r = r)
  c(stat = a@teststat, p = a@pval[1])
}))
rownames(esogeneita) <- variabili
print(round(esogeneita, 3))

# Velocita' di aggiustamento: beta' alpha e' la variazione del termine di
# correzione dovuta allo scostamento del trimestre precedente
ba   <- sum(beta * alpha[, "Estimate"])
emivita <- log(0.5) / log(1 + ba)
cat("beta'alpha =", round(ba, 4), " emivita =", round(emivita, 1), "trimestri\n")

# Termine di correzione dell'errore, centrato sulla media del training: valori
# positivi = compenso sopra il livello coerente con prezzi e produttivita'
media_ect <- mean(X_train %*% beta)
ect <- ts(X %*% beta - media_ect, start = start(X), frequency = 4)
ect_train <- window(ect, end = time(X)[n_train])
ordine <- order(ect_train)
cat("Minimi:", etichetta(time(ect_train)[head(ordine, 4)]), "\n")
cat("Massimi:", etichetta(time(ect_train)[rev(tail(ordine, 4))]), "\n")
ect_dec <- aggregate(ect, nfrequency = 1 / 10, FUN = mean)
print(round(ect_dec, 1))
acf_ect <- acf(ect_train, lag.max = 20, plot = FALSE)$acf[-1]

# Breve periodo: test F che tutti i ritardi di una variabile (Gamma_1..Gamma_4)
# siano nulli in ciascuna equazione, con il termine di correzione incluso
Z <- model.matrix(vecm$rlm)
Y <- vecm$rlm$model[[1]]
gamma_F <- t(sapply(seq_along(variabili), function(i) {
  pieno <- lm(Y[, i] ~ Z - 1)
  sapply(variabili, function(v) {
    tolti <- grep(paste0("^", v, "\\.dl"), colnames(Z))
    anova(lm(Y[, i] ~ Z[, -tolti] - 1), pieno)$`Pr(>F)`[2]
  })
}))
rownames(gamma_F) <- variabili
print(round(gamma_F, 4))
# coefficienti di breve periodo significativi al 5% (per il commento)
for (i in seq_along(variabili)) {
  m <- co[[i]]
  print(round(m[grepl("dl", rownames(m)) & m[, 4] < 0.05, , drop = FALSE], 3))
}


# -----------------------------------------------------------------------------
# 3. Diagnostica del VECM e radici del VAR in livelli associato
# -----------------------------------------------------------------------------
v2v <- vec2var(jo$trace, r = r)
pt12 <- serial.test(v2v, lags.pt = 12, type = "PT.adjusted")$serial
pt16 <- serial.test(v2v, lags.pt = 16, type = "PT.adjusted")$serial
es4  <- serial.test(v2v, lags.bg = 4, type = "ES")$serial
lb12 <- sapply(seq_along(variabili), function(i) Box.test(resid(v2v)[, i], lag = 12, type = "Ljung-Box")$p.value)
jb   <- normality.test(v2v)$jb.mul
jb_uni <- sapply(seq_along(variabili), function(i) {
  e <- resid(v2v)[, i]
  s <- mean((e - mean(e))^3) / sd(e)^3
  ku <- mean((e - mean(e))^4) / sd(e)^4
  c(skew = s, kurt = ku)
})
arch <- arch.test(v2v, lags.multi = 4)$arch.mul
cat("PT(12) p =", round(pt12$p.value, 3), " PT(16) p =", round(pt16$p.value, 3), " ES(4) p =", round(es4$p.value, 3), "\n")
print(round(lb12, 3)); print(round(jb_uni, 2))

# Radici della matrice compagna del VAR in livelli implicato (ordine k)
radici <- function(v) {
  A <- do.call(cbind, v$A)
  m <- nrow(A)
  comp <- rbind(A, cbind(diag(m * (length(v$A) - 1)), matrix(0, m * (length(v$A) - 1), m)))
  sort(Mod(eigen(comp, only.values = TRUE)$values), decreasing = TRUE)
}
moduli <- radici(v2v)
tolleranza <- 1e-6
n_unitarie <- sum(abs(moduli - 1) < tolleranza)
stopifnot(n_unitarie == 3 - r, all(moduli[-(1:n_unitarie)] < 1))
print(round(moduli, 4))


# -----------------------------------------------------------------------------
# 4. Previsioni: stesse origini, orizzonti e regola di ristima del Lab. 4
# -----------------------------------------------------------------------------
prev4 <- read.csv("lab4/tabelle/previsioni_errori.csv")
H <- 8
orizzonti <- c(1, 4, 8)
origini <- n_train:(n - H)
stopifnot(identical(unique(prev4$origine), etichetta(time(X)[origini])))

# A ogni origine: finestra crescente dal 1947, k e r fissi, parametri ristimati.
# vec2var restituisce un VAR in livelli, quindi predict() prevede gia' 100 x log
prev_vecm  <- vector("list", length(origini))
stabilita  <- data.frame(origine = etichetta(time(X)[origini]), unitarie = NA, max_vecm = NA, max_var = NA)
for (i in seq_along(origini)) {
  o  <- origini[i]
  xo <- window(X, end = time(X)[o])
  vv <- vec2var(ca.jo(xo, type = "trace", ecdet = "none", K = k, spec = "transitory"), r = r)
  f  <- predict(vv, n.ahead = H)$fcst
  mo <- radici(vv)
  # stabilita' anche per il VAR(3) in differenze del Lab. 4, ristimato alla stessa origine
  mv <- max(roots(VAR(diff(xo), p = 3, type = "const")))
  stabilita[i, -1] <- c(sum(abs(mo - 1) < tolleranza), max(mo[abs(mo - 1) >= tolleranza]), mv)
  prev_vecm[[i]] <- data.frame(origine = etichetta(time(X)[o]), h = 1:H, variabile = rep(variabili, each = H),
                               prev_vecm = unlist(lapply(variabili, function(v) f[[v]][, "fcst"])) / 100)
}
prev_vecm <- do.call(rbind, prev_vecm)
stopifnot(all(stabilita$unitarie == 3 - r), all(stabilita$max_vecm < 1), all(stabilita$max_var < 1))
print(summary(stabilita[, -1]))

prev <- merge(prev4, prev_vecm, by = c("origine", "h", "variabile"))
stopifnot(nrow(prev) == nrow(prev4))
prev$err_vecm <- 100 * (prev$osservato - prev$prev_vecm)   # stessa scala degli errori del Lab. 4
write.csv(prev[order(prev$variabile, prev$origine, prev$h), ], "lab6/tabelle/previsioni_errori_lab6.csv", row.names = FALSE)

rmse <- function(e) sqrt(mean(e^2))
modelli <- c(VECM = "err_vecm", VAR = "err_var", ARIMA = "err_arima")
acc <- do.call(rbind, lapply(orizzonti, function(hh) do.call(rbind, lapply(names(modelli), function(m)
  data.frame(h = hh, modello = m, n = sum(prev$h == hh & prev$variabile == "comp"),
             t(sapply(variabili, function(v) rmse(prev[prev$h == hh & prev$variabile == v, modelli[m]]))))))))
print(acc, digits = 3)
# controllo: gli RMSE di VAR e ARIMA coincidono con quelli del Lab. 4
stopifnot(abs(acc$comp[acc$h == 8 & acc$modello == "VAR"] - 3.00) < 0.005)

# stesso confronto senza le previsioni che attraversano 2020Q2-2020Q3 (come nel Lab. 4)
acc_nc <- do.call(rbind, lapply(orizzonti, function(hh) do.call(rbind, lapply(names(modelli), function(m)
  data.frame(h = hh, modello = m, t(sapply(variabili, function(v)
    rmse(prev[prev$h == hh & prev$variabile == v & !prev$covid, modelli[m]]))))))))
print(acc_nc, digits = 3)
rapporto <- function(a, m1, m2, v, hh) a[[v]][a$h == hh & a$modello == m1] / a[[v]][a$h == hh & a$modello == m2]


# -----------------------------------------------------------------------------
# 5. Figura: termine di correzione dell'errore
# -----------------------------------------------------------------------------
pdf(file.path(FIG, "fig1_ect.pdf"), width = 7.5, height = 2.3)
par(mar = c(2.3, 3.4, 0.8, 0.6), las = 1, cex.axis = 0.75, cex.lab = 0.8, mgp = c(2.2, 0.5, 0))
plot(ect, type = "n", xlab = "", ylab = trad("termine di correzione (punti log.)"))
episodi <- rbind(c(2000.0, 2001.25), c(2008.5, 2009.25), c(2020.25, 2020.75))   # periodi commentati nel report
rect(episodi[, 1], -100, episodi[, 2], 100, col = "grey88", border = NA)
abline(v = time(X)[n_train] + 0.125, lty = 2, col = "grey40")
abline(h = 0, col = "grey60")
lines(window(ect, end = time(X)[n_train]), col = col[["comp"]], lwd = 1.4)
lines(window(ect, start = time(X)[n_train]), col = col[["comp"]], lwd = 1.4, lty = 3)
text(time(X)[n_train] + 0.6, min(ect) + 2, "test set", adj = 0, cex = 0.7, col = "grey30")
text(rowMeans(episodi), min(ect) + 9, c("2000-01", "2008-09", "COVID"), cex = 0.6, col = "grey30", srt = 90)
dev.off()


# -----------------------------------------------------------------------------
# 6. Tabelle LaTeX, numeri citati nel report e salvataggio
# -----------------------------------------------------------------------------
esito <- function(stat, cv) ifelse(stat > cv, "rif.", "non rif.")
tr <- rev(jo$trace@teststat); cv_tr <- rev(jo$trace@cval[, "5pct"]); cv1_tr <- rev(jo$trace@cval[, "1pct"])
ei <- rev(jo$eigen@teststat); cv_ei <- rev(jo$eigen@cval[, "5pct"])
ipotesi <- c("$r=0$", "$r\\le 1$", "$r\\le 2$")
righe_jo <- sprintf("%s & %s & %s & %s & %s & %s & %s & %s \\\\", ipotesi, fmt(rev(jo$trace@lambda[1:3]) [3:1], 3),
                    fmt(tr, 2), fmt(cv_tr, 2), esito(tr, cv_tr), fmt(ei, 2), fmt(cv_ei, 2), esito(ei, cv_ei))
righe_k <- sprintf("%d & %s & %s & %d & %d & %s & %s & %s \\\\", diagnostica_k$k,
                   fmt(diagnostica_k$trace0, 1), fmt(diagnostica_k$eigen0, 1),
                   diagnostica_k$r_trace, diagnostica_k$r_eigen,
                   fmt_p(diagnostica_k$pt12), fmt_p(diagnostica_k$es4), fmt_p(diagnostica_k$lb_comp))
righe_k[diagnostica_k$k == k] <- sub("^5", "\\\\textbf{5}", righe_k[diagnostica_k$k == k])
scrivi(c("\\begin{tabular}{lrrrlrrl}", "\\toprule",
         sprintf("\\multicolumn{8}{l}{\\textit{A. Test di Johansen, $k=%d$, costante non ristretta}} \\\\", k),
         " & & \\multicolumn{3}{c}{Traccia} & \\multicolumn{3}{c}{Massimo autovalore} \\\\",
         "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
         "$H_0$ & $\\hat\\lambda$ & stat. & VC 5\\% & esito & stat. & VC 5\\% & esito \\\\", "\\midrule",
         righe_jo, "\\bottomrule", "\\end{tabular}",
         "", "\\vspace{2mm}", "",
         "\\begin{tabular}{crrccrrr}", "\\toprule",
         "\\multicolumn{8}{l}{\\textit{B. Sensibilit\\`a all'ordine $k$ (VECM con $r=1$ per la diagnostica)}} \\\\",
         " & \\multicolumn{2}{c}{Stat. per $r=0$} & \\multicolumn{2}{c}{Rango al 5\\%} & \\multicolumn{3}{c}{p-value dei test sui residui} \\\\",
         "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-8}",
         "$k$ & traccia & max aut. & traccia & max aut. & PT(12) & ES(4) & LB(12) comp \\\\", "\\midrule",
         righe_k, "\\bottomrule", "\\end{tabular}"), "tab1_johansen.tex")

stelle <- function(p) ifelse(p < 0.01, "$^{***}$", ifelse(p < 0.05, "$^{**}$", ifelse(p < 0.1, "$^{*}$", "")))
righe_alpha <- sprintf("$\\Delta$%s & %s%s & %s & %s & %s & %s & %s & %s \\\\", variabili,
                       fmt(alpha[, "Estimate"], 4), stelle(alpha[, 4]), fmt(alpha[, "Std. Error"], 4),
                       fmt(alpha[, "t value"], 2), fmt_p(esogeneita[, "p"]),
                       fmt_p(gamma_F[, "comp"]), fmt_p(gamma_F[, "cpi"]), fmt_p(gamma_F[, "prod"]))
scrivi(c("\\begin{tabular}{lrrrrrrr}", "\\toprule",
         " & \\multicolumn{4}{c}{Aggiustamento $\\alpha$} & \\multicolumn{3}{c}{Breve periodo: p-value F, $\\Gamma$ nulli} \\\\",
         "\\cmidrule(lr){2-5}\\cmidrule(lr){6-8}",
         "Equazione & stima & e.s. & $t$ & p LR & ritardi comp & ritardi cpi & ritardi prod \\\\", "\\midrule",
         righe_alpha, "\\bottomrule", "\\end{tabular}"), "tab2_alpha_gamma.tex")

righe_acc <- unlist(lapply(orizzonti, function(hh) {
  a <- acc[acc$h == hh, ]
  celle <- sapply(variabili, function(v) {
    x <- fmt(a[[v]], 3)
    ifelse(a[[v]] == min(a[[v]]), paste0("\\textbf{", x, "}"), x)
  })
  b <- acc_nc[acc_nc$h == hh, ]
  celle_nc <- sapply(variabili, function(v) {
    x <- fmt(b[[v]], 3)
    ifelse(b[[v]] == min(b[[v]]), paste0("\\textbf{", x, "}"), x)
  })
  c(sprintf("%s & %s & %s & %s & %s & %s & %s & %s \\\\",
            c(sprintf("$h=%d$", hh), "", ""), a$modello, celle[, 1], celle[, 2], celle[, 3],
            celle_nc[, 1], celle_nc[, 2], celle_nc[, 3]),
    if (hh != tail(orizzonti, 1)) "\\addlinespace")
}))
scrivi(c("\\begin{tabular}{llrrrrrr}", "\\toprule",
         sprintf(" & & \\multicolumn{3}{c}{Tutte le origini ($n=%d$)} & \\multicolumn{3}{c}{Senza COVID} \\\\", length(origini)),
         "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
         "Orizzonte & Modello & comp & cpi & prod & comp & cpi & prod \\\\", "\\midrule",
         righe_acc, "\\bottomrule", "\\end{tabular}"), "tab3_rmse.tex")

Nome_v <- c(comp = "Comp", cpi = "Cpi", prod = "Prod")
nome_h <- c("1" = "Uno", "4" = "Quattro", "8" = "Otto")
macro_rmse <- unlist(lapply(orizzonti, function(hh) lapply(variabili, function(v) {
  id <- paste0(Nome_v[v], nome_h[as.character(hh)])
  c(macro(paste0("rmseVecm", id), fmt(acc[[v]][acc$h == hh & acc$modello == "VECM"], 2)),
    macro(paste0("rmseVar", id), fmt(acc[[v]][acc$h == hh & acc$modello == "VAR"], 2)),
    macro(paste0("rmseAri", id), fmt(acc[[v]][acc$h == hh & acc$modello == "ARIMA"], 2)),
    macro(paste0("rapVV", id), fmt(rapporto(acc, "VECM", "VAR", v, hh), 3)),
    macro(paste0("rapVA", id), fmt(rapporto(acc, "VECM", "ARIMA", v, hh), 3)),
    macro(paste0("rapVVNoCovid", id), fmt(rapporto(acc_nc, "VECM", "VAR", v, hh), 3)))
})))
rap_vv <- sapply(orizzonti, function(hh) sapply(variabili, function(v) rapporto(acc, "VECM", "VAR", v, hh)))
macro_alpha <- unlist(lapply(variabili, function(v) c(
  macro(paste0("alpha", Nome_v[v]), fmt(alpha[v, "Estimate"], 4)),
  macro(paste0("alphaT", Nome_v[v]), fmt(alpha[v, "t value"], 2)),
  macro(paste0("alphaP", Nome_v[v]), fmt_p(alpha[v, 4])),
  macro(paste0("esoStat", Nome_v[v]), fmt(esogeneita[v, "stat"], 2)),
  macro(paste0("esoP", Nome_v[v]), fmt_p(esogeneita[v, "p"])),
  macro(paste0("lbRes", Nome_v[v]), fmt_p(lb12[match(v, variabili)])),
  macro(paste0("curt", Nome_v[v]), fmt(jb_uni["kurt", match(v, variabili)], 1)))))
macro_beta <- unlist(lapply(rownames(restr_beta), function(rn) {
  id <- gsub("_(.)", "\\U\\1", rn, perl = TRUE)
  c(macro(paste0("lr", toupper(substr(id, 1, 1)), substr(id, 2, nchar(id))), fmt(restr_beta[rn, "stat"], 2)),
    macro(paste0("p", toupper(substr(id, 1, 1)), substr(id, 2, nchar(id))), fmt_p(restr_beta[rn, "p"])),
    macro(paste0("gdl", toupper(substr(id, 1, 1)), substr(id, 2, nchar(id))), restr_beta[rn, "gdl"]))
}))
k_diag <- function(kk, col) diagnostica_k[diagnostica_k$k == kk, col]

scrivi(c(
  macro("nTrain", n_train), macro("fineTrain", etichetta(time(X)[n_train])),
  macro("kAIC", k_aic), macro("kBIC", k_bic), macro("kScelto", k), macro("kMenoUno", k - 1),
  macro("Teff", T_eff), macro("inizioEff", etichetta(time(X)[k + 1])),
  macro("ptDodiciAic", fmt_p(k_diag(k_aic, "pt12"))), macro("esQuattroAic", fmt_p(k_diag(k_aic, "es4"))),
  macro("lbCompAic", fmt_p(k_diag(k_aic, "lb_comp"))),
  macro("ptDodici", fmt_p(pt12$p.value)), macro("ptSedici", fmt_p(pt16$p.value)), macro("esQuattro", fmt_p(es4$p.value)),
  macro("ptSediciAic", fmt_p(k_diag(k_aic, "pt16"))),
  macro("traceZero", fmt(tr[1], 2)), macro("cvTraceZero", fmt(cv_tr[1], 2)), macro("cvUnoTraceZero", fmt(cv1_tr[1], 2)),
  macro("traceUno", fmt(tr[2], 2)), macro("cvTraceUno", fmt(cv_tr[2], 2)),
  macro("eigenZero", fmt(ei[1], 2)), macro("cvEigenZero", fmt(cv_ei[1], 2)),
  macro("eigenUno", fmt(ei[2], 2)), macro("cvEigenUno", fmt(cv_ei[2], 2)),
  macro("traceZeroAic", fmt(k_diag(k_aic, "trace0"), 2)), macro("eigenZeroAic", fmt(k_diag(k_aic, "eigen0"), 2)),
  macro("traceZeroOtto", fmt(k_diag(8, "trace0"), 2)),
  macro("ptDodiciOtto", fmt_p(k_diag(8, "pt12"))),
  macro("lttStat", fmt(lt_stat, 2)), macro("lttP", fmt_p(lt_p)), macro("lttGdl", lt_gdl),
  macro("lrTrend", fmt(LR_trend, 2)), macro("pTrend", fmt_p(p_trend)),
  macro("rangoConst", sprintf("%d (traccia) e %d (massimo autovalore)", rango_ecdet["trace", "const"], rango_ecdet["eigen", "const"])),
  macro("rangoTrend", sprintf("%d (traccia) e %d (massimo autovalore)", rango_ecdet["trace", "trend"], rango_ecdet["eigen", "trend"])),
  macro("betaCpi", fmt(-beta[["cpi.l1"]], 2)), macro("betaProd", fmt(-beta[["prod.l1"]], 2)),
  macro("betaProdOmog", fmt(-b_omog, 2)),
  macro_beta, macro_alpha,
  macro("betaAlpha", fmt(ba, 4)), macro("emivita", fmt(emivita, 0)), macro("emivitaAnni", fmt(emivita / 4, 1)),
  macro("acfUnoEct", fmt(acf_ect[1], 2)), macro("acfOttoEct", fmt(acf_ect[8], 2)), macro("acfVentiEct", fmt(acf_ect[20], 2)),
  macro("ectMin", fmt(min(ect_train), 1)), macro("ectMinData", etichetta(time(ect_train)[which.min(ect_train)])),
  macro("ectMax", fmt(max(ect_train), 1)), macro("ectMaxData", etichetta(time(ect_train)[which.max(ect_train)])),
  macro("ectCovid", fmt(ect[time(ect) > 2020.2 & time(ect) < 2020.3], 1)),
  macro("ectCovidPrima", fmt(ect[time(ect) > 2019.7 & time(ect) < 2019.8], 1)),
  macro("ectFine", fmt(tail(ect, 1), 1)), macro("fineDati", etichetta(tail(time(ect), 1))),
  macro("ectDuemilaotto", fmt(ect[time(ect) > 2008.7 & time(ect) < 2008.8], 1)),
  macro("ectDuemilaottoPrima", fmt(ect[time(ect) > 2008.45 & time(ect) < 2008.55], 1)),
  macro("ectSettantaMin", fmt(min(window(ect, start = 1970, end = time(X)[n_train])), 1)),
  macro("ectSettantaMax", fmt(max(window(ect, start = 1970, end = time(X)[n_train])), 1)),
  macro("ectSettantaMinData", etichetta(time(ect)[time(ect) >= 1970 & time(ect) <= time(X)[n_train]][which.min(window(ect, start = 1970, end = time(X)[n_train]))])),
  macro("ectSettanta", fmt(ect[time(ect) == 1970], 1)),
  macro("ectInflazione", fmt(min(window(ect, start = 2021, end = 2023.75)), 1)),
  macro("ectInflazioneData", etichetta(time(ect)[time(ect) >= 2021 & time(ect) <= 2023.75][which.min(window(ect, start = 2021, end = 2023.75))])),
  macro("ectFineTrain", fmt(ect[n_train], 1)),
  macro("modRadiceTre", fmt(moduli[3], 3)), macro("nRadici", length(moduli)),
  macro("maxRadiceRolling", fmt(max(stabilita$max_vecm), 3)), macro("maxRadiceVarRolling", fmt(max(stabilita$max_var), 3)),
  macro("jbStat", fmt(jb$JB$statistic, 1)), macro("jbGdl", jb$JB$parameter), macro("jbP", fmt_p(jb$JB$p.value)),
  macro("archStat", fmt(arch$statistic, 1)), macro("archGdl", arch$parameter), macro("archP", fmt_p(arch$p.value)),
  macro("gammaCompInCpi", fmt_p(gamma_F["cpi", "comp"])), macro("gammaCpiInComp", fmt_p(gamma_F["comp", "cpi"])),
  macro("gammaCpiInProd", fmt_p(gamma_F["prod", "cpi"])), macro("gammaCompInComp", fmt_p(gamma_F["comp", "comp"])),
  # coefficienti delle equazioni per la media: Gamma, costanti, alpha e parametri liberi di beta
  macro("nGamma", 3 * 3 * (k - 1)), macro("nParVecm", 3 * 3 * (k - 1) + 3 + 3 + (3 - 1)), macro("nParVar", 3 * (3 * 3 + 1)),
  macro("nOrigini", length(origini)),
  macro("nNoCovidUno", sum(!prev$covid & prev$h == 1 & prev$variabile == "comp")),
  macro("nNoCovidQuattro", sum(!prev$covid & prev$h == 4 & prev$variabile == "comp")),
  macro("nNoCovidOtto", sum(!prev$covid & prev$h == 8 & prev$variabile == "comp")), macro("primaOrigine", etichetta(time(X)[origini[1]])),
  macro("ultimaOrigine", etichetta(time(X)[tail(origini, 1)])),
  macro("minRapVVUno", fmt(min(rap_vv[, 1]), 3)), macro("maxRapVVUno", fmt(max(rap_vv[, 1]), 3)),
  macro("dieciAlphaCpi", fmt(10 * alpha["cpi", "Estimate"], 2)), macro("quotaRiassorbita", fmt(-100 * ba, 0)),
  macro("diffCpiOttoVar", fmt(acc$cpi[acc$h == 8 & acc$modello == "VAR"] - acc$cpi[acc$h == 8 & acc$modello == "VECM"], 1)),
  macro("diffCpiOttoAri", fmt(acc$cpi[acc$h == 8 & acc$modello == "ARIMA"] - acc$cpi[acc$h == 8 & acc$modello == "VECM"], 1)),
  macro_rmse
), "numeri.tex")


saveRDS(list(X_train = X_train, k = k, r = r, selezione = sel, diagnostica_k = diagnostica_k,
             johansen = jo, lttest = lt, LR_trend = c(stat = LR_trend, p = p_trend), rango_ecdet = rango_ecdet,
             vecm = vecm, beta = beta, alpha = alpha, restrizioni_beta = restr_beta, esogeneita = esogeneita,
             gamma_F = gamma_F, ect = ect, vec2var = v2v, moduli = moduli, stabilita = stabilita,
             previsioni = prev, rmse = acc, rmse_senza_covid = acc_nc),
        "oggetti/lab6_risultati.rds")

cat("\nFatto. Figure in", FIG, ", tabelle in lab6/tabelle, oggetti in oggetti/.\n")
