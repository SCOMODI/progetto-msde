# =============================================================================
#  Progetto VAR-VECM - Gruppo "Scomodi" - Terna C, Stati Uniti
#  Laboratorio 2 - Diagnostica e causalita' di Granger
#  Working directory: la cartella che contiene dati_USA_terna_C.csv e oggetti/
#  Richiede gli oggetti salvati da lab1/lab1_VAR.R
# =============================================================================

for (pk in c("vars", "lmtest", "sandwich"))
  if (!requireNamespace(pk, quietly = TRUE)) install.packages(pk)
library(vars)
library(lmtest)
library(sandwich)
source("lingua.R")   # lingua delle figure (LAB_LANG = it / en)
FIG <- cartella_fig("lab2")

for (cartella in c(FIG, "lab2/tabelle", "oggetti"))
  dir.create(cartella, recursive = TRUE, showWarnings = FALSE)

etichetta <- function(tt) {
  anno <- floor(tt + 1e-8)
  paste0(anno, "Q", round((tt - anno) * 4) + 1)
}
fmt    <- function(x, k = 3) formatC(x, format = "f", digits = k)
fmt_p  <- function(p) ifelse(p < 0.001, "$<$0.001", fmt(p))
esito  <- function(p) ifelse(p < 0.05, "rifiuto", "non rif.")
scrivi <- function(righe, file) writeLines(unlist(righe), file.path("lab2/tabelle", file))

col     <- c(comp = "#1b6ca8", cpi = "#d1495b", prod = "#2a9d8f")
nome_v  <- c(comp = "Compenso", cpi = "CPI", prod = "Produttivita'")
nome_tex <- c(comp = "comp", cpi = "cpi", prod = "prod")


# -----------------------------------------------------------------------------
# 0. Dati e modelli del Laboratorio 1
# -----------------------------------------------------------------------------
dati <- readRDS("oggetti/dati_split.rds")
lab1 <- readRDS("oggetti/lab1_risultati.rds")

DX_train    <- dati$DX_train
covid_train <- dati$covid_train
variabili   <- colnames(DX_train)
K <- length(variabili)

var1 <- lab1$var_lo          # VAR(1), stesso campione effettivo del VAR(3)
var3 <- lab1$var_scelto      # VAR(3), scelta provvisoria del Lab. 1
p    <- var3$p
T_eff <- var3$obs
stopifnot(p == 3, var1$p == 1)

# candidato per un'eventuale revisione: un ritardo in piu'
var4 <- VAR(DX_train, p = 4, type = "const", exogen = covid_train)

E <- resid(var3)
t_res <- tail(time(DX_train), T_eff)
cat("VAR(3): campione effettivo", etichetta(t_res[1]), "-", etichetta(tail(t_res, 1)),
    " T =", T_eff, "\n")


# -----------------------------------------------------------------------------
# 1. Dipendenza temporale dei residui
# -----------------------------------------------------------------------------
L <- 12
banda <- 1.96 / sqrt(T_eff)
R <- acf(E, lag.max = L, plot = FALSE)$acf     # R[k+1, i, j] = corr(e_i[t+k], e_j[t])
dimnames(R) <- list(0:L, variabili, variabili)

# lag (diversi da zero) fuori dalle bande per ogni coppia di equazioni
fuori_banda <- outer(variabili, variabili, Vectorize(function(i, j)
  paste(which(abs(R[-1, i, j]) > banda), collapse = ", ")))
dimnames(fuori_banda) <- list(variabili, variabili)
print(fuori_banda)
cat("Correlazione |max| ai lag 1-12:", round(max(abs(R[-1, , ])), 3), " banda:", round(banda, 3), "\n")

pdf(file.path(FIG, "fig1_acf_residui.pdf"), width = 7.5, height = 6.2)
par(mfrow = c(4, 3), mar = c(2.2, 2.6, 1.7, 0.5), las = 1, cex.main = 0.8,
    cex.axis = 0.7, mgp = c(1.4, 0.4, 0))
for (i in variabili) for (j in variabili) {
  k    <- if (i == j) 1:L else 0:L          # lag 0 solo per le CCF (correlazione contemporanea)
  r_ij <- R[k + 1, i, j]
  titolo <- if (i == j) paste0(trad("ACF residui "), nome_tex[i])
            else sprintf("corr(%s[t+k], %s[t])", nome_tex[i], nome_tex[j])
  plot(k, r_ij, type = "h", lwd = 2, xlim = c(0, L), ylim = c(-0.4, 0.4), xlab = "", ylab = "",
       col = ifelse(k == 0, "grey60", ifelse(abs(r_ij) > banda, "#d1495b", "black")),
       main = titolo)
  abline(h = 0)
  abline(h = c(-1, 1) * banda, lty = 2, col = "blue")
}
for (v in variabili) {
  r2 <- acf(as.numeric(E[, v])^2, lag.max = L, plot = FALSE)$acf[-1]
  plot(1:L, r2, type = "h", lwd = 2, xlim = c(0, L), ylim = c(-0.2, 0.4), xlab = "lag k", ylab = "",
       col = col[v], main = paste0(trad("ACF residui al quadrato "), nome_tex[v]))
  abline(h = 0)
  abline(h = c(-1, 1) * banda, lty = 2, col = "blue")
}
dev.off()

# test univariati: Ljung-Box per equazione (gdl h - p)
ljung_box <- function(m, h) sapply(colnames(resid(m)), function(v) {
  lb <- Box.test(resid(m)[, v], lag = h, type = "Ljung-Box", fitdf = m$p)
  c(Q = unname(lb$statistic), p = lb$p.value)
})
LB12 <- ljung_box(var3, 12)
LB24 <- ljung_box(var3, 24)

# test multivariati: portmanteau corretto e LM di Edgerton-Shukur (F di Rao)
portmanteau <- function(m, h) serial.test(m, lags.pt = h, type = "PT.adjusted")$serial
lm_rao      <- function(m, h) serial.test(m, lags.bg = h, type = "ES")$serial


# -----------------------------------------------------------------------------
# 2. Stabilita', normalita', ARCH e scelta del modello
# -----------------------------------------------------------------------------
# matrice compagna (Kp x Kp) costruita dalle matrici A_1, ..., A_p
compagna <- function(m) {
  A <- do.call(cbind, Acoef(m))
  rbind(A, cbind(diag(K * (m$p - 1)), matrix(0, K * (m$p - 1), K)))
}
autovalori <- eigen(compagna(var3))$values
stopifnot(all.equal(sort(Mod(autovalori)), sort(roots(var3))))
print(round(Mod(autovalori), 3))

normalita <- function(m) normality.test(m, multivariate.only = FALSE)
arch      <- function(m) arch.test(m, lags.single = 4, lags.multi = 4, multivariate.only = FALSE)
norm3 <- normalita(var3)
arch3 <- arch(var3)

# asimmetria e curtosi dei residui standardizzati
Z <- scale(E)
asimmetria <- colMeans(Z^3)
curtosi    <- colMeans(Z^4)

# figura 2: residui standardizzati nel tempo (dove sono outlier e cambi di varianza)
# e QQ-plot contro la normale (perche' rifiuta il Jarque-Bera)
tt    <- as.numeric(t_res)
y_lim <- range(Z) * 1.15
pdf(file.path(FIG, "fig2_residui_qq.pdf"), width = 7.5, height = 4.8)
par(mfrow = c(2, 3), mar = c(2.4, 2.6, 1.7, 0.5), las = 1, cex.main = 0.8,
    cex.axis = 0.7, mgp = c(1.4, 0.4, 0))
for (v in variabili) {
  plot(tt, Z[, v], type = "h", col = col[v], ylim = y_lim, xlab = "", ylab = "",
       main = paste0(trad("Residui standardizzati "), nome_tex[v]))
  abline(h = 0)
  abline(h = c(-2, 2), lty = 2, col = "grey40")
  abline(h = c(-3, 3), lty = 3, col = "grey40")
  abline(v = c(1984, 2008.75), lty = 3, col = "grey60")   # Great Moderation, 2008Q4
  estremi <- which(abs(Z[, v]) > 3.5)
  if (length(estremi))
    text(tt[estremi], Z[estremi, v], etichetta(tt[estremi]),
         pos = ifelse(Z[estremi, v] > 0, 3, 1), cex = 0.55, xpd = NA)
}
for (v in variabili) {
  qqnorm(Z[, v], main = paste0("QQ-plot ", nome_tex[v]), xlab = trad("quantili N(0,1)"), ylab = "",
         pch = 16, cex = 0.5, col = col[v], ylim = y_lim)
  abline(0, 1, lty = 2)
}
dev.off()

# trimestri con |residuo standardizzato| > 3.5, per il commento nel report
print(lapply(setNames(variabili, variabili), function(v) etichetta(tt[abs(Z[, v]) > 3.5])))

# riepilogo per il confronto fra VAR(1), VAR(3) e VAR(4)
riepilogo <- function(m) {
  pt12 <- portmanteau(m, 12); pt24 <- portmanteau(m, 24)
  es4  <- lm_rao(m, 4);       es8  <- lm_rao(m, 8)
  jb   <- normalita(m)$jb.mul$JB
  ar   <- arch(m)$arch.mul
  list(T = m$obs, radice = max(roots(m)),
       pt12 = pt12, pt24 = pt24, es4 = es4, es8 = es8, jb = jb, arch = ar,
       lb12 = ljung_box(m, 12))
}
diag_modelli <- list(var1 = riepilogo(var1), var3 = riepilogo(var3), var4 = riepilogo(var4))
pval <- function(nome) sapply(diag_modelli, function(x) x[[nome]]$p.value)
print(round(rbind(PT12 = pval("pt12"), PT24 = pval("pt24"), ES4 = pval("es4"),
                  ES8 = pval("es8"), JB = pval("jb"), ARCH = pval("arch")), 4))

# robustezza: stessi controlli con ordini 1-8 sul campione comune dal 1949Q2
p_max <- 8
dal_1949 <- t(sapply(1:p_max, function(q) {
  inizio <- p_max - q + 1
  m <- VAR(window(DX_train, start = time(DX_train)[inizio]), p = q, type = "const",
           exogen = window(covid_train, start = time(covid_train)[inizio]))
  c(q = q, T = m$obs, PT12 = unname(portmanteau(m, 12)$p.value),
    ES4 = unname(lm_rao(m, 4)$p.value), ES8 = unname(lm_rao(m, 8)$p.value),
    LB12_comp = unname(ljung_box(m, 12)["p", "comp"]))
}))
print(round(dal_1949, 3))

# la diagnostica conferma il VAR(3): nessun guadagno chiaro aggiungendo ritardi
var_finale <- var3


# -----------------------------------------------------------------------------
# 3-4. Causalita' di Granger
# -----------------------------------------------------------------------------
# errori standard robusti all'eteroschedasticita' (HC1: HC3 non e' calcolabile
# per via delle dummy, che hanno leva pari a 1)
V_hc <- vcovHC(var_finale, type = "HC1")

# (a) test congiunti nel VAR trivariato: x_j -> le altre due variabili
congiunti <- do.call(rbind, lapply(variabili, function(v) {
  g    <- causality(var_finale, cause = v)
  g_hc <- causality(var_finale, cause = v, vcov. = V_hc)
  data.frame(causa = v,
             F = unname(g$Granger$statistic), gdl1 = unname(g$Granger$parameter[1]),
             gdl2 = unname(g$Granger$parameter[2]), p = unname(g$Granger$p.value),
             p_hc = unname(g_hc$Granger$p.value),
             inst = unname(g$Instant$statistic), inst_gdl = unname(g$Instant$parameter),
             inst_p = unname(g$Instant$p.value))
}))
print(congiunti, digits = 3)

# (b) test direzionale causa -> effetto in un VAR stimato:
#     H0: i p coefficienti dei ritardi di 'causa' nell'equazione di 'effetto' sono nulli
#     test di Wald in forma F (con la varianza OLS coincide con il test F classico)
test_direzione <- function(m, causa, effetto, robusto = FALSE) {
  eq   <- m$varresult[[effetto]]
  nomi <- paste0(causa, ".l", 1:m$p)
  b <- coef(eq)[nomi]
  V <- if (robusto) vcovHC(m, type = "HC1")[paste0(effetto, ":", nomi), paste0(effetto, ":", nomi)]
       else vcov(eq)[nomi, nomi]
  F <- drop(t(b) %*% solve(V, b)) / length(nomi)
  c(F = F, gdl1 = length(nomi), gdl2 = df.residual(eq),
    p = pf(F, length(nomi), df.residual(eq), lower.tail = FALSE))
}

direzioni <- subset(expand.grid(causa = variabili, effetto = variabili,
                                stringsAsFactors = FALSE), causa != effetto)
direzioni <- direzioni[order(match(direzioni$causa, variabili)), ]

# VAR bivariato con gli stessi ritardi, dummy e campione del trivariato
var_bivariato <- function(a, b) VAR(DX_train[, c(a, b)], p = p, type = "const", exogen = covid_train)

sei_test <- do.call(rbind, lapply(seq_len(nrow(direzioni)), function(i) {
  causa <- direzioni$causa[i]; effetto <- direzioni$effetto[i]
  biv <- var_bivariato(causa, effetto)
  tri    <- test_direzione(var_finale, causa, effetto)
  bi     <- test_direzione(biv, causa, effetto)
  # controllo con grangertest() di lmtest (bivariato, senza dummy COVID)
  gt <- grangertest(reformulate(causa, response = effetto), order = p,
                    data = as.data.frame(DX_train))
  data.frame(causa, effetto,
             F_tri = tri["F"], gdl2_tri = tri["gdl2"], p_tri = tri["p"],
             p_tri_hc = test_direzione(var_finale, causa, effetto, robusto = TRUE)["p"],
             F_bi = bi["F"], gdl2_bi = bi["gdl2"], p_bi = bi["p"],
             p_bi_hc = test_direzione(biv, causa, effetto, robusto = TRUE)["p"],
             p_gt = gt$`Pr(>F)`[2], row.names = NULL)
}))
print(sei_test, digits = 3)

# robustezza: ordine del VAR bivariato scelto con l'AIC (p_max = 8)
p_aic_bi <- sapply(list(c("comp", "cpi"), c("comp", "prod"), c("cpi", "prod")), function(cp)
  VARselect(DX_train[, cp], lag.max = p_max, type = "const", exogen = covid_train)$selection[["AIC(n)"]])
names(p_aic_bi) <- c("comp_cpi", "comp_prod", "cpi_prod")
print(p_aic_bi)
sei_test$p_bi_aic <- sapply(seq_len(nrow(sei_test)), function(i) {
  cp <- c(sei_test$causa[i], sei_test$effetto[i])
  q  <- p_aic_bi[[paste(variabili[variabili %in% cp], collapse = "_")]]
  m  <- VAR(DX_train[, cp], p = q, type = "const", exogen = covid_train)
  test_direzione(m, cp[1], cp[2])["p"]
})
print(sei_test[, c("causa", "effetto", "p_tri", "p_bi", "p_bi_aic", "p_gt")], digits = 3)

cor_res <- cor(E)
print(round(cor_res, 2))

# segno di lungo periodo dei legami: somma dei p coefficienti (righe = equazione, colonne = causa)
somma_coef <- Reduce(`+`, Acoef(var_finale))
dimnames(somma_coef) <- list(variabili, variabili)
print(round(somma_coef, 3))


# -----------------------------------------------------------------------------
# 5. Tabelle LaTeX
# -----------------------------------------------------------------------------
d3 <- diag_modelli$var3
# tabella diagnostica: pannello A sistema, pannello B singole equazioni del VAR(3)
riga <- function(nome, ipotesi, chiave) {
  x <- d3[[chiave]]
  stat <- if (length(x$parameter) == 2)       # test F: due gradi di liberta'
    sprintf("%s (%d, %d)", fmt(unname(x$statistic), 2), as.integer(x$parameter[1]), as.integer(x$parameter[2]))
  else sprintf("%s (%d)", fmt(unname(x$statistic), 1), as.integer(x$parameter[1]))
  sprintf("%s & %s & %s & %s & %s & %s \\\\", nome, ipotesi,
          fmt_p(diag_modelli$var1[[chiave]]$p.value), stat, fmt_p(x$p.value),
          fmt_p(diag_modelli$var4[[chiave]]$p.value))
}
riga_eq <- function(v) {
  arch_v <- arch3$arch.uni[[v]]
  jb_v   <- norm3$jb.uni[[v]]
  sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\", c(comp = "Compenso", cpi = "CPI",
          prod = "Produttivit\\`a")[v],
          fmt(LB12["Q", v], 1), fmt_p(LB12["p", v]), fmt_p(LB24["p", v]),
          fmt(unname(arch_v$statistic), 1), fmt_p(arch_v$p.value),
          fmt(unname(jb_v$statistic), 1), fmt_p(jb_v$p.value), fmt(asimmetria[v], 2), fmt(curtosi[v], 1))
}
scrivi(c("\\begin{tabular}{llrrrr}", "\\toprule",
         "\\multicolumn{6}{l}{\\textit{A. Test sul sistema}} \\\\",
         "Test (ritardi) & $H_0$ & VAR(1) & \\multicolumn{2}{c}{VAR(3)} & VAR(4) \\\\",
         "\\cmidrule(lr){4-5}",
         " & & p-value & stat. (g.d.l.) & p-value & p-value \\\\", "\\midrule",
         riga("Portmanteau corr. ($h=12$)", "$R_1=\\dots=R_{12}=0$", "pt12"),
         riga("Portmanteau corr. ($h=24$)", "$R_1=\\dots=R_{24}=0$", "pt24"),
         riga("LM Edgerton--Shukur ($h=4$)", "$D_1=\\dots=D_4=0$", "es4"),
         riga("LM Edgerton--Shukur ($h=8$)", "$D_1=\\dots=D_8=0$", "es8"),
         riga("Jarque--Bera multiv.", "normalit\\`a", "jb"),
         riga("ARCH-LM multiv. ($h=4$)", "assenza di ARCH", "arch"),
         sprintf("Max modulo autovalori & $<1$ & %s & \\multicolumn{2}{c}{%s} & %s \\\\",
                 fmt(diag_modelli$var1$radice), fmt(d3$radice), fmt(diag_modelli$var4$radice)),
         sprintf("$T$ & & %d & \\multicolumn{2}{c}{%d} & %d \\\\",
                 diag_modelli$var1$T, d3$T, diag_modelli$var4$T),
         "\\bottomrule", "\\end{tabular}",
         "",
         "\\vspace{2mm}",
         "",
         "\\begin{tabular}{lrrrrrrrrr}", "\\toprule",
         "\\multicolumn{10}{l}{\\textit{B. Singole equazioni del VAR(3)}} \\\\",
         " & \\multicolumn{3}{c}{Ljung--Box} & \\multicolumn{2}{c}{ARCH-LM (4)} & \\multicolumn{2}{c}{Jarque--Bera} & & \\\\",
         "\\cmidrule(lr){2-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
         "Equazione & $Q(12)$ & p-value & p $Q(24)$ & $\\chi^2(4)$ & p-value & $\\chi^2(2)$ & p-value & asimm. & curtosi \\\\",
         "\\midrule", sapply(variabili, riga_eq), "\\bottomrule", "\\end{tabular}"),
       "tab1_diagnostica.tex")

nome_esteso <- c(comp = "Compenso", cpi = "CPI", prod = "Produttivit\\`a")
altre <- function(v) paste(nome_tex[setdiff(variabili, v)], collapse = ", ")
scrivi(c("\\begin{tabular}{llrrrrrr}", "\\toprule",
         " & & \\multicolumn{4}{c}{Granger} & \\multicolumn{2}{c}{Istantanea} \\\\",
         "\\cmidrule(lr){3-6}\\cmidrule(lr){7-8}",
         "Causa & $H_0$ & $F$ & g.d.l. & p-value & p HC & $\\chi^2$(2) & p-value \\\\", "\\midrule",
         sprintf("%s & %s non $\\to$ (%s) & %s & (%d, %d) & %s & %s & %s & %s \\\\",
                 nome_esteso[congiunti$causa], nome_tex[congiunti$causa], sapply(congiunti$causa, altre),
                 fmt(congiunti$F, 2), congiunti$gdl1, congiunti$gdl2, fmt_p(congiunti$p),
                 fmt_p(congiunti$p_hc), fmt(congiunti$inst, 1), fmt_p(congiunti$inst_p)),
         "\\bottomrule", "\\end{tabular}"), "tab2_congiunti.tex")

scrivi(c("\\begin{tabular}{lrrrcrrrc}", "\\toprule",
         sprintf(" & \\multicolumn{4}{c}{Trivariato VAR(3), $F(%d, %d)$} & \\multicolumn{4}{c}{Bivariato VAR(3), $F(%d, %d)$} \\\\",
                 p, sei_test$gdl2_tri[1], p, sei_test$gdl2_bi[1]),
         "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}",
         "Direzione & $F$ & p-value & p HC & Decisione & $F$ & p-value & p HC & Decisione \\\\", "\\midrule",
         sprintf("%s $\\to$ %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\",
                 nome_tex[sei_test$causa], nome_tex[sei_test$effetto],
                 fmt(sei_test$F_tri, 2), fmt_p(sei_test$p_tri), fmt_p(sei_test$p_tri_hc), esito(sei_test$p_tri),
                 fmt(sei_test$F_bi, 2), fmt_p(sei_test$p_bi), fmt_p(sei_test$p_bi_hc), esito(sei_test$p_bi)),
         "\\bottomrule", "\\end{tabular}"), "tab3_direzioni.tex")


# -----------------------------------------------------------------------------
# 6. Numeri citati nel report (macro LaTeX) e salvataggio
# -----------------------------------------------------------------------------
macro <- function(nome, valore) sprintf("\\newcommand{\\%s}{%s}", nome, valore)
dir_macro <- function(i) {
  id <- paste0(sei_test$causa[i], sei_test$effetto[i])   # es. "cpicomp"
  id <- gsub("comp", "Comp", gsub("cpi", "Cpi", gsub("prod", "Prod", id)))
  c(macro(paste0("pTri", id), fmt_p(sei_test$p_tri[i])),
    macro(paste0("pBi", id),  fmt_p(sei_test$p_bi[i])),
    macro(paste0("pGt", id),  fmt_p(sei_test$p_gt[i])),
    macro(paste0("pBiAic", id), fmt_p(sei_test$p_bi_aic[i])),
    macro(paste0("pTriHc", id), fmt_p(sei_test$p_tri_hc[i])),
    macro(paste0("pBiHc", id), fmt_p(sei_test$p_bi_hc[i])))
}
cong <- setNames(split(congiunti, congiunti$causa), NULL)
names(cong) <- congiunti$causa
moduli <- sort(Mod(autovalori), decreasing = TRUE)
lag_fuori <- function(i, j) ifelse(fuori_banda[i, j] == "", "nessuno", fuori_banda[i, j])

scrivi(c(
  macro("Teff", T_eff), macro("inizioEff", etichetta(t_res[1])),
  macro("bandaRes", fmt(banda, 3)), macro("maxCorrRes", fmt(max(abs(R[-1, , ])), 2)),
  macro("lagCompComp", lag_fuori("comp", "comp")), macro("lagCpiCpi", lag_fuori("cpi", "cpi")),
  macro("lagProdProd", lag_fuori("prod", "prod")), macro("lagCompProd", lag_fuori("comp", "prod")),
  macro("lagCpiProd", lag_fuori("cpi", "prod")),
  macro("nFuori", sum(abs(R[-1, , ]) > banda)), macro("nTot", length(R[-1, , ])),
  macro("lbDodiciComp", fmt_p(LB12["p", "comp"])),
  macro("lbDodiciCpi", fmt_p(LB12["p", "cpi"])),
  macro("lbDodiciProd", fmt_p(LB12["p", "prod"])),
  macro("ptDodici", fmt_p(d3$pt12$p.value)), macro("ptVentiquattro", fmt_p(d3$pt24$p.value)),
  macro("ptDodiciUno", fmt_p(diag_modelli$var1$pt12$p.value)),
  macro("esQuattro", fmt_p(d3$es4$p.value)), macro("esOtto", fmt_p(d3$es8$p.value)),
  macro("maxPUno", fmt_p(max(sapply(diag_modelli$var1[c("pt12", "pt24", "es4", "es8")], `[[`, "p.value")))),
  macro("esOttoQuattro", fmt_p(diag_modelli$var4$es8$p.value)),
  macro("ptDodiciQuattro", fmt_p(diag_modelli$var4$pt12$p.value)),
  macro("ptDodiciAltro", fmt_p(dal_1949[3, "PT12"])), macro("esOttoAltro", fmt_p(dal_1949[3, "ES8"])),
  macro("Taltro", dal_1949[3, "T"]),
  macro("esOttoRifiuta", paste(dal_1949[dal_1949[, "ES8"] < 0.05, "q"], collapse = ", ")),
  macro("maxModulo", fmt(moduli[1])), macro("secModulo", fmt(moduli[2])),
  macro("minModulo", fmt(min(moduli))), macro("nAutovalori", length(moduli)),
  macro("nReali", sum(abs(Im(autovalori)) < 1e-8)),
  macro("jbStat", fmt(unname(d3$jb$statistic), 0)), macro("jbP", fmt_p(d3$jb$p.value)),
  macro("skewStat", fmt(unname(norm3$jb.mul$Skewness$statistic), 1)),
  macro("kurtStat", fmt(unname(norm3$jb.mul$Kurtosis$statistic), 1)),
  macro("archStat", fmt(unname(d3$arch$statistic), 1)), macro("archGdl", d3$arch$parameter[1]),
  macro("archP", fmt_p(d3$arch$p.value)),
  macro("curtComp", fmt(curtosi["comp"], 1)), macro("curtCpi", fmt(curtosi["cpi"], 1)),
  macro("curtProd", fmt(curtosi["prod"], 1)),
  macro("archCpiP", fmt_p(arch3$arch.uni$cpi$p.value)),
  macro("archCompStat", fmt(unname(arch3$arch.uni$comp$statistic), 1)),
  macro("archProdP", fmt_p(arch3$arch.uni$prod$p.value)),
  macro("jbProdP", fmt_p(norm3$jb.uni$prod$p.value)),
  macro("asimCpi", fmt(asimmetria["cpi"], 2)),
  macro("pCongComp", fmt_p(cong$comp$p)), macro("pCongCpi", fmt_p(cong$cpi$p)),
  macro("pCongProd", fmt_p(cong$prod$p)),
  macro("FCongComp", fmt(cong$comp$F, 2)), macro("FCongCpi", fmt(cong$cpi$F, 2)),
  macro("FCongProd", fmt(cong$prod$F, 2)),
  macro("pCongHcComp", fmt_p(cong$comp$p_hc)), macro("pCongHcCpi", fmt_p(cong$cpi$p_hc)),
  macro("pCongHcProd", fmt_p(cong$prod$p_hc)),
  macro("gdlCongUno", cong$comp$gdl1), macro("gdlCongDue", cong$comp$gdl2),
  macro("gdlDirDue", sei_test$gdl2_tri[1]), macro("gdlBiDue", sei_test$gdl2_bi[1]),
  macro("pAicCompCpi", p_aic_bi[["comp_cpi"]]), macro("pAicCompProd", p_aic_bi[["comp_prod"]]),
  macro("pAicCpiProd", p_aic_bi[["cpi_prod"]]),
  unlist(lapply(seq_len(nrow(sei_test)), dir_macro)),
  macro("sommaCompInCpi", fmt(somma_coef["cpi", "comp"], 2)),
  macro("sommaCpiInComp", fmt(somma_coef["comp", "cpi"], 2)),
  macro("sommaCpiInProd", fmt(somma_coef["prod", "cpi"], 2)),
  macro("sommaCompInProd", fmt(somma_coef["prod", "comp"], 2)),
  macro("corCompCpi", fmt(cor_res["comp", "cpi"], 2)), macro("corCompProd", fmt(cor_res["comp", "prod"], 2)),
  macro("corCpiProd", fmt(cor_res["cpi", "prod"], 2))
), "numeri.tex")

saveRDS(list(var_finale = var_finale, var4 = var4, diagnostica = diag_modelli,
             diagnostica_dal_1949 = dal_1949, autovalori = autovalori,
             normalita = norm3, arch = arch3, ljung_box = list(h12 = LB12, h24 = LB24),
             acf_residui = R, somma_coef = somma_coef, granger_congiunti = congiunti, granger_direzioni = sei_test,
             p_aic_bivariati = p_aic_bi),
        "oggetti/lab2_risultati.rds")

cat("\nFatto. Figure in", FIG, ", tabelle in lab2/tabelle, oggetti in oggetti/.\n")
