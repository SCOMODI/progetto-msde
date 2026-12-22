# =============================================================================
#  Progetto VAR-VECM - Gruppo "Scomodi" - Terna C, Stati Uniti
#  Laboratorio 3 - Risposte agli shock (IRF) e scomposizione della varianza (FEVD)
#  Working directory: la cartella che contiene dati_USA_terna_C.csv e oggetti/
#  Richiede gli oggetti salvati da lab1/lab1_VAR.R e lab2/lab2_granger.R
# =============================================================================

if (!requireNamespace("vars", quietly = TRUE)) install.packages("vars")
library(vars)
source("lingua.R")   # lingua delle figure (LAB_LANG = it / en)
FIG <- cartella_fig("lab3")

for (cartella in c(FIG, "lab3/tabelle", "oggetti"))
  dir.create(cartella, recursive = TRUE, showWarnings = FALSE)

fmt    <- function(x, k = 3) formatC(x, format = "f", digits = k)
scrivi <- function(righe, file) writeLines(unlist(righe), file.path("lab3/tabelle", file))

col      <- c(comp = "#1b6ca8", cpi = "#d1495b", prod = "#2a9d8f")
nome_tex <- c(comp = "comp", cpi = "cpi", prod = "prod")


# -----------------------------------------------------------------------------
# 0. Dati e VAR scelto nel Laboratorio 2
# -----------------------------------------------------------------------------
dati <- readRDS("oggetti/dati_split.rds")
lab2 <- readRDS("oggetti/lab2_risultati.rds")

DX_train    <- dati$DX_train
covid_train <- dati$covid_train
p <- lab2$var_finale$p                     # VAR(3) con costante e dummy COVID
H <- 8                                     # orizzonte: 8 trimestri
B <- 500                                   # repliche bootstrap


# -----------------------------------------------------------------------------
# 1. Due ordini di Cholesky e matrice di correlazione dei residui
# -----------------------------------------------------------------------------
# Ordine A: prod -> comp -> cpi      Ordine B (inverso): cpi -> comp -> prod
ordine_A <- c("prod", "comp", "cpi")
ordine_B <- rev(ordine_A)

# stesso training set, stessi ritardi e stessi termini deterministici;
# cambia solo l'ordine delle colonne, cioe' l'ordine della Cholesky
var_A <- VAR(DX_train[, ordine_A], p = p, type = "const", exogen = covid_train)
var_B <- VAR(DX_train[, ordine_B], p = p, type = "const", exogen = covid_train)

# controllo: e' lo stesso VAR ridotto del Lab. 2, con le equazioni riordinate
b_A <- coef(var_A$varresult$comp)
stopifnot(all.equal(b_A, coef(lab2$var_finale$varresult$comp)[names(b_A)]),
          all.equal(resid(var_A)[, "cpi"], resid(var_B)[, "cpi"]))

E       <- resid(var_A)
Sigma   <- summary(var_A)$covres           # stima (corretta per i g.d.l.) usata da irf() e fevd()
cor_res <- cor(E)
sd_res  <- sqrt(diag(Sigma))
print(round(cor_res, 3))
print(round(sd_res, 3))

# fattore di Cholesky: colonna j = risposte all'impatto allo shock j
P_A <- t(chol(Sigma[ordine_A, ordine_A]))
P_B <- t(chol(Sigma[ordine_B, ordine_B]))
print(round(P_A, 3))
print(round(P_B, 3))


# -----------------------------------------------------------------------------
# 2. IRF ortogonalizzate con bande bootstrap al 95% (tutte e nove per ordine)
# -----------------------------------------------------------------------------
irf_A <- irf(var_A, n.ahead = H, ortho = TRUE, boot = TRUE, ci = 0.95, runs = B, seed = 2026)
irf_B <- irf(var_B, n.ahead = H, ortho = TRUE, boot = TRUE, ci = 0.95, runs = B, seed = 2026)
stopifnot(all.equal(irf_A$irf$prod[1, ordine_A], P_A[, "prod"]),   # all'impatto: colonne di P
          all.equal(irf_B$irf$cpi[1, ordine_B], P_B[, "cpi"]))

# tutte le IRF con plot() di vars (non incluse nel report)
pdf(file.path(FIG, "irf_tutte_ordineA.pdf"), width = 7, height = 7)
plot(irf_A)
dev.off()
pdf(file.path(FIG, "irf_tutte_ordineB.pdf"), width = 7, height = 7)
plot(irf_B)
dev.off()


# -----------------------------------------------------------------------------
# 3. Tre coppie impulso -> risposta
# -----------------------------------------------------------------------------
coppie <- list(c("prod", "comp"), c("comp", "cpi"), c("cpi", "comp"))
h <- 0:H

# risposta, banda e sintesi di una coppia in un dato ordine
estrai <- function(ir, imp, risp) {
  y  <- ir$irf[[imp]][, risp]
  lo <- ir$Lower[[imp]][, risp]
  up <- ir$Upper[[imp]][, risp]
  h_max <- which.max(abs(y)) - 1
  # primo orizzonte dopo il picco da cui |risposta| < 10% del picco
  piccola <- which(abs(y) < 0.1 * abs(y[h_max + 1]) & h > h_max)
  sign <- h[lo > 0 | up < 0]                # orizzonti in cui la banda esclude lo zero
  list(y = y, lo = lo, up = up,
       impatto = y[1], h_max = h_max, max = y[h_max + 1],
       h_piccola = if (length(piccola)) h[min(piccola)] else NA,
       sign = sign, cumulata = sum(y))      # somma 0..H = effetto sul log-livello dopo H trimestri
}
risultati <- list()
for (cp in coppie) for (o in c("A", "B")) {
  ir <- if (o == "A") irf_A else irf_B
  risultati[[paste(cp[1], cp[2], o, sep = "_")]] <- estrai(ir, cp[1], cp[2])
}

# risposte cumulate (somma da 0 a H): effetto sul log-livello (x 100) dopo H trimestri
# righe = variabile che risponde, colonne = shock; "reale" = comp - cpi
cumulate <- function(ir) {
  m <- sapply(ordine_A, function(s) colSums(ir$irf[[s]])[ordine_A])
  rbind(m, reale = m["comp", ] - m["cpi", ])
}
cum_A <- cumulate(irf_A)
cum_B <- cumulate(irf_B)
print(round(cum_A, 2))
print(round(cum_B, 2))

sintesi <- do.call(rbind, lapply(names(risultati), function(nm) {
  r <- risultati[[nm]]
  data.frame(coppia = sub("_[AB]$", "", nm), ordine = sub("^.*_", "", nm),
             impatto = r$impatto, h_max = r$h_max, max = r$max, h_piccola = r$h_piccola,
             sign = paste(r$sign, collapse = ","), cumulata = r$cumulata)
}))
print(sintesi, digits = 3)

# prod -> comp, ordine A: da h = 2 la risposta resta quasi nulla (citato nel report, sez. 2-3)
cat("prod -> comp (ordine A): max |risposta| per h >= 2 =",
    round(max(abs(risultati[["prod_comp_A"]]$y[h >= 2])), 3), "\n")

# figura: tre coppie (colonne) nei due ordini (righe), stessa scala per colonna
titolo_ordine <- trad(c(A = "Ordine A: prod, comp, cpi", B = "Ordine B: cpi, comp, prod"))
pdf(file.path(FIG, "fig1_irf_coppie.pdf"), width = 7.5, height = 5)
par(mfrow = c(2, 3), mar = c(3.2, 3.2, 2, 0.6), oma = c(0, 1.6, 0, 0), las = 1,
    cex.main = 1.1, cex.axis = 0.9, cex.lab = 0.9, mgp = c(2, 0.5, 0))
for (o in c("A", "B")) for (cp in coppie) {
  r <- risultati[[paste(cp[1], cp[2], o, sep = "_")]]
  y_lim <- range(sapply(c("A", "B"), function(oo)
    unlist(risultati[[paste(cp[1], cp[2], oo, sep = "_")]][c("lo", "up")])))
  plot(h, r$y, type = "n", ylim = y_lim, xaxt = "n", xlab = trad("trimestri dopo lo shock"),
       ylab = if (cp[1] == coppie[[1]][1]) trad("punti %") else "",
       main = bquote(.(trad("shock ")) * .(cp[1]) %->% .(trad("risposta ")) * .(cp[2])))
  axis(1, at = h)
  abline(h = 0, col = "grey50")
  polygon(c(h, rev(h)), c(r$lo, rev(r$up)), col = adjustcolor(col[cp[1]], 0.25), border = NA)
  lines(h, r$y, lwd = 2.2, col = col[cp[1]], type = "o", pch = 16, cex = 0.8)
}
mtext(titolo_ordine, side = 2, outer = TRUE, at = c(0.75, 0.25), line = 0.2, las = 0,
      font = 2, cex = 0.85)
dev.off()


# -----------------------------------------------------------------------------
# 4-5. FEVD a 1 e 8 trimestri nei due ordini
# -----------------------------------------------------------------------------
fevd_A <- fevd(var_A, n.ahead = H)
fevd_B <- fevd(var_B, n.ahead = H)

# quote in % con le colonne sempre nell'ordine (prod, comp, cpi), qualunque sia l'ordine Cholesky
quota <- function(fe, v, orizzonte) 100 * fe[[v]][orizzonte, ordine_A]
for (fe in list(fevd_A, fevd_B)) for (v in ordine_A)
  stopifnot(abs(rowSums(fe[[v]]) - 1) < 1e-10)

tab_fevd <- do.call(rbind, lapply(ordine_A, function(v) do.call(rbind, lapply(c(1, H), function(oz)
  data.frame(variabile = v, h = oz, t(quota(fevd_A, v, oz)), t(quota(fevd_B, v, oz)),
             check.names = FALSE)))))
names(tab_fevd)[3:8] <- paste0(rep(c("A_", "B_"), each = 3), ordine_A)
print(tab_fevd, digits = 3)

# figura: FEVD a barre impilate (righe = ordini, colonne = variabili);
# ogni shock ha lo stesso colore nei due ordini
pdf(file.path(FIG, "fig2_fevd.pdf"), width = 7.5, height = 4.4)
par(mfrow = c(2, 3), mar = c(3.2, 3.2, 2, 0.6), oma = c(2, 1.6, 0, 0), las = 1,
    cex.main = 1.1, cex.axis = 0.9, cex.lab = 0.9, mgp = c(2, 0.5, 0))
for (o in c("A", "B")) for (v in ordine_A) {
  fe <- if (o == "A") fevd_A else fevd_B
  barplot(t(100 * fe[[v]][, ordine_A]), names.arg = 1:H, col = col[ordine_A], border = NA,
          ylim = c(0, 100), xlab = trad("orizzonte (trimestri)"), ylab = if (v == ordine_A[1]) "%" else "",
          main = paste(trad("FEVD di"), v))
}
mtext(titolo_ordine, side = 2, outer = TRUE, at = c(0.75, 0.25), line = 0.2, las = 0,
      font = 2, cex = 0.85)
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend("bottom", paste(trad("shock "), ordine_A, sep = ""), fill = col[ordine_A], border = NA, horiz = TRUE,
       bty = "n", cex = 0.95)
dev.off()


# -----------------------------------------------------------------------------
# 6. Tabelle LaTeX, numeri citati nel report e salvataggio
# -----------------------------------------------------------------------------
scrivi(c("\\begin{tabular}{lrrrr}", "\\toprule",
         " & \\multicolumn{3}{c}{Correlazioni} & Dev. std. \\\\", "\\cmidrule(lr){2-4}",
         paste0(" & ", paste(nome_tex[ordine_A], collapse = " & "), " & (punti \\%) \\\\"), "\\midrule",
         sapply(ordine_A, function(v) sprintf("%s & %s & %s \\\\", nome_tex[v],
                paste(fmt(cor_res[v, ordine_A], 2), collapse = " & "), fmt(sd_res[v], 2))),
         "\\bottomrule", "\\end{tabular}"), "tab1_correlazioni.tex")

# 1,2,4,5,6 -> "1--2, 4--6"
intervalli <- function(x) {
  gruppi <- split(x, cumsum(c(1, diff(x) != 1)))
  paste(sapply(gruppi, function(g) if (length(g) > 1) paste0(g[1], "--", tail(g, 1)) else g), collapse = ", ")
}
riga_sintesi <- function(cp, o) {
  r <- risultati[[paste(cp[1], cp[2], o, sep = "_")]]
  sprintf("\\quad %s & %s & %s ($h=%d$) & %s & %s & %s \\\\",
          titolo_ordine[o], fmt(r$impatto, 2), fmt(r$max, 2), r$h_max,
          ifelse(is.na(r$h_piccola), paste0("oltre $h=", H, "$"), paste0("$h=", r$h_piccola, "$")),
          if (length(r$sign)) intervalli(r$sign) else "nessuno", fmt(r$cumulata, 2))
}
scrivi(c("\\begin{tabular}{lrrccr}", "\\toprule",
         " & \\multicolumn{2}{c}{Risposta (punti \\%)} & Sotto il 10\\% & Banda senza & Effetto sul livello \\\\",
         "\\cmidrule(lr){2-3}",
         " & all'impatto & massima & del massimo da & lo zero a $h=$ & dopo 8 trim. (\\%) \\\\",
         "\\midrule",
         unlist(lapply(seq_along(coppie), function(i) c(
           sprintf("\\multicolumn{6}{l}{\\textbf{Shock %s $\\to$ risposta %s}} \\\\", coppie[[i]][1], coppie[[i]][2]),
           riga_sintesi(coppie[[i]], "A"), riga_sintesi(coppie[[i]], "B"),
           if (i < length(coppie)) "\\addlinespace"))),
         "\\bottomrule", "\\end{tabular}"), "tab2_sintesi_irf.tex")

righe_fevd <- unlist(lapply(ordine_A, function(v) {
  sub_tab <- tab_fevd[tab_fevd$variabile == v, ]
  c(sprintf("%s & %d & %s & %s \\\\", c(nome_tex[v], ""), sub_tab$h,
            apply(sub_tab[, paste0("A_", ordine_A)], 1, function(x) paste(fmt(x, 1), collapse = " & ")),
            apply(sub_tab[, paste0("B_", ordine_A)], 1, function(x) paste(fmt(x, 1), collapse = " & "))),
    if (v != tail(ordine_A, 1)) "\\addlinespace")
}))
scrivi(c("\\begin{tabular}{lcrrrrrr}", "\\toprule",
         " & & \\multicolumn{3}{c}{Ordine A (prod, comp, cpi)} & \\multicolumn{3}{c}{Ordine B (cpi, comp, prod)} \\\\",
         "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
         paste0("Variabile & $h$ & ", paste(rep(paste("shock", nome_tex[ordine_A]), 2), collapse = " & "), " \\\\"),
         "\\midrule", righe_fevd, "\\bottomrule", "\\end{tabular}"), "tab3_fevd.tex")

macro <- function(nome, valore) sprintf("\\newcommand{\\%s}{%s}", nome, valore)
# \fevdA... = quota (%) nell'ordine A; es. \fevdAcompcpiOtto = comp, shock cpi, h = 8
macro_fevd <- unlist(lapply(c("A", "B"), function(o) lapply(ordine_A, function(v) lapply(ordine_A, function(s)
  c(macro(paste0("fevd", o, v, s, "Uno"),  fmt(tab_fevd[tab_fevd$variabile == v & tab_fevd$h == 1, paste0(o, "_", s)], 1)),
    macro(paste0("fevd", o, v, s, "Otto"), fmt(tab_fevd[tab_fevd$variabile == v & tab_fevd$h == H, paste0(o, "_", s)], 1)))))))
# \cumAcompcpi = risposta cumulata di comp allo shock cpi, ordine A; \shockAprod = dev. std. dello shock prod
macro_cum <- unlist(lapply(c("A", "B"), function(o) {
  cm <- if (o == "A") cum_A else cum_B
  P  <- if (o == "A") P_A else P_B
  c(outer(rownames(cm), colnames(cm), function(v, s) macro(paste0("cum", o, v, s), fmt(cm[cbind(v, s)], 2))),
    sapply(ordine_A, function(s) macro(paste0("shock", o, s), fmt(P[s, s], 2))))
}))
scrivi(c(
  macro("pVar", p), macro("Teff", var_A$obs), macro("Horiz", H), macro("nBoot", B),
  macro("corCompCpi", fmt(cor_res["comp", "cpi"], 2)), macro("corCompProd", fmt(cor_res["comp", "prod"], 2)),
  macro("corCpiProd", fmt(cor_res["cpi", "prod"], 2)),
  macro("sdComp", fmt(sd_res["comp"], 2)), macro("sdCpi", fmt(sd_res["cpi"], 2)), macro("sdProd", fmt(sd_res["prod"], 2)),
  macro_fevd, macro_cum
), "numeri.tex")

saveRDS(list(ordine_A = ordine_A, ordine_B = ordine_B, var_A = var_A, var_B = var_B,
             Sigma = Sigma, P_A = P_A, P_B = P_B, irf_A = irf_A, irf_B = irf_B,
             fevd_A = fevd_A, fevd_B = fevd_B, cumulate_A = cum_A, cumulate_B = cum_B, sintesi_irf = sintesi, fevd = tab_fevd),
        "oggetti/lab3_risultati.rds")

cat("\nFatto. Figure in", FIG, ", tabelle in lab3/tabelle, oggetti in oggetti/.\n")
