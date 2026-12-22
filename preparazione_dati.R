# Terna C - Stati Uniti (BLS via FRED): compenso orario, CPI, produttivita' oraria
# Settore Nonfarm Business; serie destagionalizzate.

fred <- function(id) {
  x <- read.csv(paste0("https://fred.stlouisfed.org/graph/fredgraph.csv?id=", id))
  names(x) <- c("date", id)
  x$date <- as.Date(x$date)
  x[!is.na(suppressWarnings(as.numeric(x[[id]]))), ]
}

comp <- fred("COMPNFB")    # compenso orario nominale, trimestrale
prod <- fred("OPHNFB")     # output per ora lavorata, trimestrale
cpim <- fred("CPIAUCSL")   # CPI, mensile
cpim$CPIAUCSL <- as.numeric(cpim$CPIAUCSL)

# archivio dei dati grezzi con data di estrazione (le serie FRED possono essere riviste)
dir.create("dati_grezzi", showWarnings = FALSE)
for (s in list(comp, prod, cpim))
  write.csv(s, file.path("dati_grezzi", paste0(names(s)[2], "_", Sys.Date(), ".csv")), row.names = FALSE)

# CPI mensile -> trimestrale: media dei 3 livelli mensili, solo trimestri completi
cpim0 <- cpim                          # copia dei dati mensili originali (per i controlli)
cpim$date <- as.Date(cut(cpim$date, "quarter"))
cpi <- aggregate(CPIAUCSL ~ date, cpim, function(v) if (length(v) == 3) mean(v) else NA,
                 na.action = na.pass)
cpi <- cpi[!is.na(cpi$CPIAUCSL), ]

# periodo comune; ci si ferma al primo trimestre mancante (ott. 2025: CPI non pubblicato)
d <- merge(merge(comp, cpi), prod)
d[, -1] <- lapply(d[, -1], as.numeric)
gap <- which(diff(as.numeric(format(d$date, "%Y")) * 4 + as.numeric(format(d$date, "%m")) %/% 3) != 1)
if (length(gap)) d <- d[1:min(gap), ]
names(d) <- c("date", "comp", "cpi", "prod")

# Ribasamento a 2017 = 100 (media 2017) SOLO per leggibilita' dei grafici:
# moltiplica per una costante, quindi nei log cambia solo l'intercetta
# (differenze, test ADF/Johansen, beta e alpha del VECM restano identici).
d[, -1] <- lapply(d[, -1], function(z) 100 * z / mean(z[format(d$date, "%Y") == "2017"]))

X <- ts(log(d[, -1]), frequency = 4,
        start = c(as.numeric(format(d$date[1], "%Y")), as.numeric(format(d$date[1], "%m")) %/% 3 + 1))
cat("Periodo:", format(min(d$date)), "-", format(max(d$date)), " n =", nrow(d), "\n")

write.csv(d, "dati_USA_terna_C.csv", row.names = FALSE)   # livelli (indici 2017=100)

# =============================================================================
# GRAFICI
# =============================================================================
col <- c(comp = "#1b6ca8", cpi = "#d1495b", prod = "#2a9d8f")
lab <- c(comp = "Compenso orario", cpi = "CPI", prod = "Produttivita' oraria")
DX  <- 100 * diff(X)                                        # ~ variazioni % trimestrali

op <- par(mfrow = c(2, 1), mar = c(3, 4.5, 2.5, 1), las = 1, bty = "l")
ts.plot(X, col = col, lwd = 2, ylab = "log (indice, 2017 = 100)",
        main = "Log-livelli - USA, Nonfarm Business")
abline(v = 2017.375, lty = 3, col = "grey50")               # anno base (solo grafico)
grid(nx = NA, ny = NULL, col = "grey90")
legend("topleft", lab, col = col, lwd = 2, bty = "n")
ts.plot(DX, col = adjustcolor(col, 0.8), lwd = 1.2, ylab = "100 x differenza log",
        ylim = range(DX) + c(0, 2),                         # spazio per la legenda
        main = "Differenze logaritmiche (variazioni % trimestrali)")
abline(h = 0, col = "grey60")
grid(nx = NA, ny = NULL, col = "grey90")
legend("topright", lab, col = col, lwd = 2, bty = "n", horiz = TRUE)
par(op)

# =============================================================================
# CONTROLLO SU UN CASO: CPI nel 2020Q1 (gen-feb-mar 2020)
# =============================================================================
mesi <- cpim0$CPIAUCSL[format(cpim0$date, "%Y-%m") %in% c("2020-01", "2020-02", "2020-03")]
cat("CPI mensile gen-feb-mar 2020:", mesi, "\n")
cat("  media calcolata a mano      :", (mesi[1] + mesi[2] + mesi[3]) / 3, "\n")
cat("  valore trimestrale usato    :", cpi$CPIAUCSL[cpi$date == as.Date("2020-01-01")], "\n")

# cambio di base: 100 * valore 2020Q1 / media dei 4 trimestri 2017
q2017 <- cpi$CPIAUCSL[format(cpi$date, "%Y") == "2017"]
cat("CPI trimestrale 2017:", q2017, "\n")
cat("  2020Q1 in base 2017 a mano  :", 100 * cpi$CPIAUCSL[cpi$date == as.Date("2020-01-01")] / mean(q2017), "\n")
cat("  valore nel dataset (d$cpi)  :", d$cpi[d$date == as.Date("2020-01-01")], "\n")
