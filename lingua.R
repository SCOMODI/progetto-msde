# =============================================================================
#  Lingua delle figure (italiano di default, inglese con LAB_LANG=en)
#  Uso, dalla cartella principale:   LAB_LANG=en Rscript lab1/lab1_VAR.R
#  Le figure in inglese vanno in labN/figure_en/, quelle in italiano in labN/figure/
#  Language of the figures (Italian by default, English with LAB_LANG=en).
# =============================================================================
LINGUA <- Sys.getenv("LAB_LANG", "it")
if (!LINGUA %in% c("it", "en")) stop("LAB_LANG deve essere 'it' o 'en' / must be 'it' or 'en'")

cartella_fig <- function(lab) file.path(lab, if (LINGUA == "en") "figure_en" else "figure")

# dizionario italiano -> inglese delle etichette dei grafici
diz <- c(
  # Lab. 1
  "Compenso orario" = "Hourly compensation",
  "Produttivita' oraria" = "Hourly productivity",
  "Compenso" = "Compensation",
  "Produttivita'" = "Productivity",
  "log (indice 2017 = 100)" = "log (index 2017 = 100)",
  "(a) Log-livelli" = "(a) Log-levels",
  "log (indice)" = "log (index)",
  "(b) Compenso reale e produttivita'" = "(b) Real compensation and productivity",
  "log compenso reale (x1 - x2)" = "log real compensation (x1 - x2)",
  "log produttivita' (x3)" = "log productivity (x3)",
  "100 x diff. log" = "100 x log diff.",
  ": diff." = ": diff.",
  "- ACF log-livelli" = "- ACF log-levels",
  "- PACF log-livelli" = "- PACF log-levels",
  "- ACF differenze" = "- ACF differences",
  "- PACF differenze" = "- PACF differences",
  "Grezza" = "Raw",
  "Sbiancata" = "Prewhitened",
  "lag k (trimestri)" = "lag k (quarters)",
  ": residui std., VAR(" = ": std. residuals, VAR(",
  # Lab. 2
  "ACF residui " = "Residual ACF ",
  "ACF residui al quadrato " = "ACF of squared residuals ",
  "Residui standardizzati " = "Standardized residuals ",
  "QQ-plot " = "QQ-plot ",
  "quantili N(0,1)" = "N(0,1) quantiles",
  # Lab. 3
  "trimestri dopo lo shock" = "quarters after the shock",
  "punti %" = "% points",
  "shock " = "shock ",
  "risposta " = "response ",
  "Ordine A: prod, comp, cpi" = "Ordering A: prod, comp, cpi",
  "Ordine B: cpi, comp, prod" = "Ordering B: cpi, comp, prod",
  "orizzonte (trimestri)" = "horizon (quarters)",
  "FEVD di" = "FEVD of",
  # Lab. 4
  "Produttivit\u00e0" = "Productivity",
  "Variazione dall'origine" = "Change from the origin",
  "Osservato" = "Observed",
  "2020Q2 e 2020Q3" = "2020Q2 and 2020Q3",
  # Lab. 5
  "100 \u00d7 residuo" = "100 \u00d7 residual",
  "ACF dei residui," = "ACF of the residuals,",
  "ritardo (trimestri)" = "lag (quarters)",
  # Lab. 6
  "termine di correzione (punti log.)" = "error correction term (log points)"
)

# traduce un vettore di stringhe (i nomi restano); le stringhe non nel dizionario restano uguali
trad <- function(x) {
  if (LINGUA != "en") return(x)
  i <- match(x, names(diz))
  y <- ifelse(is.na(i), x, unname(diz[i]))
  names(y) <- names(x)
  y
}
