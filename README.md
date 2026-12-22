# Compenso, prezzi e produttività negli Stati Uniti: dal VAR al VECM

Progetto del corso di *Modelli statistici per dati economici*, gruppo **Scomodi** (terna C).
*(English version: [README.en.md](README.en.md))*

**Autori** (tutti allo stesso livello, ordine alfabetico): Canale Antonio, Librizzi Stefano, Menegon Nicola, Santi Riccardo.

## Di cosa si tratta

Tre serie trimestrali degli Stati Uniti per il settore *nonfarm business* (fonte FRED, 1947Q1–2025Q3): compenso orario nominale, CPI e produttività oraria. La domanda è se il compenso reale segua la produttività, nel breve e nel lungo periodo. Il lavoro procede in sei laboratori: specificazione e stima di un VAR in differenze (Lab. 1), diagnostica e causalità di Granger (Lab. 2), funzioni di risposta all'impulso e FEVD (Lab. 3), previsioni contro benchmark ARIMA (Lab. 4), radici unitarie e cointegrazione di Engle–Granger (Lab. 5), procedura di Johansen e VECM (Lab. 6).

## Cosa leggere

| File | Contenuto |
|---|---|
| [`pdf/progetto_completo_it.pdf`](pdf/progetto_completo_it.pdf) | Documento unico in italiano: introduzione, sei laboratori, conclusioni generali |
| [`pdf/project_en.pdf`](pdf/project_en.pdf) | Stessa cosa in inglese |
| [`pdf/lab1_it.pdf`](pdf/) … `lab6_it.pdf` | I singoli laboratori |

## Struttura del repository

```
progetto_completo.tex      documento unico (italiano); introduzione.tex, conclusioni.tex
en/                        versione inglese (project_en.tex, introduction.tex, conclusions.tex, labN/)
preambolo.tex              preambolo LaTeX comune
labN/                      un laboratorio: testo_labN.tex, report_labN.tex, script R, figure/, tabelle/
dati_USA_terna_C.csv       dati usati da tutti i laboratori
preparazione_dati.R        scarica le serie da FRED e costruisce il CSV
scheda_dati_C.Rmd / .pdf   scheda dati (fonti, definizioni, trattamento del CPI)
lingua.R                   dizionario italiano/inglese delle etichette delle figure
oggetti/                   oggetti R intermedi (si rigenerano eseguendo gli script, vedi sotto)
pdf/                       PDF già compilati
```

## Come riprodurre i risultati

Servono R con i pacchetti `vars`, `urca`, `forecast`, `lmtest`, `sandwich` (gli script installano quelli mancanti) e, per i PDF, una distribuzione LaTeX con `pdflatex` e il pacchetto `babel` italiano.

Gli script vanno eseguiti **dalla cartella principale del repository** e in ordine, perché ogni laboratorio legge gli oggetti salvati dai precedenti:

```
Rscript lab1/lab1_VAR.R
Rscript lab2/lab2_granger.R
Rscript lab3/lab3_irf_fevd.R
Rscript lab4/lab4_previsioni.R
Rscript lab5/lab5_cointegrazione.R
Rscript lab6/lab6_vecm.R
```

Per ricompilare i documenti, sempre dalla cartella principale:

```
pdflatex progetto_completo.tex        # (due volte) documento unico in italiano
pdflatex en/project_en.tex            # (due volte) versione inglese
pdflatex lab4/report_lab4.tex         # un singolo laboratorio
```

## Note

- I laboratori sono riportati nella forma consegnata, con le correzioni indicate dalla docente; per questo la numerazione di sezioni, tabelle e figure riparte da 1 in ciascuno.
- Nei Lab. 1–3 il test set è di 12 trimestri (training fino al 2022Q3); dal Lab. 4 è di 48 trimestri (training fino al 2013Q3). La scelta è spiegata nell'introduzione e nel Lab. 4.
- Le figure e i numeri dei report sono prodotti dagli script R (`labN/*.R`). Le figure possono uscire anche in inglese: `LAB_LANG=en Rscript labN/script.R` le scrive in `labN/figure_en/` (il file `lingua.R` contiene il dizionario delle etichette).
- Alcune tabelle dei report (Lab. 2, 3 e 4, pannello A, e 5) sono riportate nel testo in forma ridotta rispetto ai file generati in `labN/tabelle/` (che hanno qualche colonna in più, ad esempio i p-value robusti del Lab. 2); i numeri coincidono.
