# =====================================================================
# run_all.R -- spustí celou analýzu PXD054453 od začátku do konce
# Pořadí: 01 (načtení, filtr, QC) -> 02 (předzpracování, limma) -> 03 (grafy, funkční analýza)
# Spouští se z kořenové složky projektu (data_dir/onvansertib.parquet, data_dir/vzorky.tsv, data_dir/onvansertib.stats.tsv).
# Celý výstup konzole (počty proteinů, tabulky QC, případné chyby) se zároveň ukládá do out_dir/run_log.txt.
# V Quarto reportu stačí zavolat source("run_all.R").
# =====================================================================
set.seed(2026)
dir.create("out_dir", showWarnings = FALSE)
sink("out_dir/run_log.txt", split = TRUE)      # split = TRUE: výstup jde do konzole i do souboru
tryCatch({
  for (s in c("01_priprava_dat_QC.R", "02_predzpracovani_limma.R", "03_grafy_funkcni_analyza.R")) {
    cat("\n\n########## ", s, " ##########\n")
    source(s, echo = FALSE, encoding = "UTF-8")
  }
  cat("\nCelá analýza doběhla. Výstupy jsou ve složce out_dir/.\n")
}, error = function(e) {
  cat("\n!!! CHYBA:", conditionMessage(e), "\n")  # chyba se zapíše do logu
  stop(e)
}, finally = sink())                              # sink se zavře vždy, i po chybě
