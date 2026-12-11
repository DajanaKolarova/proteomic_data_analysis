# =====================================================================
# 02_predzpracovani_limma.R  --  PXD054453 (onvansertib, HCT116 sféroidy)
# ZADÁNÍ krok 3 (předzpracování) a krok 4 (diferenciální analýza)
#
# Vstup : out_dir/matice_log2.rds   (vytvoří 01_priprava_dat_QC.R)
# Výstup: out_dir/vysledky_diferencialni_analyza.tsv   <- TSV k odevzdání (všechny testované proteiny)
#         out_dir/citlivostni_analyza.tsv, out_dir/proteiny_zap_vyp.tsv,
#         out_dir/qc_limma_phodnoty.png, out_dir/qc_limma_SA.png,
#         out_dir/vysledky_DE.rds (předání skriptu 03)
# Balíčky: dplyr, tidyr, tibble, ggplot2, limma
#
# =====================================================================

# %%
## Balíčky a nastavení
# Doinstaluje jen balíčky, které chybí
pkgs <- c("dplyr", "tidyr", "tibble", "ggplot2", "BiocManager")
miss <- setdiff(pkgs, rownames(installed.packages()))
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma", update = FALSE, ask = FALSE)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(ggplot2); library(limma)
})
set.seed(2026)                       # reprodukovatelnost 
out_dir <- "out_dir"              

# %%
## PARAMETRY
# KROK 2 -> 3: vyřadit odlehlý vzorek ?
ODLEHLE_VZORKY   <- character(0)    
# KROK 3: filtr platných hodnot = min. počet naměřených replikátů alespoň v JEDNÉ skupině
MIN_PLATNYCH     <- 3                # alternativy: 4 (přísnější), 2 (volnější)
# KROK 3: normalizace uvnitř matice ("none" = jen kontrola; "median" = mediánové centrování)
NORMALIZACE      <- "none"           # DIA-NN už normalizovalo (mediány 21,3-21,4)
# KROK 3: imputace v HLAVNÍ analýze? (FALSE = limma pracuje jen s naměřenými hodnotami)
IMPUTACE_HLAVNI  <- FALSE
IMP_POSUN        <- 1.8              # left-shifted normal: průměr vzorku - POSUN * SD vzorku
IMP_SIRKA        <- 0.3              #                      SD = SIRKA * SD vzorku
# KROK 4: hranice významnosti
FDR_DE           <- 0.05             # upravená p-hodnota (Benjamini-Hochberg)
LOGFC_CUTOFF     <- 0.5              # |log2FC| (0.5 = 1,41x); 0 = jen FDR, 1 = dvojnásobek
# Citlivostní analýza: vzorek, který zkusíme vyřadit pro porovnání
CITLIVOST_VZOREK <- "72Hour_B"

# %%
## Načtení
if (!file.exists(file.path(out_dir, "matice_log2.rds")))
  stop("Chybí out_dir/matice_log2.rds. Nejdřív spusť 01_priprava_dat_QC.R (a pracuj v kořenové složce projektu).")
obj <- readRDS(file.path(out_dir, "matice_log2.rds"))
L   <- obj$L; ann <- obj$ann; smp <- obj$smp
cat("Načtena matice:", nrow(L), "proteinových skupin x", ncol(L), "vzorků\n")

# názvy skupin pro design a kontrasty (syntakticky bezpečné)
smp$g <- factor(c("0 h" = "t0", "12 h" = "t12", "72 h" = "t72")[as.character(smp$skupina)],
                levels = c("t0", "t12", "t72"))

# %%
## Předzpracování
predzpracuj <- function(L, smp, vyradit = character(0), min_platnych = MIN_PLATNYCH,
                        norm = NORMALIZACE, imputovat = FALSE) {
  keep_s <- !(colnames(L) %in% vyradit)
  M <- L[, keep_s, drop = FALSE]; s <- smp[keep_s, ]
  grp <- droplevels(s$g)
  # filtr: aspoň min_platnych naměřených hodnot alespoň v jedné skupině
  n_grp <- sapply(levels(grp), function(g) rowSums(!is.na(M[, grp == g, drop = FALSE])))
  keep_p <- apply(n_grp, 1, max) >= min(min_platnych, min(table(grp)))
  M <- M[keep_p, , drop = FALSE]
  # normalizace: odečte rozdíl mediánu vzorku od průměru mediánů (zachová měřítko)
  if (norm == "median") {
    med <- apply(M, 2, median, na.rm = TRUE)
    M <- sweep(M, 2, med - mean(med), "-")
  }
  # imputace: left-shifted normal po vzorcích (předpoklad MNAR: chybí slabé proteiny)
  if (imputovat) {
    for (j in seq_len(ncol(M))) {
      na <- is.na(M[, j]); if (!any(na)) next
      mu <- mean(M[, j], na.rm = TRUE); sdv <- sd(M[, j], na.rm = TRUE)
      M[na, j] <- rnorm(sum(na), mean = mu - IMP_POSUN * sdv, sd = IMP_SIRKA * sdv)
    }
  }
  list(M = M, smp = s, grp = grp)
}

# %%
##  Funkce: limma 
# Design: jeden sloupec na skupinu (~ 0 + skupina)
# časová řada po podání léku -> 12 h vs 0 h (rané), 72 h vs 0 h (pozdní), 72 h vs 12 h.
spust_limma <- function(pp) {
  design <- model.matrix(~ 0 + pp$grp); colnames(design) <- levels(pp$grp)
  fit <- lmFit(pp$M, design)
  kontrasty <- c(d12_vs_0 = "t12 - t0", d72_vs_0 = "t72 - t0", d72_vs_12 = "t72 - t12")
  kontrasty <- kontrasty[sapply(kontrasty, function(k) all(all.vars(parse(text = k)) %in% colnames(design)))]
  cm   <- makeContrasts(contrasts = kontrasty, levels = design); colnames(cm) <- names(kontrasty)
  fit2 <- eBayes(contrasts.fit(fit, cm))
  tab  <- lapply(colnames(cm), function(k)
    topTable(fit2, coef = k, number = Inf, sort.by = "none", adjust.method = "BH"))
  names(tab) <- colnames(cm)
  list(fit2 = fit2, tab = tab, design = design)
}

# Složí široký výsledek: jeden řádek = jeden protein, sloupce pro každý kontrast
slozit_vysledek <- function(pp, lim, ann) {
  M <- pp$M; grp <- pp$grp
  res <- tibble(Protein.Group = rownames(M)) %>% left_join(ann, by = "Protein.Group")
  res$Gene <- sub(";.*", "", res$Genes)
  for (g in levels(grp)) {                      # počty naměřených hodnot a průměr ve skupině
    res[[paste0("n_", g)]]    <- rowSums(!is.na(M[, grp == g, drop = FALSE]))
    res[[paste0("mean_", g)]] <- round(rowMeans(M[, grp == g, drop = FALSE], na.rm = TRUE), 3)
  }
  for (k in names(lim$tab)) {
    t <- lim$tab[[k]]
    res[[paste0(k, "_log2FC")]] <- round(t$logFC, 4)
    res[[paste0(k, "_t")]]      <- round(t$t, 3)
    res[[paste0(k, "_p")]]      <- t$P.Value
    res[[paste0(k, "_adj_p")]]  <- t$adj.P.Val
    sig <- !is.na(t$adj.P.Val) & t$adj.P.Val < FDR_DE & abs(t$logFC) >= LOGFC_CUTOFF
    res[[paste0(k, "_vyznam")]] <- ifelse(sig, ifelse(t$logFC > 0, "up", "down"), "ne")
  }
  res$F_p     <- lim$fit2$F.p.value
  res$F_adj_p <- p.adjust(lim$fit2$F.p.value, method = "BH")
  res
}

# Množiny významných proteinů (pro citlivostní analýzu)
vyznamne <- function(res) {
  k <- sub("_vyznam$", "", grep("_vyznam$", names(res), value = TRUE))
  setNames(lapply(k, function(x) setNames(res[[paste0(x, "_vyznam")]], res$Protein.Group)), k)
}

# %%
## HLAVNÍ analýza
pp   <- predzpracuj(L, smp, vyradit = ODLEHLE_VZORKY, imputovat = IMPUTACE_HLAVNI)
lim  <- spust_limma(pp)
res  <- slozit_vysledek(pp, lim, ann)
cat("\nHLAVNÍ analýza: testováno", nrow(res), "proteinových skupin,",
    ncol(pp$M), "vzorků; vyřazené vzorky:",
    ifelse(length(ODLEHLE_VZORKY) == 0, "žádné", paste(ODLEHLE_VZORKY, collapse = ", ")), "\n")
shrn <- do.call(rbind, lapply(names(lim$tab), function(k) {
  v <- res[[paste0(k, "_vyznam")]]
  data.frame(kontrast = k, up = sum(v == "up"), down = sum(v == "down"),
             bez_adj_p = sum(!is.na(res[[paste0(k, "_adj_p")]]) & res[[paste0(k, "_adj_p")]] < FDR_DE))
}))
cat("\nPočet významných proteinů (adj. p <", FDR_DE, "a |log2FC| >=", LOGFC_CUTOFF, ") a samotné adj. p:\n")
print(shrn, row.names = FALSE)
cat("F-test (někde se mění): adj. p <", FDR_DE, ":", sum(res$F_adj_p < FDR_DE, na.rm = TRUE), "proteinů\n")


# %%
write.table(res, file.path(out_dir, "vysledky_diferencialni_analyza.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")

# %%
## Diagnostika modelu 
# a) histogramy p-hodnot (rovnoměrné + peak u nuly = zdravé), b) závislost rozptylu na signálu
ph <- do.call(rbind, lapply(names(lim$tab), function(k)
  data.frame(kontrast = k, p = res[[paste0(k, "_p")]])))
g1 <- ggplot(ph, aes(p)) + geom_histogram(bins = 30, fill = "#0072B2", colour = "white") +
  facet_wrap(~ kontrast) + labs(x = "p-hodnota (neupravená)", y = "Počet proteinů",
                                title = "Rozložení p-hodnot podle kontrastu") + theme_classic(base_size = 9)
ggsave(file.path(out_dir, "qc_limma_phodnoty.png"), g1, width = 7.2, height = 3, dpi = 300)
png(file.path(out_dir, "qc_limma_SA.png"), width = 1600, height = 1200, res = 300)
plotSA(lim$fit2, main = "Rozptyl vs. průměrná log2 intenzita (po moderaci)")
invisible(dev.off())

# %%
## Proteiny "zapnuté/vypnuté" (limma je neotestuje)
# 4/4 replikáty v jedné skupině a 0/4 v jiné: rozdíl je zřejmý, ale není co testovat.
n_cols <- grep("^n_t", names(res), value = TRUE)
gs <- sub("^n_", "", n_cols)
onoff <- do.call(rbind, lapply(gs, function(a) do.call(rbind, lapply(setdiff(gs, a), function(b) {
  max_a <- max(table(pp$grp)[a], na.rm = TRUE)
  i <- which(res[[paste0("n_", a)]] == max_a & res[[paste0("n_", b)]] == 0)
  if (length(i) == 0) return(NULL)
  data.frame(Protein.Group = res$Protein.Group[i], Gene = res$Gene[i],
             pritomny_v = a, chybi_v = b, mean_log2_pritomny = res[[paste0("mean_", a)]][i])
}))))
write.table(onoff, file.path(out_dir, "proteiny_zap_vyp.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nProteiny zapnuté/vypnuté (plně ve skupině, úplně chybí v jiné):\n")
print(table(onoff$pritomny_v, onoff$chybi_v))

# %%
## CITLIVOSTNÍ ANALÝZA 
# Stejný postup, jedna věc změněna. Porovnáváme množiny významných proteinů.
varianty <- list(
  hlavni               = list(pp = pp, res = res),
  imputace_leva_strana = NULL,
  bez_odlehleho_vzorku = NULL)
set.seed(2026)                                   # stejná imputace při každém spuštění buňky, i mimo pořadí
pp_imp <- predzpracuj(L, smp, vyradit = ODLEHLE_VZORKY, imputovat = TRUE)
varianty$imputace_leva_strana <- list(pp = pp_imp, res = slozit_vysledek(pp_imp, spust_limma(pp_imp), ann))
if (!(CITLIVOST_VZOREK %in% ODLEHLE_VZORKY) && CITLIVOST_VZOREK %in% colnames(L)) {
  pp_bez <- predzpracuj(L, smp, vyradit = c(ODLEHLE_VZORKY, CITLIVOST_VZOREK), imputovat = IMPUTACE_HLAVNI)
  varianty$bez_odlehleho_vzorku <- list(pp = pp_bez, res = slozit_vysledek(pp_bez, spust_limma(pp_bez), ann))
} else varianty$bez_odlehleho_vzorku <- NULL

ref <- vyznamne(res)
cit <- do.call(rbind, lapply(setdiff(names(varianty), "hlavni"), function(v) {
  alt <- vyznamne(varianty[[v]]$res)
  do.call(rbind, lapply(names(ref), function(k) {
    a <- ref[[k]]; b <- alt[[k]]
    sa <- names(a)[a != "ne"]; sb <- names(b)[b != "ne"]
    spolecne <- intersect(sa, sb)
    stejny_smer <- mean(a[spolecne] == b[spolecne])
    data.frame(varianta = v, kontrast = k, hlavni = length(sa), varianta_n = length(sb),
               prekryv = length(spolecne),
               jaccard = round(length(spolecne) / length(union(sa, sb)), 3),
               stejny_smer = round(ifelse(length(spolecne) > 0, stejny_smer, NA), 3))
  }))
}))
cat("\nCitlivostní analýza (kolik významných proteinů se shoduje s hlavní analýzou):\n")
print(cit, row.names = FALSE)
write.table(cit, file.path(out_dir, "citlivostni_analyza.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# %%
## Uložení pro skript
# Matice s imputací slouží POUZE pro zobrazení (heatmapa, protože shlukování neumí NA).
saveRDS(list(res = res, M = pp$M, M_imp = pp_imp$M, smp = pp$smp, grp = pp$grp,
             params = list(FDR_DE = FDR_DE, LOGFC_CUTOFF = LOGFC_CUTOFF, MIN_PLATNYCH = MIN_PLATNYCH,
                           NORMALIZACE = NORMALIZACE, IMPUTACE_HLAVNI = IMPUTACE_HLAVNI,
                           ODLEHLE_VZORKY = ODLEHLE_VZORKY)),
        file.path(out_dir, "vysledky_DE.rds"))
cat("\nHotovo. TSV a výstupy v:", out_dir, "\n")
sessionInfo()
