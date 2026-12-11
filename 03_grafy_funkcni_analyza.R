# =====================================================================
# 03_grafy_funkcni_analyza.R  --  PXD054453 (onvansertib, HCT116 sféroidy)
# ZADÁNÍ krok 5 (vizualizace) a krok 6 (funkční analýza)
#
# Vstup : out_dir/vysledky_DE.rds   (vytvoří 02_predzpracovani_limma.R)
# Výstup: out_dir/volcano_<kontrast>.png, out_dir/heatmapa.png,
#         out_dir/obohaceni_ORA.tsv, out_dir/obohaceni_GSEA.tsv, out_dir/obohaceni_<kontrast>.png,
#         out_dir/seznamy_STRING/*.txt  (seznamy genů pro STRING / g:Profiler na webu)
# Balíčky: dplyr, tidyr, tibble, ggplot2, ggrepel, pheatmap, clusterProfiler, org.Hs.eg.db
# (clusterProfiler a org.Hs.eg.db se při prvním spuštění doinstalují automaticky z Bioconductoru)
#
# Spouštění v Positronu: buňky "# %%" jedna po druhé shora dolů (Cmd+Enter)
# Nejdřív musí proběhnout skripty 01 a 02 (vytvoří out_dir/vysledky_DE.rds).
#
# Funkční analýza běží LOKÁLNĚ (anotace GO z org.Hs.eg.db), takže je reprodukovatelná
# =====================================================================

# %%
# nainstalované balíčky se přeskočí
pkgs <- c("dplyr", "tidyr", "tibble", "ggplot2", "ggrepel", "pheatmap", "BiocManager")
miss <- setdiff(pkgs, rownames(installed.packages()))
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
bioc <- setdiff(c("clusterProfiler", "org.Hs.eg.db"), rownames(installed.packages()))
if (length(bioc)) BiocManager::install(bioc, update = FALSE, ask = FALSE)   # větší stažení, jen poprvé
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(ggplot2); library(ggrepel)
  library(pheatmap)
})
set.seed(2026)
out_dir <- "out_dir"
dir.create(file.path(out_dir, "seznamy_STRING"), showWarnings = FALSE, recursive = TRUE)

# %%
## PARAMETRY
TOP_POPISKY  <- 12     # kolik nejvýznamnějších proteinů popsat ve volcano plotu
HEATMAP_MAX  <- 300    # max. počet proteinů v heatmapě (při větším počtu se vezmou nejlepší podle F-testu)
ONTOLOGIE    <- c("BP", "CC", "MF")   # databáze GO: proces, komponenta, funkce
ORA_FDR      <- 0.05   # práh upravené p-hodnoty pro obohacené termíny
MIN_GS       <- 10     # velikost sady genů: min a max (příliš malé/obecné termíny se nezkoumají)
MAX_GS       <- 500
SPUSTIT_GSEA <- TRUE   # GSEA = doplněk k ORA (celý seřazený seznam, bez prahu)

# Čitelné názvy kontrastů a barvy (paleta Okabe-Ito, bezpečná pro barvoslepé)
nazev_k <- c(d12_vs_0 = "12 h vs. 0 h", d72_vs_0 = "72 h vs. 0 h", d72_vs_12 = "72 h vs. 12 h")
barvy_vyznam <- c(up = "#D55E00", down = "#0072B2", ne = "grey75")
barvy_cas    <- c("0 h" = "#0072B2", "12 h" = "#E69F00", "72 h" = "#009E73")
th <- theme_classic(base_size = 9)

# %%
## Načtení výsledků skriptu 02
if (!file.exists(file.path(out_dir, "vysledky_DE.rds")))
  stop("Chybí out_dir/vysledky_DE.rds. Nejdřív spusť 01_priprava_dat_QC.R a 02_predzpracovani_limma.R (v kořenové složce projektu).")
obj <- readRDS(file.path(out_dir, "vysledky_DE.rds"))
res <- obj$res; prm <- obj$params
kontrasty <- sub("_vyznam$", "", grep("_vyznam$", names(res), value = TRUE))
cat("Kontrasty:", paste(kontrasty, collapse = ", "), "| testováno", nrow(res), "proteinových skupin\n")

# %%
##  Volcano plot pro každý kontrast
# x = log2 fold change, y = -log10 upravené p-hodnoty; čáry = zvolené prahy.
for (k in kontrasty) {
  d <- data.frame(Gene = res$Gene, x = res[[paste0(k, "_log2FC")]],
                  padj = res[[paste0(k, "_adj_p")]], trida = res[[paste0(k, "_vyznam")]])
  d <- d[!is.na(d$x) & !is.na(d$padj), ]
  d$y <- -log10(d$padj)
  n_up <- sum(d$trida == "up"); n_dn <- sum(d$trida == "down")
  lab <- d %>% filter(trida != "ne", !is.na(Gene), Gene != "") %>% arrange(padj) %>% head(TOP_POPISKY)
  p <- ggplot(d, aes(x, y, colour = trida)) +
    geom_point(size = 0.7, alpha = 0.7) +
    geom_vline(xintercept = c(-prm$LOGFC_CUTOFF, prm$LOGFC_CUTOFF), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_hline(yintercept = -log10(prm$FDR_DE), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_text_repel(data = lab, aes(label = Gene), size = 2.4, max.overlaps = Inf,
                    show.legend = FALSE, segment.size = 0.2) +
    scale_colour_manual(values = barvy_vyznam, breaks = c("up", "down"),
                        labels = c(paste0("zvýšeno (", n_up, ")"), paste0("sníženo (", n_dn, ")")), name = NULL) +
    labs(x = "log2 fold change", y = expression(-log[10]~"upravená p-hodnota (BH)"),
         title = paste0("Volcano plot: ", nazev_k[k]),
         subtitle = paste0("práh: adj. p < ", prm$FDR_DE, " a |log2FC| ≥ ", prm$LOGFC_CUTOFF)) + th
  ggsave(file.path(out_dir, paste0("volcano_", k, ".png")), p, width = 5.2, height = 4.2, dpi = 300)
}

# %%
## Heatmapa významně změněných proteinů 
# Heatmapa používá matici s imputací POUZE pro zobrazení (shlukování neumí NA).
# Řádek = protein, z-skóre po řádcích (porovnáváme profily, ne absolutní intenzity).
sig_any <- res$Protein.Group[Reduce(`|`, lapply(kontrasty, function(k) res[[paste0(k, "_vyznam")]] != "ne"))]
if (length(sig_any) > HEATMAP_MAX) {
  poradi <- res %>% filter(Protein.Group %in% sig_any) %>% arrange(F_adj_p) %>% head(HEATMAP_MAX)
  sig_h <- poradi$Protein.Group
} else sig_h <- sig_any
H <- obj$M_imp[sig_h, , drop = FALSE]
H <- t(scale(t(H)))                                   # z-skóre po řádcích
ann_col <- data.frame(Čas = obj$smp$skupina, row.names = obj$smp$short)
colnames(H) <- obj$smp$short
pheatmap(H, annotation_col = ann_col, annotation_colors = list(Čas = barvy_cas),
         cluster_cols = FALSE, cluster_rows = TRUE, show_rownames = FALSE,
         color = colorRampPalette(c("#0072B2", "white", "#D55E00"))(100),
         breaks = seq(-2.5, 2.5, length.out = 101), fontsize = 8,
         main = paste0("Významně změněné proteiny (", nrow(H), " z ", length(sig_any), "), z-skóre"),
         filename = file.path(out_dir, "heatmapa.png"), width = 5.5, height = 6)
cat("Heatmapa:", nrow(H), "proteinů (významných celkem", length(sig_any), ")\n")

# %%
## Funkční analýza 
if (!requireNamespace("clusterProfiler", quietly = TRUE) || !requireNamespace("org.Hs.eg.db", quietly = TRUE))
  stop("Chybí clusterProfiler / org.Hs.eg.db (instalace v první buňce selhala). Zkus: BiocManager::install(c('clusterProfiler','org.Hs.eg.db'))")
suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db) })
# Rozhodnutí: (a) seznamy up a down ZVLÁŠŤ, (b) pozadí = všechny kvantifikované proteiny
# (proteomika vidí jen podmnožinu genomu), (c) GO BP/CC/MF, (d) ORA + doplňkově GSEA.
# Identifikátory: u proteinových skupin s více geny se bere PRVNÍ gen (zjednodušení, popsat v Metodách).
mapa <- bitr(unique(na.omit(res$Gene[res$Gene != ""])), fromType = "SYMBOL", toType = "ENTREZID",
             OrgDb = org.Hs.eg.db) %>% distinct(SYMBOL, .keep_all = TRUE)
res$ENTREZ <- mapa$ENTREZID[match(res$Gene, mapa$SYMBOL)]
universe <- unique(na.omit(res$ENTREZ))
cat("\nPozadí (universe):", length(universe), "genů s Entrez ID z", nrow(res), "proteinových skupin\n")

# %%
# seznamy pro STRING / g:Profiler na webu
writeLines(sort(unique(res$Gene[res$Gene != ""])), file.path(out_dir, "seznamy_STRING", "pozadi_vsechny_testovane.txt"))
for (k in kontrasty) for (smer in c("up", "down"))
  writeLines(sort(unique(res$Gene[res[[paste0(k, "_vyznam")]] == smer & res$Gene != ""])),
             file.path(out_dir, "seznamy_STRING", paste0(k, "_", smer, ".txt")))

# %%
# ORA
ora_all <- list()
for (k in kontrasty) for (smer in c("up", "down")) {
  g <- unique(na.omit(res$ENTREZ[res[[paste0(k, "_vyznam")]] == smer]))
  if (length(g) < 5) { cat("ORA přeskočeno (méně než 5 genů):", k, smer, "\n"); next }
  for (ont in ONTOLOGIE) {
    e <- tryCatch(enrichGO(gene = g, universe = universe, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                           ont = ont, pAdjustMethod = "BH", pvalueCutoff = ORA_FDR, qvalueCutoff = 1,
                           minGSSize = MIN_GS, maxGSSize = MAX_GS, readable = TRUE),
                  error = function(e) NULL)
    if (is.null(e) || nrow(as.data.frame(e)) == 0) next
    ora_all[[paste(k, smer, ont)]] <- cbind(kontrast = k, smer = smer, ontologie = ont,
                                            n_genu_v_seznamu = length(g), as.data.frame(e))
  }
}
ora <- if (length(ora_all)) bind_rows(ora_all) else data.frame()
write.table(ora, file.path(out_dir, "obohaceni_ORA.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nORA: obohacených termínů (adj. p <", ORA_FDR, ") podle kontrastu, směru a ontologie:\n")
if (nrow(ora)) print(table(ora$kontrast, paste(ora$smer, ora$ontologie)))

# %%
# dotplot: top 8 termínů GO BP na kontrast a směr
if (nrow(ora)) for (k in kontrasty) {
  d <- ora %>% filter(kontrast == k, ontologie == "BP") %>% group_by(smer) %>% arrange(p.adjust) %>% slice_head(n = 8) %>% ungroup()
  if (!nrow(d)) next
  d$pomer <- sapply(strsplit(d$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  d$Description <- factor(d$Description, levels = rev(unique(d$Description[order(d$smer, d$p.adjust)])))
  p <- ggplot(d, aes(pomer, Description, size = Count, colour = p.adjust)) + geom_point() +
    facet_wrap(~ factor(smer, levels = c("up", "down"), labels = c("zvýšené proteiny", "snížené proteiny")),
               scales = "free_y", ncol = 1) +
    scale_colour_gradient(low = "#D55E00", high = "#56B4E9", name = "adj. p") +
    labs(x = "podíl genů v termínu (GeneRatio)", y = NULL, size = "počet genů",
         title = paste0("GO biologický proces (ORA): ", nazev_k[k])) + th
  ggsave(file.path(out_dir, paste0("obohaceni_", k, ".png")), p, width = 7.2, height = 5.5, dpi = 300)
}

# %%
# GSEA 
if (SPUSTIT_GSEA) {
  gsea_all <- list()
  for (k in kontrasty) {
    r <- data.frame(ENTREZ = res$ENTREZ, t = res[[paste0(k, "_t")]]) %>% filter(!is.na(ENTREZ), !is.na(t)) %>%
      group_by(ENTREZ) %>% slice_max(abs(t), n = 1, with_ties = FALSE) %>% ungroup()
    gl <- sort(setNames(r$t, r$ENTREZ), decreasing = TRUE)
    gs <- tryCatch(gseGO(geneList = gl, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                         minGSSize = MIN_GS, maxGSSize = MAX_GS, pvalueCutoff = ORA_FDR,
                         pAdjustMethod = "BH", seed = TRUE, verbose = FALSE),
                   error = function(e) NULL)
    if (!is.null(gs) && nrow(as.data.frame(gs)) > 0)
      gsea_all[[k]] <- cbind(kontrast = k, as.data.frame(setReadable(gs, org.Hs.eg.db, "ENTREZID")))
  }
  gsea <- if (length(gsea_all)) bind_rows(gsea_all) else data.frame()
  write.table(gsea, file.path(out_dir, "obohaceni_GSEA.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  cat("\nGSEA (GO BP): významných sad (adj. p <", ORA_FDR, ") na kontrast; NES > 0 = zvýšeno:\n")
  if (nrow(gsea)) print(table(gsea$kontrast, ifelse(gsea$NES > 0, "NES>0", "NES<0")))
}

# %%
cat("\nHotovo. Výstupy v:", out_dir, "\n")
sessionInfo()
