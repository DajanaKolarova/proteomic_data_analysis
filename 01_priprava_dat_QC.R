# =====================================================================
# 01_priprava_dat_QC.R  --  PXD054453 (onvansertib, HCT116 sféroidy, DIA-NN 2.7.0)
# Krok 1: načtení reportu, filtr FDR, matice protein x vzorek, diagnostika
#         chybějících hodnot, QC grafy.
#
# Složka projektu (relativní cesty!):
#   data/onvansertib.parquet   data/vzorky.tsv   data/onvansertib.stats.tsv
#   output/                    (vytvoří se samo)
# Spuštění: Rscript 01_priprava_dat_QC.R   (nebo řádek po řádku v RStudiu)
# Balíčky:  arrow, dplyr, tidyr, ggplot2, ggrepel
# =====================================================================

# CRAN
install.packages(c("arrow", "dplyr", "tidyr", "ggplot2", "ggrepel", "tibble",
                   "gprofiler2", "pheatmap", "BiocManager"))

# Bioconductor
BiocManager::install("limma")

suppressPackageStartupMessages({
  library(arrow); library(dplyr); library(tidyr); library(ggplot2); library(ggrepel)
})
set.seed(2026)                       # reprodukovatelnost (později se hodí u imputace)

## ---- PARAMETRY = místa, kde se rozhoduje o vyhodnocení -------------
data_dir      <- "data"
out_dir       <- "output"
FDR_CUTOFF    <- 0.01   # DIA-NN reportovalo na 5 % FDR (--qvalue 0.05), my zpřísňujeme na 1 %
MIN_PER_GROUP <- 3      # filtr chybějících hodnot (tady jen pro srovnání ve 4a; použije se až v kroku 2)
dir.create(out_dir, showWarnings = FALSE)

## ---- 1) Načtení: jen sloupce, které opravdu potřebujeme ------------
# Parquet je sloupcový formát; čteme 8 z 68 sloupců -> rychlé a málo paměti.
cols <- c("Run", "Protein.Group", "Genes", "Q.Value", "PG.Q.Value",
          "Global.PG.Q.Value", "PG.MaxLFQ")
rep <- read_parquet(file.path(data_dir, "onvansertib.parquet"), col_select = all_of(cols))
smp <- read.delim(file.path(data_dir, "vzorky.tsv"))        # Run, skupina, replikat
stopifnot(all(smp$Run %in% rep$Run))                          # názvy runů musí sedět
smp$skupina <- factor(smp$skupina, levels = c("cas_0h", "cas_12h", "cas_72h"),
                      labels = c("0 h", "12 h", "72 h"))
smp$short <- sub("_Onvan_500ng_", "_", smp$Run)               # kratší popisky do grafů

cat("Řádků v reportu:", nrow(rep), " | proteinových skupin:", n_distinct(rep$Protein.Group), "\n")
cat("Maximum Q.Value v reportu:", max(rep$Q.Value), "(0.05 = report je filtrován na 5 % FDR)\n")

## ---- 2) Filtr FDR ---------------------------------------------------
# Q.Value = FDR prekurzoru v runu; PG.Q.Value = FDR proteinové skupiny v runu;
# Global.PG.Q.Value = FDR proteinové skupiny napříč celým experimentem.
flt <- rep %>%
  filter(Q.Value <= FDR_CUTOFF, PG.Q.Value <= FDR_CUTOFF, Global.PG.Q.Value <= FDR_CUTOFF,
         PG.MaxLFQ > 0)                       # 0 = nekvantifikováno -> bereme jako chybějící
cat("Po filtru FDR", FDR_CUTOFF, ":", n_distinct(flt$Protein.Group), "proteinových skupin\n")

## ---- 3) Matice protein x vzorek ------------------------------------
# PG.MaxLFQ je stejná na všech řádcích téže skupiny v jednom runu -> stačí první.
long <- flt %>% group_by(Run, Protein.Group) %>%
  summarise(Genes = first(Genes), lfq = first(PG.MaxLFQ), .groups = "drop")
ann <- long %>% distinct(Protein.Group, Genes)
M   <- long %>% select(Protein.Group, Run, lfq) %>%
  pivot_wider(names_from = Run, values_from = lfq) %>% tibble::column_to_rownames("Protein.Group") %>%
  as.matrix()
M <- M[, smp$Run]                              # pořadí sloupců = pořadí ve vzorky.tsv
L <- log2(M); colnames(L) <- smp$short         # log2: stabilizuje rozptyl, rozdíl = log2 FC
cat("Matice:", nrow(L), "PG x", ncol(L), "vzorků | podíl NA:", round(mean(is.na(L)), 3), "\n")

## ---- 4) Diagnostika chybějících hodnot (podklad pro rozhodnutí) ----
grp <- smp$skupina
n_obs_grp <- sapply(levels(grp), function(g) rowSums(!is.na(L[, grp == g, drop = FALSE])))
n_obs_all <- rowSums(!is.na(L))

# 4a) Kolik proteinů přežije různě přísný filtr?
varianty <- data.frame(
  filtr = c("bez filtru", ">=3 ze 4 aspoň v jedné skupině", ">=4 ze 4 aspoň v jedné skupině",
            ">=9 ze 12 vzorků celkem", "kompletní (12 ze 12)"),
  proteiny = c(nrow(L),
               sum(apply(n_obs_grp, 1, max) >= 3),
               sum(apply(n_obs_grp, 1, max) >= 4),
               sum(n_obs_all >= 9),
               sum(n_obs_all == 12)))
varianty$podil_NA_zbyva <- c(mean(is.na(L)),
  mean(is.na(L[apply(n_obs_grp, 1, max) >= 3, ])),
  mean(is.na(L[apply(n_obs_grp, 1, max) >= 4, ])),
  mean(is.na(L[n_obs_all >= 9, ])),
  0)
varianty$podil_NA_zbyva <- round(varianty$podil_NA_zbyva, 4)
cat("\nVliv filtru chybějících hodnot:\n"); print(varianty, row.names = FALSE)

# 4b) Jsou chybějící hodnoty náhodné (MCAR) nebo vázané na nízkou intenzitu (MNAR)?
# Pokud proteiny s NA mají výrazně nižší intenzitu u pozorovaných hodnot -> MNAR.
mean_obs <- rowMeans(L, na.rm = TRUE)
cat("\nPrůměrná log2 intenzita podle počtu chybějících hodnot (MNAR = klesá s počtem NA):\n")
print(tapply(mean_obs, 12 - n_obs_all, function(x) round(median(x), 2)))

# 4c) Proteiny "zapnuté/vypnuté": plně přítomné v jedné skupině a úplně chybějící v jiné
onoff <- sapply(levels(grp), function(a) sapply(levels(grp), function(b)
  sum(n_obs_grp[, a] == 4 & n_obs_grp[, b] == 0)))
cat("\nPočet proteinů: 4/4 ve skupině (řádek) a 0/4 ve skupině (sloupec):\n"); print(onoff)

## ---- 5) QC grafy ---------------------------------------------------
cols_t <- c("0 h" = "#0072B2", "12 h" = "#E69F00", "72 h" = "#009E73")  # Okabe-Ito, bezpečné pro barvoslepost
th <- theme_classic(base_size = 9) + theme(plot.title = element_text(size = 9, face = "plain"))

# 5a) rozložení intenzit
lg <- as.data.frame(L) %>% tibble::rownames_to_column("pg") %>%
  pivot_longer(-pg, names_to = "vzorek", values_to = "log2lfq") %>%
  left_join(smp %>% select(short, skupina), by = c("vzorek" = "short"))
lg$vzorek <- factor(lg$vzorek, levels = smp$short)
p1 <- ggplot(lg, aes(vzorek, log2lfq, fill = skupina)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3, na.rm = TRUE) +
  scale_fill_manual(values = cols_t, name = "Čas") +
  labs(x = NULL, y = "log2 PG.MaxLFQ", title = "Rozložení intenzit mezi vzorky") + th +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_dir, "qc_distribution.png"), p1, width = 7.2, height = 3.2, dpi = 300)

# 5b) korelace (jen proteiny kvantifikované ve všech 12 vzorcích)
cc <- complete.cases(L)
C  <- cor(L[cc, ])
cd <- as.data.frame(C) %>% tibble::rownames_to_column("a") %>% pivot_longer(-a, names_to = "b", values_to = "r")
cd$a <- factor(cd$a, levels = smp$short); cd$b <- factor(cd$b, levels = rev(smp$short))
p2 <- ggplot(cd, aes(a, b, fill = r)) + geom_tile() +
  geom_text(aes(label = sprintf("%.3f", r)), size = 2.2) +
  scale_fill_gradient(low = "#FFF7BC", high = "#D95F0E", name = "Pearson r") +
  labs(x = NULL, y = NULL, title = paste0("Korelace log2 intenzit (", sum(cc), " proteinů ve všech vzorcích)")) +
  th + theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank())
ggsave(file.path(out_dir, "qc_correlation.png"), p2, width = 7.2, height = 4.6, dpi = 300)

# 5c) PCA (centrování po proteinech, bez škálování)
pc <- prcomp(t(L[cc, ]), center = TRUE, scale. = FALSE)
ve <- summary(pc)$importance[2, ] * 100
sc <- cbind(smp, as.data.frame(pc$x[, 1:3]))
p3 <- ggplot(sc, aes(PC1, PC2, colour = skupina, label = short)) +
  geom_point(size = 2.5) + geom_text_repel(size = 2.6, show.legend = FALSE) +
  scale_colour_manual(values = cols_t, name = "Čas") +
  labs(x = sprintf("PC1 (%.1f %%)", ve[1]), y = sprintf("PC2 (%.1f %%)", ve[2]),
       title = "PCA log2 intenzit proteinů") + th
ggsave(file.path(out_dir, "qc_pca.png"), p3, width = 7.2, height = 4.2, dpi = 300)

# 5d) souhrn kvality jednotlivých vzorků (kandidát na odlehlý vzorek)
prum_kor <- (rowSums(C) - 1) / (ncol(C) - 1)
kval <- data.frame(vzorek = smp$short, proteiny = colSums(!is.na(L)),
                   prumerna_korelace = round(prum_kor[smp$short], 4))
cat("\nKvalita vzorků (nejnižší hodnoty = podezřelé):\n"); print(kval, row.names = FALSE)

## ---- 6) Uložení pro další krok --------------------------------------
saveRDS(list(L = L, ann = ann, smp = smp), file.path(out_dir, "matice_log2.rds"))
cat("\nHotovo. Výstupy v:", out_dir, "\n")
sessionInfo()