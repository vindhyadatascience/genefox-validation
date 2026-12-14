# R reference for real-dataset NCBI GEO GSE10810 correlation scan (RNABrowser-dq78.4):
#   GeneCorrelation.geoComputation + Statistics.pearson / pearsonTest / spearmanTest / adjust(BH)
# Pinned by FoxKit/Tests/FoxCoreTests/RealDatasetEndToEndRAgreementTests.swift.
#
# Dataset: NCBI GEO GSE10810 (Breast cancer tumor n=31 and control n=27, total n=58),
#   Pedraza et al. PMID 20029976; Platform GPL570 (Affymetrix HG-U133 Plus 2.0 Array);
#   !Series_last_update_date: Mar 25 2019; Last-Modified: Sun, 04 Oct 2026 17:17:11 GMT;
#   GSE10810_series_matrix.txt.gz sha256:
#   c9cd45151a606b921e4743604cb60a5338ff1274c07f140d387293f2500c869d.
# Fixture: Scripts/r-reference/data/gse10810_gpl570_breast_slice.tsv
#
# R calls:
#   cor.test(anchor, y, method = "pearson") + p.adjust(p, method = "BH")
#   cor.test(anchor, y, method = "spearman") + p.adjust(p, method = "BH")  # R default AS 89 (untied n=58)
#
# Run (from the repo root):
#   Rscript Scripts/r-reference/real_geo_correlation_scan.R
source("Scripts/r-reference/_common.R")
set_meta(
  method = "real_geo_correlation_scan",
  r_call = "stats::cor.test(pearson & spearman default AS 89) + stats::p.adjust('BH') on NCBI GEO GSE10810 (GPL570, n=58)"
)

T <- "FoxKit/Tests/FoxCoreTests/RealDatasetEndToEndRAgreementTests.swift"
df <- read.delim("Scripts/r-reference/data/gse10810_gpl570_breast_slice.tsv",
                 comment.char = "#", stringsAsFactors = FALSE, check.names = FALSE)
anchor <- as.numeric(df[df$probe_id == "205225_at", -(1:2)])
targets <- df[df$probe_id != "205225_at", ]

section("Real NCBI GEO GSE10810 (GPL570, n=58) correlation scan vs 205225_at (ESR1)")
show("n_samples", length(anchor))
show("n_targets", nrow(targets))

pp <- numeric(nrow(targets))
sp <- numeric(nrow(targets))
fits <- vector("list", nrow(targets))
for (i in seq_len(nrow(targets))) {
  y <- as.numeric(targets[i, -(1:2)])
  cp <- cor.test(anchor, y, method = "pearson")
  cs <- cor.test(anchor, y, method = "spearman")
  pp[i] <- cp$p.value
  sp[i] <- cs$p.value
  fits[[i]] <- list(
    probe = targets$probe_id[i], sym = targets$gene_symbol[i],
    r = unname(cp$estimate), t = unname(cp$statistic), p = cp$p.value,
    ciLo = cp$conf.int[1], ciHi = cp$conf.int[2],
    rho = unname(cs$estimate), sp = cs$p.value
  )
}
pq <- p.adjust(pp, method = "BH")
sq <- p.adjust(sp, method = "BH")

# Check |r| rank order matches Swift GeneCorrelation.geoComputation
ord <- order(abs(vapply(fits, function(f) f$r, numeric(1))), decreasing = TRUE)
ranked_syms <- paste(vapply(fits[ord], function(f) f$sym, character(1)), collapse = ",")
check_text(paste0(T, ":325"), "|r| descending symbol rank", ranked_syms,
           "GATA3,FOXA1,BCL2,EGFR,TP53,ERBB2,AURKA,KRT5,UBE2C,TOP2A")

pinned <- list(
  "209604_s_at" = c(346, "0.843060666363211",   "11.7305161952417",   "1.02955881379822e-16", "1.02955881379822e-15", "0.74755081558169",   "0.904412477285353",  "0.861146144144698",  "0.0",                 "0.0"),
  "204667_at"   = c(347, "0.75876417698954",    "8.71718226307285",   "5.1835238916174e-12",  "2.5917619458087e-11",  "0.622461973707839",  "0.850394827484704",  "0.83020086745209",   "0.0",                 "0.0"),
  "203685_at"   = c(348, "0.552298943169607",   "4.9577712537334",    "6.96668107979697e-06", "2.32222702659899e-05", "0.342923417079646",  "0.709394931686621",  "0.41308560706266",   "0.00138858364349353", "0.00231430607248922"),
  "216836_s_at" = c(349, "0.421011200633391",   "3.47339225694746",   "0.000998544057520155", "0.00166424009586692",  "0.182568963309956",  "0.612680753173099",  "0.466732289519825",  "0.000260060542576292","0.00065015135644073"),
  "201291_s_at" = c(350, "-0.027637329765704",  "-0.206897869803523", "0.836840092503337",    "0.836840092503337",    "-0.283906408789138", "0.232316863552695",  "0.157833215417269",  "0.236011951040159",   "0.33715993005737"),
  "201746_at"   = c(351, "0.470764230695704",   "3.99301872255474",   "0.000191969627962057", "0.000383939255924115", "0.241880223010752",  "0.650019916195857",  "0.416100156879633",  "0.00127225098989434", "0.00231430607248922"),
  "201983_s_at" = c(352, "-0.48995475806734",   "-4.20590154434375",  "9.47236133070859e-05", "0.000236809033267715", "-0.664194557161539", "-0.265223932162916", "-0.558829862499616", "7.5234155282951e-06", "2.50780517609837e-05"),
  "201820_at"   = c(353, "-0.0963405895703189", "-0.724316166869271", "0.471887013619847",    "0.589858767024809",    "-0.346025733033491", "0.166088184687659",  "-0.128241410071057", "0.336430299042538",   "0.420537873803173"),
  "202954_at"   = c(354, "-0.0484577980138569", "-0.363051457417444", "0.717933270121358",    "0.797703633468175",    "-0.302961571203047", "0.212497692433857",  "0.116613860777016",  "0.382338942208828",   "0.424821046898697"),
  "208079_s_at" = c(355, "-0.173498958425779",  "-1.31834121208338",  "0.192756334701597",    "0.275366192430852",    "-0.413274241639067", "0.0887751921656682", "0.0882524839275278", "0.509029631835759",   "0.509029631835759")
)

for (i in seq_along(fits)) {
  f <- fits[[i]]
  p <- pinned[[f$probe]]
  loc <- paste0(T, ":", p[1])
  lbl <- paste0(f$sym, " (", f$probe, ")")
  check(loc, paste(lbl, "Pearson r"), f$r, p[2], 1e-12)
  check(loc, paste(lbl, "Pearson t"), f$t, p[3], 1e-11)
  check(loc, paste(lbl, "Pearson p"), f$p, p[4], 1e-12)
  check(loc, paste(lbl, "Pearson BH q"), pq[i], p[5], 1e-12)
  check(loc, paste(lbl, "Pearson 95% CI lo"), f$ciLo, p[6], 1e-12)
  check(loc, paste(lbl, "Pearson 95% CI hi"), f$ciHi, p[7], 1e-12)
  check(loc, paste(lbl, "Spearman rho"), f$rho, p[8], 1e-12)
  check(loc, paste(lbl, "Spearman p"), f$sp, p[9], 1e-12)
  check(loc, paste(lbl, "Spearman BH q"), sq[i], p[10], 1e-12)
}

report()
