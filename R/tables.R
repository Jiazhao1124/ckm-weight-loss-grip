suppressPackageStartupMessages({library(data.table); library(flextable); library(officer)})
d <- fread("derived/r_input.csv")
lv <- c("stable", "gain", "loss_pres", "loss_cat")
hdr <- c("Stable weight", "Weight gain ≥5%", "Weight loss ≥5%,\ngrip preserved", "Weight loss ≥5%,\ngrip decline")
cohorts <- c("CHARLS", "HRS", "ELSA")
FONT <- "Arial"; FS <- 8

msd <- function(x, k = 1) if (all(is.na(x))) "—" else sprintf(paste0("%.", k, "f (%.", k, "f)"), mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
miqr <- function(x, k = 1, s = 1) if (all(is.na(x))) "—" else {
  q <- quantile(x * s, c(.5, .25, .75), na.rm = TRUE); gsub("-", "\u2212", sprintf(paste0("%.", k, "f (%.", k, "f, %.", k, "f)"), q[1], q[2], q[3])) }
np <- function(x) { x <- x[!is.na(x)]; if (!length(x)) "—" else sprintf("%s (%.1f)", format(sum(x == 1), big.mark = ","), 100 * mean(x == 1)) }

three_line <- function(ft) {
  ft <- font(ft, fontname = FONT, part = "all"); ft <- fontsize(ft, size = FS, part = "all")
  ft <- border_remove(ft)
  b <- fp_border(color = "black", width = 1)
  ft <- hline_top(ft, border = b, part = "header"); ft <- hline_bottom(ft, border = b, part = "header")
  ft <- hline_bottom(ft, border = b, part = "body")
  ft <- padding(ft, padding.top = 0.2, padding.bottom = 0.2, part = "all"); ft <- line_spacing(ft, space = 1, part = "all")
  ft <- valign(ft, valign = "bottom", part = "header")
  ft <- height_all(ft, height = 0.165, part = "body"); ft <- hrule(ft, rule = "exact", part = "body")
  ft
}

## ---------------------------------------------------------------- Table 1
rows <- list(
  list("Age, years, mean (SD)", function(x) msd(x$t0_age)),
  list("Women, n (%)", function(x) np(1 - x$t0_male)),
  list("Secondary education or higher, n (%)", function(x) np(x$edu_hi)),
  list("Current smoker, n (%)", function(x) np(x$t0_smk)),
  list("BMI, kg/m², mean (SD)", function(x) msd(x$t0_bmi)),
  list("Waist circumference, cm, mean (SD)", function(x) msd(x$t0_waist)),
  list("Systolic BP, mmHg, mean (SD)", function(x) msd(x$t0_sbp, 0)),
  list("HbA1c, %, mean (SD)", function(x) msd(x$t0_hba1c, 2)),
  list("eGFR, mL/min/1.73 m², mean (SD)", function(x) if (x$cohort[1] == "ELSA") "—" else msd(x$t0_egfr, 0)),
  list("Hypertension, n (%)", function(x) np(x$htn)),
  list("Diabetes, n (%)", function(x) np(x$dm)),
  list("CKM stage 3, n (%)", function(x) np(as.integer(x$t0_ckm == 3))),
  list("Weight change T0 to T1, %, median (IQR)", function(x) miqr(x$dwt, 1, 100)),
  list("Grip change T0 to T1, %, median (IQR)", function(x) miqr(x$dgrip, 1, 100)))
t1 <- rbindlist(lapply(cohorts, function(co) {
  dd <- d[cohort == co]
  ns <- sapply(lv, function(g) format(dd[grp == g, .N], big.mark = ","))
  head <- data.table(Characteristic = sprintf("%s (n = %s)", co, format(nrow(dd), big.mark = ",")),
                     a = paste0("n = ", ns[1]), b = paste0("n = ", ns[2]), c = paste0("n = ", ns[3]), e = paste0("n = ", ns[4]))
  body <- rbindlist(lapply(rows, function(r) {
    v <- sapply(lv, function(g) r[[2]](dd[grp == g])); data.table(Characteristic = paste0("   ", r[[1]]), a = v[1], b = v[2], c = v[3], e = v[4])
  }))
  rbind(head, body)
}))
setnames(t1, c("Characteristic", hdr))
ft1 <- flextable(t1)
ft1 <- three_line(ft1)
hrows <- which(grepl("^(CHARLS|HRS|ELSA) \\(n", t1$Characteristic))
ft1 <- bold(ft1, i = hrows, part = "body"); ft1 <- bold(ft1, part = "header")
ft1 <- align(ft1, j = 2:5, align = "center", part = "all")
ft1 <- width(ft1, j = 1, width = 2.55); ft1 <- width(ft1, j = 2:5, width = 1.2)
ft1 <- add_footer_lines(ft1, c(
  "T0 denotes the first and T1 the second assessment, about 4 years apart. Characteristics are at T0 unless stated otherwise. Weight and grip strength change are relative to T0; grip decline was defined as a fall of 10% or more.",
  "eGFR was estimated with the CKD-EPI 2021 creatinine–cystatin C equation in CHARLS and the CKD-EPI 2012 cystatin C equation in HRS; ELSA did not measure kidney function.",
  "BMI, body mass index; BP, blood pressure; CKM, cardiovascular–kidney–metabolic; eGFR, estimated glomerular filtration rate; IQR, interquartile range."))
ft1 <- fontsize(ft1, size = 7, part = "footer"); ft1 <- font(ft1, fontname = FONT, part = "footer")
ft1 <- border_inner_h(ft1, border = fp_border(width = 0), part = "footer"); ft1 <- hline_bottom(ft1, border = fp_border(width = 0), part = "footer"); ft1 <- hline_bottom(ft1, border = fp_border(color = "black", width = 1), part = "body"); ft1 <- padding(ft1, padding.top = 1, padding.bottom = 0, part = "footer")

## ---------------------------------------------------------------- Table 2
m <- fread("derived/r_models.csv")
fmt <- function(h, l, u) sprintf("%.2f (%.2f–%.2f)", h, l, u)
t2 <- rbindlist(lapply(cohorts, function(co) rbindlist(lapply(lv, function(g) {
  x <- d[cohort == co & grp == g]; xc <- x[!is.na(Tc) & Tc > 0]
  mm <- m[cohort == co & group == g & outcome == "death"]
  data.table(Cohort = co, Group = hdr[match(g, lv)], N = format(nrow(x), big.mark = ","),
             Deaths = format(sum(x$death), big.mark = ","), PY = format(round(sum(x$futime)), big.mark = ","),
             Rate = sprintf("%.1f", 1000 * sum(x$death) / sum(x$futime)),
             HR = if (g == "stable") "1 (reference)" else fmt(mm$hr, mm$lo, mm$hi),
             CVD = format(sum(xc$Ec == 1), big.mark = ","), NCD = format(sum(xc$Ec == 2), big.mark = ","))
}))))
pool <- rbindlist(lapply(lv, function(g) {
  x <- d[grp == g]; mm <- m[cohort == "Pooled" & group == g & outcome == "death"]
  data.table(Cohort = "Pooled", Group = hdr[match(g, lv)], N = format(nrow(x), big.mark = ","),
             Deaths = format(sum(x$death), big.mark = ","), PY = format(round(sum(x$futime)), big.mark = ","),
             Rate = sprintf("%.1f", 1000 * sum(x$death) / sum(x$futime)),
             HR = if (g == "stable") "1 (reference)" else sprintf("%s; I² %d%%", fmt(mm$hr, mm$lo, mm$hi), round(100 * mm$I2)),
             CVD = format(sum(x$Ec == 1, na.rm = TRUE), big.mark = ","), NCD = format(sum(x$Ec == 2, na.rm = TRUE), big.mark = ","))
}))
t2 <- rbind(t2, pool); t2[, Group := gsub("\n", " ", Group)]
t2[duplicated(Cohort), Cohort := ""]
ft2 <- flextable(t2)
ft2 <- set_header_labels(ft2, Cohort = "Cohort", Group = "Weight and grip change", N = "No.", Deaths = "Deaths",
                         PY = "Person-years", Rate = "Deaths per\n1000 PY", HR = "Weighted HR for death\n(95% CI)",
                         CVD = "Incident\nCVD", NCD = "Death without\nprior CVD")
ft2 <- three_line(ft2); ft2 <- bold(ft2, part = "header")
ft2 <- bold(ft2, i = 13:16, j = 1, part = "body")
ft2 <- align(ft2, j = 3:9, align = "center", part = "all")
ft2 <- width(ft2, j = 1, width = 0.65); ft2 <- width(ft2, j = 2, width = 1.9); ft2 <- width(ft2, j = 3:6, width = 0.62)
ft2 <- width(ft2, j = 7, width = 1.55); ft2 <- width(ft2, j = 8:9, width = 0.7)
ft2 <- add_footer_lines(ft2, c(
  "Follow-up starts at the second assessment (T1). Hazard ratios compare each group with stable weight, from Cox models weighted by stabilized inverse probability of treatment and censoring weights; pooled estimates from DerSimonian–Laird random-effects meta-analysis. ELSA mortality was censored at the end of 2012.",
  "Incident CVD and death without prior CVD were counted among participants with CVD follow-up (one CHARLS and 13 ELSA participants excluded).",
  "CVD, cardiovascular disease; HR, hazard ratio; PY, person-years."))
ft2 <- fontsize(ft2, size = 7, part = "footer"); ft2 <- font(ft2, fontname = FONT, part = "footer")
ft2 <- border_inner_h(ft2, border = fp_border(width = 0), part = "footer"); ft2 <- hline_bottom(ft2, border = fp_border(width = 0), part = "footer"); ft2 <- hline_bottom(ft2, border = fp_border(color = "black", width = 1), part = "body"); ft2 <- padding(ft2, padding.top = 1, padding.bottom = 0, part = "footer")

## ---------------------------------------------------------------- Table S3 (sensitivity)
s <- fread("derived/sensitivity.csv")
lab_map <- c("Main (IPTW×IPCW)" = "Main analysis", "Grip decline ≥20%" = "Grip decline defined as ≥20%",
             "Grip decline ≥5 kg" = "Grip decline defined as ≥5 kg",
             "Grip decline to sex-specific lowest quintile" = "Grip decline to lowest sex-specific quintile at T1")
s[analysis %in% names(lab_map), analysis := lab_map[analysis]]
s[, deaths := format(deaths, big.mark = ",")]; s[, N := format(N, big.mark = ",")]
ts3 <- s[, .(Analysis = analysis, Cohorts = ifelse(cohorts == "CHARLS+HRS+ELSA", "All three", gsub("\\+", ", ", cohorts)), N, Deaths = deaths, gain, loss_pres, loss_cat)]
ts3[, (5:7) := lapply(.SD, function(x) gsub("-", "–", x)), .SDcols = 5:7]
ft3 <- flextable(ts3)
ft3 <- set_header_labels(ft3, gain = "Weight gain", loss_pres = "Weight loss,\ngrip preserved", loss_cat = "Weight loss,\ngrip decline")
ft3 <- add_header_row(ft3, values = c("", "Pooled HR for death (95% CI) vs stable weight"), colwidths = c(4, 3))
ft3 <- three_line(ft3); ft3 <- bold(ft3, part = "header")
ft3 <- align(ft3, j = 3:7, align = "center", part = "all")
ft3 <- width(ft3, j = 1, width = 2.9); ft3 <- width(ft3, j = 2, width = 1.1); ft3 <- width(ft3, j = 3:4, width = 0.55)
ft3 <- width(ft3, j = 5:7, width = 1.05)
ft3 <- add_footer_lines(ft3, "All estimates are weighted by stabilized inverse probability of treatment and censoring weights and pooled by random-effects meta-analysis. Cohorts with fewer than 15 deaths or fewer than 20 participants in any group were omitted from that analysis. HR, hazard ratio.")
ft3 <- fontsize(ft3, size = 7, part = "footer"); ft3 <- font(ft3, fontname = FONT, part = "footer")
ft3 <- border_inner_h(ft3, border = fp_border(width = 0), part = "footer"); ft3 <- hline_bottom(ft3, border = fp_border(width = 0), part = "footer"); ft3 <- hline_bottom(ft3, border = fp_border(color = "black", width = 1), part = "body"); ft3 <- padding(ft3, padding.top = 1, padding.bottom = 0, part = "footer")

if (!exists("NO_WRITE")) {
## ---------------------------------------------------------------- write docx
cap <- function(doc, txt) body_add_par(doc, txt, style = "Normal") |> body_add_par("", style = "Normal")
doc <- read_docx()
doc <- body_add_fpar(doc, fpar(ftext("Table 1. ", fp_text(bold = TRUE, font.family = FONT, font.size = 9)),
       ftext("Characteristics of participants by 4-year weight and grip strength change", fp_text(font.family = FONT, font.size = 9))))
doc <- body_add_flextable(doc, ft1)
doc <- body_end_block_section(doc, block_section(prop_section(page_size = page_size(orient = "portrait"))))
sect_land <- prop_section(page_size = page_size(orient = "landscape"))
doc <- body_add_fpar(doc, fpar(ftext("Table 2. ", fp_text(bold = TRUE, font.family = FONT, font.size = 9)),
       ftext("Events, crude rates and weighted hazard ratios for death after the second assessment", fp_text(font.family = FONT, font.size = 9))))
doc <- body_add_flextable(doc, ft2)
doc <- body_add_break(doc)
doc <- body_add_fpar(doc, fpar(ftext("Supplementary Table S3. ", fp_text(bold = TRUE, font.family = FONT, font.size = 9)),
       ftext("Sensitivity and subgroup analyses for all-cause death", fp_text(font.family = FONT, font.size = 9))))
doc <- body_add_flextable(doc, ft3)
doc <- body_set_default_section(doc, sect_land)
print(doc, target = "figures/journal/Tables.docx")
cat("tables written\n")

}
