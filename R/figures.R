suppressPackageStartupMessages({library(data.table); library(survival); library(ggplot2); library(patchwork)})
dir.create("figures/journal", showWarnings = FALSE)
FAM <- "Liberation Sans"   # metric-compatible with Arial
BASE <- 7
d <- fread("derived/r_input.csv")
lv <- c("stable", "gain", "loss_pres", "loss_cat")
lab <- c(stable = "Stable weight", gain = "Weight gain", loss_pres = "Weight loss, grip preserved",
         loss_cat = "Weight loss, grip decline")
d[, grp := factor(grp, levels = lv)]
cohorts <- c("CHARLS", "HRS", "ELSA")

theme_j <- function() {
  theme_classic(base_size = BASE, base_family = FAM) +
    theme(axis.line = element_line(linewidth = 0.3, colour = "black"),
          axis.ticks = element_line(linewidth = 0.3, colour = "black"),
          axis.text = element_text(colour = "black", size = BASE),
          axis.title = element_text(colour = "black", size = BASE),
          plot.tag = element_text(face = "bold", size = BASE + 2, family = FAM),
          plot.tag.position = c(0, 1),
          legend.text = element_text(size = BASE), legend.title = element_blank(),
          legend.key.width = unit(9, "mm"), legend.key.height = unit(3, "mm"),
          plot.margin = margin(4, 6, 2, 4))
}
save_fig <- function(p, name, w, h) {
  ggsave(file.path("figures/journal", paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(file.path("figures/journal", paste0(name, ".tiff")), p, width = w, height = h, units = "mm", dpi = 600,
         compression = "lzw", type = "cairo")
  ggsave(file.path("figures/journal", paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300, type = "cairo")
}

## ---------------------------------------------------------------- Figure 2: forest plot
m <- fread("derived/r_models.csv")
m[, group := factor(group, levels = c("gain", "loss_pres", "loss_cat"))]
m[, cohort := factor(cohort, levels = c(cohorts, "Pooled"))]
# row layout: group header, 3 cohorts, pooled, spacer
rows <- rbindlist(lapply(seq_along(levels(m$group)), function(i) {
  g <- levels(m$group)[i]
  data.table(group = g, cohort = c("header", cohorts, "Pooled"), y = -(i - 1) * 6 - 0:4)
}))
nmap <- d[, .(n = .N), by = .(cohort, grp)]
lab_df <- copy(rows)
lab_df[, text := ifelse(cohort == "header", lab[group], ifelse(cohort == "Pooled", "Pooled", cohort))]
lab_df[, n := ifelse(cohort %in% cohorts, nmap[match(paste(lab_df$cohort, lab_df$group), paste(cohort, grp)), n], NA)]
lab_df[cohort == "Pooled", n := nmap[grp == group[1], sum(n)], by = group]
ymax <- 1.6; ymin <- min(rows$y) - 0.8
p_lab <- ggplot(lab_df) +
  geom_text(aes(x = 0, y = y, label = text, fontface = ifelse(cohort %in% c("header", "Pooled"), "bold", "plain")),
            hjust = 0, size = BASE / .pt, family = FAM, nudge_x = ifelse(lab_df$cohort == "header", 0, 0.06)) +
  geom_text(aes(x = 1, y = y, label = ifelse(is.na(n), "", format(n, big.mark = ","))), hjust = 1,
            size = BASE / .pt, family = FAM) +
  annotate("text", x = 0, y = ymax, label = "Group and cohort", hjust = 0, fontface = "bold",
           size = BASE / .pt, family = FAM) +
  annotate("text", x = 1, y = ymax, label = "No.", hjust = 1, fontface = "bold", size = BASE / .pt, family = FAM) +
  scale_x_continuous(limits = c(0, 1.04), expand = c(0, 0)) +
  scale_y_continuous(limits = c(ymin, ymax + 0.5), expand = c(0, 0)) + theme_void(base_family = FAM) +
  theme(plot.margin = margin(4, 2, 18, 2), plot.background = element_rect(fill = "white", colour = NA))

fmtp <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
COH_COL <- c(CHARLS = "#6C8FAE", HRS = "#B5676B", ELSA = "#A39167", Pooled = "#4A5560")
COH_SHP <- c(CHARLS = 15, HRS = 16, ELSA = 17, Pooled = 18)
ytop <- ymax + 3.6
forest_panel <- function(oc, xlab, tag) {
  df <- merge(rows[cohort != "header"], m[outcome == oc], by = c("group", "cohort"))
  df[, wt := ifelse(cohort == "Pooled", NA, 1 / se^2)]
  df[, sz := ifelse(is.na(wt), NA, 1.3 + 1.6 * sqrt(wt / max(wt, na.rm = TRUE)))]
  df[, est := sprintf("%.2f (%.2f\u2013%.2f)", hr, lo, hi)]
  df[, ptxt := fmtp(p)]
  xr <- c(0.25, 8)
  df[, `:=`(l2 = pmax(lo, xr[1]), h2 = pmin(hi, xr[2]), cut = hi > xr[2])]
  df[, cohort := factor(cohort, levels = names(COH_COL))]
  dia <- df[cohort == "Pooled", .(x = c(lo, hr, hi, hr), yy = c(y, y + 0.32, y, y - 0.32)), by = .(group, y)]
  coh <- df[cohort != "Pooled"]
  pf <- ggplot(coh) +
    geom_vline(xintercept = 1, linewidth = 0.3, linetype = "22", colour = "grey35") +
    geom_segment(aes(y = y, yend = y, x = l2, xend = h2, colour = cohort), linewidth = 0.45, show.legend = FALSE) +
    geom_segment(data = coh[cut == TRUE], aes(y = y, yend = y, x = h2 * 0.8, xend = h2, colour = cohort),
                 linewidth = 0.45, arrow = arrow(length = unit(1, "mm"), type = "closed"), show.legend = FALSE) +
    geom_point(aes(x = hr, y = y, size = sz, colour = cohort, shape = cohort)) +
    geom_polygon(data = dia, aes(x = x, y = yy, group = group), fill = COH_COL["Pooled"]) +
    geom_point(data = df[cohort == "Pooled"], aes(x = hr, y = y, colour = cohort, shape = cohort), size = 0, alpha = 0) +
    scale_size_identity() +
    scale_colour_manual(values = COH_COL, drop = FALSE, name = NULL) +
    scale_shape_manual(values = COH_SHP, drop = FALSE, name = NULL) +
    guides(colour = guide_legend(ncol = 2, byrow = TRUE, override.aes = list(size = 2.2, alpha = 1)),
           shape = guide_legend(ncol = 2, byrow = TRUE, override.aes = list(size = 2.2, alpha = 1))) +
    scale_x_log10(breaks = c(0.5, 1, 2, 4, 8), labels = c("0.5", "1", "2", "4", "8"),
                  limits = xr, expand = c(0.02, 0)) +
    scale_y_continuous(limits = c(ymin, ytop), expand = c(0, 0)) +
    labs(x = xlab, y = NULL, tag = tag) + theme_j() +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(),
          legend.position = c(0.5, 1), legend.justification = c(0.5, 1),
          legend.key.size = unit(2.6, "mm"), legend.key.width = unit(2.6, "mm"),
          legend.text = element_text(size = BASE - 1, family = FAM), legend.spacing.x = unit(0.6, "mm"),
          legend.margin = margin(0, 0, 0, 0), legend.background = element_blank(),
          plot.margin = margin(4, 2, 2, 8))
  pt <- ggplot(df) +
    geom_text(aes(x = 0.70, y = y, label = est, fontface = ifelse(cohort == "Pooled", "bold", "plain")),
              hjust = 1, size = BASE / .pt, family = FAM) +
    geom_text(aes(x = 1, y = y, label = ptxt, fontface = ifelse(cohort == "Pooled", "bold", "plain")),
              hjust = 1, size = BASE / .pt, family = FAM) +
    annotate("text", x = c(0.70, 1), y = ymax, label = c(if (oc == "death") "HR (95% CI)" else "sHR (95% CI)", "P"),
             hjust = 1, fontface = c("bold", "italic"), size = BASE / .pt, family = FAM) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(ymin, ytop), expand = c(0, 0)) + theme_void(base_family = FAM) +
    theme(plot.margin = margin(4, 4, 18, 0))
  list(pf, pt)
}
pA <- forest_panel("death", "Hazard ratio", "A")
pB <- forest_panel("cvd", "Subdistribution hazard ratio", "B")
pC <- forest_panel("noncvd_death", "Subdistribution hazard ratio", "C")
p_lab <- p_lab + scale_y_continuous(limits = c(ymin, ytop), expand = c(0, 0))
fig2 <- p_lab + pA[[1]] + pA[[2]] + pB[[1]] + pB[[2]] + pC[[1]] + pC[[2]] +
  plot_layout(widths = c(1.55, 1.05, 1.45, 1.05, 1.45, 1.05, 1.45))
save_fig(fig2, "Figure2", 210, 100)

## ---------------------------------------------------------------- Figure 3: weighted cumulative incidence + numbers at risk
cols <- c(stable = "#4A5560", gain = "#A9B8A0", loss_pres = "#6C8FAE", loss_cat = "#B5676B")
lts  <- c(stable = "solid", gain = "22", loss_pres = "42", loss_cat = "solid")
hmax <- c(CHARLS = 5, HRS = 8, ELSA = 4)

cif_panel <- function(co, k, tag, ylab, show_legend = FALSE) {
  dd <- d[cohort == co & !is.na(Tc) & Tc > 0]
  dd[, ev := factor(Ec, levels = 0:2, labels = c("cens", "cvd", "death"))]
  fit <- survfit(Surv(Tc, ev) ~ grp, data = dd, weights = w)
  st <- if (k == 1) "cvd" else "death"
  sm <- summary(fit, times = seq(0, hmax[co], by = 0.05), extend = TRUE)
  pdf <- data.table(time = sm$time, grp = sub("grp=", "", as.character(sm$strata)), p = sm$pstate[, which(fit$states == st)] * 100)
  pdf[, grp := factor(grp, levels = lv)]
  ymax <- ceiling(max(pdf$p) * 1.3 / 5) * 5
  dd2 <- dd[, .(pid, Tc, ev, grp, w)]
  fg <- finegray(Surv(Tc, ev) ~ ., data = dd2, etype = st)
  ff <- coxph(Surv(fgstart, fgstop, fgstatus) ~ grp, data = fg, weights = fgwt * w, cluster = pid)
  bb <- coef(ff); pglob <- pchisq(as.numeric(t(bb) %*% solve(ff$var) %*% bb), df = length(bb), lower.tail = FALSE)
  ptxt <- if (pglob < 0.001) "P < 0.001" else sprintf("P = %.3f", pglob)
  brks <- seq(0, hmax[co], by = if (hmax[co] > 5) 2 else 1)
  p <- ggplot(pdf, aes(time, p, colour = grp, linetype = grp)) +
    geom_step(linewidth = 0.55) +
    annotate("text", x = hmax[co] * 0.03, y = ymax * 0.56, label = ptxt, hjust = 0, size = (BASE - 0.5) / .pt,
             family = FAM, fontface = "italic") +
    scale_colour_manual(values = cols, labels = lab) + scale_linetype_manual(values = lts, labels = lab) +
    scale_x_continuous(breaks = brks, limits = c(0, hmax[co]), expand = expansion(mult = c(0, 0.02))) +
    scale_y_continuous(limits = c(0, ymax), expand = c(0, 0)) +
    labs(x = NULL, y = ylab, tag = tag) + theme_j() +
    guides(colour = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1)) +
    theme(legend.position = c(0.02, 0.99), legend.justification = c(0, 1), legend.background = element_blank(),
          legend.key.width = unit(6, "mm"), legend.key.height = unit(2.6, "mm"), legend.text = element_text(size = BASE - 1.5),
          legend.margin = margin(0, 0, 0, 0), axis.title.y = element_text(size = BASE - 0.5), plot.margin = margin(4, 10, 2, 4))
  # numbers at risk (unweighted) at x breaks
  nr <- rbindlist(lapply(lv, function(g) data.table(grp = g, time = brks,
                    n = sapply(brks, function(t) dd[grp == g & Tc >= t, .N]))))
  nr[, grp := factor(grp, levels = rev(lv))]
  tab <- ggplot(nr, aes(time, grp, label = format(n, big.mark = ","))) +
    geom_text(size = (BASE - 1) / .pt, family = FAM, colour = "black") +
    scale_x_continuous(limits = c(0, hmax[co]), breaks = brks, expand = expansion(mult = c(0, 0.02))) +
    scale_y_discrete(labels = c(stable = "Stable", gain = "Gain", loss_pres = "Loss, GP", loss_cat = "Loss, GD")) +
    coord_cartesian(clip = "off") +
    labs(x = "Years since second assessment", y = NULL) + theme_j() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(),
          axis.text.y = element_text(size = BASE - 1, colour = rev(cols[lv]), face = "bold", hjust = 1, margin = margin(r = 11)),
          plot.margin = margin(0, 10, 2, 4))
  list(p = p, tab = tab)
}
pan <- list(
  cif_panel("CHARLS", 1, "A", "Cumulative incidence of CVD (%)"),
  cif_panel("HRS", 1, "B", "Cumulative incidence of CVD (%)"),
  cif_panel("ELSA", 1, "C", "Cumulative incidence of CVD (%)"),
  cif_panel("CHARLS", 2, "D", "Death without prior CVD (%)"),
  cif_panel("HRS", 2, "E", "Death without prior CVD (%)"),
  cif_panel("ELSA", 2, "F", "Death without prior CVD (%)"))
col_i <- function(i) wrap_plots(pan[[i]]$p, pan[[i]]$tab, ncol = 1, heights = c(3.2, 1))
fig3 <- wrap_plots(lapply(1:6, col_i), ncol = 3, byrow = TRUE)
save_fig(fig3, "Figure3", 183, 168)

## ---------------------------------------------------------------- Figure 1: flow diagram
fl <- fread("derived/flow.csv")
main_lab <- c("Participants in {co}\n{w0}", "Aged ≥50 years", "CKM stage 2–3 at {w0s}",
              "Weight and grip strength\nmeasured at {w0s}", "Alive and interviewed\nat {w1}", "Free of clinical CVD\nat {w1}",
              "Analytic sample")
exc_lab <- c("Aged <50 years or\nage missing", "CKM stage 0, 1 or 4, or\nstage not determinable",
             "Weight or grip strength\nmissing", "Died or not interviewed", "Clinical CVD reported", "Weight or grip strength\nmissing or implausible")
waves <- list(CHARLS = c("", "2011", "2015"), HRS = c("", "2006/2008", "2010/2012"), ELSA = c("", "wave 2", "wave 4"))
first_lab <- list(CHARLS = "CHARLS participants,\n2011 wave", HRS = "HRS participants with\nbiomarkers, 2006 or 2008",
                  ELSA = "ELSA participants,\nwave 2 (2004\u201305)")
boxes <- list(); arrows <- list()
for (i in seq_along(cohorts)) {
  co <- cohorts[i]; f <- fl[cohort == co]; n <- unlist(f[, .(n0, n1, n2, n3, n4, n5, n6)])
  x0 <- (i - 1) * 1; xm <- x0 + 0.24; xe <- x0 + 0.74
  ys <- seq(6, 0, by = -1)
  for (j in 1:7) {
    t <- if (j == 1) first_lab[[co]] else main_lab[j]
    t <- gsub("\\{w0s\\}", waves[[co]][2], t); t <- gsub("\\{w1\\}", waves[[co]][3], t)
    boxes[[length(boxes) + 1]] <- data.table(x = xm, y = ys[j], w = 0.42, h = 0.56, label = paste0(t, "\nn = ", format(n[j], big.mark = ",")),
                                             bold = j == 7, kind = if (j == 7) "final" else "main")
    if (j < 7) {
      ymid <- (ys[j] + ys[j + 1]) / 2
      arrows[[length(arrows) + 1]] <- data.table(x = xm, xend = xm, y = ys[j] - 0.28, yend = ys[j + 1] + 0.28)
      arrows[[length(arrows) + 1]] <- data.table(x = xm, xend = xe - 0.23, y = ymid, yend = ymid)
      boxes[[length(boxes) + 1]] <- data.table(x = xe, y = ymid, w = 0.46, h = 0.40,
                                               label = paste0("Excluded (n = ", format(n[j] - n[j + 1], big.mark = ","), ")\n", exc_lab[j]), bold = FALSE, kind = "exc")
    }
  }
}
B <- rbindlist(boxes); A <- rbindlist(arrows)
fig1 <- ggplot() +
  geom_rect(data = B, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2, fill = kind),
            colour = "#5E6B78", linewidth = 0.3) +
  scale_fill_manual(values = c(main = "#E4E9E1", exc = "#F2E6E3", final = "#C9D5C2"), guide = "none") +
  geom_segment(data = A, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.3, colour = "#5E6B78",
               arrow = arrow(length = unit(1.2, "mm"), type = "closed")) +
  geom_text(data = B, aes(x = x, y = y, label = label, fontface = ifelse(bold, "bold", "plain")), size = 5.4 / .pt,
            family = FAM, lineheight = 0.92) +
  annotate("text", x = c(0, 1, 2) + 0.04, y = 6.4, label = c("A", "B", "C"), hjust = 0, vjust = 0, fontface = "bold",
           size = (BASE + 2) / .pt, family = FAM) +
  coord_cartesian(xlim = c(-0.01, 2.99), ylim = c(-0.4, 6.75), expand = FALSE) + theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA))
save_fig(fig1, "Figure1", 183, 150)
cat("done\n")
