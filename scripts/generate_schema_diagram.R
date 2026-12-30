# =============================================================================
# scripts/generate_schema_diagram.R
# =============================================================================
# Generates a high-resolution publication schema (PNG @ 300 DPI + lossless SVG)
# illustrating how data flow through FMA_ISS() to produce Annual /
# By-Gear Age Compositions and 3-Stage Bootstrapped Effective Sample Sizes.
# Uses base R `grid` + `grDevices` only (zero external dependencies).
# =============================================================================

library(grid)
library(grDevices)

draw_pipeline_schema <- function() {
  grid.newpage()

  # Coordinate system: x in [0, 100], y in [0, 100] (top = 100, bottom = 0)
  pushViewport(viewport(xscale = c(0, 100), yscale = c(0, 100)))

  # Background canvas
  grid.rect(gp = gpar(fill = "#F8FAFC", col = NA))

  # Helper: rounded card with top accent bar
  draw_card <- function(x0, y0, x1, y1, fill = "#FFFFFF", border = "#CBD5E1",
                        accent = "#1B365D", title = NULL, title_col = "#1B365D",
                        lty = "solid", lwd = 1.4, accent_h = 0.85) {
    w <- x1 - x0
    h <- y1 - y0
    cx <- (x0 + x1) / 2
    cy <- (y0 + y1) / 2
    grid.roundrect(
      x = unit(cx, "native"), y = unit(cy, "native"),
      width = unit(w, "native"), height = unit(h, "native"),
      r = unit(2.5, "mm"),
      gp = gpar(fill = fill, col = border, lty = lty, lwd = lwd)
    )
    if (!is.null(accent) && lty == "solid") {
      grid.rect(
        x = unit(cx, "native"), y = unit(y1 - accent_h / 2, "native"),
        width = unit(w - 0.3, "native"), height = unit(accent_h, "native"),
        gp = gpar(fill = accent, col = NA)
      )
    }
    if (!is.null(title)) {
      grid.text(
        title,
        x = unit(x0 + 1.2, "native"), y = unit(y1 - accent_h - 1.35, "native"),
        just = c("left", "center"),
        gp = gpar(col = title_col, fontsize = 10.5, fontface = "bold", fontfamily = "sans")
      )
    }
  }

  # Helper: left-aligned bullet / text line
  draw_line <- function(txt, x, y, size = 8.6, col = "#1E293B", face = "plain", parse_expr = FALSE, center = FALSE) {
    lbl <- if (parse_expr) txt else as.character(txt)
    grid.text(
      lbl,
      x = unit(x, "native"), y = unit(y, "native"),
      just = if (center) c("center", "center") else c("left", "center"),
      gp = gpar(col = col, fontsize = size, fontface = face, fontfamily = "sans")
    )
  }

  # Helper: clean orthogonal/straight connector arrow with optional pill label
  draw_arrow <- function(x0, y0, x1, y1, col = "#334155", lwd = 1.9, lty = "solid",
                         label = NULL, lx = NULL, ly = NULL, lcol = "#1E293B", lbg = "#F1F5F9") {
    grid.segments(
      x0 = unit(x0, "native"), y0 = unit(y0, "native"),
      x1 = unit(x1, "native"), y1 = unit(y1, "native"),
      arrow = arrow(type = "closed", length = unit(2.6, "mm"), angle = 22),
      gp = gpar(col = col, fill = col, lwd = lwd, lty = lty)
    )
    if (!is.null(label)) {
      px <- if (is.null(lx)) (x0 + x1) / 2 else lx
      py <- if (is.null(ly)) (y0 + y1) / 2 else ly
      grid.roundrect(
        x = unit(px, "native"), y = unit(py, "native"),
        width = unit(nchar(label) * 0.48 + 1.4, "native"), height = unit(2.2, "native"),
        r = unit(1.2, "mm"),
        gp = gpar(fill = lbg, col = "#CBD5E1", lwd = 0.8)
      )
      grid.text(
        label, x = unit(px, "native"), y = unit(py, "native"),
        gp = gpar(col = lcol, fontsize = 7.6, fontface = "bold", fontfamily = "sans")
      )
    }
  }

  # Helper: tier badge on far left
  draw_tier_badge <- function(y_mid, label, bg = "#1B365D") {
    grid.roundrect(
      x = unit(1.55, "native"), y = unit(y_mid, "native"),
      width = unit(2.1, "native"), height = unit(13.5, "native"),
      r = unit(1.5, "mm"),
      gp = gpar(fill = bg, col = NA)
    )
    grid.text(
      label, x = unit(1.55, "native"), y = unit(y_mid, "native"), rot = 90,
      gp = gpar(col = "#FFFFFF", fontsize = 8.5, fontface = "bold", fontfamily = "sans")
    )
  }

  # ===========================================================================
  # HEADER BANNER (y: 93.2 -> 99.2)
  # ===========================================================================
  grid.roundrect(
    x = unit(50, "native"), y = unit(96.2, "native"),
    width = unit(98.4, "native"), height = unit(5.8, "native"),
    r = unit(2, "mm"),
    gp = gpar(fill = "#1B365D", col = NA)
  )
  grid.text(
    "Data & Bootstrap Schema: Annual / By-Gear Catch-Weighted Age Compositions & BootESS (FMA_ISS)",
    x = unit(50, "native"), y = unit(97.25, "native"),
    gp = gpar(col = "#FFFFFF", fontsize = 13.2, fontface = "bold", fontfamily = "sans")
  )
  grid.text(
    "Two-Stage Catch-Length Expansion  |  Annual, Kimura–Chikuni IALK & Pooled 1-cm ALKs  |  Compiled C CSR 3-Stage Resampling & Option A Borrowing",
    x = unit(50, "native"), y = unit(94.75, "native"),
    gp = gpar(col = "#CBD5E1", fontsize = 9.3, fontfamily = "sans")
  )

  # ===========================================================================
  # TIER 1: SQL DATA SOURCES (y: 76.5 -> 91.8)
  # ===========================================================================
  draw_tier_badge(84.1, "1. DATA SOURCES", bg = "#1E40AF")

  # Card 1A: Observer Lengths & Haul Species Comp
  draw_card(3.2, 76.5, 36.2, 91.8, accent = "#1E40AF",
            title = "1A. Observer Length & Haul/Port Data (AFSC & AKFIN)")
  draw_line("• At-Sea Hauls: dom_length.sql (AKFIN) + for_length.sql (1977–90)", 4.3, 87.6, size = 8.2)
  draw_line("   -> Extrapolated Wt (W_h, kg), Extrapolated Number (N_h), 1-cm Freq (f_h,l)", 4.3, 85.6, size = 7.9, col = "#475569")
  draw_line("• Port Eras A–D (PORT = TRUE):", 4.3, 83.5, size = 8.2, face = "bold")
  draw_line("   <=1998 Port SpComp | 1999–2007 Ticket ID + 7d Rolling Join", 4.3, 81.6, size = 7.8, col = "#475569")
  draw_line("   2008–10 7d Rolling Join | >=2011 atl_landing_mgm_id + delivering VESSEL", 4.3, 79.8, size = 7.8, col = "#475569")
  draw_line("• Keys: collision-free VESSEL_UID & HAUL_UID, AREA2, GEAR, MONTH, SEX", 4.3, 77.8, size = 7.8, col = "#1E40AF", face = "bold")

  # Card 1B: Total Blend / CAS Catch
  draw_card(38.0, 76.5, 65.0, 91.8, accent = "#0F766E",
            title = "1B. Total Fishery Catch (Blend / CAS)", title_col = "#0F766E")
  draw_line("• Domestic CAS: dom_catch.sql (AKFIN)", 39.1, 87.3, size = 8.2)
  draw_line("   council.comprehensive_blend_ca (WEIGHT_POSTED t)", 39.1, 85.3, size = 7.8, col = "#475569")
  draw_line("• Foreign Blend: for_catch.sql (AFSC, 1977–90)", 39.1, 83.0, size = 8.2)
  draw_line("   norpac.foreign_blend (blend_tonnage t)", 39.1, 81.0, size = 7.8, col = "#475569")
  draw_line("• Stratum Tonnage: T_s = T_{y, area2, gear, month}", 39.1, 78.5, size = 8.1, col = "#0F766E", face = "bold")

  # Card 1C: Observer Otolith Age Specimens
  draw_card(66.8, 76.5, 98.8, 91.8, accent = "#6D28D9",
            title = "1C. Observer Age Specimens (AGE = TRUE)", title_col = "#5B21B6")
  draw_line("• Domestic Ages: dom_age.sql (AKFIN norpac.debriefed_age)", 67.9, 87.3, size = 8.2)
  draw_line("• Foreign Ages: for_age.sql (AFSC norpac.foreign_age)", 67.9, 85.2, size = 8.2)
  draw_line("• Specimen Fields: YEAR, GEAR, CRUISE, VESSEL (VESSEL_UID),", 67.9, 82.9, size = 7.9, col = "#475569")
  draw_line("   HAUL_JOIN (HAUL_UID), SEX ('F'/'M'/'U' -> '1'/'2'/'3'), 1-cm LENGTH", 67.9, 80.9, size = 7.9, col = "#475569")
  draw_line("• Plus-Group Capping: a* = min(AGE, max_age),  AGE >= min_age", 67.9, 78.4, size = 8.1, col = "#5B21B6", face = "bold")

  # ===========================================================================
  # TIER 2: POINT-ESTIMATE EXPANSION & ALK PROJECTION (y: 49.0 -> 72.8)
  # ===========================================================================
  draw_tier_badge(60.9, "2. POINT ESTIMATE", bg = "#0F766E")

  # Card 2A (Top-Center): Unique-Haul Mean Weight Hierarchy
  draw_card(35.2, 61.2, 66.2, 72.8, fill = "#F0FDFA", border = "#99F6E4", accent = "#0F766E",
            title = "2A. Unique-Haul Mean Weight & Catch Numbers", title_col = "#0F766E")
  draw_line(expression(paste(bar(w)[G] == frac(sum(W[h]), sum(N[h])), "   over unique at-sea hauls ", h %in% H[sea](G), "  (kg/fish)")),
            50.7, 67.4, size = 8.4, parse_expr = TRUE, center = TRUE)
  draw_line("7-Tier Gear-First Imputation: YAGM -> YGM -> YGQ -> YAM -> YAQ -> YG -> Y",
            50.7, 64.6, size = 7.7, col = "#334155", face = "bold", center = TRUE)
  draw_line(expression(paste("Port Fish: ", N[h] == 1000 * T[h]^{port} / bar(w)[s], "   |   Blend Numbers: ", hat(C)[s] == 1000 * T[s]^{blend} / bar(w)[s])),
            50.7, 62.5, size = 8.0, col = "#0F766E", parse_expr = TRUE, center = TRUE)

  # Arrows from Tier 1 to 2A / 2B / 2C
  draw_arrow(26.0, 76.5, 39.5, 72.8, col = "#0F766E", label = "At-Sea W_h, N_h", lx = 31.5, ly = 74.8)
  draw_arrow(51.5, 76.5, 51.5, 72.8, col = "#0F766E", label = "T_s (tons)", lx = 55.2, ly = 74.6)
  draw_arrow(35.2, 66.2, 33.8, 66.2, col = "#0F766E")

  # Card 2B (Left): Stage 1 Catch-Weighted 1-cm Length Proportions
  draw_card(3.2, 55.2, 33.8, 72.8, fill = "#EFF6FF", border = "#BFDBFE", accent = "#1D4ED8",
            title = "2B. Stage 1: Catch-Weighted 1-cm Lengths", title_col = "#1E3A8A")
  draw_line("Filter Strata: n_s >= min_lengths  &  C_hat_s > 0", 4.2, 68.8, size = 8.0, face = "bold", col = "#1E3A8A")
  draw_line(expression(paste(W[1*","*h*","*l] == frac(f[h*","*l], n[h]), ",    ", W[2*","*h] == frac(N[h], sum(N[h*"'"])), "  (unique hauls in ", s, ")")),
            18.5, 65.8, size = 8.2, parse_expr = TRUE, center = TRUE)
  draw_line(expression(paste("Single-Fleet: ", W[4*","*s] == hat(C)[s] / hat(C)[y], "   |   By-Gear: ", W[3*","*s] == hat(C)[s] / hat(C)[y*","*g])),
            18.5, 63.0, size = 8.0, parse_expr = TRUE, center = TRUE)
  draw_line(expression(paste(hat(p)[y*","*l]^{(1*cm)} == frac(sum(W[4*","*s] * sum(W[2*","*h] * W[1*","*h*","*l])), sum(W[4*","*s])), "   over kept strata ", s %in% S[y])),
            18.5, 59.3, size = 8.4, col = "#1E3A8A", parse_expr = TRUE, center = TRUE)
  draw_line("(Preserves 1-cm resolution for ALK; maps LF onto len_bins)", 18.5, 56.2, size = 7.5, col = "#475569", center = TRUE)

  draw_arrow(16.5, 76.5, 16.5, 72.8, col = "#1D4ED8", label = "Lengths f_{h,l}", lx = 11.5, ly = 74.6)

  # Card 2C (Right): Stage 2 Annual / IALK / Pooled ALK
  draw_card(67.8, 55.2, 98.2, 72.8, fill = "#F5F3FF", border = "#DDD6FE", accent = "#6D28D9",
            title = "2C. Stage 2: Annual, IALK & Pooled ALK", title_col = "#5B21B6")
  draw_line(expression(paste("Annual (N >= min_ages):   ", hat(P)[D](A == a) == frac(m[D*","*a], sum(m[D*","*a*"'"])))),
            83.0, 68.4, size = 8.2, col = "#5B21B6", parse_expr = TRUE, center = TRUE)
  draw_line("  • Hierarchy: (Y, [G,] [SEX,] L) -> (Y, L) -> (Y, 5-cm L_COARSE)", 68.9, 65.7, size = 7.7, col = "#334155")
  draw_line("Unaged / Sparse Years (N < min_ages, alk_borrow):", 68.9, 63.4, size = 7.9, face = "bold", col = "#5B21B6")
  draw_line("  1. 'none' (Default): Omit year (SS3 fits length_single directly)", 68.9, 61.4, size = 7.6, col = "#334155")
  draw_line("  2. 'ialk': Kimura–Chikuni EM on smoothed inverse G = P_hat(L | A)", 68.9, 59.5, size = 7.6, col = "#334155")
  draw_line("  3. 'pool': Multi-year pooled empirical forward P_hat_pool(A | L)", 68.9, 57.6, size = 7.6, col = "#334155")
  draw_line("Diagnostics: ALK_METHOD ('annual'|'ialk'|'pool') & ALK_EXACT_COV", 68.9, 55.9, size = 7.4, col = "#5B21B6", face = "italic")

  draw_arrow(83.0, 76.5, 83.0, 72.8, col = "#6D28D9", label = "Otoliths (L, a*)", lx = 88.2, ly = 74.6)

  # Card 2D (Bottom of Tier 2): Annual / By-Gear Age Comp Point Estimate
  draw_card(23.5, 47.6, 78.0, 53.8, fill = "#ECFDF5", border = "#6EE7B7", accent = "#047857",
            title = NULL, accent_h = 0.65)
  draw_line("2D. Point-Estimate Annual / By-Gear Age Comp:", 24.8, 52.0, size = 8.7, face = "bold", col = "#065F46")
  draw_line(expression(paste(w[y*","*a]^{age} == sum(hat(p)[y*","*l]^{(1*cm)} %.% hat(P)(paste(A == a, " | ", y, ", ", l))), ",      ", hat(p)[y*","*a]^{age} == frac(w[y*","*a]^{age}, sum(w[y*","*a*"'"]^{age})), "   (jointly over sex x age if SEX = TRUE)")),
            51.2, 49.3, size = 8.4, col = "#065F46", parse_expr = TRUE, center = TRUE)

  draw_arrow(22.0, 55.2, 31.0, 53.8, col = "#1D4ED8")
  draw_arrow(79.5, 55.2, 70.5, 53.8, col = "#6D28D9")

  # ===========================================================================
  # TIER 3: COUPLED 3-STAGE BOOTSTRAP ENGINE (b = 1 .. B) (y: 17.8 -> 45.8)
  # ===========================================================================
  draw_tier_badge(31.8, "3. 3-STAGE BOOTSTRAP", bg = "#B45309")

  # Outer dashed bootstrap container (leaves clean left/right gutters for point-estimate routing!)
  draw_card(3.8, 17.8, 97.6, 45.6, fill = "#FFFBEB", border = "#F59E0B",
            accent = NULL, lty = "dashed", lwd = 2.0)
  grid.roundrect(
    x = unit(50.7, "native"), y = unit(44.4, "native"),
    width = unit(66.0, "native"), height = unit(2.4, "native"),
    r = unit(1.5, "mm"),
    gp = gpar(fill = "#B45309", col = NA)
  )
  grid.text(
    "COMPILED C CSR 3-STAGE BOOTSTRAP KERNEL (src/bootstrap_kernel.c):  Replicate b = 1, ..., B  (Default B = 500)",
    x = unit(50.7, "native"), y = unit(44.4, "native"),
    gp = gpar(col = "#FFFFFF", fontsize = 9.2, fontface = "bold", fontfamily = "sans")
  )

  # Subcard 3A (Left-Left): Multi-Vessel V_s >= 2 Full 3-Stage
  draw_card(4.8, 24.8, 36.2, 42.5, fill = "#FFFFFF", border = "#FCD34D", accent = "#D97706",
            title = "3A. Length Strata with V_s >= 2 Vessels (3-Stage)", title_col = "#92400E")
  draw_line(expression(paste("1. Resample Vessels:  ", bold(u)[s]^{(b)} %~% Multinomial(V[s]*"," ~ bold(1)/V[s]))),
            5.7, 38.0, size = 8.0, parse_expr = TRUE)
  draw_line(expression(paste("2. Resample Hauls in Vessel:  ", bold(m)[s*","*v]^{(b)} %~% Multinomial(u[s*","*v]^{(b)}*H[s*","*v]*"," ~ bold(1)/H[s*","*v]))),
            5.7, 35.1, size = 8.0, parse_expr = TRUE)
  draw_line(expression(paste("3. Resample Fish in Haul:  ", bold(F)[h]^{(b)} %~% Multinomial(m[h]^{(b)}*n[h]*"," ~ hat(bold(q))[h]))),
            5.7, 32.2, size = 8.0, parse_expr = TRUE)
  draw_line("4. Recompute Haul-Weighted Mean Wt & Stratum Catch:", 5.7, 29.3, size = 7.9, face = "bold", col = "#92400E")
  draw_line(expression(paste(bar(w)[s]^{(b)} %->% hat(C)[s]^{(b)}, " = ", 1000*T[s]^{blend} / bar(w)[s]^{(b)}, "  (mean-wt uncertainty)")),
            5.7, 26.8, size = 7.8, col = "#475569", parse_expr = TRUE)

  # Subcard 3B (Center): Option A Variance Borrowing for V_s = 1 / H_s = 1
  draw_card(37.3, 24.8, 67.3, 42.5, fill = "#FFFFFF", border = "#FCD34D", accent = "#B45309",
            title = "3B. Single-Vessel / H_s = 1 Strata (Option A Borrowing)", title_col = "#92400E")
  draw_line("Retains H_s = 1 & V_s = 1 catch strata without mean shift:", 38.2, 38.4, size = 7.9, face = "bold")
  draw_line(expression(paste("• Ultimate-Cluster DEFF (V >= 2):  ", hat(d)[s*"'"] == frac(hat(V)[between] + hat(V)[within], hat(V)[SRS]))),
            38.2, 35.5, size = 7.9, parse_expr = TRUE)
  draw_line("• Borrowed Hierarchy: (YEAR, GEAR, QTR) -> (Y, G) -> (G) -> Global", 38.2, 32.8, size = 7.6, col = "#475569")
  draw_line(expression(paste("• Centered Dirichlet-Multinomial (", alpha[0] == frac(n[s] - hat(d), hat(d) - 1), "):")),
            38.2, 30.1, size = 7.9, col = "#92400E", parse_expr = TRUE)
  draw_line(expression(paste(bold(p)[s]^{(b)} %~% Dirichlet(alpha[0]*hat(bold(q))[s]), ",  ", hat(bold(q))[s]^{(b)} == frac(1, n[s])*Multinomial(n[s]*"," ~ bold(p)[s]^{(b)}))),
            52.3, 26.8, size = 7.9, col = "#92400E", parse_expr = TRUE, center = TRUE)

  # Subcard 3C (Right): Coupled 3-Stage Age/ALK Resampling
  draw_card(68.4, 24.8, 96.6, 42.5, fill = "#FFFFFF", border = "#DDD6FE", accent = "#6D28D9",
            title = "3C. Coupled 3-Stage ALK Resampling", title_col = "#5B21B6")
  draw_line("Within each (YEAR, GEAR) Age Group:", 69.8, 38.3, size = 8.0, face = "bold")
  draw_line("1. Stage 1: Resample Age Vessels (VESSEL_UID)", 69.8, 35.9, size = 8.0)
  draw_line("2. Stage 2: Resample Age Hauls/Offloads (HAUL_UID)", 69.8, 33.6, size = 8.0)
  draw_line("3. Stage 3: Resample Otoliths (SEX, LENGTH, AGE_BIN)", 69.8, 31.3, size = 8.0)
  draw_line("4. Build Replicate Row-Normalized Matrices:", 69.8, 28.9, size = 8.0, face = "bold", col = "#5B21B6")
  draw_line(expression(widehat(bold(ALK))[y]^{(b)} ~ " & " ~ widehat(bold(ALK))[y*","*g]^{(b)} ~ "(with 5-cm fallback)"),
            83.2, 26.6, size = 8.1, col = "#5B21B6", parse_expr = TRUE, center = TRUE)

  # Subcard 3D (Bottom inside Loop): Replicate Projection / EM Deconvolution
  draw_card(12.0, 18.7, 90.0, 23.4, fill = "#FEF3C7", border = "#F59E0B", accent = NULL)
  draw_line(expression(bold("Single-Pass CSR Projection / IALK EM:  ") * hat(bold(p))[y*","*age]^{(b)} %prop% group("(", hat(bold(p))[y*","*len]^{(1*cm)(b)}, ")")^T * widehat(bold(ALK))[y]^{(b)} * "  or  IALK(" * hat(bold(p))[y*","*len]^{(1*cm)(b)} * ", " * hat(bold(G))^{(b)} * ")   [Propagates Length & Otolith Variance]"),
            51.0, 21.05, size = 8.3, col = "#78350F", parse_expr = TRUE, center = TRUE)

  # Arrows entering & connecting Tier 3
  draw_arrow(12.0, 55.2, 12.0, 42.5, col = "#D97706", label = "Hauls & Strata", lx = 12.0, ly = 47.4)
  draw_arrow(36.2, 35.5, 37.3, 35.5, col = "#B45309")
  draw_arrow(20.0, 24.8, 33.0, 23.4, col = "#D97706")
  draw_arrow(52.3, 24.8, 51.0, 23.4, col = "#B45309")
  draw_arrow(82.5, 24.8, 69.0, 23.4, col = "#6D28D9")
  draw_arrow(89.5, 55.2, 89.5, 42.5, col = "#6D28D9", label = "Age Specimens", lx = 89.5, ly = 47.4)

  # ===========================================================================
  # TIER 4: BOOTSTRAP ISS & STOCK SYNTHESIS OUTPUTS (y: 1.5 -> 14.5)
  # ===========================================================================
  draw_tier_badge(8.0, "4. SS3 OUTPUTS", bg = "#1B365D")

  # Card 4A (Left-Center): McAllister-Ianelli Harmonic Mean ISS
  draw_card(3.8, 1.5, 54.5, 14.5, fill = "#FFFFFF", border = "#94A3B8", accent = "#1B365D",
            title = "4A. Effective Sample Size Estimators (Length & Age BootESS)")
  draw_line(expression(paste("McAllister–Ianelli Harmonic Mean (SS3 Input):   ", widehat(ISS)[HM] == group("[", frac(1, B) * sum(1 / ESS^{(b)}), "]")^{-1}, ",    ", ESS^{(b)} == frac(sum(hat(p)[k]^{(b)}*(1 - hat(p)[k]^{(b)})), sum((hat(p)[k]^{(b)} - hat(p)[k])^2)))),
            29.15, 8.4, size = 8.1, col = "#1B365D", parse_expr = TRUE, center = TRUE)
  draw_line(expression(paste("Multinomial Variance-Ratio Cross-Check (BootESS_VR):   ", widehat(ISS)[VR] == frac(sum(bar(p)[k]*(1 - bar(p)[k])), sum(widehat(Var)[B](hat(p)[k]))))),
            29.15, 3.8, size = 8.0, col = "#475569", parse_expr = TRUE, center = TRUE)

  # Card 4B (Right): Stock Synthesis 3.30 Deliverables
  draw_card(56.5, 1.5, 97.6, 14.5, fill = "#F0FDF4", border = "#86EFAC", accent = "#15803D",
            title = "4B. Stock Synthesis 3.30 Assessment Deliverables", title_col = "#166534")
  draw_line("• age_single & age_by_gear: Marginal P_hat(y, [g,] [sex,] a) + Nsamp = BootESS", 57.6, 9.8, size = 8.1, face = "bold", col = "#166534")
  draw_line("• length_single & length_by_gear: Binned P_hat(y, [g,] [sex,] B) + Nsamp = BootESS", 57.6, 7.6, size = 8.1, col = "#1E293B")
  draw_line("• Dirichlet-Multinomial (CompError = 1): BootESS sets observation-error ceiling", 57.6, 5.4, size = 7.9, col = "#475569")
  draw_line("• QA Tables: catch_coverage (COVERED_CATCH_PROP, H=1/V=1) & borrowed_deff", 57.6, 3.3, size = 7.9, col = "#475569")

  # Final arrows into Tier 4 (clean orthogonal outer-gutter routing — zero box crossings!)
  draw_arrow(38.0, 18.7, 34.0, 14.5, col = "#B45309", label = "B Replicates {p^(b)}", lx = 39.5, ly = 16.3)

  # Left outer gutter: Point Estimate p_hat -> 4A (for ESS denominator)
  grid.segments(x0 = unit(23.5, "native"), y0 = unit(50.7, "native"),
                x1 = unit(3.1, "native"),  y1 = unit(50.7, "native"),
                gp = gpar(col = "#047857", lwd = 1.9))
  grid.segments(x0 = unit(3.1, "native"),  y0 = unit(50.7, "native"),
                x1 = unit(3.1, "native"),  y1 = unit(16.3, "native"),
                gp = gpar(col = "#047857", lwd = 1.9))
  draw_arrow(3.1, 16.3, 15.5, 14.5, col = "#047857", label = "Point Est. p_hat", lx = 10.5, ly = 16.3)

  # Right outer gutter: Point Estimate p_hat -> 4B (SS3 proportions)
  grid.segments(x0 = unit(78.0, "native"), y0 = unit(50.7, "native"),
                x1 = unit(98.9, "native"), y1 = unit(50.7, "native"),
                gp = gpar(col = "#047857", lwd = 1.8, lty = "dashed"))
  grid.segments(x0 = unit(98.9, "native"), y0 = unit(50.7, "native"),
                x1 = unit(98.9, "native"), y1 = unit(8.0, "native"),
                gp = gpar(col = "#047857", lwd = 1.8, lty = "dashed"))
  draw_arrow(98.9, 8.0, 97.6, 8.0, col = "#047857", lty = "dashed")

  draw_arrow(54.5, 8.0, 56.5, 8.0, col = "#1B365D")

  popViewport()
}

dir.create("docs", showWarnings = FALSE, recursive = TRUE)

png("docs/age_comp_bootstrap_schema.png", width = 16, height = 11, units = "in", res = 300, type = "cairo")
draw_pipeline_schema()
invisible(dev.off())

svg("docs/age_comp_bootstrap_schema.svg", width = 16, height = 11)
draw_pipeline_schema()
invisible(dev.off())

cat("Wrote docs/age_comp_bootstrap_schema.png and docs/age_comp_bootstrap_schema.svg\n")
