## R/paper_roles.R -- paper results, parts 1-2 (PI 2026-12-24 plan "Paper results: surfaces by role, pairwise tests, realized war positions,
## and goals"): the targeting surface of every role and every pair of roles tested against each other, with the STAYING-OUT model as stage 1.
##   Roles: stage 1 (R/s1_stayout.R, --infl=1): solo (bil) and coalition (coal) initiators; stage 2 (R/s2_monthly_main.R): attacker-side joiners
##   (A), defender-side joiners (B), co-originators (O).
##   Surfaces: u(dM, dR) = b_dM dM + b_dM2 dM^2 + b_dR dR + b_dR2 dR^2 + b_dMR dM dR on the grid dM, dR in -2..2 (PAIR_GRID), in each surface's
##   own utility units and, for the figure, divided by its spread over the grid (sigma, as the shape test), so all roles share one colour scale.
##   Within-stage pairs: coal - bil (three-way V of the staying-out fit), B - A, O - A, O - B (the MNL's V): pair_within / s2_pairs.
##   Cross-stage pairs (6): shape tests (pair_cross) with the joint covariance from stacked influence: staying-out dfbeta summed by dispute
##   (war strata) or by sampled no-war state-year (each its own unit, shared with no stage-2 dispute), and the MNL's dispute-summed scores.
##   Outputs (--out): pairwise_tests.csv and pairwise_maps.csv in R/fig_pairwise.R's format, surfaces_roles.csv, fig_surfaces_roles.png.
## Usage: Rscript R/paper_roles.R --s1=<s1_stayout out with s1_stayout_influence.rds> --s2=<s2_monthly_main out with s2_influence.rds> --out=<folder>
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); RD <- dirname(normalizePath(this_file))
for (f in c("s2_fit.R", "s2_pairwise.R")) source(file.path(RD, "lib", f))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
S1D <- opt("s1"); S2D <- opt("s2"); OUT <- opt("out")
stopifnot(!is.null(S1D), !is.null(S2D), !is.null(OUT), file.exists(file.path(S1D, "s1_stayout_influence.rds")), file.exists(file.path(S2D, "s2_influence.rds")))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")

## ---- 1. inputs ---------------------------------------------------------------------------------------------------------------------------
P1 <- readRDS(file.path(S1D, "s1_stayout_influence.rds")); P2 <- readRDS(file.path(S2D, "s2_influence.rds"))
b1 <- P1$b; V1 <- P1$V3; b2 <- P2$b; V2 <- P2$V
N1 <- list(bil = s1_surf_names("bil"), coal = s1_surf_names("coal")); N2 <- list(A = s2_surf_names("A"), B = s2_surf_names("B"), O = s2_surf_names("O"))
stopifnot(all(unlist(N1) %in% names(b1)), all(unlist(N1) %in% colnames(P1$I)), all(unlist(N2) %in% names(b2)), all(unlist(N2) %in% colnames(P2$I)),
          identical(colnames(P1$I), names(b1)), identical(colnames(P2$I), names(b2)))
## the staying-out coefficients must equal the ones written to s1_stayout_coef.csv
cf <- fread(file.path(S1D, "s1_stayout_coef.csv")); stopifnot(max(abs(cf$est - b1[cf$term])) < 1e-10)
## units: war strata are disputes ("1234"), no-war strata are "n<ccode>_<year>"; stage 2 units are disputes
u1 <- rownames(P1$I); u2 <- rownames(P2$I); stopifnot(!anyDuplicated(u1), !anyDuplicated(u2), !any(grepl("^s", u2)))
say("stage 1: %d units (%d disputes, %d states with sampled no-war years) | stage 2: %d disputes | shared disputes %d", length(u1), sum(!grepl("^s", u1)), sum(grepl("^s", u1)),
    length(u2), length(intersect(u1, u2)))

## ---- 2. surfaces by role ------------------------------------------------------------------------------------------------------------------
G <- PAIR_GRID(); X <- pair_X(G); Q <- pair_Q(G)
RL <- c(bil = "Solo initiators", coal = "Coalition initiators", A = "Attacker-side joiners", B = "Defender-side joiners", O = "Co-originators")
SU <- rbindlist(c(lapply(names(N1), function(r) { b <- b1[N1[[r]]]; s <- shape_of(unname(b), Q)$sigma; copy(G[, .(dM, dR)])[, `:=`(role = r, stage = "Stage 1", u = drop(X %*% b), sigma = s)] }),
                  lapply(names(N2), function(r) { b <- b2[N2[[r]]]; s <- shape_of(unname(b), Q)$sigma; copy(G[, .(dM, dR)])[, `:=`(role = r, stage = "Stage 2", u = drop(X %*% b), sigma = s)] })))
SU[, u_std := u / sigma]; stopifnot(SU[dM == 0 & dR == 0, all(abs(u) < 1e-12)])
fwrite(SU, file.path(OUT, "surfaces_roles.csv"))
PK <- SU[, .SD[which.max(u)], by = role][, .(role, peak_dM = dM, peak_dR = dR, peak_u = round(u, 2), sigma = round(sigma, 2))]
say("surface peaks on the grid: %s", paste(sprintf("%s (%.2f, %.2f)", PK$role, PK$peak_dM, PK$peak_dR), collapse = "; "))
print(PK)

## ---- 3. pairs ------------------------------------------------------------------------------------------------------------------------------
PW1 <- pair_within(b1, V1, N1$coal, N1$bil, "coal-bil", "S1", map = TRUE)
PW2 <- s2_pairs(list(b = b2, V = V2), map = TRUE)
VS <- stack_cov(P1$I, P2$I)
X12 <- VS[colnames(P1$I), colnames(P2$I)]; say("max |stacked cross-covariance| %.3g (from %d shared disputes)", max(abs(X12)), length(intersect(u1, u2)))
## the stacked V11 block is the stage-1 fit's covariance clustered by dispute (war strata) and by state (no-war state-years; GPT G-055),
## computed in R/s1_stayout.R from the same fit: equal by construction. This checks the stacking, not the clustering assumptions:
## dependence across a state's war and no-war decisions, and across repeated targets, is not in the cross-stage covariance (the within-stage
## stage-1 test uses the three-way V).
VU <- P1$VU; stopifnot(!is.null(VU), max(abs(VS[unlist(N1), unlist(N1)] - VU[unlist(N1), unlist(N1)])) < 1e-6 * max(abs(VU[unlist(N1), unlist(N1)])) + 1e-10)
XS <- list(); XM <- list()
for (r in names(N1)) for (al in names(N2)) { ix <- c(N1[[r]], N2[[al]])
  x <- pair_cross(b1[N1[[r]]], b2[N2[[al]]], VS[ix, ix], paste0(r, "-", al), map = TRUE); XS[[length(XS) + 1L]] <- x$tests; XM[[length(XM) + 1L]] <- x$map }
PWT <- rbind(PW1$tests, PW2$tests, rbindlist(XS))
PWT[, p := fifelse(grepl("PW$", stage), pchisq(est, se, lower.tail = FALSE), fifelse(grepl("P$", stage) & is.finite(se), 2 * pnorm(-abs(est / se)), NA_real_))]
fwrite(PWT, file.path(OUT, "pairwise_tests.csv")); fwrite(rbind(PW1$map, PW2$map, rbindlist(XM)), file.path(OUT, "pairwise_maps.csv"))
w <- PWT[axis %in% c("whole", "shape")]
say("pairs: %s", paste(sprintf("%s %.1f p %.3g", w$alt, w$est, w$p), collapse = "; "))
bd <- PWT[stage == "XSP" & axis == "c_boundary" & est != 0, alt]; say("shape tests at the c boundary (joiner surface flat vs the initiator's): %s", if (length(bd)) paste(bd, collapse = ", ") else "none")

## ---- 4. figure: surfaces by role ------------------------------------------------------------------------------------------------------
SU[, panel := factor(RL[role], levels = RL)]
lim <- max(abs(SU$u_std))
g <- ggplot(SU, aes(dM, dR)) + geom_raster(aes(fill = u_std)) +
  geom_contour(aes(z = u_std), colour = "grey20", linewidth = 0.25, breaks = seq(-6, 6, by = 0.5)) +
  geom_point(data = data.table(dM = 0, dR = 0), shape = 3, size = 2.5, colour = "black") +
  geom_point(data = SU[, .SD[which.max(u)], by = panel], shape = 21, size = 2.6, fill = "white", colour = "black") +
  facet_wrap(~ panel, ncol = 5) + coord_equal(expand = FALSE) +
  scale_fill_distiller(palette = "PuOr", direction = 1, limits = c(-lim, lim), name = "Utility vs a peer\n(SD units of\neach surface)") +
  scale_x_continuous(breaks = -2:2) + scale_y_continuous(breaks = -2:2) +
  labs(x = "Material gap (attacker or joiner minus target or side fought)", y = "Relational gap") +
  theme_bw(base_size = 10) + theme(strip.background = element_blank(), strip.text = element_text(size = 9.5, hjust = 0), panel.grid = element_blank())
# Shows: Targeting surfaces by role: heat maps, material gap across, relational gap up, five roles (solo, coalition, attacker-side joiners, defender-side joiners, co-originators); cross = peer, open dot = each surface's peak on the grid.
# Methods:
# 1. Stage 1: staying-out conditional logit (stay out / attack alone / attack in a coalition), main frame, rivalry control (R/s1_stayout.R).
# 2. Stage 2: monthly multinomial logit of joining the attacker side, the defender side, co-originating or staying out (R/s2_monthly_main.R).
# 3. Each surface is b_dM dM + b_dM2 dM^2 + b_dR dR + b_dR2 dR^2 + b_dMR dM dR, zero at the peer point, evaluated on gaps -2..2.
# 4. Each surface is divided by its own spread over the grid, so panels share a colour scale (the two stages' utilities are not on one scale).
ggsave(file.path(OUT, "fig_surfaces_roles.png"), g, width = 11, height = 3.4, dpi = 300, bg = "white")
say("PAPER_ROLES_DONE %s", OUT)
