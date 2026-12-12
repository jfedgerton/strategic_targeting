## tests/test_ladder.R -- synthetic-data checks for the main-text ladder (PI 2026-12-11): R/lib/s2.R S2_LADDER, R/lib/s2_cell.R s1_ladder_terms,
## s1_fit_fe(terms =), s1_contrasts and surf_contrasts on linear-gap models, tie_terms on designs without ties.
## Usage: Rscript tests/test_ladder.R   (no data needed; seed 123)
suppressPackageStartupMessages({ library(data.table); library(survival) })
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", f))
ok_all <- TRUE
check <- function(name, cond) { cat(sprintf("%-96s %s\n", name, if (isTRUE(cond)) "PASS" else "FAIL")); if (!isTRUE(cond)) ok_all <<- FALSE }
set.seed(123)

## ---- 1. ladder definitions ----
check("1a L5 is the main design", identical(S2_LADDER$L5, S2_REF_DESIGN))
check("1b likely in every A / B option, never in O", all(vapply(S2_LADDER, function(d) "likely" %in% d$A && "likely" %in% d$B && !"likely" %in% d$O, TRUE)))
check("1c L1 has no squared or interaction surface terms", !any(grepl("2$|dMR$", unlist(S2_LADDER$L1))))
check("1d no ties in L1, L2 (tie_terms all NA); ties in L3-L5", all(is.na(tie_terms(S2_LADDER$L1))) && all(is.na(tie_terms(S2_LADDER$L2))) &&
        all(vapply(S2_LADDER[c("L3", "L4", "L5")], function(d) !anyNA(tie_terms(d)) && !anyNA(tie_opp_terms(d)), TRUE)))
check("1e tie_terms of the main design unchanged", identical(unname(tie_terms(S2_REF_DESIGN)), c("A:tie_sum_A", "B:tie_sum_B", "O:tie_sum_A")))
check("1f no stage-2 controls in L1-L3", !any(c(S2_Z_TOWARD("A"), S2_Z_TOWARD("B"), unlist(S2_SIDECOMP)) %in% unlist(S2_LADDER[c("L1", "L2", "L3")])))
dump <- list(roles = c("bil", "coal"), Z_cols = c("z1", "z2"))
check("1g stage-1 term sets: L1 linear only, L2 = L3 surface, L4 = L5 = default (surface + Z)",
      identical(s1_ladder_terms(dump, "L1"), c("dM_bil", "dR_bil", "dM_coal", "dR_coal")) && identical(s1_ladder_terms(dump, "L2"), s1_terms(dump)) &&
        identical(s1_ladder_terms(dump, "L3"), s1_terms(dump)) && identical(s1_ladder_terms(dump, "L5"), c(s1_terms(dump), dump$Z_cols)) && identical(s1_ladder_terms(dump, "L4"), s1_ladder_terms(dump, "L5")))

## ---- 2. stage-1 contrasts ----
b_lin <- c(dM_bil = 0.3, dR_bil = -0.2, dM_coal = 0.1, dR_coal = 0.5)
c_lin <- s1_contrasts(b_lin, NULL, dump$roles)
check("2a linear contrasts are +/- the slope (no appended terms)", isTRUE(all.equal(c_lin[alt == "bil" & axis == "M", est], c(0.3, -0.3))) &&
        isTRUE(all.equal(c_lin[alt == "coal" & axis == "R", est], c(0.5, -0.5))) && nrow(c_lin) == 8)
b_q <- c(dM_bil = 0.3, dM2_bil = -0.1, dR_bil = -0.2, dR2_bil = 0.05, dMR_bil = 1, dM_coal = 0.1, dM2_coal = 0, dR_coal = 0.5, dR2_coal = -0.2, dMR_coal = 1)
c_q <- s1_contrasts(b_q, NULL, dump$roles)
check("2b surface contrasts unchanged: sg * linear + squared", isTRUE(all.equal(c_q[alt == "bil" & axis == "M", est], c(0.3 - 0.1, -0.3 - 0.1))) &&
        isTRUE(all.equal(c_q[alt == "coal" & axis == "R", est], c(0.5 - 0.2, -0.5 - 0.2))))

## ---- 3. stage-1 FE fit with a term set (synthetic conditional-logit data) ----
NE <- 400; K <- 6; TG <- 1:15
D <- rbindlist(lapply(seq_len(NE), function(e) { tg <- sample(TG, K); data.table(ev_id = e, disp = e, c2 = tg, type = e %% 2L, dM = rnorm(K), dR = rnorm(K), z1 = rnorm(K), z2 = rbinom(K, 1, .4)) }))
D[, `:=`(dM2 = dM^2, dR2 = dR^2, dMR = dM * dR)]
for (g in 0:1) for (v in c("dM", "dM2", "dR", "dR2", "dMR")) D[, paste0(v, "_", dump$roles[g + 1]) := get(v) * (type == g)]
fe <- setNames(rnorm(length(TG), 0, .7), TG)
D[, u := 0.8 * dM - 0.6 * dR - 0.3 * dR2 + 0.4 * z1 + fe[as.character(c2)] - log(-log(runif(.N)))]
D[, chosen := as.integer(u == max(u)), by = ev_id]; D[, w := 1]
ref <- names(sort(table(D[chosen == 1L, c2]), decreasing = TRUE))
f5 <- s1_fit_fe(D, dump, ref); f5b <- s1_fit_fe(D, dump, ref, terms = s1_ladder_terms(dump, "L5")); f1 <- s1_fit_fe(D, dump, ref, terms = s1_ladder_terms(dump, "L1"))
check("3a default term set = L5 term set (identical coefficients)", isTRUE(all.equal(coef(f5$m), coef(f5b$m))))
k1 <- names(coef(f1$m)); check("3b L1 fit has only linear gaps + target FE", setequal(k1[!grepl("^tfe", k1)], s1_ladder_terms(dump, "L1")))
check("3c L1 recovers the linear slopes roughly (dM > 0, dR < 0)", coef(f1$m)[["dM_bil"]] > 0.4 && coef(f1$m)[["dR_coal"]] < -0.2)

## ---- 4. stage-2 surface contrasts on a linear design (synthetic multinomial data) ----
W_REF <- 1L; N <- 3000
X <- data.table(dispnum = rep(1:300, each = 10), ccode = rep(1:10, 300), H = 5, likely = rbinom(N, 1, .5), dM_kA = rnorm(N), dR_kA = rnorm(N), dM_kB = rnorm(N), dR_kB = rnorm(N))
add_surface(X)
U <- cbind(A = -3 + 0.7 * X$sA_dM - 0.5 * X$sA_dR + X$likely, B = -3 + 0.4 * X$sB_dR + X$likely, O = ifelse(X$likely == 1, -4 + 0.3 * X$sA_dM, -Inf))
P <- exp(U) / (1 + rowSums(exp(U))); X[, y := apply(P, 1, function(p) sample(c("A", "B", "orig", "out"), 1, prob = c(p, 1 - sum(p))))]
fL <- fit_mnl(X, S2_LADDER$L1, "test L1"); sL <- surf_contrasts(fL)
check("4a linear stage-2 contrasts are +/- the slope, status 'ok (linear)'", all(sL$status == "ok (linear)") &&
        isTRUE(all.equal(sL[alt == "A" & axis == "M", est], c(1, -1) * fL$b[["A:sA_dM"]])) && isTRUE(all.equal(sL[alt == "B" & axis == "R", est], c(1, -1) * fL$b[["B:sB_dR"]])))
check("4b linear contrast SE = slope SE", isTRUE(all.equal(sL[alt == "A" & axis == "R" & gap == 1, se], sqrt(fL$V["A:sA_dR", "A:sA_dR"]))))
fS <- fit_mnl(X, S2_LADDER$L2, "test L2"); sS <- surf_contrasts(fS)
check("4c surface contrasts unchanged: sg * linear + squared", all(sS$status == "ok") && isTRUE(all.equal(sS[alt == "A" & axis == "M" & gap == -1, est], -fS$b[["A:sA_dM"]] + fS$b[["A:sA_dM2"]])))
## a requested squared term that the separation rule drops must stay NA (never silently linear)
fD <- fS; fD$drops$A <- "sA_dM2"; fD$design$A <- setdiff(fD$design$A, "sA_dM2"); fD$b <- fD$b[names(fD$b) != "A:sA_dM2"]; fD$V <- NULL
check("4d dropped squared term gives NA, not a linear contrast", all(is.na(surf_contrasts(fD)[alt == "A" & axis == "M", est])))

if (!ok_all) { cat("TEST_LADDER FAILED\n"); quit(status = 1) }
cat("TEST_LADDER PASSED\n")
