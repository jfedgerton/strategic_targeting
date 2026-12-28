// Rung 2d (Dec 27 2026, PI: "go ahead and fix the problems"): rung 2b + a COALITION-SPECIFIC target random effect, to test the audit's
// cancellation concern (target appeal may differ by mode). Each target state-era k has b_k on every attack row (both modes, as in 2b)
// plus c_k = sig_c * zc_k on its COALITION rows only. c_k is the part of k's appeal that coalitions see and solo attackers do not, so it no
// longer cancels in coalition - solo; the coal - solo contrasts are now net of it. Like b_k it is assumed independent of the gaps.
// Read: sig_c (size of mode-specific target appeal) and whether the coal - solo contrasts survive. Below is rung 2b's description.
// Rung 2b of the Bayes ladder (Dec 27 2026, PI: "Yes let's see that too"): rung 2a + a TARGET random intercept in stage 1.
// b_k = sig_b * zb_k per target state-era k (eras 1816-1913, 1914-45, 1946-91, 1992-2014), added to every stage-1 attack row whose target is k,
// for both modes (solo and coalition share the target's effect). Assumed independent of the gaps, so the stage-1 slope LEVELS become a blend of
// within- and between-target effects; the role CONTRASTS (coalition - solo) are untouched because b_k cancels across the two modes.
// Stage 2 is as in rung 2a (plug-in theta, no target effect). Everything below is rung 2a's description.
// Joint likelihood of stage 1 and stage 2 with FIXED (unpooled) role surfaces, as in rung 0, plus a shared latent sender effect:
//   a_s = sig_a * za_s per STATE. Stage 1: added to every attack row of a choice set whose decider is s (constant within the set,
//   so it moves attack vs stay out only and leaves the between-target comparison untouched). Stage 2: lam_a * a_s added to every
//   join option of candidate s (lam_a > 0: belligerent states also join more). Stage-2 dispute effect e_d = sig_e * ze_d on every
//   join option (a "big war" joining factor). No target random effect (it competes with the between-target comparison); the stage-1
//   target trait enters stage 2 only through the plug-in theta columns already in the stage-2 design, as in the main frame.
// Stage 1: staying-out conditional logit on the sampled export of R/s1_stayout.R --export (stay out | attack j alone | attack j in a coalition).
//          eta = X1 * b1 + off1 (off1 = log(J_g / K_g), McFadden alternative-sampling correction; 0 on the stay-out row).
//          Stratum weight w1 (1/n co-starter weight on war strata, 1 / rate on sampled no-war strata). Weighted = pseudo-likelihood.
// Stage 2: monthly multinomial logit, out = 0 | A = 1 | B = 2 | O = 3, availability masks, stay-out rows subsampled at rate r,
//          off2 = log(1 / r) added to every join utility (exact for the slopes). Row weight w2 (1 in the main spec).
// Surfaces: the five terms (dM, dM2, dR, dR2, dMR) of each role sit at column indices sI (roles 1-2 = solo, coalition in X1)
//           and sA, sB, sO (in ZA, ZB, ZO). Generated quantities give each role's utility at six gap points (surface part only).
data {
  int<lower=1> N1; int<lower=1> K1; matrix[N1, K1] X1; vector[N1] off1;
  int<lower=1> G1; array[G1] int<lower=1, upper=N1> g_start; array[G1] int<lower=1, upper=N1> g_end;
  array[G1] int<lower=1, upper=N1> g_ch; vector<lower=0>[G1] w1;
  array[2, 5] int<lower=1, upper=K1> sI;
  int<lower=1> N2; int<lower=1> KA; int<lower=1> KB; int<lower=1> KO;
  matrix[N2, KA] ZA; matrix[N2, KB] ZB; matrix[N2, KO] ZO;
  array[N2] int<lower=0, upper=1> avA; array[N2] int<lower=0, upper=1> avB; array[N2] int<lower=0, upper=1> avO;
  array[N2] int<lower=0, upper=3> y2; vector<lower=0>[N2] w2; real off2;
  array[5] int<lower=1, upper=KA> sA; array[5] int<lower=1, upper=KB> sB; array[5] int<lower=1, upper=KO> sO;
  real<lower=0> prior_sd;                       // surface and control terms: normal(0, prior_sd); plan default 2.5 for controls, 1 for surface
  real<lower=0> prior_sd_int;                   // constants (k_g, aA, aB, aO)
  array[K1] int<lower=0, upper=1> is_const1;    // 1 marks a stage-1 constant column (k_bil, k_coal)
  int<lower=0, upper=1> use_s1; int<lower=0, upper=1> use_s2;
  int<lower=1> NS;                                       // states (deciders / candidates)
  array[N1] int<lower=1, upper=NS> s1_send;              // stage-1 row: the deciding state
  array[N1] int<lower=0, upper=1> s1_att;                // 1 on attack rows, 0 on the stay-out row
  array[N2] int<lower=1, upper=NS> s2_cand;              // stage-2 row: the candidate state
  int<lower=1> D2; array[N2] int<lower=1, upper=D2> s2_disp;
  real<lower=0> sd_re;                                   // half-normal scale of sig_a, sig_e, sig_b
  int<lower=1> SE;                                       // target state-eras
  array[N1] int<lower=0, upper=SE> s1_targ;              // stage-1 row: target state-era (0 on the stay-out row)
  array[N1] int<lower=0, upper=1> s1_coal;               // 1 on coalition attack rows
}
transformed data {
  // six gap points (dM, dR): M-1, M+1, R-1, R+1, diagonal (-1, +1), MR (+1, +1)
  matrix[6, 5] P;
  { array[6, 2] real g = {{-1, 0}, {1, 0}, {0, -1}, {0, 1}, {-1, 1}, {1, 1}};
    for (p in 1:6) P[p] = [g[p, 1], g[p, 1]^2, g[p, 2], g[p, 2]^2, g[p, 1] * g[p, 2]]; }
  // stay-out row of each stage-2 option is the reference: utilities vector v = [0, UA, UB, UO]
}
parameters {
  vector[K1] b1;
  real aA; real aB; real aO;
  vector[KA] gA; vector[KB] gB; vector[KO] gO;
  vector[NS] za; vector[D2] ze; real<lower=0> sig_a; real<lower=0> sig_e; real<lower=0> lam_a;
  vector[SE] zb; real<lower=0> sig_b;
  vector[SE] zc; real<lower=0> sig_c;
}
transformed parameters {
  vector[NS] a_eff = sig_a * za; vector[D2] e_eff = sig_e * ze; vector[SE] b_eff = sig_b * zb;
  vector[SE] c_eff = sig_c * zc;
}
model {
  for (k in 1:K1) b1[k] ~ normal(0, is_const1[k] == 1 ? prior_sd_int : prior_sd);
  gA ~ normal(0, prior_sd); gB ~ normal(0, prior_sd); gO ~ normal(0, prior_sd);
  aA ~ normal(0, prior_sd_int); aB ~ normal(0, prior_sd_int); aO ~ normal(0, prior_sd_int);
  za ~ std_normal(); ze ~ std_normal(); sig_a ~ normal(0, sd_re); sig_e ~ normal(0, sd_re); lam_a ~ normal(0, 1);
  zb ~ std_normal(); sig_b ~ normal(0, sd_re);
  zc ~ std_normal(); sig_c ~ normal(0, sd_re);
  if (use_s1 == 1) {
    vector[N1] eta = X1 * b1 + off1;
    for (n in 1:N1) if (s1_att[n] == 1) eta[n] += a_eff[s1_send[n]] + b_eff[s1_targ[n]];
    for (n in 1:N1) if (s1_coal[n] == 1) eta[n] += c_eff[s1_targ[n]];
    for (g in 1:G1) target += w1[g] * (eta[g_ch[g]] - log_sum_exp(eta[g_start[g]:g_end[g]]));
  }
  if (use_s2 == 1) {
    vector[N2] common = lam_a * a_eff[s2_cand] + e_eff[s2_disp];
    vector[N2] UA = aA + off2 + ZA * gA + common;
    vector[N2] UB = aB + off2 + ZB * gB + common;
    vector[N2] UO = aO + off2 + ZO * gO + common;
    for (i in 1:N2) {
      vector[4] v = [0, negative_infinity(), negative_infinity(), negative_infinity()]';
      if (avA[i] == 1) v[2] = UA[i];
      if (avB[i] == 1) v[3] = UB[i];
      if (avO[i] == 1) v[4] = UO[i];
      target += w2[i] * (v[y2[i] + 1] - log_sum_exp(v));
    }
  }
}
generated quantities {
  // role order: 1 solo, 2 coalition (stage 1), 3 attacker-side joiner A, 4 defender-side joiner B, 5 co-originator O (stage 2)
  matrix[5, 5] beta_role;   // surface coefficients (dM, dM2, dR, dR2, dMR) by role
  matrix[5, 6] U;           // surface utility at the six gap points, by role
  for (j in 1:5) { beta_role[1, j] = b1[sI[1, j]]; beta_role[2, j] = b1[sI[2, j]];
                   beta_role[3, j] = gA[sA[j]]; beta_role[4, j] = gB[sB[j]]; beta_role[5, j] = gO[sO[j]]; }
  for (r in 1:5) U[r] = (P * beta_role[r]')';
}
