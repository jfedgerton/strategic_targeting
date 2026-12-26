// Rung 0 of the Bayes ladder (plan doc "Bayes plan: hierarchical targeting surfaces with a grand mean", Dec 25 2026).
// Unpooled Bayesian copy of the two frequentist fits, no random effects. Its only job: reproduce the clustered-SE point fits.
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
}
model {
  for (k in 1:K1) b1[k] ~ normal(0, is_const1[k] == 1 ? prior_sd_int : prior_sd);
  gA ~ normal(0, prior_sd); gB ~ normal(0, prior_sd); gO ~ normal(0, prior_sd);
  aA ~ normal(0, prior_sd_int); aB ~ normal(0, prior_sd_int); aO ~ normal(0, prior_sd_int);
  if (use_s1 == 1) {
    vector[N1] eta = X1 * b1 + off1;
    for (g in 1:G1) target += w1[g] * (eta[g_ch[g]] - log_sum_exp(eta[g_start[g]:g_end[g]]));
  }
  if (use_s2 == 1) {
    vector[N2] UA = aA + off2 + ZA * gA;
    vector[N2] UB = aB + off2 + ZB * gB;
    vector[N2] UO = aO + off2 + ZO * gO;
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
