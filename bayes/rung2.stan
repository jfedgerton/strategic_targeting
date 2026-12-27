// Rung 2 of the Bayes ladder (plan doc "Bayes plan", rung 2 approved Dec 26 2026): rung 1 plus latent ADDITIVE effects shared across stages.
//   a[s]   sender effect of STATE s (propensity to fight; per state, not state-era: a state-era has too few state-years to identify it). Stage 1: added to every attack option (not to staying out), loading 1.
//          Stage 2: added to every join option of candidate k with one loading lam_a.
//   b[k]   target effect of state-era k (attractiveness as a target). Stage 1: added to every attack option on target k.
//          Stage 2: the dispute's mean target effect bbar[d] enters options A, B, O with loadings lam_A, lam_B, lam_O (replaces plug-in theta).
//   eta[d] stage-2 dispute effect shared across the join options (the war's overall pull; must be in before lam_* are read, Dec 21 lesson).
//   Mundlak means of the gaps by sender-era and target-era enter as ordinary columns of X1 / Z* (built in data prep), so a and b are not
//   asked to carry the between-state part of the surface. No stage-1 dispute effect (only the chosen option has a dispute).
//   All effects non-centred; sd ~ half-N(0, sd_re); loadings ~ N(0, 1); lam_a > 0 (sign set: belligerent states also join more; Dec 27 fix for sign flips).
// The rung-1 pooled surfaces follow unchanged.
// Rung 1 of the Bayes ladder (plan doc "Bayes plan: hierarchical targeting surfaces with a grand mean", Dec 25 2026).
// Same likelihood and data as rung 0 (bayes/rung0.stan). Only the five surface coefficients of each role are pooled:
//   beta_r = c_r * (beta_bar + delta_r),  delta_r = tau .* z_r,  z_r ~ N(0, I)   (non-centred)
//   roles r: 1 solo (c fixed at 1), 2 coalition, 3 attacker-side joiner A, 4 defender-side joiner B, 5 co-originator O.
//   c_r carries the scale difference between stage 1 (target choice) and stage 2 (monthly joining); log c_r ~ N(0, sd_logc).
//   beta_bar ~ N(0, sd_bar); tau ~ half-N(0, sd_tau) (plan default 0.5; sensitivity 0.25 and 1). Constants and non-surface terms stay unpooled.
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
  real<lower=0> sd_bar; real<lower=0> sd_tau; real<lower=0> sd_logc;
  // rung 2: latent additive effects
  int<lower=1> SE;                                       // state-era units (targets)
  int<lower=1> NS;                                       // states (senders / candidates)
  array[N1] int<lower=1, upper=NS> s1_send;              // stage-1 row: the deciding state
  array[N1] int<lower=0, upper=SE> s1_targ;              // stage-1 row: target state-era (0 on the stay-out row)
  array[N2] int<lower=1, upper=NS> s2_cand;              // stage-2 row: the candidate state
  int<lower=1> D2; array[N2] int<lower=1, upper=D2> s2_disp;
  int<lower=1> NT; array[D2] int<lower=1> dt_start; array[D2] int<lower=0> dt_end; array[NT] int<lower=1, upper=SE> dt_idx;  // dispute -> target state-eras
  real<lower=0> sd_re;
  int<lower=0> KQ; matrix[SE, KQ] Qb;                    // orthonormal basis of target-level covariates (1, M, R); b_eff is kept orthogonal to it
}
transformed data {
  // six gap points (dM, dR): M-1, M+1, R-1, R+1, diagonal (-1, +1), MR (+1, +1)
  matrix[6, 5] P;
  { array[6, 2] real g = {{-1, 0}, {1, 0}, {0, -1}, {0, 1}, {-1, 1}, {1, 1}};
    for (p in 1:6) P[p] = [g[p, 1], g[p, 1]^2, g[p, 2], g[p, 2]^2, g[p, 1] * g[p, 2]]; }
  // non-surface columns of each design (stay unpooled)
  int n1 = K1 - 10; int nA = KA - 5; int nB = KB - 5; int nO = KO - 5;
  array[n1] int ns1; array[nA] int nsA; array[nB] int nsB; array[nO] int nsO;
  { int j = 1; for (k in 1:K1) { int s_ = 0; for (r in 1:2) for (t in 1:5) if (sI[r, t] == k) s_ = 1; if (s_ == 0) { ns1[j] = k; j += 1; } } }
  { int j = 1; for (k in 1:KA) { int s_ = 0; for (t in 1:5) if (sA[t] == k) s_ = 1; if (s_ == 0) { nsA[j] = k; j += 1; } } }
  { int j = 1; for (k in 1:KB) { int s_ = 0; for (t in 1:5) if (sB[t] == k) s_ = 1; if (s_ == 0) { nsB[j] = k; j += 1; } } }
  { int j = 1; for (k in 1:KO) { int s_ = 0; for (t in 1:5) if (sO[t] == k) s_ = 1; if (s_ == 0) { nsO[j] = k; j += 1; } } }
}
parameters {
  vector[5] beta_bar; vector<lower=0>[5] tau; matrix[5, 5] z;   // z[r] = standardized deviation of role r
  vector[4] logc;                                                 // roles 2-5; role 1 (solo) fixed at c = 1
  vector[n1] b1_ns; vector[nA] gA_ns; vector[nB] gB_ns; vector[nO] gO_ns;
  real aA; real aB; real aO;
  vector[NS] za; vector[SE] zb; vector[D2] ze; real<lower=0> sig_a; real<lower=0> sig_b; real<lower=0> sig_e;
  real<lower=0> lam_a; real lam_A; real lam_B; real lam_O;
}
transformed parameters {
  vector[NS] a_eff = sig_a * za; vector[SE] b_eff = sig_b * (KQ > 0 ? zb - Qb * (Qb' * zb) : zb);  // Dec 27: orthogonal to target M, R -> dM, dR are total effects
  vector[D2] e_eff = sig_e * ze;
  vector[D2] bbar;
  for (d in 1:D2) bbar[d] = dt_end[d] >= dt_start[d] ? mean(b_eff[dt_idx[dt_start[d]:dt_end[d]]]) : 0;
  vector[5] c = append_row(1, exp(logc));
  matrix[5, 5] beta_role;                                         // rows = roles, cols = (dM, dM2, dR, dR2, dMR)
  for (r in 1:5) beta_role[r] = c[r] * (beta_bar + tau .* z[r]')';
  vector[K1] b1; vector[KA] gA; vector[KB] gB; vector[KO] gO;
  b1[ns1] = b1_ns; gA[nsA] = gA_ns; gB[nsB] = gB_ns; gO[nsO] = gO_ns;
  for (t in 1:5) { b1[sI[1, t]] = beta_role[1, t]; b1[sI[2, t]] = beta_role[2, t];
                   gA[sA[t]] = beta_role[3, t]; gB[sB[t]] = beta_role[4, t]; gO[sO[t]] = beta_role[5, t]; }
}
model {
  beta_bar ~ normal(0, sd_bar); tau ~ normal(0, sd_tau); to_vector(z) ~ std_normal(); logc ~ normal(0, sd_logc);
  for (j in 1:n1) b1_ns[j] ~ normal(0, is_const1[ns1[j]] == 1 ? prior_sd_int : prior_sd);
  gA_ns ~ normal(0, prior_sd); gB_ns ~ normal(0, prior_sd); gO_ns ~ normal(0, prior_sd);
  za ~ std_normal(); zb ~ std_normal(); ze ~ std_normal(); sig_a ~ normal(0, sd_re); sig_b ~ normal(0, sd_re); sig_e ~ normal(0, sd_re);
  lam_a ~ normal(0, 1); lam_A ~ normal(0, 1); lam_B ~ normal(0, 1); lam_O ~ normal(0, 1);
  aA ~ normal(0, prior_sd_int); aB ~ normal(0, prior_sd_int); aO ~ normal(0, prior_sd_int);
  if (use_s1 == 1) {
    vector[N1] eta = X1 * b1 + off1;
    for (n in 1:N1) if (s1_targ[n] > 0) eta[n] += a_eff[s1_send[n]] + b_eff[s1_targ[n]];
    for (g in 1:G1) target += w1[g] * (eta[g_ch[g]] - log_sum_exp(eta[g_start[g]:g_end[g]]));
  }
  if (use_s2 == 1) {
    vector[N2] common = lam_a * a_eff[s2_cand] + e_eff[s2_disp];
    vector[N2] UA = aA + off2 + ZA * gA + common + lam_A * bbar[s2_disp];
    vector[N2] UB = aB + off2 + ZB * gB + common + lam_B * bbar[s2_disp];
    vector[N2] UO = aO + off2 + ZO * gO + common + lam_O * bbar[s2_disp];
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
  matrix[5, 6] U;           // surface utility at the six gap points, by role
  matrix[5, 6] U_shape;     // the same divided by c_r (shape on the common scale; the quantity the cross-stage contrasts compare)
  for (r in 1:5) { U[r] = (P * beta_role[r]')'; U_shape[r] = U[r] / c[r]; }
  vector[6] U_bar = P * beta_bar;  // grand-mean surface at the six points
}
