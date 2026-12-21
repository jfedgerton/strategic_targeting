// Joint stage 1-2 model with a shared target random effect u (one per state).
// Stage 1: conditional logit over candidate targets, utility X1*beta + u[target]; weighted by the pipeline unit weight.
// Stage 2: monthly multinomial logit (out = 0, A = 1, B = 2, O = 3) with availability masks; each join option gets
//          lam_k * ubar[dispute], ubar = mean u over the target side at onset (TSW rows sum to 1).
//          Stay-out rows are subsampled at rate r; 'off' = log(1/r) is added to every join utility (exact for the MNL slopes).
// Flags: est_u = 0 fixes u = 0; est_lam = 0 fixes lam = 0; use_s1 / use_s2 switch each likelihood on (for fidelity checks).
data {
  int<lower=1> S;
  // stage 1
  int<lower=1> N1; int<lower=1> K1; matrix[N1, K1] X1; array[N1] int<lower=1, upper=S> st1;
  int<lower=1> G1; array[G1] int<lower=1, upper=N1> g_start; array[G1] int<lower=1, upper=N1> g_end;
  array[G1] int<lower=1, upper=N1> g_ch; vector<lower=0>[G1] w1;
  // stage 2
  int<lower=1> N2; int<lower=1> KA; int<lower=1> KB; int<lower=1> KO;
  matrix[N2, KA] ZA; matrix[N2, KB] ZB; matrix[N2, KO] ZO;
  array[N2] int<lower=0, upper=1> avA; array[N2] int<lower=0, upper=1> avB; array[N2] int<lower=0, upper=1> avO;
  array[N2] int<lower=0, upper=3> y2;
  int<lower=1> D; array[N2] int<lower=1, upper=D> d2; matrix[D, S] TSW;
  real off;
  int<lower=0, upper=1> est_u; int<lower=0, upper=1> est_lam;
  int<lower=0, upper=1> est_v;           // dispute random intercept in stage 2, shared by A, B, O (Dec 21 fix)
  int<lower=0, upper=1> use_s1; int<lower=0, upper=1> use_s2;
}
parameters {
  vector[K1] beta;
  real aA; real aB; real aO;
  vector[KA] gA; vector[KB] gB; vector[KO] gO;
  vector[3 * est_lam] lam;               // A, B, O loadings
  vector<lower=0>[est_u] sigma_u;
  vector[S * est_u] z;                   // non-centered
  vector<lower=0>[est_v] sigma_v;
  vector[D * est_v] zv;                  // non-centered dispute effects
}
transformed parameters {
  vector[S] u = rep_vector(0, S);
  if (est_u == 1) u = sigma_u[1] * z;
}
model {
  beta ~ normal(0, 1); gA ~ normal(0, 1); gB ~ normal(0, 1); gO ~ normal(0, 1);
  aA ~ normal(0, 5); aB ~ normal(0, 5); aO ~ normal(0, 5);
  lam ~ normal(0, 1); sigma_u ~ normal(0, 1); z ~ std_normal();
  sigma_v ~ normal(0, 1); zv ~ std_normal();
  if (use_s1 == 1) {
    vector[N1] eta = X1 * beta + u[st1];
    for (g in 1:G1) target += w1[g] * (eta[g_ch[g]] - log_sum_exp(eta[g_start[g]:g_end[g]]));
  }
  if (use_s2 == 1) {
    vector[D] ub = TSW * u;
    vector[N2] UA = aA + off + ZA * gA;
    vector[N2] UB = aB + off + ZB * gB;
    vector[N2] UO = aO + off + ZO * gO;
    if (est_lam == 1) { UA += lam[1] * ub[d2]; UB += lam[2] * ub[d2]; UO += lam[3] * ub[d2]; }
    if (est_v == 1) { vector[N2] vd = sigma_v[1] * zv[d2]; UA += vd; UB += vd; UO += vd; }
    for (i in 1:N2) {
      vector[4] v = [0, negative_infinity(), negative_infinity(), negative_infinity()]';
      if (avA[i] == 1) v[2] = UA[i];
      if (avB[i] == 1) v[3] = UB[i];
      if (avO[i] == 1) v[4] = UO[i];
      target += v[y2[i] + 1] - log_sum_exp(v);
    }
  }
}
generated quantities {
  // side-specific pull, robust to a common dispute-level joining factor: B vs A and O vs A
  real lam_BA = est_lam == 1 ? lam[2] - lam[1] : 0;
  real lam_OA = est_lam == 1 ? lam[3] - lam[1] : 0;
}
