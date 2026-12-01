data {
  int<lower=1> N; //Number of of observations
  int<lower=1> N_ij_dyad; // Number individual dyads (same |ij|)
  int<lower=1> N_ij_m; // Number individual dyads distinguished by reporter (same |ij|m)
  int<lower=1> N_ij; // Number individual directed dyads
  int<lower=1> N_i_j; // Number of individuals
  int<lower=1> N_k_l; // Number of households
  int<lower=1> N_kl_dyad; // Number of household dyads
  int<lower=1> N_kl_m;
  array[N] int<lower=1, upper=N_i_j>  i_ID; //donor ID
  array[N] int<lower=1, upper=N_i_j>  j_ID; //receiver ID
  array[N] int<lower=1, upper=N_i_j>  m_ID; //reporter ID
  array[N] int<lower=1, upper=N_ij_dyad> ij_dyad_ID; //Dyad ID
  array[N] int<lower=1, upper=N_ij_m> ij_dyad_m_ID; // Dyad ID plus Reporter ID 
  array[N] int<lower=1, upper=2> ij_dyad_mindex; //Distinguish by reporter once filtered by dyad
  array[N] int<lower=1, upper=2> ij_dyad_mrole;
  //array[N] int<lower=0, upper=1> ij_dyad_mrole_donor; //Indicator donor
  array[N] int<lower=0, upper=1> ij_dyad_mrole_recip; //Indicator recipient
  array[N] int<lower=0, upper=1> y; //Response  
  array[N] int<lower=1, upper=2> ij_dyad_ID_rec; //Distinguish outgoing and incoming once filtered by dyad
  array[N] int<lower=0, upper=N_k_l> k_ID; //Donor Household ID
  array[N] int<lower=0, upper=N_k_l> l_ID; //Receiver Household ID
  array[N] int<lower=1, upper=N_kl_dyad> kl_dyad_ID; //Household Dyad ID
  array[N] int<lower=1, upper=2> k_in_dyad;
  array[N] int<lower=1, upper=N_k_l> m_hh_ID;
  array[N] int<lower=1, upper=N_kl_m> m_hh_dyad_ID;
  //int<lower=1, upper=N_k_l> household_index_1[N_kl_dyad, 2];
  //int<lower=1, upper=N_k_l> household_index_2[N_kl_dyad, 2];
  int directed_dyad_index[N_ij, 8];
}
parameters {
  matrix[2,N_i_j] z_i_j_r; //v_i_j_r[m_ID[n],1] is reporter effect as actor, and v_i_j_r[m_ID[n],2] is reporter effect as partner
  vector[N_ij_m] z_ij_dyad_r;  // v_ij_dyad_r[ij_d_m_ID[n]] is an effect correlating reports on the same relationship
  matrix[2,N_i_j] z_i_j; //v_i_j[i_ID[n],1] is the donor effect, and v_i_j[j_ID[n],2] is the recepient effect
  matrix[2,N_ij_dyad] z_ij_dyad; //individual dyad effects
  matrix[2,N_k_l] z_k_l_r; 
  vector[N_kl_m] z_kl_dyad_r;
  matrix[2,N_k_l] z_k_l;
  matrix[2,N_kl_dyad] z_kl_dyad;
  cholesky_factor_corr[2] L_Rho_v_i_j_r;
  cholesky_factor_corr[2] L_Rho_v_i_j;
  cholesky_factor_corr[2] L_Rho_v_ij_dyad;
  cholesky_factor_corr[2] L_Rho_v_k_l_r;
  cholesky_factor_corr[2] L_Rho_v_k_l;
  cholesky_factor_corr[2] L_Rho_v_kl_dyad;
  vector<lower=0>[2] tau_v_i_j_r;
  vector<lower=0>[2] tau_v_i_j;
  real<lower=0> tau_v_ij_dyad_r;
  real<lower=0> tau_v_ij_dyad;
  vector<lower=0>[2] tau_v_k_l_r;
  vector<lower=0>[2] tau_v_k_l;
  real<lower=0> tau_v_kl_dyad_r;
  real<lower=0> tau_v_kl_dyad;
  array[2] real b;
}
transformed parameters{
  matrix[N_i_j,2] v_i_j_r;
  vector[N_ij_m] v_ij_dyad_r;
  matrix[N_i_j,2] v_i_j;
  matrix[N_ij_dyad,2] v_ij_dyad;
  vector[2] tau_v_ij_d_temp;
  matrix[N_k_l,2] v_k_l_r;
  vector[N_kl_m] v_kl_dyad_r;
  matrix[N_k_l,2] v_k_l;
  matrix[N_kl_dyad,2] v_kl_dyad;
  vector[2] tau_v_kl_d_temp;
  v_i_j_r = (diag_pre_multiply ( tau_v_i_j_r, L_Rho_v_i_j_r) * z_i_j_r)';
  v_ij_dyad_r = tau_v_ij_dyad_r*z_ij_dyad_r;
  v_i_j = (diag_pre_multiply ( tau_v_i_j, L_Rho_v_i_j) * z_i_j)';
  tau_v_ij_d_temp[1] = tau_v_ij_dyad;
  tau_v_ij_d_temp[2] = tau_v_ij_dyad;
  v_ij_dyad = (diag_pre_multiply ( tau_v_ij_d_temp, L_Rho_v_ij_dyad) * z_ij_dyad)';
  v_k_l_r = (diag_pre_multiply ( tau_v_k_l_r, L_Rho_v_k_l_r) * z_k_l_r)';
  v_kl_dyad_r = tau_v_kl_dyad_r*z_kl_dyad_r;
  v_k_l = (diag_pre_multiply ( tau_v_k_l, L_Rho_v_k_l) * z_k_l)';
  tau_v_kl_d_temp[1] = tau_v_kl_dyad;
  tau_v_kl_d_temp[2] = tau_v_kl_dyad;
  v_kl_dyad = (diag_pre_multiply ( tau_v_kl_d_temp, L_Rho_v_kl_dyad) * z_kl_dyad)';
  vector[N] z1;
  vector[N] z2;
  vector[N] mu1;
  vector[N] mu2;
  vector[N] mu3;
  vector[N] mu4;
  vector[N] mu;
  for (n in 1:N) { //top level model
    mu1[n] = b[1] + b[2]*ij_dyad_mrole_recip[n] + v_i_j_r[m_ID[n],ij_dyad_mrole[n]];
    mu2[n] = v_ij_dyad_r[ij_dyad_m_ID[n]];
    mu3[n] = v_k_l_r[m_hh_ID[n],ij_dyad_mrole[n]];
    mu4[n] = v_kl_dyad_r[m_hh_dyad_ID[n]];
    z1[n] = v_i_j[i_ID[n],1] + v_i_j[j_ID[n],2] + v_ij_dyad[ij_dyad_ID[n],ij_dyad_ID_rec[n]] ;
    z2[n] = v_k_l[k_ID[n],1] + v_k_l[l_ID[n],2] + v_kl_dyad[kl_dyad_ID[n],k_in_dyad[n]] ;
    mu[n] = mu1[n] + mu2[n] + mu3[n] + mu4[n] + z1[n] + z2[n];
  }
}
model {
  b ~ normal(0, 100);
  to_vector (z_i_j_r) ~ normal (0,1);
  z_ij_dyad_r ~ normal (0,1);
  to_vector (z_i_j) ~ normal (0,1);
  to_vector (z_ij_dyad) ~ normal (0,1);
  to_vector (z_k_l_r) ~ normal (0,1);
  z_kl_dyad_r ~ normal (0,1);
  to_vector (z_k_l) ~ normal (0,1);
  to_vector (z_kl_dyad) ~ normal (0,1);
  L_Rho_v_i_j_r ~ lkj_corr_cholesky(2);
  L_Rho_v_i_j ~ lkj_corr_cholesky(2);
  L_Rho_v_ij_dyad ~ lkj_corr_cholesky(2);
  L_Rho_v_k_l_r ~ lkj_corr_cholesky(2);
  L_Rho_v_k_l ~ lkj_corr_cholesky(2);
  L_Rho_v_kl_dyad ~ lkj_corr_cholesky(2);
  tau_v_i_j_r ~ exponential(1);
  tau_v_i_j ~ exponential(1);
  tau_v_ij_dyad_r ~ exponential(1);
  tau_v_ij_dyad ~ exponential(1);
  tau_v_k_l_r ~ exponential(1);
  tau_v_k_l ~ exponential(1);
  tau_v_kl_dyad_r ~ exponential(1);
  tau_v_kl_dyad ~ exponential(1);
  y ~ bernoulli(Phi(mu));
}
generated quantities {
  corr_matrix[2] Rho_v_i_j_r;
  corr_matrix[2] Rho_v_i_j;
  corr_matrix[2] Rho_v_ij_dyad;
  corr_matrix[2] Rho_v_k_l_r;
  corr_matrix[2] Rho_v_k_l;
  corr_matrix[2] Rho_v_kl_dyad;
  Rho_v_i_j_r = multiply_lower_tri_self_transpose(L_Rho_v_i_j_r);
  Rho_v_i_j = multiply_lower_tri_self_transpose(L_Rho_v_i_j);
  Rho_v_ij_dyad = multiply_lower_tri_self_transpose(L_Rho_v_ij_dyad);
  Rho_v_k_l_r = multiply_lower_tri_self_transpose(L_Rho_v_k_l_r);
  Rho_v_k_l = multiply_lower_tri_self_transpose(L_Rho_v_k_l);
  Rho_v_kl_dyad = multiply_lower_tri_self_transpose(L_Rho_v_kl_dyad);
  real<lower = 0> sigma_w_a;
  real<lower = 0> sigma_w_p;
  sigma_w_a = square(tau_v_i_j_r[1]) + square(tau_v_k_l_r[1]) + square(tau_v_kl_dyad_r) + square(tau_v_ij_dyad_r) + 1;
  sigma_w_p = square(tau_v_i_j_r[2]) + square(tau_v_k_l_r[2]) + square(tau_v_kl_dyad_r) + square(tau_v_ij_dyad_r) + 1;
  vector[2] eta[N_kl_dyad];
  vector[N_ij] eta_ind;
  vector[N_ij] eta_hh;
  vector[N_ij] pi;
  array[N] int<lower=0, upper=1> y_rep;
  //y_rep used for posterior predictive checks
  y_rep = bernoulli_rng(Phi(mu));
  //pi used to derive household network
  for(i in 1:N_ij){
    eta_ind[i] = v_i_j[directed_dyad_index[i][1]][1] + v_i_j[directed_dyad_index[i][2]][2] + v_ij_dyad[directed_dyad_index[i][3]][directed_dyad_index[i][4]]; 
    eta_hh[i] = v_k_l[directed_dyad_index[i][5]][1] + v_k_l[directed_dyad_index[i][6]][2] + v_kl_dyad[directed_dyad_index[i][7]][directed_dyad_index[i][8]];
    pi[i] = 0.5*Phi((b[1] + eta_ind[i] + eta_hh[i])/sqrt(sigma_w_a)) + 0.5*Phi((b[1] + b[2] + eta_ind[i] + eta_hh[i])/sqrt(sigma_w_p));
  }
}



