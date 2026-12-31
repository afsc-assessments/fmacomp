/* =============================================================================
 * Package: fmacomp
 * File: src/bootstrap_kernel.c
 * Author: Steve Barbeaux (NOAA Fisheries, Alaska Fisheries Science Center)
 * License: CC0-1.0 (U.S. Government Public Domain)
 *
 * High-performance C kernel for 3-stage hierarchical fishery length, marginal
 * ALK/IALK age, Conditional Age-at-Length (CAAL), and Conditional Length-at-Age
 * (CLAA) bootstrap (`Vessel -> Haul -> Fish/Otolith`) with Option A centered
 * Dirichlet-Multinomial variance borrowing on single-vessel/single-haul strata.
 * =============================================================================
 */

#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Utils.h>
#include <math.h>
#include <string.h>

/* Normalize positive probabilities into `tmp_p` and call Rmath `rmultinom` */
static void draw_multinom_norm_c(int n_draw, const double *prb, int m,
                                 double *tmp_p, int *out_cnt) {
    if (m <= 0) return;
    if (m == 1) {
        out_cnt[0] = n_draw;
        return;
    }
    double s = 0.0;
    for (int j = 0; j < m; j++) {
        double v = prb[j] > 0.0 ? prb[j] : 0.0;
        tmp_p[j] = v;
        s += v;
    }
    if (s <= 0.0) {
        memset(out_cnt, 0, (size_t)m * sizeof(int));
        out_cnt[0] = n_draw;
        return;
    }
    for (int j = 0; j < m; j++) tmp_p[j] /= s;
    rmultinom(n_draw, tmp_p, m, out_cnt);
}

/* Option A centered Dirichlet-Multinomial draw on positive support cells */
static void draw_dirichlet_multinom_c(int n_fish, const double *q_pos, int m,
                                      double deff, double *out_q,
                                      double *tmp_p, int *tmp_cnt) {
    if (m <= 0) return;
    if (m == 1) {
        out_q[0] = 1.0;
        return;
    }
    int n_int = (n_fish < 1) ? 1 : n_fish;
    if (ISNAN(deff) || deff <= 1.0001) {
        draw_multinom_norm_c(n_int, q_pos, m, tmp_p, tmp_cnt);
        double inv_n = 1.0 / (double)n_int;
        for (int j = 0; j < m; j++) out_q[j] = (double)tmp_cnt[j] * inv_n;
        return;
    }
    if (deff >= (double)n_int) {
        draw_multinom_norm_c(1, q_pos, m, tmp_p, tmp_cnt);
        for (int j = 0; j < m; j++) out_q[j] = (double)tmp_cnt[j];
        return;
    }

    double alpha0 = ((double)n_int - deff) / (deff - 1.0);
    double sg = 0.0;
    for (int j = 0; j < m; j++) {
        double shp = alpha0 * q_pos[j];
        if (shp < 1e-8) shp = 1e-8;
        double g = rgamma(shp, 1.0);
        tmp_p[j] = g;
        sg += g;
    }
    if (!R_FINITE(sg) || sg <= 0.0) {
        draw_multinom_norm_c(1, q_pos, m, tmp_p, tmp_cnt);
        for (int j = 0; j < m; j++) out_q[j] = (double)tmp_cnt[j];
        return;
    }
    for (int j = 0; j < m; j++) tmp_p[j] /= sg;
    rmultinom(n_int, tmp_p, m, tmp_cnt);
    for (int j = 0; j < m; j++) out_q[j] = (double)tmp_cnt[j] / (double)n_int;
}

/* Option A DM draw on full vector `phat` (restricting RNG to positive support) */
static void draw_dm_full_vec_c(int n_samp, const double *phat, int K,
                               double deff, double *dst, int *pos_idx,
                               double *q_pos, double *out_q,
                               double *tmp_p, int *tmp_cnt) {
    memset(dst, 0, (size_t)K * sizeof(double));
    int m = 0;
    double sp = 0.0;
    for (int a = 0; a < K; a++) {
        if (phat[a] > 0.0) {
            pos_idx[m] = a;
            q_pos[m]   = phat[a];
            sp        += phat[a];
            m++;
        }
    }
    if (m <= 0 || sp <= 0.0) return;
    for (int j = 0; j < m; j++) q_pos[j] /= sp;
    draw_dirichlet_multinom_c(n_samp, q_pos, m, deff, out_q, tmp_p, tmp_cnt);
    for (int j = 0; j < m; j++) dst[pos_idx[j]] = out_q[j];
}

/* Row-normalize row-major (nrow x K) count matrix with optional fallback */
static void norm_alk_fallback_c(const double *cnt_mat, const double *fb_mat,
                                int nrow, int K, double *out_mat) {
    for (int r = 0; r < nrow; r++) {
        const double *crow = &cnt_mat[(size_t)r * K];
        double *orow = &out_mat[(size_t)r * K];
        double rs = 0.0;
        for (int a = 0; a < K; a++) rs += crow[a];
        if (rs > 0.0) {
            double inv_rs = 1.0 / rs;
            for (int a = 0; a < K; a++) orow[a] = crow[a] * inv_rs;
        } else if (fb_mat != NULL) {
            memcpy(orow, &fb_mat[(size_t)r * K], (size_t)K * sizeof(double));
        } else {
            memset(orow, 0, (size_t)K * sizeof(double));
        }
    }
}

/* Row-normalize coarse ALK matrix, filling empty rows from nearest non-empty bin */
static void norm_alk_coarse_nearest_c(const double *cnt_yc, int n_coarse, int K,
                                      double *out_yc, int *pos_rows) {
    int n_pos = 0;
    for (int r = 0; r < n_coarse; r++) {
        const double *crow = &cnt_yc[(size_t)r * K];
        double *orow = &out_yc[(size_t)r * K];
        double rs = 0.0;
        for (int a = 0; a < K; a++) rs += crow[a];
        if (rs > 0.0) {
            double inv_rs = 1.0 / rs;
            for (int a = 0; a < K; a++) orow[a] = crow[a] * inv_rs;
            pos_rows[n_pos++] = r;
        } else {
            memset(orow, 0, (size_t)K * sizeof(double));
        }
    }
    if (n_pos == 0 || n_pos == n_coarse) return;
    for (int r = 0; r < n_coarse; r++) {
        const double *crow = &cnt_yc[(size_t)r * K];
        double rs = 0.0;
        for (int a = 0; a < K; a++) rs += crow[a];
        if (rs <= 0.0) {
            int best_r = pos_rows[0];
            int best_d = abs(r - best_r);
            for (int p = 1; p < n_pos; p++) {
                int d = abs(r - pos_rows[p]);
                if (d < best_d) {
                    best_d = d;
                    best_r = pos_rows[p];
                }
            }
            memcpy(&out_yc[(size_t)r * K], &out_yc[(size_t)best_r * K],
                   (size_t)K * sizeof(double));
        }
    }
}

/* Project 1-cm length vector (unsexed or sexed) through row-major forward ALK */
static void project_forward_alk_c(const double *p_raw, int max_raw_len, int K,
                                  int use_sex, const double *prob_base,
                                  const double *prob_s1, const double *prob_s2,
                                  double *out_age) {
    if (!use_sex) {
        memset(out_age, 0, (size_t)K * sizeof(double));
        for (int l = 0; l < max_raw_len; l++) {
            double pl = p_raw[l];
            if (pl > 0.0) {
                const double *prow = &prob_base[(size_t)l * K];
                for (int a = 0; a < K; a++) out_age[a] += pl * prow[a];
            }
        }
        double sa = 0.0;
        for (int a = 0; a < K; a++) sa += out_age[a];
        if (sa > 0.0) {
            double inv_sa = 1.0 / sa;
            for (int a = 0; a < K; a++) out_age[a] *= inv_sa;
        }
        return;
    }

    int n_age_cells = 3 * K;
    memset(out_age, 0, (size_t)n_age_cells * sizeof(double));
    double *v1 = out_age;
    double *v2 = out_age + K;
    double *v3 = out_age + 2 * K;
    const double *p1 = p_raw;
    const double *p2 = p_raw + max_raw_len;
    const double *p3 = p_raw + 2 * max_raw_len;

    for (int l = 0; l < max_raw_len; l++) {
        if (p1[l] > 0.0) {
            double pl = p1[l];
            const double *r1 = &prob_s1[(size_t)l * K];
            for (int a = 0; a < K; a++) v1[a] += pl * r1[a];
        }
        if (p2[l] > 0.0) {
            double pl = p2[l];
            const double *r2 = &prob_s2[(size_t)l * K];
            for (int a = 0; a < K; a++) v2[a] += pl * r2[a];
        }
        if (p3[l] > 0.0) {
            double pl = p3[l];
            const double *r3 = &prob_base[(size_t)l * K];
            for (int a = 0; a < K; a++) v3[a] += pl * r3[a];
        }
    }
    double sa = 0.0;
    for (int i = 0; i < n_age_cells; i++) sa += out_age[i];
    if (sa > 0.0) {
        double inv_sa = 1.0 / sa;
        for (int i = 0; i < n_age_cells; i++) out_age[i] *= inv_sa;
    }
}

/* Accumulate binned CLAA joint surface J_bin[sx, k_bin, age] and write active slices
 * `mode_ialk == 0`: uses forward ALK (`prob_base`, `prob_s1`, `prob_s2`)
 * `mode_ialk == 1`: uses inverse key (`G_base`, `G_s1`, `G_s2`) + converged `pi_age`
 */
static void project_claa_slices_c(const double *p_raw, int max_raw_len,
                                  int K_bins, int K_ages, int use_sex,
                                  const int *raw_to_bin, int mode_ialk,
                                  const double *prob_base, const double *prob_s1, const double *prob_s2,
                                  const double *G_base, const double *G_s1, const double *G_s2,
                                  const double *pi_age,
                                  int n_slices, const int *sl_out, const int *sl_sex, const int *sl_age,
                                  double **ptr_boot_claa, int b_col, double *jbin_buf) {
    if (n_slices <= 0) return;
    int n_sx = use_sex ? 3 : 1;
    size_t ka_sz = (size_t)K_bins * K_ages;
    memset(jbin_buf, 0, (size_t)n_sx * ka_sz * sizeof(double));

    for (int sx = 0; sx < n_sx; sx++) {
        const double *p_sl = use_sex ? (p_raw + (size_t)sx * max_raw_len) : p_raw;
        double *jb_sl = jbin_buf + (size_t)sx * ka_sz;

        if (!mode_ialk) {
            const double *pr_mat = prob_base;
            if (use_sex) {
                if (sx == 0) pr_mat = prob_s1;
                else if (sx == 1) pr_mat = prob_s2;
            }
            for (int l = 0; l < max_raw_len; l++) {
                double pl = p_sl[l];
                if (pl > 0.0) {
                    int kb = raw_to_bin[l];
                    const double *prow = &pr_mat[(size_t)l * K_ages];
                    double *jrow = &jb_sl[(size_t)kb * K_ages];
                    for (int a = 0; a < K_ages; a++) jrow[a] += pl * prow[a];
                }
            }
        } else {
            const double *G_mat = G_base;
            const double *pi_sl = use_sex ? (pi_age + (size_t)sx * K_ages) : pi_age;
            if (use_sex) {
                if (sx == 0) G_mat = G_s1;
                else if (sx == 1) G_mat = G_s2;
            }
            double sum_pi = 0.0;
            for (int a = 0; a < K_ages; a++) sum_pi += pi_sl[a];
            if (sum_pi <= 0.0) continue;

            for (int l = 0; l < max_raw_len; l++) {
                double pl = p_sl[l];
                if (pl > 0.0) {
                    const double *Grow = &G_mat[(size_t)l * K_ages];
                    double denom = 0.0;
                    for (int a = 0; a < K_ages; a++) denom += Grow[a] * pi_sl[a];
                    if (denom > 1e-30) {
                        int kb = raw_to_bin[l];
                        double ratio = pl / denom;
                        double *jrow = &jb_sl[(size_t)kb * K_ages];
                        for (int a = 0; a < K_ages; a++) {
                            jrow[a] += ratio * Grow[a] * pi_sl[a];
                        }
                    }
                }
            }
        }
    }

    for (int s_i = 0; s_i < n_slices; s_i++) {
        int out_idx = sl_out[s_i];
        int sx_i    = use_sex ? sl_sex[s_i] : 0;
        int ag_i    = sl_age[s_i];
        if (sx_i < 0 || sx_i >= n_sx || ag_i < 0 || ag_i >= K_ages) continue;

        const double *jb_sl = jbin_buf + (size_t)sx_i * ka_sz;
        double col_sum = 0.0;
        for (int kb = 0; kb < K_bins; kb++) {
            col_sum += jb_sl[(size_t)kb * K_ages + ag_i];
        }
        if (col_sum > 1e-15) {
            double inv_cs = 1.0 / col_sum;
            double *dst = &ptr_boot_claa[out_idx][(size_t)b_col * K_bins];
            for (int kb = 0; kb < K_bins; kb++) {
                dst[kb] = jb_sl[(size_t)kb * K_ages + ag_i] * inv_cs;
            }
        }
    }
}

/* Build row-major (max_raw_len x K) inverse key G[l, a] = P(L=l | A=a)
 * Note: S_kern is column-major (max_raw_len x max_raw_len) from R!
 */
static void counts_to_ialk_G_c(const double *cnt_mat, const double *S_kern,
                               const double *fallback_G, int max_raw_len, int K,
                               int min_col_n, double *G_out, double *col_n,
                               double *sm_col) {
    for (int a = 0; a < K; a++) col_n[a] = 0.0;
    for (int l = 0; l < max_raw_len; l++) {
        const double *crow = &cnt_mat[(size_t)l * K];
        for (int a = 0; a < K; a++) col_n[a] += crow[a];
    }

    if (fallback_G != NULL) {
        memcpy(G_out, fallback_G, (size_t)max_raw_len * K * sizeof(double));
    } else {
        memset(G_out, 0, (size_t)max_raw_len * K * sizeof(double));
    }

    double thresh = (fallback_G == NULL) ? 1e-9 : (double)min_col_n;
    for (int a = 0; a < K; a++) {
        if (col_n[a] < thresh) continue;
        memset(sm_col, 0, (size_t)max_raw_len * sizeof(double));
        for (int l0 = 0; l0 < max_raw_len; l0++) {
            double c_val = cnt_mat[(size_t)l0 * K + a];
            if (c_val > 0.0) {
                const double *sk_col = &S_kern[(size_t)l0 * max_raw_len];
                for (int l = 0; l < max_raw_len; l++) {
                    sm_col[l] += sk_col[l] * c_val;
                }
            }
        }
        double s_tot = 0.0;
        for (int l = 0; l < max_raw_len; l++) s_tot += sm_col[l];
        if (s_tot > 0.0) {
            double inv_s = 1.0 / s_tot;
            for (int l = 0; l < max_raw_len; l++) {
                G_out[(size_t)l * K + a] = sm_col[l] * inv_s;
            }
        }
    }
}

/* Kimura-Chikuni (1987) EM solver on row-major G_mat (max_raw_len x K) */
static void solve_ialk_em_c(const double *p_len, const double *G_mat,
                            int max_raw_len, int K, int max_iter, double tol,
                            double *out_pi, int *act_idx, int *pos_l,
                            double *p_pos, double *pi_vec, double *pi_new) {
    memset(out_pi, 0, (size_t)K * sizeof(double));
    double tot_p = 0.0;
    int n_pos_l = 0;
    for (int l = 0; l < max_raw_len; l++) {
        if (p_len[l] > 0.0) {
            pos_l[n_pos_l] = l;
            p_pos[n_pos_l] = p_len[l];
            tot_p += p_len[l];
            n_pos_l++;
        }
    }
    if (tot_p <= 0.0 || n_pos_l == 0) return;
    double inv_tot_p = 1.0 / tot_p;
    for (int i = 0; i < n_pos_l; i++) p_pos[i] *= inv_tot_p;

    int n_act = 0;
    for (int a = 0; a < K; a++) {
        double cs = 0.0;
        for (int l = 0; l < max_raw_len; l++) cs += G_mat[(size_t)l * K + a];
        if (cs > 0.0) act_idx[n_act++] = a;
    }
    if (n_act == 0) return;
    if (n_act == 1) {
        out_pi[act_idx[0]] = 1.0;
        return;
    }

    double init_v = 1.0 / (double)n_act;
    for (int j = 0; j < n_act; j++) pi_vec[j] = init_v;

    for (int iter = 0; iter < max_iter; iter++) {
        memset(pi_new, 0, (size_t)n_act * sizeof(double));
        for (int idx = 0; idx < n_pos_l; idx++) {
            int l = pos_l[idx];
            const double *Grow = &G_mat[(size_t)l * K];
            double denom = 0.0;
            for (int j = 0; j < n_act; j++) denom += Grow[act_idx[j]] * pi_vec[j];
            if (denom < 1e-30) denom = 1e-30;
            double ratio = p_pos[idx] / denom;
            for (int j = 0; j < n_act; j++) pi_new[j] += Grow[act_idx[j]] * ratio;
        }
        double s_new = 0.0;
        for (int j = 0; j < n_act; j++) {
            pi_new[j] *= pi_vec[j];
            s_new += pi_new[j];
        }
        if (s_new <= 0.0) break;
        double inv_sn = 1.0 / s_new;
        double max_diff = 0.0;
        for (int j = 0; j < n_act; j++) {
            pi_new[j] *= inv_sn;
            double d = fabs(pi_new[j] - pi_vec[j]);
            if (d > max_diff) max_diff = d;
            pi_vec[j] = pi_new[j];
        }
        if (max_diff < tol) break;
    }

    for (int j = 0; j < n_act; j++) out_pi[act_idx[j]] = pi_vec[j];
}

static void deconvolve_ialk_c(const double *p_raw, int max_raw_len, int K,
                              int use_sex, const double *G_base,
                              const double *G_s1, const double *G_s2,
                              int max_iter, double tol, double *out_age,
                              int *act_idx, int *pos_l, double *p_pos,
                              double *pi_vec, double *pi_new, double *tmp_k) {
    if (!use_sex) {
        solve_ialk_em_c(p_raw, G_base, max_raw_len, K, max_iter, tol,
                        out_age, act_idx, pos_l, p_pos, pi_vec, pi_new);
        return;
    }
    int n_age_cells = 3 * K;
    memset(out_age, 0, (size_t)n_age_cells * sizeof(double));
    const double *p_slices[3] = { p_raw, p_raw + max_raw_len, p_raw + 2 * max_raw_len };
    const double *G_slices[3] = { G_s1, G_s2, G_base };

    for (int sx = 0; sx < 3; sx++) {
        double s_tot = 0.0;
        for (int l = 0; l < max_raw_len; l++) s_tot += p_slices[sx][l];
        if (s_tot > 0.0) {
            solve_ialk_em_c(p_slices[sx], G_slices[sx], max_raw_len, K, max_iter, tol,
                            tmp_k, act_idx, pos_l, p_pos, pi_vec, pi_new);
            double *dst = out_age + sx * K;
            for (int a = 0; a < K; a++) dst[a] = s_tot * tmp_k[a];
        }
    }
    double sa = 0.0;
    for (int i = 0; i < n_age_cells; i++) sa += out_age[i];
    if (sa > 0.0) {
        double inv_sa = 1.0 / sa;
        for (int i = 0; i < n_age_cells; i++) out_age[i] *= inv_sa;
    }
}

/* Main entry point: `.Call(C_run_three_stage_bootstrap, args_list)` */
SEXP C_run_three_stage_bootstrap(SEXP args) {
    int B          = INTEGER(VECTOR_ELT(args, 0))[0];
    int n_cells    = INTEGER(VECTOR_ELT(args, 1))[0];
    int n_years    = INTEGER(VECTOR_ELT(args, 2))[0];
    int n_yg       = INTEGER(VECTOR_ELT(args, 3))[0];
    int n_strata   = INTEGER(VECTOR_ELT(args, 4))[0];
    int use_sex    = INTEGER(VECTOR_ELT(args, 5))[0];

    const int    *s_year_idx = INTEGER(VECTOR_ELT(args, 6));
    const int    *s_yg_idx   = INTEGER(VECTOR_ELT(args, 7));
    const double *s_tons     = REAL(VECTOR_ELT(args, 8));
    const double *s_tnum_obs = REAL(VECTOR_ELT(args, 9));
    const double *s_deff     = REAL(VECTOR_ELT(args, 10));
    const int    *s_v_start  = INTEGER(VECTOR_ELT(args, 11));
    const int    *s_v_count  = INTEGER(VECTOR_ELT(args, 12));
    const int    *v_h_start  = INTEGER(VECTOR_ELT(args, 13));
    const int    *v_h_count  = INTEGER(VECTOR_ELT(args, 14));
    const double *h_snum     = REAL(VECTOR_ELT(args, 15));
    const double *h_stons    = REAL(VECTOR_ELT(args, 16));
    const int    *h_sfreq    = INTEGER(VECTOR_ELT(args, 17));
    const int    *h_ptr      = INTEGER(VECTOR_ELT(args, 18));
    const int    *h_cell     = INTEGER(VECTOR_ELT(args, 19));
    const int    *h_raw      = INTEGER(VECTOR_ELT(args, 20));
    const double *h_prb      = REAL(VECTOR_ELT(args, 21));
    int has_age_boot         = INTEGER(VECTOR_ELT(args, 22))[0];

    int n_total_hauls = LENGTH(VECTOR_ELT(args, 17));

    /* Unpack optional age & conditional (CAAL / CLAA) hierarchy parameters */
    int max_raw_len = 0, n_raw_cells = 0, K_ages = 0, n_age_cells = 0, n_coarse = 0;
    int alk_by_gear = 1, alk_borrow_code = 0, ialk_max_iter = 200;
    double ialk_tol = 1e-7;
    const int *l_to_coarse = NULL;
    const double *S_kern = NULL;
    int n_spec_years = 0, n_af_years = 0, n_af_yg = 0, n_borrow_years = 0, n_bor_afg = 0;
    const int *spec_is_annual = NULL, *spec_lf_yi = NULL, *spec_af_yi = NULL;
    const int *spec_yg_start = NULL, *spec_yg_count = NULL;
    const int *ag_gear_id = NULL, *ag_v_start = NULL, *ag_v_count = NULL;
    const int *av_h_start = NULL, *av_h_count = NULL;
    const int *ah_tot = NULL, *ah_ptr = NULL;
    const int *ao_len = NULL, *ao_sex = NULL, *ao_age = NULL;
    const double *ao_prb = NULL;
    const int *spec_afg_start = NULL, *spec_afg_count = NULL;
    const int *afg_ann_out_idx = NULL, *afg_ann_gear_id = NULL, *afg_ann_lf_gi = NULL;
    const int *bor_af_yi = NULL, *bor_lf_yi = NULL;
    const int *afg_bor_out_idx = NULL, *afg_bor_gear_id = NULL, *afg_bor_lf_gi = NULL;
    int n_age_hauls = 0;

    int do_caal = 0, do_claa = 0, K_bins = 0;
    const int *raw_to_bin = NULL;
    int n_caal_s = 0, n_caal_s_v1 = 0, n_caal_g = 0, n_caal_g_v1 = 0;
    const int *spec_caal_s_start = NULL, *spec_caal_s_count = NULL;
    const int *caal_s_mv_out = NULL, *caal_s_mv_sex = NULL, *caal_s_mv_bin = NULL;
    const int *caal_s_v1_out = NULL, *caal_s_v1_nsamp = NULL;
    const double *caal_s_v1_deff = NULL, *caal_s_v1_phat = NULL;

    const int *spec_caal_g_start = NULL, *spec_caal_g_count = NULL;
    const int *caal_g_mv_out = NULL, *caal_g_mv_gear = NULL, *caal_g_mv_sex = NULL, *caal_g_mv_bin = NULL;
    const int *caal_g_v1_out = NULL, *caal_g_v1_nsamp = NULL;
    const double *caal_g_v1_deff = NULL, *caal_g_v1_phat = NULL;

    int n_claa_s = 0, n_claa_g = 0;
    const int *afy_claa_s_start = NULL, *afy_claa_s_count = NULL;
    const int *claa_s_out = NULL, *claa_s_sex = NULL, *claa_s_age = NULL;
    const int *afg_claa_g_start = NULL, *afg_claa_g_count = NULL;
    const int *claa_g_out = NULL, *claa_g_sex = NULL, *claa_g_age = NULL;

    if (has_age_boot) {
        SEXP aa = VECTOR_ELT(args, 23);
        max_raw_len     = INTEGER(VECTOR_ELT(aa, 0))[0];
        n_raw_cells     = INTEGER(VECTOR_ELT(aa, 1))[0];
        K_ages          = INTEGER(VECTOR_ELT(aa, 2))[0];
        n_age_cells     = INTEGER(VECTOR_ELT(aa, 3))[0];
        n_coarse        = INTEGER(VECTOR_ELT(aa, 4))[0];
        l_to_coarse     = INTEGER(VECTOR_ELT(aa, 5));
        alk_by_gear     = INTEGER(VECTOR_ELT(aa, 6))[0];
        alk_borrow_code = INTEGER(VECTOR_ELT(aa, 7))[0];
        ialk_max_iter   = INTEGER(VECTOR_ELT(aa, 8))[0];
        ialk_tol        = REAL(VECTOR_ELT(aa, 9))[0];
        if (LENGTH(VECTOR_ELT(aa, 10)) > 0) S_kern = REAL(VECTOR_ELT(aa, 10));

        n_spec_years    = INTEGER(VECTOR_ELT(aa, 11))[0];
        spec_is_annual  = INTEGER(VECTOR_ELT(aa, 12));
        spec_lf_yi      = INTEGER(VECTOR_ELT(aa, 13));
        spec_af_yi      = INTEGER(VECTOR_ELT(aa, 14));
        spec_yg_start   = INTEGER(VECTOR_ELT(aa, 15));
        spec_yg_count   = INTEGER(VECTOR_ELT(aa, 16));
        ag_gear_id      = INTEGER(VECTOR_ELT(aa, 17));
        ag_v_start      = INTEGER(VECTOR_ELT(aa, 18));
        ag_v_count      = INTEGER(VECTOR_ELT(aa, 19));
        av_h_start      = INTEGER(VECTOR_ELT(aa, 20));
        av_h_count      = INTEGER(VECTOR_ELT(aa, 21));
        ah_tot          = INTEGER(VECTOR_ELT(aa, 22));
        n_age_hauls     = LENGTH(VECTOR_ELT(aa, 22));
        ah_ptr          = INTEGER(VECTOR_ELT(aa, 23));
        ao_len          = INTEGER(VECTOR_ELT(aa, 24));
        ao_sex          = INTEGER(VECTOR_ELT(aa, 25));
        ao_age          = INTEGER(VECTOR_ELT(aa, 26));
        ao_prb          = REAL(VECTOR_ELT(aa, 27));

        n_af_years      = INTEGER(VECTOR_ELT(aa, 28))[0];
        n_af_yg         = INTEGER(VECTOR_ELT(aa, 29))[0];
        spec_afg_start  = INTEGER(VECTOR_ELT(aa, 30));
        spec_afg_count  = INTEGER(VECTOR_ELT(aa, 31));
        afg_ann_out_idx = INTEGER(VECTOR_ELT(aa, 32));
        afg_ann_gear_id = INTEGER(VECTOR_ELT(aa, 33));
        afg_ann_lf_gi   = INTEGER(VECTOR_ELT(aa, 34));

        n_borrow_years  = INTEGER(VECTOR_ELT(aa, 35))[0];
        bor_af_yi       = INTEGER(VECTOR_ELT(aa, 36));
        bor_lf_yi       = INTEGER(VECTOR_ELT(aa, 37));
        n_bor_afg       = INTEGER(VECTOR_ELT(aa, 38))[0];
        afg_bor_out_idx = INTEGER(VECTOR_ELT(aa, 39));
        afg_bor_gear_id = INTEGER(VECTOR_ELT(aa, 40));
        afg_bor_lf_gi   = INTEGER(VECTOR_ELT(aa, 41));

        if (LENGTH(aa) >= 79) {
            do_caal = INTEGER(VECTOR_ELT(aa, 42))[0];
            do_claa = INTEGER(VECTOR_ELT(aa, 43))[0];
            K_bins  = INTEGER(VECTOR_ELT(aa, 44))[0];
            raw_to_bin = INTEGER(VECTOR_ELT(aa, 45));

            n_caal_s          = INTEGER(VECTOR_ELT(aa, 46))[0];
            spec_caal_s_start = INTEGER(VECTOR_ELT(aa, 47));
            spec_caal_s_count = INTEGER(VECTOR_ELT(aa, 48));
            caal_s_mv_out     = INTEGER(VECTOR_ELT(aa, 49));
            caal_s_mv_sex     = INTEGER(VECTOR_ELT(aa, 50));
            caal_s_mv_bin     = INTEGER(VECTOR_ELT(aa, 51));
            n_caal_s_v1       = LENGTH(VECTOR_ELT(aa, 52));
            caal_s_v1_out     = INTEGER(VECTOR_ELT(aa, 52));
            caal_s_v1_nsamp   = INTEGER(VECTOR_ELT(aa, 53));
            caal_s_v1_deff    = REAL(VECTOR_ELT(aa, 54));
            caal_s_v1_phat    = REAL(VECTOR_ELT(aa, 55));

            n_caal_g          = INTEGER(VECTOR_ELT(aa, 56))[0];
            spec_caal_g_start = INTEGER(VECTOR_ELT(aa, 57));
            spec_caal_g_count = INTEGER(VECTOR_ELT(aa, 58));
            caal_g_mv_out     = INTEGER(VECTOR_ELT(aa, 59));
            caal_g_mv_gear    = INTEGER(VECTOR_ELT(aa, 60));
            caal_g_mv_sex     = INTEGER(VECTOR_ELT(aa, 61));
            caal_g_mv_bin     = INTEGER(VECTOR_ELT(aa, 62));
            n_caal_g_v1       = LENGTH(VECTOR_ELT(aa, 63));
            caal_g_v1_out     = INTEGER(VECTOR_ELT(aa, 63));
            caal_g_v1_nsamp   = INTEGER(VECTOR_ELT(aa, 64));
            caal_g_v1_deff    = REAL(VECTOR_ELT(aa, 65));
            caal_g_v1_phat    = REAL(VECTOR_ELT(aa, 66));

            n_claa_s         = INTEGER(VECTOR_ELT(aa, 67))[0];
            afy_claa_s_start = INTEGER(VECTOR_ELT(aa, 68));
            afy_claa_s_count = INTEGER(VECTOR_ELT(aa, 69));
            claa_s_out       = INTEGER(VECTOR_ELT(aa, 70));
            claa_s_sex       = INTEGER(VECTOR_ELT(aa, 71));
            claa_s_age       = INTEGER(VECTOR_ELT(aa, 72));

            n_claa_g         = INTEGER(VECTOR_ELT(aa, 73))[0];
            afg_claa_g_start = INTEGER(VECTOR_ELT(aa, 74));
            afg_claa_g_count = INTEGER(VECTOR_ELT(aa, 75));
            claa_g_out       = INTEGER(VECTOR_ELT(aa, 76));
            claa_g_sex       = INTEGER(VECTOR_ELT(aa, 77));
            claa_g_age       = INTEGER(VECTOR_ELT(aa, 78));
        }
    }

    /* Allocate output lists & matrices (8 elements: LF_y, LF_yg, AF_y, AF_yg, CAAL_s, CAAL_g, CLAA_s, CLAA_g) */
    SEXP ret = PROTECT(allocVector(VECSXP, 8));
    for (int i = 0; i < 8; i++) SET_VECTOR_ELT(ret, i, R_NilValue);

    SEXP out_boot_y  = PROTECT(allocVector(VECSXP, n_years));
    SEXP out_boot_yg = PROTECT(allocVector(VECSXP, n_yg));
    SET_VECTOR_ELT(ret, 0, out_boot_y);
    SET_VECTOR_ELT(ret, 1, out_boot_yg);

    double **ptr_boot_y  = (double **)R_alloc((size_t)(n_years > 0 ? n_years : 1), sizeof(double *));
    double **ptr_boot_yg = (double **)R_alloc((size_t)(n_yg    > 0 ? n_yg    : 1), sizeof(double *));
    for (int i = 0; i < n_years; i++) {
        SEXP m = allocMatrix(REALSXP, n_cells, B);
        SET_VECTOR_ELT(out_boot_y, i, m);
        ptr_boot_y[i] = REAL(m);
        memset(ptr_boot_y[i], 0, (size_t)n_cells * B * sizeof(double));
    }
    for (int i = 0; i < n_yg; i++) {
        SEXP m = allocMatrix(REALSXP, n_cells, B);
        SET_VECTOR_ELT(out_boot_yg, i, m);
        ptr_boot_yg[i] = REAL(m);
        memset(ptr_boot_yg[i], 0, (size_t)n_cells * B * sizeof(double));
    }

    double **ptr_boot_ay     = NULL;
    double **ptr_boot_ayg    = NULL;
    double **ptr_boot_caal_s = NULL;
    double **ptr_boot_caal_g = NULL;
    double **ptr_boot_claa_s = NULL;
    double **ptr_boot_claa_g = NULL;

    if (has_age_boot) {
        SEXP out_boot_ay  = PROTECT(allocVector(VECSXP, n_af_years));
        SEXP out_boot_ayg = PROTECT(allocVector(VECSXP, n_af_yg));
        SET_VECTOR_ELT(ret, 2, out_boot_ay);
        SET_VECTOR_ELT(ret, 3, out_boot_ayg);
        ptr_boot_ay  = (double **)R_alloc((size_t)(n_af_years > 0 ? n_af_years : 1), sizeof(double *));
        ptr_boot_ayg = (double **)R_alloc((size_t)(n_af_yg    > 0 ? n_af_yg    : 1), sizeof(double *));
        for (int i = 0; i < n_af_years; i++) {
            SEXP m = allocMatrix(REALSXP, n_age_cells, B);
            SET_VECTOR_ELT(out_boot_ay, i, m);
            ptr_boot_ay[i] = REAL(m);
            memset(ptr_boot_ay[i], 0, (size_t)n_age_cells * B * sizeof(double));
        }
        for (int i = 0; i < n_af_yg; i++) {
            SEXP m = allocMatrix(REALSXP, n_age_cells, B);
            SET_VECTOR_ELT(out_boot_ayg, i, m);
            ptr_boot_ayg[i] = REAL(m);
            memset(ptr_boot_ayg[i], 0, (size_t)n_age_cells * B * sizeof(double));
        }
        UNPROTECT(2);

        if (do_caal) {
            SEXP out_cs = PROTECT(allocVector(VECSXP, n_caal_s));
            SEXP out_cg = PROTECT(allocVector(VECSXP, n_caal_g));
            SET_VECTOR_ELT(ret, 4, out_cs);
            SET_VECTOR_ELT(ret, 5, out_cg);
            ptr_boot_caal_s = (double **)R_alloc((size_t)(n_caal_s > 0 ? n_caal_s : 1), sizeof(double *));
            ptr_boot_caal_g = (double **)R_alloc((size_t)(n_caal_g > 0 ? n_caal_g : 1), sizeof(double *));
            size_t sz_caal = (size_t)K_ages * B;
            for (int i = 0; i < n_caal_s; i++) {
                SEXP m = allocMatrix(REALSXP, K_ages, B);
                SET_VECTOR_ELT(out_cs, i, m);
                ptr_boot_caal_s[i] = REAL(m);
                for (size_t z = 0; z < sz_caal; z++) ptr_boot_caal_s[i][z] = -1.0;
            }
            for (int i = 0; i < n_caal_g; i++) {
                SEXP m = allocMatrix(REALSXP, K_ages, B);
                SET_VECTOR_ELT(out_cg, i, m);
                ptr_boot_caal_g[i] = REAL(m);
                for (size_t z = 0; z < sz_caal; z++) ptr_boot_caal_g[i][z] = -1.0;
            }
            UNPROTECT(2);
        }

        if (do_claa) {
            SEXP out_ls = PROTECT(allocVector(VECSXP, n_claa_s));
            SEXP out_lg = PROTECT(allocVector(VECSXP, n_claa_g));
            SET_VECTOR_ELT(ret, 6, out_ls);
            SET_VECTOR_ELT(ret, 7, out_lg);
            ptr_boot_claa_s = (double **)R_alloc((size_t)(n_claa_s > 0 ? n_claa_s : 1), sizeof(double *));
            ptr_boot_claa_g = (double **)R_alloc((size_t)(n_claa_g > 0 ? n_claa_g : 1), sizeof(double *));
            size_t sz_claa = (size_t)K_bins * B;
            for (int i = 0; i < n_claa_s; i++) {
                SEXP m = allocMatrix(REALSXP, K_bins, B);
                SET_VECTOR_ELT(out_ls, i, m);
                ptr_boot_claa_s[i] = REAL(m);
                for (size_t z = 0; z < sz_claa; z++) ptr_boot_claa_s[i][z] = -1.0;
            }
            for (int i = 0; i < n_claa_g; i++) {
                SEXP m = allocMatrix(REALSXP, K_bins, B);
                SET_VECTOR_ELT(out_lg, i, m);
                ptr_boot_claa_g[i] = REAL(m);
                for (size_t z = 0; z < sz_claa; z++) ptr_boot_claa_g[i][z] = -1.0;
            }
            UNPROTECT(2);
        }
    }

    /* Determine max scratch sizes across vessels, hauls, and haul support cells */
    int max_v = 2, max_h = 2, max_m = 2;
    for (int s = 0; s < n_strata; s++) {
        if (s_v_count[s] > max_v) max_v = s_v_count[s];
        int vs = s_v_start[s];
        for (int v = 0; v < s_v_count[s]; v++) {
            if (v_h_count[vs + v] > max_h) max_h = v_h_count[vs + v];
        }
    }
    for (int h = 0; h < n_total_hauls; h++) {
        int mh = h_ptr[h + 1] - h_ptr[h];
        if (mh > max_m) max_m = mh;
    }
    if (has_age_boot) {
        if (K_ages > max_m) max_m = K_ages;
        int n_age_yg = LENGTH(VECTOR_ELT(VECTOR_ELT(args, 23), 17));
        for (int ag = 0; ag < n_age_yg; ag++) {
            if (ag_v_count[ag] > max_v) max_v = ag_v_count[ag];
            int vs = ag_v_start[ag];
            for (int v = 0; v < ag_v_count[ag]; v++) {
                if (av_h_count[vs + v] > max_h) max_h = av_h_count[vs + v];
            }
        }
        for (int ah = 0; ah < n_age_hauls; ah++) {
            int ma = ah_ptr[ah + 1] - ah_ptr[ah];
            if (ma > max_m) max_m = ma;
        }
    }

    int max_vh = (max_v > max_h) ? max_v : max_h;
    double *unif_vh = (double *)R_alloc((size_t)max_vh, sizeof(double));
    int    *u_v_buf = (int *)   R_alloc((size_t)max_v,  sizeof(int));
    int    *m_h_buf = (int *)   R_alloc((size_t)max_h,  sizeof(int));
    double *tmp_prb = (double *)R_alloc((size_t)max_m,  sizeof(double));
    double *tmp_q   = (double *)R_alloc((size_t)max_m,  sizeof(double));
    double *tmp_q2  = (double *)R_alloc((size_t)max_m,  sizeof(double));
    int    *tmp_cnt = (int *)   R_alloc((size_t)max_m,  sizeof(int));
    int    *tmp_idx = (int *)   R_alloc((size_t)max_m,  sizeof(int));

    double *y_mat   = (double *)R_alloc((size_t)(n_cells * n_years > 0 ? n_cells * n_years : 1), sizeof(double));
    double *yg_mat  = (double *)R_alloc((size_t)(n_cells * n_yg    > 0 ? n_cells * n_yg    : 1), sizeof(double));
    double *q_s_num = (double *)R_alloc((size_t)(n_cells > 0 ? n_cells : 1), sizeof(double));

    double *y_raw_mat = NULL, *yg_raw_mat = NULL, *q_raw_num = NULL;
    double *cnt_y = NULL, *cnt_yc = NULL, *cnt_ys = NULL, *cnt_yg = NULL, *cnt_ygs = NULL;
    double *pool_cnt_all = NULL, *pool_cnt_yc = NULL, *pool_cnt_s = NULL, *pool_cnt_g = NULL, *pool_cnt_gs = NULL;
    double *prob_yc_c = NULL, *prob_yc_exp = NULL, *prob_y = NULL, *prob_ys1 = NULL, *prob_ys2 = NULL;
    double *prob_g = NULL, *fb1 = NULL, *fb2 = NULL, *pg1 = NULL, *pg2 = NULL;
    double *G_all = NULL, *G_s1 = NULL, *G_s2 = NULL, *Gg = NULL, *Ggs1 = NULL, *Ggs2 = NULL;
    double *col_n_buf = NULL, *sm_col_buf = NULL, *p_pos_buf = NULL, *pi_vec_buf = NULL, *pi_new_buf = NULL, *tmp_k_buf = NULL;
    double *caal_bin_cnt = NULL, *claa_jbin_buf = NULL;
    int    *pos_rows_buf = NULL, *act_idx_buf = NULL, *pos_l_buf = NULL;
    size_t lk_sz = 0, bk_sz = 0;

    if (has_age_boot) {
        lk_sz = (size_t)max_raw_len * K_ages;
        y_raw_mat  = (double *)R_alloc((size_t)n_raw_cells * n_years, sizeof(double));
        yg_raw_mat = (double *)R_alloc((size_t)n_raw_cells * n_yg,    sizeof(double));
        q_raw_num  = (double *)R_alloc((size_t)n_raw_cells,           sizeof(double));

        cnt_y   = (double *)R_alloc(lk_sz, sizeof(double));
        cnt_yc  = (double *)R_alloc((size_t)n_coarse * K_ages, sizeof(double));
        cnt_yg  = (double *)R_alloc(3 * lk_sz, sizeof(double));
        if (use_sex) {
            cnt_ys  = (double *)R_alloc(2 * lk_sz, sizeof(double));
            cnt_ygs = (double *)R_alloc(6 * lk_sz, sizeof(double));
        }

        if (do_caal && K_bins > 0) {
            bk_sz = (size_t)K_bins * K_ages;
            /* Hold binned counts: [unsexed/total (1), F/M (2 if sexed), 3 gears total (3), 3 gears F/M (6 if sexed)] */
            caal_bin_cnt = (double *)R_alloc((use_sex ? 12 : 4) * bk_sz, sizeof(double));
        }
        if (do_claa && K_bins > 0) {
            claa_jbin_buf = (double *)R_alloc((size_t)(use_sex ? 3 : 1) * K_bins * K_ages, sizeof(double));
        }

        if (alk_borrow_code > 0 && n_borrow_years > 0) {
            pool_cnt_all = (double *)R_alloc(lk_sz, sizeof(double));
            pool_cnt_yc  = (double *)R_alloc((size_t)n_coarse * K_ages, sizeof(double));
            pool_cnt_g   = (double *)R_alloc(3 * lk_sz, sizeof(double));
            if (use_sex) {
                pool_cnt_s  = (double *)R_alloc(2 * lk_sz, sizeof(double));
                pool_cnt_gs = (double *)R_alloc(6 * lk_sz, sizeof(double));
            }
        }

        prob_yc_c   = (double *)R_alloc((size_t)n_coarse * K_ages, sizeof(double));
        prob_yc_exp = (double *)R_alloc(lk_sz, sizeof(double));
        prob_y      = (double *)R_alloc(lk_sz, sizeof(double));
        prob_g      = (double *)R_alloc(lk_sz, sizeof(double));
        pos_rows_buf = (int *)  R_alloc((size_t)n_coarse, sizeof(int));
        if (use_sex) {
            prob_ys1 = (double *)R_alloc(lk_sz, sizeof(double));
            prob_ys2 = (double *)R_alloc(lk_sz, sizeof(double));
            fb1      = (double *)R_alloc(lk_sz, sizeof(double));
            fb2      = (double *)R_alloc(lk_sz, sizeof(double));
            pg1      = (double *)R_alloc(lk_sz, sizeof(double));
            pg2      = (double *)R_alloc(lk_sz, sizeof(double));
        }

        if (alk_borrow_code == 2 && n_borrow_years > 0) {
            G_all       = (double *)R_alloc(lk_sz, sizeof(double));
            Gg          = (double *)R_alloc(lk_sz, sizeof(double));
            col_n_buf   = (double *)R_alloc((size_t)K_ages, sizeof(double));
            sm_col_buf  = (double *)R_alloc((size_t)max_raw_len, sizeof(double));
            p_pos_buf   = (double *)R_alloc((size_t)max_raw_len, sizeof(double));
            pi_vec_buf  = (double *)R_alloc((size_t)K_ages, sizeof(double));
            pi_new_buf  = (double *)R_alloc((size_t)K_ages, sizeof(double));
            tmp_k_buf   = (double *)R_alloc((size_t)K_ages, sizeof(double));
            act_idx_buf = (int *)   R_alloc((size_t)K_ages, sizeof(int));
            pos_l_buf   = (int *)   R_alloc((size_t)max_raw_len, sizeof(int));
            if (use_sex) {
                G_s1 = (double *)R_alloc(lk_sz, sizeof(double));
                G_s2 = (double *)R_alloc(lk_sz, sizeof(double));
                Ggs1 = (double *)R_alloc(lk_sz, sizeof(double));
                Ggs2 = (double *)R_alloc(lk_sz, sizeof(double));
            }
        }
    }

    int need_pool_boot = (has_age_boot && alk_borrow_code > 0 && n_borrow_years > 0) ? 1 : 0;

    GetRNGstate();

    for (int b = 0; b < B; b++) {
        memset(y_mat,  0, (size_t)n_cells * n_years * sizeof(double));
        memset(yg_mat, 0, (size_t)n_cells * n_yg    * sizeof(double));
        if (has_age_boot) {
            memset(y_raw_mat,  0, (size_t)n_raw_cells * n_years * sizeof(double));
            memset(yg_raw_mat, 0, (size_t)n_raw_cells * n_yg    * sizeof(double));
        }

        /* -------------------------------------------------------------------
         * Stage A: 3-Stage Length Resampling Across Strata (`Vessel->Haul->Fish`)
         * ------------------------------------------------------------------- */
        for (int s = 0; s < n_strata; s++) {
            int V_s   = s_v_count[s];
            int v_beg = s_v_start[s];
            int yi    = s_year_idx[s];
            int gi    = s_yg_idx[s];
            double *y_col  = &y_mat[(size_t)yi * n_cells];
            double *yg_col = &yg_mat[(size_t)gi * n_cells];
            double *yr_col  = has_age_boot ? &y_raw_mat[(size_t)yi * n_raw_cells]  : NULL;
            double *ygr_col = has_age_boot ? &yg_raw_mat[(size_t)gi * n_raw_cells] : NULL;

            if (V_s >= 2) {
                double inv_v = 1.0 / (double)V_s;
                for (int v = 0; v < V_s; v++) unif_vh[v] = inv_v;
                rmultinom(V_s, unif_vh, V_s, u_v_buf);

                memset(q_s_num, 0, (size_t)n_cells * sizeof(double));
                if (has_age_boot) memset(q_raw_num, 0, (size_t)n_raw_cells * sizeof(double));
                double tot_snum  = 0.0;
                double tot_stons = 0.0;

                for (int v = 0; v < V_s; v++) {
                    int uv = u_v_buf[v];
                    if (uv <= 0) continue;
                    int vg = v_beg + v;
                    int H_sv  = v_h_count[vg];
                    int h_beg = v_h_start[vg];

                    if (H_sv == 1) {
                        m_h_buf[0] = uv;
                    } else {
                        double inv_h = 1.0 / (double)H_sv;
                        for (int h = 0; h < H_sv; h++) unif_vh[h] = inv_h;
                        rmultinom(uv * H_sv, unif_vh, H_sv, m_h_buf);
                    }

                    for (int h = 0; h < H_sv; h++) {
                        int mult = m_h_buf[h];
                        if (mult <= 0) continue;
                        int hh = h_beg + h;
                        double w_num = (double)mult * h_snum[hh];
                        tot_snum  += w_num;
                        tot_stons += (double)mult * h_stons[hh];

                        int p0 = h_ptr[hh];
                        int mh = h_ptr[hh + 1] - p0;
                        int draw_sz = mult * h_sfreq[hh];
                        if (draw_sz < 1) draw_sz = 1;

                        if (mh == 1) {
                            q_s_num[h_cell[p0]] += w_num;
                            if (has_age_boot) q_raw_num[h_raw[p0]] += w_num;
                        } else {
                            draw_multinom_norm_c(draw_sz, &h_prb[p0], mh, tmp_prb, tmp_cnt);
                            double scale = w_num / (double)draw_sz;
                            for (int j = 0; j < mh; j++) {
                                int cj = tmp_cnt[j];
                                if (cj > 0) {
                                    double contrib = (double)cj * scale;
                                    q_s_num[h_cell[p0 + j]] += contrib;
                                    if (has_age_boot) q_raw_num[h_raw[p0 + j]] += contrib;
                                }
                            }
                        }
                    }
                }

                if (tot_snum > 0.0) {
                    double ave_wt_b = (tot_stons > 0.0) ? (tot_stons * 1000.0) / tot_snum : -1.0;
                    double tnum_b   = (ave_wt_b > 0.0)  ? s_tons[s] / (ave_wt_b / 1000.0) : s_tnum_obs[s];
                    double w_factor = tnum_b / tot_snum;
                    for (int c = 0; c < n_cells; c++) {
                        if (q_s_num[c] > 0.0) {
                            double v_add = w_factor * q_s_num[c];
                            y_col[c]  += v_add;
                            yg_col[c] += v_add;
                        }
                    }
                    if (has_age_boot) {
                        for (int r = 0; r < n_raw_cells; r++) {
                            if (q_raw_num[r] > 0.0) {
                                double v_add = w_factor * q_raw_num[r];
                                yr_col[r]  += v_add;
                                ygr_col[r] += v_add;
                            }
                        }
                    }
                }
            } else {
                /* Single-vessel stratum (V_s == 1): Option A Dirichlet-Multinomial */
                int H_sv  = v_h_count[v_beg];
                int h_beg = v_h_start[v_beg];
                double deff_b = s_deff[s];

                if (H_sv == 1) {
                    int hh = h_beg;
                    int p0 = h_ptr[hh];
                    int mh = h_ptr[hh + 1] - p0;
                    draw_dirichlet_multinom_c(h_sfreq[hh], &h_prb[p0], mh, deff_b,
                                              tmp_q, tmp_prb, tmp_cnt);
                    double tnum = s_tnum_obs[s];
                    for (int j = 0; j < mh; j++) {
                        double v_add = tnum * tmp_q[j];
                        if (v_add > 0.0) {
                            y_col[h_cell[p0 + j]]  += v_add;
                            yg_col[h_cell[p0 + j]] += v_add;
                            if (has_age_boot) {
                                yr_col[h_raw[p0 + j]]  += v_add;
                                ygr_col[h_raw[p0 + j]] += v_add;
                            }
                        }
                    }
                } else {
                    double inv_h = 1.0 / (double)H_sv;
                    for (int h = 0; h < H_sv; h++) unif_vh[h] = inv_h;
                    rmultinom(H_sv, unif_vh, H_sv, m_h_buf);

                    memset(q_s_num, 0, (size_t)n_cells * sizeof(double));
                    if (has_age_boot) memset(q_raw_num, 0, (size_t)n_raw_cells * sizeof(double));
                    double tot_snum  = 0.0;
                    double tot_stons = 0.0;
                    double sqrt_deff = (deff_b > 1.0) ? sqrt(deff_b) : 1.0;

                    for (int h = 0; h < H_sv; h++) {
                        int mult = m_h_buf[h];
                        if (mult <= 0) continue;
                        int hh = h_beg + h;
                        double w_num = (double)mult * h_snum[hh];
                        tot_snum  += w_num;
                        tot_stons += (double)mult * h_stons[hh];

                        int p0 = h_ptr[hh];
                        int mh = h_ptr[hh + 1] - p0;
                        draw_dirichlet_multinom_c(mult * h_sfreq[hh], &h_prb[p0], mh, sqrt_deff,
                                                  tmp_q, tmp_prb, tmp_cnt);
                        for (int j = 0; j < mh; j++) {
                            if (tmp_q[j] > 0.0) {
                                double contrib = w_num * tmp_q[j];
                                q_s_num[h_cell[p0 + j]] += contrib;
                                if (has_age_boot) q_raw_num[h_raw[p0 + j]] += contrib;
                            }
                        }
                    }

                    if (tot_snum > 0.0) {
                        double ave_wt_b = (tot_stons > 0.0) ? (tot_stons * 1000.0) / tot_snum : -1.0;
                        double tnum_b   = (ave_wt_b > 0.0)  ? s_tons[s] / (ave_wt_b / 1000.0) : s_tnum_obs[s];
                        double w_factor = tnum_b / tot_snum;
                        for (int c = 0; c < n_cells; c++) {
                            if (q_s_num[c] > 0.0) {
                                double v_add = w_factor * q_s_num[c];
                                y_col[c]  += v_add;
                                yg_col[c] += v_add;
                            }
                        }
                        if (has_age_boot) {
                            for (int r = 0; r < n_raw_cells; r++) {
                                if (q_raw_num[r] > 0.0) {
                                    double v_add = w_factor * q_raw_num[r];
                                    yr_col[r]  += v_add;
                                    ygr_col[r] += v_add;
                                }
                            }
                        }
                    }
                }
            }
        }

        /* Normalize replicate length compositions into output matrices */
        for (int yi = 0; yi < n_years; yi++) {
            const double *src = &y_mat[(size_t)yi * n_cells];
            double *dst = &ptr_boot_y[yi][(size_t)b * n_cells];
            double cs = 0.0;
            for (int c = 0; c < n_cells; c++) cs += src[c];
            if (cs > 0.0) {
                double inv_cs = 1.0 / cs;
                for (int c = 0; c < n_cells; c++) dst[c] = src[c] * inv_cs;
            }
        }
        for (int gi = 0; gi < n_yg; gi++) {
            const double *src = &yg_mat[(size_t)gi * n_cells];
            double *dst = &ptr_boot_yg[gi][(size_t)b * n_cells];
            double cs = 0.0;
            for (int c = 0; c < n_cells; c++) cs += src[c];
            if (cs > 0.0) {
                double inv_cs = 1.0 / cs;
                for (int c = 0; c < n_cells; c++) dst[c] = src[c] * inv_cs;
            }
        }

        /* -------------------------------------------------------------------
         * Stage B: Coupled 3-Stage Age Resampling + Marginal / CAAL / CLAA
         * ------------------------------------------------------------------- */
        if (has_age_boot) {
            for (int yi = 0; yi < n_years; yi++) {
                double *col = &y_raw_mat[(size_t)yi * n_raw_cells];
                double cs = 0.0;
                for (int r = 0; r < n_raw_cells; r++) cs += col[r];
                if (cs > 0.0) {
                    double inv_cs = 1.0 / cs;
                    for (int r = 0; r < n_raw_cells; r++) col[r] *= inv_cs;
                }
            }
            for (int gi = 0; gi < n_yg; gi++) {
                double *col = &yg_raw_mat[(size_t)gi * n_raw_cells];
                double cs = 0.0;
                for (int r = 0; r < n_raw_cells; r++) cs += col[r];
                if (cs > 0.0) {
                    double inv_cs = 1.0 / cs;
                    for (int r = 0; r < n_raw_cells; r++) col[r] *= inv_cs;
                }
            }

            if (need_pool_boot) {
                memset(pool_cnt_all, 0, lk_sz * sizeof(double));
                memset(pool_cnt_g,   0, 3 * lk_sz * sizeof(double));
                if (use_sex) {
                    memset(pool_cnt_s,  0, 2 * lk_sz * sizeof(double));
                    memset(pool_cnt_gs, 0, 6 * lk_sz * sizeof(double));
                }
            }

            for (int sy = 0; sy < n_spec_years; sy++) {
                int is_ann = spec_is_annual[sy];
                int has_caal_sy = do_caal && ((spec_caal_s_count[sy] > 0) || (spec_caal_g_count[sy] > 0));
                if (!is_ann && !need_pool_boot && !has_caal_sy) continue;

                memset(cnt_y,  0, lk_sz * sizeof(double));
                memset(cnt_yg, 0, 3 * lk_sz * sizeof(double));
                if (use_sex) {
                    memset(cnt_ys,  0, 2 * lk_sz * sizeof(double));
                    memset(cnt_ygs, 0, 6 * lk_sz * sizeof(double));
                }

                int ag_beg = spec_yg_start[sy];
                int ag_cnt = spec_yg_count[sy];
                for (int g_off = 0; g_off < ag_cnt; g_off++) {
                    int ag   = ag_beg + g_off;
                    int g_id = ag_gear_id[ag];
                    int V_a  = ag_v_count[ag];
                    int av_beg = ag_v_start[ag];

                    if (V_a == 1) {
                        u_v_buf[0] = 1;
                    } else {
                        double inv_v = 1.0 / (double)V_a;
                        for (int v = 0; v < V_a; v++) unif_vh[v] = inv_v;
                        rmultinom(V_a, unif_vh, V_a, u_v_buf);
                    }

                    double *mat_g = &cnt_yg[(size_t)g_id * lk_sz];
                    double *mat_gs0 = use_sex ? &cnt_ygs[(size_t)(g_id * 2) * lk_sz]     : NULL;
                    double *mat_gs1 = use_sex ? &cnt_ygs[(size_t)(g_id * 2 + 1) * lk_sz] : NULL;

                    for (int v = 0; v < V_a; v++) {
                        int uva = u_v_buf[v];
                        if (uva <= 0) continue;
                        int av = av_beg + v;
                        int H_va   = av_h_count[av];
                        int ah_beg = av_h_start[av];

                        if (H_va == 1) {
                            m_h_buf[0] = uva;
                        } else {
                            double inv_h = 1.0 / (double)H_va;
                            for (int h = 0; h < H_va; h++) unif_vh[h] = inv_h;
                            rmultinom(uva * H_va, unif_vh, H_va, m_h_buf);
                        }

                        for (int h = 0; h < H_va; h++) {
                            int mha = m_h_buf[h];
                            if (mha <= 0) continue;
                            int ah = ah_beg + h;
                            int draw_n = mha * ah_tot[ah];
                            int p0 = ah_ptr[ah];
                            int ma = ah_ptr[ah + 1] - p0;

                            if (ma == 1) {
                                tmp_cnt[0] = draw_n;
                            } else {
                                draw_multinom_norm_c(draw_n, &ao_prb[p0], ma, tmp_prb, tmp_cnt);
                            }

                            for (int ci = 0; ci < ma; ci++) {
                                int cc = tmp_cnt[ci];
                                if (cc > 0) {
                                    int ll = ao_len[p0 + ci];
                                    int aa = ao_age[p0 + ci];
                                    int sx = ao_sex[p0 + ci];
                                    size_t idx_la = (size_t)ll * K_ages + aa;
                                    double dcc = (double)cc;
                                    cnt_y[idx_la] += dcc;
                                    mat_g[idx_la] += dcc;
                                    if (use_sex) {
                                        if (sx == 0) {
                                            cnt_ys[idx_la]         += dcc;
                                            mat_gs0[idx_la]        += dcc;
                                        } else if (sx == 1) {
                                            cnt_ys[lk_sz + idx_la] += dcc;
                                            mat_gs1[idx_la]        += dcc;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                /* Populate multi-vessel CAAL slices for specimen year `sy` */
                if (has_caal_sy) {
                    int n_tot_bufs = use_sex ? 12 : 4;
                    memset(caal_bin_cnt, 0, (size_t)n_tot_bufs * bk_sz * sizeof(double));
                    double *cb_y = caal_bin_cnt;
                    double *cb_g = caal_bin_cnt + bk_sz; /* 3 gears: +bk_sz, +2*bk_sz, +3*bk_sz */
                    double *cb_ys = use_sex ? (caal_bin_cnt + 4 * bk_sz) : NULL; /* F, M */
                    double *cb_ygs = use_sex ? (caal_bin_cnt + 6 * bk_sz) : NULL; /* 3 gears * 2 sexes */

                    for (int l = 0; l < max_raw_len; l++) {
                        int kb = raw_to_bin[l];
                        size_t src_off = (size_t)l * K_ages;
                        size_t dst_off = (size_t)kb * K_ages;
                        for (int a = 0; a < K_ages; a++) {
                            cb_y[dst_off + a] += cnt_y[src_off + a];
                        }
                        for (int g = 0; g < 3; g++) {
                            const double *sg_ptr = &cnt_yg[(size_t)g * lk_sz + src_off];
                            double *dg_ptr = &cb_g[(size_t)g * bk_sz + dst_off];
                            for (int a = 0; a < K_ages; a++) dg_ptr[a] += sg_ptr[a];
                        }
                        if (use_sex) {
                            for (int a = 0; a < K_ages; a++) {
                                cb_ys[dst_off + a]         += cnt_ys[src_off + a];
                                cb_ys[bk_sz + dst_off + a] += cnt_ys[lk_sz + src_off + a];
                            }
                            for (int g = 0; g < 3; g++) {
                                const double *sgs0 = &cnt_ygs[(size_t)(g * 2) * lk_sz + src_off];
                                const double *sgs1 = &cnt_ygs[(size_t)(g * 2 + 1) * lk_sz + src_off];
                                double *dgs0 = &cb_ygs[(size_t)(g * 2) * bk_sz + dst_off];
                                double *dgs1 = &cb_ygs[(size_t)(g * 2 + 1) * bk_sz + dst_off];
                                for (int a = 0; a < K_ages; a++) {
                                    dgs0[a] += sgs0[a];
                                    dgs1[a] += sgs1[a];
                                }
                            }
                        }
                    }

                    int cs_beg = spec_caal_s_start[sy];
                    int cs_cnt = spec_caal_s_count[sy];
                    for (int k = 0; k < cs_cnt; k++) {
                        int idx = cs_beg + k;
                        int out_i = caal_s_mv_out[idx];
                        int sx_i  = caal_s_mv_sex[idx];
                        int kb_i  = caal_s_mv_bin[idx];
                        size_t off = (size_t)kb_i * K_ages;
                        double rs = 0.0;
                        for (int a = 0; a < K_ages; a++) {
                            double v = 0.0;
                            if (!use_sex || sx_i < 0) v = cb_y[off + a];
                            else if (sx_i == 0) v = cb_ys[off + a];
                            else if (sx_i == 1) v = cb_ys[bk_sz + off + a];
                            else v = cb_y[off + a] - cb_ys[off + a] - cb_ys[bk_sz + off + a];
                            if (v < 0.0) v = 0.0;
                            tmp_q[a] = v;
                            rs += v;
                        }
                        if (rs > 0.0) {
                            double inv_rs = 1.0 / rs;
                            double *dst = &ptr_boot_caal_s[out_i][(size_t)b * K_ages];
                            for (int a = 0; a < K_ages; a++) dst[a] = tmp_q[a] * inv_rs;
                        }
                    }

                    int cg_beg = spec_caal_g_start[sy];
                    int cg_cnt = spec_caal_g_count[sy];
                    for (int k = 0; k < cg_cnt; k++) {
                        int idx = cg_beg + k;
                        int out_i = caal_g_mv_out[idx];
                        int gr_i  = caal_g_mv_gear[idx];
                        int sx_i  = caal_g_mv_sex[idx];
                        int kb_i  = caal_g_mv_bin[idx];
                        size_t off = (size_t)kb_i * K_ages;
                        const double *g_tot = &cb_g[(size_t)gr_i * bk_sz + off];
                        double rs = 0.0;
                        for (int a = 0; a < K_ages; a++) {
                            double v = 0.0;
                            if (!use_sex || sx_i < 0) v = g_tot[a];
                            else if (sx_i == 0) v = cb_ygs[(size_t)(gr_i * 2) * bk_sz + off + a];
                            else if (sx_i == 1) v = cb_ygs[(size_t)(gr_i * 2 + 1) * bk_sz + off + a];
                            else {
                                v = g_tot[a]
                                    - cb_ygs[(size_t)(gr_i * 2) * bk_sz + off + a]
                                    - cb_ygs[(size_t)(gr_i * 2 + 1) * bk_sz + off + a];
                            }
                            if (v < 0.0) v = 0.0;
                            tmp_q[a] = v;
                            rs += v;
                        }
                        if (rs > 0.0) {
                            double inv_rs = 1.0 / rs;
                            double *dst = &ptr_boot_caal_g[out_i][(size_t)b * K_ages];
                            for (int a = 0; a < K_ages; a++) dst[a] = tmp_q[a] * inv_rs;
                        }
                    }
                }

                if (need_pool_boot) {
                    for (size_t i = 0; i < lk_sz; i++) pool_cnt_all[i] += cnt_y[i];
                    for (size_t i = 0; i < 3 * lk_sz; i++) pool_cnt_g[i] += cnt_yg[i];
                    if (use_sex) {
                        for (size_t i = 0; i < 2 * lk_sz; i++) pool_cnt_s[i]  += cnt_ys[i];
                        for (size_t i = 0; i < 6 * lk_sz; i++) pool_cnt_gs[i] += cnt_ygs[i];
                    }
                }

                if (!is_ann) continue;
                int yi_lf = spec_lf_yi[sy];
                int af_yi = spec_af_yi[sy];
                if (yi_lf < 0 || af_yi < 0) continue;

                memset(cnt_yc, 0, (size_t)n_coarse * K_ages * sizeof(double));
                for (int l = 0; l < max_raw_len; l++) {
                    int cc_idx = l_to_coarse[l];
                    const double *src_r = &cnt_y[(size_t)l * K_ages];
                    double *dst_r = &cnt_yc[(size_t)cc_idx * K_ages];
                    for (int a = 0; a < K_ages; a++) dst_r[a] += src_r[a];
                }
                norm_alk_fallback_c(cnt_yc, NULL, n_coarse, K_ages, prob_yc_c);
                for (int l = 0; l < max_raw_len; l++) {
                    memcpy(&prob_yc_exp[(size_t)l * K_ages],
                           &prob_yc_c[(size_t)l_to_coarse[l] * K_ages],
                           (size_t)K_ages * sizeof(double));
                }
                norm_alk_fallback_c(cnt_y, prob_yc_exp, max_raw_len, K_ages, prob_y);

                if (use_sex) {
                    norm_alk_fallback_c(cnt_ys,         prob_y, max_raw_len, K_ages, prob_ys1);
                    norm_alk_fallback_c(cnt_ys + lk_sz, prob_y, max_raw_len, K_ages, prob_ys2);
                }
                project_forward_alk_c(&y_raw_mat[(size_t)yi_lf * n_raw_cells],
                                      max_raw_len, K_ages, use_sex,
                                      prob_y, prob_ys1, prob_ys2,
                                      &ptr_boot_ay[af_yi][(size_t)b * n_age_cells]);

                if (do_claa && afy_claa_s_count[af_yi] > 0) {
                    int st = afy_claa_s_start[af_yi];
                    project_claa_slices_c(&y_raw_mat[(size_t)yi_lf * n_raw_cells],
                                          max_raw_len, K_bins, K_ages, use_sex, raw_to_bin, 0,
                                          prob_y, prob_ys1, prob_ys2, NULL, NULL, NULL, NULL,
                                          afy_claa_s_count[af_yi],
                                          &claa_s_out[st], &claa_s_sex[st], &claa_s_age[st],
                                          ptr_boot_claa_s, b, claa_jbin_buf);
                }

                int afg_beg = spec_afg_start[sy];
                int afg_cnt = spec_afg_count[sy];
                for (int k = 0; k < afg_cnt; k++) {
                    int idx_m  = afg_beg + k;
                    int out_gi = afg_ann_out_idx[idx_m];
                    int g_id   = afg_ann_gear_id[idx_m];
                    int lf_gi  = afg_ann_lf_gi[idx_m];
                    if (lf_gi < 0 || out_gi < 0) continue;

                    const double *cnt_g_slice = &cnt_yg[(size_t)g_id * lk_sz];
                    const double *pg_base = prob_y;
                    if (alk_by_gear) {
                        norm_alk_fallback_c(cnt_g_slice, prob_y, max_raw_len, K_ages, prob_g);
                        pg_base = prob_g;
                    }
                    if (!use_sex) {
                        project_forward_alk_c(&yg_raw_mat[(size_t)lf_gi * n_raw_cells],
                                              max_raw_len, K_ages, 0,
                                              pg_base, NULL, NULL,
                                              &ptr_boot_ayg[out_gi][(size_t)b * n_age_cells]);
                        if (do_claa && afg_claa_g_count[out_gi] > 0) {
                            int stg = afg_claa_g_start[out_gi];
                            project_claa_slices_c(&yg_raw_mat[(size_t)lf_gi * n_raw_cells],
                                                  max_raw_len, K_bins, K_ages, 0, raw_to_bin, 0,
                                                  pg_base, NULL, NULL, NULL, NULL, NULL, NULL,
                                                  afg_claa_g_count[out_gi],
                                                  &claa_g_out[stg], &claa_g_sex[stg], &claa_g_age[stg],
                                                  ptr_boot_claa_g, b, claa_jbin_buf);
                        }
                    } else {
                        const double *s1_use = prob_ys1;
                        const double *s2_use = prob_ys2;
                        if (alk_by_gear) {
                            norm_alk_fallback_c(cnt_g_slice, prob_ys1, max_raw_len, K_ages, fb1);
                            norm_alk_fallback_c(cnt_g_slice, prob_ys2, max_raw_len, K_ages, fb2);
                            norm_alk_fallback_c(&cnt_ygs[(size_t)(g_id * 2) * lk_sz],     fb1, max_raw_len, K_ages, pg1);
                            norm_alk_fallback_c(&cnt_ygs[(size_t)(g_id * 2 + 1) * lk_sz], fb2, max_raw_len, K_ages, pg2);
                            s1_use = pg1;
                            s2_use = pg2;
                        }
                        project_forward_alk_c(&yg_raw_mat[(size_t)lf_gi * n_raw_cells],
                                              max_raw_len, K_ages, 1,
                                              pg_base, s1_use, s2_use,
                                              &ptr_boot_ayg[out_gi][(size_t)b * n_age_cells]);
                        if (do_claa && afg_claa_g_count[out_gi] > 0) {
                            int stg = afg_claa_g_start[out_gi];
                            project_claa_slices_c(&yg_raw_mat[(size_t)lf_gi * n_raw_cells],
                                                  max_raw_len, K_bins, K_ages, 1, raw_to_bin, 0,
                                                  pg_base, s1_use, s2_use, NULL, NULL, NULL, NULL,
                                                  afg_claa_g_count[out_gi],
                                                  &claa_g_out[stg], &claa_g_sex[stg], &claa_g_age[stg],
                                                  ptr_boot_claa_g, b, claa_jbin_buf);
                        }
                    }
                }
            }

            /* Project / deconvolve borrowed years (`pool` = 1, `ialk` = 2) */
            if (need_pool_boot) {
                double tot_pool = 0.0;
                for (size_t i = 0; i < lk_sz; i++) tot_pool += pool_cnt_all[i];

                if (tot_pool > 0.0) {
                    if (alk_borrow_code == 1) {
                        memset(pool_cnt_yc, 0, (size_t)n_coarse * K_ages * sizeof(double));
                        for (int l = 0; l < max_raw_len; l++) {
                            int cc_idx = l_to_coarse[l];
                            const double *src_r = &pool_cnt_all[(size_t)l * K_ages];
                            double *dst_r = &pool_cnt_yc[(size_t)cc_idx * K_ages];
                            for (int a = 0; a < K_ages; a++) dst_r[a] += src_r[a];
                        }
                        norm_alk_coarse_nearest_c(pool_cnt_yc, n_coarse, K_ages, prob_yc_c, pos_rows_buf);
                        for (int l = 0; l < max_raw_len; l++) {
                            memcpy(&prob_yc_exp[(size_t)l * K_ages],
                                   &prob_yc_c[(size_t)l_to_coarse[l] * K_ages],
                                   (size_t)K_ages * sizeof(double));
                        }
                        norm_alk_fallback_c(pool_cnt_all, prob_yc_exp, max_raw_len, K_ages, prob_y);
                        if (use_sex) {
                            norm_alk_fallback_c(pool_cnt_s,         prob_y, max_raw_len, K_ages, prob_ys1);
                            norm_alk_fallback_c(pool_cnt_s + lk_sz, prob_y, max_raw_len, K_ages, prob_ys2);
                        }

                        for (int bi = 0; bi < n_borrow_years; bi++) {
                            int af_yi = bor_af_yi[bi];
                            int yi_lf = bor_lf_yi[bi];
                            if (yi_lf >= 0 && af_yi >= 0) {
                                project_forward_alk_c(&y_raw_mat[(size_t)yi_lf * n_raw_cells],
                                                      max_raw_len, K_ages, use_sex,
                                                      prob_y, prob_ys1, prob_ys2,
                                                      &ptr_boot_ay[af_yi][(size_t)b * n_age_cells]);
                                if (do_claa && afy_claa_s_count[af_yi] > 0) {
                                    int st = afy_claa_s_start[af_yi];
                                    project_claa_slices_c(&y_raw_mat[(size_t)yi_lf * n_raw_cells],
                                                          max_raw_len, K_bins, K_ages, use_sex, raw_to_bin, 0,
                                                          prob_y, prob_ys1, prob_ys2, NULL, NULL, NULL, NULL,
                                                          afy_claa_s_count[af_yi],
                                                          &claa_s_out[st], &claa_s_sex[st], &claa_s_age[st],
                                                          ptr_boot_claa_s, b, claa_jbin_buf);
                                }
                            }
                        }
                        for (int k = 0; k < n_bor_afg; k++) {
                            int out_gi = afg_bor_out_idx[k];
                            int g_id   = afg_bor_gear_id[k];
                            int lf_gi  = afg_bor_lf_gi[k];
                            if (lf_gi < 0 || out_gi < 0) continue;

                            const double *cnt_g_slice = &pool_cnt_g[(size_t)g_id * lk_sz];
                            const double *pg_base = prob_y;
                            if (alk_by_gear) {
                                norm_alk_fallback_c(cnt_g_slice, prob_y, max_raw_len, K_ages, prob_g);
                                pg_base = prob_g;
                            }
                            if (!use_sex) {
                                project_forward_alk_c(&yg_raw_mat[(size_t)lf_gi * n_raw_cells],
                                                      max_raw_len, K_ages, 0,
                                                      pg_base, NULL, NULL,
                                                      &ptr_boot_ayg[out_gi][(size_t)b * n_age_cells]);
                                if (do_claa && afg_claa_g_count[out_gi] > 0) {
                                    int stg = afg_claa_g_start[out_gi];
                                    project_claa_slices_c(&yg_raw_mat[(size_t)lf_gi * n_raw_cells],
                                                          max_raw_len, K_bins, K_ages, 0, raw_to_bin, 0,
                                                          pg_base, NULL, NULL, NULL, NULL, NULL, NULL,
                                                          afg_claa_g_count[out_gi],
                                                          &claa_g_out[stg], &claa_g_sex[stg], &claa_g_age[stg],
                                                          ptr_boot_claa_g, b, claa_jbin_buf);
                                }
                            } else {
                                const double *s1_use = prob_ys1;
                                const double *s2_use = prob_ys2;
                                if (alk_by_gear) {
                                    norm_alk_fallback_c(cnt_g_slice, prob_ys1, max_raw_len, K_ages, fb1);
                                    norm_alk_fallback_c(cnt_g_slice, prob_ys2, max_raw_len, K_ages, fb2);
                                    norm_alk_fallback_c(&pool_cnt_gs[(size_t)(g_id * 2) * lk_sz],     fb1, max_raw_len, K_ages, pg1);
                                    norm_alk_fallback_c(&pool_cnt_gs[(size_t)(g_id * 2 + 1) * lk_sz], fb2, max_raw_len, K_ages, pg2);
                                    s1_use = pg1;
                                    s2_use = pg2;
                                }
                                project_forward_alk_c(&yg_raw_mat[(size_t)lf_gi * n_raw_cells],
                                                      max_raw_len, K_ages, 1,
                                                      pg_base, s1_use, s2_use,
                                                      &ptr_boot_ayg[out_gi][(size_t)b * n_age_cells]);
                                if (do_claa && afg_claa_g_count[out_gi] > 0) {
                                    int stg = afg_claa_g_start[out_gi];
                                    project_claa_slices_c(&yg_raw_mat[(size_t)lf_gi * n_raw_cells],
                                                          max_raw_len, K_bins, K_ages, 1, raw_to_bin, 0,
                                                          pg_base, s1_use, s2_use, NULL, NULL, NULL, NULL,
                                                          afg_claa_g_count[out_gi],
                                                          &claa_g_out[stg], &claa_g_sex[stg], &claa_g_age[stg],
                                                          ptr_boot_claa_g, b, claa_jbin_buf);
                                }
                            }
                        }
                    } else if (alk_borrow_code == 2) {
                        counts_to_ialk_G_c(pool_cnt_all, S_kern, NULL, max_raw_len, K_ages, 1,
                                           G_all, col_n_buf, sm_col_buf);
                        if (use_sex) {
                            counts_to_ialk_G_c(pool_cnt_s,         S_kern, G_all, max_raw_len, K_ages, 5,
                                               G_s1, col_n_buf, sm_col_buf);
                            counts_to_ialk_G_c(pool_cnt_s + lk_sz, S_kern, G_all, max_raw_len, K_ages, 5,
                                               G_s2, col_n_buf, sm_col_buf);
                        }

                        for (int bi = 0; bi < n_borrow_years; bi++) {
                            int af_yi = bor_af_yi[bi];
                            int yi_lf = bor_lf_yi[bi];
                            if (yi_lf >= 0 && af_yi >= 0) {
                                double *out_pi_y = &ptr_boot_ay[af_yi][(size_t)b * n_age_cells];
                                deconvolve_ialk_c(&y_raw_mat[(size_t)yi_lf * n_raw_cells],
                                                  max_raw_len, K_ages, use_sex,
                                                  G_all, G_s1, G_s2, ialk_max_iter, ialk_tol,
                                                  out_pi_y,
                                                  act_idx_buf, pos_l_buf, p_pos_buf,
                                                  pi_vec_buf, pi_new_buf, tmp_k_buf);
                                if (do_claa && afy_claa_s_count[af_yi] > 0) {
                                    int st = afy_claa_s_start[af_yi];
                                    project_claa_slices_c(&y_raw_mat[(size_t)yi_lf * n_raw_cells],
                                                          max_raw_len, K_bins, K_ages, use_sex, raw_to_bin, 1,
                                                          NULL, NULL, NULL, G_all, G_s1, G_s2, out_pi_y,
                                                          afy_claa_s_count[af_yi],
                                                          &claa_s_out[st], &claa_s_sex[st], &claa_s_age[st],
                                                          ptr_boot_claa_s, b, claa_jbin_buf);
                                }
                            }
                        }
                        for (int k = 0; k < n_bor_afg; k++) {
                            int out_gi = afg_bor_out_idx[k];
                            int g_id   = afg_bor_gear_id[k];
                            int lf_gi  = afg_bor_lf_gi[k];
                            if (lf_gi < 0 || out_gi < 0) continue;

                            const double *Gg_use  = G_all;
                            const double *Gs1_use = G_s1;
                            const double *Gs2_use = G_s2;
                            if (alk_by_gear) {
                                counts_to_ialk_G_c(&pool_cnt_g[(size_t)g_id * lk_sz], S_kern, G_all,
                                                   max_raw_len, K_ages, 5, Gg, col_n_buf, sm_col_buf);
                                Gg_use = Gg;
                                if (use_sex) {
                                    counts_to_ialk_G_c(&pool_cnt_gs[(size_t)(g_id * 2) * lk_sz], S_kern, Gg,
                                                       max_raw_len, K_ages, 5, Ggs1, col_n_buf, sm_col_buf);
                                    counts_to_ialk_G_c(&pool_cnt_gs[(size_t)(g_id * 2 + 1) * lk_sz], S_kern, Gg,
                                                       max_raw_len, K_ages, 5, Ggs2, col_n_buf, sm_col_buf);
                                    Gs1_use = Ggs1;
                                    Gs2_use = Ggs2;
                                }
                            }
                            double *out_pi_g = &ptr_boot_ayg[out_gi][(size_t)b * n_age_cells];
                            deconvolve_ialk_c(&yg_raw_mat[(size_t)lf_gi * n_raw_cells],
                                              max_raw_len, K_ages, use_sex,
                                              Gg_use, Gs1_use, Gs2_use, ialk_max_iter, ialk_tol,
                                              out_pi_g,
                                              act_idx_buf, pos_l_buf, p_pos_buf,
                                              pi_vec_buf, pi_new_buf, tmp_k_buf);
                            if (do_claa && afg_claa_g_count[out_gi] > 0) {
                                int stg = afg_claa_g_start[out_gi];
                                project_claa_slices_c(&yg_raw_mat[(size_t)lf_gi * n_raw_cells],
                                                      max_raw_len, K_bins, K_ages, use_sex, raw_to_bin, 1,
                                                      NULL, NULL, NULL, Gg_use, Gs1_use, Gs2_use, out_pi_g,
                                                      afg_claa_g_count[out_gi],
                                                      &claa_g_out[stg], &claa_g_sex[stg], &claa_g_age[stg],
                                                      ptr_boot_claa_g, b, claa_jbin_buf);
                            }
                        }
                    }
                }
            }

            /* Option A centered Dirichlet-Multinomial draws for single-vessel CAAL cells (`V == 1`) */
            if (do_caal) {
                for (int k = 0; k < n_caal_s_v1; k++) {
                    int out_i = caal_s_v1_out[k];
                    draw_dm_full_vec_c(caal_s_v1_nsamp[k],
                                       &caal_s_v1_phat[(size_t)k * K_ages], K_ages,
                                       caal_s_v1_deff[k],
                                       &ptr_boot_caal_s[out_i][(size_t)b * K_ages],
                                       tmp_idx, tmp_q, tmp_q2, tmp_prb, tmp_cnt);
                }
                for (int k = 0; k < n_caal_g_v1; k++) {
                    int out_i = caal_g_v1_out[k];
                    draw_dm_full_vec_c(caal_g_v1_nsamp[k],
                                       &caal_g_v1_phat[(size_t)k * K_ages], K_ages,
                                       caal_g_v1_deff[k],
                                       &ptr_boot_caal_g[out_i][(size_t)b * K_ages],
                                       tmp_idx, tmp_q, tmp_q2, tmp_prb, tmp_cnt);
                }
            }
        }
    }

    PutRNGstate();
    UNPROTECT(3);
    return ret;
}

static const R_CallMethodDef CallEntries[] = {
    {"C_run_three_stage_bootstrap", (DL_FUNC) &C_run_three_stage_bootstrap, 1},
    {NULL, NULL, 0}
};

void R_init_fmacomp(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
