/* Native-routine registration for arcstat (CRAN-compliant .C interface). */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include "arclen.h"
#include "arcdistc.h"
#include "bayesarc.h"
#include "cfarc.h"
#include "arccirc.h"
#include "arck4.h"
#include "arceq.h"
#include "arceq2.h"
#include "arcvc.h"
#include "arceqfit.h"
#include "arcbatch.h"
#include "arcshared.h"
#include "arcthreads.h"

static const R_CMethodDef CEntries[] = {
  {"arc_set_threads",   (DL_FUNC) &arc_set_threads,   2},
  {"arcbt_locus_k",     (DL_FUNC) &arcbt_locus_k,     3},
  {"arcbt_k4eq",        (DL_FUNC) &arcbt_k4eq,        17},
  {"arcbt_host",        (DL_FUNC) &arcbt_host,        14},
  {"arcbt_k4fit",       (DL_FUNC) &arcbt_k4fit,       18},
  {"arcbt_mvshare",     (DL_FUNC) &arcbt_mvshare,     6},
  {"arcbt_wald",        (DL_FUNC) &arcbt_wald,        9},
  {"arcbt_wald_cdf",    (DL_FUNC) &arcbt_wald_cdf,    5},
  {"arcbt_wald_readings",(DL_FUNC) &arcbt_wald_readings,4},
  {"arcbt_lmomw",       (DL_FUNC) &arcbt_lmomw,       11},
  {"arcsh_fit",         (DL_FUNC) &arcsh_fit,         12},
  {"arcsh_perm",        (DL_FUNC) &arcsh_perm,        14},
  {"arcbt_k4_boot",     (DL_FUNC) &arcbt_k4_boot,     18},
  {"arcbt_k4eq_boot",   (DL_FUNC) &arcbt_k4eq_boot,   19},
  {"arck4_mv_boot",     (DL_FUNC) &arck4_mv_boot,     16},
  {"arceqfit_bc",       (DL_FUNC) &arceqfit_bc,       13},
  {"arceqfit_bc_boot",  (DL_FUNC) &arceqfit_bc_boot,  13},
  {"arceqfit_k4eq",     (DL_FUNC) &arceqfit_k4eq,     12},
  {"arceqfit_k4eq_boot",(DL_FUNC) &arceqfit_k4eq_boot,14},
  {"arceqfit_msim",     (DL_FUNC) &arceqfit_msim,     14},
  {"arceqfit_score_at", (DL_FUNC) &arceqfit_score_at, 8},
  {"arceqfit_blocklen", (DL_FUNC) &arceqfit_blocklen, 3},
  {"arceqfit_nullT",    (DL_FUNC) &arceqfit_nullT,    13},
  {"arceqfit_estsim",   (DL_FUNC) &arceqfit_estsim,   8},
  {"arceqfit_taus",     (DL_FUNC) &arceqfit_taus,     6},
  {"arceqfit_bsweep",   (DL_FUNC) &arceqfit_bsweep,   4},
  {"arceqfit_absweep",  (DL_FUNC) &arceqfit_absweep,  5},
  {"arceqfit_Esweep",   (DL_FUNC) &arceqfit_Esweep,   4},
  {"arcvc_icc_oneway",  (DL_FUNC) &arcvc_icc_oneway,  5},
  {"arcvc_locus_dist",  (DL_FUNC) &arcvc_locus_dist,  7},
  {"al_statistic",      (DL_FUNC) &al_statistic,      3},
  {"al_pvalue",         (DL_FUNC) &al_pvalue,         3},
  {"al_moments",        (DL_FUNC) &al_moments,        2},
  {"arcq_qd",           (DL_FUNC) &arcq_qd,           6},
  {"arcq_arclength",    (DL_FUNC) &arcq_arclength,    5},
  {"al_band_model",     (DL_FUNC) &al_band_model,     5},
  {"al_band_model_star",(DL_FUNC) &al_band_model_star,5},
  {"al_band_sample",    (DL_FUNC) &al_band_sample,    5},
  {"al_scale",          (DL_FUNC) &al_scale,          5},
  {"al_scale_raw",      (DL_FUNC) &al_scale_raw,      5},
  {"sample_lmoments_c", (DL_FUNC) &sample_lmoments_c, 4},
  {"arcq_fit_cf_c",     (DL_FUNC) &arcq_fit_cf_c,     3},
  {"bb_post",           (DL_FUNC) &bb_post,           5},
  {"bb_ref",            (DL_FUNC) &bb_ref,            5},
  {"cf_arclength_emp",  (DL_FUNC) &cf_arclength_emp,  5},
  {"arceq_readings",   (DL_FUNC) &arceq_readings,   6},
  {"arceq_readings_vsl",(DL_FUNC) &arceq_readings_vsl, 4},
  {"arceq2_bc_q",       (DL_FUNC) &arceq2_bc_q,       5},
  {"arceq2_bc_cdf",     (DL_FUNC) &arceq2_bc_cdf,     5},
  {"arceq2_bc_pdf",     (DL_FUNC) &arceq2_bc_pdf,     5},
  {"arceq2_ub_quad",    (DL_FUNC) &arceq2_ub_quad,    3},
  {"arceq2_E",          (DL_FUNC) &arceq2_E,          3},
  {"arceq2_bstar",      (DL_FUNC) &arceq2_bstar,      2},
  {"arck4_q",           (DL_FUNC) &arck4_q,           7},
  {"arck4_cdf",         (DL_FUNC) &arck4_cdf,         7},
  {"arck4_pdf",         (DL_FUNC) &arck4_pdf,         7},
  {"arck4_tau34",       (DL_FUNC) &arck4_tau34,       4},
  {"arck4_runmed",      (DL_FUNC) &arck4_runmed,      5},
  {"arck4_band_model",  (DL_FUNC) &arck4_band_model,  7},
  {"arck4_band_sample", (DL_FUNC) &arck4_band_sample, 7},
  {"arck4_readings",    (DL_FUNC) &arck4_readings,    3},
  {"arck4_fit_lmom",    (DL_FUNC) &arck4_fit_lmom,    4},
  {"arck4_fit_aleq",    (DL_FUNC) &arck4_fit_aleq,    6},
  {"arck4_fit_nls",     (DL_FUNC) &arck4_fit_nls,     5},
  {"arck4_fit_nls_drift", (DL_FUNC) &arck4_fit_nls_drift, 5},
  {"arck4_fit_varpro",  (DL_FUNC) &arck4_fit_varpro,  9},
  {"arck4_band_trop_mean", (DL_FUNC) &arck4_band_trop_mean, 7},
  {"arck4_fit_nalr",    (DL_FUNC) &arck4_fit_nalr,    13},
  {"arck4_fit_nalr_ms", (DL_FUNC) &arck4_fit_nalr_ms, 15},
  {"arck4_nalr_obj",    (DL_FUNC) &arck4_nalr_obj,    14},
  {"arck4_fit_nalr_auto", (DL_FUNC) &arck4_fit_nalr_auto, 15},
  {"arcc_c3max",          (DL_FUNC) &arcc_c3max,          1},
  {"arcc_qd3",            (DL_FUNC) &arcc_qd3,            4},
  {"arcc_Q3",             (DL_FUNC) &arcc_Q3,             4},
  {"arcc_dens3",          (DL_FUNC) &arcc_dens3,          5},
  {"arcc_trigmom3",       (DL_FUNC) &arcc_trigmom3,       5},
  {"arcc_rand3",          (DL_FUNC) &arcc_rand3,          5},
  {"arcc_exact_ci",      (DL_FUNC) &arcc_exact_ci,      10},
  {"arcc_gof",           (DL_FUNC) &arcc_gof,            7},
  {"arcc_gof_pb",        (DL_FUNC) &arcc_gof_pb,         6},
  {"arcc_fit3",           (DL_FUNC) &arcc_fit3,           4},
  {"arcc_qd_fr",          (DL_FUNC) &arcc_qd_fr,          6},
  {"arcc_trigmom_fr",     (DL_FUNC) &arcc_trigmom_fr,     7},
  {"arcc_Q_fr",           (DL_FUNC) &arcc_Q_fr,           7},
  {"arcc_dens_fr",        (DL_FUNC) &arcc_dens_fr,        8},
  {"arcc_rand_fr",        (DL_FUNC) &arcc_rand_fr,        8},
  {"arcc_lmom",           (DL_FUNC) &arcc_lmom,           4},
  {"arcc_rho_from_lmom",  (DL_FUNC) &arcc_rho_from_lmom,  4},
  {"arcc_qmin_rho",       (DL_FUNC) &arcc_qmin_rho,       5},
  {"arcc_admiss",         (DL_FUNC) &arcc_admiss,         6},
  {"arcc_factorise",      (DL_FUNC) &arcc_factorise,      4},
  {"arcc_fit_fr",         (DL_FUNC) &arcc_fit_fr,         6},
  {"arcc_temper_vm",     (DL_FUNC) &arcc_temper_vm,     7},
  {"arcc_temper_vm_trigmom", (DL_FUNC) &arcc_temper_vm_trigmom, 6},
  {NULL, NULL, 0}
};

void R_init_arcstat(DllInfo *dll) {
  R_registerRoutines(dll, CEntries, NULL, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  /* Quantile-family routines made callable from dependent packages' C, through
   * inst/include/arcstatAPI.h. Additive: nothing above changes, and no numerics are affected.
   * Dynamic symbol lookup stays disabled, which is why the registration is explicit. */
  R_RegisterCCallable("arcstat", "arck4_q",         (DL_FUNC) &arck4_q);
  R_RegisterCCallable("arcstat", "arck4_tau34",     (DL_FUNC) &arck4_tau34);
  R_RegisterCCallable("arcstat", "arck4_fit_lmom",  (DL_FUNC) &arck4_fit_lmom);
  R_RegisterCCallable("arcstat", "arceq2_bc_q",     (DL_FUNC) &arceq2_bc_q);
  R_RegisterCCallable("arcstat", "arceq2_bc_pdf",   (DL_FUNC) &arceq2_bc_pdf);
}
