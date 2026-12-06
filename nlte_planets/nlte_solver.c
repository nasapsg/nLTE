// -----------------------------------------------------------------------------
// Non-LTE generalized planetary solver
// Geronimo Villanueva, NASA-GSFC
// Latest updated on 29 November 2026
// -----------------------------------------------------------------------------
#define _FILE_OFFSET_BITS 64
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <dirent.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <errno.h>
#include <limits.h>
#include <float.h>
#include <pthread.h>
#include <fcntl.h>
#include <unistd.h>
#include <time.h>

enum { name_length = 32, line_length = 32768, maxiter = 10, nprocessors = 8 };
static const double c2 = 1.4387768775039338, boltzmann = 1.380649e-23, inv_avogadro = 1.0 / 6.022140857e23, tiny = 1.0e-300, planck = 6.62607015e-34, light_speed = 2.99792458e8;
static const double passive_fractional_sigma = 0.025, passive_floor_sigma_cm = 8.0;
static const double au_m = 1.495978707e11, solar_radius_m = 6.957e8, pi = 3.141592653589793238462643383279502884, rate_tolerance = 1.0e-5, state_tolerance = 1.0e-5, tvib_tolerance = 5.0, mass_tolerance = 1.0e-4, conservation_tolerance = 1.0e-5;

long n_species = 0, n_states = 0, n_reactions = 0, n_temperatures = 0, n_bands = 0, n_layers = 0;
int *species_ids = NULL, *molecule_ids = NULL, *isotope_ids = NULL;
char **species_names = NULL;
double *species_abundance = NULL;
int *state_ids = NULL, *state_species = NULL, *vibrational_ids = NULL, *psg_level_ids = NULL;
double *state_energy = NULL, *state_degeneracy = NULL;
int *band_ids = NULL, *band_upper_ids = NULL, *band_lower_ids = NULL, *band_upper = NULL, *band_lower = NULL, *band_separated = NULL;
double *band_abundance = NULL, *band_Aul = NULL, *temperature_grid = NULL;
int *passive_window = NULL, *passive_window_blue = NULL;
double *passive_center = NULL, *passive_sigma = NULL;
double **passive_red_norm = NULL, **passive_blue_norm = NULL;
int *reaction_ids = NULL, *reactant1_species = NULL, *reactant1_state = NULL, *reactant2_species = NULL, *reactant2_state = NULL, *product1_species = NULL, *product1_state = NULL, *product2_species = NULL, *product2_state = NULL, *reversible = NULL;
double **rate_table = NULL;
int max_sid = 0, max_spid = 0, *state_map = NULL, *species_map = NULL;
double star_temperature, star_radius;
double airmass = -1.0, solar_distance_au = 1.0, surface_temperature = 0.0, surface_emissivity = 1.0, space_temperature = 2.725;
int ckbands_mode = 0;
unsigned char *ckbands_data = NULL;
size_t ckbands_size = 0;
double *altitude = NULL, *pressure = NULL, *temperature_all = NULL, **vmr = NULL, **density = NULL, **density_total = NULL, **population_all = NULL, **lte_population = NULL;
static const char *apriori_source = NULL;
double **rates_forward = NULL, **rates_reverse = NULL, **radiative_net = NULL, **radiative_diffuse = NULL, **radiative_solar = NULL, **radiative_up = NULL, **radiative_up_diffuse = NULL, **radiative_up_solar = NULL;
double **radiative_stim = NULL, **radiative_stim_diffuse = NULL, **radiative_stim_solar = NULL, **radiative_down = NULL, **radiative_einstein = NULL, **tau_total_max = NULL, **tau_total_min = NULL, **tau_band_max = NULL, **tau_band_min = NULL;
int *file_band = NULL, *file_molecule = NULL, *file_isotope = NULL, *file_iteration = NULL;
long *file_points = NULL;
int *file_fields = NULL;
off_t *file_data_offset = NULL, *file_freq_offset = NULL;
char **file_names = NULL;
long n_files = 0, files_allocated = 0;
int *band_windows = NULL, *band_active = NULL, *ground_state = NULL;
double *cell_thickness = NULL;
long next_window = 0, n_window_work = 0, *window_offset = NULL;
pthread_mutex_t window_mutex = PTHREAD_MUTEX_INITIALIZER;
double ***thread_net = NULL, ***thread_diffuse = NULL, ***thread_solar = NULL, ***thread_up = NULL, ***thread_up_diffuse = NULL, ***thread_up_solar = NULL, ***thread_stim = NULL, ***thread_stim_diffuse = NULL;
double ***thread_stim_solar = NULL, ***thread_einstein = NULL, ***thread_tau_total_max = NULL, ***thread_tau_total_min = NULL, ***thread_tau_band_max = NULL, ***thread_tau_band_min = NULL, thread_solar_dilution = 0.0;
double thread_mu0 = 0.0, **curtis_thread_matrix = NULL, **curtis_thread_rhs = NULL, *curtis_thread_maxbase = NULL;
long curtis_nunknown = 0, chunk_size = 1024;
double **curtis_grid = NULL, **curtis_weights = NULL;
int **curtis_descriptors = NULL;
long *curtis_task_offset = NULL, n_curtis_tasks = 0, next_curtis_task = 0, n_convergence = 0;
double history_change[maxiter], history_balance[maxiter], history_rate_budget[maxiter], history_mass_change[maxiter], history_conservation[maxiter], history_tvib_change[maxiter];
long history_tvib_lev[maxiter], history_tvib_state[maxiter];
double history_netperpop[maxiter];
long history_change_lev[maxiter], history_change_state[maxiter], history_bal_lev[maxiter], history_bal_state[maxiter], history_rate_lev[maxiter], history_rate_sp[maxiter];
double history_matrix_resid[maxiter], history_mcm_seconds[maxiter], history_see_seconds[maxiter], history_maxfactor[maxiter], history_fixed_worst[maxiter], history_fixed_budget[maxiter], history_fixed_rms[maxiter];
double history_min_alpha[maxiter], history_curtis_identity[maxiter];
long history_newton_accepted[maxiter], history_fixed_evals[maxiter], history_clipped_directions[maxiter], history_clipped_variables[maxiter], history_backtracks[maxiter], history_invalid_tvib[maxiter];
long history_mass_lev[maxiter], history_mass_sp[maxiter];
int history_inner_done[maxiter], history_bound_limited[maxiter], history_converged[maxiter];
double cm_radiative_identity = NAN, cm_full_identity = NAN;

// Function declarations.
double *array1D(long m1, int clear);
double **array2D(long m1, long m2, int clear);
double ***array3D(long m1, long m2, long m3, int clear);
void free2D(double **ptr, long m1);
void free3D(double ***ptr, long m1, long m2);
char **arrayChar2D(long m1, long m2, int clear);
void freeChar2D(char **ptr, long m1);
void stop_error(const char *message);
int data_line(FILE *fp, char *line, int length);
int state_index(int sid);
int species_index(int spid);
void free_all(void);
static double wall_seconds(void);
static void transfer_factors(double x, double *trans, double *psi, double *chi);
static double planck_wavenumber_cm(double wn_cm, double temperature);
static void allocate_band_file_arrays(long nfile);
static int parse_ckm_band_filename(const char *name, int *mol, int *iso, int *up, int *lo, int *iter);
static int find_ckm_band(int mol, int iso, int up, int lo);
static void sort_band_files(void);
static int ckband_name(const char *name, const char *suffix, int *mol, int *iso);
static int ckband_selected(const char *directory, const char *name, const char *suffix, int *mol, int *iso);
static double *ckbands_weights(long k, const double *freq, long npts);
static double *read_band_frequency(long k);
static void spectral_band_coeff(long lev, int upper, int lower, double wn_cm, double sigma_pure, double *k_abs, double *k_stim, double *e_up, double *a_per_wn);
static void zero_radiative_operator(void);
static void build_window_worklist(void);
static double ***read_opacity_chunk(const int *fds, long begin, long nfile, long p0, long nblock);
static void *radiative_window_worker(void *arg);
static void validate_radiative_rate_identity(void);
static void compute_radiative_rates(void);
static void prepare_passive_bands(void);
static void passive_point(long tid, long window, double wn, double spectral_weight, const double *jmean, const double *beamavg, const double *jexp, double **K, double **beup, long nfile, long first_record, const double *pathcm, double *A, double *rhs, double *maxbase);
static void passive_vacuum(double *A, double *rhs);
static double passive_emission_per_population(long b, long w, long lev, double wn);
static void reaction_stoichiometry(long r, int *idx, int *nu, int *nidx);
static double physical_balance_metrics(double *max_net_per_pop, long *worst_lev, long *worst_state, double *rate_budget, long *rate_lev, long *rate_species);
static void allocate_radiative_operator(void);
static int cm_ludcmp(double *a, long n, long *indx, double *vv);
static void cm_lubksb(const double *a, long n, const long *indx, double *b);
static double linear_residual_vector(const double *a, const double *b, const double *x, double *r, long n);
static int solve_oem_lu(const double *a, double *rhs, long n, const double *colscale);
static void free_curtis_window_tasks(void);
static void *curtis_window_worker(void *arg);
static void exact_collision_residual_jacobian_level(long lev, const double *n, double *res, double *jac);
static double tvib_relative_ground_pop(long lev, long state, const double *pop);
static void write_convergence_history(const char *filename);
static void apriori_error(const char *filename, long lineno, const char *why);
static void write_tvib_output(const char *filename, const char *population_label);
static void write_rate_diagnostics(const char *filename, const char *population_label);
static void write_physics_diagnostics(const char *filename, const char *population_label);
static int fractions_to_pop(const double *x, double *n, const int *st_to_var, long nred);
static void state_production_loss(long lev, const double *n, double *prod, double *loss);
static double fixed_see_relative_metrics(const double *F, const double *n, const int *vs, long ns, double *relative_rms, double *rate_budget);
static int reduced_see(const double *x, double *n, double *F, double *J, const double *rad, const double *offset, double *cr, double *cj, const int *vs, const int *sv, long ns, double *rms);

// Main program
int main(void) {
  // Parameters of the run
  char database[1024] = "nlte_config.txt";
  char atmosphere[1024], opacity_source[1024], opacity_interpolated[1024], ckm_suffix[32] = "";
  int ckbands, overwrite = 1, run_mode = 0;
  char tvib_output[1024] = "nlte_tvibs.txt", rate_output[1024] = "nlte_rates.txt", physics_output[1024] = "nlte_physics.txt";
  char opacity_diagnostics_output[1024] = "nlte_opacity.txt", convergence_output[1024] = "nlte_convergence.txt", warm_start[1024] = "";
  long chunk_points = 1024;
  const char *outfile = tvib_output, *rateoutfile = rate_output, *physicsoutfile = physics_output, *historyoutfile = convergence_output;
  double residual;
  char tvib_label[256];
  int rates_only = (run_mode == 2);

  // Working variables.
  const char * gas_names[19] = {"H2", "He", "CO2", "N2", "O2", "H2O", "CO", "CH4", "Ar", "O", "H", "N", "O3", "NO", "NO2", "N2O", "HCN", "C2H2", "C2H6"};
  const double gas_weights[19] = {2.6, 4, 44, 28, 32, 18, 28, 16, 40, 16, 1, 14, 48, 30, 46, 44, 27, 26, 30};
  const char * fields[4] = {"GAS", "TYPE", "ABUN", "UNIT"};
  const char *psgfile, *major, *ck_filename, *bf_dirname, *bf_fname;
  long psg_i, psg_s, psg_b, psg_j, bottom, dominant, ngas, l, ckload_b, bf_k, bf_npts, cm_nunk, cm_t, cm_i, cm_j, cm_q, prep_w, prep_j, prep_k, prep_kfreq, prep_chunk, prep_begin;
  long prep_nfile, prep_npts, rd_ns, rd_row, rd_col, nvar, full, balcheck_bal_lev, balcheck_r, balcheck_s, balcheck_b, jx_lev, jx_sr_r, jx_sr_s, jx_t, jx_b;
  double **bulk, psg_weight, *pv, *tv, ckload_wn, ckload_weight, *cm_a, *cm_rhs, *prep_freq, maxbase, *rd_rad, *rd_offset, *bal_res, *bal_gross, *jx_n, *jx_res, **jx_jac, jx_a, jx_bv;
  double jx_c, jx_d, jx_rf, jx_rr, dq;
  FILE *psg_fp, *ckload_fp;
  int ck_mol, ck_iso_check, ckload_w, ckload_ib, ckload_g, ckload_band, records, lastwin, bf_band, bf_iter, bf_storage_fields, n, bf_sp, jx_ia, jx_ib, jx_ic, jx_id, jx_idx[4];
  int jx_nu[4], jx_nidx, jx_q, m;
  struct stat ckload_st;
  int32_t ckload_hdr[6], ckload_wh[3], ckload_info[3];
  off_t file_end, frequency_offset, opacity_offset, next;
  size_t base;
  pthread_t *threads;
  const double *rd_a, *rd_rhs;
  const int *rd_var_state;
  long double e2, f2;
  FILE *db_fp, *atm_fp, *check_fp;
  struct stat op_size_stat, op_dbs, op_ats, op_srcs, op_dsts, audit_st;
  time_t op_metadata_time;
  const char *atm_filename, *prior_apriori_input, *check_filename;
  char *db_p, *db_end, db_line[32768], db_name[32], *atm_p, *atm_end, atm_line[32768];
  int db_sid = 0, *atm_isotope_reference, *atm_vmr_column_to_species, atm_nhead, atm_nconsumed, atm_inline_species_map, *op_j0, *op_j1, *op_k0, *op_k1, op_used[340], mapping_active, mapping_missing, *solve_vs, *solve_sv;
  int solve_ok, lt_sids[4], lt_qidx, lt_idx;
  long long op_size_divisor, op_size_npts;
  long rate_lower, rate_upper, db_i, db_j, db_value, atm_i, atm_j, atm_sp, atm_nspec_file, atm_nspec_mapped, atm_nspec_ignored, op_lev, op_l, op_j, op_used_count, lte_i, lte_s, lte_sp;
  long rate_i, rate_r, rate_j, rate_clamped_low, rate_clamped_high, rate_partial_rows, rate_zero_rows, ground_sp, ground_s, height_i, mapping_b, check_k, check_i, check_p, check_b;
  long solve_nfull, solve_ns, solve_nvar, solve_outer, solve_lev, solve_s, solve_i, solve_nv, finish_i, finish_s, finish_sp, finish_worst_lev, finish_worst_state, finish_rate_lev, finish_rate_sp;
  long lt_i, lt_r, lt_s, ci_nunk, ci_lev, ci_state, ci_column, *pc_worst_lev, *pc_worst_state, *pc_mass_lev, *pc_mass_species, pc_i, pc_s, pc_sp, pc_wi, pc_ws, pc_wm_i, pc_wm_sp;
  long *tv_worst_lev, *tv_worst_state, *tv_invalid_count, tv_i, tv_s, tv_wi, tv_ws, tv_invalid, bd_ns, bd_lev, bd_i, bd_limited, bd_nvar, sr_lev, sr_s;
  const int op_np = 17, op_nt = 20, op_ncell = 340, solve_max_inner = 12, solve_max_backtrack = 24, *bd_vs;
  const double op_gp[17] = {1e2, 5e1, 1e1, 5e0, 1e0, 5e-1, 1e-1, 5e-2, 1e-2, 5e-3, 1e-3, 5e-4, 1e-4, 5e-5, 1e-5, 5e-6, 1e-6 };
  const double op_gt[20] = {40, 70, 100, 130, 150, 180, 210, 250, 290, 340, 400, 470, 550, 640, 750, 880, 1000, 1200, 1500, 2000 }, *ci_Arad, *ci_rhsrad, *bd_x, *bd_lo, *bd_hi;
  double rate_k0, rate_k1, rate_fraction, atm_ntotal, atm_max_sum, *op_wp, *op_wt, lte_weight, *lte_partition, rate_kf, rate_r1, rate_r2, rate_p1, rate_p2, ground_emin, height_zlo, height_zhi;
  double **check_sint, **check_speak;
  double *solve_Ar, *solve_br, *solve_rad, *solve_offset, *solve_x, *solve_trial, *solve_lo, *solve_hi, *solve_n, *solve_F, *solve_Ft, *solve_J, *solve_d, *solve_cr, *solve_cj;
  double **solve_oldpop, finish_maxcons, finish_maxres, finish_v, finish_sum, finish_nt, finish_minpop, finish_netperpop, finish_rate_budget, finish_balance, *lt_residual, *lt_scale;
  double lt_r1, lt_r2, lt_p1, lt_p2, lt_rf, lt_rr, lt_q, lt_ratio, lt_maxratio, ci_maxrel, *ci_collision_residual, *ci_exact_residual, *ci_gross, **pc_candidate, **pc_reference;
  double *pc_mass_change, *pc_mass_conservation, pc_maxc, pc_maxmass, pc_maxcons, *pc_abschange, *pc_total, **tv_oldpop, tv_maxchange;
  double *bd_step, *sr_n, *sr_r, **sr_j, sr_maxv, sr_v, sr_scale;

  char mode[32];
  double **qvib_full, **qvib_missing, qmodel, qmissing, qnode;
  long qsp, qs, qt;
  int qspid, qcount, db_end_of_fields, db_nscan;
  char *db_tail, db_extra;
  double db_aul, db_aul0;
  FILE *level_fp, *audit_opacity_fp;
  long audit_opacity_layer;
  off_t audit_opacity_base;
  double *audit_weights;
  db_fp = fopen(database, "r");
  if (!db_fp) stop_error("cannot open NLTE configuration/database");
  if (!data_line(db_fp, db_line, line_length) || sscanf(db_line, "%ld %ld %ld %ld %ld", &n_species, &n_states, &n_reactions, &n_temperatures, &n_bands) != 5 || n_species <= 0 || n_states <= 0 || n_reactions < 0 || n_temperatures <= 0 || n_bands < 0)
    stop_error("invalid NLTE configuration header (line 1)");
  if (!data_line(db_fp, db_line, line_length) || sscanf(db_line, "%1023s", atmosphere) != 1)
    stop_error("invalid atmosphere in configuration (line 2)");
  if (!data_line(db_fp, db_line, line_length) || sscanf(db_line, "%31s", mode) != 1)
    stop_error("invalid opacity mode in configuration (line 3)");
  ckbands = !strcmp(mode, "corrk");
  if (!data_line(db_fp, db_line, line_length) || sscanf(db_line, "%1023s", opacity_interpolated) != 1)
    stop_error("invalid interpolation directory in configuration (line 4)");
  if (!data_line(db_fp, db_line, line_length) || sscanf(db_line, "%1023s %31s", opacity_source, ckm_suffix) < 1)
    stop_error("invalid opacity source in configuration (line 5)");
  if (!data_line(db_fp, db_line, line_length) || sscanf(db_line, "%lf %lf", &star_temperature, &star_radius) != 2 || !isfinite(star_temperature) || star_temperature <= 0.0 || !isfinite(star_radius) || star_radius <= 0.0)
    stop_error("invalid stellar temperature or radius in configuration (line 6)");
  if (ckbands < 0 || ckbands > 1 || (run_mode != 0 && run_mode != 2) || !database[0] || !atmosphere[0] || !opacity_interpolated[0] || !opacity_source[0]) stop_error("invalid NLTE input configuration");
  if (!strcmp(opacity_source, opacity_interpolated)) stop_error("opacity source and output must differ");
  ckbands_mode = ckbands;
  chunk_size = chunk_points < 128 ? 128 : chunk_points > 4096 ? 4096 : chunk_points;
  if (warm_start[0] && !rates_only) apriori_source = warm_start;

  // Continue reading species, states, bands and reactions from the same file.
  species_ids = malloc(n_species * sizeof(int));
  molecule_ids = malloc(n_species * sizeof(int));
  isotope_ids = malloc(n_species * sizeof(int));
  species_names = arrayChar2D(n_species, name_length, 0);
  species_abundance = array1D(n_species, 0);
  if (!species_ids || !molecule_ids || !isotope_ids || !species_names || !species_abundance) stop_error("species allocation failed");
  max_spid = 0;
  for (db_i = 0; db_i < n_species; db_i++) {
    if (!data_line(db_fp, db_line, line_length)) stop_error("short species section");
    db_end_of_fields = 0;
    db_nscan = sscanf(db_line, "%d %d %d %31s %lf %n", &species_ids[db_i], &molecule_ids[db_i], &isotope_ids[db_i], db_name, &species_abundance[db_i], &db_end_of_fields);
    db_tail = db_line + db_end_of_fields;
    if (db_nscan != 5) stop_error("bad species row: expected SPID MOL ISO NAME HITRAN_ABUND");
    while (isspace((unsigned char) *db_tail)) db_tail++;
    if (*db_tail && *db_tail != '#') stop_error("unexpected extra species fields after HITRAN_ABUND");
    if (!(species_abundance[db_i] > 0.0) || !(species_abundance[db_i] <= 1.0) || !isfinite(species_abundance[db_i])) stop_error("HITRAN_ABUND must be finite and in (0,1]");
    snprintf(species_names[db_i], name_length, "%s", db_name);
    if (species_ids[db_i] > max_spid) max_spid = species_ids[db_i];
  }
  state_ids = malloc(n_states * sizeof(int));
  state_species = malloc(n_states * sizeof(int));
  vibrational_ids = malloc(n_states * sizeof(int));
  psg_level_ids = malloc(n_states * sizeof(int));
  state_energy = array1D(n_states, 0);
  state_degeneracy = array1D(n_states, 0);
  if (!state_ids || !state_species || !vibrational_ids || !psg_level_ids) stop_error("state allocation failed");
  max_sid = 0;
  for (db_i = 0; db_i < n_states; db_i++) {
    if (!data_line(db_fp, db_line, line_length)) stop_error("short state section");
    if (sscanf(db_line, "%d %d %d %d %lf %lf", &state_ids[db_i], &state_species[db_i], &vibrational_ids[db_i], &psg_level_ids[db_i], &state_energy[db_i], &state_degeneracy[db_i]) != 6) stop_error("bad state row");
    if (state_degeneracy[db_i] <= 0.0) stop_error("non-positive state degeneracy");
    if (state_ids[db_i] > max_sid) max_sid = state_ids[db_i];
  }
  state_map = malloc((max_sid + 1) * sizeof(int));
  species_map = malloc((max_spid + 1) * sizeof(int));
  if (!state_map || !species_map) stop_error("map allocation failed");
  for (db_i = 0; db_i <= max_sid; db_i++) state_map[db_i] = -1;
  for (db_i = 0; db_i <= max_spid; db_i++) species_map[db_i] = -1;
  for (db_i = 0; db_i < n_states; db_i++) {
    if (state_map[state_ids[db_i]] >= 0) stop_error("duplicate SID");
    state_map[state_ids[db_i]] = (int) db_i;
  }
  for (db_i = 0; db_i < n_species; db_i++) {
    if (species_map[species_ids[db_i]] >= 0) stop_error("duplicate SPID");
    species_map[species_ids[db_i]] = (int) db_i;
  }
  for (db_i = 0; db_i < n_states; db_i++) species_index(state_species[db_i]);
  if (!data_line(db_fp, db_line, line_length) || sscanf(db_line, "QVIB %d%n", &qcount, &db_sid) != 1 || qcount != op_nt) stop_error("missing QVIB temperature grid; regenerate nlte_config.txt");
  db_p = db_line + db_sid;
  for (qt = 0; qt < op_nt; qt++) {
    qnode = strtod(db_p, &db_end);
    if (db_end == db_p || !isfinite(qnode) || qnode != op_gt[qt]) stop_error("QVIB grid differs from opacity temperature grid");
    db_p = db_end;
  }
  while (isspace((unsigned char)*db_p)) db_p++;
  if (*db_p && *db_p != '#') stop_error("extra QVIB grid values");
  qvib_full = array2D(n_species, op_nt, 0);
  qvib_missing = array2D(n_species, op_nt, 0);
  for (qsp = 0; qsp < n_species; qsp++) {
    if (!data_line(db_fp, db_line, line_length) || sscanf(db_line, "%d%n", &qspid, &db_sid) != 1 || qspid != species_ids[qsp]) stop_error("invalid QVIB species order");
    db_p = db_line + db_sid;
    for (qt = 0; qt < op_nt; qt++) {
      qvib_full[qsp][qt] = strtod(db_p, &db_end);
      if (db_end == db_p || !isfinite(qvib_full[qsp][qt]) || qvib_full[qsp][qt] <= 0.0) stop_error("invalid full QVIB value");
      db_p = db_end;
      qmodel = 0.0;
      for (qs = 0; qs < n_states; qs++) if (state_species[qs] == qspid) qmodel += state_degeneracy[qs] * exp(-c2 * state_energy[qs] / op_gt[qt]);
      if (qvib_full[qsp][qt] < qmodel * (1.0 - 1e-10)) stop_error("full QVIB smaller than modeled partition function");
      qvib_missing[qsp][qt] = fmax(0.0, qvib_full[qsp][qt] - qmodel);
    }
    while (isspace((unsigned char)*db_p)) db_p++;
    if (*db_p && *db_p != '#') stop_error("extra QVIB species values");
  }
  band_ids = malloc(n_bands * sizeof(int));
  band_upper_ids = malloc(n_bands * sizeof(int));
  band_lower_ids = malloc(n_bands * sizeof(int));
  band_upper = malloc(n_bands * sizeof(int));
  band_lower = malloc(n_bands * sizeof(int));
  band_separated = malloc(n_bands * sizeof(int));
  band_abundance = array1D(n_bands, 0);
  band_Aul = array1D(n_bands, 0);
  if (!band_ids || !band_upper_ids || !band_lower_ids || !band_upper || !band_lower || !band_separated || !band_abundance) stop_error("band allocation failed");
  for (db_i = 0; db_i < n_bands; db_i++) {
    if (!data_line(db_fp, db_line, line_length)) stop_error("short radiative-band section");
    db_nscan = sscanf(db_line, "%d %d %d %lf %lf %c", &band_ids[db_i], &band_upper_ids[db_i], &band_lower_ids[db_i], &db_aul, &db_aul0, &db_extra);
    if (db_nscan != 5) stop_error("bad radiative-band row; expected BID SID_UP SID_LOW AUL AUL0");
    if (!isfinite(db_aul) || db_aul < 0.0 || !isfinite(db_aul0) || db_aul0 < 0.0) stop_error("invalid Einstein A in NLTE database");
    band_Aul[db_i] = db_aul;
    band_upper[db_i] = state_index(band_upper_ids[db_i]);
    band_lower[db_i] = state_index(band_lower_ids[db_i]);
    if (state_species[band_upper[db_i]] != state_species[band_lower[db_i]]) stop_error("radiative band connects different species");
    if (!(state_energy[band_upper[db_i]] > state_energy[band_lower[db_i]])) stop_error("radiative band must have upper-state energy above lower-state energy");
    band_separated[db_i] = (psg_level_ids[band_upper[db_i]] > 0 && psg_level_ids[band_lower[db_i]] > 0 && !(db_aul0 > 0.0 && db_aul > 1.3 * db_aul0));
    band_abundance[db_i] = species_abundance[species_index(state_species[band_lower[db_i]])];
  }
  temperature_grid = array1D(n_temperatures, 0);
  if (!data_line(db_fp, db_line, line_length)) stop_error("missing kinetic temperature grid");
  db_p = db_line;
  for (db_i = 0; db_i < n_temperatures; db_i++) {
    temperature_grid[db_i] = strtod(db_p, &db_end);
    if (db_end == db_p) stop_error("bad kinetic temperature grid");
    db_p = db_end;
    if (db_i > 0 && temperature_grid[db_i] <= temperature_grid[db_i - 1]) stop_error("kinetic temperature grid is not increasing");
  }
  reaction_ids = malloc(n_reactions * sizeof(int));
  reactant1_species = malloc(n_reactions * sizeof(int));
  reactant1_state = malloc(n_reactions * sizeof(int));
  reactant2_species = malloc(n_reactions * sizeof(int));
  reactant2_state = malloc(n_reactions * sizeof(int));
  product1_species = malloc(n_reactions * sizeof(int));
  product1_state = malloc(n_reactions * sizeof(int));
  product2_species = malloc(n_reactions * sizeof(int));
  product2_state = malloc(n_reactions * sizeof(int));
  reversible = malloc(n_reactions * sizeof(int));
  rate_table = array2D(n_reactions, n_temperatures, 0);
  if (!reaction_ids || !reactant1_species || !reactant1_state || !reactant2_species || !reactant2_state || !product1_species || !product1_state || !product2_species || !product2_state || !reversible)
  stop_error("reaction allocation failed");
  for (db_i = 0; db_i < n_reactions; db_i++) {
    int *field[] = { &reaction_ids[db_i], &reactant1_species[db_i], &reactant1_state[db_i], &reactant2_species[db_i], &reactant2_state[db_i], &product1_species[db_i], &product1_state[db_i], &product2_species[db_i], &product2_state[db_i], &reversible[db_i] };
    if (!data_line(db_fp, db_line, line_length)) stop_error("short reaction section");
    db_p = db_line;
    for (int f = 0; f < 10; f++) {
      db_value = strtol(db_p, &db_end, 10);
      if (db_end == db_p) stop_error("bad reaction integer");
      *field[f] = (int) db_value;
      db_p = db_end;
    }
    for (db_j = 0; db_j < n_temperatures; db_j++) {
      rate_table[db_i][db_j] = strtod(db_p, &db_end);
      if (db_end == db_p || (!isnan(rate_table[db_i][db_j]) && (!isfinite(rate_table[db_i][db_j]) || rate_table[db_i][db_j] < 0.0))) stop_error("bad reaction-rate row");
      db_p = db_end;
    }
    if (reversible[db_i] < -1 || reversible[db_i] > 1) stop_error("invalid REV flag");
    if (reversible[db_i] == -1 && (reactant1_state[db_i] || reactant2_state[db_i] || !product1_state[db_i] || product2_state[db_i])) stop_error("invalid fixed-abundance chemical source");
    species_index(reactant1_species[db_i]);
    species_index(reactant2_species[db_i]);
    species_index(product1_species[db_i]);
    species_index(product2_species[db_i]);
    if (reactant1_state[db_i] != 0) {
      db_sid = state_index(reactant1_state[db_i]);
      if (state_species[db_sid] != reactant1_species[db_i]) stop_error("R1 SID/SPID mismatch");
    }
    if (reactant2_state[db_i] != 0) {
      db_sid = state_index(reactant2_state[db_i]);
      if (state_species[db_sid] != reactant2_species[db_i]) stop_error("R2 SID/SPID mismatch");
    }
    if (product1_state[db_i] != 0) {
      db_sid = state_index(product1_state[db_i]);
      if (state_species[db_sid] != product1_species[db_i]) stop_error("P1 SID/SPID mismatch");
    }
    if (product2_state[db_i] != 0) {
      db_sid = state_index(product2_state[db_i]);
      if (state_species[db_sid] != product2_species[db_i]) stop_error("P2 SID/SPID mismatch");
    }
  }
  fclose(db_fp);
  db_j = 0;
  for (db_i = 0; db_i < n_bands; db_i++) if (band_separated[db_i]) db_j++;
  printf("Database    : %s | species %ld | states %ld | reactions %ld | bands %ld\n", database, n_species, n_states, n_reactions, n_bands);
  (void) db_j;

  // Read atmospheric profile
  atm_filename = atmosphere;

  atm_max_sum = 0.0;
  atm_nspec_mapped = 0;
  atm_nspec_ignored = 0;
  atm_nconsumed = 0;
  atm_inline_species_map = 0;
  atm_fp = fopen(atm_filename, "r");
  if (!atm_fp) stop_error("cannot open atmosphere");
  if (!data_line(atm_fp, atm_line, line_length)) stop_error("empty atmosphere");
  atm_nhead = sscanf(atm_line, "%ld %ld %lf %lf %lf %lf %lf %n", &n_layers, &atm_nspec_file, &airmass, &solar_distance_au, &surface_temperature, &surface_emissivity, &space_temperature, &atm_nconsumed);
  if (atm_nhead != 7 || atm_nconsumed <= 0 || n_layers <= 0 || atm_nspec_file < 0 || atm_nspec_file > 4096) stop_error("bad atmosphere header; expected NLEV NVMR AIRMASS R_AU TSURF EMISS TSPACE [SPECIES_NAMES...]");
  if (!isfinite(airmass) || !isfinite(solar_distance_au) || !isfinite(surface_temperature) || !isfinite(surface_emissivity) || !isfinite(space_temperature)) stop_error("invalid atmosphere header value");
  altitude = array1D(n_layers, 0);
  pressure = array1D(n_layers, 0);
  temperature_all = array1D(n_layers, 0);
  vmr = array2D(n_layers, n_species, 0);
  density = array2D(n_layers, n_species, 0);
  density_total = array2D(n_layers, n_species, 0);
  atm_vmr_column_to_species = malloc((size_t)(atm_nspec_file > 0 ? atm_nspec_file : 1) * sizeof(int));
  if (!atm_vmr_column_to_species) stop_error("atmosphere species-map allocation failed");
  // Legacy fallback only: without an inline name/SPID map, columns follow database order.
  // The recommended Venus format names every column in the header.
  for (atm_j = 0; atm_j < atm_nspec_file; atm_j++)
    atm_vmr_column_to_species[atm_j] = atm_j < n_species ? (int) atm_j : -1;
  atm_p = atm_line + atm_nconsumed;
  while (isspace((unsigned char) *atm_p)) atm_p++;
  if (*atm_p && *atm_p != '#') {
    // Preferred format: one molecular name for each VMR column, after the 7 header fields.
    // Also accept legacy integer SPIDs so existing atmosphere files remain readable.
    int *seen = calloc((size_t) n_species, sizeof(int));
    char **seen_labels = arrayChar2D(atm_nspec_file > 0 ? atm_nspec_file : 1, name_length, 1);
    if (!seen || !seen_labels) stop_error("atmospheric column-name allocation failed");
    for (atm_j = 0; atm_j < atm_nspec_file; atm_j++) {
      char token[name_length];
      size_t nchar;
      int index = -1;
      while (isspace((unsigned char) *atm_p)) atm_p++;
      if (!*atm_p || *atm_p == '#') stop_error("missing atmosphere column name");
      nchar = strcspn(atm_p, " \t\r\n#");
      if (nchar == 0 || nchar >= name_length) stop_error("invalid or too-long atmosphere column name");
      memcpy(token, atm_p, nchar);
      token[nchar] = '\0';
      atm_p += nchar;
      for (long prev = 0; prev < atm_j; prev++)
        if (strcmp(token, seen_labels[prev]) == 0) stop_error("duplicate atmosphere column name");
      snprintf(seen_labels[atm_j], name_length, "%s", token);
      if (isdigit((unsigned char) token[0])) {
        char *endptr;
        long id = strtol(token, &endptr, 10);
        if (*endptr || id <= 0 || id > INT_MAX) stop_error("invalid atmosphere SPID");
        index = (id <= max_spid) ? species_map[id] : -1;
      } else {
        for (long sp = 0; sp < n_species; sp++) {
          if (strcmp(token, species_names[sp]) == 0) { index = (int) sp; break; }
        }
      }
      if (index >= 0 && seen[index]) stop_error("duplicate mapped atmosphere species");
      if (index >= 0) seen[index] = 1;
      atm_vmr_column_to_species[atm_j] = index;
    }
    while (isspace((unsigned char) *atm_p)) atm_p++;
    if (*atm_p && *atm_p != '#') stop_error("unexpected atmosphere header entries after names");
    atm_inline_species_map = 1;
    free(seen);
    freeChar2D(seen_labels, atm_nspec_file > 0 ? atm_nspec_file : 1);
  }
  if (!data_line(atm_fp, atm_line, line_length)) stop_error("missing atmosphere profile");
  atm_p = atm_line;
  while (isspace((unsigned char) * atm_p)) atm_p++;
  if (strncmp(atm_p, "VMR_SPID", 8) == 0 && (atm_p[8] == '\0' || isspace((unsigned char) atm_p[8]))) {
    int *seen;
    if (atm_inline_species_map) stop_error("VMR species IDs supplied both inline and as VMR_SPID");
    seen = calloc((size_t) n_species, sizeof(int));
    if (!seen) stop_error("atmosphere species-map allocation failed");
    atm_p += 8;
    for (atm_j = 0; atm_j < atm_nspec_file; atm_j++) {
      long spid;
      int index;
      spid = strtol(atm_p, &atm_end, 10);
      if (atm_end == atm_p || spid <= 0 || spid > INT_MAX) stop_error("bad VMR_SPID entry");
      index = (spid <= max_spid) ? species_map[spid] : -1;
      if (index >= 0 && seen[index]) stop_error("duplicate SPID in VMR_SPID map");
      atm_vmr_column_to_species[atm_j] = index;
      if (index >= 0) seen[index] = 1;
      atm_p = atm_end;
    }
    free(seen);
    while (isspace((unsigned char) * atm_p)) atm_p++;
    if (*atm_p && *atm_p != '#') stop_error("extra entries in VMR_SPID map");
    if (!data_line(atm_fp, atm_line, line_length)) stop_error("missing atmosphere profile after VMR_SPID map");
  }
  for (atm_j = 0; atm_j < atm_nspec_file; atm_j++) {
    if (atm_vmr_column_to_species[atm_j] >= 0) atm_nspec_mapped++;
    else atm_nspec_ignored++;
  }
  atm_isotope_reference = malloc(n_species * sizeof(int));
  if (!atm_isotope_reference) stop_error("atmosphere isotope-reference allocation failed");
  for (atm_j = 0; atm_j < n_species; atm_j++) atm_isotope_reference[atm_j] = -1;
  for (atm_j = 0; atm_j < atm_nspec_file; atm_j++) if (atm_vmr_column_to_species[atm_j] >= 0) atm_isotope_reference[atm_vmr_column_to_species[atm_j]] = atm_vmr_column_to_species[atm_j];
  for (atm_j = 0; atm_j < n_species; atm_j++) if (atm_isotope_reference[atm_j] < 0 && molecule_ids[atm_j] > 0 && isotope_ids[atm_j] > 1) {
    for (atm_sp = 0; atm_sp < n_species; atm_sp++) if (molecule_ids[atm_sp] == molecule_ids[atm_j] && isotope_ids[atm_sp] == 1 && atm_isotope_reference[atm_sp] == atm_sp) {
      atm_isotope_reference[atm_j] = (int) atm_sp;
      break;
    }
  }
  // Chemical pumping must use supplied reactant profiles, never abundance defaults.
  for (long r = 0; r < n_reactions; r++) if (reversible[r] == -1) {
    int a = species_index(reactant1_species[r]), b = species_index(reactant2_species[r]);
    int have_a = 0, have_b = 0;
    for (atm_j = 0; atm_j < atm_nspec_file; atm_j++) {
      if (atm_vmr_column_to_species[atm_j] == a) have_a = 1;
      if (atm_vmr_column_to_species[atm_j] == b) have_b = 1;
    }
    if (!have_a || !have_b) stop_error("missing atmospheric chemical reactant profile");
  }
  for (atm_i = 0; atm_i < n_layers; atm_i++) {
    double sum = 0.0, *field[] = { &altitude[atm_i], &pressure[atm_i], &temperature_all[atm_i] };
    if (atm_i > 0 && !data_line(atm_fp, atm_line, line_length)) stop_error("short atmosphere profile");
    atm_p = atm_line;
    for (int f = 0; f < 3; f++) {
      *field[f] = strtod(atm_p, &atm_end);
      if (atm_end == atm_p) stop_error("bad atmosphere value");
      atm_p = atm_end;
    }
    for (atm_j = 0; atm_j < n_species; atm_j++) vmr[atm_i][atm_j] = species_abundance[atm_j];
    for (atm_j = 0; atm_j < atm_nspec_file; atm_j++) {
      int sp = atm_vmr_column_to_species[atm_j];
      double value = strtod(atm_p, &atm_end);
      if (atm_end == atm_p) stop_error("bad atmosphere value");
      atm_p = atm_end;
      if (!isfinite(value) || value < 0.0) stop_error("invalid atmosphere VMR");
      // Always consume and validate the column, but only store modeled species.
      if (sp >= 0) vmr[atm_i][sp] = value;
    }
    while (isspace((unsigned char) * atm_p)) atm_p++;
    if (*atm_p && *atm_p != '#') stop_error("extra VMR values in atmosphere row; update NVMR and column names");
    if (!isfinite(altitude[atm_i]) || !isfinite(pressure[atm_i]) || !isfinite(temperature_all[atm_i]) || pressure[atm_i] <= 0.0 || temperature_all[atm_i] <= 0.0) stop_error("invalid altitude, pressure or temperature");
    if (atm_i > 0 && altitude[atm_i] <= altitude[atm_i - 1]) stop_error("altitude grid is not increasing");
    for (atm_j = 0; atm_j < n_species; atm_j++) {
      atm_sp = atm_isotope_reference[atm_j];
      if (atm_sp >= 0 && atm_sp != atm_j) vmr[atm_i][atm_j] = species_abundance[atm_j] * vmr[atm_i][atm_sp] / species_abundance[atm_sp];
    }
    atm_ntotal = pressure[atm_i] / (boltzmann * temperature_all[atm_i]) * 1.0e-6;
    for (atm_j = 0; atm_j < n_species; atm_j++) {
      density_total[atm_i][atm_j] = density[atm_i][atm_j] = atm_ntotal * vmr[atm_i][atm_j];
      if (!isfinite(density[atm_i][atm_j])) stop_error("invalid species number density");
      sum += vmr[atm_i][atm_j];
    }
    if (sum > atm_max_sum) atm_max_sum = sum;
  }
  fclose(atm_fp);
  free(atm_vmr_column_to_species);
  free(atm_isotope_reference);
  printf("Atmosphere  : %s | levels %ld | z %.1f..%.1f km | airmass %g | VMR columns %ld | modeled %ld | ignored %ld | NLTE defaults %ld\n", atmosphere, n_layers, altitude[0], altitude[n_layers - 1], airmass, atm_nspec_file, atm_nspec_mapped, atm_nspec_ignored, n_species - atm_nspec_mapped);
  if (atm_max_sum > 1.0 + 1.e-8) fprintf(stderr, "WARNING | supplied/default species VMRs sum to %.6g (>1); values left unchanged\n", atm_max_sum);

  op_used_count = 0;
  op_j0 = malloc(n_layers * sizeof(int));
  op_j1 = malloc(n_layers * sizeof(int));
  op_k0 = malloc(n_layers * sizeof(int));
  op_k1 = malloc(n_layers * sizeof(int));
  op_wp = array1D(n_layers, 0);
  op_wt = array1D(n_layers, 0);
  if (!op_j0 || !op_j1 || !op_k0 || !op_k1 || !op_wp || !op_wt) stop_error("P/T interpolation allocation failed");
  if (stat(database, &op_dbs) || stat(atmosphere, &op_ats)) stop_error("missing database or atmosphere file");
  op_metadata_time = op_dbs.st_mtime > op_ats.st_mtime ? op_dbs.st_mtime : op_ats.st_mtime;
  for (op_j = 0; op_j < op_ncell; op_j++) op_used[op_j] = -1;
  for (op_lev = 0; op_lev < n_layers; op_lev++) {
    double pb = pressure[op_lev] / 1e5, tk = temperature_all[op_lev];
    int ids[4];
    if (pb >= op_gp[0]) {
      op_j0[op_lev] = op_j1[op_lev] = 0;
      op_wp[op_lev] = 0;
    } else if (pb <= op_gp[op_np - 1]) {
      op_j0[op_lev] = op_j1[op_lev] = op_np - 1;
      op_wp[op_lev] = 0;
    } else {
      for (op_j = 0; op_j < op_np - 1; op_j++) if (pb <= op_gp[op_j] && pb >= op_gp[op_j + 1]) {
        op_j0[op_lev] = op_j;
        op_j1[op_lev] = op_j + 1;
        op_wp[op_lev] = (log(pb) - log(op_gp[op_j])) / (log(op_gp[op_j + 1]) - log(op_gp[op_j]));
        break;
      }
    }
    if (tk <= op_gt[0]) {
      op_k0[op_lev] = op_k1[op_lev] = 0;
      op_wt[op_lev] = 0;
    } else if (tk >= op_gt[op_nt - 1]) {
      op_k0[op_lev] = op_k1[op_lev] = op_nt - 1;
      op_wt[op_lev] = 0;
    } else {
      for (op_j = 0; op_j < op_nt - 1; op_j++) if (tk >= op_gt[op_j] && tk <= op_gt[op_j + 1]) {
        op_k0[op_lev] = op_j;
        op_k1[op_lev] = op_j + 1;
        op_wt[op_lev] = (tk - op_gt[op_j]) / (op_gt[op_j + 1] - op_gt[op_j]);
        break;
      }
    }
    ids[0] = op_j0[op_lev] * op_nt + op_k0[op_lev];
    ids[1] = op_j0[op_lev] * op_nt + op_k1[op_lev];
    ids[2] = op_j1[op_lev] * op_nt + op_k0[op_lev];
    ids[3] = op_j1[op_lev] * op_nt + op_k1[op_lev];
    for (op_j = 0; op_j < 4; op_j++) if (op_used[ids[op_j]] < 0) op_used[ids[op_j]] = (int) op_used_count++;
  }
  printf("Interpolatio: layers %ld, source P/T cells %ld/%d, mode %s\n", n_layers, op_used_count, op_ncell, ckbands ? "correlated-k" : "LBL");
  if (ckbands) {
    DIR *ckdir = opendir(opacity_source);
    struct dirent * entry;
    int count = 0, reused = 0;
    if (!ckdir) stop_error("cannot open CKM ckbands source directory");
    if (mkdir(opacity_interpolated, 0775) && errno != EEXIST) stop_error("cannot create interpolated ckbands directory");
    while ((entry = readdir(ckdir))) {
      FILE *fr, *fw;
      int32_t hdr[6], oh[6], wh[3], ow[3], info[3];
      int mol = 0, iso_check = 0, ng, w, ib, band, selected, nwin = 0, nrec = 0, seen = 0, g;
      char tmp[2048], infile[2048], outfilepath[2048];
      double pgrid[17], tgrid[20], fl[20], temperature, low, high, *freq, *weight, *out, **grid;
      off_t winpos;
      int relevant, refresh;
      if (!ckband_selected(opacity_source, entry->d_name, ckm_suffix, &mol, &iso_check)) continue;
      if (snprintf(infile, sizeof(infile), "%s/%s", opacity_source, entry->d_name) >= (int) sizeof(infile) || snprintf(outfilepath, sizeof(outfilepath), "%s/%s", opacity_interpolated, entry->d_name) >= (int) sizeof(outfilepath)) stop_error("ckbands interpolation path too long");
      if (stat(infile, &op_srcs)) stop_error("missing CKM ckbands source");
      relevant = 0;
      for (op_j = 0; op_j < n_bands; op_j++) {
        int sp = species_index(state_species[band_upper[op_j]]);
        if (molecule_ids[sp] == mol && (iso_check == 0 || isotope_ids[sp] == iso_check)) relevant++;
      }
      if (!relevant) continue;
      count++;
      refresh = 1;
      if (!overwrite && !stat(outfilepath, &op_dsts) && op_dsts.st_mtime >= op_srcs.st_mtime && op_dsts.st_mtime >= op_metadata_time) {
        FILE *chk = fopen(outfilepath, "rb");
        if (chk) {
          int32_t hh[6];
          double p, t;
          int valid = fread(hh, 4, 6, chk) == 6 && hh[0] == n_layers && hh[1] == 0 && hh[2] > 1 && hh[3] > 0 && hh[4] > 0 && hh[5] == 6;
          for (op_lev = 0; valid && op_lev < n_layers; op_lev++) {
            if (fread(&p, 8, 1, chk) != 1 || fabs(p - pressure[op_lev]) > 1e-9 * fmax(1.0, fabs(pressure[op_lev]))) valid = 0;
          }
          for (op_lev = 0; valid && op_lev < n_layers; op_lev++) {
            if (fread(&t, 8, 1, chk) != 1 || fabs(t - temperature_all[op_lev]) > 1e-9 * fmax(1.0, fabs(temperature_all[op_lev]))) valid = 0;
          }
          if (valid) refresh = 0;
          fclose(chk);
        }
      }
      if (!refresh) {
        printf("REUSE | %s\n", outfilepath);
        reused++;
      } else {
        fr = fopen(infile, "rb");
        if (!fr) stop_error("cannot open source correlated-k table");
        if (fread(hdr, 4, 6, fr) != 6 || hdr[0] != op_np || hdr[1] != op_nt || hdr[2] < 2 || hdr[3] < 1 || hdr[4] < 1 || hdr[5] != 6 || fread(pgrid, 8, op_np, fr) != (size_t) op_np || fread(tgrid, 8, op_nt, fr) != (size_t) op_nt) stop_error("invalid CKM version-6 source header");
        for (op_j = 0; op_j < op_np; op_j++) if (!isfinite(pgrid[op_j]) || fabs(pgrid[op_j] - op_gp[op_j]) > 1e-10 * op_gp[op_j]) stop_error("CKM pressure grid differs from configured values");
        for (op_j = 0; op_j < op_nt; op_j++) if (!isfinite(tgrid[op_j]) || fabs(tgrid[op_j] - op_gt[op_j]) > 1e-10 * op_gt[op_j]) stop_error("CKM temperature grid differs from configured values");
        ng = hdr[2];
        freq = array1D(ng, 0);
        weight = array1D(ng, 0);
        out = array1D(ng, 0);
        grid = array2D(op_used_count, ng, 0);
        if (!freq || !weight || !out || !grid) stop_error("correlated-k interpolation allocation failed");
        if (snprintf(tmp, sizeof(tmp), "%s.tmp", outfilepath) >= (int) sizeof(tmp)) stop_error("ckbands output filename too long");
        fw = fopen(tmp, "wb+");
        if (!fw) stop_error("cannot create interpolated ckbands file");
        oh[0] = (int32_t) n_layers;
        oh[1] = 0;
        oh[2] = ng;
        oh[3] = 0;
        oh[4] = 0;
        oh[5] = 6;
        if (fwrite(oh, 4, 6, fw) != 6 || fwrite(pressure, 8, n_layers, fw) != (size_t) n_layers || fwrite(temperature_all, 8, n_layers, fw) != (size_t) n_layers) stop_error("cannot write interpolated ckbands header");
        for (w = 0; w < hdr[3]; w++) {
          if (fread(wh, 4, 3, fr) != 3 || wh[0] < 0 || wh[1] != ng || wh[2] < 1) stop_error("invalid CKM window header");
          for (g = 0; g < ng; g++) if (fread(&freq[g], 8, 1, fr) != 1 || fread(&weight[g], 8, 1, fr) != 1 || !(freq[g] > 0) || !(weight[g] > 0) || !isfinite(freq[g]) || !isfinite(weight[g])) stop_error("invalid CKM frequencies or weights");
          winpos = ftello(fw);
          ow[0] = wh[0];
          ow[1] = ng;
          ow[2] = 0;
          if (fwrite(ow, 4, 3, fw) != 3) stop_error("ckbands window header write failed");
          for (g = 0; g < ng; g++) if (fwrite(&freq[g], 8, 1, fw) != 1 || fwrite(&weight[g], 8, 1, fw) != 1) stop_error("ckbands quadrature write failed");
          selected = 0;
          for (ib = 0; ib < wh[2]; ib++) {
            if (fread(info, 4, 3, fr) != 3) stop_error("invalid CKM band header");
            if (iso_check && info[0] != iso_check) stop_error("CKM isotope differs from ckbands filename");
            seen++;
            band = find_ckm_band(mol, info[0], info[1], info[2]);
            if (band < 0) {
              if (fseeko(fr,(off_t) op_ncell * ng * 8, SEEK_CUR)) stop_error("cannot skip unlisted CKM band");
              continue;
            }
            for (op_j = 0; op_j < op_nt; op_j++) {
              fl[op_j] = state_degeneracy[band_lower[band]] * exp(-c2 * state_energy[band_lower[band]] / op_gt[op_j]) / qvib_full[species_index(state_species[band_lower[band]])][op_j];
              if (!(fl[op_j] > 0) || !isfinite(fl[op_j])) stop_error("invalid CKM lower-state fraction");
            }
            for (op_j = 0; op_j < op_ncell; op_j++) {
              if (op_used[op_j] < 0) {
                if (fseeko(fr,(off_t) ng * 8, SEEK_CUR)) stop_error("CKM source seek failed");
                continue;
              }
              if (fread(grid[op_used[op_j]], 8, ng, fr) != (size_t) ng) stop_error("short CKM opacity record");
              temperature = op_gt[op_j % op_nt];
              for (g = 0; g < ng; g++) {
                double stim = -expm1(-c2 * freq[g] / temperature);
                if (!(grid[op_used[op_j]][g] >= 0) || !isfinite(grid[op_used[op_j]][g]) || !(stim > 0)) stop_error("invalid CKM opacity");
                grid[op_used[op_j]][g] /= (fl[op_j % op_nt] * stim);
                if (!isfinite(grid[op_used[op_j]][g])) stop_error("nonfinite normalized CKM opacity");
              }
            }
            if (fwrite(info, 4, 3, fw) != 3) stop_error("ckbands band ID write failed");
            for (op_lev = 0; op_lev < n_layers; op_lev++) {
              int a = op_used[op_j0[op_lev] * op_nt + op_k0[op_lev]], b = op_used[op_j0[op_lev] * op_nt + op_k1[op_lev]], c = op_used[op_j1[op_lev] * op_nt + op_k0[op_lev]], d = op_used[op_j1[op_lev] * op_nt + op_k1[op_lev]];
              for (g = 0; g < ng; g++) {
                low = grid[a][g] + op_wt[op_lev] * (grid[b][g] - grid[a][g]);
                high = grid[c][g] + op_wt[op_lev] * (grid[d][g] - grid[c][g]);
                out[g] = low + op_wp[op_lev] * (high - low);
                if (out[g] < 0 || !isfinite(out[g])) stop_error("invalid ckbands interpolation");
              }
              if (fwrite(out, 8, ng, fw) != (size_t) ng) stop_error("ckbands array write failed");
            }
            selected++;
            nrec++;
          }
          if (selected) {
            off_t end = ftello(fw);
            ow[2] = selected;
            if (fseeko(fw, winpos + 8, SEEK_SET) || fwrite(ow + 2, 4, 1, fw) != 1 || fseeko(fw, end, SEEK_SET)) stop_error("ckbands window count write failed");
            nwin++;
          } else {
            if (fflush(fw) || ftruncate(fileno(fw), winpos) || fseeko(fw, winpos, SEEK_SET)) stop_error("cannot remove unused CKM window");
          }
        }
        if (seen != hdr[4] || fgetc(fr) != EOF) stop_error("CKM source band count mismatch");
        oh[3] = nwin;
        oh[4] = nrec;
        if (fseeko(fw, 12, SEEK_SET) || fwrite(oh + 3, 4, 2, fw) != 2 || fclose(fw)) stop_error("cannot finalize interpolated ckbands");
        fclose(fr);
        free2D(grid, op_used_count);
        free(freq);
        free(weight);
        free(out);
        if (!nrec) {
          unlink(tmp);
          unlink(outfilepath);
          count--;
        } else {
          if (rename(tmp, outfilepath)) stop_error("cannot install interpolated ckbands");
          printf("Interpolated: ckband | %d windows | %d band records | %s\n", nwin, nrec, outfilepath);
        }
      }
    }
    closedir(ckdir);
    ckdir = opendir(opacity_interpolated);
    if (!ckdir) stop_error("cannot audit interpolated ckbands directory");
    while ((entry = readdir(ckdir))) {
      int mol, iso, relevant = 0;
      char infile[2048], outfilepath[2048];
      if (!ckband_name(entry->d_name, ckm_suffix, &mol, &iso) && !ckband_name(entry->d_name, "", &mol, &iso)) continue;
      if (snprintf(infile, sizeof(infile), "%s/%s", opacity_source, entry->d_name) >= (int) sizeof(infile) || snprintf(outfilepath, sizeof(outfilepath), "%s/%s", opacity_interpolated, entry->d_name) >= (int) sizeof(outfilepath)) stop_error("ckbands audit path too long");
      for (op_j = 0; op_j < n_bands; op_j++) {
        int sp = species_index(state_species[band_upper[op_j]]);
        if (molecule_ids[sp] == mol && (!iso || isotope_ids[sp] == iso)) { relevant = 1; break; }
      }
      if (!relevant || access(infile, F_OK) != 0 || !ckband_selected(opacity_source, entry->d_name, ckm_suffix, &mol, &iso)) {
        if (unlink(outfilepath)) stop_error("cannot remove stale/shadowed interpolated ckbands file");
      }
    }
    closedir(ckdir);
    if (!count) stop_error("no selected NLTE radiative bands in source ckbands files");
    printf("ckbands     : %d molecular files | %d reused | %d updated\n", count, reused, count - reused);
  } else {
    DIR *dir = opendir(opacity_source);
    struct dirent * entry;
    char infile[2048], outfilepath[2048], tmp[2048];
    int count = 0, reused = 0;
    if (!dir) stop_error("cannot open source LBL opacity directory");
    if (mkdir(opacity_interpolated, 0775) && errno != EEXIST) stop_error("cannot create interpolated LBL directory");
    while ((entry = readdir(dir))) {
      int mol, iso, up, lo, iter, band;
      long npts, idx;
      struct stat ins, outs;
      FILE *fr, *fw;
      double *freq, *out, **grid, fl[20];
      if (!parse_ckm_band_filename(entry->d_name, &mol, &iso, &up, &lo, &iter)) continue;
      band = find_ckm_band(mol, iso, up, lo);
      if (band < 0) continue;
      if (snprintf(infile, sizeof(infile), "%s/%s", opacity_source, entry->d_name) >= (int) sizeof(infile) || snprintf(outfilepath, sizeof(outfilepath), "%s/%s", opacity_interpolated, entry->d_name) >= (int) sizeof(outfilepath)) stop_error("LBL filename too long");
      if (stat(infile, &ins)) stop_error("cannot stat source LBL file");
      if (ins.st_size == 0) {
        if (!overwrite && !stat(outfilepath, &outs) && outs.st_size == 0 && outs.st_mtime >= ins.st_mtime && outs.st_mtime >= op_metadata_time) {
          reused++;
          count++;
          continue;
        }
        fw = fopen(outfilepath, "wb");
        if (!fw || fclose(fw)) stop_error("cannot preserve empty LBL file");
        count++;
        continue;
      }
      if (ins.st_size %(8LL * (1 + op_ncell))) stop_error("invalid source LBL opacity size");
      npts = (long)(ins.st_size / (8LL * (1 + op_ncell)));
      if (npts < 2) stop_error("invalid source LBL frequency count");
      if (!overwrite && !stat(outfilepath, &outs) && outs.st_size == (off_t)(8LL * (1 + n_layers) * npts) && outs.st_mtime >= ins.st_mtime && outs.st_mtime >= op_metadata_time) {
        reused++;
        count++;
        continue;
      }
      fr = fopen(infile, "rb");
      if (!fr) stop_error("cannot open source LBL file");
      if (snprintf(tmp, sizeof(tmp), "%s.tmp", outfilepath) >= (int) sizeof(tmp)) stop_error("LBL temp filename too long");
      fw = fopen(tmp, "wb");
      if (!fw) stop_error("cannot create interpolated LBL file");
      freq = array1D(npts, 0);
      out = array1D(npts, 0);
      grid = array2D(op_used_count, npts, 0);
      if (!freq || !out || !grid) stop_error("LBL interpolation memory allocation failed");
      if (fread(freq, 8, npts, fr) != (size_t) npts) stop_error("short source LBL frequency table");
      for (op_l = 0; op_l < npts; op_l++) if (!(freq[op_l] > 0) || !isfinite(freq[op_l]) || (op_l && !(freq[op_l] > freq[op_l - 1]))) stop_error("invalid source LBL frequency order");
      if (fwrite(freq, 8, npts, fw) != (size_t) npts) stop_error("LBL frequency write failed");
      for (op_j = 0; op_j < op_nt; op_j++) {
        fl[op_j] = state_degeneracy[band_lower[band]] * exp(-c2 * state_energy[band_lower[band]] / op_gt[op_j]) / qvib_full[species_index(state_species[band_lower[band]])][op_j];
        if (!(fl[op_j] > 0) || !isfinite(fl[op_j])) stop_error("invalid LBL lower-state fraction");
      }
      for (idx = 0; idx < op_ncell; idx++) {
        if (op_used[idx] < 0) continue;
        if (fseeko(fr,(off_t)(1 + idx) * npts * 8, SEEK_SET) || fread(grid[op_used[idx]], 8, npts, fr) != (size_t) npts) stop_error("cannot read LBL source P/T array");
        for (op_l = 0; op_l < npts; op_l++) {
          double stim = -expm1(-c2 * freq[op_l] / op_gt[idx % op_nt]);
          if (!(grid[op_used[idx]][op_l] >= 0) || !isfinite(grid[op_used[idx]][op_l]) || !(stim > 0)) stop_error("invalid source LBL opacity");
          grid[op_used[idx]][op_l] /= (fl[idx % op_nt] * stim);
          if (!isfinite(grid[op_used[idx]][op_l])) stop_error("nonfinite normalized LBL opacity");
        }
      }
      for (op_lev = 0; op_lev < n_layers; op_lev++) {
        int a = op_used[op_j0[op_lev] * op_nt + op_k0[op_lev]], b = op_used[op_j0[op_lev] * op_nt + op_k1[op_lev]], c = op_used[op_j1[op_lev] * op_nt + op_k0[op_lev]], d = op_used[op_j1[op_lev] * op_nt + op_k1[op_lev]];
        for (op_l = 0; op_l < npts; op_l++) {
          double low = grid[a][op_l] + op_wt[op_lev] * (grid[b][op_l] - grid[a][op_l]);
          double high = grid[c][op_l] + op_wt[op_lev] * (grid[d][op_l] - grid[c][op_l]);
          out[op_l] = low + op_wp[op_lev] * (high - low);
          if (out[op_l] < 0 && out[op_l] > -1e-100) out[op_l] = 0;
          if (!(out[op_l] >= 0) || !isfinite(out[op_l])) stop_error("invalid interpolated LBL opacity");
        }
        if (fwrite(out, 8, npts, fw) != (size_t) npts) stop_error("LBL output write failed");
      }
      if (fclose(fr) || fclose(fw) || rename(tmp, outfilepath)) stop_error("cannot finish interpolated LBL file");
      free2D(grid, op_used_count);
      free(freq);
      free(out);
      count++;
    }
    closedir(dir);
    if (!count) stop_error("no matching CKM LBL files found");
    dir = opendir(opacity_interpolated);
    if (!dir) stop_error("cannot audit interpolated LBL directory");
    while ((entry = readdir(dir))) {
      int mol, iso, up, lo, iter;
      if (!parse_ckm_band_filename(entry->d_name, &mol, &iso, &up, &lo, &iter) || find_ckm_band(mol, iso, up, lo) < 0) continue;
      if (snprintf(infile, sizeof(infile), "%s/%s", opacity_source, entry->d_name) >= (int) sizeof(infile) || snprintf(outfilepath, sizeof(outfilepath), "%s/%s", opacity_interpolated, entry->d_name) >= (int) sizeof(outfilepath)) stop_error("LBL orphan audit path too long");
      if (access(infile, F_OK) != 0 && unlink(outfilepath)) stop_error("cannot remove orphaned interpolated LBL file");
    }
    closedir(dir);
    printf("LBL opacities | %d matching files | %d reused | %d updated\n", count, reused, count - reused);
  }
  free(op_j0);
  free(op_j1);
  free(op_wp);
  free2D(qvib_full, n_species);

  population_all = array2D(n_layers, n_states, 1);
  lte_population = array2D(n_layers, n_states, 1);
  lte_partition = array1D(n_species, 1);
  for (lte_i = 0; lte_i < n_layers; lte_i++) {
    for (lte_sp = 0; lte_sp < n_species; lte_sp++) lte_partition[lte_sp] = 0.0;
    for (lte_s = 0; lte_s < n_states; lte_s++) {
      lte_sp = species_index(state_species[lte_s]);
      lte_weight = state_degeneracy[lte_s] * exp(-c2 * state_energy[lte_s] / temperature_all[lte_i]);
      lte_population[lte_i][lte_s] = lte_weight;
      lte_partition[lte_sp] += lte_weight;
    }
    for (lte_sp = 0; lte_sp < n_species; lte_sp++) if (lte_partition[lte_sp] > 0.0) {
      qmodel = lte_partition[lte_sp];
      qmissing = qvib_missing[lte_sp][op_k0[lte_i]] + op_wt[lte_i] * (qvib_missing[lte_sp][op_k1[lte_i]] - qvib_missing[lte_sp][op_k0[lte_i]]);
      density[lte_i][lte_sp] = density_total[lte_i][lte_sp] * qmodel / (qmodel + qmissing);
    }
    for (lte_s = 0; lte_s < n_states; lte_s++) {
      lte_sp = species_index(state_species[lte_s]);
      if (lte_partition[lte_sp] <= 0.0) stop_error("zero LTE partition");
      lte_population[lte_i][lte_s] = density[lte_i][lte_sp] * lte_population[lte_i][lte_s] / lte_partition[lte_sp];
      population_all[lte_i][lte_s] = lte_population[lte_i][lte_s];
    }
  }
  free(lte_partition);
  free(op_k0);
  free(op_k1);
  free(op_wt);
  free2D(qvib_missing, n_species);

  rate_clamped_low = 0;
  rate_clamped_high = 0;
  rate_partial_rows = 0;
  rate_zero_rows = 0;

  rates_forward = array2D(n_layers, n_reactions, 0);
  rates_reverse = array2D(n_layers, n_reactions, 0);
  for (rate_r = 0; rate_r < n_reactions; rate_r++) {
    long first = -1, last = -1;
    int has_zero = 0;
    for (rate_j = 0; rate_j < n_temperatures; rate_j++) {
      if (rate_table[rate_r][rate_j] == 0.0) has_zero = 1;
      if (isfinite(rate_table[rate_r][rate_j]) && rate_table[rate_r][rate_j] >= 0.0) {
        if (first < 0) first = rate_j;
        last = rate_j;
      }
    }
    if (first < 0) stop_error("collision reaction has no valid tabulated rate");
    if (first > 0 || last < n_temperatures - 1) rate_partial_rows++;
    if (has_zero) rate_zero_rows++;
    for (rate_i = 0; rate_i < n_layers; rate_i++) {
      if (temperature_all[rate_i] < temperature_grid[first]) rate_clamped_low++;
      if (temperature_all[rate_i] > temperature_grid[last]) rate_clamped_high++;
    }
  }
  printf("Collision   : %ld reactions at %ld layers | " "zero-branch tables %ld | partial tables %ld | " "nearest-node clamps low %ld high %ld\n", n_reactions, n_layers, rate_zero_rows, rate_partial_rows, rate_clamped_low, rate_clamped_high);
  for (rate_i = 0; rate_i < n_layers; rate_i++) {
    for (rate_r = 0; rate_r < n_reactions; rate_r++) {
      rate_lower = -1;
      rate_upper = -1;
      if (!isfinite(temperature_all[rate_i]) || !(temperature_all[rate_i] > 0.0)) stop_error("invalid atmospheric temperature for collision interpolation");
      for (rate_j = 0; rate_j < n_temperatures; rate_j++) {
        if (isnan(rate_table[rate_r][rate_j])) continue;
        if (temperature_grid[rate_j] <= temperature_all[rate_i]) rate_lower = rate_j;
        if (temperature_grid[rate_j] >= temperature_all[rate_i] && rate_upper < 0) rate_upper = rate_j;
      }
      if (rate_lower < 0 && rate_upper < 0) stop_error("collision reaction has no valid tabulated coefficient");
      if (rate_lower < 0) rate_kf = rate_table[rate_r][rate_upper];
      else if (rate_upper < 0) rate_kf = rate_table[rate_r][rate_lower];
      else if (rate_lower == rate_upper) rate_kf = rate_table[rate_r][rate_lower];
      else if (rate_upper - rate_lower > 1) rate_kf = (temperature_all[rate_i] - temperature_grid[rate_lower] <= temperature_grid[rate_upper] - temperature_all[rate_i]) ? rate_table[rate_r][rate_lower] : rate_table[rate_r][rate_upper];
      else {
        rate_k0 = rate_table[rate_r][rate_lower];
        rate_k1 = rate_table[rate_r][rate_upper];
        rate_fraction = (temperature_all[rate_i] - temperature_grid[rate_lower]) / (temperature_grid[rate_upper] - temperature_grid[rate_lower]);
        rate_kf = (rate_k0 == 0.0 || rate_k1 == 0.0) ? rate_k0 + rate_fraction * (rate_k1 - rate_k0) : exp(log(rate_k0) + rate_fraction * (log(rate_k1) - log(rate_k0)));
      }
      if (!isfinite(rate_kf) || rate_kf < 0.0) stop_error("collision interpolation returned an invalid coefficient");
      rates_forward[rate_i][rate_r] = rate_kf;
      rates_reverse[rate_i][rate_r] = 0.0;
      if (reversible[rate_r] <= 0) continue;
      rate_r1 = (reactant1_state[rate_r] ? lte_population[rate_i][state_index(reactant1_state[rate_r])] : density_total[rate_i][species_index(reactant1_species[rate_r])]);
      rate_r2 = (reactant2_state[rate_r] ? lte_population[rate_i][state_index(reactant2_state[rate_r])] : density_total[rate_i][species_index(reactant2_species[rate_r])]);
      rate_p1 = (product1_state[rate_r] ? lte_population[rate_i][state_index(product1_state[rate_r])] : density_total[rate_i][species_index(product1_species[rate_r])]);
      rate_p2 = (product2_state[rate_r] ? lte_population[rate_i][state_index(product2_state[rate_r])] : density_total[rate_i][species_index(product2_species[rate_r])]);
      if (rate_p1 > 0.0 && rate_p2 > 0.0) rates_reverse[rate_i][rate_r] = rate_kf * rate_r1 * rate_r2 / (rate_p1 * rate_p2);
      else {
        double er = 0.0, ep = 0.0, lr = 0.0, lp = 0.0;
        int sid;
        sid = reactant1_state[rate_r];
        if (sid) {
          int st = state_index(sid);
          er += state_energy[st];
          lr += log(state_degeneracy[st]);
        }
        sid = reactant2_state[rate_r];
        if (sid) {
          int st = state_index(sid);
          er += state_energy[st];
          lr += log(state_degeneracy[st]);
        }
        sid = product1_state[rate_r];
        if (sid) {
          int st = state_index(sid);
          ep += state_energy[st];
          lp += log(state_degeneracy[st]);
        }
        sid = product2_state[rate_r];
        if (sid) {
          int st = state_index(sid);
          ep += state_energy[st];
          lp += log(state_degeneracy[st]);
        }
        rates_reverse[rate_i][rate_r] = rate_kf * exp(lr - lp - c2 * (er - ep) / temperature_all[rate_i]);
      }
      if (!isfinite(rates_reverse[rate_i][rate_r]) || rates_reverse[rate_i][rate_r] < 0.0) stop_error("invalid reverse coefficient from detailed balance");
    }
  }

  ground_state = malloc(n_species * sizeof(int));
  if (!ground_state) stop_error("ground-state allocation failed");
  for (ground_sp = 0; ground_sp < n_species; ground_sp++) {
    ground_state[ground_sp] = -1;
    ground_emin = 1.0e300;
    for (ground_s = 0; ground_s < n_states; ground_s++) {
      if (species_index(state_species[ground_s]) != (int) ground_sp) continue;
      if (state_energy[ground_s] < ground_emin) {
        ground_emin = state_energy[ground_s];
        ground_state[ground_sp] = (int) ground_s;
      }
    }
  }

  cell_thickness = array1D(n_layers, 0);
  if (n_layers < 2) stop_error("need at least two atmospheric levels");
  for (height_i = 0; height_i < n_layers; height_i++) {
    height_zlo = (height_i == 0) ? altitude[0] : 0.5 * (altitude[height_i - 1] + altitude[height_i]);
    height_zhi = (height_i == n_layers - 1) ? altitude[height_i] + 0.5 * (altitude[height_i] - altitude[height_i - 1])
    : 0.5 * (altitude[height_i] + altitude[height_i + 1]);
    cell_thickness[height_i] = (height_zhi - height_zlo) * 1000.0;
    if (cell_thickness[height_i] <= 0.0) stop_error("non-positive vertical cell thickness");
  }

  // collision_lte_test

  lt_residual = array1D(n_states, 1);
  lt_scale = array1D(n_states, 1);
  lt_maxratio = 0.0;
  for (lt_i = 0; lt_i < n_layers; lt_i++) {
    for (lt_s = 0; lt_s < n_states; lt_s++) {
      lt_residual[lt_s] = 0.0;
      lt_scale[lt_s] = 0.0;
    }
    for (lt_r = 0; lt_r < n_reactions; lt_r++) {
      if (reversible[lt_r] == -1 || !isfinite(rates_forward[lt_i][lt_r]) || rates_forward[lt_i][lt_r] <= 0.0) continue;
      lt_r1 = (reactant1_state[lt_r] ? lte_population[lt_i][state_index(reactant1_state[lt_r])] : density_total[lt_i][species_index(reactant1_species[lt_r])]);
      lt_r2 = (reactant2_state[lt_r] ? lte_population[lt_i][state_index(reactant2_state[lt_r])] : density_total[lt_i][species_index(reactant2_species[lt_r])]);
      lt_p1 = (product1_state[lt_r] ? lte_population[lt_i][state_index(product1_state[lt_r])] : density_total[lt_i][species_index(product1_species[lt_r])]);
      lt_p2 = (product2_state[lt_r] ? lte_population[lt_i][state_index(product2_state[lt_r])] : density_total[lt_i][species_index(product2_species[lt_r])]);
      lt_rf = rates_forward[lt_i][lt_r] * lt_r1 * lt_r2;
      lt_rr = rates_reverse[lt_i][lt_r] * lt_p1 * lt_p2;
      lt_q = lt_rf - lt_rr;
      lt_sids[0] = reactant1_state[lt_r];
      lt_sids[1] = reactant2_state[lt_r];
      lt_sids[2] = product1_state[lt_r];
      lt_sids[3] = product2_state[lt_r];
      for (lt_qidx = 0; lt_qidx < 4; lt_qidx++) if (lt_sids[lt_qidx]) {
        lt_idx = state_index(lt_sids[lt_qidx]);
        lt_residual[lt_idx] += (lt_qidx < 2 ? -lt_q : lt_q);
        lt_scale[lt_idx] += lt_rf + lt_rr;
      }
    }
    for (lt_s = 0; lt_s < n_states; lt_s++) {
      if (lt_scale[lt_s] > 0.0) lt_ratio = fabs(lt_residual[lt_s]) / lt_scale[lt_s];
      else
      lt_ratio = fabs(lt_residual[lt_s]);
      if (lt_ratio > lt_maxratio) lt_maxratio = lt_ratio;
    }
  }
  free(lt_residual);
  free(lt_scale);
  residual = lt_maxratio;
  printf("LTE balance : %.3e\n", residual);
  if (stat(opacity_interpolated, &audit_st) || !S_ISDIR(audit_st.st_mode)) stop_error("interpolated opacity path must be a directory");
  if (ckbands_mode) {
    // Register correlated-k bands
    const char *dirname = opacity_interpolated, *suffix = ckm_suffix;

    DIR *dir = opendir(dirname);
    struct dirent * ent;
    char path[4096];
    int mol, iso, nfiles = 0;
    long capacity = 0;
    if (!dir) stop_error("cannot open interpolated ckbands directory");
    while ((ent = readdir(dir))) {
      FILE *fp;
      int32_t hdr[6];
      if (!ckband_selected(dirname, ent->d_name, suffix, &mol, &iso)) continue;
      if (snprintf(path, sizeof(path), "%s/%s", dirname, ent->d_name) >= (int) sizeof(path)) stop_error("ckbands path too long");
      fp = fopen(path, "rb");
      if (!fp) stop_error("cannot open interpolated ckbands header");
      if (fread(hdr, 4, 6, fp) != 6 || hdr[0] != n_layers || hdr[1] != 0 || hdr[4] < 1 || hdr[5] != 6) stop_error("incompatible interpolated ckbands header");
      fclose(fp);
      capacity += hdr[4];
      nfiles++;
    }
    if (!nfiles || !capacity) stop_error("no interpolated ckbands files for selected CKM regime or unsuffixed fallback");
    band_windows = calloc((size_t) n_bands, sizeof(int));
    band_active = calloc((size_t) n_bands, sizeof(int));
    if (!band_windows || !band_active) stop_error("ckbands band counts allocation failed");
    allocate_band_file_arrays(capacity);
    rewinddir(dir);
    while ((ent = readdir(dir))) {
      if (!ckband_selected(dirname, ent->d_name, suffix, &mol, &iso)) continue;
      if (snprintf(path, sizeof(path), "%s/%s", dirname, ent->d_name) >= (int) sizeof(path)) stop_error("ckbands path too long");
      ck_filename = path;
      ck_mol = mol;
      ck_iso_check = iso;

      records = 0;
        lastwin = -1;
      if (stat(ck_filename, &ckload_st) || !S_ISREG(ckload_st.st_mode)) stop_error("missing interpolated ckbands file");
      file_end = ckload_st.st_size;
      ckload_fp = fopen(ck_filename, "rb");
      if (!ckload_fp) stop_error("cannot open interpolated ckbands file");
      if (fread(ckload_hdr, 4, 6, ckload_fp) != 6 || ckload_hdr[0] != n_layers || ckload_hdr[1] != 0 || ckload_hdr[2] < 2 || ckload_hdr[2] > 1000000 || ckload_hdr[3] < 1 || ckload_hdr[4] < 1 || ckload_hdr[5] != 6) stop_error("invalid interpolated ckbands header");
      pv = array1D(n_layers, 0);
      tv = array1D(n_layers, 0);
      if (fread(pv, 8, n_layers, ckload_fp) != (size_t) n_layers || fread(tv, 8, n_layers, ckload_fp) != (size_t) n_layers) stop_error("cannot read interpolated ckbands P/T");
      for (l = 0; l < n_layers; l++) if (!isfinite(pv[l]) || !isfinite(tv[l]) || fabs(pv[l] - pressure[l]) > 1e-9 * fmax(1.0, fabs(pressure[l])) || fabs(tv[l] - temperature_all[l]) > 1e-9 * fmax(1.0, fabs(temperature_all[l]))) stop_error("interpolated ckbands P/T differs from atmosphere");
      free(pv);
      free(tv);
      base = ckbands_size;
      if (file_end <= 0 || (uintmax_t) file_end > SIZE_MAX - base) stop_error("ckbands file too large for memory");
      ckbands_size = base + (size_t) file_end;
      ckbands_data = realloc(ckbands_data, ckbands_size);
      if (!ckbands_data) stop_error("ckbands memory allocation failed");
      for (ckload_w = 0; ckload_w < ckload_hdr[3]; ckload_w++) {
        if (fread(ckload_wh, 4, 3, ckload_fp) != 3 || ckload_wh[0] <= lastwin || ckload_wh[1] != ckload_hdr[2] || ckload_wh[2] < 1) stop_error("invalid ckbands window header");
        lastwin = ckload_wh[0];
        frequency_offset = ftello(ckload_fp);
        if (frequency_offset < 0 || frequency_offset + (off_t) 16 * ckload_hdr[2] > file_end) stop_error("ckbands frequencies exceed file size");
        for (ckload_g = 0; ckload_g < ckload_hdr[2]; ckload_g++) if (fread(&ckload_wn, 8, 1, ckload_fp) != 1 || fread(&ckload_weight, 8, 1, ckload_fp) != 1 || !isfinite(ckload_wn) || !(ckload_wn > 0) || !isfinite(ckload_weight) || !(ckload_weight > 0)) stop_error("invalid ckbands frequency/weight");
        for (ckload_ib = 0; ckload_ib < ckload_wh[2]; ckload_ib++) {
          if (fread(ckload_info, 4, 3, ckload_fp) != 3) stop_error("short ckbands state IDs");
          if (ck_iso_check > 0 && ckload_info[0] != ck_iso_check) stop_error("ckbands isotope ID contradicts its filename");
          records++;
          opacity_offset = ftello(ckload_fp);
          if (opacity_offset < 0 || (off_t) n_layers > LLONG_MAX / ((off_t) ckload_hdr[2] * 8)) stop_error("ckbands payload overflow");
          next = opacity_offset + (off_t) n_layers * ckload_hdr[2] * 8;
          if (next > file_end || next < opacity_offset) stop_error("ckbands payload exceeds file size");
          ckload_band = find_ckm_band(ck_mol, ckload_info[0], ckload_info[1], ckload_info[2]);
          if (ckload_band >= 0) {
            if (n_files >= files_allocated) stop_error("ckbands band allocation insufficient");
            for (ckload_b = 0; ckload_b < n_files; ckload_b++) if (file_band[ckload_b] == ckload_band && file_iteration[ckload_b] == ckload_wh[0]) stop_error("duplicate molecule/isotope/band/window across ckbands files");
            file_band[n_files] = ckload_band;
            file_molecule[n_files] = ck_mol;
            file_isotope[n_files] = ckload_info[0];
            file_iteration[n_files] = ckload_wh[0];
            file_points[n_files] = ckload_hdr[2];
            file_fields[n_files] = 1;
            file_data_offset[n_files] = (off_t) base + opacity_offset;
            file_freq_offset[n_files] = (off_t) base + frequency_offset;
            if (snprintf(file_names[n_files], 4096, "%s", ck_filename) >= 4096) stop_error("ckbands filename too long");
            band_windows[ckload_band]++;
            band_active[ckload_band]++;
            n_files++;
          }
          if (fseeko(ckload_fp, next, SEEK_SET)) stop_error("ckbands next-record seek failed");
        }
      }
      if (records != ckload_hdr[4] || ftello(ckload_fp) != file_end) stop_error("ckbands record count or EOF mismatch");
      if (fseeko(ckload_fp, 0, SEEK_SET) || fread(ckbands_data + base, 1,(size_t) file_end, ckload_fp) != (size_t) file_end) stop_error("cannot preload ckbands container");
      fclose(ckload_fp);
      printf("ckbands     : %s | %d windows | %d records\n", ck_filename, ckload_hdr[3], records);

    }
    closedir(dir);
    if (!n_files) stop_error("no ckbands records match NLTE radiative bands");
    sort_band_files();
    printf("ckbands     : %d molecular containers | %ld mapped bands | %.3f MiB in memory\n", nfiles, n_files,(double) ckbands_size / (1024.0 * 1024.0));

  } else {
    // Register LBL bands
    const char *dirname = opacity_interpolated;

    DIR *dir;
    struct dirent * entry;
    char fullpath[4096];
    long ncandidate = 0, npts;
    int mol, iso, up, lo, iter, band, storage_fields;
    band_windows = calloc(n_bands, sizeof(int));
    band_active = calloc(n_bands, sizeof(int));
    if (!band_windows || !band_active) stop_error("band-window count allocation failed");
    dir = opendir(dirname);
    if (!dir) stop_error("cannot open interpolated LBL directory");
    while ((entry = readdir(dir)) != NULL) {
      if (!parse_ckm_band_filename(entry->d_name, &mol, &iso, &up, &lo, &iter)) continue;
      band = find_ckm_band(mol, iso, up, lo);
      if (band < 0) continue;
      band_windows[band]++;
      ncandidate++;
    }
    if (ncandidate > 0) allocate_band_file_arrays(ncandidate);
    rewinddir(dir);
    n_files = 0;
    while ((entry = readdir(dir)) != NULL) {
      if (!parse_ckm_band_filename(entry->d_name, &mol, &iso, &up, &lo, &iter)) continue;
      band = find_ckm_band(mol, iso, up, lo);
      if (band < 0) continue;
      if (snprintf(fullpath, sizeof(fullpath), "%s/%s", dirname, entry->d_name) >= (int) sizeof(fullpath)) stop_error("band opacity path is too long");
      if (stat(fullpath, &op_size_stat) != 0) stop_error("cannot stat LBL opacity file");
      storage_fields = 1;
      if (op_size_stat.st_size == 0) npts = 0;
      else {
        op_size_divisor = 8LL * (1LL + n_layers);
        if (op_size_stat.st_size % op_size_divisor) stop_error("LBL opacity file size incompatible with atmosphere layers");
        op_size_npts = op_size_stat.st_size / op_size_divisor;
        if (op_size_npts < 2 || op_size_npts > LONG_MAX) stop_error("invalid LBL frequency count");
        npts = (long) op_size_npts;
      }
      if (npts == 0) continue;
      band_active[band]++;
      bf_k = n_files;
      bf_dirname = dirname;
      bf_fname = entry->d_name;
      bf_band = band;
      bf_iter = iter;
      bf_npts = npts;
      bf_storage_fields = storage_fields;

      if (bf_k < 0 || bf_k >= files_allocated) stop_error("band-file storage exceeded allocation");
      bf_sp = species_index(state_species[band_upper[bf_band]]);
      file_band[bf_k] = bf_band;
      file_molecule[bf_k] = molecule_ids[bf_sp];
      file_isotope[bf_k] = isotope_ids[bf_sp];
      file_iteration[bf_k] = bf_iter;
      file_points[bf_k] = bf_npts;
      file_fields[bf_k] = bf_storage_fields;
      n = snprintf(file_names[bf_k], 4096, "%s/%s", bf_dirname, bf_fname);
      if (n < 0 || n >= 4096) stop_error("band opacity path is too long");

      n_files++;
    }
    closedir(dir);
    sort_band_files();
    printf("Band files  : %ld\n", n_files);

  }

  // Validate opacity band mapping

  mapping_active = 0;
  mapping_missing = 0;
  for (mapping_b = 0; mapping_b < n_bands; mapping_b++) {
    if (band_active[mapping_b] > 0) mapping_active++;
    else mapping_missing++;
  }
  printf("Bands       : %d CKM-resolved | %d automatic passive | total %ld\n", mapping_active, mapping_missing, n_bands);
  if (mapping_missing) {
    printf("Passive     : %d database radiative bands do not use CKM opacity; using Einstein-A + background radiation\n", mapping_missing);
    for (long sp = 0; sp < n_species; sp++) {
      long nrad = 0, nmapped = 0;
      for (long b = 0; b < n_bands; b++) {
        if (state_species[band_upper[b]] == species_ids[sp]) {
          nrad++;
          if (band_active[b]) nmapped++;
        }
      }
      if (nrad && !nmapped)
        fprintf(stderr, "Passive warn: %s MOL=%d ISO=%d: all %ld radiative bands do not use CKM opacity; check intended coverage\n", species_names[sp], molecule_ids[sp], isotope_ids[sp], nrad);
    }
  }
  if (mapping_active == 0) stop_error("no active radiative-band opacity is available");

  prior_apriori_input = apriori_source;
  apriori_source = NULL;
  if (prior_apriori_input) {
    // Optional a priori state populations
    const char *filename = prior_apriori_input;

    FILE *fp = fopen(filename, "r");
    char line[line_length], *token, *save;
    int *popcol, *tvcol, *meta_seen;
    double *values, *inputpop;
    int ncols = 0, col, havepop = 1, havetv = 1, saw_header = 0, saw_airmass = 0, saw_metadata = 0;
    long lineno = 0, lev = 0, s, sp;
    double source_airmass = 0.0;
    size_t capacity = (size_t)(3 + 2 * n_states + 32);
    if (!fp) {
      fprintf(stderr, "APRIORI ERROR | cannot open '%s': %s\n", filename, strerror(errno));
      stop_error("cannot open a-priori Tvib file");
    }
    popcol = malloc((size_t) n_states * sizeof(int));
    tvcol = malloc((size_t) n_states * sizeof(int));
    meta_seen = calloc((size_t) n_states, sizeof(int));
    values = array1D(capacity, 0);
    inputpop = array1D(n_states, 0);
    if (!popcol || !tvcol || !meta_seen || !values || !inputpop) stop_error("a-priori profile parser allocation failed");
    for (s = 0; s < n_states; s++) {
      popcol[s] = -1;
      tvcol[s] = -1;
    }
    while (fgets(line, sizeof(line), fp)) {
      char *p = line;
      lineno++;
      if (strlen(line) == sizeof(line) - 1 && !strchr(line, '\n')) apriori_error(filename, lineno, "profile line exceeds LINE_LENGTH");
      while (isspace((unsigned char) * p)) p++;
      if (*p == '\0') continue;
      if (*p == '#') {
        double av;
        int sid, spid, vid, psgvid, ground_sid;
        char name[name_length];
        double energy, g;
        if (sscanf(p, "# AIRMASS=%lf", &av) == 1) {
          if (!isfinite(av)) apriori_error(filename, lineno, "nonfinite AIRMASS metadata");
          source_airmass = av;
          saw_airmass = 1;
        }
        if (sscanf(p, "# SID=%d SPID=%d NAME=%31s VID=%d PSGVID=%d E_cm-1=%lf g=%lf GROUND_SID=%d", &sid, &spid, name, &vid, &psgvid, &energy, &g, &ground_sid) == 8) {
          int st, group;
          saw_metadata = 1;
          if (sid <= 0 || sid > max_sid || state_map[sid] < 0) apriori_error(filename, lineno, "state SID not found in the current database");
          st = state_map[sid];
          group = species_index(state_species[st]);
          if (meta_seen[st]++|| spid != state_species[st] || vid != vibrational_ids[st] || psgvid != psg_level_ids[st] || strcmp(name, species_names[group]) != 0 || !(isfinite(energy) && isfinite(state_energy[st]) && fabs((energy) - (state_energy[st])) <= (1e-5) + (1e-9) * fmax(fabs(energy), fabs(state_energy[st]))) || !(isfinite(g) && isfinite(state_degeneracy[st]) && fabs((g) - (state_degeneracy[st])) <= (1e-5) + (1e-9) * fmax(fabs(g), fabs(state_degeneracy[st]))) || ground_sid != state_ids[ground_state[group]])
          apriori_error(filename, lineno, "state metadata mismatch; wrong NLTE database or state definition");
        }
        if (strncmp(p, "# z_km", 6) == 0) {
          if (saw_header || lev) apriori_error(filename, lineno, "duplicate or misplaced column header");
          p++;
          ncols = 0;
          save = NULL;
          for (token = strtok_r(p, " \t\r\n", &save); token; token = strtok_r(NULL, " \t\r\n", &save)) {
            int id, index;
            char extra;
            if ((size_t) ncols >= capacity) apriori_error(filename, lineno, "too many columns");
            if (ncols == 0 && strcmp(token, "z_km") != 0) apriori_error(filename, lineno, "missing z_km header");
            if (ncols == 1 && strcmp(token, "P_Pa") != 0) apriori_error(filename, lineno, "missing P_Pa header");
            if (ncols == 2 && strcmp(token, "Tkin_K") != 0) apriori_error(filename, lineno, "missing Tkin_K header");
            if (sscanf(token, "POP_SID%d%c", &id, &extra) == 1) {
              if (id <= 0 || id > max_sid || state_map[id] < 0) apriori_error(filename, lineno, "unknown POP SID column");
              index = state_map[id];
              if (popcol[index] >= 0) apriori_error(filename, lineno, "duplicate POP SID column");
              popcol[index] = ncols;
            } else if (sscanf(token, "Tvib_SID%d_K%c", &id, &extra) == 1) {
              if (id <= 0 || id > max_sid || state_map[id] < 0) apriori_error(filename, lineno, "unknown Tvib SID column");
              index = state_map[id];
              if (tvcol[index] >= 0) apriori_error(filename, lineno, "duplicate Tvib SID column");
              tvcol[index] = ncols;
            } else if (ncols >= 3) apriori_error(filename, lineno, "unrecognized profile column");
            ncols++;
          }
          saw_header = 1;
          if (ncols < 4) apriori_error(filename, lineno, "no state columns");
          for (s = 0; s < n_states; s++) {
            int group = species_index(state_species[s]);
            if (popcol[s] < 0) havepop = 0;
            if (s != ground_state[group] && tvcol[s] < 0) havetv = 0;
          }
          if (!havepop && !havetv) apriori_error(filename, lineno, "require POP_SID for every state, or Tvib_SID for every excited state");
        }
        continue;
      }
      if (!saw_header) apriori_error(filename, lineno, "numeric data before # z_km header");
      if (lev >= n_layers) apriori_error(filename, lineno, "more profile layers than current atmosphere");
      col = 0;
      save = NULL;
      for (token = strtok_r(p, " \t\r\n", &save); token; token = strtok_r(NULL, " \t\r\n", &save)) {
        char *end;
        if (col >= ncols) apriori_error(filename, lineno, "too many values in population row");
        errno = 0;
        values[col] = strtod(token, &end);
        if (end == token || *end != '\0' || (errno == ERANGE && values[col] == 0.0)) apriori_error(filename, lineno, "invalid numeric profile value");
        col++;
      }
      if (col != ncols) apriori_error(filename, lineno, "truncated population row");
      if (!(isfinite(values[0]) && isfinite(altitude[lev]) && fabs((values[0]) - (altitude[lev])) <= (2e-5) + (1e-9) * fmax(fabs(values[0]), fabs(altitude[lev]))) || !(isfinite(values[1]) && isfinite(pressure[lev]) && fabs((values[1]) - (pressure[lev])) <= (1e-9) + (2e-6) * fmax(fabs(values[1]), fabs(pressure[lev]))) || !(isfinite(values[2]) && isfinite(temperature_all[lev]) && fabs((values[2]) - (temperature_all[lev])) <= (2e-4) + (1e-7) * fmax(fabs(values[2]), fabs(temperature_all[lev]))))
      apriori_error(filename, lineno, "z, pressure, or kinetic T does not match current atmosphere");
      if (havepop) {
        for (s = 0; s < n_states; s++) {
          double value = values[popcol[s]];
          if (!(value > 0.0) || !isfinite(value)) apriori_error(filename, lineno, "nonpositive/nonfinite POP_SID value");
          inputpop[s] = value;
        }
        for (sp = 0; sp < n_species; sp++) if (ground_state[sp] >= 0) {
          long double sum = 0.0L, excsum = 0.0L, fac;
          int ground = ground_state[sp];
          for (s = 0; s < n_states; s++) if (species_index(state_species[s]) == sp) sum += (long double) inputpop[s];
          if (!(sum > 0.0L) || !(density[lev][sp] > 0.0)) apriori_error(filename, lineno, "invalid modeled species total density");
          fac = (long double) density[lev][sp] / sum;
          for (s = 0; s < n_states; s++) if (species_index(state_species[s]) == sp && s != ground) {
            population_all[lev][s] = (double)((long double) inputpop[s] * fac);
            excsum += (long double) population_all[lev][s];
          }
          population_all[lev][ground] = (double)((long double) density[lev][sp] - excsum);
          if (!(population_all[lev][ground] > 0.0) || !isfinite(population_all[lev][ground])) apriori_error(filename, lineno, "ground population invalid after normalization");
        }
      } else {
        for (sp = 0; sp < n_species; sp++) if (ground_state[sp] >= 0) {
          int ground = ground_state[sp];
          long double partition = 1.0L;
          for (s = 0; s < n_states; s++) if (species_index(state_species[s]) == sp && s != ground) {
            double temperature = values[tvcol[s]], delta = state_energy[s] - state_energy[ground];
            if (!(temperature > 0.0) || !isfinite(temperature) || !(delta > 0.0)) apriori_error(filename, lineno, "invalid excited-state Tvib or state energy");
            inputpop[s] = (state_degeneracy[s] / state_degeneracy[ground]) * exp(-c2 * delta / temperature);
            if (!(inputpop[s] > 0.0) || !isfinite(inputpop[s])) apriori_error(filename, lineno, "Tvib ratio is nonpositive or nonfinite");
            partition += (long double) inputpop[s];
          }
          population_all[lev][ground] = (double)((long double) density[lev][sp] / partition);
          for (s = 0; s < n_states; s++) if (species_index(state_species[s]) == sp && s != ground) population_all[lev][s] = population_all[lev][ground] * inputpop[s];
        }
      }
      lev++;
    }
    if (ferror(fp)) apriori_error(filename, lineno, "error reading file");
    fclose(fp);
    if (!saw_header || lev != n_layers) apriori_error(filename, lineno, "wrong number of altitude levels");
    if (saw_metadata) for (s = 0; s < n_states; s++) if (meta_seen[s] != 1) apriori_error(filename, lineno, "incomplete state metadata");
    if (saw_airmass) {
      if (!(isfinite(source_airmass) && isfinite(airmass) && fabs((source_airmass) - (airmass)) <= (1e-7) + (1e-7) * fmax(fabs(source_airmass), fabs(airmass)))) apriori_error(filename, lineno, "solar airmass differs (day/night a-priori mismatch)");
    } else {
      printf("APRIORI note: older Tvib file lacks AIRMASS metadata; verify day/night manually.\n");
    }
    apriori_source = filename;
    printf("APRIORI     : loaded %ld layers x %ld states from %s (%s)\n", n_layers, n_states, filename, havepop ? "saved populations" : "Tvib inversion");
    printf("APRIORI     : exact modeled-species conservation; first Curtis/LBL transfer uses these populations\n");
    free(popcol);
    free(tvcol);
    free(meta_seen);
    free(values);
    free(inputpop);

  }

  // Write opacity audit
  check_filename = opacity_diagnostics_output;

  check_sint = array2D(n_layers, n_bands, 1);
  check_speak = array2D(n_layers, n_bands, 1);
  for (check_k = 0; check_k < n_files; check_k++) {
    double *wn = NULL, **kap = NULL;
    int band = file_band[check_k], up = band_upper[band], lo = band_lower[band];
    double refab = band_abundance[band];
    long npts = file_points[check_k];
    if (!(refab > 0.0)) stop_error("invalid opacity reference abundance in audit");
    if (check_k < 0 || check_k >= n_files) stop_error("invalid opacity-file index");
    if (ckbands_mode) {
      audit_opacity_base = file_data_offset[check_k];
      if (audit_opacity_base < 0 || (uintmax_t) audit_opacity_base + 8U * (size_t) n_layers * (size_t) npts > ckbands_size) stop_error("ckbands band payload not in memory");
      wn = read_band_frequency(check_k);
      kap = array2D(n_layers, npts, 0);
      for (audit_opacity_layer = 0; audit_opacity_layer < n_layers; audit_opacity_layer++) memcpy(kap[audit_opacity_layer], ckbands_data + (size_t) audit_opacity_base + 8U * (size_t) audit_opacity_layer * (size_t) npts, (size_t) npts * sizeof(double));
    } else {
      if (npts < 2) stop_error("cannot read opacity for audit");
      if (file_fields[check_k] != 1) stop_error("invalid opacity storage field count");
      wn = array1D(npts, 0);
      kap = array2D(n_layers, npts, 0);
      audit_opacity_fp = fopen(file_names[check_k], "rb");
      if (!audit_opacity_fp) stop_error("cannot open mapped opacity file");
      if (fread(wn, sizeof(double), npts, audit_opacity_fp) != (size_t) npts) stop_error("cannot read opacity frequency grid");
      for (audit_opacity_layer = 0; audit_opacity_layer < n_layers; audit_opacity_layer++) if (fread(kap[audit_opacity_layer], sizeof(double), npts, audit_opacity_fp) != (size_t) npts) stop_error("cannot read opacity layer spectrum");
      fclose(audit_opacity_fp);
      for (audit_opacity_layer = 1; audit_opacity_layer < npts; audit_opacity_layer++) if (wn[audit_opacity_layer] <= wn[audit_opacity_layer - 1]) stop_error("opacity frequency/wavenumber grid is not increasing");
    }
    audit_weights = ckbands_weights(check_k, wn, npts);
    for (check_p = 0; check_p < npts; check_p++) {
      double weight = audit_weights ? audit_weights[check_p] : (check_p == 0 ? 0.5 * (wn[1] - wn[0]) : check_p == npts - 1 ? 0.5 * (wn[npts - 1] - wn[npts - 2]) : 0.5 * (wn[check_p + 1] - wn[check_p - 1]));
      if (!(weight > 0.0) || !(wn[check_p] > 0.0)) continue;
      for (check_i = 0; check_i < n_layers; check_i++) {
        double sigma = kap[check_i][check_p] * inv_avogadro / refab, kabs, kstim, eup, apw, sigma_lte;
        int sp = species_index(state_species[lo]);
        double fl, fu;
        if (!isfinite(sigma) || sigma < 0.0) stop_error("invalid opacity in audit");
        if (!(density_total[check_i][sp] > 0.0)) continue;
        fl = lte_population[check_i][lo] / density_total[check_i][sp];
        fu = lte_population[check_i][up] / density_total[check_i][sp];
        spectral_band_coeff(check_i, up, lo, wn[check_p], sigma, &kabs, &kstim, &eup, &apw);
        sigma_lte = fl * kabs - fu * kstim;
        if (sigma_lte < 0.0 && sigma_lte > -1e-12 * fmax(fl * kabs, fu * kstim)) sigma_lte = 0.0;
        if (!(sigma_lte >= 0.0) || !isfinite(sigma_lte)) stop_error("invalid reconstructed LTE opacity");
        check_sint[check_i][band] += sigma_lte * weight;
        if (sigma_lte > check_speak[check_i][band]) check_speak[check_i][band] = sigma_lte;
      }
    }
    free(audit_weights);
    free(wn);
    free2D(kap, n_layers);
  }
  check_fp = fopen(check_filename, "w");
  if (!check_fp) stop_error("cannot create opacity diagnostics");
  fprintf(check_fp, "# Integrated LTE-equivalent opacity audit; reconstructed only from active normalized LBL/ckbands opacity.\n");
  fprintf(check_fp, "# SUM_INTEGRATED_TAU_cm-1 is sum over bands of integral[sigma_LTE(wn)*N_species*dz_cm] dwn.\n");
  fprintf(check_fp, "# MAX_BAND_TAU is the largest single-band LTE point optical depth in a model layer.\n");
  fprintf(check_fp, "# z_km P_Pa T_K ACTIVE_BANDS SUM_INTEGRATED_TAU_cm-1 MAX_BAND_TAU MAX_TAU_BID\n");
  for (check_i = 0; check_i < n_layers; check_i++) {
    double total = 0.0, peak = 0.0;
    int peak_bid = 0, nactive = 0;
    for (check_b = 0; check_b < n_bands; check_b++) if (band_active[check_b] > 0) {
      int sp = species_index(state_species[band_lower[check_b]]);
      double col = density_total[check_i][sp] * cell_thickness[check_i] * 100.0, tau = check_speak[check_i][check_b] * col;
      nactive++;
      total += check_sint[check_i][check_b] * col;
      if (tau > peak) {
        peak = tau;
        peak_bid = band_ids[check_b];
      }
    }
    fprintf(check_fp, "%.4f %.6e %.3f %d %.6e %.6e %d\n", altitude[check_i], pressure[check_i], temperature_all[check_i], nactive, total, peak, peak_bid);
  }

  fprintf(check_fp, "\n# QVIB_DENSITY z_km T_K SPID SPECIES N_TOTAL_cm-3 N_MODELED_cm-3 MODELED_FRACTION\n");
  for (check_i = 0; check_i < n_layers; check_i++) for (qsp = 0; qsp < n_species; qsp++) if (ground_state[qsp] >= 0) fprintf(check_fp, "# QVIB_DENSITY %.4f %.3f %d %s %.12e %.12e %.12e\n", altitude[check_i], temperature_all[check_i], species_ids[qsp], species_names[qsp], density_total[check_i][qsp], density[check_i][qsp], density_total[check_i][qsp] > 0.0 ? density[check_i][qsp] / density_total[check_i][qsp] : NAN);

  // Band-to-opacity mapping audit: comment-prefixed to preserve numeric opacity-table readers.
  fprintf(check_fp, "\n# BAND_MAPPING: every database radiative band, including bands without matched opacity records.\n");
  fprintf(check_fp, "# MATCHING_KEY: molecule ID, isotope ID, upper PSG level ID, lower PSG level ID.\n");
  fprintf(check_fp, "# SOURCE=CKM/LBL means one or more matching opacity records; PASSIVE means Einstein-A fallback (no matched or enabled record).\n");
  fprintf(check_fp, "# PSG_KEY=NO means one or both PSG level IDs are zero, so a direct opacity-record match is not possible.\n");
  fprintf(check_fp, "# BAND_MAPPING_COUNTS total=%ld mapped=%d passive=%d opacity_records=%ld mode=%s\n", n_bands, mapping_active, mapping_missing, n_files, ckbands_mode ? "CKM" : "LBL");
  fprintf(check_fp, "# SPECIES_MAP SPID SPECIES TOTAL_BANDS MAPPED_BANDS PASSIVE_BANDS\n");
  for (check_i = 0; check_i < n_species; check_i++) {
    long total_bands = 0, mapped_bands = 0;
    for (check_b = 0; check_b < n_bands; check_b++) if (state_species[band_upper[check_b]] == species_ids[check_i]) {
      total_bands++;
      if (band_active[check_b]) mapped_bands++;
    }
    fprintf(check_fp, "# SPECIES_MAP %d %s %ld %ld %ld\n", species_ids[check_i], species_names[check_i], total_bands, mapped_bands, total_bands - mapped_bands);
  }
  fprintf(check_fp, "# BAND_MAP BID SPID SPECIES MOL ISO SID_UP SID_LOW PSG_UP PSG_LOW DELTA_E_cm-1 AUL_s-1 SOURCE RECORDS PSG_KEY\n");
  for (check_b = 0; check_b < n_bands; check_b++) {
    int up = band_upper[check_b], lo = band_lower[check_b];
    int sp = species_index(state_species[up]);
    fprintf(check_fp, "# BAND_MAP %d %d %s %d %d %d %d %d %d %.6f %.12e %s %d %s\n", band_ids[check_b], species_ids[sp], species_names[sp], molecule_ids[sp], isotope_ids[sp], state_ids[up], state_ids[lo], psg_level_ids[up], psg_level_ids[lo], state_energy[up] - state_energy[lo], band_Aul[check_b], band_active[check_b] ? (ckbands_mode ? "CKM" : "LBL") : "PASSIVE", band_active[check_b], (psg_level_ids[up] > 0 && psg_level_ids[lo] > 0) ? "YES" : "NO");
  }
  fprintf(check_fp, "# OPACITY_RECORD: one row per mapped band/window; CKM filename is the containing binary file, not a per-band filename.\n");
  fprintf(check_fp, "# WN_MIN/MAX are representative CKM centroid wavenumbers (not window edges) in CKM mode.\n");
  fprintf(check_fp, "# OPACITY_RECORD BID WINDOW_ID POINTS WN_MIN_cm-1 WN_MAX_cm-1 FILE\n");
  for (check_k = 0; check_k < n_files; check_k++) {
    double *wn = read_band_frequency(check_k);
    double wn_min = wn[0], wn_max = wn[0];
    for (check_p = 1; check_p < file_points[check_k]; check_p++) {
      if (wn[check_p] < wn_min) wn_min = wn[check_p];
      if (wn[check_p] > wn_max) wn_max = wn[check_p];
    }
    fprintf(check_fp, "# OPACITY_RECORD %d %d %ld %.8f %.8f %s\n", band_ids[file_band[check_k]], file_iteration[check_k], file_points[check_k], wn_min, wn_max, file_names[check_k]);
    free(wn);
  }
  if (fclose(check_fp) != 0) stop_error("cannot finish opacity diagnostics");
  free2D(check_sint, n_layers);
  free2D(check_speak, n_layers);

  if (rates_only) {
    allocate_radiative_operator();
    compute_radiative_rates();
    write_rate_diagnostics(rateoutfile, apriori_source ? "a-priori warm-start populations" : "initial LTE populations");
    write_physics_diagnostics(physicsoutfile, apriori_source ? "a-priori warm-start populations" : "initial LTE populations");
    free_all();
    return 0;
  }
  write_tvib_output(outfile, apriori_source ? "iteration 0: a-priori warm start (NOT CONVERGED)" : "iteration 0: exact LTE initialization (NOT CONVERGED)");
  printf("Tvib        : %s (updated each iteration)\n", outfile);

  solve_nfull = n_layers * n_states;
  solve_ns = n_states;

  for (ground_sp = 0; ground_sp < n_species; ground_sp++) if (ground_state[ground_sp] >= 0) solve_ns--;
  solve_nvar = n_layers * solve_ns;
  solve_ok = 0;
  solve_vs = malloc((size_t) solve_ns * sizeof(int));
  solve_sv = malloc((size_t) n_states * sizeof(int));
  solve_oldpop = array2D(n_layers, n_states, 0);
  solve_Ar = array1D(solve_nfull * solve_nfull, 1);
  solve_br = array1D(solve_nfull, 1);
  solve_rad = array1D(solve_nvar * solve_nvar, 1);
  solve_offset = array1D(solve_nvar, 0);
  solve_x = array1D(solve_nvar, 0);
  solve_trial = array1D(solve_nvar, 0);
  solve_lo = array1D(solve_nvar, 0);
  solve_hi = array1D(solve_nvar, 0);
  solve_n = array1D(solve_nfull, 0);
  solve_F = array1D(solve_nvar, 0);
  solve_Ft = array1D(solve_nvar, 0);
  solve_J = array1D(solve_nvar * solve_nvar, 0);
  solve_d = array1D(solve_nvar, 0);
  solve_cr = array1D(n_states, 0);
  solve_cj = array1D(n_states * n_states, 0);
  solve_nv = 0;
  if (solve_ns <= 0) stop_error("no excited states: no NLTE variables");
  if (!solve_vs || !solve_sv || !solve_Ar || !solve_br || !solve_rad || !solve_offset || !solve_x || !solve_trial || !solve_lo || !solve_hi || !solve_n || !solve_F || !solve_Ft || !solve_J || !solve_d || !solve_cr || !solve_cj) stop_error("population-fraction SEE allocation failed");
  for (solve_s = 0; solve_s < n_states; solve_s++) {
    int sp = species_index(state_species[solve_s]);
    if (ground_state[sp] == solve_s) solve_sv[solve_s] = -1;
    else {
      if (solve_nv >= solve_ns) stop_error("species ground-state map inconsistent");
      solve_sv[solve_s] = (int) solve_nv;
      solve_vs[solve_nv++] = (int) solve_s;
    }
  }
  if (solve_nv != solve_ns) stop_error("species ground-state mapping mismatch");
  allocate_radiative_operator();
  n_convergence = 0;
  write_convergence_history(historyoutfile);
  printf("Unknowns    : %ld excited fractions (%ld per level); %ld ground fractions eliminated\n", solve_nvar, solve_ns,(n_states - solve_ns) * n_layers);
  printf("Tolerances  : budget %.0e | state %.0e | dTvib %.1f K | mass %.0e | conservation %.0e\n", rate_tolerance, state_tolerance, tvib_tolerance, mass_tolerance, conservation_tolerance);
  printf("History     : %s (updated each iteration; residual locations and Newton diagnostics)\n", historyoutfile);
  level_fp = fopen("nlte_levels.txt", "w");
  if (!level_fp) stop_error("cannot create level diagnostics");
  fprintf(level_fp, "# Refreshed physical rates at the accepted population after each outer iteration (including unsolved SEE).\n");
  fprintf(level_fp, "# iter z_km SID SPID PSGVID E_cm-1 frac_before frac_after Cprod C_loss Rprod Rloss net gross balance net_per_pop_s-1\n");
  for (solve_outer = 0; solve_outer < maxiter; solve_outer++) {
    double mcm_seconds, see_seconds, rms = INFINITY, trial_rms = INFINITY, balance, netperpop, rate_budget, change, masschange, conservation, dtvib, maxfactor = 1.0, last_lu_error = NAN, inner_worst = INFINITY;
    double relative_rms = INFINITY, trial_relative_rms = INFINITY, inner_budget = INFINITY, trial_inner_budget = INFINITY, fixed_final_worst = INFINITY, fixed_final_budget = INFINITY, fixed_final_rms = INFINITY;
    double fixed_relative_rms = INFINITY, min_alpha = 1.0;
    long newton_accepted = 0, fixed_evals = 0, clipped_directions = 0, clipped_variables = 0, total_backtracks = 0, rate_lev = -1, rate_sp = -1, bal_lev = -1, bal_state = -1, change_lev = -1, change_state = -1, mass_lev = -1, mass_sp = -1;
    long tvib_lev = -1, tvib_state = -1, invalid_tvibs = 0;
    int inner, inner_done = 0, bound_limited = 0, any_step = 0, physics_ok;
    double start;
    char budget_loc[64], balance_loc[64], tvib_loc[64], lu_loc[32], alpha_loc[32];
    for (solve_lev = 0; solve_lev < n_layers; solve_lev++) {
      for (solve_s = 0; solve_s < n_states; solve_s++) solve_oldpop[solve_lev][solve_s] = population_all[solve_lev][solve_s];
      for (solve_i = 0; solve_i < solve_ns; solve_i++) {
        int state = solve_vs[solve_i], p = species_index(state_species[state]);
        long k = solve_lev * solve_ns + solve_i;
        solve_x[k] = solve_oldpop[solve_lev][state] / density[solve_lev][p];
        solve_lo[k] = tiny;
        solve_hi[k] = 1.0;
      }
    }
    memset(solve_Ar, 0,(size_t) solve_nfull * (size_t) solve_nfull * sizeof(double));
    memset(solve_br, 0,(size_t) solve_nfull * sizeof(double));
    start = wall_seconds();
    cm_a = solve_Ar;
    cm_rhs = solve_br;
    cm_nunk = solve_nfull;

    maxbase = 0.0;
    zero_radiative_operator();
    build_window_worklist();
    prepare_passive_bands();
    thread_solar_dilution = (star_radius * solar_radius_m / (solar_distance_au * au_m));
    thread_solar_dilution *= thread_solar_dilution;
    thread_mu0 = (airmass >= 1.0) ? 1.0 / airmass : 0.0;
    free_curtis_window_tasks();
    if (n_window_work) {
      prep_chunk = chunk_size;
      curtis_grid = calloc((size_t) n_window_work, sizeof(double *));
      curtis_weights = calloc((size_t) n_window_work, sizeof(double *));
      curtis_descriptors = calloc((size_t) n_window_work, sizeof(int *));
      curtis_task_offset = calloc((size_t)(n_window_work + 1), sizeof(long));
      if (!curtis_grid || !curtis_weights || !curtis_descriptors || !curtis_task_offset) stop_error("Curtis work allocation failed");
      for (prep_w = 0; prep_w < n_window_work; prep_w++) {
        prep_begin = window_offset[prep_w];
        prep_nfile = window_offset[prep_w + 1] - prep_begin;
        prep_npts = file_points[prep_begin];
        curtis_task_offset[prep_w] = n_curtis_tasks;
        curtis_grid[prep_w] = read_band_frequency(prep_begin);
        curtis_weights[prep_w] = ckbands_weights(prep_begin, curtis_grid[prep_w], prep_npts);
        curtis_descriptors[prep_w] = ckbands_mode ? NULL : malloc((size_t) prep_nfile * sizeof(int));
        if (!ckbands_mode && !curtis_descriptors[prep_w]) stop_error("Curtis file descriptor allocation failed");
        if (!ckbands_mode) for (prep_j = 0; prep_j < prep_nfile; prep_j++) curtis_descriptors[prep_w][prep_j] = -1;
        for (prep_j = 0; prep_j < prep_nfile; prep_j++) {
          prep_k = prep_begin + prep_j;
          if (file_points[prep_k] != prep_npts) stop_error("overlap-window point-count mismatch");
          prep_freq = read_band_frequency(prep_k);
          /* As in the formal transfer, accept independently ranked CKM
             centroids at matching g indices; LBL grids must agree exactly. */ if (!ckbands_mode) for (prep_kfreq = 0; prep_kfreq < prep_npts; prep_kfreq++)
            if (fabs(prep_freq[prep_kfreq] - curtis_grid[prep_w][prep_kfreq]) > 1.0e-11 * fmax(1.0, fmax(fabs(prep_freq[prep_kfreq]), fabs(curtis_grid[prep_w][prep_kfreq]))))
              stop_error("overlap-window LBL frequency-grid mismatch");
          free(prep_freq);
          if (!ckbands_mode) {
            curtis_descriptors[prep_w][prep_j] = open(file_names[prep_k], O_RDONLY);
            if (curtis_descriptors[prep_w][prep_j] < 0) stop_error("cannot open Curtis opacity file");
          }
        }
        n_curtis_tasks += (prep_npts + prep_chunk - 1) / prep_chunk;
      }
      curtis_task_offset[n_window_work] = n_curtis_tasks;
    }
    threads = malloc((size_t) nprocessors * sizeof(pthread_t));
    curtis_thread_matrix = array2D(nprocessors, cm_nunk * cm_nunk, 1);
    curtis_thread_rhs = array2D(nprocessors, cm_nunk, 1);
    curtis_thread_maxbase = array1D(nprocessors, 1);
    if (!threads || !curtis_thread_matrix || !curtis_thread_rhs || !curtis_thread_maxbase) stop_error("Curtis thread accumulator allocation failed");
    curtis_nunknown = cm_nunk;
    thread_net = array3D(nprocessors, n_layers, n_bands, 1);
    thread_diffuse = array3D(nprocessors, n_layers, n_bands, 1);
    thread_solar = array3D(nprocessors, n_layers, n_bands, 1);
    thread_up = array3D(nprocessors, n_layers, n_bands, 1);
    thread_up_diffuse = array3D(nprocessors, n_layers, n_bands, 1);
    thread_up_solar = array3D(nprocessors, n_layers, n_bands, 1);
    thread_stim = array3D(nprocessors, n_layers, n_bands, 1);
    thread_stim_diffuse = array3D(nprocessors, n_layers, n_bands, 1);
    thread_stim_solar = array3D(nprocessors, n_layers, n_bands, 1);
    thread_einstein = array3D(nprocessors, n_layers, n_bands, 1);
    thread_tau_total_max = array3D(nprocessors, n_layers, n_bands, 1);
    thread_tau_total_min = array3D(nprocessors, n_layers, n_bands, 1);
    thread_tau_band_max = array3D(nprocessors, n_layers, n_bands, 1);
    thread_tau_band_min = array3D(nprocessors, n_layers, n_bands, 1);
    next_curtis_task = 0;
    for (cm_t = 0; cm_t < nprocessors; cm_t++)
    if (pthread_create(&threads[cm_t], NULL, curtis_window_worker,(void *)(intptr_t) cm_t) != 0) stop_error("cannot create Curtis worker thread");
    for (cm_t = 0; cm_t < nprocessors; cm_t++)
    if (pthread_join(threads[cm_t], NULL) != 0) stop_error("cannot join Curtis worker thread");
    free_curtis_window_tasks();
    for (cm_t = 0; cm_t < nprocessors; cm_t++) {
      double *ta = curtis_thread_matrix[cm_t], *trhs = curtis_thread_rhs[cm_t];
      for (cm_q = 0; cm_q < cm_nunk * cm_nunk; cm_q++) cm_a[cm_q] += ta[cm_q];
      for (cm_q = 0; cm_q < cm_nunk; cm_q++) cm_rhs[cm_q] += trhs[cm_q];
      if (curtis_thread_maxbase[cm_t] > maxbase) maxbase = curtis_thread_maxbase[cm_t];
      for (cm_i = 0; cm_i < n_layers; cm_i++) for (cm_j = 0; cm_j < n_bands; cm_j++) {
        radiative_net[cm_i][cm_j] += thread_net[cm_t][cm_i][cm_j];
        radiative_diffuse[cm_i][cm_j] += thread_diffuse[cm_t][cm_i][cm_j];
        radiative_solar[cm_i][cm_j] += thread_solar[cm_t][cm_i][cm_j];
        radiative_up[cm_i][cm_j] += thread_up[cm_t][cm_i][cm_j];
        radiative_up_diffuse[cm_i][cm_j] += thread_up_diffuse[cm_t][cm_i][cm_j];
        radiative_up_solar[cm_i][cm_j] += thread_up_solar[cm_t][cm_i][cm_j];
        radiative_stim[cm_i][cm_j] += thread_stim[cm_t][cm_i][cm_j];
        radiative_stim_diffuse[cm_i][cm_j] += thread_stim_diffuse[cm_t][cm_i][cm_j];
        radiative_stim_solar[cm_i][cm_j] += thread_stim_solar[cm_t][cm_i][cm_j];
        radiative_einstein[cm_i][cm_j] += thread_einstein[cm_t][cm_i][cm_j];
        if (thread_tau_total_max[cm_t][cm_i][cm_j] > tau_total_max[cm_i][cm_j]) tau_total_max[cm_i][cm_j] = thread_tau_total_max[cm_t][cm_i][cm_j];
        if (thread_tau_total_min[cm_t][cm_i][cm_j] < tau_total_min[cm_i][cm_j]) tau_total_min[cm_i][cm_j] = thread_tau_total_min[cm_t][cm_i][cm_j];
        if (thread_tau_band_max[cm_t][cm_i][cm_j] > tau_band_max[cm_i][cm_j]) tau_band_max[cm_i][cm_j] = thread_tau_band_max[cm_t][cm_i][cm_j];
        if (thread_tau_band_min[cm_t][cm_i][cm_j] < tau_band_min[cm_i][cm_j]) tau_band_min[cm_i][cm_j] = thread_tau_band_min[cm_t][cm_i][cm_j];
      }
    }
    passive_vacuum(cm_a, cm_rhs);
    for (cm_i = 0; cm_i < n_layers; cm_i++) for (cm_j = 0; cm_j < n_bands; cm_j++) radiative_down[cm_i][cm_j] = radiative_einstein[cm_i][cm_j] + radiative_stim[cm_i][cm_j];
    validate_radiative_rate_identity();
    cm_radiative_identity = maxbase;
    free3D(thread_net, nprocessors, n_layers);
    thread_net = NULL;
    free3D(thread_diffuse, nprocessors, n_layers);
    thread_diffuse = NULL;
    free3D(thread_solar, nprocessors, n_layers);
    thread_solar = NULL;
    free3D(thread_up, nprocessors, n_layers);
    thread_up = NULL;
    free3D(thread_up_diffuse, nprocessors, n_layers);
    thread_up_diffuse = NULL;
    free3D(thread_up_solar, nprocessors, n_layers);
    thread_up_solar = NULL;
    free3D(thread_stim, nprocessors, n_layers);
    thread_stim = NULL;
    free3D(thread_stim_diffuse, nprocessors, n_layers);
    thread_stim_diffuse = NULL;
    free3D(thread_stim_solar, nprocessors, n_layers);
    thread_stim_solar = NULL;
    free3D(thread_einstein, nprocessors, n_layers);
    thread_einstein = NULL;
    free3D(thread_tau_total_max, nprocessors, n_layers);
    thread_tau_total_max = NULL;
    free3D(thread_tau_total_min, nprocessors, n_layers);
    thread_tau_total_min = NULL;
    free3D(thread_tau_band_max, nprocessors, n_layers);
    thread_tau_band_max = NULL;
    free3D(thread_tau_band_min, nprocessors, n_layers);
    thread_tau_band_min = NULL;
    free2D(curtis_thread_matrix, nprocessors);
    curtis_thread_matrix = NULL;
    free2D(curtis_thread_rhs, nprocessors);
    curtis_thread_rhs = NULL;
    free(curtis_thread_maxbase);
    curtis_thread_maxbase = NULL;
    free(threads);
    curtis_nunknown = 0;
    if (maxbase > 5.0e-10) {
      printf("Curtis radiative base-state identity failure: %.3e\n", maxbase);
      stop_error("Curtis radiative matrix does not reproduce formal-transfer base state");
    }

    mcm_seconds = wall_seconds() - start;
    // full_exact_base_identity
    ci_Arad = solve_Ar;
    ci_rhsrad = solve_br;
    ci_nunk = solve_nfull;

    ci_maxrel = 0.0;
    ci_collision_residual = array1D(n_states, 1);
    ci_exact_residual = array1D(n_states, 1);
    ci_gross = array1D(n_states, 1);
    if (!ci_collision_residual || !ci_exact_residual || !ci_gross) stop_error("exact base-identity allocation failed");
    for (ci_lev = 0; ci_lev < n_layers; ci_lev++) {
      exact_collision_residual_jacobian_level(ci_lev, population_all[ci_lev], ci_collision_residual, NULL);
      balcheck_bal_lev = ci_lev;
      bal_res = ci_exact_residual;
      bal_gross = ci_gross;

      for (balcheck_s = 0; balcheck_s < n_states; balcheck_s++) {
        bal_res[balcheck_s] = 0.0;
        bal_gross[balcheck_s] = 0.0;
      }
      for (balcheck_r = 0; balcheck_r < n_reactions; balcheck_r++) {
        int ia, ib, ic, id, idx[4], nu[4], nidx, q;
        double a, bv, c, d, rf, rr;
        if (!isfinite(rates_forward[balcheck_bal_lev][balcheck_r]) || rates_forward[balcheck_bal_lev][balcheck_r] <= 0.0) continue;
        ia = (reactant1_state[balcheck_r] == 0) ? -1 : state_index(reactant1_state[balcheck_r]);
        ib = (reactant2_state[balcheck_r] == 0) ? -1 : state_index(reactant2_state[balcheck_r]);
        ic = (product1_state[balcheck_r] == 0) ? -1 : state_index(product1_state[balcheck_r]);
        id = (product2_state[balcheck_r] == 0) ? -1 : state_index(product2_state[balcheck_r]);
        a = (ia < 0) ? density_total[balcheck_bal_lev][species_index(reactant1_species[balcheck_r])] : population_all[balcheck_bal_lev][ia];
        bv = (ib < 0) ? density_total[balcheck_bal_lev][species_index(reactant2_species[balcheck_r])] : population_all[balcheck_bal_lev][ib];
        c = (ic < 0) ? density_total[balcheck_bal_lev][species_index(product1_species[balcheck_r])] : population_all[balcheck_bal_lev][ic];
        d = (id < 0) ? density_total[balcheck_bal_lev][species_index(product2_species[balcheck_r])] : population_all[balcheck_bal_lev][id];
        rf = rates_forward[balcheck_bal_lev][balcheck_r] * a * bv;
        rr = rates_reverse[balcheck_bal_lev][balcheck_r] * c * d;
        reaction_stoichiometry(balcheck_r, idx, nu, &nidx);
        for (q = 0; q < nidx; q++) {
          int st = idx[q];
          bal_res[st] += nu[q] * (rf - rr);
          bal_gross[st] += fabs((double) nu[q]) * (rf + rr);
        }
      }
      for (balcheck_b = 0; balcheck_b < n_bands; balcheck_b++) {
        int lo = band_lower[balcheck_b], up = band_upper[balcheck_b];
        double qup = population_all[balcheck_bal_lev][lo] * radiative_up[balcheck_bal_lev][balcheck_b], qdown = population_all[balcheck_bal_lev][up] * radiative_down[balcheck_bal_lev][balcheck_b], q = qup - qdown;
        bal_res[lo] -= q;
        bal_res[up] += q;
        bal_gross[lo] += fabs(qup) + fabs(qdown);
        bal_gross[up] += fabs(qup) + fabs(qdown);
      }

      for (ci_state = 0; ci_state < n_states; ci_state++) {
        long row = ((ci_lev) * n_states + (ci_state));
        long double radiative = - (long double) ci_rhsrad[row];
        double rel;
        for (ci_column = 0; ci_column < ci_nunk; ci_column++) {
          long col_lev = ci_column / n_states, col_state = ci_column % n_states;
          radiative += (long double)((ci_Arad)[(row) * (ci_nunk) + (ci_column)]) * (long double) population_all[col_lev][col_state];
        }
        rel = fabs(((double) radiative + ci_collision_residual[ci_state]) - ci_exact_residual[ci_state]) / fmax(1.0, ci_gross[ci_state]);
        if (rel > ci_maxrel) ci_maxrel = rel;
      }
    }
    free(ci_collision_residual);
    free(ci_exact_residual);
    free(ci_gross);
    cm_full_identity = ci_maxrel;
    if (!isfinite(cm_full_identity) || cm_full_identity > 5e-10) stop_error("Curtis base radiative identity failed");
    rd_a = solve_Ar;
    rd_rhs = solve_br;
    rd_rad = solve_rad;
    rd_offset = solve_offset;
    rd_var_state = solve_vs;
    rd_ns = solve_ns;

    nvar = n_layers * rd_ns;
      full = n_layers * n_states;
    for (rd_row = 0; rd_row < nvar; rd_row++) {
      long lev = rd_row / rd_ns;
      int s = rd_var_state[rd_row % rd_ns], sp = species_index(state_species[s]);
      long fullrow = lev * n_states + s;
      long double constval = - (long double) rd_rhs[fullrow];
      long k;
      for (k = 0; k < n_layers; k++) {
        int p;
        for (p = 0; p < n_species; p++) if (ground_state[p] >= 0)
        constval += (long double)((rd_a)[(fullrow) * (full) + (k * n_states + ground_state[p])]) * (long double) density[k][p];
      }
      rd_offset[rd_row] = (double)(constval / (long double) density[lev][sp]);
      for (rd_col = 0; rd_col < nvar; rd_col++) {
        long collev = rd_col / rd_ns;
        int st = rd_var_state[rd_col % rd_ns], p = species_index(state_species[st]);
        double a1 = ((rd_a)[(fullrow) * (full) + (collev * n_states + st)]), a0 = ((rd_a)[(fullrow) * (full) + (collev * n_states + ground_state[p])]);
        ((rd_rad)[(rd_row) * (nvar) + (rd_col)]) = (a1 - a0) * density[collev][p] / density[lev][sp];
      }
    }

    for (solve_lev = 0; solve_lev < n_layers; solve_lev++) for (solve_s = 0; solve_s < n_states; solve_s++) solve_n[solve_lev * n_states + solve_s] = solve_oldpop[solve_lev][solve_s];
    start = wall_seconds();
    for (inner = 0; inner < solve_max_inner; inner++) {
      int accepted = 0, backtrack;
      long clipped;
      double alpha = 1.0;
      if (!reduced_see(solve_x, solve_n, solve_F, solve_J, solve_rad, solve_offset, solve_cr, solve_cj, solve_vs, solve_sv, solve_ns, &rms)) {
        printf("FAIL SEE     : invalid physical population/fraction residual\n");
        break;
      }
      fixed_evals++;
      inner_worst = fixed_see_relative_metrics(solve_F, solve_n, solve_vs, solve_ns, &relative_rms, &inner_budget);
      if (inner_worst <= state_tolerance && inner_budget <= rate_tolerance) {
        inner_done = 1;
        break;
      }
      for (solve_i = 0; solve_i < solve_nvar; solve_i++) solve_d[solve_i] = -solve_F[solve_i];
      if (!solve_oem_lu(solve_J, solve_d, solve_nvar, NULL)) {
        printf("FAIL LU      : Curtis %ld inner %d\n", solve_outer + 1, inner + 1);
        break;
      }
      e2 = 0.0L;
        f2 = 0.0L;
      for (solve_i = 0; solve_i < solve_nvar; solve_i++) {
        long j;
        long double val = 0.0L;
        for (j = 0; j < solve_nvar; j++) val += (long double)((solve_J)[(solve_i) * (solve_nvar) + (j)]) * (long double) solve_d[j];
        e2 += (val + (long double) solve_F[solve_i]) * (val + (long double) solve_F[solve_i]);
        f2 += (long double) solve_F[solve_i] * solve_F[solve_i];
      }
      last_lu_error = (f2 > 0.0L) ? sqrt((double)(e2 / f2)) : 0.0;
      // bound_fraction_direction
      bd_step = solve_d;
      bd_x = solve_x;
      bd_lo = solve_lo;
      bd_hi = solve_hi;
      bd_vs = solve_vs;
      bd_ns = solve_ns;
      bd_limited = 0;
      bd_nvar = n_layers * bd_ns;
      for (bd_i = 0; bd_i < bd_nvar; bd_i++) {
        double value = bd_step[bd_i];
        if (value > bd_hi[bd_i] - bd_x[bd_i]) {
          bd_step[bd_i] = bd_hi[bd_i] - bd_x[bd_i];
          bd_limited++;
        }
        if (value < bd_lo[bd_i] - bd_x[bd_i]) {
          bd_step[bd_i] = bd_lo[bd_i] - bd_x[bd_i];
          bd_limited++;
        }
      }
      for (bd_lev = 0; bd_lev < n_layers; bd_lev++) {
        int sp;
        for (sp = 0; sp < n_species; sp++) {
          long a;
          double current_ground = 1.0, change = 0.0, beta = 1.0;
          if (ground_state[sp] < 0) continue;
          for (a = 0; a < bd_ns; a++) if (species_index(state_species[bd_vs[a]]) == sp) {
            current_ground -= bd_x[bd_lev * bd_ns + a];
            change -= bd_step[bd_lev * bd_ns + a];
          }
          if (change > 0.0 && current_ground + change > 1.0) beta = (1.0 - current_ground) / change;
          if (change < 0.0 && current_ground + change < tiny) beta = (tiny - current_ground) / change;
          if (beta < 0.0) beta = 0.0;
          if (beta < 1.0) {
            for (a = 0; a < bd_ns; a++) if (species_index(state_species[bd_vs[a]]) == sp) bd_step[bd_lev * bd_ns + a] *= beta;
            bd_limited++;
          }
        }
      }
      clipped = bd_limited;
      if (clipped) {
        clipped_directions++;
        clipped_variables += clipped;
      }
      for (backtrack = 0; backtrack < solve_max_backtrack; backtrack++) {
        int valid = 1;
        for (solve_i = 0; solve_i < solve_nvar; solve_i++) solve_trial[solve_i] = solve_x[solve_i] + alpha * solve_d[solve_i];
        valid = reduced_see(solve_trial, solve_n, solve_Ft, NULL, solve_rad, solve_offset, solve_cr, solve_cj, solve_vs, solve_sv, solve_ns, &trial_rms);
        if (valid) {
          fixed_see_relative_metrics(solve_Ft, solve_n, solve_vs, solve_ns, &trial_relative_rms, &trial_inner_budget);
          if ((inner_budget > rate_tolerance && trial_rms < rms) || (inner_budget <= rate_tolerance && trial_inner_budget <= rate_tolerance && trial_relative_rms < relative_rms)) accepted = 1;
        }
        if (accepted) break;
        alpha *= 0.5;
      }
      total_backtracks += backtrack;
      if (!accepted) {
        if (clipped) bound_limited = 1;
        else printf("FAIL search  : cannot reduce fixed-Curtis SEE residual\n");
        break;
      }
      for (solve_i = 0; solve_i < solve_nvar; solve_i++) solve_x[solve_i] = solve_trial[solve_i];
      any_step = 1;
      newton_accepted++;
      if (alpha < min_alpha) min_alpha = alpha;
    }
    if (!reduced_see(solve_x, solve_n, solve_F, NULL, solve_rad, solve_offset, solve_cr, solve_cj, solve_vs, solve_sv, solve_ns, &fixed_final_rms)) stop_error("invalid final fixed-Curtis SEE residual");
    fixed_final_worst = fixed_see_relative_metrics(solve_F, solve_n, solve_vs, solve_ns, &fixed_relative_rms, &fixed_final_budget);
    see_seconds = wall_seconds() - start;
    if (!inner_done && !bound_limited && inner < solve_max_inner && !any_step) {
      printf("FAIL SEE     : inner physical-fraction solve failed\n");
      break;
    }
    if (!fractions_to_pop(solve_x, solve_n, solve_sv, solve_ns)) {
      printf("FAIL SEE     : non-positive population in final trial\n");
      break;
    }
    for (solve_lev = 0; solve_lev < n_layers; solve_lev++) {
      for (solve_s = 0; solve_s < n_states; solve_s++) {
        double ratio = solve_n[solve_lev * n_states + solve_s] / solve_oldpop[solve_lev][solve_s];
        if (ratio > maxfactor) maxfactor = ratio;
        if (ratio > 0.0 && 1.0 / ratio > maxfactor) maxfactor = 1.0 / ratio;
        population_all[solve_lev][solve_s] = solve_n[solve_lev * n_states + solve_s];
      }
    }
    // map_population_change
    pc_candidate = population_all;
    pc_reference = solve_oldpop;
    pc_worst_lev = &change_lev;
    pc_worst_state = &change_state;
    pc_mass_change = &masschange;
    pc_mass_conservation = &conservation;
    pc_mass_lev = &mass_lev;
    pc_mass_species = &mass_sp;
    pc_wi = -1;
    pc_ws = -1;
    pc_wm_i = -1;
    pc_wm_sp = -1;
    pc_maxc = 0.0;
    pc_maxmass = 0.0;
    pc_maxcons = 0.0;
    pc_abschange = array1D(n_species, 1);
    pc_total = array1D(n_species, 1);
    for (pc_i = 0; pc_i < n_layers; pc_i++) {
      for (pc_sp = 0; pc_sp < n_species; pc_sp++) {
        pc_abschange[pc_sp] = 0.0;
        pc_total[pc_sp] = 0.0;
      }
      for (pc_s = 0; pc_s < n_states; pc_s++) {
        double nt, cut, den, c;
        pc_sp = species_index(state_species[pc_s]);
        nt = density[pc_i][pc_sp];
        pc_abschange[pc_sp] += fabs(pc_candidate[pc_i][pc_s] - pc_reference[pc_i][pc_s]);
        pc_total[pc_sp] += pc_candidate[pc_i][pc_s];
        cut = 1.0e-18 * fmax(nt, 1.0);
        if (pc_candidate[pc_i][pc_s] < cut && pc_reference[pc_i][pc_s] < cut) continue;
        den = fmax(fmax(pc_candidate[pc_i][pc_s], pc_reference[pc_i][pc_s]), cut);
        c = fabs(pc_candidate[pc_i][pc_s] - pc_reference[pc_i][pc_s]) / den;
        if (c > pc_maxc) {
          pc_maxc = c;
          pc_wi = pc_i;
          pc_ws = pc_s;
        }
      }
      for (pc_sp = 0; pc_sp < n_species; pc_sp++) if (density[pc_i][pc_sp] > 0.0 && ground_state[pc_sp] >= 0) {
        double mass = pc_abschange[pc_sp] / density[pc_i][pc_sp], cons = fabs(pc_total[pc_sp] - density[pc_i][pc_sp]) / density[pc_i][pc_sp];
        if (mass > pc_maxmass) {
          pc_maxmass = mass;
          pc_wm_i = pc_i;
          pc_wm_sp = pc_sp;
        }
        if (cons > pc_maxcons) pc_maxcons = cons;
      }
    }
    free(pc_abschange);
    free(pc_total);
    if (pc_worst_lev) * pc_worst_lev = pc_wi;
    if (pc_worst_state) * pc_worst_state = pc_ws;
    if (pc_mass_change) * pc_mass_change = pc_maxmass;
    if (pc_mass_conservation) * pc_mass_conservation = pc_maxcons;
    if (pc_mass_lev) * pc_mass_lev = pc_wm_i;
    if (pc_mass_species) * pc_mass_species = pc_wm_sp;
    change = pc_maxc;
    // max_tvib_change
    tv_oldpop = solve_oldpop;
    tv_worst_lev = &tvib_lev;
    tv_worst_state = &tvib_state;
    tv_invalid_count = &invalid_tvibs;
    tv_wi = -1;
    tv_ws = -1;
    tv_invalid = 0;
    tv_maxchange = 0.0;
    for (tv_i = 0; tv_i < n_layers; tv_i++) for (tv_s = 0; tv_s < n_states; tv_s++) {
      int sp = species_index(state_species[tv_s]);
      double before, after, diff;
      if (tv_s == ground_state[sp] || state_energy[tv_s] <= state_energy[ground_state[sp]]) continue;
      before = tvib_relative_ground_pop(tv_i, tv_s, tv_oldpop[tv_i]);
      after = tvib_relative_ground_pop(tv_i, tv_s, population_all[tv_i]);
      if (!isfinite(before) || !isfinite(after)) {
        tv_invalid++;
        continue;
      }
      diff = fabs(after - before);
      if (diff > tv_maxchange) {
        tv_maxchange = diff;
        tv_wi = tv_i;
        tv_ws = tv_s;
      }
    }
    if (tv_worst_lev) * tv_worst_lev = tv_wi;
    if (tv_worst_state) * tv_worst_state = tv_ws;
    if (tv_invalid_count) * tv_invalid_count = tv_invalid;
    dtvib = tv_invalid ? HUGE_VAL : tv_maxchange;
    compute_radiative_rates();
    for (solve_lev = 0; solve_lev < n_layers; solve_lev++) {
      state_production_loss(solve_lev, population_all[solve_lev], solve_cr, solve_cj);
      for (solve_s = 0; solve_s < n_states; solve_s++) {
        int sp = species_index(state_species[solve_s]);
        double rp = 0.0, rl = 0.0, gross = solve_cr[solve_s] + solve_cj[solve_s];
        for (long b = 0; b < n_bands; b++) {
          if (band_upper[b] == solve_s) { rp += population_all[solve_lev][band_lower[b]] * radiative_up[solve_lev][b]; rl += population_all[solve_lev][solve_s] * radiative_down[solve_lev][b]; }
          if (band_lower[b] == solve_s) { rp += population_all[solve_lev][band_upper[b]] * radiative_down[solve_lev][b]; rl += population_all[solve_lev][solve_s] * radiative_up[solve_lev][b]; }
        }
        fprintf(level_fp, "%ld %.3f %d %d %d %.6f %.16e %.16e %.9e %.9e %.9e %.9e %.9e %.9e %.9e %.9e\n", solve_outer + 1, altitude[solve_lev], state_ids[solve_s], state_species[solve_s], psg_level_ids[solve_s], state_energy[solve_s], solve_oldpop[solve_lev][solve_s] / density[solve_lev][sp], population_all[solve_lev][solve_s] / density[solve_lev][sp], solve_cr[solve_s] - rp, solve_cj[solve_s] - rl, rp, rl, solve_cr[solve_s] - solve_cj[solve_s], gross, gross > 0.0 ? fabs(solve_cr[solve_s] - solve_cj[solve_s]) / gross : NAN, (solve_cr[solve_s] - solve_cj[solve_s]) / population_all[solve_lev][solve_s]);
      }
    }
    fflush(level_fp);
    balance = physical_balance_metrics(&netperpop, &bal_lev, &bal_state, &rate_budget, &rate_lev, &rate_sp);
    physics_ok = (rate_budget <= rate_tolerance && balance <= state_tolerance && dtvib <= tvib_tolerance && masschange <= mass_tolerance && conservation <= conservation_tolerance && invalid_tvibs == 0 && inner_done);
    if (n_convergence < maxiter) {
      history_change[n_convergence] = change;
      history_balance[n_convergence] = balance;
      history_rate_budget[n_convergence] = rate_budget;
      history_mass_change[n_convergence] = masschange;
      history_conservation[n_convergence] = conservation;
      history_tvib_change[n_convergence] = dtvib;
      history_tvib_lev[n_convergence] = tvib_lev;
      history_tvib_state[n_convergence] = tvib_state;
      history_rate_lev[n_convergence] = rate_lev;
      history_rate_sp[n_convergence] = rate_sp;
      history_netperpop[n_convergence] = netperpop;
      history_change_lev[n_convergence] = change_lev;
      history_change_state[n_convergence] = change_state;
      history_bal_lev[n_convergence] = bal_lev;
      history_bal_state[n_convergence] = bal_state;
      history_matrix_resid[n_convergence] = last_lu_error;
      history_mcm_seconds[n_convergence] = mcm_seconds;
      history_see_seconds[n_convergence] = see_seconds;
      history_maxfactor[n_convergence] = maxfactor;
      history_fixed_worst[n_convergence] = fixed_final_worst;
      history_fixed_budget[n_convergence] = fixed_final_budget;
      history_fixed_rms[n_convergence] = fixed_final_rms;
      history_min_alpha[n_convergence] = min_alpha;
      history_curtis_identity[n_convergence] = cm_full_identity;
      history_newton_accepted[n_convergence] = newton_accepted;
      history_fixed_evals[n_convergence] = fixed_evals;
      history_clipped_directions[n_convergence] = clipped_directions;
      history_clipped_variables[n_convergence] = clipped_variables;
      history_backtracks[n_convergence] = total_backtracks;
      history_invalid_tvib[n_convergence] = invalid_tvibs;
      history_mass_lev[n_convergence] = mass_lev;
      history_mass_sp[n_convergence] = mass_sp;
      history_inner_done[n_convergence] = inner_done;
      history_bound_limited[n_convergence] = bound_limited;
      history_converged[n_convergence] = physics_ok;
      n_convergence++;
    }
    if (rate_lev >= 0 && rate_sp >= 0) snprintf(budget_loc, sizeof(budget_loc), "z %.0f km SPID %d", altitude[rate_lev], species_ids[rate_sp]);
    else snprintf(budget_loc, sizeof(budget_loc), "no active net/gross rates");
    if (bal_lev >= 0 && bal_state >= 0) snprintf(balance_loc, sizeof(balance_loc), "z %.0f km SID %d", altitude[bal_lev], state_ids[bal_state]);
    else snprintf(balance_loc, sizeof(balance_loc), "no active net/gross rates");
    if (tvib_lev >= 0 && tvib_state >= 0) snprintf(tvib_loc, sizeof(tvib_loc), "z %.0f km SID %d", altitude[tvib_lev], state_ids[tvib_state]);
    else snprintf(tvib_loc, sizeof(tvib_loc), "no Tvib change");
    if (newton_accepted > 0) {
      snprintf(lu_loc, sizeof(lu_loc), "%.3e", last_lu_error);
      snprintf(alpha_loc, sizeof(alpha_loc), "%.3g", min_alpha);
    } else {
      snprintf(lu_loc, sizeof(lu_loc), "not needed");
      snprintf(alpha_loc, sizeof(alpha_loc), "n/a");
    }
    printf("Iter %2ld/%d | MCM %.1fs SEE %.1fs | Newton %ld/%d | clipped %ld | backtracks %ld | %s\n", solve_outer + 1, maxiter, mcm_seconds, see_seconds, newton_accepted, solve_max_inner, clipped_directions, total_backtracks, physics_ok ? "CONVERGED" : (bound_limited ? "BOUND-LIMITED" : (inner_done ? "RUNNING" : "INNER-UNSOLVED")));
    printf("  Rates | budget %.3e / %.0e (%s) | state %.3e / %.0e (%s) | net/pop %.3e s^-1\n", rate_budget, rate_tolerance, budget_loc, balance, state_tolerance, balance_loc, netperpop);
    printf("  Change| dTvib %.5g / %.1f K (%s) | mass %.3e / %.0e | pop %.3e | cons %.3e / %.0e\n", dtvib, tvib_tolerance, tvib_loc, masschange, mass_tolerance, change, conservation, conservation_tolerance);
    printf("  Linear| fixed state %.3e budget %.3e | LU %s | Curtis identity %.3e | max factor %.3g | min step %s | inner %s\n", fixed_final_worst, fixed_final_budget, lu_loc, cm_full_identity, maxfactor, alpha_loc, inner_done ? "solved" : "unsolved");
    fflush(stdout);
    write_convergence_history(historyoutfile);
    snprintf(tvib_label, sizeof(tvib_label), "Curtis iteration %ld; SEE %s; dTvib=%.3f K, rate budget=%.3e (%s)", solve_outer + 1, inner_done ? "solved" : "bounded", dtvib, rate_budget, physics_ok ? "CONVERGED" : "NOT CONVERGED");
    write_tvib_output(outfile, tvib_label);
    if (physics_ok) {
      solve_ok = 1;
      printf("CONVERGED   : refreshed SEE and Tvib stability\n");
      break;
    }
    if (!any_step) {
      printf("FAIL progress: constrained SEE made no progress\n");
      break;
    }
  }
  if (fclose(level_fp) != 0) stop_error("cannot finish level diagnostics");
  free(solve_vs);
  free(solve_sv);
  free2D(solve_oldpop, n_layers);
  free(solve_Ar);
  free(solve_br);
  free(solve_rad);
  free(solve_offset);
  free(solve_x);
  free(solve_trial);
  free(solve_lo);
  free(solve_hi);
  free(solve_n);
  free(solve_F);
  free(solve_Ft);
  free(solve_J);
  free(solve_d);
  free(solve_cr);
  free(solve_cj);
  if (!solve_ok) {
    write_tvib_output(outfile, "last NLTE iterate (not converged)");
    compute_radiative_rates();
    write_rate_diagnostics(rateoutfile, "last NLTE iterate (not converged)");
    write_physics_diagnostics(physicsoutfile, "last NLTE iterate (not converged)");
    stop_error("NLTE iteration did not converge");
  }

  finish_maxcons = 0.0;
  finish_maxres = 0.0;
  finish_minpop = 1.0e300;
  finish_worst_lev = -1;
  finish_worst_state = -1;
  finish_rate_lev = -1;
  finish_rate_sp = -1;
  compute_radiative_rates();
  finish_balance = physical_balance_metrics(&finish_netperpop, &finish_worst_lev, &finish_worst_state, &finish_rate_budget, &finish_rate_lev, &finish_rate_sp);
  printf("Final rates : refreshed budget %.3e | worst-state balance %.3e | net/pop %.3e s^-1", finish_rate_budget, finish_balance, finish_netperpop);
  if (finish_rate_lev >= 0 && finish_rate_sp >= 0) printf(" | worst budget z=%.1f km SPID %d", altitude[finish_rate_lev], species_ids[finish_rate_sp]);
  printf("\n");
  for (finish_i = 0; finish_i < n_layers; finish_i++) {
    // scaled_residual_norm
    sr_lev = finish_i;
    sr_n = population_all[finish_i];
    sr_maxv = 0.0;

    sr_r = array1D(n_states, 1);
    sr_j = array2D(n_states, n_states, 1);
    jx_lev = sr_lev;
    jx_n = sr_n;
    jx_res = sr_r;
    jx_jac = sr_j;

    for (jx_sr_s = 0; jx_sr_s < n_states; jx_sr_s++) {
      jx_res[jx_sr_s] = 0.0;
      for (jx_t = 0; jx_t < n_states; jx_t++) jx_jac[jx_sr_s][jx_t] = 0.0;
    }
    for (jx_sr_r = 0; jx_sr_r < n_reactions; jx_sr_r++) {
      if (!isfinite(rates_forward[jx_lev][jx_sr_r]) || rates_forward[jx_lev][jx_sr_r] <= 0.0) continue;
      jx_ia = (reactant1_state[jx_sr_r] == 0) ? -1 : state_index(reactant1_state[jx_sr_r]);
      jx_ib = (reactant2_state[jx_sr_r] == 0) ? -1 : state_index(reactant2_state[jx_sr_r]);
      jx_ic = (product1_state[jx_sr_r] == 0) ? -1 : state_index(product1_state[jx_sr_r]);
      jx_id = (product2_state[jx_sr_r] == 0) ? -1 : state_index(product2_state[jx_sr_r]);
      jx_a = (jx_ia < 0) ? density_total[jx_lev][species_index(reactant1_species[jx_sr_r])] : jx_n[jx_ia];
      jx_bv = (jx_ib < 0) ? density_total[jx_lev][species_index(reactant2_species[jx_sr_r])] : jx_n[jx_ib];
      jx_c = (jx_ic < 0) ? density_total[jx_lev][species_index(product1_species[jx_sr_r])] : jx_n[jx_ic];
      jx_d = (jx_id < 0) ? density_total[jx_lev][species_index(product2_species[jx_sr_r])] : jx_n[jx_id];
      jx_rf = rates_forward[jx_lev][jx_sr_r] * jx_a * jx_bv;
      jx_rr = rates_reverse[jx_lev][jx_sr_r] * jx_c * jx_d;
      reaction_stoichiometry(jx_sr_r, jx_idx, jx_nu, &jx_nidx);
      for (jx_q = 0; jx_q < jx_nidx; jx_q++) jx_res[jx_idx[jx_q]] += jx_nu[jx_q] * (jx_rf - jx_rr);
      for (jx_t = 0; jx_t < n_states; jx_t++) {
        dq = 0.0;
        if (jx_ia == (int) jx_t) dq += rates_forward[jx_lev][jx_sr_r] * jx_bv;
        if (jx_ib == (int) jx_t) dq += rates_forward[jx_lev][jx_sr_r] * jx_a;
        if (jx_ic == (int) jx_t) dq -= rates_reverse[jx_lev][jx_sr_r] * jx_d;
        if (jx_id == (int) jx_t) dq -= rates_reverse[jx_lev][jx_sr_r] * jx_c;
        if (dq == 0.0) continue;
        for (m = 0; m < jx_nidx; m++) jx_jac[jx_idx[m]][jx_t] += jx_nu[m] * dq;
      }
    }
    for (jx_b = 0; jx_b < n_bands; jx_b++) {
      int lo = band_lower[jx_b], up = band_upper[jx_b];
      double rup = radiative_up[jx_lev][jx_b], rdown = radiative_down[jx_lev][jx_b], qrad;
      if (rup == 0.0 && rdown == 0.0) continue;
      qrad = jx_n[lo] * rup - jx_n[up] * rdown;
      jx_res[lo] -= qrad;
      jx_res[up] += qrad;
      jx_jac[lo][lo] -= rup;
      jx_jac[lo][up] += rdown;
      jx_jac[up][lo] += rup;
      jx_jac[up][up] -= rdown;
    }
    for (long sp = 0; sp < n_species; sp++) {
      int row = ground_state[sp];
      double sum = 0.0;
      if (row < 0) continue;
      for (jx_sr_s = 0; jx_sr_s < n_states; jx_sr_s++) if (species_index(state_species[jx_sr_s]) == (int) sp) sum += jx_n[jx_sr_s];
      jx_res[row] = sum - density[jx_lev][sp];
      for (jx_t = 0; jx_t < n_states; jx_t++) jx_jac[row][jx_t] = (species_index(state_species[jx_t]) == (int) sp) ? 1.0 : 0.0;
    }

    for (sr_s = 0; sr_s < n_states; sr_s++) {
      sr_scale = fmax(density[sr_lev][species_index(state_species[sr_s])], 1.0);
      sr_v = fabs(sr_r[sr_s]) / sr_scale;
      if (sr_v > sr_maxv) sr_maxv = sr_v;
    }
    free(sr_r);
    free2D(sr_j, n_states);
    finish_v = sr_maxv;
    if (finish_v > finish_maxres) finish_maxres = finish_v;
    for (finish_sp = 0; finish_sp < n_species; finish_sp++) {
      if (ground_state[finish_sp] < 0) continue;
      finish_sum = 0.0;
      for (finish_s = 0; finish_s < n_states; finish_s++)
      if (species_index(state_species[finish_s]) == (int) finish_sp) finish_sum += population_all[finish_i][finish_s];
      finish_nt = density[finish_i][finish_sp];
      if (finish_nt > 0.0) {
        finish_v = fabs(finish_sum - finish_nt) / finish_nt;
        if (finish_v > finish_maxcons) finish_maxcons = finish_v;
      }
    }
    for (finish_s = 0; finish_s < n_states; finish_s++) if (population_all[finish_i][finish_s] < finish_minpop) finish_minpop = population_all[finish_i][finish_s];
  }
  printf("Final       : eq %.3e | cons %.3e | minpop %.3e cm^-3\n", finish_maxres, finish_maxcons, finish_minpop);

  write_rate_diagnostics(rateoutfile, "final physically converged NLTE populations");
  write_physics_diagnostics(physicsoutfile, "final physically converged NLTE populations");
  write_tvib_output(outfile, "final physically converged NLTE populations");
  psgfile = "nlte_atmosphere_cfg.txt";
  bottom = 0;
    dominant = -1;
    ngas = 0;
  int parent[n_species], active[n_species], psg_iso[n_species], tvib[n_states], main_iso[n_species];
  char psg_name[n_species][name_length];
  bulk = array2D(n_layers, n_species, 1);
  for (psg_s = 0; psg_s < n_species; psg_s++) {
    parent[psg_s] = main_iso[psg_s] = -1; active[psg_s] = psg_iso[psg_s] = 0;
    if (!strcmp(species_names[psg_s], "O2M") || !strcmp(species_names[psg_s], "O1D") || !strcmp(species_names[psg_s], "N2D")) continue;
    snprintf(psg_name[psg_s], name_length, "%s", !strcmp(species_names[psg_s], "HDO") ? "H2O" : species_names[psg_s]);
    psg_name[psg_s][strcspn(psg_name[psg_s], "_")] = '\0';
    if (!strcmp(psg_name[psg_s], "CH3D")) strcpy(psg_name[psg_s], "CH4");
    for (psg_j = 0; psg_j < psg_s; psg_j++) if (parent[psg_j] == psg_j && !strcmp(psg_name[psg_j], psg_name[psg_s])) break;
    parent[psg_s] = (int) psg_j;
    if (isotope_ids[psg_s] == 1) main_iso[psg_j] = (int) psg_s;
  }
  for (psg_i = 1; psg_i < n_layers; psg_i++) if (pressure[psg_i] > pressure[bottom]) bottom = psg_i;
  for (psg_s = 0; psg_s < n_species; psg_s++) if (parent[psg_s] == psg_s) {
    psg_j = main_iso[psg_s];
    if (psg_j < 0) stop_error("missing main isotopologue for PSG output");
    for (psg_i = 0; psg_i < n_layers; psg_i++) bulk[psg_i][psg_s] = vmr[psg_i][psg_j] / species_abundance[psg_j];
    if (dominant < 0 || bulk[bottom][psg_s] > bulk[bottom][dominant]) dominant = psg_s;
  }
  if (dominant < 0) stop_error("no physical species for PSG output");
  major = psg_name[dominant];
  psg_weight = 0.0;
  for (psg_j = 0; psg_j < (long)(sizeof(gas_weights)/sizeof(gas_weights[0])); psg_j++) if (!strcmp(major, gas_names[psg_j])) psg_weight = gas_weights[psg_j];
  if (psg_weight == 0.0) stop_error("unknown dominant gas molecular weight for PSG output");
  for (psg_b = 0; psg_b < n_bands; psg_b++) if (band_active[psg_b] > 0) {
    psg_s = species_index(state_species[band_upper[psg_b]]);
    psg_j = parent[psg_s];
    if (psg_j >= 0 && molecule_ids[psg_j] > 0 && !active[psg_j]) { active[psg_j] = 1; ngas++; }
  }
  for (psg_s = 0; psg_s < n_species; psg_s++) if (parent[psg_s] >= 0 && molecule_ids[psg_s] > 0) {
    psg_j = parent[psg_s];
    for (psg_i = 0; psg_i < n_layers; psg_i++) {
      if (bulk[psg_i][psg_j] == 0.0 && vmr[psg_i][psg_s] > 0.0) stop_error("nonzero isotope with zero main isotope for PSG output");
      if (bulk[psg_i][psg_j] > 0.0 && fabs(vmr[psg_i][psg_s] / (bulk[psg_i][psg_j] * species_abundance[psg_s]) - 1.0) > 1e-8) psg_iso[psg_s] = 1;
    }
  }
  for (psg_s = 0; psg_s < n_states; psg_s++) {
    psg_j = species_index(state_species[psg_s]);
    tvib[psg_s] = parent[psg_j] >= 0 && molecule_ids[psg_j] > 0 && psg_level_ids[psg_s] > 0 && ground_state[psg_j] >= 0 && state_energy[psg_s] > state_energy[ground_state[psg_j]];
    if (tvib[psg_s]) for (psg_i = 0; psg_i < n_layers; psg_i++) if (vmr[psg_i][psg_j] > 0.0 && !isfinite(tvib_relative_ground_pop(psg_i, psg_s, population_all[psg_i]))) stop_error("undefined nonzero-abundance Tvib for PSG output");
  }
  psg_fp = fopen("nlte_atmosphere_cfg.txt.tmp", "w");
  if (!psg_fp) stop_error("cannot create PSG atmosphere");
  fprintf(psg_fp, "<ATMOSPHERE-STRUCTURE>Equilibrium\n<ATMOSPHERE-DESCRIPTION>Non-LTE reference atmosphere\n<ATMOSPHERE-PRESSURE>%.10g\n<ATMOSPHERE-PUNIT>bar\n<ATMOSPHERE-WEIGHT>%g\n<ATMOSPHERE-TEMPERATURE>%.10g\n", pressure[bottom]*1e-5, psg_weight, temperature_all[bottom]);
  fprintf(psg_fp, "<ATMOSPHERE-NGAS>%ld\n", ngas);
  for (int k = 0; k < 4; k++) {
    fprintf(psg_fp, "<ATMOSPHERE-%s>", fields[k]);
    int first = 1;
    for (psg_s = 0; psg_s < n_species; psg_s++) if (active[psg_s]) {
      if (!first) fputc(',', psg_fp);
      if (k == 0) fprintf(psg_fp, "%s", psg_name[psg_s]);
      else if (k == 1) fprintf(psg_fp, "HIT[%d]", molecule_ids[psg_s]);
      else fprintf(psg_fp, "%s", k == 2 ? "1" : "scl");
      first = 0;
    }
    fputc('\n', psg_fp);
  }
  fprintf(psg_fp, "<ATMOSPHERE-LAYERS>%ld\n<ATMOSPHERE-LAYERS-MOLECULES>Altitude", n_layers);
  for (psg_s = 0; psg_s < n_species; psg_s++) if (parent[psg_s] == psg_s) fprintf(psg_fp, ",%s", psg_name[psg_s]);
  for (psg_s = 0; psg_s < n_species; psg_s++) if (psg_iso[psg_s]) fprintf(psg_fp, ",ISO[%d:%d]", molecule_ids[psg_s], isotope_ids[psg_s]);
  for (psg_s = 0; psg_s < n_states; psg_s++) if (tvib[psg_s]) {
    psg_j = species_index(state_species[psg_s]);
    fprintf(psg_fp, ",Tvib[%d:%d:%d]", molecule_ids[psg_j], isotope_ids[psg_j], psg_level_ids[psg_s]);
  }
  for (psg_i = 0; psg_i < n_layers; psg_i++) {
    fprintf(psg_fp, "\n<ATMOSPHERE-LAYER-%ld>%.10g,%.10g,%.10g", psg_i+1, pressure[psg_i]*1e-5, temperature_all[psg_i], altitude[psg_i]);
    for (psg_s = 0; psg_s < n_species; psg_s++) if (parent[psg_s] == psg_s) fprintf(psg_fp, ",%.10g", bulk[psg_i][psg_s]);
    for (psg_s = 0; psg_s < n_species; psg_s++) if (psg_iso[psg_s]) {
      psg_j = parent[psg_s];
      fprintf(psg_fp, ",%.10g", bulk[psg_i][psg_j] > 0.0 ? vmr[psg_i][psg_s]/(bulk[psg_i][psg_j]*species_abundance[psg_s]) : 1.0);
    }
    for (psg_s = 0; psg_s < n_states; psg_s++) if (tvib[psg_s]) {
      psg_j = species_index(state_species[psg_s]);
      fprintf(psg_fp, ",%.3f", vmr[psg_i][psg_j] > 0.0 ? tvib_relative_ground_pop(psg_i, psg_s, population_all[psg_i]) : temperature_all[psg_i]);
    }
  }
  fprintf(psg_fp, "\n<SURFACE-TEMPERATURE>%.10g\n<SURFACE-EMISSIVITY>%.10g\n", temperature_all[bottom], surface_emissivity);
  if (ferror(psg_fp) || fclose(psg_fp) != 0 || rename("nlte_atmosphere_cfg.txt.tmp", psgfile) != 0) stop_error("cannot publish PSG atmosphere");
  free2D(bulk, n_layers);
  printf("PSG output  : %s\n", psgfile);
  free_all();
  return 0;
}

// Numerical kernels and shared utilities.

static double wall_seconds(void) {
  struct timespec ts;
  if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) return 0.0;
  return(double) ts.tv_sec + 1.0e-9 * (double) ts.tv_nsec;
}

double *array1D(long m1, int clear) {
  double *ptr;
  long i;
  if (clear == 1) {
    ptr = calloc(m1, sizeof(double));
  } else {
    ptr = malloc(m1 * sizeof(double));
    if (clear == 2)
    for (i = 0; i < m1; i++) ptr[i] = 1.0;
  }
  if (!ptr) {
    printf("ERROR | array1D allocation failed\n");
    exit(1);
  }
  return ptr;
}

double **array2D(long m1, long m2, int clear) {
  double **ptr;
  long i;
  ptr = malloc(m1 * sizeof(double *));
  if (!ptr) {
    printf("ERROR | array2D allocation failed\n");
    exit(1);
  }
  for (i = 0; i < m1; i++) ptr[i] = array1D(m2, clear);
  return ptr;
}

double ***array3D(long m1, long m2, long m3, int clear) {
  double ***ptr;
  long i;
  ptr = malloc(m1 * sizeof(double **));
  if (!ptr) {
    printf("ERROR | array3D allocation failed\n");
    exit(1);
  }
  for (i = 0; i < m1; i++) ptr[i] = array2D(m2, m3, clear);
  return ptr;
}

void free2D(double **ptr, long m1) {
  long i;
  for (i = 0; i < m1; i++) free(ptr[i]);
  free(ptr);
}

void free3D(double ***ptr, long m1, long m2) {
  long i;
  for (i = 0; i < m1; i++) free2D(ptr[i], m2);
  free(ptr);
}

char **arrayChar2D(long m1, long m2, int clear) {
  char **ptr;
  long i;
  ptr = malloc(m1 * sizeof(char *));
  if (!ptr) {
    printf("ERROR | arrayChar2D allocation failed\n");
    exit(1);
  }
  for (i = 0; i < m1; i++) {
    if (clear == 1) ptr[i] = calloc(m2, sizeof(char));
    else ptr[i] = malloc(m2 * sizeof(char));
    if (!ptr[i]) {
      printf("ERROR | arrayChar2D allocation failed\n");
      exit(1);
    }
  }
  return ptr;
}

void freeChar2D(char **ptr, long m1) {
  long i;
  if (!ptr) return;
  for (i = 0; i < m1; i++) free(ptr[i]);
  free(ptr);
}

void stop_error(const char *message) {
  printf("ERROR | %s\n", message);
  exit(1);
}

int data_line(FILE *fp, char *line, int length) {
  char *p;
  while (fgets(line, length, fp) != NULL) {
    p = line;
    while (*p != '\0' && isspace((unsigned char) * p)) p++;
    if (*p == '\0' || *p == '#') continue;
    return 1;
  }
  return 0;
}

int state_index(int sid) {
  if (sid <= 0 || sid > max_sid || state_map[sid] < 0) stop_error("invalid SID");
  return state_map[sid];
}

int species_index(int spid) {
  if (spid <= 0 || spid > max_spid || species_map[spid] < 0) stop_error("invalid SPID");
  return species_map[spid];
}

static void transfer_factors(double x, double *trans, double *psi, double *chi) {
  double ax = fabs(x);
  if (x < -700.0) stop_error("unsaturated radiative gain overflow: ray optical depth < -700");
  if (ax < 1.0e-5) {
    double x2 = x * x, x3 = x2 * x, x4 = x3 * x, x5 = x4 * x;
    *trans = 1.0 - x + 0.5 * x2 - x3 / 6.0 + x4 / 24.0 - x5 / 120.0;
    *psi = 1.0 - 0.5 * x + x2 / 6.0 - x3 / 24.0 + x4 / 120.0 - x5 / 720.0;
    *chi = 0.5 - x / 6.0 + x2 / 24.0 - x3 / 120.0 + x4 / 720.0;
    return;
  }
  if (x > 700.0) {
    *trans = 0.0;
    *psi = 1.0 / x;
    *chi = (1.0 - *psi) / x;
    return;
  }
  *trans = exp(-x);
  *psi = -expm1(-x) / x;
  *chi = (1.0 - *psi) / x;
}

static double planck_wavenumber_cm(double wn_cm, double temperature) {
  double wn_m, x;
  if (wn_cm <= 0.0 || temperature <= 0.0) return 0.0;
  wn_m = 100.0 * wn_cm;
  x = planck * light_speed * wn_m / (boltzmann * temperature);
  if (x > 700.0) return 0.0;
  return 100.0 * (2.0 * planck * light_speed * light_speed * wn_m * wn_m * wn_m) / expm1(x);
}

static void allocate_band_file_arrays(long nfile) {
  if (nfile <= 0) return;
  file_band = malloc(nfile * sizeof(int));
  file_molecule = malloc(nfile * sizeof(int));
  file_isotope = malloc(nfile * sizeof(int));
  file_iteration = malloc(nfile * sizeof(int));
  file_points = malloc(nfile * sizeof(long));
  file_fields = malloc(nfile * sizeof(int));
  file_data_offset = calloc((size_t) nfile, sizeof(off_t));
  file_freq_offset = calloc((size_t) nfile, sizeof(off_t));
  file_names = arrayChar2D(nfile, 4096, 1);
  if (!file_band || !file_molecule || !file_isotope || !file_iteration || !file_points || !file_fields || !file_data_offset || !file_freq_offset) stop_error("band-file allocation failed");
  files_allocated = nfile;
}

static int parse_ckm_band_filename(const char *name, int *mol, int *iso, int *up, int *lo, int *iter) {
  int nchar = 0;
  if (sscanf(name, "trans%d-%d-%d-%d-%d.dat%n", mol, iso, up, lo, iter, &nchar) != 5) return 0;
  if (name[nchar] != '\0') return 0;
  if (*mol <= 0 || *iso <= 0 || *up <= 0 || *lo <= 0 || *iter < 0) return 0;
  return 1;
}

static int find_ckm_band(int mol, int iso, int up, int lo) {
  long b;
  int match = -1;
  for (b = 0; b < n_bands; b++) {
    int sp;
    if (!band_separated[b]) continue;
    sp = species_index(state_species[band_upper[b]]);
    if (molecule_ids[sp] != mol) continue;
    if (isotope_ids[sp] != iso) continue;
    if (psg_level_ids[band_upper[b]] != up) continue;
    if (psg_level_ids[band_lower[b]] != lo) continue;
    if (match >= 0) stop_error("two radiative bands have the same CKM molecule/isotope/vibrational mapping");
    match = (int) b;
  }
  return match;
}

static void sort_band_files(void) {
  long i, j, best;
  off_t ot;
  int ti;
  long tn;
  char tmp[4096];
  for (i = 0; i < n_files - 1; i++) {
    best = i;
    for (j = i + 1; j < n_files; j++) {
      if (file_iteration[j] < file_iteration[best] || (file_iteration[j] == file_iteration[best] && file_molecule[j] < file_molecule[best]) || (file_iteration[j] == file_iteration[best] && file_molecule[j] == file_molecule[best] && ckbands_mode && strcmp(file_names[j], file_names[best]) < 0) || (file_iteration[j] == file_iteration[best] && file_molecule[j] == file_molecule[best] && (!ckbands_mode || !strcmp(file_names[j], file_names[best])) && file_band[j] < file_band[best]))
      best = j;
    }
    if (best == i) continue;
    ti = file_band[i];
    file_band[i] = file_band[best];
    file_band[best] = ti;
    ti = file_molecule[i];
    file_molecule[i] = file_molecule[best];
    file_molecule[best] = ti;
    ti = file_isotope[i];
    file_isotope[i] = file_isotope[best];
    file_isotope[best] = ti;
    ti = file_iteration[i];
    file_iteration[i] = file_iteration[best];
    file_iteration[best] = ti;
    tn = file_points[i];
    file_points[i] = file_points[best];
    file_points[best] = tn;
    ti = file_fields[i];
    file_fields[i] = file_fields[best];
    file_fields[best] = ti;
    ot = file_data_offset[i];
    file_data_offset[i] = file_data_offset[best];
    file_data_offset[best] = ot;
    ot = file_freq_offset[i];
    file_freq_offset[i] = file_freq_offset[best];
    file_freq_offset[best] = ot;
    strcpy(tmp, file_names[i]);
    strcpy(file_names[i], file_names[best]);
    strcpy(file_names[best], tmp);
  }
}

static int ckband_name(const char *name, const char *suffix, int *mol, int *iso) {
  char ending[64], *tail;
  long number;
  int n = 0;
  if (strncmp(name, "ckbands-", 8) || sscanf(name + 8, "%d%n", mol, &n) != 1 || *mol <= 0 || n <= 0) return 0;
  tail = (char *) name + 8 + n;
  *iso = 0;
  if (*tail == '-') {
    number = strtol(tail + 1, &tail, 10);
    if (number <= 0 || number > 999) return 0;
    *iso = (int) number;
  }
  if (snprintf(ending, sizeof(ending), "%s.dat", suffix) >= (int) sizeof(ending)) stop_error("CKM suffix too long");
  return strcmp(tail, ending) == 0;
}

/*
 * Filename collision regime resolution: for each molecule/isotope filename,
 * use ckbands-XX[-ISO]<suffix>.dat when present; otherwise use
 * ckbands-XX[-ISO].dat.  Source and interpolated directories use the same
 * rule. A file's existence, not its record content, determines precedence:
 * if a preferred file omits a database band, the strict band audit fails.
 */ static int ckband_selected(const char *directory, const char *name, const char *suffix, int *mol, int *iso) {
  char wanted[4096];
  struct stat info;
  size_t n;
  if (ckband_name(name, suffix, mol, iso)) return 1;
  if (!ckband_name(name, "", mol, iso)) return 0;
  if (!suffix[0]) return 1;
  n = strlen(name);
  if (n < 4 || strcmp(name + n - 4, ".dat")) return 0;
  if (snprintf(wanted, sizeof(wanted), "%s/%.*s%s.dat", directory, (int)(n - 4), name, suffix) >= (int)sizeof(wanted))
    stop_error("CKM preferred filename path too long");
  if (stat(wanted, &info) == 0) {
    if (!S_ISREG(info.st_mode)) stop_error("CKM preferred path is not a regular file");
    return 0; /* suffixed file exists: do not mix regimes */
  }
  if (errno != ENOENT) stop_error("cannot stat CKM preferred path");
  return 1; /* no suffixed counterpart: use the unsuffixed file */
}

static double *ckbands_weights(long k, const double *freq, long npts) {
  long p;
  double *weights, wn, value;
  off_t base;
  if (!ckbands_mode) return NULL;
  if (k < 0 || k >= n_files) stop_error("invalid ckbands record index");
  base = file_freq_offset[k];
  if (base < 0 || (uintmax_t) base + 16U * (size_t) npts > ckbands_size) stop_error("ckbands quadrature exceeds memory");
  weights = array1D(npts, 0);
  for (p = 0; p < npts; p++) {
    memcpy(&wn, ckbands_data + (size_t) base + 16U * (size_t) p, 8);
    memcpy(&value, ckbands_data + (size_t) base + 16U * (size_t) p + 8, 8);
    if (!isfinite(wn) || !isfinite(value) || !(value > 0) || fabs(wn - freq[p]) > 1e-11 * fmax(1.0, fabs(freq[p]))) stop_error("ckbands quadrature mismatch");
    weights[p] = value;
  }
  return weights;
}

static double *read_band_frequency(long k) {
  FILE *fp;
  double *freq;
  long npts, i;
  if (k < 0 || k >= n_files) stop_error("invalid band-frequency index");
  npts = file_points[k];
  if (npts < 2) stop_error("cannot read frequency from empty band file");
  freq = array1D(npts, 0);
  if (ckbands_mode) {
    off_t base = file_freq_offset[k];
    if (base < 0 || (uintmax_t) base + 16U * (size_t) npts > ckbands_size) stop_error("ckbands window frequencies not in memory");
    for (i = 0; i < npts; i++) memcpy(&freq[i], ckbands_data + (size_t) base + 16U * (size_t) i, sizeof(double));
  } else {
    fp = fopen(file_names[k], "rb");
    if (!fp) stop_error("cannot open band file for frequency grid");
    if (fread(freq, sizeof(double), npts, fp) != (size_t) npts) stop_error("cannot read band frequency grid");
    fclose(fp);
  }
  for (i = 1; i < npts; i++)
  if (!ckbands_mode && freq[i] <= freq[i - 1]) stop_error("band frequency grid is not increasing");
  return freq;
}

static void spectral_band_coeff(long lev, int upper, int lower, double wn_cm, double sigma_pure, double *k_abs, double *k_stim, double *e_up, double *a_per_wn) {
  int sp = species_index(state_species[upper]);
  double niso = density_total[lev][sp], fl, fu, x, stim, one, B, eph;
  *k_abs = 0.0;
  *k_stim = 0.0;
  *e_up = 0.0;
  *a_per_wn = 0.0;
  if (sigma_pure <= 0.0) return;
  if (niso <= tiny) stop_error("positive explicit-band opacity for zero isotopologue density");
  fl = lte_population[lev][lower] / niso;
  fu = lte_population[lev][upper] / niso;
  if (!(fl > 0.0) || !(fu > 0.0) || !isfinite(fl) || !isfinite(fu)) stop_error("invalid LTE vibrational fractions in radiative decomposition");
  x = c2 * wn_cm / temperature_all[lev];
  if (!(x > 0.0) || !isfinite(x)) stop_error("invalid photon Boltzmann factor in radiative decomposition");
  stim = (x > 700.0) ? 0.0 : exp(-x);
  one = (x > 700.0) ? 1.0 : -expm1(-x);
  if (!(one > 0.0) || !isfinite(one)) stop_error("invalid spectral stimulated-emission factor");
  B = planck_wavenumber_cm(wn_cm, temperature_all[lev]);
  eph = planck * light_speed * (100.0 * wn_cm);
  if (!(eph > 0.0) || !isfinite(eph)) stop_error("invalid spectral photon energy");
  *k_abs = sigma_pure;
  *k_stim = sigma_pure * (fl / fu) * stim;
  *e_up = sigma_pure * (fl / fu) * one * B;
  *a_per_wn = 4.0 * pi * 100.0 * (*e_up) / eph * 1.0e-6;
  if (!isfinite(*k_abs) || !isfinite(*k_stim) || !isfinite(*e_up) || !isfinite(*a_per_wn) || *k_abs < 0.0 || *k_stim < 0.0 || *e_up < 0.0 || *a_per_wn < 0.0) stop_error("non-finite radiative kernel from explicit-band opacity");
}

static void zero_radiative_operator(void) {
  long i, b;
  for (i = 0; i < n_layers; i++)
  for (b = 0; b < n_bands; b++) {
    radiative_net[i][b] = 0.0;
    radiative_diffuse[i][b] = 0.0;
    radiative_solar[i][b] = 0.0;
    radiative_up[i][b] = 0.0;
    radiative_up_diffuse[i][b] = 0.0;
    radiative_up_solar[i][b] = 0.0;
    radiative_stim[i][b] = 0.0;
    radiative_stim_diffuse[i][b] = 0.0;
    radiative_stim_solar[i][b] = 0.0;
    radiative_down[i][b] = 0.0;
    radiative_einstein[i][b] = 0.0;
    tau_total_max[i][b] = 0.0;
    tau_total_min[i][b] = 0.0;
    tau_band_max[i][b] = 0.0;
    tau_band_min[i][b] = 0.0;
  }
}

static void build_window_worklist(void) {
  long begin = 0, end, w = 0;
  free(window_offset);
  window_offset = NULL;
  n_window_work = 0;
  while (begin < n_files) {
    end = begin + 1;
    while (end < n_files && file_iteration[end] == file_iteration[begin] && (ckbands_mode || (file_molecule[end] == file_molecule[begin] && !strcmp(file_names[end], file_names[begin])))) end++;
    n_window_work++;
    begin = end;
  }
  if (!n_window_work) return;
  window_offset = malloc((size_t)(n_window_work + 1) * sizeof(long));
  if (!window_offset) stop_error("window index allocation failed");
  begin = 0;
  while (begin < n_files) {
    end = begin + 1;
    while (end < n_files && file_iteration[end] == file_iteration[begin] && (ckbands_mode || (file_molecule[end] == file_molecule[begin] && !strcmp(file_names[end], file_names[begin])))) end++;
    window_offset[w++] = begin;
    begin = end;
  }
  window_offset[w] = n_files;
  if (ckbands_mode) {
    static int announced = 0;
    if (!announced) {
      long mixed = 0, q;
      for (q = 0; q < n_window_work; q++) {
        long first = window_offset[q], last = window_offset[q + 1], k;
        for (k = first + 1; k < last; k++) if (file_molecule[k] != file_molecule[first]) { mixed++; break; }
      }
      printf("CKM mixture : %ld spectral windows; %ld cross-molecule windows; shared g-index total extinction (approximation)\n", n_window_work, mixed);
      announced = 1;
    }
  }
}

static double ***read_opacity_chunk(const int *fds, long begin, long nfile, long p0, long nblock) {
  long j, i;
  double ***ptr;
  if (nfile <= 0 || nblock <= 0 || n_layers <= 0) stop_error("invalid opacity-chunk dimensions");
  if ((size_t) nfile > SIZE_MAX / (size_t) n_layers || (size_t) nblock > SIZE_MAX / ((size_t) nfile * (size_t) n_layers) / sizeof(double)) stop_error("opacity chunk size overflow");
  ptr = array3D(nfile, n_layers, nblock, 0);
  for (j = 0; j < nfile; j++) {
    long npts = file_points[begin + j];
    int stored_fields = file_fields[begin + j];
    if (p0 < 0 || p0 + nblock > npts) stop_error("opacity chunk out of bounds");
    for (i = 0; i < n_layers; i++) {
      char *dest = (char *) ptr[j][i];
      size_t remaining = (size_t) nblock * sizeof(double);
      off_t offset = ckbands_mode ? file_data_offset[begin + j] + ((off_t) i * npts + p0) * (off_t) sizeof(double) : (off_t)((1LL + i * (long long) stored_fields) * (long long) npts + p0) * (off_t) sizeof(double);
      if (ckbands_mode) {
        if (offset < 0 || (uintmax_t) offset + remaining > ckbands_size) stop_error("ckbands opacity chunk exceeds in-memory file");
        memcpy(dest, ckbands_data + (size_t) offset, remaining);
      } else {
        while (remaining > 0) {
          ssize_t got = pread(fds[j], dest, remaining, offset);
          if (got < 0 && errno == EINTR) continue;
          if (got <= 0) {
            fprintf(stderr, "ERROR | opacity read file=%s offset=%lld bytes=%zu errno=%d\n", file_names[begin + j],(long long) offset, remaining, errno);
            stop_error("cannot read spectral opacity chunk");
          }
          dest += got;
          offset += (off_t) got;
          remaining -= (size_t) got;
        }
      }
    }
  }
  return ptr;
}

static int passive_in_window(long b, long w) {
  return w >= 0 && (passive_window[b] == w || passive_window_blue[b] == w);
}

static void passive_profiles(long b, long lev, double wn, double *abs, double *em) {
  double delta=wn-passive_center[b], z=delta/passive_sigma[b];
  *abs=*em=0.0;
  if (fabs(z)>4.0) return;
  double g=exp(-0.5*z*z), x=c2*delta/temperature_all[lev];
  if (delta<=0.0) {
    *em=g*passive_red_norm[b][lev];
    *abs=*em*exp(x);
  } else {
    *abs=g*passive_blue_norm[b][lev];
    *em=*abs*exp(-x);
  }
}

// Assign omitted radiative bands to spectral windows.
static void prepare_passive_bands(void) {
  long b,w,p;
  if (passive_window) return;
  passive_window = malloc((size_t)n_bands * sizeof(int));
  passive_window_blue = malloc((size_t)n_bands * sizeof(int));
  passive_center = array1D(n_bands, 1);
  passive_sigma = array1D(n_bands, 1);
  passive_red_norm = array2D(n_bands,n_layers,1);
  passive_blue_norm = array2D(n_bands,n_layers,1);
  double *red_support=array1D(n_bands,1), *blue_support=array1D(n_bands,1);
  if (!passive_window || !passive_window_blue) stop_error("passive band allocation failed");
  for (b=0; b<n_bands; b++) {
    passive_window[b] = band_active[b] ? -2 : -1;
    passive_window_blue[b] = -1;
    if (band_active[b]) continue;
    passive_center[b] = state_energy[band_upper[b]] - state_energy[band_lower[b]];
    if (!(passive_center[b] > 0.0)) stop_error("passive band has invalid frequency");
    passive_sigma[b] = fmax(passive_floor_sigma_cm, passive_fractional_sigma * passive_center[b]);
  }
  for (w=0; w<n_window_work; w++) {
    long k=window_offset[w], n=file_points[k];
    double *wn=read_band_frequency(k), *wt=ckbands_weights(k,wn,n);
    for (b=0; b<n_bands; b++) if (!band_active[b]) {
      double red=0.0, blue=0.0;
      for (p=0; p<n; p++) {
        double z=(wn[p]-passive_center[b])/passive_sigma[b];
        double q=wt ? wt[p] : (p==0 ? 0.5*(wn[1]-wn[0]) : p==n-1 ? 0.5*(wn[n-1]-wn[n-2]) : 0.5*(wn[p+1]-wn[p-1]));
        if (fabs(z)>4.0 || q<=0.0) continue;
        if (z<=0.0) red+=q*exp(-0.5*z*z); else blue+=q*exp(-0.5*z*z);
      }
      if (red>red_support[b]) { red_support[b]=red; passive_window[b]=(int)w; }
      if (blue>blue_support[b]) { blue_support[b]=blue; passive_window_blue[b]=(int)w; }
    }
    free(wt); free(wn);
  }
  long supported=0, vacuum=0;
  double worst_tau=0.0;
  int worst_bid=0;
  for (b=0; b<n_bands; b++) if (!band_active[b]) {
    int up=band_upper[b], lo=band_lower[b], pw=passive_window[b], bw=passive_window_blue[b];
    double ratio=state_degeneracy[up]/state_degeneracy[lo], max_tau=0.0;
    if (pw<0 || bw<0) {
      passive_window[b]=passive_window_blue[b]=-1;
      vacuum++;
      double freq=passive_center[b], phi=1.0/(passive_sigma[b]*sqrt(2*pi));
      double occ=1.0/(200.0*planck*light_speed*light_speed*pow(100.0*freq,3.0));
      double kstim=band_Aul[b]*phi*occ*(planck*light_speed)*freq/(4*pi*1.0e-6);
      for (long lev=0;lev<n_layers;lev++) {
        double dtau=kstim*(ratio*lte_population[lev][lo]-lte_population[lev][up])*cell_thickness[lev]*100.0;
        if (!isfinite(dtau)) stop_error("non-finite estimated passive opacity");
        if (dtau>max_tau) max_tau=dtau;
      }
    } else {
      long nw=(pw==bw ? 1 : 2), np[2];
      int ws[2]={pw,bw};
      double *wn[2]={NULL,NULL}, *wt[2]={NULL,NULL};
      supported++;
      for (long j=0;j<nw;j++) {
        long k=window_offset[ws[j]];
        np[j]=file_points[k]; wn[j]=read_band_frequency(k); wt[j]=ckbands_weights(k,wn[j],np[j]);
      }
      for (long lev=0;lev<n_layers;lev++) {
        double wr=0.0, wb=0.0, dr=0.0, db=0.0;
        for (long j=0;j<nw;j++) for (p=0;p<np[j];p++) {
          double delta=wn[j][p]-passive_center[b], z=delta/passive_sigma[b];
          double q=wt[j] ? wt[j][p] : (p==0 ? 0.5*(wn[j][1]-wn[j][0]) : p==np[j]-1 ? 0.5*(wn[j][p]-wn[j][p-1]) : 0.5*(wn[j][p+1]-wn[j][p-1]));
          if (fabs(z)>4.0 || q<=0.0) continue;
          double g=q*exp(-0.5*z*z), d=-expm1(-c2*fabs(delta)/temperature_all[lev]);
          if (delta<=0.0) { wr+=g; dr+=g*d; } else { wb+=g; db+=g*d; }
        }
        // Both profile integrals equal one; their ratio is exp(c2*(wn-center)/T).
        double norm=wr*db+(wb-db)*dr;
        if (!(norm>0.0) || !isfinite(norm)) stop_error("invalid passive profile normalization");
        passive_red_norm[b][lev]=db/norm;
        passive_blue_norm[b][lev]=dr/norm;
        for (long j=0;j<nw;j++) for (p=0;p<np[j];p++) {
          double freq=wn[j][p], pa, pe;
          passive_profiles(b,lev,freq,&pa,&pe);
          double occ=1.0/(200.0*planck*light_speed*light_speed*pow(100.0*freq,3.0));
          double k=band_Aul[b]*occ*(planck*light_speed)*freq/(4*pi*1.0e-6);
          double dtau=k*(ratio*pa*lte_population[lev][lo]-pe*lte_population[lev][up])*cell_thickness[lev]*100.0;
          if (!isfinite(dtau)) stop_error("non-finite estimated passive opacity");
          if (dtau>max_tau) max_tau=dtau;
        }
      }
      for (long j=0;j<nw;j++) { free(wn[j]); free(wt[j]); }
    }
    if(max_tau>worst_tau) {worst_tau=max_tau;worst_bid=band_ids[b];}
  }
  free(red_support); free(blue_support);
  printf("Passive RT  : %ld CKM-background | %ld boundary-only; maximum estimated layer tau %.3e (BID %d)\n",supported,vacuum,worst_tau,worst_bid);
}

// Passive-band emissivity; extinction remains CKM-only.
static double passive_emission_per_population(long b, long w, long lev, double wn) {
  double pa, pe;
  if (!passive_in_window(b,w)) return 0.0;
  passive_profiles(b,lev,wn,&pa,&pe);
  return band_Aul[b]*pe*(planck*light_speed*(100.0*wn))*(1.0e4/(4.0*pi));
}

// Passive radiative transition in the shared Curtis operator.
static void passive_point(long tid, long window, double wn, double spectral_weight, const double *jmean, const double *beamavg, const double *jexp, double **K, double **beup, long nfile, long first_record, const double *pathcm, double *A, double *rhs, double *maxbase) {
  double gross, q, rel;
  long b,i,c,l;
  double photon_scale = 1.0 / (200.0*planck*light_speed*light_speed*pow(100.0*wn,3.0));
  for (b=0; b<n_bands; b++) if (passive_in_window(b,window)) {
    double z=(wn-passive_center[b])/passive_sigma[b];
    double ratio;
    int up=band_upper[b], lo=band_lower[b];
    if (fabs(z)>4.0) continue;
    ratio = state_degeneracy[up]/state_degeneracy[lo];
    int sp = species_index(state_species[up]);
    double dnu = state_energy[up] - state_energy[lo];
    double solar_factor = (molecule_ids[sp] == 5) ? ((dnu > 2000.0 && dnu < 2200.0) ? (isotope_ids[sp] == 1 ? 0.70 : 0.95) : (dnu > 4100.0 && dnu < 4300.0) ? 0.95 : 1.0) : 1.0;
    for (i=0; i<n_layers; i++) {
      double pa, pe;
      passive_profiles(b,i,wn,&pa,&pe);
      double a=band_Aul[b]*spectral_weight*pe, aa=band_Aul[b]*spectral_weight*pa;
      double nd=jmean[i]*photon_scale, ns=solar_factor*beamavg[i]*photon_scale/(4.0*pi);
      double ud=aa*ratio*nd, us=aa*ratio*ns, sd=a*nd, ss=a*ns;
      double nlo=population_all[i][lo], nup=population_all[i][up];
      thread_up_diffuse[tid][i][b] += ud;
      thread_up_solar[tid][i][b] += us;
      thread_up[tid][i][b] += ud+us;
      thread_stim_diffuse[tid][i][b] += sd;
      thread_stim_solar[tid][i][b] += ss;
      thread_stim[tid][i][b] += sd+ss;
      thread_einstein[tid][i][b] += a;
      thread_diffuse[tid][i][b] += nlo*ud-nup*(sd+a);
      thread_solar[tid][i][b] += nlo*us-nup*ss;
      thread_net[tid][i][b] += nlo*(ud+us)-nup*(sd+ss+a);
      if (A) {
        long rowlo=i*n_states+lo, rowup=i*n_states+up;
        long collo=i*n_states+lo, colup=i*n_states+up;
        double nconst=(jmean[i]-jexp[i])*photon_scale;
        double qconst=nlo*aa*ratio*(nconst+ns), down=a+sd+ss;
        double upward=ud+us;
        double qaff=qconst-nup*down;
        /* Frozen-transmittance, first-order absorption in the lower population.
         * The old upper-emissivity response is retained. Subtract the
         * lower-state Taylor term from the affine RHS so A*n-rhs is exactly
         * unchanged at population_all (the formal-rate base state). */
        rhs[rowlo]+=qconst-nlo*upward;
        rhs[rowup]-=qconst-nlo*upward;
        A[rowlo*curtis_nunknown+collo]-=upward;
        A[rowup*curtis_nunknown+collo]+=upward;
        A[rowlo*curtis_nunknown+colup]+=down;
        A[rowup*curtis_nunknown+colup]-=down;
        for (c=0;c<nfile;c++) {
          int srcup=band_upper[file_band[first_record+c]];
          for (l=0;l<n_layers;l++) {
            double coef=nlo*aa*ratio*photon_scale*K[i][l]*beup[c][l]*pathcm[l];
            long col=l*n_states+srcup;
            if (coef == 0.0) continue;
            A[rowlo*curtis_nunknown+col]-=coef;
            A[rowup*curtis_nunknown+col]+=coef;
            qaff+=coef*population_all[l][srcup];
          }
        }
        for(long pb=0;pb<n_bands;pb++) if(passive_in_window(pb,window)) {
          int srcup=band_upper[pb];
          for(l=0;l<n_layers;l++) {
            double pe=passive_emission_per_population(pb,window,l,wn);
            if(pe==0.0)continue;
            double coef=nlo*aa*ratio*photon_scale*K[i][l]*pe*pathcm[l];
            long col=l*n_states+srcup;
            if(coef==0.0)continue;
            A[rowlo*curtis_nunknown+col]-=coef;
            A[rowup*curtis_nunknown+col]+=coef;
            qaff+=coef*population_all[l][srcup];
          }
        }
        gross = fabs(nlo*(ud+us))+fabs(nup*(sd+ss+a));
        q = nlo*(ud+us)-nup*(sd+ss+a);
        rel = fabs(qaff-q)/fmax(1.0,gross);
        if (rel > *maxbase) *maxbase=rel;
      }
    }
  }
}

/* Bands completely outside CKM spectral coverage see only surface/space/solar
 * boundary radiation. No spurious nearest-window overlap is introduced. */
static void passive_vacuum(double *A, double *rhs) {
  long b,i;
  for (b=0;b<n_bands;b++) if (passive_window[b]==-1) {
    int up=band_upper[b],lo=band_lower[b];
    double wn=passive_center[b], a=band_Aul[b];
    int sp = species_index(state_species[up]);
    double dnu = state_energy[up] - state_energy[lo];
    double solar_factor = (molecule_ids[sp] == 5) ? ((dnu > 2000.0 && dnu < 2200.0) ? (isotope_ids[sp] == 1 ? 0.70 : 0.95) : (dnu > 4100.0 && dnu < 4300.0) ? 0.95 : 1.0) : 1.0;
    double scale=1.0/(200.0*planck*light_speed*light_speed*pow(100.0*wn,3.0));
    double jd=0.5*(surface_emissivity*planck_wavenumber_cm(wn,surface_temperature) +planck_wavenumber_cm(wn,space_temperature));
    double js=(thread_mu0>0.0) ? pi*planck_wavenumber_cm(wn,star_temperature)*thread_solar_dilution : 0.0;
    double nd=jd*scale, ns=solar_factor*js*scale/(4.0*pi), ratio=state_degeneracy[up]/state_degeneracy[lo];
    double ud=a*ratio*nd,us=a*ratio*ns,sd=a*nd,ss=a*ns;
    for(i=0;i<n_layers;i++) {
      double nlo=population_all[i][lo],nup=population_all[i][up];
      radiative_up_diffuse[i][b]+=ud; radiative_up_solar[i][b]+=us;
      radiative_up[i][b]+=ud+us;
      radiative_stim_diffuse[i][b]+=sd; radiative_stim_solar[i][b]+=ss;
      radiative_stim[i][b]+=sd+ss; radiative_einstein[i][b]+=a;
      radiative_diffuse[i][b]+=nlo*ud-nup*(sd+a);
      radiative_solar[i][b]+=nlo*us-nup*ss;
      radiative_net[i][b]+=nlo*(ud+us)-nup*(sd+ss+a);
      if(A) {
        long rowlo=i*n_states+lo,rowup=i*n_states+up;
        long collo=i*n_states+lo,colup=i*n_states+up;
        double upward=ud+us,upq=nlo*upward,down=a+sd+ss;
        /* Keep the old-population residual; differentiate upward absorption
         * explicitly with respect to the lower-state population. */
        rhs[rowlo]+=upq-nlo*upward; rhs[rowup]-=upq-nlo*upward;
        A[rowlo*curtis_nunknown+collo]-=upward;
        A[rowup*curtis_nunknown+collo]+=upward;
        A[rowlo*curtis_nunknown+colup]+=down;
        A[rowup*curtis_nunknown+colup]-=down;
      }
    }
  }
}

static void *radiative_window_worker(void *arg) {
  static const double mu[8] = { 0.0198550717512319, 0.1016667612931866, 0.2372337950418355, 0.4082826787521751, 0.5917173212478249, 0.7627662049581645, 0.8983332387068134, 0.9801449282487681 };
  static const double ray_w[8] = { 0.0506142681451881, 0.1111905172266872, 0.1568533229389436, 0.1813418916891809, 0.1813418916891809, 0.1568533229389436, 0.1111905172266872, 0.0506142681451881 };
  double *j_dtau, *j_etau, j_lower_i, j_upper_i, *j_jmean;
  long j_nlay, ray_i;
  int m;
  long compare_p;
  long tid = (long)(intptr_t) arg, w, begin, end, k, j, p, i, npts, nfile, p0, p1, nblock;
  int *fds;
  double *grid, *weights, *dtau, *etau, *jmean, *beamavg, ***kaps, qformal_pt, qrate_pt, gross_pt, err, scale;
  for (;;) {
    pthread_mutex_lock(&window_mutex);
    w = next_window++;
    pthread_mutex_unlock(&window_mutex);
    if (w >= n_window_work) break;
    begin = window_offset[w];
    end = window_offset[w + 1];
    nfile = end - begin;
    npts = file_points[begin];
    grid = read_band_frequency(begin);
    weights = ckbands_weights(begin, grid, npts);
    fds = ckbands_mode ? NULL : malloc((size_t) nfile * sizeof(int));
    if (!ckbands_mode && !fds) stop_error("window opacity descriptor allocation failed");
    for (j = 0; j < nfile; j++) {
      double *wnj;
      k = begin + j;
      if (file_points[k] != npts) stop_error("NLTE bands sharing one CKM window have different point counts");
      wnj = read_band_frequency(k);
      /* CKM centroids are independently opacity-ranked for each molecule.
         Their differences are expected; matched g indices are an approximation.
         Common physical frequency grids are still required for LBL. */ if (!ckbands_mode) for (compare_p = 0; compare_p < npts; compare_p++)
        if (fabs(wnj[compare_p] - grid[compare_p]) > 1.0e-11 * fmax(1.0, fmax(fabs(wnj[compare_p]), fabs(grid[compare_p]))))
          stop_error("NLTE bands sharing one LBL window have different frequency grids");
      free(wnj);
      if (!ckbands_mode) {
        fds[j] = open(file_names[k], O_RDONLY);
        if (fds[j] < 0) stop_error("cannot open window opacity for chunked reading");
      }
    }
    dtau = array1D(n_layers, 0);
    etau = array1D(n_layers, 0);
    jmean = array1D(n_layers, 0);
    beamavg = array1D(n_layers, 1);
    for (p0 = 0; p0 < npts; p0 += chunk_size) {
      p1 = p0 + chunk_size;
      if (p1 > npts) p1 = npts;
      nblock = p1 - p0;
      kaps = read_opacity_chunk(fds, begin, nfile, p0, nblock);
      for (p = p0; p < p1; p++) {
        double weight = weights ? weights[p] : (p == 0 ? 0.5 * (grid[1] - grid[0]) : p == npts - 1 ? 0.5 * (grid[npts - 1] - grid[npts - 2]) : 0.5 * (grid[p + 1] - grid[p - 1])), wn_cm = grid[p], eph, lower_I, upper_I, f0 = 0.0;
        if (weight <= 0.0 || wn_cm <= 0.0) continue;
        eph = planck * light_speed * (100.0 * wn_cm);
        if (!(eph > 0.0) || !isfinite(eph)) stop_error("invalid photon energy in radiative window");
        for (i = 0; i < n_layers; i++) {
          dtau[i] = 0.0;
          etau[i] = 0.0;
          beamavg[i] = 0.0;
        }
        for (j = 0; j < nfile; j++) {
          int b = file_band[begin + j], up = band_upper[b], lo = band_lower[b];
          double refab = band_abundance[b];
          if (!(refab > 0.0)) stop_error("invalid input opacity reference abundance");
          for (i = 0; i < n_layers; i++) {
            double sigma, factor, kabs, kstim, eup, apw, taut, etaut, path_cm;
            factor = inv_avogadro / refab;
            path_cm = cell_thickness[i] * 100.0;
            sigma = kaps[j][i][p - p0] * factor;
            if (!isfinite(sigma) || sigma < 0.0) stop_error("invalid opacity");
            spectral_band_coeff(i, up, lo, wn_cm, sigma, &kabs, &kstim, &eup, &apw);
            if (kabs == 0.0 && kstim == 0.0 && eup == 0.0) continue;
            taut = (kabs * population_all[i][lo] - kstim * population_all[i][up]) * path_cm;
            etaut = eup * population_all[i][up] * path_cm;
            if (!isfinite(taut) || !isfinite(etaut) || etaut < 0.0) stop_error("invalid signed target extinction/emissivity");
            dtau[i] += taut;
            etau[i] += etaut;
            if (taut > thread_tau_total_max[tid][i][b]) thread_tau_total_max[tid][i][b] = taut;
            if (taut < thread_tau_total_min[tid][i][b]) thread_tau_total_min[tid][i][b] = taut;
          }
        }
        /* Omitted transitions add radiative emissivity, never opacity. */
        for (long pb=0; pb<n_bands; pb++) if (passive_in_window(pb,w)) {
          int sup=band_upper[pb];
          for (i=0;i<n_layers;i++) etau[i]+=passive_emission_per_population(pb,w,i,wn_cm)*population_all[i][sup]*cell_thickness[i]*100.0;
        }
        for (j = 0; j < nfile; j++) {
          int b = file_band[begin + j];
          for (i = 0; i < n_layers; i++) {
            if (dtau[i] > thread_tau_band_max[tid][i][b]) thread_tau_band_max[tid][i][b] = dtau[i];
            if (dtau[i] < thread_tau_band_min[tid][i][b]) thread_tau_band_min[tid][i][b] = dtau[i];
          }
        }
        lower_I = surface_emissivity * planck_wavenumber_cm(wn_cm, surface_temperature);
        upper_I = planck_wavenumber_cm(wn_cm, space_temperature);
        j_dtau = dtau;
        j_etau = etau;
        j_nlay = n_layers;
        j_lower_i = lower_I;
        j_upper_i = upper_I;
        j_jmean = jmean;

        for (ray_i = 0; ray_i < j_nlay; ray_i++) j_jmean[ray_i] = 0.0;
        for (m = 0; m < 8; m++) {
          double raymu = mu[m], I = j_lower_i;
          for (ray_i = 0; ray_i < j_nlay; ray_i++) {
            double tr, psi, chi, x = j_dtau[ray_i] / raymu, avg;
            transfer_factors(x, &tr, &psi, &chi);
            avg = I * psi + (j_etau[ray_i] / raymu) * chi;
            I = I * tr + (j_etau[ray_i] / raymu) * psi;
            if (!isfinite(I) || !isfinite(avg) || I < -1.0e-12 || avg < -1.0e-12) stop_error("non-finite/negative intensity in signed radiative-transfer kernel");
            j_jmean[ray_i] += 0.5 * ray_w[m] * fmax(avg, 0.0);
          }
          I = j_upper_i;
          for (ray_i = j_nlay; ray_i--> 0;) {
            double tr, psi, chi, x = j_dtau[ray_i] / raymu, avg;
            transfer_factors(x, &tr, &psi, &chi);
            avg = I * psi + (j_etau[ray_i] / raymu) * chi;
            I = I * tr + (j_etau[ray_i] / raymu) * psi;
            if (!isfinite(I) || !isfinite(avg) || I < -1.0e-12 || avg < -1.0e-12) stop_error("non-finite/negative intensity in signed radiative-transfer kernel");
            j_jmean[ray_i] += 0.5 * ray_w[m] * fmax(avg, 0.0);
          }
        }

        if (airmass >= 1.0 && thread_mu0 > 0.0) {
          double beam;
          f0 = pi * planck_wavenumber_cm(wn_cm, star_temperature) * thread_solar_dilution;
          beam = f0;
          for (i = n_layers; i--> 0;) {
            double tr, psi, chi, x = dtau[i] / thread_mu0;
            (void) chi;
            transfer_factors(x, &tr, &psi, &chi);
            beamavg[i] = beam * psi;
            beam *= tr;
            if (!isfinite(beamavg[i]) || !isfinite(beam) || beamavg[i] < 0.0 || beam < 0.0) stop_error("invalid direct-solar beam in signed transfer");
          }
        }
        for (j = 0; j < nfile; j++) {
          int b = file_band[begin + j], up = band_upper[b], lo = band_lower[b];
          double refab = band_abundance[b];
          int sp = species_index(state_species[up]);
          double dnu = state_energy[up] - state_energy[lo];
          double solar_factor = (molecule_ids[sp] == 5) ? ((dnu > 2000.0 && dnu < 2200.0) ? (isotope_ids[sp] == 1 ? 0.70 : 0.95) : (dnu > 4100.0 && dnu < 4300.0) ? 0.95 : 1.0) : 1.0;
          for (i = 0; i < n_layers; i++) {
            double solar_beam = solar_factor * beamavg[i];
            double sigma, factor, kabs, kstim, eup, apw, phabs, phstim, phfactor, ph_em, qdiff_photon, qsol_photon, rupdiff, rupsol, rstimdiff, rstimsol, asp;
            factor = inv_avogadro / refab;
            sigma = kaps[j][i][p - p0] * factor;
            if (!isfinite(sigma) || sigma < 0.0) stop_error("invalid opacity");
            spectral_band_coeff(i, up, lo, wn_cm, sigma, &kabs, &kstim, &eup, &apw);
            phabs = kabs / wn_cm;
            phstim = kstim / wn_cm;
            ph_em = apw / (4.0 * pi * 1.0e-6 / (planck * light_speed));
            if (kabs == 0.0 && kstim == 0.0 && eup == 0.0) continue;
            phfactor = weight * 1.0e-6 / (planck * light_speed);
            qdiff_photon = 4.0 * pi * phfactor * ((phabs * population_all[i][lo] - phstim * population_all[i][up]) * jmean[i] - ph_em * population_all[i][up]);
            qsol_photon = phfactor * (phabs * population_all[i][lo] - phstim * population_all[i][up]) * solar_beam;
            rupdiff = 4.0 * pi * phabs * jmean[i] * phfactor;
            rupsol = phabs * solar_beam * phfactor;
            rstimdiff = 4.0 * pi * phstim * jmean[i] * phfactor;
            rstimsol = phstim * solar_beam * phfactor;
            asp = apw * weight;
            qformal_pt = qdiff_photon + qsol_photon;
            qrate_pt = population_all[i][lo] * (rupdiff + rupsol)
            -population_all[i][up] * (rstimdiff + rstimsol + asp);
            gross_pt = fabs(population_all[i][lo] * (rupdiff + rupsol))
            +fabs(population_all[i][up] * (rstimdiff + rstimsol + asp));
            err = fabs(qformal_pt - qrate_pt);
            scale = fmax(1.0, gross_pt);
            if (err / scale > 5.0e-11) {
              printf("Pointwise radiative identity failure z=%.3f km BID=%d wn=%.9f: " "formal=%.12e rates=%.12e gross=%.12e rel_gross=%.3e\n", altitude[i], band_ids[b], wn_cm, qformal_pt, qrate_pt, gross_pt, err / scale);
              stop_error("pointwise formal-transfer and molecular-rate kernels disagree");
            }
            thread_diffuse[tid][i][b] += qdiff_photon;
            thread_solar[tid][i][b] += qsol_photon;
            thread_net[tid][i][b] += qdiff_photon + qsol_photon;
            thread_up_diffuse[tid][i][b] += rupdiff;
            thread_up_solar[tid][i][b] += rupsol;
            thread_up[tid][i][b] += rupdiff + rupsol;
            thread_stim_diffuse[tid][i][b] += rstimdiff;
            thread_stim_solar[tid][i][b] += rstimsol;
            thread_stim[tid][i][b] += rstimdiff + rstimsol;
            thread_einstein[tid][i][b] += asp;
          }
        }
        passive_point(tid, w, wn_cm, weight, jmean, beamavg, NULL, NULL, NULL, 0, 0, NULL, NULL, NULL, NULL);
      }
      free3D(kaps, nfile, n_layers);
    }
    if (!ckbands_mode) for (j = 0; j < nfile; j++) close(fds[j]);
    free(fds);
    free(weights);
    free(grid);
    free(dtau);
    free(etau);
    free(jmean);
    free(beamavg);
  }
  return NULL;
}

static void validate_radiative_rate_identity(void) {
  long i, b, worstg_i = -1, worstg_b = -1;
  double maxgrossrel = 0.0;
  for (i = 0; i < n_layers; i++) for (b = 0; b < n_bands; b++) {
    double nlo = population_all[i][band_lower[b]], nup = population_all[i][band_upper[b]], up = nlo * radiative_up[i][b], stim = nup * radiative_stim[i][b], spont = nup * radiative_einstein[i][b], qrate = up - stim - spont;
    double qformal = radiative_net[i][b], absd = fabs(qrate - qformal), gross = fabs(up) + fabs(stim) + fabs(spont), grossrel = absd / fmax(1.0, gross);
    if (grossrel > maxgrossrel) {
      maxgrossrel = grossrel;
      worstg_i = i;
      worstg_b = b;
    }
    if (radiative_up[i][b] < -1e-14 || radiative_stim[i][b] < -1e-14 || radiative_einstein[i][b] < -1e-14) stop_error("negative physical radiative coefficient");
  }
  if (maxgrossrel > 5.0e-11) {
    if (worstg_i >= 0 && worstg_b >= 0) {
      double nlo = population_all[worstg_i][band_lower[worstg_b]], nup = population_all[worstg_i][band_upper[worstg_b]], up = nlo * radiative_up[worstg_i][worstg_b], stim = nup * radiative_stim[worstg_i][worstg_b];
      double spont = nup * radiative_einstein[worstg_i][worstg_b], qrate = up - stim - spont, gross = fabs(up) + fabs(stim) + fabs(spont);
      printf("Radiative rate identity failure z=%.3f km BID=%d: " "formal=%.12e rates=%.12e gross=%.12e rel_gross=%.3e\n", altitude[worstg_i], band_ids[worstg_b], radiative_net[worstg_i][worstg_b], qrate, gross, maxgrossrel);
    }
    stop_error("formal-transfer and molecular-rate representations disagree beyond summation roundoff");
  }
}

static void compute_radiative_rates(void) {
  static int first = 1;
  pthread_t *threads;
  long t, i, b;
  zero_radiative_operator();
  if (n_files <= 0) stop_error("radiative transfer requires active opacity data");
  build_window_worklist();
  prepare_passive_bands();
  threads = malloc(nprocessors * sizeof(pthread_t));
  if (!threads) stop_error("thread allocation failed");
  thread_net = array3D(nprocessors, n_layers, n_bands, 1);
  thread_diffuse = array3D(nprocessors, n_layers, n_bands, 1);
  thread_solar = array3D(nprocessors, n_layers, n_bands, 1);
  thread_up = array3D(nprocessors, n_layers, n_bands, 1);
  thread_up_diffuse = array3D(nprocessors, n_layers, n_bands, 1);
  thread_up_solar = array3D(nprocessors, n_layers, n_bands, 1);
  thread_stim = array3D(nprocessors, n_layers, n_bands, 1);
  thread_stim_diffuse = array3D(nprocessors, n_layers, n_bands, 1);
  thread_stim_solar = array3D(nprocessors, n_layers, n_bands, 1);
  thread_einstein = array3D(nprocessors, n_layers, n_bands, 1);
  thread_tau_total_max = array3D(nprocessors, n_layers, n_bands, 1);
  thread_tau_total_min = array3D(nprocessors, n_layers, n_bands, 1);
  thread_tau_band_max = array3D(nprocessors, n_layers, n_bands, 1);
  thread_tau_band_min = array3D(nprocessors, n_layers, n_bands, 1);
  thread_solar_dilution = (star_radius * solar_radius_m / (solar_distance_au * au_m));
  thread_solar_dilution *= thread_solar_dilution;
  thread_mu0 = (airmass >= 1.0) ? 1.0 / airmass : 0.0;
  if (first) first = 0;
  next_window = 0;
  for (t = 0; t < nprocessors; t++)
  if (pthread_create(&threads[t], NULL, radiative_window_worker,(void *)(intptr_t) t) != 0) stop_error("cannot create radiative worker thread");
  for (t = 0; t < nprocessors; t++)
  if (pthread_join(threads[t], NULL) != 0) stop_error("cannot join radiative worker thread");
  for (t = 0; t < nprocessors; t++)
  for (i = 0; i < n_layers; i++)
  for (b = 0; b < n_bands; b++) {
    radiative_net[i][b] += thread_net[t][i][b];
    radiative_diffuse[i][b] += thread_diffuse[t][i][b];
    radiative_solar[i][b] += thread_solar[t][i][b];
    radiative_up[i][b] += thread_up[t][i][b];
    radiative_up_diffuse[i][b] += thread_up_diffuse[t][i][b];
    radiative_up_solar[i][b] += thread_up_solar[t][i][b];
    radiative_stim[i][b] += thread_stim[t][i][b];
    radiative_stim_diffuse[i][b] += thread_stim_diffuse[t][i][b];
    radiative_stim_solar[i][b] += thread_stim_solar[t][i][b];
    radiative_einstein[i][b] += thread_einstein[t][i][b];
    if (thread_tau_total_max[t][i][b] > tau_total_max[i][b]) tau_total_max[i][b] = thread_tau_total_max[t][i][b];
    if (thread_tau_total_min[t][i][b] < tau_total_min[i][b]) tau_total_min[i][b] = thread_tau_total_min[t][i][b];
    if (thread_tau_band_max[t][i][b] > tau_band_max[i][b]) tau_band_max[i][b] = thread_tau_band_max[t][i][b];
    if (thread_tau_band_min[t][i][b] < tau_band_min[i][b]) tau_band_min[i][b] = thread_tau_band_min[t][i][b];
  }
  passive_vacuum(NULL, NULL);
  for (i = 0; i < n_layers; i++) for (b = 0; b < n_bands; b++) radiative_down[i][b] = radiative_einstein[i][b] + radiative_stim[i][b];
  free3D(thread_net, nprocessors, n_layers);
  thread_net = NULL;
  free3D(thread_diffuse, nprocessors, n_layers);
  thread_diffuse = NULL;
  free3D(thread_solar, nprocessors, n_layers);
  thread_solar = NULL;
  free3D(thread_up, nprocessors, n_layers);
  thread_up = NULL;
  free3D(thread_up_diffuse, nprocessors, n_layers);
  thread_up_diffuse = NULL;
  free3D(thread_up_solar, nprocessors, n_layers);
  thread_up_solar = NULL;
  free3D(thread_stim, nprocessors, n_layers);
  thread_stim = NULL;
  free3D(thread_stim_diffuse, nprocessors, n_layers);
  thread_stim_diffuse = NULL;
  free3D(thread_stim_solar, nprocessors, n_layers);
  thread_stim_solar = NULL;
  free3D(thread_einstein, nprocessors, n_layers);
  thread_einstein = NULL;
  free3D(thread_tau_total_max, nprocessors, n_layers);
  thread_tau_total_max = NULL;
  free3D(thread_tau_total_min, nprocessors, n_layers);
  thread_tau_total_min = NULL;
  free3D(thread_tau_band_max, nprocessors, n_layers);
  thread_tau_band_max = NULL;
  free3D(thread_tau_band_min, nprocessors, n_layers);
  thread_tau_band_min = NULL;
  free(threads);
  validate_radiative_rate_identity();
}

static void reaction_stoichiometry(long r, int *idx, int *nu, int *nidx) {
  int sids[4] = {reactant1_state[r], reactant2_state[r], product1_state[r], product2_state[r] }, coeff[4] = {-1, -1, +1, +1 }, q, m, s;
  // REV=-1: external chemical production, with a compensating ground-state sink.
  // The mass-action flux still uses the two prescribed reactant densities.
  if (reversible[r] == -1) {
    int g = ground_state[species_index(product1_species[r])];
    if (g < 0) stop_error("chemical source has no modeled ground state");
    sids[0] = state_ids[g];
  }
  *nidx = 0;
  for (q = 0; q < 4; q++) {
    if (sids[q] == 0) continue;
    s = state_index(sids[q]);
    for (m = 0; m < *nidx; m++) if (idx[m] == s) break;
    if (m == *nidx) {
      idx[m] = s;
      nu[m] = 0;
      (*nidx)++;
    }
    nu[m] += coeff[q];
  }
}

static double physical_balance_metrics(double *max_net_per_pop, long *worst_lev, long *worst_state, double *rate_budget, long *rate_lev, long *rate_species) {
  long i, s, r, b, sp;
  double maxbal = 0.0, maxnpp = 0.0, maxbudget = 0.0;
  long wi = -1, ws = -1, wb_i = -1, wb_sp = -1;
  double *net = array1D(n_states, 1), *gross = array1D(n_states, 1), *abs_net_sp = array1D(n_species, 1), *gross_sp = array1D(n_species, 1);
  for (i = 0; i < n_layers; i++) {
    for (s = 0; s < n_states; s++) {
      net[s] = 0.0;
      gross[s] = 0.0;
    }
    for (sp = 0; sp < n_species; sp++) {
      abs_net_sp[sp] = 0.0;
      gross_sp[sp] = 0.0;
    }
    for (r = 0; r < n_reactions; r++) {
      double a, bv, c, d, rf, rr;
      int ia, ib, ic, id, idx[4], nu[4], nidx, q;
      if (!isfinite(rates_forward[i][r]) || rates_forward[i][r] <= 0.0) continue;
      ia = (reactant1_state[r] == 0) ? -1 : state_index(reactant1_state[r]);
      ib = (reactant2_state[r] == 0) ? -1 : state_index(reactant2_state[r]);
      ic = (product1_state[r] == 0) ? -1 : state_index(product1_state[r]);
      id = (product2_state[r] == 0) ? -1 : state_index(product2_state[r]);
      a = (ia < 0) ? density_total[i][species_index(reactant1_species[r])] : population_all[i][ia];
      bv = (ib < 0) ? density_total[i][species_index(reactant2_species[r])] : population_all[i][ib];
      c = (ic < 0) ? density_total[i][species_index(product1_species[r])] : population_all[i][ic];
      d = (id < 0) ? density_total[i][species_index(product2_species[r])] : population_all[i][id];
      rf = rates_forward[i][r] * a * bv;
      rr = rates_reverse[i][r] * c * d;
      reaction_stoichiometry(r, idx, nu, &nidx);
      for (q = 0; q < nidx; q++) {
        int st = idx[q];
        double anu = fabs((double) nu[q]);
        net[st] += nu[q] * (rf - rr);
        gross[st] += anu * (rf + rr);
      }
    }
    for (b = 0; b < n_bands; b++) {
      int lo = band_lower[b], up = band_upper[b];
      double qup = population_all[i][lo] * radiative_up[i][b], qdown = population_all[i][up] * radiative_down[i][b], q = qup - qdown;
      net[lo] -= q;
      net[up] += q;
      gross[lo] += qup + qdown;
      gross[up] += qup + qdown;
    }
    for (s = 0; s < n_states; s++) {
      double nt = density[i][species_index(state_species[s])], popfloor = 1.0e-18 * fmax(nt, 1.0), bal, npp;
      sp = species_index(state_species[s]);
      abs_net_sp[sp] += fabs(net[s]);
      gross_sp[sp] += gross[s];
      if (gross[s] <= 0.0) continue;
      bal = fabs(net[s]) / gross[s];
      npp = fabs(net[s]) / fmax(population_all[i][s], popfloor);
      if (bal > maxbal) {
        maxbal = bal;
        wi = i;
        ws = s;
      }
      if (npp > maxnpp) maxnpp = npp;
    }
    for (sp = 0; sp < n_species; sp++) if (gross_sp[sp] > 0.0) {
      double v = abs_net_sp[sp] / gross_sp[sp];
      if (v > maxbudget) {
        maxbudget = v;
        wb_i = i;
        wb_sp = sp;
      }
    }
  }
  free(net);
  free(gross);
  free(abs_net_sp);
  free(gross_sp);
  if (max_net_per_pop) * max_net_per_pop = maxnpp;
  if (worst_lev) * worst_lev = wi;
  if (worst_state) * worst_state = ws;
  if (rate_budget) * rate_budget = maxbudget;
  if (rate_lev) * rate_lev = wb_i;
  if (rate_species) * rate_species = wb_sp;
  return maxbal;
}

static void allocate_radiative_operator(void) {
  if (!radiative_net) radiative_net = array2D(n_layers, n_bands, 1);
  if (!radiative_diffuse) radiative_diffuse = array2D(n_layers, n_bands, 1);
  if (!radiative_solar) radiative_solar = array2D(n_layers, n_bands, 1);
  if (!radiative_up) radiative_up = array2D(n_layers, n_bands, 1);
  if (!radiative_up_diffuse) radiative_up_diffuse = array2D(n_layers, n_bands, 1);
  if (!radiative_up_solar) radiative_up_solar = array2D(n_layers, n_bands, 1);
  if (!radiative_stim) radiative_stim = array2D(n_layers, n_bands, 1);
  if (!radiative_stim_diffuse) radiative_stim_diffuse = array2D(n_layers, n_bands, 1);
  if (!radiative_stim_solar) radiative_stim_solar = array2D(n_layers, n_bands, 1);
  if (!radiative_down) radiative_down = array2D(n_layers, n_bands, 1);
  if (!radiative_einstein) radiative_einstein = array2D(n_layers, n_bands, 1);
  if (!tau_total_max) tau_total_max = array2D(n_layers, n_bands, 1);
  if (!tau_total_min) tau_total_min = array2D(n_layers, n_bands, 1);
  if (!tau_band_max) tau_band_max = array2D(n_layers, n_bands, 1);
  if (!tau_band_min) tau_band_min = array2D(n_layers, n_bands, 1);
}

static int cm_ludcmp(double *a, long n, long *indx, double *vv) {
  long i, imax = 0, j, k;
  double big, dum, sum, temp;
  for (i = 0; i < n; i++) {
    big = 0.0;
    for (j = 0; j < n; j++) {
      temp = fabs(((a)[(i) * (n) + (j)]));
      if (temp > big) big = temp;
    }
    if (!(big > 0.0) || !isfinite(big)) {
      printf("Curtis LU: row %ld has no finite nonzero coefficient during pivot scaling\n", i);
      return 0;
    }
    vv[i] = 1.0 / big;
  }
  for (j = 0; j < n; j++) {
    for (i = 0; i < j; i++) {
      sum = ((a)[(i) * (n) + (j)]);
      for (k = 0; k < i; k++) sum -= ((a)[(i) * (n) + (k)]) * ((a)[(k) * (n) + (j)]);
      ((a)[(i) * (n) + (j)]) = sum;
    }
    big = 0.0;
    for (i = j; i < n; i++) {
      sum = ((a)[(i) * (n) + (j)]);
      for (k = 0; k < j; k++) sum -= ((a)[(i) * (n) + (k)]) * ((a)[(k) * (n) + (j)]);
      ((a)[(i) * (n) + (j)]) = sum;
      dum = vv[i] * fabs(sum);
      if (dum >= big) {
        big = dum;
        imax = i;
      }
    }
    if (!(big > 0.0) || !isfinite(big)) {
      printf("Curtis LU: singular/non-finite pivot column %ld after elimination\n", j);
      return 0;
    }
    if (j != imax) {
      for (k = 0; k < n; k++) {
        dum = ((a)[(imax) * (n) + (k)]);
        ((a)[(imax) * (n) + (k)]) = ((a)[(j) * (n) + (k)]);
        ((a)[(j) * (n) + (k)]) = dum;
      }
      vv[imax] = vv[j];
    }
    indx[j] = imax;
    if (((a)[(j) * (n) + (j)]) == 0.0)((a)[(j) * (n) + (j)]) = tiny;
    if (j != n - 1) {
      dum = 1.0 / ((a)[(j) * (n) + (j)]);
      for (i = j + 1; i < n; i++)((a)[(i) * (n) + (j)]) *= dum;
    }
  }
  return 1;
}

static void cm_lubksb(const double *a, long n, const long *indx, double *b) {
  long i, ii = 0, ip, j;
  int fsum = 0;
  double sum;
  for (i = 0; i < n; i++) {
    ip = indx[i];
    sum = b[ip];
    b[ip] = b[i];
    if (fsum) for (j = ii; j <= i - 1; j++) sum -= ((a)[(i) * (n) + (j)]) * b[j];
    else if (sum != 0.0) {
      ii = i;
      fsum = 1;
    }
    b[i] = sum;
  }
  for (i = n; i--> 0;) {
    sum = b[i];
    for (j = i + 1; j < n; j++) sum -= ((a)[(i) * (n) + (j)]) * b[j];
    b[i] = sum / ((a)[(i) * (n) + (i)]);
  }
}

static double linear_residual_vector(const double *a, const double *b, const double *x, double *r, long n) {
  long i, j;
  double maxrel = 0.0, rel;
  long double ax, gross, term, rr, den;
  for (i = 0; i < n; i++) {
    ax = 0.0L;
    gross = fabsl((long double) b[i]);
    for (j = 0; j < n; j++) {
      term = (long double)((a)[(i) * (n) + (j)]) * (long double) x[j];
      ax += term;
      gross += fabsl(term);
    }
    rr = (long double) b[i] - ax;
    den = fmaxl(1.0L, gross);
    rel = (double)(fabsl(rr) / den);
    if (r) r[i] = (double) rr;
    if (rel > maxrel) maxrel = rel;
  }
  return maxrel;
}

static int solve_oem_lu(const double *a, double *rhs, long n, const double *colscale) {
  double *lu, *vv, *b0, *corr, *rscale, *ysol;
  long *indx;
  int refine;
  long i, j, failrow = -1;
  double minrs = DBL_MAX, maxrs = 0.0, mincs = DBL_MAX, maxcs = 0.0, before, after, refine_cs;
  if (n <= 0) return 0;
  lu = array1D(n * n, 0);
  vv = array1D(n, 0);
  b0 = array1D(n, 0);
  corr = array1D(n, 0);
  rscale = array1D(n, 0);
  ysol = array1D(n, 0);
  indx = malloc((size_t) n * sizeof(long));
  if (!lu || !vv || !b0 || !corr || !rscale || !ysol || !indx) stop_error("Curtis-matrix LU allocation failed");
  memcpy(b0, rhs,(size_t) n * sizeof(double));
  for (j = 0; j < n; j++) {
    double cs = colscale ? colscale[j] : 1.0;
    if (!(cs > 0.0) || !isfinite(cs)) {
      printf("Curtis LU invalid population scale at column %ld: %.12e\n", j, cs);
      free(lu);
      free(vv);
      free(b0);
      free(corr);
      free(rscale);
      free(ysol);
      free(indx);
      return 0;
    }
    if (cs < mincs) mincs = cs;
    if (cs > maxcs) maxcs = cs;
  }
  for (i = 0; i < n; i++) {
    long double big = 0.0L;
    for (j = 0; j < n; j++) {
      double cs = colscale ? colscale[j] : 1.0;
      long double v = fabsl((long double)((a)[(i) * (n) + (j)]) * (long double) cs);
      if (!isfinite((double) v)) {
        failrow = i;
        big = -1.0L;
        break;
      }
      if (v > big) big = v;
    }
    if (!(big > 0.0L)) {
      printf("Curtis LU transformed row %ld is %s before factorization\n", i,(big < 0.0L) ? "non-finite" : "identically zero");
      free(lu);
      free(vv);
      free(b0);
      free(corr);
      free(rscale);
      free(ysol);
      free(indx);
      return 0;
    }
    rscale[i] = (double)(1.0L / big);
    if (rscale[i] < minrs) minrs = rscale[i];
    if (rscale[i] > maxrs) maxrs = rscale[i];
    for (j = 0; j < n; j++) {
      double cs = colscale ? colscale[j] : 1.0;
      ((lu)[(i) * (n) + (j)]) = ((a)[(i) * (n) + (j)]) * cs * rscale[i];
    }
    ysol[i] = rhs[i] * rscale[i];
  }
  if (!cm_ludcmp(lu, n, indx, vv)) {
    printf("Curtis LU factorization failed after exact departure-coefficient/row equilibration " "(column scale range %.3e..%.3e, row multiplier range %.3e..%.3e)\n", mincs, maxcs, minrs, maxrs);
    free(lu);
    free(vv);
    free(b0);
    free(corr);
    free(rscale);
    free(ysol);
    free(indx);
    return 0;
  }
  cm_lubksb(lu, n, indx, ysol);
  for (j = 0; j < n; j++) rhs[j] = (colscale ? colscale[j] : 1.0) * ysol[j];
  for (refine = 0; refine < 8; refine++) {
    before = linear_residual_vector(a, b0, rhs, corr, n);
    if (!(before > 5.0e-13) || !isfinite(before)) break;
    for (i = 0; i < n; i++) corr[i] *= rscale[i];
    cm_lubksb(lu, n, indx, corr);
    for (j = 0; j < n; j++) {
      refine_cs = colscale ? colscale[j] : 1.0;
      ysol[j] = refine_cs * corr[j];
      rhs[j] += ysol[j];
    }
    after = linear_residual_vector(a, b0, rhs, NULL, n);
    if (!isfinite(after) || after >= before) {
      for (j = 0; j < n; j++) rhs[j] -= ysol[j];
      break;
    }
  }
  (void) failrow;
  free(lu);
  free(vv);
  free(b0);
  free(corr);
  free(rscale);
  free(ysol);
  free(indx);
  return 1;
}

static void free_curtis_window_tasks(void) {
  long w, j;
  if (curtis_grid) for (w = 0; w < n_window_work; w++) {
    if (curtis_descriptors && curtis_descriptors[w]) {
      for (j = 0; j < window_offset[w + 1] - window_offset[w]; j++) if (curtis_descriptors[w][j] >= 0) close(curtis_descriptors[w][j]);
      free(curtis_descriptors[w]);
    }
    free(curtis_grid[w]);
    if (curtis_weights) free(curtis_weights[w]);
  }
  free(curtis_grid);
  curtis_grid = NULL;
  free(curtis_weights);
  curtis_weights = NULL;
  free(curtis_descriptors);
  curtis_descriptors = NULL;
  free(curtis_task_offset);
  curtis_task_offset = NULL;
  n_curtis_tasks = 0;
  next_curtis_task = 0;
}

static void *curtis_window_worker(void *arg) {
  static const double mu[8] = { 0.0198550717512319, 0.1016667612931866, 0.2372337950418355, 0.4082826787521751, 0.5917173212478249, 0.7627662049581645, 0.8983332387068134, 0.9801449282487681 };
  static const double matray_w[8] = { 0.0506142681451881, 0.1111905172266872, 0.1568533229389436, 0.1813418916891809, 0.1813418916891809, 0.1568533229389436, 0.1111905172266872, 0.0506142681451881 };
  const double *mi_dtau, *mi_etau;
  long mi_nlay, matray_i, matray_j;
  double mi_lower_i, mi_upper_i, *mi_jmean, **mi_k, *mi_tr, *mi_psi, *mi_chi;
  int m;
  long tid = (long)(intptr_t) arg, search_lo, search_hi, search_mid;
  double *A = curtis_thread_matrix[tid], *rhs = curtis_thread_rhs[tid], maxbase = 0.0, taut, etaut, upward, lower_taylor, point_rel;
  long task_index, w, begin, j, c, p, i, l, npts, nfile, p0, p1;
  double *grid, *dtau, *etau, *jmean, *beamavg, *jexp, *tr, *psi, *chi, *pathcm, **K, ***kaps, **bkabs, **bkstim, **beup, **bapw, **bphabs, **bphstim;
  for (;;) {
    pthread_mutex_lock(&window_mutex);
    task_index = next_curtis_task++;
    if (task_index >= n_curtis_tasks) {
      pthread_mutex_unlock(&window_mutex);
      break;
    }
    pthread_mutex_unlock(&window_mutex);
    search_lo = 0; search_hi = n_window_work;
    while (search_lo + 1 < search_hi) {
      search_mid = search_lo + (search_hi - search_lo) / 2;
      if (curtis_task_offset[search_mid] <= task_index) search_lo = search_mid; else search_hi = search_mid;
    }
    w = search_lo;
    begin = window_offset[w];
    nfile = window_offset[w + 1] - begin;
    npts = file_points[begin];
    p0 = (task_index - curtis_task_offset[w]) * chunk_size;
    p1 = p0 + chunk_size < npts ? p0 + chunk_size : npts;
    grid = curtis_grid[w];
    kaps = read_opacity_chunk(curtis_descriptors[w], begin, nfile, p0, p1 - p0);
    dtau = array1D(n_layers, 0);
    etau = array1D(n_layers, 0);
    jmean = array1D(n_layers, 0);
    beamavg = array1D(n_layers, 1);
    jexp = array1D(n_layers, 1);
    tr = array1D(n_layers, 0);
    psi = array1D(n_layers, 0);
    chi = array1D(n_layers, 0);
    pathcm = array1D(n_layers, 0);
    K = array2D(n_layers, n_layers, 1);
    bkabs = array2D(nfile, n_layers, 1);
    bkstim = array2D(nfile, n_layers, 1);
    beup = array2D(nfile, n_layers, 1);
    bapw = array2D(nfile, n_layers, 1);
    bphabs = array2D(nfile, n_layers, 1);
    bphstim = array2D(nfile, n_layers, 1);
    for (i = 0; i < n_layers; i++) {
      pathcm[i] = cell_thickness[i] * 100.0;
    }
    for (p = p0; p < p1; p++) {
      double weight = curtis_weights[w] ? curtis_weights[w][p] : (p == 0 ? 0.5 * (grid[1] - grid[0]) : p == npts - 1 ? 0.5 * (grid[npts - 1] - grid[npts - 2]) : 0.5 * (grid[p + 1] - grid[p - 1])), wn_cm = grid[p], eph, lower_I, upper_I;
      if (weight <= 0.0 || wn_cm <= 0.0) continue;
      eph = planck * light_speed * (100.0 * wn_cm);
      if (!(eph > 0.0) || !isfinite(eph)) stop_error("invalid Curtis photon energy");
      for (i = 0; i < n_layers; i++) {
        dtau[i] = 0.0;
        etau[i] = 0.0;
        beamavg[i] = 0.0;
        jexp[i] = 0.0;
      }
      for (j = 0; j < nfile; j++) {
        int b = file_band[begin + j], up = band_upper[b], lo = band_lower[b];
        double refab = band_abundance[b];
        if (!(refab > 0.0)) stop_error("invalid input opacity reference abundance");
        for (i = 0; i < n_layers; i++) {
          double sigma, factor, kabs, kstim, eup, apw, phabs, phstim;
          factor = inv_avogadro / refab;
          sigma = kaps[j][i][p - p0] * factor;
          if (!isfinite(sigma) || sigma < 0.0) stop_error("invalid opacity");
          spectral_band_coeff(i, up, lo, wn_cm, sigma, &kabs, &kstim, &eup, &apw);
          phabs = kabs / wn_cm;
          phstim = kstim / wn_cm;
          bkabs[j][i] = kabs;
          bkstim[j][i] = kstim;
          beup[j][i] = eup;
          bapw[j][i] = apw;
          bphabs[j][i] = phabs;
          bphstim[j][i] = phstim;
          if (kabs == 0.0 && kstim == 0.0 && eup == 0.0) continue;
          taut = (kabs * population_all[i][lo] - kstim * population_all[i][up]) * pathcm[i];
          etaut = eup * population_all[i][up] * pathcm[i];
          dtau[i] += taut;
          etau[i] += etaut;
          if (taut > thread_tau_total_max[tid][i][b]) thread_tau_total_max[tid][i][b] = taut;
          if (taut < thread_tau_total_min[tid][i][b]) thread_tau_total_min[tid][i][b] = taut;
        }
      }
      /* Add passive photons to the strong-band radiation field, without opacity. */
      for (long pb=0; pb<n_bands; pb++) if (passive_in_window(pb,w)) {
        int sup=band_upper[pb];
        for (i=0;i<n_layers;i++) etau[i]+=passive_emission_per_population(pb,w,i,wn_cm)*population_all[i][sup]*pathcm[i];
      }
      for (j = 0; j < nfile; j++) {
        int b = file_band[begin + j];
        for (i = 0; i < n_layers; i++) {
          if (dtau[i] > thread_tau_band_max[tid][i][b]) thread_tau_band_max[tid][i][b] = dtau[i];
          if (dtau[i] < thread_tau_band_min[tid][i][b]) thread_tau_band_min[tid][i][b] = dtau[i];
        }
      }
      lower_I = surface_emissivity * planck_wavenumber_cm(wn_cm, surface_temperature);
      upper_I = planck_wavenumber_cm(wn_cm, space_temperature);
      mi_dtau = dtau;
      mi_etau = etau;
      mi_nlay = n_layers;
      mi_lower_i = lower_I;
      mi_upper_i = upper_I;
      mi_jmean = jmean;
      mi_k = K;
      mi_tr = tr;
      mi_psi = psi;
      mi_chi = chi;

      for (matray_i = 0; matray_i < mi_nlay; matray_i++) {
        mi_jmean[matray_i] = 0.0;
        memset(mi_k[matray_i], 0,(size_t) mi_nlay * sizeof(double));
      }
      for (m = 0; m < 8; m++) {
        double raymu = mu[m], I;
        for (matray_i = 0; matray_i < mi_nlay; matray_i++) {
          double x = mi_dtau[matray_i] / raymu;
          transfer_factors(x, &mi_tr[matray_i], &mi_psi[matray_i], &mi_chi[matray_i]);
          mi_k[matray_i][matray_i] += matray_w[m] * mi_chi[matray_i] / raymu;
        }
        I = mi_lower_i;
        for (matray_i = 0; matray_i < mi_nlay; matray_i++) {
          double avg = I * mi_psi[matray_i] + (mi_etau[matray_i] / raymu) * mi_chi[matray_i];
          I = I * mi_tr[matray_i] + (mi_etau[matray_i] / raymu) * mi_psi[matray_i];
          if (!isfinite(I) || !isfinite(avg) || I < -1.0e-12 || avg < -1.0e-12) stop_error("non-finite/negative intensity in Curtis signed-transfer kernel");
          mi_jmean[matray_i] += 0.5 * matray_w[m] * fmax(avg, 0.0);
        }
        I = mi_upper_i;
        for (matray_i = mi_nlay; matray_i--> 0;) {
          double avg = I * mi_psi[matray_i] + (mi_etau[matray_i] / raymu) * mi_chi[matray_i];
          I = I * mi_tr[matray_i] + (mi_etau[matray_i] / raymu) * mi_psi[matray_i];
          if (!isfinite(I) || !isfinite(avg) || I < -1.0e-12 || avg < -1.0e-12) stop_error("non-finite/negative intensity in Curtis signed-transfer kernel");
          mi_jmean[matray_i] += 0.5 * matray_w[m] * fmax(avg, 0.0);
        }
        for (matray_i = 0; matray_i < mi_nlay; matray_i++) {
          double prod = 1.0;
          for (matray_j = matray_i + 1; matray_j < mi_nlay; matray_j++) {
            double v;
            if (matray_j > matray_i + 1) prod *= mi_tr[matray_j - 1];
            v = 0.5 * matray_w[m] * mi_psi[matray_i] * mi_psi[matray_j] * prod / raymu;
            mi_k[matray_i][matray_j] += v;
            mi_k[matray_j][matray_i] += v;
          }
        }
      }

      if (airmass >= 1.0 && thread_mu0 > 0.0) {
        double beam = pi * planck_wavenumber_cm(wn_cm, star_temperature) * thread_solar_dilution;
        for (i = n_layers; i--> 0;) {
          double trb, psib, chib, x = dtau[i] / thread_mu0;
          transfer_factors(x, &trb, &psib, &chib);
          beamavg[i] = beam * psib;
          beam *= trb;
          if (!isfinite(beamavg[i]) || !isfinite(beam) || beamavg[i] < 0.0 || beam < 0.0) stop_error("invalid direct-solar beam in Curtis matrix");
        }
      }
      for (i = 0; i < n_layers; i++) {
        double v = 0.0;
        for (c = 0; c < nfile; c++) {
          int sb = file_band[begin + c], sup = band_upper[sb];
          for (l = 0; l < n_layers; l++) {
            double src = beup[c][l];
            if (src == 0.0) continue;
            v += K[i][l] * src * pathcm[l] * population_all[l][sup];
          }
        }
        for (long pb=0;pb<n_bands;pb++) if (passive_in_window(pb,w)) {
          int sup=band_upper[pb];
          for(l=0;l<n_layers;l++) v+=K[i][l]*passive_emission_per_population(pb,w,l,wn_cm)*pathcm[l]*population_all[l][sup];
        }
        jexp[i] = v;
      }
      for (j = 0; j < nfile; j++) {
        int b = file_band[begin + j], up = band_upper[b], lo = band_lower[b];
        double phfactor = weight * 1.0e-6 / (planck * light_speed);
        int sp = species_index(state_species[up]);
        double dnu = state_energy[up] - state_energy[lo];
        double solar_factor = (molecule_ids[sp] == 5) ? ((dnu > 2000.0 && dnu < 2200.0) ? (isotope_ids[sp] == 1 ? 0.70 : 0.95) : (dnu > 4100.0 && dnu < 4300.0) ? 0.95 : 1.0) : 1.0;
        for (i = 0; i < n_layers; i++) {
          double solar_beam = solar_factor * beamavg[i];
          double kabs = bkabs[j][i], kstim = bkstim[j][i], eup = beup[j][i], phabs = bphabs[j][i], phstim = bphstim[j][i], rupdiff, rupsol, rstimdiff, rstimsol, asp, qformal, qrate, gross, jconst, qconst, rdown, qaff;
          long rlo, ruprow, clo, cup;
          double *rowlo, *rowup;
          if (kabs == 0.0 && kstim == 0.0 && eup == 0.0) continue;
          rupdiff = 4.0 * pi * phabs * jmean[i] * phfactor;
          rupsol = phabs * solar_beam * phfactor;
          rstimdiff = 4.0 * pi * phstim * jmean[i] * phfactor;
          rstimsol = phstim * solar_beam * phfactor;
          asp = bapw[j][i] * weight;
          qformal = phfactor * (4.0 * pi * ((phabs * population_all[i][lo] - phstim * population_all[i][up]) * jmean[i] - population_all[i][up] * bapw[j][i] / (4.0 * pi * 1.0e-6 / (planck * light_speed))) + (phabs * population_all[i][lo] - phstim * population_all[i][up]) * solar_beam);
          qrate = population_all[i][lo] * (rupdiff + rupsol) - population_all[i][up] * (rstimdiff + rstimsol + asp);
          gross = fabs(population_all[i][lo] * (rupdiff + rupsol)) + fabs(population_all[i][up] * (rstimdiff + rstimsol + asp));
          jconst = jmean[i] - jexp[i];
          qconst = population_all[i][lo] * (4.0 * pi * phabs * jconst * phfactor + rupsol);
          rdown = rstimdiff + rstimsol + asp;
          qaff = qconst - population_all[i][up] * rdown;
          rlo = ((i) * n_states + (lo));
          ruprow = ((i) * n_states + (up));
          clo = ((i) * n_states + (lo));
          cup = ((i) * n_states + (up));
          rowlo = A + rlo * curtis_nunknown;
          rowup = A + ruprow * curtis_nunknown;
          thread_diffuse[tid][i][b] += phfactor * 4.0 * pi * ((phabs * population_all[i][lo] - phstim * population_all[i][up]) * jmean[i] - population_all[i][up] * bapw[j][i] / (4.0 * pi * 1.0e-6 / (planck * light_speed)));
          thread_solar[tid][i][b] += phfactor * (phabs * population_all[i][lo] - phstim * population_all[i][up]) * solar_beam;
          thread_net[tid][i][b] += qformal;
          thread_up_diffuse[tid][i][b] += rupdiff;
          thread_up_solar[tid][i][b] += rupsol;
          thread_up[tid][i][b] += rupdiff + rupsol;
          thread_stim_diffuse[tid][i][b] += rstimdiff;
          thread_stim_solar[tid][i][b] += rstimsol;
          thread_stim[tid][i][b] += rstimdiff + rstimsol;
          thread_einstein[tid][i][b] += asp;
          /* Include lower-state absorption at the old radiation field.
           * The opposite RHS shift preserves A*n-rhs at population_all,
           * including its existing upper-emissivity Curtis couplings. */
          upward = rupdiff + rupsol;
          lower_taylor = population_all[i][lo] * upward;
          rhs[rlo] += qconst - lower_taylor;
          rhs[ruprow] -= qconst - lower_taylor;
          rowlo[clo] -= upward;
          rowup[clo] += upward;
          rowlo[cup] += rdown;
          rowup[cup] -= rdown;
          if (kabs != 0.0) {
            double pref = population_all[i][lo] * 4.0 * pi * phabs * phfactor;
            for (c = 0; c < nfile; c++) {
              int sb = file_band[begin + c], sup = band_upper[sb];
              for (l = 0; l < n_layers; l++) {
                double src = beup[c][l], coef;
                long col;
                if (src == 0.0) continue;
                coef = pref * K[i][l] * src * pathcm[l];
                if (coef == 0.0) continue;
                col = ((l) * n_states + (sup));
                rowlo[col] -= coef;
                rowup[col] += coef;
                qaff += coef * population_all[l][sup];
              }
            }
          }
          /* Strong bands also absorb photons emitted by passive weak bands. */
          if (kabs != 0.0) {
            double pref=population_all[i][lo]*4.0*pi*phabs*phfactor;
            for(long pb=0;pb<n_bands;pb++) if(passive_in_window(pb,w)) {
              int srcup=band_upper[pb];
              for(l=0;l<n_layers;l++) {
                double pe=passive_emission_per_population(pb,w,l,wn_cm);
                if(pe==0.0)continue;
                double coef=pref*K[i][l]*pe*pathcm[l];
                long col=l*n_states+srcup;
                if(coef==0.0)continue;
                rowlo[col]-=coef;rowup[col]+=coef;
                qaff+=coef*population_all[l][srcup];
              }
            }
          }
          point_rel = fabs(qaff - qrate) / fmax(1.0, gross);
          if (point_rel > maxbase) maxbase = point_rel;
        }
      }
      passive_point(tid, w, wn_cm, weight, jmean, beamavg, jexp, K, beup, nfile, begin, pathcm, A, rhs, &maxbase);
    }
    free3D(kaps, nfile, n_layers);
    free(dtau);
    free(etau);
    free(jmean);
    free(beamavg);
    free(jexp);
    free(tr);
    free(psi);
    free(chi);
    free(pathcm);
    free2D(K, n_layers);
    free2D(bkabs, nfile);
    free2D(bkstim, nfile);
    free2D(beup, nfile);
    free2D(bapw, nfile);
    free2D(bphabs, nfile);
    free2D(bphstim, nfile);
  }
  curtis_thread_maxbase[tid] = maxbase;
  return NULL;
}

static void exact_collision_residual_jacobian_level(long lev, const double *n, double *res, double *jac) {
  long r, s, t;
  for (s = 0; s < n_states; s++) {
    res[s] = 0.0;
    if (jac) for (t = 0; t < n_states; t++) jac[s * n_states + t] = 0.0;
  }
  for (r = 0; r < n_reactions; r++) {
    int ia, ib, ic, id, idx[4], nu[4], nidx, q, m;
    double a, bv, c, d, rf, rr, dq, kf, kr;
    kf = rates_forward[lev][r];
    kr = rates_reverse[lev][r];
    if (!isfinite(kf) || kf <= 0.0) continue;
    if (!isfinite(kr) || kr < 0.0) stop_error("invalid reverse collision rate in exact collision Jacobian");
    ia = (reactant1_state[r] == 0) ? -1 : state_index(reactant1_state[r]);
    ib = (reactant2_state[r] == 0) ? -1 : state_index(reactant2_state[r]);
    ic = (product1_state[r] == 0) ? -1 : state_index(product1_state[r]);
    id = (product2_state[r] == 0) ? -1 : state_index(product2_state[r]);
    a = (ia < 0) ? density_total[lev][species_index(reactant1_species[r])] : n[ia];
    bv = (ib < 0) ? density_total[lev][species_index(reactant2_species[r])] : n[ib];
    c = (ic < 0) ? density_total[lev][species_index(product1_species[r])] : n[ic];
    d = (id < 0) ? density_total[lev][species_index(product2_species[r])] : n[id];
    rf = kf * a * bv;
    rr = kr * c * d;
    reaction_stoichiometry(r, idx, nu, &nidx);
    for (q = 0; q < nidx; q++) res[idx[q]] += nu[q] * (rf - rr);
    if (!jac) continue;
    for (t = 0; t < n_states; t++) {
      dq = 0.0;
      if (ia == (int) t) dq += kf * bv;
      if (ib == (int) t) dq += kf * a;
      if (ic == (int) t) dq -= kr * d;
      if (id == (int) t) dq -= kr * c;
      if (dq == 0.0) continue;
      for (m = 0; m < nidx; m++) jac[idx[m] * n_states + t] += nu[m] * dq;
    }
  }
}

static double tvib_relative_ground_pop(long lev, long state, const double *pop) {
  int sp = species_index(state_species[state]), g = ground_state[sp];
  double de, ratio, lnr;
  if (g < 0 || state == g) return temperature_all[lev];
  de = state_energy[state] - state_energy[g];
  if (de <= 0.0) return temperature_all[lev];
  if (pop[state] <= tiny || pop[g] <= tiny) return NAN;
  ratio = (pop[state] * state_degeneracy[g]) / (pop[g] * state_degeneracy[state]);
  if (ratio <= 0.0 || ratio >= 1.0) return NAN;
  lnr = log(ratio);
  return -c2 * de / lnr;
}

static void write_convergence_history(const char *filename) {
  FILE *fp;
  long k;
  char tmpfile[PATH_MAX];
  if (snprintf(tmpfile, sizeof(tmpfile), "%s.tmp", filename) >= (int) sizeof(tmpfile)) stop_error("convergence-history path too long");
  fp = fopen(tmpfile, "w");
  if (!fp) stop_error("cannot create convergence history");
  fprintf(fp, "# NLTE modified-Curtis iteration history; one row per outer iteration; overwritten atomically.\n");
  fprintf(fp, "# Physical residuals are recomputed using accepted populations and refreshed radiation.\n");
  fprintf(fp, "# Fixed-SEE residuals use the OLD Curtis radiative operator at the accepted inner solution.\n");
  fprintf(fp, "# budget=max_layer_species sum|net_state|/sum gross; balance=max_state |net|/gross.\n");
  fprintf(fp, "# dTvib=max |Tvib(new)-Tvib(old)| K; mass=sum_state |n_new-n_old|/n_species.\n");
  fprintf(fp, "# popchg=max_state |n_new-n_old|/max(n_new,n_old); net/pop has units s^-1.\n");
  fprintf(fp, "# Missing extrema use z_km=-1 and SID/SPID=0; no LU solve uses LU_rel_residual=-1.\n");
  fprintf(fp, "# TOL budget %.9e balance %.9e dTvib_K %.9e mass %.9e conservation %.9e\n", rate_tolerance, state_tolerance, tvib_tolerance, mass_tolerance, conservation_tolerance);
  fprintf(fp, "# iter status mcm_s see_s accepted_newton fixed_evals clipped_directions clipped_variables backtracks min_alpha inner_done ");
  fprintf(fp, "budget budget_z_km budget_spid balance balance_z_km balance_sid net_per_pop_s-1 ");
  fprintf(fp, "dTvib_K Tvib_z_km Tvib_sid mass mass_z_km mass_spid popchg pop_z_km pop_sid ");
  fprintf(fp, "conservation max_pop_factor fixed_worst fixed_budget fixed_rms LU_rel_residual Curtis_base_identity invalid_Tvibs\n");
  for (k = 0; k < n_convergence; k++) {
    const char *status = history_converged[k] ? "CONVERGED" : (history_bound_limited[k] ? "BOUND-LIMITED" : (history_inner_done[k] ? "RUNNING" : "INNER-UNSOLVED"));
    fprintf(fp, "%ld %s %.6f %.6f %ld %ld %ld %ld %ld %.9e %d ", k + 1, status, history_mcm_seconds[k], history_see_seconds[k], history_newton_accepted[k], history_fixed_evals[k], history_clipped_directions[k], history_clipped_variables[k], history_backtracks[k], history_min_alpha[k], history_inner_done[k]);
    fprintf(fp, "%.12e %.3f %d %.12e %.3f %d %.12e ", history_rate_budget[k], history_rate_lev[k] >= 0 ? altitude[history_rate_lev[k]] : -1.0, history_rate_sp[k] >= 0 ? species_ids[history_rate_sp[k]] : 0, history_balance[k], history_bal_lev[k] >= 0 ? altitude[history_bal_lev[k]] : -1.0, history_bal_state[k] >= 0 ? state_ids[history_bal_state[k]] : 0, history_netperpop[k]);
    fprintf(fp, "%.12e %.3f %d %.12e %.3f %d %.12e %.3f %d ", history_tvib_change[k], history_tvib_lev[k] >= 0 ? altitude[history_tvib_lev[k]] : -1.0, history_tvib_state[k] >= 0 ? state_ids[history_tvib_state[k]] : 0, history_mass_change[k], history_mass_lev[k] >= 0 ? altitude[history_mass_lev[k]] : -1.0, history_mass_sp[k] >= 0 ? species_ids[history_mass_sp[k]] : 0, history_change[k], history_change_lev[k] >= 0 ? altitude[history_change_lev[k]] : -1.0, history_change_state[k] >= 0 ? state_ids[history_change_state[k]] : 0);
    fprintf(fp, "%.12e %.12e %.12e %.12e %.12e %.12e %.12e %ld\n", history_conservation[k], history_maxfactor[k], history_fixed_worst[k], history_fixed_budget[k], history_fixed_rms[k], isfinite(history_matrix_resid[k]) ? history_matrix_resid[k] : -1.0, history_curtis_identity[k], history_invalid_tvib[k]);
  }
  if (fclose(fp) != 0 || rename(tmpfile, filename) != 0) stop_error("cannot atomically update convergence history");
}

static void apriori_error(const char *filename, long lineno, const char *why) {
  fprintf(stderr, "APRIORI ERROR | %s line %ld: %s\n", filename, lineno, why);
  stop_error("a-priori profile rejected; original LTE initialization retained only in no-apriori runs");
}

static void write_tvib_output(const char *filename, const char *population_label) {
  FILE *fp;
  long i, s;
  char tmpfile[PATH_MAX];
  if (snprintf(tmpfile, sizeof(tmpfile), "%s.tmp", filename) >= (int) sizeof(tmpfile)) stop_error("Tvib output path too long");
  fp = fopen(tmpfile, "w");
  if (!fp) stop_error("cannot create Tvib output");
  fprintf(fp, "# NLTE vibrational populations and temperatures\n");
  fprintf(fp, "# Population state used: %s\n", population_label);
  fprintf(fp, "# AIRMASS=%.12g R_AU=%.12g TSURF_K=%.12g EMISS=%.12g TSPACE_K=%.12g TSTAR_K=%.12g RSTAR_RSUN=%.12g\n", airmass, solar_distance_au, surface_temperature, surface_emissivity, space_temperature, star_temperature, star_radius);
  if (apriori_source) fprintf(fp, "# A-priori populations from: %s\n", apriori_source);
  fprintf(fp, "# Tvib is defined relative to the ground state of each modeled species.\n");
  fprintf(fp, "# Opacity reference abundances are defined per species in the NLTE database.\n");
  for (s = 0; s < n_species; s++)
  if (isfinite(species_abundance[s])) fprintf(fp, "# OPACITY_REF SPID=%d MOL=%d ISO=%d NAME=%s ABUND=%.12g\n", species_ids[s], molecule_ids[s], isotope_ids[s], species_names[s], species_abundance[s]);
  fprintf(fp, "# State metadata:\n");
  for (s = 0; s < n_states; s++) {
    int sp = species_index(state_species[s]);
    fprintf(fp, "# SID=%d SPID=%d NAME=%s VID=%d PSGVID=%d E_cm-1=%.6f g=%.6f GROUND_SID=%d\n", state_ids[s], state_species[s], species_names[sp], vibrational_ids[s], psg_level_ids[s], state_energy[s], state_degeneracy[s],(ground_state[sp] >= 0) ? state_ids[ground_state[sp]] : 0);
  }
  fprintf(fp, "# z_km P_Pa Tkin_K");
  for (s = 0; s < n_states; s++) fprintf(fp, " POP_SID%d Tvib_SID%d_K", state_ids[s], state_ids[s]);
  fprintf(fp, "\n");
  for (i = 0; i < n_layers; i++) {
    fprintf(fp, "%.6f %.9e %.6f", altitude[i], pressure[i], temperature_all[i]);
    for (s = 0; s < n_states; s++) fprintf(fp, " %.9e %.6f", population_all[i][s], tvib_relative_ground_pop(i, s, population_all[i]));
    fprintf(fp, "\n");
  }
  if (fclose(fp) != 0) stop_error("cannot finish Tvib output");
  if (rename(tmpfile, filename) != 0) stop_error("cannot publish Tvib output");
}

static void write_rate_diagnostics(const char *filename, const char *population_label) {
  FILE *fp;
  long i, s, b, r;
  double *cprod, *closs, *rprod, *rloss, maxbudget = 0.0, maxbalance = 0.0;
  long worstlev = -1, worststate = -1;
  if (!radiative_net || !radiative_up || !radiative_down || !radiative_einstein || !radiative_stim) stop_error("rate diagnostics requested before radiative operator exists");
  fp = fopen(filename, "w");
  if (!fp) stop_error("cannot create rate-diagnostics output");
  cprod = array1D(n_states, 1);
  closs = array1D(n_states, 1);
  rprod = array1D(n_states, 1);
  rloss = array1D(n_states, 1);
  fprintf(fp, "# NLTE rate summary | %s\n", population_label);
  fprintf(fp, "# Radiative rates: CKM-resolved bands and automatically passive Einstein-A bands sampled from the CKM background.\n");
  fprintf(fp, "# Production/loss: sum over states of species; NET_ABS=sum_s |Cprod_s-Closs_s+Rprod_s-Rloss_s|.\n");
  fprintf(fp, "# BUDGET=NET_ABS/sum_s(Cprod_s+Closs_s+Rprod_s+Rloss_s); ZERO_GROSS is reported as 0.\n");
  fprintf(fp, "# PER_SPECIES_LAYER (collider-only species have no vibrational-state rows; their collisions contribute to modeled states).\n");
  fprintf(fp, "# Each altitude includes one SPID=0 NAME=ALL row summing all modeled states.\n");
  fprintf(fp, "# z_km P_Pa T_K SPID NAME C_PROD_cm-3_s-1 C_LOSS_cm-3_s-1 R_PROD_cm-3_s-1 R_LOSS_cm-3_s-1 NET_ABS_cm-3_s-1 BUDGET_REL\n");
  for (i = 0; i < n_layers; i++) {
    double cp_all = 0.0, cl_all = 0.0, rp_all = 0.0, rl_all = 0.0, abs_all = 0.0;
    for (s = 0; s < n_states; s++) cprod[s] = closs[s] = rprod[s] = rloss[s] = 0.0;
    for (r = 0; r < n_reactions; r++) {
      double rf, rr, a, bv, c, d;
      int ia, ib, ic, id, idx[4], nu[4], nidx, q;
      if (!isfinite(rates_forward[i][r]) || rates_forward[i][r] <= 0.0) continue;
      ia = (reactant1_state[r] == 0) ? -1 : state_index(reactant1_state[r]);
      ib = (reactant2_state[r] == 0) ? -1 : state_index(reactant2_state[r]);
      ic = (product1_state[r] == 0) ? -1 : state_index(product1_state[r]);
      id = (product2_state[r] == 0) ? -1 : state_index(product2_state[r]);
      a = (ia < 0) ? density_total[i][species_index(reactant1_species[r])] : population_all[i][ia];
      bv = (ib < 0) ? density_total[i][species_index(reactant2_species[r])] : population_all[i][ib];
      c = (ic < 0) ? density_total[i][species_index(product1_species[r])] : population_all[i][ic];
      d = (id < 0) ? density_total[i][species_index(product2_species[r])] : population_all[i][id];
      rf = rates_forward[i][r] * (a) * (bv);
      rr = rates_reverse[i][r] * (c) * (d);
      reaction_stoichiometry(r, idx, nu, &nidx);
      for (q = 0; q < nidx; q++) {
        int st = idx[q], nusto = nu[q];
        if (nusto < 0) {
          closs[st] += (-nusto) * rf;
          cprod[st] += (-nusto) * rr;
        } else if (nusto > 0) {
          cprod[st] += nusto * rf;
          closs[st] += nusto * rr;
        }
      }
    }
    for (b = 0; b < n_bands; b++) {
      int lo = band_lower[b], up = band_upper[b];
      double qup = population_all[i][lo] * radiative_up[i][b], qdown = population_all[i][up] * radiative_down[i][b];
      rloss[lo] += qup;
      rprod[lo] += qdown;
      rprod[up] += qup;
      rloss[up] += qdown;
    }
    for (s = 0; s < n_species; s++) {
      long st;
      double cp = 0.0, cl = 0.0, rp = 0.0, rl = 0.0, absnet = 0.0, gross, budget;
      if (ground_state[s] < 0) continue;
      for (st = 0; st < n_states; st++) if (species_index(state_species[st]) == s) {
        double net = cprod[st] - closs[st] + rprod[st] - rloss[st], stgross = cprod[st] + closs[st] + rprod[st] + rloss[st], stbal = (stgross > 0.0) ? fabs(net) / stgross : 0.0;
        cp += cprod[st];
        cl += closs[st];
        rp += rprod[st];
        rl += rloss[st];
        absnet += fabs(net);
        if (stbal > maxbalance) {
          maxbalance = stbal;
          worstlev = i;
          worststate = st;
        }
      }
      gross = cp + cl + rp + rl;
      budget = (gross > 0.0) ? absnet / gross : 0.0;
      if (budget > maxbudget) maxbudget = budget;
      cp_all += cp;
      cl_all += cl;
      rp_all += rp;
      rl_all += rl;
      abs_all += absnet;
      fprintf(fp, "%.4f %.6e %.3f %d %s %.6e %.6e %.6e %.6e %.6e %.6e\n", altitude[i], pressure[i], temperature_all[i], species_ids[s], species_names[s], cp, cl, rp, rl, absnet, budget);
    }
    fprintf(fp, "%.4f %.6e %.3f 0 ALL %.6e %.6e %.6e %.6e %.6e %.6e\n", altitude[i], pressure[i], temperature_all[i], cp_all, cl_all, rp_all, rl_all, abs_all,(cp_all + cl_all + rp_all + rl_all > 0.0) ? abs_all / (cp_all + cl_all + rp_all + rl_all) : 0.0);
  }
  fprintf(fp, "# SUMMARY maximum_species_budget_rel=%.6e maximum_state_balance_rel=%.6e\n", maxbudget, maxbalance);
  if (worstlev >= 0) fprintf(fp, "# WORST_STATE z_km=%.4f SID=%d\n", altitude[worstlev], state_ids[worststate]);
  fprintf(fp, "# BAND_RATES: coefficients in s^-1; populations in cm^-3; Q rates in cm^-3 s^-1; positive Q_NET populates the upper state.\n");
  fprintf(fp, "# BAND_RATE z_km BID SPID NAME SID_UP SID_LOW PSG_UP PSG_LOW N_UP N_LOW A_DB A_EFF R_UP_DIFFUSE R_UP_SOLAR R_STIM_DIFFUSE R_STIM_SOLAR Q_UP_DIFFUSE Q_UP_SOLAR Q_STIM_DIFFUSE Q_STIM_SOLAR Q_SPONT Q_NET\n");
  for (i = 0; i < n_layers; i++) for (b = 0; b < n_bands; b++) {
    int up = band_upper[b], lo = band_lower[b];
    double nup = population_all[i][up], nlo = population_all[i][lo];
    fprintf(fp, "# BAND_RATE %.4f %d %d %s %d %d %d %d %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e\n", altitude[i], band_ids[b], state_species[up], species_names[species_index(state_species[up])], state_ids[up], state_ids[lo], psg_level_ids[up], psg_level_ids[lo], nup, nlo, band_Aul[b], radiative_einstein[i][b], radiative_up_diffuse[i][b], radiative_up_solar[i][b], radiative_stim_diffuse[i][b], radiative_stim_solar[i][b], nlo * radiative_up_diffuse[i][b], nlo * radiative_up_solar[i][b], nup * radiative_stim_diffuse[i][b], nup * radiative_stim_solar[i][b], nup * radiative_einstein[i][b], radiative_net[i][b]);
  }
  if (fclose(fp) != 0) stop_error("cannot finish rate diagnostics");
  free(cprod);
  free(closs);
  free(rprod);
  free(rloss);
  printf("Rate summary: %s\n", filename);
}

static void write_physics_diagnostics(const char *filename, const char *population_label) {
  double **C, **R, **pdiag_worst, *tau;
  int *bands;
  FILE *fp;
  long i, b, k, worst_i = -1, worst_b = -1, worst_net_i = -1, worst_net_b = -1;
  double maxidgross = 0.0, maxidnet = 0.0, maxabs = 0.0, worst_cancel = 0.0, balance, netperpop, rate_budget;
  long blev = -1, bst = -1, target_gain = 0, total_gain = 0;
  double most_negative_target = 0.0, most_negative_total = 0.0, max_gain_ray = 0.0;
  long overlap_windows = 0;
  if (!radiative_net || !radiative_up || !radiative_down || !radiative_einstein) stop_error("physics diagnostics requested before radiative operator exists");
  for (i = 0; i < n_layers; i++) for (b = 0; b < n_bands; b++) {
    double nlo = population_all[i][band_lower[b]], nup = population_all[i][band_upper[b]], up = nlo * radiative_up[i][b], stim = nup * radiative_stim[i][b], spont = nup * radiative_einstein[i][b], qrate = up - stim - spont;
    double d = fabs(qrate - radiative_net[i][b]), gross = fabs(up) + fabs(stim) + fabs(spont), netscale = fmax(1.0, fmax(fabs(qrate), fabs(radiative_net[i][b]))), relgross = d / fmax(1.0, gross), relnet = d / netscale;
    if (relgross > maxidgross) {
      maxidgross = relgross;
      worst_i = i;
      worst_b = b;
    }
    if (relnet > maxidnet) {
      maxidnet = relnet;
      worst_net_i = i;
      worst_net_b = b;
      worst_cancel = gross / netscale;
    }
    if (d > maxabs) maxabs = d;
    if (tau_total_min[i][b] < 0.0) {
      target_gain++;
      if (tau_total_min[i][b] < most_negative_target) most_negative_target = tau_total_min[i][b];
    }
    if (tau_band_min[i][b] < 0.0) {
      double g = -tau_band_min[i][b] / 0.0198550717512319;
      total_gain++;
      if (tau_band_min[i][b] < most_negative_total) most_negative_total = tau_band_min[i][b];
      if (g > max_gain_ray) max_gain_ray = g;
    }
  }
  balance = physical_balance_metrics(&netperpop, &blev, &bst, &rate_budget, NULL, NULL);
  build_window_worklist();
  for (k = 0; k < n_window_work; k++)
  if (window_offset[k + 1] - window_offset[k] > 1) overlap_windows++;
  C = array2D(n_layers,n_states,1);
    R = array2D(n_layers,n_states,1);
    pdiag_worst = array2D(n_bands,8,1);
    tau = array1D(n_bands,1);
  bands = malloc(n_bands*sizeof(int));
  if (!bands) stop_error("passive diagnostic allocation failed");
  for (i=0;i<n_layers;i++) {
    const double *n=population_all[i];
    for (long r=0;r<n_reactions;r++) {
      if (reversible[r] == -1 || !(rates_forward[i][r]>0.0)) continue;
      int ia=reactant1_state[r] ? state_index(reactant1_state[r]) : -1, ib=reactant2_state[r] ? state_index(reactant2_state[r]) : -1;
      int ic=product1_state[r] ? state_index(product1_state[r]) : -1, id=product2_state[r] ? state_index(product2_state[r]) : -1, idx[4], nu[4], nc;
      double a=ia<0 ? density_total[i][species_index(reactant1_species[r])] : n[ia], bb=ib<0 ? density_total[i][species_index(reactant2_species[r])] : n[ib];
      double c=ic<0 ? density_total[i][species_index(product1_species[r])] : n[ic], d=id<0 ? density_total[i][species_index(product2_species[r])] : n[id];
      reaction_stoichiometry(r,idx,nu,&nc);
      for (int q=0;q<nc;q++) {
        int st=idx[q];
        if (nu[q]<0) C[i][st]+=(-nu[q])*rates_forward[i][r]*(ia==st ? bb : a);
        if (nu[q]>0) C[i][st]+=nu[q]*rates_reverse[i][r]*(ic==st ? d : c);
      }
    }
    for (b=0;b<n_bands;b++) {
      R[i][band_upper[b]]+=radiative_down[i][b];
      R[i][band_lower[b]]+=radiative_up[i][b];
    }
    for (long st=0;st<n_states;st++) if (!isfinite(C[i][st]) || C[i][st]<0.0 || !isfinite(R[i][st]) || R[i][st]<0.0) stop_error("invalid passive diagnostic relaxation frequency");
  }
  for (long w=-1;w<n_window_work;w++) {
    long nb=0, begin=0, nf=0, np=n_bands;
    double *grid=NULL;
    int *fds=NULL;
    for (b=0;b<n_bands;b++) if (w<0 ? passive_window[b]==-1 : passive_in_window(b,w)) bands[nb++]=(int)b;
    if (!nb) continue;
    if (w>=0) {
      begin=window_offset[w]; nf=window_offset[w+1]-begin; np=file_points[begin];
      grid=read_band_frequency(begin);
      if (!ckbands_mode) {
        fds=malloc(nf*sizeof(int));
        if (!fds) stop_error("passive diagnostic opacity allocation failed");
        for (long j=0;j<nf;j++) if ((fds[j]=open(file_names[begin+j],O_RDONLY))<0) stop_error("cannot open passive diagnostic opacity");
      }
    }
    for (long p0=0;p0<np;p0+=chunk_size) {
      long nblock=np-p0<chunk_size ? np-p0 : chunk_size;
      double ***kaps=w>=0 ? read_opacity_chunk(fds,begin,nf,p0,nblock) : NULL;
      for (long p=p0;p<p0+nblock;p++) {
        if (w<0 && passive_window[p]!=-1) continue;
        double wn=w>=0 ? grid[p] : passive_center[p], occ=1.0/(200.0*planck*light_speed*light_speed*pow(100.0*wn,3.0));
        for (i=0;i<n_layers;i++) {
          double missing=0.0, background=0.0, path=cell_thickness[i]*100.0, fraction;
          for (long j=0;j<nb;j++) {
            b=bands[j]; tau[j]=0.0;
            if (w<0 && b!=p) continue;
            int up=band_upper[b], lo=band_lower[b];
            double z=(wn-passive_center[b])/passive_sigma[b], ratio=state_degeneracy[up]/state_degeneracy[lo];
            if (w>=0 && fabs(z)>4.0) continue;
            double pa, pe;
            if (w>=0) passive_profiles(b,i,wn,&pa,&pe);
            else pa=pe=1.0/(passive_sigma[b]*sqrt(2*pi));
            double k=band_Aul[b]*occ*(planck*light_speed)*wn/(4*pi*1.0e-6);
            tau[j]=k*(ratio*pa*population_all[i][lo]-pe*population_all[i][up])*path;
            if (!isfinite(tau[j])) stop_error("non-finite estimated passive opacity");
            missing+=fabs(tau[j]);
          }
          if (!isfinite(missing)) stop_error("non-finite total estimated passive opacity");
          if (missing<0.1) continue;
          for (long j=0;j<nf;j++) {
            b=file_band[begin+j]; int up=band_upper[b], lo=band_lower[b];
            double kabs,kstim,eup,apw;
            spectral_band_coeff(i,up,lo,wn,kaps[j][i][p-p0]*inv_avogadro/band_abundance[b],&kabs,&kstim,&eup,&apw);
            background+=(kabs*population_all[i][lo]-kstim*population_all[i][up])*path;
          }
          if (!isfinite(background)) stop_error("non-finite background opacity");
          fraction=missing/(missing+fmax(0.0,background));
          if (fraction<0.1) continue;
          for (long j=0;j<nb;j++) if (fabs(tau[j])>=0.1) {
            b=bands[j]; int up=band_upper[b], lo=band_lower[b], sp=species_index(state_species[up]);
            double ru=R[i][up]/fmax(tiny,R[i][up]+C[i][up]), rl=R[i][lo]/fmax(tiny,R[i][lo]+C[i][lo]);
            double score=fmin(fmin(fabs(tau[j]),fraction),fmax(ru,lo==ground_state[sp] ? 0.0 : rl));
            if (score>=0.1 && score>pdiag_worst[b][0]) {
              pdiag_worst[b][0]=score; pdiag_worst[b][1]=altitude[i]; pdiag_worst[b][2]=wn; pdiag_worst[b][3]=tau[j];
              pdiag_worst[b][4]=background; pdiag_worst[b][5]=fraction; pdiag_worst[b][6]=ru; pdiag_worst[b][7]=rl;
            }
          }
        }
      }
      if (kaps) free3D(kaps,nf,n_layers);
    }
    if (fds) for (long j=0;j<nf;j++) close(fds[j]);
    free(fds); free(grid);
  }
  for (b=0;b<n_bands;b++) if (pdiag_worst[b][0]>=0.1)
    fprintf(stderr,"Passive warn: BID %d z=%.1f km wn=%.2f cm-1 | tau=%.3e background=%.3e missing fraction=%.3f | R/(C+R) up=%.3f lo=%.3f\n",band_ids[b],pdiag_worst[b][1],pdiag_worst[b][2],pdiag_worst[b][3],pdiag_worst[b][4],pdiag_worst[b][5],pdiag_worst[b][6],pdiag_worst[b][7]);
  free2D(C,n_layers); free2D(R,n_layers); free2D(pdiag_worst,n_bands); free(tau); free(bands);
  fp = fopen(filename, "w");
  if (!fp) stop_error("cannot create physics-diagnostics output");
  fprintf(fp, "# NLTE solver physics/convergence audit\n");
  fprintf(fp, "# Population state used: %s\n", population_label);
  fprintf(fp, "# Solver: literature full Curtis-matrix iteration; all modeled states at all altitude layers are solved simultaneously.\n");
  fprintf(fp, "# Radiative physics: resolved CKM extinction/emissivity plus automatic passive-band emissivity, radiative rates, and Curtis terms.\n");
  fprintf(fp, "# Passive opacity is neglected; their Einstein-A transitions sample up to two selected CKM windows, or boundary radiation if the center is not bracketed.\n");
  fprintf(fp, "# Separated-band kernels: normalized by LTE lower-state fraction and stimulated emission; input reference weighting is removed here.\n");
  fprintf(fp, "# Resolved-band kernels derive from normalized opacity; passive-band kernels derive from DB Einstein-A and normalized, thermally paired Gaussian envelopes.\n");
  fprintf(fp, "# Correlated-k mixture transfer uses summed modeled-species extinction at matching g indices in each spectral window.\n");
  fprintf(fp, "# This assumes co-monotonic cross-species opacity ranks; representative g-centroid wavenumbers and within-bin covariance remain approximate.\n");
  fprintf(fp, "# No negative-opacity/source clipping and no reconstructed RUP=(Q+nA)/D are used.\n");
  fprintf(fp, "#\n# GLOBAL_CHECKS\n");
  fprintf(fp, "FORMAL_RATE_IDENTITY_MAX_GROSS_REL %.12e\n", maxidgross);
  fprintf(fp, "FORMAL_RATE_IDENTITY_MAX_NET_REL_DIAGNOSTIC %.12e\n", maxidnet);
  fprintf(fp, "FORMAL_RATE_IDENTITY_MAX_ABS_cm-3_s-1 %.12e\n", maxabs);
  if (worst_i >= 0 && worst_b >= 0) fprintf(fp, "FORMAL_RATE_IDENTITY_WORST_GROSS z_km %.6f BID %d\n", altitude[worst_i], band_ids[worst_b]);
  if (worst_net_i >= 0 && worst_net_b >= 0) {
    fprintf(fp, "FORMAL_RATE_IDENTITY_WORST_NET z_km %.6f BID %d\n", altitude[worst_net_i], band_ids[worst_net_b]);
    fprintf(fp, "FORMAL_RATE_IDENTITY_WORST_NET_CANCELLATION %.12e\n", worst_cancel);
  }
  fprintf(fp, "PHYSICAL_STATE_BALANCE_MAX_REL %.12e\n", balance);
  fprintf(fp, "PHYSICAL_RATE_BUDGET_MAX_REL %.12e\n", rate_budget);
  fprintf(fp, "# PHYSICAL_RATE_BUDGET_MAX_REL is diagnostic only: max_{layer,species} sum_s |net_s|/sum_s gross_s.\n");
  fprintf(fp, "# PHYSICAL_STATE_BALANCE_MAX_REL is the strict state-resolved stopping criterion.\n");
  fprintf(fp, "PHYSICAL_STATE_NET_PER_POP_MAX_s-1 %.12e\n", netperpop);
  if (blev >= 0 && bst >= 0) fprintf(fp, "PHYSICAL_STATE_BALANCE_WORST z_km %.6f SID %d\n", altitude[blev], state_ids[bst]);
  fprintf(fp, "TARGET_GAIN_BAND_LEVEL_COUNT %ld\n", target_gain);
  fprintf(fp, "TOTAL_GAIN_BAND_LEVEL_COUNT %ld\n", total_gain);
  fprintf(fp, "MOST_NEGATIVE_TARGET_TAU %.12e\n", most_negative_target);
  fprintf(fp, "MOST_NEGATIVE_TOTAL_TAU %.12e\n", most_negative_total);
  fprintf(fp, "MAX_NEGATIVE_RAY_OPTICAL_DEPTH %.12e\n", max_gain_ray);
  fprintf(fp, "ACTIVE_EXPLICIT_FILES %ld\n", n_files);
  fprintf(fp, "ACTIVE_SPECTRAL_WINDOWS %ld\n", n_window_work);
  fprintf(fp, "WINDOWS_WITH_MULTIPLE_EXPLICIT_BANDS %ld\n", overlap_windows);
  fprintf(fp, "#\n# CURTIS_MATRIX_METHOD\n");
  fprintf(fp, "# Modified Curtis iteration with a reduced physical-fraction SEE inner solve per radiative rebuild.\n");
  fprintf(fp, "# Radiative operator: fixed old transmittance; overlapping explicit emissivities coupled through the full depth response matrix.\n");
  fprintf(fp, "# Collision nonlinearity: exact bilinear residual and Jacobian in physical population fractions.\n");
  fprintf(fp, "# Linear solve: reduced excited-fraction Jacobian using dense LU with row equilibration and refinement.\n");
  fprintf(fp, "# Positivity: physical fraction bounds [%.6g, 1] for excited and ground states.\n", tiny);
  fprintf(fp, "# Conservation: ground fractions eliminated exactly; no log-population Newton variables.\n");
  fprintf(fp, "CURTIS_MATRIX_DIMENSION %ld\n", n_states * n_layers);
  fprintf(fp, "CURTIS_RADIATIVE_BASE_IDENTITY_MAX_GROSS_REL %.12e\n", cm_radiative_identity);
  fprintf(fp, "CURTIS_FULL_BASE_IDENTITY_MAX_GROSS_REL %.12e\n", cm_full_identity);
  fprintf(fp, "#\n# CONVERGENCE_CRITERIA\n");
  fprintf(fp, "# Stop only if refreshed species rate-budget AND worst-state balance, Tvib, mass-change and conservation pass.\n");
  fprintf(fp, "# Tvib: largest absolute temperature change over all excited states and layers (K).\n");
  fprintf(fp, "# Species mass change: max over layers/species of sum_s |n_new_s-n_old_s| / N_species.\n");
  fprintf(fp, "# Conservation: max over layers/species of |sum_s n_s-N_species| / N_species.\n");
  fprintf(fp, "# Convergence also REQUIRES strict worst-state production-loss balance.\n");
  fprintf(fp, "# Rate budget in each history row is refreshed AFTER the accepted population update.\n");
  fprintf(fp, "CONVERGENCE_TVIB_TOL_K %.12e\n", tvib_tolerance);
  fprintf(fp, "CONVERGENCE_MASS_CHANGE_TOL %.12e\n", mass_tolerance);
  fprintf(fp, "CONVERGENCE_CONSERVATION_TOL %.12e\n", conservation_tolerance);
  fprintf(fp, "CONVERGENCE_RATE_BUDGET_TOL %.12e\n", rate_tolerance);
  fprintf(fp, "CONVERGENCE_STATE_BALANCE_TOL %.12e\n", state_tolerance);
  fprintf(fp, "# Live detailed history is also stored in convergence_history.txt, replaced after each iteration.\n");
  fprintf(fp, "#\n# CONVERGENCE_HISTORY\n");
  fprintf(fp, "# iter refreshed_balance_rel refreshed_max_net_per_pop_s-1 relative_population_change " "matrix_linear_equation_residual change_z_km change_SID balance_z_km balance_SID " "refreshed_rate_budget_rel species_mass_change_rel species_conservation_rel " "budget_z_km budget_SPID max_dTvib_K dTvib_z_km dTvib_SID\n");
  for (k = 0; k < n_convergence; k++) {
    double cz = (history_change_lev[k] >= 0) ? altitude[history_change_lev[k]] : NAN;
    int cs = (history_change_state[k] >= 0) ? state_ids[history_change_state[k]] : 0;
    double bz = (history_bal_lev[k] >= 0) ? altitude[history_bal_lev[k]] : NAN;
    int bs = (history_bal_state[k] >= 0) ? state_ids[history_bal_state[k]] : 0;
    double rz = (history_rate_lev[k] >= 0) ? altitude[history_rate_lev[k]] : NAN;
    int rsp = (history_rate_sp[k] >= 0) ? species_ids[history_rate_sp[k]] : 0;
    double tz = (history_tvib_lev[k] >= 0) ? altitude[history_tvib_lev[k]] : NAN;
    int ts = (history_tvib_state[k] >= 0) ? state_ids[history_tvib_state[k]] : 0;
    fprintf(fp, "%ld %.12e %.12e %.12e %.12e %.6f %d %.6f %d %.12e %.12e %.12e %.6f %d %.12e %.6f %d\n", k + 1, history_balance[k], history_netperpop[k], history_change[k], history_matrix_resid[k], cz, cs, bz, bs, history_rate_budget[k], history_mass_change[k], history_conservation[k], rz, rsp, history_tvib_change[k], tz, ts);
  }
  fprintf(fp, "#\n# LAYER_RADIATIVE_AUDIT\n");
  fprintf(fp, "# z_km P_Pa T_K SUM_ABS_Q_FORMAL_cm-3_s-1 SUM_GROSS_RADIATIVE_cm-3_s-1 MAX_IDENTITY_GROSS_REL MIN_TARGET_TAU MIN_TOTAL_TAU GAIN_BAND_COUNT\n");
  for (i = 0; i < n_layers; i++) {
    double absq = 0.0, gross_total = 0.0, worst = 0.0, mintarget = 0.0, mintotal = 0.0;
    long gains = 0;
    for (b = 0; b < n_bands; b++) {
      double nlo = population_all[i][band_lower[b]], nup = population_all[i][band_upper[b]], up = nlo * radiative_up[i][b], stim = nup * radiative_stim[i][b], spont = nup * radiative_einstein[i][b];
      double gross = fabs(up) + fabs(stim) + fabs(spont), rel = fabs(up - stim - spont - radiative_net[i][b]) / fmax(1.0, gross);
      absq += fabs(radiative_net[i][b]);
      gross_total += gross;
      if (rel > worst) worst = rel;
      if (tau_total_min[i][b] < mintarget) mintarget = tau_total_min[i][b];
      if (tau_band_min[i][b] < mintotal) {
        mintotal = tau_band_min[i][b];
        gains++;
      }
    }
    fprintf(fp, "%.4f %.6e %.3f %.6e %.6e %.6e %.6e %.6e %ld\n", altitude[i], pressure[i], temperature_all[i], absq, gross_total, worst, mintarget, mintotal, gains);
  }
  fclose(fp);
  printf("Output phys : %s\n", filename);
}

void free_all(void) {
  free(species_ids);
  free(molecule_ids);
  free(isotope_ids);
  free(species_abundance);
  if (species_names) freeChar2D(species_names, n_species);
  free(state_ids);
  free(state_species);
  free(vibrational_ids);
  free(psg_level_ids);
  free(state_energy);
  free(state_degeneracy);
  free(band_ids);
  free(band_upper_ids);
  free(band_lower_ids);
  free(band_upper);
  free(band_lower);
  free(band_separated);
  free(band_abundance);
  free(temperature_grid);
  free(reaction_ids);
  free(reactant1_species);
  free(reactant1_state);
  free(reactant2_species);
  free(reactant2_state);
  free(product1_species);
  free(product1_state);
  free(product2_species);
  free(product2_state);
  free(reversible);
  if (rate_table) free2D(rate_table, n_reactions);
  free(state_map);
  free(species_map);
  free(altitude);
  free(pressure);
  free(temperature_all);
  if (vmr) free2D(vmr, n_layers);
  if (density) free2D(density, n_layers);
  if (density_total) free2D(density_total, n_layers);
  if (population_all) free2D(population_all, n_layers);
  if (lte_population) free2D(lte_population, n_layers);
  if (rates_forward) free2D(rates_forward, n_layers);
  if (rates_reverse) free2D(rates_reverse, n_layers);
  if (radiative_net) free2D(radiative_net, n_layers);
  if (radiative_diffuse) free2D(radiative_diffuse, n_layers);
  if (radiative_solar) free2D(radiative_solar, n_layers);
  if (radiative_up) free2D(radiative_up, n_layers);
  if (radiative_up_diffuse) free2D(radiative_up_diffuse, n_layers);
  if (radiative_up_solar) free2D(radiative_up_solar, n_layers);
  if (radiative_stim) free2D(radiative_stim, n_layers);
  if (radiative_stim_diffuse) free2D(radiative_stim_diffuse, n_layers);
  if (radiative_stim_solar) free2D(radiative_stim_solar, n_layers);
  if (radiative_down) free2D(radiative_down, n_layers);
  if (radiative_einstein) free2D(radiative_einstein, n_layers);
  free(band_Aul);
  free(passive_window); free(passive_window_blue); free(passive_center); free(passive_sigma);
  if (passive_red_norm) free2D(passive_red_norm,n_bands);
  if (passive_blue_norm) free2D(passive_blue_norm,n_bands);
  if (tau_total_max) free2D(tau_total_max, n_layers);
  if (tau_total_min) free2D(tau_total_min, n_layers);
  if (tau_band_max) free2D(tau_band_max, n_layers);
  if (tau_band_min) free2D(tau_band_min, n_layers);
  free(window_offset);
  free(file_band);
  free(file_molecule);
  free(file_isotope);
  free(file_iteration);
  free(file_points);
  free(file_fields);
  free(file_data_offset);
  free(file_freq_offset);
  free(ckbands_data);
  ckbands_data = NULL;
  ckbands_size = 0;
  freeChar2D(file_names, files_allocated);
  free(band_windows);
  free(band_active);
  free(ground_state);
  free(cell_thickness);
}

static int fractions_to_pop(const double *x, double *n, const int *st_to_var, long nred) {
  long lev, s;
  for (lev = 0; lev < n_layers; lev++) {
    int sp;
    for (sp = 0; sp < n_species; sp++)
    if (ground_state[sp] >= 0) n[lev * n_states + ground_state[sp]] = density[lev][sp];
    for (s = 0; s < n_states; s++) {
      int v = st_to_var[s];
      if (v >= 0) {
        int sp = species_index(state_species[s]);
        double fraction = x[lev * nred + v];
        if (!isfinite(fraction) || fraction < tiny || fraction > 1.0) return 0;
        double ni = fraction * density[lev][sp];
        if (!(ni > 0.0) || !isfinite(ni)) return 0;
        n[lev * n_states + s] = ni;
        n[lev * n_states + ground_state[sp]] -= ni;
      }
    }
    for (sp = 0; sp < n_species; sp++)
    if (ground_state[sp] >= 0) {
      double ng = n[lev * n_states + ground_state[sp]];
      double fraction = ng / density[lev][sp];
      if (!(ng > 0.0) || !isfinite(ng) || !isfinite(fraction) || fraction < tiny || fraction > 1.0) return 0;
    }
  }
  return 1;
}

static void state_production_loss(long lev, const double *n, double *prod, double *loss) {
  long s, r, b;
  for (s = 0; s < n_states; s++) {
    prod[s] = 0.0;
    loss[s] = 0.0;
  }
  for (r = 0; r < n_reactions; r++) {
    int ia, ib, ic, id, idx[4], nu[4], nidx, q;
    double a, bb, c, d, rf, rr;
    if (!(rates_forward[lev][r] > 0.0)) continue;
    ia = (reactant1_state[r] == 0) ? -1 : state_index(reactant1_state[r]);
    ib = (reactant2_state[r] == 0) ? -1 : state_index(reactant2_state[r]);
    ic = (product1_state[r] == 0) ? -1 : state_index(product1_state[r]);
    id = (product2_state[r] == 0) ? -1 : state_index(product2_state[r]);
    a = (ia < 0) ? density_total[lev][species_index(reactant1_species[r])] : n[ia];
    bb = (ib < 0) ? density_total[lev][species_index(reactant2_species[r])] : n[ib];
    c = (ic < 0) ? density_total[lev][species_index(product1_species[r])] : n[ic];
    d = (id < 0) ? density_total[lev][species_index(product2_species[r])] : n[id];
    rf = rates_forward[lev][r] * a * bb;
    rr = rates_reverse[lev][r] * c * d;
    reaction_stoichiometry(r, idx, nu, &nidx);
    for (q = 0; q < nidx; q++) {
      int st = idx[q];
      if (nu[q] > 0) {
        prod[st] += nu[q] * rf;
        loss[st] += nu[q] * rr;
      }
      if (nu[q] < 0) {
        prod[st] -= nu[q] * rr;
        loss[st] -= nu[q] * rf;
      }
    }
  }
  for (b = 0; b < n_bands; b++) {
    int lo = band_lower[b], up = band_upper[b];
    double rup = n[lo] * radiative_up[lev][b], rdown = n[up] * radiative_down[lev][b];
    prod[lo] += rdown;
    loss[lo] += rup;
    prod[up] += rup;
    loss[up] += rdown;
  }
}

static double fixed_see_relative_metrics(const double *F, const double *n, const int *vs, long ns, double *relative_rms, double *rate_budget) {
  long lev, a;
  long double sum2 = 0.0L;
  double worst = 0.0, budget = 0.0, *abs_net_sp = array1D(n_species, 1), *gross_sp = array1D(n_species, 1), *prod = array1D(n_states, 0);
  double *loss = array1D(n_states, 0);
  if (!prod || !loss || !abs_net_sp || !gross_sp) stop_error("fixed SEE balance allocation failed");
  for (lev = 0; lev < n_layers; lev++) {
    int p;
    for (p = 0; p < n_species; p++) {
      abs_net_sp[p] = 0.0;
      gross_sp[p] = 0.0;
    }
    state_production_loss(lev, n + lev * n_states, prod, loss);
    for (a = 0; a < ns; a++) {
      int st = vs[a], sp = species_index(state_species[st]);
      double gross = prod[st] + loss[st], net = F[lev * ns + a] * density[lev][sp], rel;
      if (gross > 0.0) rel = fabs(net) / gross;
      else rel = (net == 0.0) ? 0.0 : INFINITY;
      if (rel > worst) worst = rel;
      sum2 += (long double) rel * (long double) rel;
      abs_net_sp[sp] += fabs(net);
      gross_sp[sp] += gross;
    }
    for (p = 0; p < n_species; p++) if (gross_sp[p] > 0.0) budget = fmax(budget, abs_net_sp[p] / gross_sp[p]);
  }
  free(prod);
  free(loss);
  free(abs_net_sp);
  free(gross_sp);
  if (rate_budget) * rate_budget = budget;
  if (relative_rms) * relative_rms = sqrt((double)(sum2 / (long double)(n_layers * ns)));
  return worst;
}

static int reduced_see(const double *x, double *n, double *F, double *J, const double *rad, const double *offset, double *cr, double *cj, const int *vs, const int *sv, long ns, double *rms) {
  long row, col, lev, nvar = n_layers * ns;
  long double sum2 = 0.0L;
  if (!fractions_to_pop(x, n, sv, ns)) return 0;
  if (J) memcpy(J, rad,(size_t) nvar * (size_t) nvar * sizeof(double));
  for (row = 0; row < nvar; row++) {
    long double val = (long double) offset[row];
    for (col = 0; col < nvar; col++) val += (long double)((rad)[(row) * (nvar) + (col)]) * (long double) x[col];
    F[row] = (double) val;
  }
  for (lev = 0; lev < n_layers; lev++) {
    long a;
    exact_collision_residual_jacobian_level(lev, n + lev * n_states, cr, J ? cj : NULL);
    for (a = 0; a < ns; a++) {
      int st = vs[a], p = species_index(state_species[st]);
      long rowi = lev * ns + a;
      double ni = density[lev][p];
      F[rowi] += cr[st] / ni;
      if (J) {
        long b;
        for (b = 0; b < ns; b++) {
          int colst = vs[b], q = species_index(state_species[colst]);
          double dr = cj[st * n_states + colst] - cj[st * n_states + ground_state[q]];
          ((J)[(rowi) * (nvar) + (lev * ns + b)]) += dr * density[lev][q] / ni;
        }
      }
      if (!isfinite(F[rowi])) return 0;
    }
  }
  for (row = 0; row < nvar; row++) sum2 += (long double) F[row] * F[row];
  *rms = sqrt((double)(sum2 / (long double) nvar));
  return isfinite(*rms);
}
