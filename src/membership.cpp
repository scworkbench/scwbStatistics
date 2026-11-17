#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Utils.h>
#include <algorithm>
#include <cmath>
#include <climits>
#ifdef _OPENMP
#include <omp.h>
#endif
static int workers() {
#ifdef _OPENMP
  return std::max(1, std::min(2, omp_get_max_threads()));
#else
  return 1;
#endif
}

// Pure bounded numerical kernels. No bundle, storage, authority or R callback.
static void dimensions(SEXP x, int &nr, int &nc) {
  SEXP d = Rf_getAttrib(x, R_DimSymbol);
  if (TYPEOF(x) != REALSXP || TYPEOF(d) != INTSXP || XLENGTH(d) != 2)
    Rf_error("membership_contrast_summary: expected a double matrix.");
  nr = INTEGER(d)[0]; nc = INTEGER(d)[1];
}
static R_xlen_t member(SEXP group, R_xlen_t i, int nc) {
  double v = TYPEOF(group) == INTSXP ? INTEGER(group)[i] : REAL(group)[i];
  if (!std::isfinite(v) || v < 1 || v > nc || std::floor(v) != v)
    Rf_error("membership_contrast_summary: invalid source member index.");
  return static_cast<R_xlen_t>(v) - 1;
}
extern "C" SEXP C_scwbstats_membership_local(SEXP values, SEXP presence,
    SEXP groups, SEXP threshold, SEXP chunk) {
  int nf, nc; dimensions(values, nf, nc);
  SEXP pd = Rf_getAttrib(presence, R_DimSymbol);
  if (TYPEOF(presence) != LGLSXP || TYPEOF(pd) != INTSXP || XLENGTH(pd) != 2 ||
      INTEGER(pd)[0] != nf || INTEGER(pd)[1] != nc || TYPEOF(groups) != VECSXP || XLENGTH(groups) > INT_MAX)
    Rf_error("membership_contrast_summary: invalid numerical source axes.");
  int nq = static_cast<int>(XLENGTH(groups)); R_xlen_t maximum = 0, total = 0;
  for (int q = 0; q < nq; ++q) {
    SEXP g = VECTOR_ELT(groups, q);
    if (TYPEOF(g) != INTSXP && TYPEOF(g) != REALSXP)
      Rf_error("membership_contrast_summary: invalid membership index carrier.");
    maximum = std::max(maximum, XLENGTH(g)); total += XLENGTH(g);
    for (R_xlen_t j = 0; j < XLENGTH(g); ++j) member(g, j, nc);
  }
  int width = Rf_asInteger(chunk);
  if (width < 1 || width == NA_INTEGER) Rf_error("Invalid query chunk size.");
  double limit = Rf_asReal(threshold);
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 5));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 5));
  const char *labels[] = {"mean", "median", "detection", "n_valid", "n_present"};
  double *result[5];
  for (int i = 0; i < 5; ++i) {
    SEXP x = PROTECT(Rf_allocMatrix(REALSXP, nf, nq));
    SET_VECTOR_ELT(out, i, x); result[i] = REAL(x); UNPROTECT(1);
    SET_STRING_ELT(names, i, Rf_mkChar(labels[i]));
  }
  Rf_setAttrib(out, R_NamesSymbol, names);
  int threads = workers();
  double *storage = reinterpret_cast<double *>(R_alloc((maximum ? maximum : 1) * threads, sizeof(double)));
  R_xlen_t *offsets = reinterpret_cast<R_xlen_t *>(R_alloc(total ? total : 1, sizeof(R_xlen_t)));
  R_xlen_t *starts = reinterpret_cast<R_xlen_t *>(R_alloc(nq + 1, sizeof(R_xlen_t)));
  starts[0] = 0;
  for (int q = 0; q < nq; ++q) {
    SEXP g = VECTOR_ELT(groups, q); starts[q+1] = starts[q] + XLENGTH(g);
    for (R_xlen_t j = 0; j < XLENGTH(g); ++j) offsets[starts[q]+j] = nf * member(g, j, nc);
  }
  const double *x = REAL(values); const int *present = LOGICAL(presence);
  bool complete = true;
  for (R_xlen_t i = 0; i < XLENGTH(values); ++i)
    if (!std::isfinite(x[i]) || present[i] != TRUE) { complete = false; break; }
  for (int begin = 0; begin < nq; begin += std::min(width, nq - begin)) {
    R_CheckUserInterrupt(); int end = begin + std::min(width, nq - begin);
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
    for (int q = begin; q < end; ++q) {
      int worker = 0;
#ifdef _OPENMP
      worker = omp_get_thread_num();
#endif
      double *scratch = storage + worker * (maximum ? maximum : 1);
      R_xlen_t k = starts[q+1] - starts[q];
      for (int f = 0; f < nf; ++f) {
        long double sum = 0; R_xlen_t n = 0, np = complete ? k : 0, detected = 0, negative = 0, zero = 0;
        for (R_xlen_t j = 0; j < k; ++j) {
          R_xlen_t at = f + offsets[starts[q]+j];
          if (!complete) np += present[at] == TRUE;
          double v = x[at]; if (!complete && !std::isfinite(v)) continue;
          scratch[n++] = v; sum += static_cast<long double>(v);
          detected += v > limit; negative += v < 0; zero += v == 0;
        }
        R_xlen_t at = f + static_cast<R_xlen_t>(nf) * q;
        result[3][at] = static_cast<double>(n); result[4][at] = static_cast<double>(np);
        if (!n) { result[0][at] = result[1][at] = result[2][at] = NA_REAL; continue; }
        result[0][at] = static_cast<double>(sum / n);
        result[2][at] = static_cast<double>(detected) / n;
        R_xlen_t upper = n / 2, lower = (n - 1) / 2;
        if (negative <= lower && upper < negative + zero) result[1][at] = 0;
        else {
          std::nth_element(scratch, scratch + upper, scratch + n);
          double hi = scratch[upper];
          result[1][at] = (n % 2) ? hi : static_cast<double>(
            (static_cast<long double>(*std::max_element(scratch, scratch + upper)) + hi) / 2);
        }
      }
    }
  }
  UNPROTECT(2); return out;
}

extern "C" SEXP C_scwbstats_membership_cohort(SEXP query, SEXP local,
    SEXP indices, SEXP baseline, SEXP threshold, SEXP tolerance, SEXP drop) {
  int nf, nq; dimensions(query, nf, nq);
  if (TYPEOF(local) != VECSXP || XLENGTH(local) != 5 || TYPEOF(indices) != INTSXP)
    Rf_error("membership_contrast_summary: invalid cohort inputs.");
  const double *v[5];
  for (int i = 0; i < 5; ++i) {
    int a, b; dimensions(VECTOR_ELT(local, i), a, b);
    if (a != nf || b != nq) Rf_error("membership_contrast_summary: cohort axes changed.");
    v[i] = REAL(VECTOR_ELT(local, i));
  }
  R_xlen_t count = XLENGTH(indices);
  for (R_xlen_t j = 0; j < count; ++j)
    if (INTEGER(indices)[j] < 1 || INTEGER(indices)[j] > nq)
      Rf_error("membership_contrast_summary: invalid cohort query index.");
  int chosen = Rf_asInteger(baseline);
  if (chosen < 0 || chosen > 1) Rf_error("Invalid baseline index.");
  const double limit = Rf_asReal(threshold), tol = Rf_asReal(tolerance);
  bool omit = Rf_asLogical(drop) == TRUE;
  const char *labels[] = {"n_queries_used", "n_reference_measurements_present",
    "n_reference_measurements_finite", "n_reference_measurements_used",
    "mean_query_value", "mean_reference_mean", "mean_reference_median",
    "mean_reference_baseline", "mean_paired_delta", "q25_paired_delta",
    "median_paired_delta", "q75_paired_delta", "iqr_paired_delta",
    "fraction_positive", "fraction_negative", "fraction_tied",
    "mean_query_detection", "mean_reference_detection", "mean_detection_delta"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 19));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 19)); double *r[19];
  for (int i = 0; i < 19; ++i) {
    SEXP x = PROTECT(Rf_allocVector(REALSXP, nf)); SET_VECTOR_ELT(out, i, x); r[i] = REAL(x); UNPROTECT(1);
    SET_STRING_ELT(names, i, Rf_mkChar(labels[i]));
  }
  Rf_setAttrib(out, R_NamesSymbol, names);
  int threads = workers(), failure = 0;
  double *storage = reinterpret_cast<double *>(R_alloc((count ? count : 1) * threads, sizeof(double)));
  const double *y = REAL(query); const int *selected = INTEGER(indices);
  R_CheckUserInterrupt();
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static) reduction(max:failure)
#endif
  for (int f = 0; f < nf; ++f) {
    int worker = 0, problem = 0;
#ifdef _OPENMP
    worker = omp_get_thread_num();
#endif
    double *delta = storage + worker * (count ? count : 1);
    long double sums[8] = {};
    double np = 0, nv = 0, used = 0; R_xlen_t n = 0, pos = 0, neg = 0, tie = 0;
    for (R_xlen_t j = 0; j < count; ++j) {
      int q = selected[j] - 1; R_xlen_t at = f + static_cast<R_xlen_t>(nf) * q;
      np += v[4][at]; nv += v[3][at];
      if (!std::isfinite(y[at]) || !std::isfinite(v[chosen][at])) {
        if (!omit) problem = std::max(problem, 1);
        continue;
      }
      double d = y[at] - v[chosen][at];
      if (!std::isfinite(d)) { problem = 2; continue; }
      delta[n++] = d; used += v[3][at];
      sums[0] += y[at]; sums[1] += v[0][at]; sums[2] += v[1][at]; sums[3] += v[chosen][at]; sums[4] += d;
      bool detect = y[at] > limit;
      sums[5] += detect; sums[6] += v[2][at]; sums[7] += static_cast<double>(detect) - v[2][at];
      pos += d > tol; neg += d < -tol; tie += std::fabs(d) <= tol;
    }
    if (problem) { failure = std::max(failure, problem); continue; }
    r[0][f] = n; r[1][f] = np; r[2][f] = nv; r[3][f] = used;
    if (!n) { for (int i = 4; i < 19; ++i) r[i][f] = NA_REAL; continue; }
    for (int i = 0; i < 5; ++i) r[4+i][f] = static_cast<double>(sums[i] / n);
    r[13][f] = static_cast<double>(pos) / n; r[14][f] = static_cast<double>(neg) / n; r[15][f] = static_cast<double>(tie) / n;
    for (int i = 0; i < 3; ++i) r[16+i][f] = static_cast<double>(sums[5+i] / n);
    // Select increasing type-7 ranks once; each later selection is restricted
    // to the unselected suffix. No sort or R statistic per paired observation.
    R_xlen_t ranks[6], ordered[6]; double weights[3];
    for (int i = 0; i < 3; ++i) {
      double h = static_cast<double>(n - 1) * (i + 1) / 4;
      R_xlen_t lo = static_cast<R_xlen_t>(std::floor(h)), hi = static_cast<R_xlen_t>(std::ceil(h));
      weights[i] = h - lo; ranks[2*i] = lo; ranks[2*i+1] = hi;
    }
    std::copy(ranks, ranks + 6, ordered); std::sort(ordered, ordered + 6);
    R_xlen_t previous = 0; bool have = false;
    for (int i = 0; i < 6; ++i) {
      if (i && ordered[i] == ordered[i-1]) continue;
      std::nth_element(delta + (have ? previous + 1 : 0), delta + ordered[i], delta + n);
      previous = ordered[i]; have = true;
    }
    for (int i = 0; i < 3; ++i) {
      double a = delta[ranks[2*i]], b = delta[ranks[2*i+1]], w = weights[i];
      r[9+i][f] = w == 0 ? a : (1-w)*a+w*b;
    }
    r[12][f] = r[11][f] - r[9][f];
  }
  if (failure == 2) Rf_error("membership_contrast_summary: finite paired subtraction overflowed.");
  if (failure == 1) Rf_error("membership_contrast_summary: empty reference or invalid query-self pair; select empty_query_policy=drop explicitly.");
  UNPROTECT(2); return out;
}
static const R_CallMethodDef calls[] = {
  {"C_scwbstats_membership_local", (DL_FUNC)&C_scwbstats_membership_local, 5},
  {"C_scwbstats_membership_cohort", (DL_FUNC)&C_scwbstats_membership_cohort, 7},
  {NULL, NULL, 0}
};
extern "C" void R_init_scwbStatistics(DllInfo *dll) {
  R_registerRoutines(dll, NULL, calls, NULL, NULL); R_useDynamicSymbols(dll, FALSE);
}
