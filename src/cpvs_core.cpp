// Core of CPVS: group Sum of Single Effects (SuSiE) regression on Fourier
// bases (Section 2.1 and Supplement B of Bianco and Cappello, 2026), a cached
// evaluator of the segment ELBOs, the optimistic search for candidate change
// points (Section 2.2) and the information criteria used for pruning.
//
// The ELBO is exact: with one effect and known sigma2 it equals the log
// marginal likelihood. sigma2 has an inverse-gamma prior and a variational
// inverse-gamma posterior (or is fixed by the user).

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <unordered_map>
#include <cmath>
#include <set>
#include <algorithm>

using namespace arma;

// ---------------------------------------------------------------- settings
struct SusieSettings {
  int L;
  double sigma2;      // > 0: fixed; 0: estimated
  double tol;
  int maxit;
  double sigma0sq;    // prior variance of the intensities
  double A0, B0;      // inverse-gamma prior of sigma2
};

struct SusieFit {
  double elbo, sigma2, a_q, b_q;
  int iterations;
  bool converged;
  vec yhat, elbo_iter;
  mat alpha, mu1, mu2, s11, s12, s22;  // p x L, conditional on inclusion
  mat b1, b2;                          // p x L, E[b_l] = alpha * mu
};

static inline double ig_entropy(double a, double b) {
  return a + std::log(b) + R::lgammafn(a) - (1.0 + a) * R::digamma(a);
}

// SuSiE for group selection: y = sum_l [X1 b1_l + X2 b2_l] + eps, one shared
// indicator per effect for the sine and cosine column of a frequency.
static SusieFit susie_fit(const vec& y, const mat& X1, const mat& X2, const vec& pi0,
                          const SusieSettings& st) {
  const uword n = y.n_elem, p = X1.n_cols;
  const int L = st.L;
  const double nn = (double) n, s0 = st.sigma0sq;
  const bool est = !(st.sigma2 > 0);
  SusieFit out;
  out.alpha.zeros(p, L); out.mu1.zeros(p, L); out.mu2.zeros(p, L);
  out.s11.zeros(p, L); out.s12.zeros(p, L); out.s22.zeros(p, L);
  out.b1.zeros(p, L); out.b2.zeros(p, L);

  const vec G11 = sum(square(X1), 0).t(), G22 = sum(square(X2), 0).t(), G12 = sum(X1 % X2, 0).t();
  const double yy = dot(y, y);
  double A = est ? st.A0 + 0.5 * nn : 0.0;
  double B = 1.0, tau;
#ifdef CPVS_LEGACY
  tau = est ? 1.0 : 1.0 / st.sigma2;
  double s2m = est ? 1.0 : st.sigma2;
#else
  double vy = (n > 1) ? var(y) : 0.0;
  tau = est ? 1.0 / (vy > 0 ? vy : 1.0) : 1.0 / st.sigma2;
#endif

  mat F(n, L, fill::zeros);              // fitted contribution of each effect
  vec Ftot(n, fill::zeros), EXb2(L, fill::zeros), KL(L, fill::zeros);
  vec elbo(std::max(st.maxit, 1), fill::zeros);
  int it = 0;
  bool conv = false;

  if (L == 0) {
    double elb;
    if (est) {
      B = st.B0 + 0.5 * yy;
#ifdef CPVS_LEGACY
      double s2 = B / (A - 1.0);
      elb = -0.5 * nn * std::log(2 * M_PI * s2) - 0.5 / s2 * yy;
      out.sigma2 = s2;
#else
      double Elog = std::log(B) - R::digamma(A);
      elb = -0.5 * nn * std::log(2 * M_PI) - 0.5 * nn * Elog - 0.5 * (A / B) * yy
        + st.A0 * std::log(st.B0) - R::lgammafn(st.A0) - (st.A0 + 1.0) * Elog - st.B0 * A / B + ig_entropy(A, B);
      out.sigma2 = (A > 1.0) ? B / (A - 1.0) : B / A;
#endif
    } else {
      elb = -0.5 * nn * std::log(2 * M_PI * st.sigma2) - 0.5 / st.sigma2 * yy;
      out.sigma2 = st.sigma2;
    }
    out.elbo = elb; out.elbo_iter = vec(1, fill::value(elb));
    out.yhat.zeros(n); out.iterations = 0; out.converged = true;
    out.a_q = A; out.b_q = B;
    return out;
  }

  while (!conv) {
    it++;
    for (int l = 0; l < L; l++) {
      vec rl = y - Ftot + F.col(l);
      vec z1 = X1.t() * rl, z2 = X2.t() * rl;
      vec lbf(p);
      for (uword j = 0; j < p; j++) {
        double o11 = tau * G11(j) + 1.0 / s0, o12 = tau * G12(j), o22 = tau * G22(j) + 1.0 / s0;
        double det = o11 * o22 - o12 * o12;
        double S11 = o22 / det, S12 = -o12 / det, S22 = o11 / det;
        double m1 = tau * (S11 * z1(j) + S12 * z2(j)), m2 = tau * (S12 * z1(j) + S22 * z2(j));
        out.s11(j, l) = S11; out.s12(j, l) = S12; out.s22(j, l) = S22;
        out.mu1(j, l) = m1; out.mu2(j, l) = m2;
        lbf(j) = -std::log(s0) - 0.5 * std::log(det) + 0.5 * tau * (m1 * z1(j) + m2 * z2(j));
      }
      double mx = lbf.max();
      vec w = exp(lbf - mx) % pi0;
      double sw = sum(w);
      vec a = w / sw;
      out.alpha.col(l) = a;
      out.b1.col(l) = a % out.mu1.col(l);
      out.b2.col(l) = a % out.mu2.col(l);
      vec fl = X1 * out.b1.col(l) + X2 * out.b2.col(l);
      Ftot += fl - F.col(l);
      F.col(l) = fl;
#ifdef CPVS_LEGACY
      double lbf_model = mx + std::log(sw);
      double s2e = 1.0 / tau;
      double loglik_ser = lbf_model + accu(-0.5 * std::log(2 * M_PI) - 0.5 * std::log(s2e) - 0.5 * square(rl) / s2e);
      vec rr = y - Ftot;
      mat V1 = out.alpha % out.s11 + out.alpha % (1 - out.alpha) % square(out.mu1);
      mat V2 = out.alpha % out.s22 + out.alpha % (1 - out.alpha) % square(out.mu2);
      KL(l) = -loglik_ser - 0.5 * nn * std::log(2 * M_PI * s2m)
        - 0.5 / s2m * (dot(rr, rr) + dot(G11, sum(V1, 1)) + dot(G22, sum(V2, 1)));
#else
      vec m1 = out.mu1.col(l), m2 = out.mu2.col(l);
      vec S11 = out.s11.col(l), S12 = out.s12.col(l), S22 = out.s22.col(l);
      EXb2(l) = dot(a, G11 % (square(m1) + S11) + 2.0 * G12 % (m1 % m2 + S12) + G22 % (square(m2) + S22));
      double kl = 0.0;
      for (uword j = 0; j < p; j++) {
        if (a(j) > 0) kl += a(j) * std::log(a(j) / pi0(j));
        double ldS = std::log(S11(j) * S22(j) - S12(j) * S12(j));
        kl += a(j) * 0.5 * ((S11(j) + S22(j) + m1(j) * m1(j) + m2(j) * m2(j)) / s0 - 2.0 + 2.0 * std::log(s0) - ldS);
      }
      KL(l) = kl;
#endif
    }

    double el;
#ifdef CPVS_LEGACY
    vec rr = y - Ftot;
    mat V1 = out.alpha % out.s11 + out.alpha % (1 - out.alpha) % square(out.mu1);
    mat V2 = out.alpha % out.s22 + out.alpha % (1 - out.alpha) % square(out.mu2);
    double ERSS = dot(rr, rr) + dot(G11, sum(V1, 1)) + dot(G22, sum(V2, 1));
    if (est) {
      B = st.B0 + 0.5 * ERSS;
      s2m = B / (A - 1.0);
      tau = A / B;
      el = -0.5 * nn * std::log(2 * M_PI * s2m) - 0.5 / s2m * ERSS + accu(KL);
    } else {
      el = -0.5 * nn * std::log(2 * M_PI * s2m) - 0.5 / s2m * ERSS - accu(KL);
    }
    out.sigma2 = s2m;
#else
    vec rr = y - Ftot;
    double ERSS = dot(rr, rr) + accu(EXb2) - accu(sum(square(F), 0));
    double Elog;
    if (est) {
      B = st.B0 + 0.5 * ERSS;
      tau = A / B;
      Elog = std::log(B) - R::digamma(A);
    } else {
      Elog = std::log(st.sigma2);
    }
    el = -0.5 * nn * std::log(2 * M_PI) - 0.5 * nn * Elog - 0.5 * tau * ERSS - accu(KL);
    if (est) el += st.A0 * std::log(st.B0) - R::lgammafn(st.A0) - (st.A0 + 1.0) * Elog - st.B0 * tau + ig_entropy(A, B);
    out.sigma2 = est ? ((A > 1.0) ? B / (A - 1.0) : B / A) : st.sigma2;
#endif
    elbo(it - 1) = el;
    if (it > 1 && std::fabs(elbo(it - 1) - elbo(it - 2)) < st.tol) { conv = true; out.converged = true; }
    if (it >= st.maxit) { if (!conv) out.converged = false; conv = true; }
  }
  out.elbo_iter = elbo.head(it);
  out.elbo = elbo(it - 1);
  out.iterations = it;
  out.yhat = Ftot;
  out.a_q = A; out.b_q = B;
  return out;
}

static SusieSettings make_settings(int L, double sigma2, double tol, int maxit, double sigma0sq, double A0, double B0) {
  SusieSettings s;
  s.L = L; s.sigma2 = sigma2; s.tol = tol; s.maxit = maxit; s.sigma0sq = sigma0sq; s.A0 = A0; s.B0 = B0;
  return s;
}

// [[Rcpp::export(name = ".susie_group")]]
Rcpp::List susie_group_cpp(const arma::vec& y, const arma::mat& X1, const arma::mat& X2, int L,
                           double sigma2, double tol, int maxit, double sigma0sq,
                           const arma::vec& pi0, double A0, double B0) {
  SusieFit f = susie_fit(y, X1, X2, pi0, make_settings(L, sigma2, tol, maxit, sigma0sq, A0, B0));
  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("elbo") = f.elbo, Rcpp::Named("elbo_iter") = f.elbo_iter,
    Rcpp::Named("sigma2") = f.sigma2, Rcpp::Named("yhat") = f.yhat,
    Rcpp::Named("iterations") = f.iterations, Rcpp::Named("converged") = f.converged);
  if (L > 0) {
    // marginal posterior moments of b1 = sum_l b1_l and b2 = sum_l b2_l
    mat V1 = f.alpha % (f.s11 + square(f.mu1)) - square(f.b1);
    mat V2 = f.alpha % (f.s22 + square(f.mu2)) - square(f.b2);
    out["B1"] = sum(f.b1, 1); out["B2"] = sum(f.b2, 1);
    out["SigmaB1"] = sum(V1, 1); out["SigmaB2"] = sum(V2, 1);
    out["alpha"] = f.alpha;
    out["mu1"] = f.mu1; out["mu2"] = f.mu2;
    out["s2_1"] = f.s11; out["s2_2"] = f.s22; out["cov12"] = f.s12;
  }
  out["a_q_sigma2"] = f.a_q; out["b_q_sigma2"] = f.b_q;
  return out;
}

// ------------------------------------------------------------ segmenter
struct SegVal {
  double elbo;
  vec llik, pen;   // per series: log-likelihood at the fit, effective number of parameters
};

class Segmenter {
public:
  mat Y;            // T x d
  cube X1, X2;      // T x p x d
  mat PI;           // p x d
  SusieSettings st;
  std::unordered_map<unsigned long long, SegVal> cache;
  int nfits = 0;

  Segmenter(const mat& Y_, const cube& X1_, const cube& X2_, const mat& PI_, const SusieSettings& st_)
    : Y(Y_), X1(X1_), X2(X2_), PI(PI_), st(st_) {}

  // segment [a, b], 1-based inclusive
  const SegVal& eval(int a, int b) {
    unsigned long long key = (unsigned long long) a * (Y.n_rows + 2) + (unsigned long long) b;
    auto itc = cache.find(key);
    if (itc != cache.end()) return itc->second;
    const uword d = Y.n_cols;
    SegVal v;
    v.elbo = 0.0; v.llik.zeros(d); v.pen.zeros(d);
    for (uword i = 0; i < d; i++) {
      vec y = Y.col(i).subvec(a - 1, b - 1);
      mat A1 = X1.slice(i).rows(a - 1, b - 1), A2 = X2.slice(i).rows(a - 1, b - 1);
      SusieFit f = susie_fit(y, A1, A2, PI.col(i), st);
      nfits++;
      v.elbo += f.elbo;
      double s2 = f.sigma2;
#ifdef CPVS_LEGACY
      if (!(s2 > 0)) s2 = var(Y.col(i));
#endif
      vec res = y - f.yhat;
      v.llik(i) = -0.5 * y.n_elem * std::log(2 * M_PI * s2) - 0.5 * dot(res, res) / s2;
      double pe = 1.0;
      if (st.L > 0) pe += 2.0 * accu(1.0 - prod(1.0 - f.alpha, 1));
      v.pen(i) = pe;
    }
    auto res = cache.emplace(key, v);
    return res.first->second;
  }

  double split(int a, int b, int c) {     // left [a, c], right [c+1, b]
    return eval(a, c).elbo + eval(c + 1, b).elbo;
  }
};

// Optimistic search on [a, b] (Kovacs et al., 2020), as in the original
// implementation; local indices 1..len, split c means left = 1..c.
static void os_search(Segmenter& S, int a, int b, double nu, double thresh, double& cp, double& gain) {
  int len = b - a + 1;
  auto val = [&](int c) { return S.split(a, b, a + c - 1); };
  int l = 1, r = len;
  int lt = l, rt = r, t = (int) std::floor(l + nu * r / (1.0 + nu));
  int best = -1; double bestv = R_NegInf;
  while (true) {
    if (rt - lt <= 5) {
      if (lt == l) lt = l + 1;
      if (rt == r) rt = r - 1;
      for (int i = lt; i <= rt; i++) {
        double v = val(i);
        if (v > bestv) { bestv = v; best = i; }
      }
      break;
    }
    if ((rt - t) > (t - lt)) {
      int w = (int) std::floor(rt - (rt - t) * nu);
      if (val(w) > val(t)) { lt = t; t = w; } else { rt = w; }
    } else {
      int w = (int) std::floor(lt + (t - lt) * nu);
      if (val(w) > val(t)) { rt = t; t = w; } else { lt = w; }
    }
  }
  double g = (best > 0) ? bestv - S.eval(a, b).elbo : R_NegInf;
  gain = g;
  cp = (best > 0 && g > thresh) ? (double) (a + best - 1) : NA_REAL;
}

static void finalizer(Segmenter* p) { delete p; }

// [[Rcpp::export(name = ".seg_create")]]
SEXP seg_create(const arma::mat& Y, const arma::cube& X1, const arma::cube& X2, const arma::mat& PI,
                int L, double sigma2, double tol, int maxit, double sigma0sq, double A0, double B0) {
  Segmenter* s = new Segmenter(Y, X1, X2, PI, make_settings(L, sigma2, tol, maxit, sigma0sq, A0, B0));
  Rcpp::XPtr<Segmenter> ptr(s, true);
  return ptr;
}

// [[Rcpp::export(name = ".seg_eval")]]
Rcpp::List seg_eval(SEXP ptr, int a, int b) {
  Rcpp::XPtr<Segmenter> s(ptr);
  const SegVal& v = s->eval(a, b);
  return Rcpp::List::create(Rcpp::Named("elbo") = v.elbo, Rcpp::Named("llik") = v.llik, Rcpp::Named("pen") = v.pen);
}

// [[Rcpp::export(name = ".seg_nfits")]]
int seg_nfits(SEXP ptr) { Rcpp::XPtr<Segmenter> s(ptr); return s->nfits; }

// Candidate change points: optimistic search applied recursively to the
// segments defined by the change points found so far (binary segmentation).
// [[Rcpp::export(name = ".seg_search")]]
Rcpp::List seg_search(SEXP ptr, double nu, double thresh, double rate_c, int trace) {
  Rcpp::XPtr<Segmenter> s(ptr);
  const int n = s->Y.n_rows;
  const double w = rate_c * n;
  Rcpp::List cp_list, gain_list;
  std::vector<int> cp_set;
  std::set<std::pair<int, int>> done;

  double cp, gain;
  os_search(*s, 1, n, nu, thresh, cp, gain);
  done.insert({1, n});
  if (ISNAN(cp)) return Rcpp::List::create(Rcpp::Named("cp") = cp_list, Rcpp::Named("delbo") = gain_list);
  cp_set.push_back((int) cp);
  cp_list.push_back(Rcpp::IntegerVector::create((int) cp));
  gain_list.push_back(Rcpp::NumericVector::create(gain));
  if (trace) Rcpp::Rcout << "level 1: " << (int) cp << std::endl;

  int level = 1;
  while (true) {
    Rcpp::checkUserInterrupt();
    level++;
    std::vector<int> pts;
#ifdef CPVS_LEGACY
    pts.push_back(1);
#else
    pts.push_back(0);
#endif
    for (int c : cp_set) pts.push_back(c);
    pts.push_back(n);
    std::vector<std::pair<double, int>> found;     // (gain, cp)
    for (size_t k = 0; k + 1 < pts.size(); k++) {
#ifdef CPVS_LEGACY
      int a = pts[k], b = pts[k + 1];
#else
      int a = pts[k] + 1, b = pts[k + 1];
#endif
      if (b - a + 1 < 3) continue;
      if (done.count({a, b})) continue;
      done.insert({a, b});
#ifdef CPVS_LEGACY
      // v1.0: the sub-series starts at the previous change point and the
      // local index is shifted by one when mapped back
      os_search(*s, a, b, nu, thresh, cp, gain);
      if (!ISNAN(cp)) cp = cp + 1;
#else
      os_search(*s, a, b, nu, thresh, cp, gain);
#endif
      if (ISNAN(cp)) continue;
      int c = (int) cp;
      double mind = R_PosInf;
      for (int q : cp_set) mind = std::min(mind, (double) std::abs(q - c));
      if (mind > w && c - w > 1 && c + w < n) found.push_back({gain, c});
    }
    if (found.empty()) break;
    std::sort(found.begin(), found.end(), [](const std::pair<double, int>& x, const std::pair<double, int>& y) { return x.first > y.first; });
    Rcpp::IntegerVector cps; Rcpp::NumericVector gs;
    for (auto& f : found) { cps.push_back(f.second); gs.push_back(f.first); cp_set.push_back(f.second); }
    std::sort(cp_set.begin(), cp_set.end());
    cp_set.erase(std::unique(cp_set.begin(), cp_set.end()), cp_set.end());
    cp_list.push_back(cps); gain_list.push_back(gs);
    if (trace) Rcpp::Rcout << "level " << level << ": " << cps.size() << " new candidate(s)" << std::endl;
  }
  return Rcpp::List::create(Rcpp::Named("cp") = cp_list, Rcpp::Named("delbo") = gain_list);
}

// Information criterion of a partition (sum over series of the univariate
// criteria, as in the original implementation).
// [[Rcpp::export(name = ".seg_ic")]]
double seg_ic(SEXP ptr, Rcpp::IntegerVector cps, std::string IC) {
  Rcpp::XPtr<Segmenter> s(ptr);
  const int n = s->Y.n_rows, d = s->Y.n_cols, m = cps.size();
  std::vector<int> pts; pts.push_back(0);
  for (int c : cps) pts.push_back(c);
  pts.push_back(n);
  double total = 0.0;
  for (int i = 0; i < d; i++) {
    double llik = 0.0, sumlogpi = 0.0, penlen = 0.0, ptot = 0.0, mb = 0.0;
    for (size_t k = 0; k + 1 < pts.size(); k++) {
      const SegVal& v = s->eval(pts[k] + 1, pts[k + 1]);
      double nk = pts[k + 1] - pts[k];
      llik += v.llik(i); sumlogpi += std::log(v.pen(i));
      penlen += (v.pen(i) / 2.0 + 1.0) * std::log(nk);
      ptot += v.pen(i);
      mb += v.pen(i) * std::log(nk / n);
    }
    double ic;
    if (IC == "MDL") {
#ifdef CPVS_LEGACY
      double lm = std::log((double) m);
#else
      double lm = std::log((double) std::max(m, 1));
#endif
      ic = -llik + lm + (m + 1) * std::log((double) n) + sumlogpi + penlen;
    } else if (IC == "BIC") {
      ic = -llik + ptot / 2.0 * std::log((double) n);
    } else if (IC == "mBIC") {
      ic = -llik + ptot / 2.0 * std::log((double) n) + 0.5 * mb;
    } else {
      Rcpp::stop("IC must be one of 'MDL', 'BIC', 'mBIC'");
    }
    total += ic;
  }
  return total;
}
