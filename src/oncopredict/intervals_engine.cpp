// Repeated paired survival benchmark for two-dimensional synthetic inputs.
// Python supplies every partition and permutation from the original benchmark.
// This source intentionally implements only the fixed Step 7 comparison.
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
constexpr int MAX_N = 512;
constexpr int STARTS = 5, PARTITIONS = 10, FOLDS = 3, P = 7;
struct Row { double a, b, t; int w, event; };
struct Beta { double a = 0., b = 0.; };
struct Moments {
    double s = 0., a = 0., b = 0., aa = 0., ab = 0., bb = 0.;
    void add(const Row &r, double z) {
        double u = z * r.a, v = z * r.b;
        s += z; a += u; b += v; aa += u*r.a; ab += u*r.b; bb += v*r.b;
    }
};

// Evaluate the original frequency-weighted Efron score and information matrix.
// Sorted risk sets allow each person to enter once per Newton step.
// Return -1 for numeric failure (abort the experiment), 0 for the prespecified
// constant-score fallback, 1 for a converged fit.
int fit(const Row *train, const int *sorted, int n, const int *ranks, int k, Beta &beta) {
    Row r[MAX_N];
    int count = 0, distinct = 0, events = 0;
    bool comparable = false;
    double ea = 0., eb = 0.;
    for (int i = 0; i < n; ++i) {
        const int idx = sorted[i];
        if (ranks && ranks[idx] >= k) continue;
        const Row &z = train[idx];
        r[count++] = z;
        if (z.event) {
            ++distinct;
            events += z.w;
            ea += z.a * z.w;
            eb += z.b * z.w;
            comparable |= z.t < r[0].t;
        }
    }
    if (distinct < 3 || !comparable) return 0;
    for (int iteration = 0; iteration < 20; ++iteration) {
        Moments risk;
        // Ridge penalty one, partial log likelihood averaged by event count.
        double g0 = beta.a*events - ea, g1 = beta.b*events - eb;
        double h00 = events, h01 = 0., h11 = events;
        for (int i = 0; i < count;) {
            int j = i, m = 0;
            Moments tied;
            do {
                const Row &z = r[j];
                const double v = z.w * std::exp(beta.a*z.a + beta.b*z.b);
                risk.add(z, v);
                if (z.event) { m += z.w; tied.add(z, v); }
                ++j;
            } while (j < count && r[j].t == r[i].t);
            for (int l = 0; l < m; ++l) {
                const double u = double(l)/m, inv = 1./(risk.s-u*tied.s);
                const double mu = (risk.a-u*tied.a)*inv, nu = (risk.b-u*tied.b)*inv;
                g0 += mu; g1 += nu;
                h00 += (risk.aa-u*tied.aa)*inv-mu*mu;
                h01 += (risk.ab-u*tied.ab)*inv-mu*nu;
                h11 += (risk.bb-u*tied.bb)*inv-nu*nu;
            }
            i = j;
        }
        const double det = h00*h11-h01*h01;
        const double da = (h11*g0-h01*g1)/det, db = (h00*g1-h01*g0)/det;
        beta.a -= da;
        beta.b -= db;
        if (!std::isfinite(beta.a) || !std::isfinite(beta.b) || !(det > 0.)) return -1;
        if (std::max(std::abs(da),std::abs(db)) < 1e-8) return 1;
    }
    return -1;
}

void similarities(const Row *tr, int n, double *matrix, double *dist) {
    int m = 0;
    for (int i = 0; i < n; ++i) {
        matrix[i*n+i] = 1.;
        for (int j = 0; j < i; ++j) {
            const double a = tr[i].a-tr[j].a, b = tr[i].b-tr[j].b;
            double q = a*a + b*b;
            matrix[i*n+j] = q;
            if (q > 0) dist[m++] = std::sqrt(q);
        }
    }
    double s = 1.;
    if (m) {
        std::nth_element(dist,dist+m/2,dist+m);
        s = dist[m/2];
        if (m%2 == 0) s = (s + *std::max_element(dist,dist+m/2))/2.;
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < i; ++j)
            matrix[i*n+j] = matrix[j*n+i] = std::exp(-matrix[i*n+j]/(2*s*s));
}

// Greedy coverage with a common random prefix and permutation-order tie breaks.
// Only the pre-review similarities, multiplicity and order are accessible.
void select_coverage(const double *kernel, int n, const double *mass,
                     const int *perm, int *ranks, int prefix, int limit, double tolerance) {
    double seen[MAX_N] = {};
    double gains[MAX_N];
    std::fill(ranks,ranks+n,n);
    for (int j = 0; j < limit; ++j) {
        int pick = perm[j];
        if (j >= prefix) {
            double best = -1.;
            for (int l = prefix; l < n; ++l) {
                int q = perm[l];
                if (ranks[q] < n) continue;
                double gain = 0.;
                const auto *values = kernel + q*n;
                for (int i = 0; i < n; ++i)
                    gain += mass[i]*std::max(0.,values[i]-seen[i]);
                gains[q] = gain;
                best = std::max(best,gain);
            }
            for (int l = prefix; l < n; ++l) {
                const int q = perm[l];
                if (ranks[q] == n && best-gains[q] <= tolerance) { pick = q; break; }
            }
        }
        ranks[pick] = j;
        for (int i = 0; i < n; ++i) seen[i] = std::max(seen[i],kernel[pick*n+i]);
    }
}

void scale(Row *train, int n, Row *test, int m, double *mass) {
    double a = 0., b = 0., total = 0.;
    for (int i = 0; i < n; ++i) {
        total += train[i].w;
        a += train[i].a*train[i].w;
        b += train[i].b*train[i].w;
    }
    a /= total; b /= total;
    double sa = 0., sb = 0.;
    for (int i = 0; i < n; ++i) {
        mass[i] = train[i].w/total;
        double x = train[i].a-a, y = train[i].b-b;
        sa += x*x*train[i].w; sb += y*y*train[i].w;
    }
    sa = std::sqrt(sa/total); sb = std::sqrt(sb/total);
    if (sa < 1e-12) sa = 1.;
    if (sb < 1e-12) sb = 1.;
    auto apply = [=](Row &r) { r.a = (r.a-a)/sa; r.b = (r.b-b)/sb; };
    for (int i = 0; i < n; ++i) apply(train[i]);
    for (int i = 0; i < m; ++i) apply(test[i]);
}

double credit(const Row *test, int n, Beta beta) {
    double score[MAX_N], value = 0.;
    for (int i = 0; i < n; ++i) score[i] = test[i].a*beta.a + test[i].b*beta.b;
    for (int i = 0; i < n; ++i) if (test[i].event)
        for (int j = 0; j < n; ++j) if (test[i].t < test[j].t)
            value += (score[i] > score[j] ? 1. : score[i] == score[j] ? 0.5 : 0.) *
                     double(test[i].w)*test[j].w;
    return value;
}

int run(int count, const double *x, const double *times, const int *events, const int *w,
        const int *folds, const int *perms, double *out, int *failures, double tolerance) {
    if (count < 6 || count > MAX_N) return -1;
    std::vector<double> matrix(count*count), dist(count*count/2);
    Row train[MAX_N], test[MAX_N];
    double mass[MAX_N];
    int sorted[MAX_N], ranks[2][MAX_N];
    for (int p = 0; p < PARTITIONS; ++p) {
        double wins[P] = {}, pairs = 0.;
        for (int f = 0; f < FOLDS; ++f) {
            int n = 0, m = 0;
            for (int i = 0; i < count; ++i) {
                Row row{x[2*i],x[2*i+1],times[i],w[i],events[i]};
                if (folds[p*count+i] == f) test[m++] = row;
                else train[n++] = row;
            }
            if (m != (count+FOLDS-1-f)/FOLDS) return -1;
            scale(train,n,test,m,mass);
            for (int i = 0; i < m; ++i) if (test[i].event)
                for (int j = 0; j < m; ++j) if (test[i].t < test[j].t)
                    pairs += double(test[i].w)*test[j].w;
            for (int i = 0; i < n; ++i) sorted[i] = i;
            std::sort(sorted,sorted+n,[&](int a, int b){return train[a].t > train[b].t;});
            similarities(train,n,matrix.data(),dist.data());
            Beta full;
            int used = fit(train,sorted,n,nullptr,n,full);
            if (used < 0) return -2;
            failures[0] += (1-used)*STARTS;
            wins[0] += credit(test,m,full)*STARTS;
            int prefix = (n+4)/5;
            for (int s = 0; s < STARTS; ++s) {
                const auto *perm = perms + ((p*FOLDS+f)*STARTS+s)*count;
                for (int i = 0; i < n; ++i) {
                    if (perm[i] < 0 || perm[i] >= n) return -1;
                    ranks[0][perm[i]] = i;
                }
                select_coverage(matrix.data(),n,mass,perm,ranks[1],prefix,(4*n+4)/5,tolerance);
                for (int a = 0; a < 2; ++a) for (int k = 2; k <= 4; ++k) {
                    int col = 3*a+k-1;
                    Beta beta;
                    used = fit(train,sorted,n,ranks[a],(k*n+4)/5,beta);
                    if (used < 0) return -2;
                    failures[col] += 1-used;
                    wins[col] += credit(test,m,beta);
                }
            }
        }
        if (pairs == 0) return 0;
        for (int j = 0; j < P; ++j) out[j] += wins[j]/(pairs*STARTS*PARTITIONS);
    }
    return 1;
}
} // namespace

extern "C" int intervals_eval(int n, const double *x, const double *t, const int *d, const int *w,
                          const int *folds, const int *perms, double *out, int *failures,
                          double tolerance) noexcept {
    try { return run(n,x,t,d,w,folds,perms,out,failures,tolerance); }
    catch (...) { return -3; }
}
