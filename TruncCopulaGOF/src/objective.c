#include <R.h>
#include <Rinternals.h>
#include <limits.h>
#include <math.h>
#include <string.h>

/* An observation-grid axis in increasing transformed-rank order. The Y axis
   is reversed relative to the observed Y values. */
typedef struct {
    double *mass, *hazard, *rank, *jump, *rank_over_product;
} Margin;

static double *workspace(int n)
{
    return (double *) R_alloc(n, sizeof(double));
}

/* Solve t + exp(t) = a in log space, including very small jump masses. */
static double log_lambert(double a)
{
    double t = a > 1 ? log(a) - log1p(log(a) / a) : a - exp(a);
    for (int k = 0; k < 30; ++k) {
        double e = exp(t);
        double change = (t + e - a) / (1 + e);
        t -= change;
        if (fabs(change) < 2e-15 * (1 + fabs(t))) break;
    }
    return t;
}

static Margin margin_geometry(const double *log_mass, int n)
{
    Margin m = {workspace(n), workspace(n), workspace(n), workspace(n), workspace(n)};
    double maximum = log_mass[0], sum = 0;
    for (int i = 1; i < n; ++i) {
        if (log_mass[i] > maximum) maximum = log_mass[i];
    }
    for (int i = 0; i < n; ++i) {
        m.mass[i] = exp(log_mass[i] - maximum);
        sum += m.mass[i];
    }
    for (int i = 0; i < n; ++i) {
        m.mass[i] /= sum;
        if (m.mass[i] <= 0 || !R_FINITE(m.mass[i])) error("Mass underflow; no clipping");
    }
    m.hazard[0] = 1;
    m.rank[0] = log(m.mass[0]);
    for (int i = 1; i < n; ++i) {
        double log_hazard = log_lambert(log(m.mass[i]) - m.rank[i - 1]);
        m.hazard[i] = exp(log_hazard);
        m.rank[i] = log(m.mass[i]) - log_hazard;
    }
    double normalizer = m.rank[n - 1];
    for (int i = 0; i < n; ++i) m.rank[i] = exp(m.rank[i] - normalizer);

    double log_product = 0;
    for (int i = n - 1; i >= 0; --i) {
        double product = exp(log_product);
        m.jump[i] = i ? product * m.hazard[i] / (1 + m.hazard[i]) : product;
        m.rank_over_product[i] = m.rank[i] / product;
        if (i) log_product -= log1p(m.hazard[i]);
    }
    return m;
}

/* S(t) = (1-exp(-t))/t, and its derivative, with their limits at zero. */
static void exponential_ratio(double t, double *value, double *derivative)
{
    double term = 1, derivative_term = -.5;
    *value = 1;
    *derivative = 0;
    for (int k = 1; k <= 40; ++k) {
        term *= (-t) / (k + 1);
        if (k > 1) derivative_term *= (-t) * k / ((k - 1.0) * (k + 1));
        *value += term;
        *derivative += derivative_term;
        if (k >= 4 && fabs(term) < 1e-18 && fabs(derivative_term) < 1e-18) break;
    }
}

typedef enum { FRANK, FGM, PLACKETT } Family;

typedef struct {
    Family family;
    double theta, odds_minus_one, odds;
} Copula;

static Copula copula_parameters(SEXP family, double theta)
{
    if (TYPEOF(family) != STRSXP || XLENGTH(family) != 1 ||
        STRING_ELT(family, 0) == NA_STRING || !R_FINITE(theta))
        error("Invalid copula family or parameter.");
    const char *name = CHAR(STRING_ELT(family, 0));
    Copula c = {FRANK, theta, 0, 0};
    if (strcmp(name, "frank") == 0) return c;
    if (strcmp(name, "fgm") == 0) {
        if (fabs(theta) >= 1) error("FGM coefficient must lie strictly between -1 and 1.");
        c.family = FGM;
    } else if (strcmp(name, "plackett") == 0) {
        c.family = PLACKETT;
        c.odds = exp(fabs(theta));
        c.odds_minus_one = expm1(fabs(theta));
    } else {
        error("Unsupported copula family.");
    }
    return c;
}

/* Analytical log density and its three scores. The same expressions serve
   the likelihood, its fitted-law checks, and the multiplier projection. */
static void smooth_scores(const Copula *c, double u, double v,
                          double *logc, double *du, double *dv, double *dt)
{
    if (c->family == FGM) {
        double a = 1 - 2 * u, b = 1 - 2 * v;
        double interaction = c->theta * a * b;
        double density = 1 + interaction;
        *logc = log1p(interaction);
        *du = -2 * c->theta * b / density;
        *dv = -2 * c->theta * a / density;
        *dt = a * b / density;
        return;
    }

    /* Plackett log odds theta. For positive odds-minus-one, the discriminant
       1 + 2*d*w + d^2*(u-v)^2 is a sum of nonnegative terms. Reflection
       evaluates negative log odds without cancellation at the corners. */
    int reflected = c->theta < 0;
    if (reflected) v = 1 - v;
    double d = c->odds_minus_one;
    double w = u * (1 - v) + v * (1 - u);
    double delta = u - v, wd = d * w, dx = d * delta;
    double numerator = 1 + wd;
    double disc_offset = 2 * wd + dx * dx;
    double disc = 1 + disc_offset;
    double wu = 1 - 2 * v, wv = 1 - 2 * u;
    *logc = fabs(c->theta) + log1p(wd) - 1.5 * log1p(disc_offset);
    *du = d * (wu / numerator - 3 * (wu + dx) / disc);
    *dv = d * (wv / numerator - 3 * (wv - dx) / disc);
    *dt = 1 + c->odds * (w / numerator - 3 * (w + dx * delta) / disc);
    if (reflected) {
        *dv = -*dv;
        *dt = -*dt;
    }
}

SEXP family_scores(SEXP u, SEXP v, SEXP theta, SEXP family)
{
    if (TYPEOF(u) != REALSXP || TYPEOF(v) != REALSXP || XLENGTH(u) != XLENGTH(v) ||
        TYPEOF(theta) != REALSXP || XLENGTH(theta) != 1)
        error("Invalid rank vectors or copula parameter.");
    Copula c = copula_parameters(family, REAL(theta)[0]);
    if (c.family == FRANK) error("Use the dedicated Frank score evaluator.");
    SEXP out = PROTECT(allocVector(VECSXP, 4));
    SEXP names = PROTECT(allocVector(STRSXP, 4));
    const char *labels[] = {"logc", "du", "dv", "dt"};
    double *values[4];
    for (int j = 0; j < 4; ++j) {
        SEXP component = PROTECT(allocVector(REALSXP, XLENGTH(u)));
        setAttrib(component, R_DimSymbol, getAttrib(u, R_DimSymbol));
        SET_VECTOR_ELT(out, j, component);
        values[j] = REAL(component);
        SET_STRING_ELT(names, j, mkChar(labels[j]));
        UNPROTECT(1);
    }
    const double *us = REAL(u), *vs = REAL(v);
    for (R_xlen_t i = 0; i < XLENGTH(u); ++i) {
        if (!(us[i] >= 0 && us[i] <= 1 && vs[i] >= 0 && vs[i] <= 1))
            error("Copula ranks must be finite and in [0, 1].");
        smooth_scores(&c, us[i], vs[i], values[0]+i, values[1]+i,
                      values[2]+i, values[3]+i);
    }
    setAttrib(out, R_NamesSymbol, names);
    UNPROTECT(2);
    return out;
}

SEXP fg_eval(SEXP parameters, SEXP counts, SEXP allowed, SEXP family)
{
    R_xlen_t length = XLENGTH(parameters);
    if (TYPEOF(parameters) != REALSXP || TYPEOF(counts) != REALSXP ||
        TYPEOF(allowed) != LGLSXP || length < 5 || length > INT_MAX || length % 2 != 1)
        error("Invalid fitted parameter vector or grid type.");
    int n = (int) ((length - 1) / 2);
    if (n > INT_MAX / n) error("The fitted grid is too large.");
    int cells = n * n;
    if (XLENGTH(counts) != cells || XLENGTH(allowed) != cells)
        error("Fitted grid dimensions differ.");

    const double *par = REAL(parameters), *count = REAL(counts);
    const int *admissible = LOGICAL(allowed);
    double theta = par[0], t = fabs(theta), exp_theta = exp(-t);
    Copula copula = copula_parameters(family, theta);
    Margin x = margin_geometry(par + 1, n);
    Margin y = margin_geometry(par + 1 + n, n);

    /* Cache axis-specific terms; each occurs n times in the grid. Negative
       Frank dependence uses the reflection v -> 1-v and a score sign change. */
    double *v_positive = workspace(n), *exp_u = workspace(n), *exp_v = workspace(n);
    double *ratio_u = workspace(n), *ratio_v = workspace(n);
    double *slope_u = workspace(n), *slope_v = workspace(n);
    double *log_x = workspace(n), *log_y = workspace(n);
    for (int i = 0; i < n; ++i) {
        log_x[i] = log(x.mass[i]);
        log_y[i] = log(y.mass[i]);
        if (copula.family != FRANK) continue;
        v_positive[i] = theta < 0 ? 1 - y.rank[i] : y.rank[i];
        exp_u[i] = exp(-t * x.rank[i]);
        exp_v[i] = exp(-t * v_positive[i]);
        if (t <= .25) {
            exponential_ratio(t * x.rank[i], &ratio_u[i], &slope_u[i]);
            exponential_ratio(t * v_positive[i], &ratio_v[i], &slope_v[i]);
        }
    }
    double ratio = 0, slope = 0, log_constant = 0, score_constant = 0;
    if (copula.family == FRANK) {
        if (t <= .25) exponential_ratio(t, &ratio, &slope);
        else {
            log_constant = log(t) + log(-expm1(-t));
            score_constant = 1 / t + 1 / expm1(t);
        }
    }

    double *log_mass = workspace(cells), *score_theta = workspace(cells);
    double *score_u = workspace(cells), *score_v = workspace(cells);
    double maximum = -INFINITY, total_count = 0;
    for (int j = 0; j < n; ++j) {
        int k = n - 1 - j;
        for (int i = 0; i < n; ++i) {
            int cell = i + n * j;
            if (!admissible[cell]) {
                if (count[cell] != 0) error("Observed count outside the truncation region.");
                continue;
            }
            total_count += count[cell];
            double u = x.rank[i], v = copula.family == FRANK ? v_positive[k] : y.rank[k];
            double log_density;
            if (copula.family != FRANK) {
                smooth_scores(&copula, u, v, &log_density, score_u + cell,
                              score_v + cell, score_theta + cell);
            } else if (t <= .25) {
                /* Analytic limit at independence avoids subtractive cancellation. */
                double den = ratio - t * u * v * ratio_u[i] * ratio_v[k];
                double den_slope = slope - u * v *
                    (ratio_u[i] * ratio_v[k] +
                     t * (u * slope_u[i] * ratio_v[k] + v * ratio_u[i] * slope_v[k]));
                log_density = log(ratio) - t * (u + v) - 2 * log(den);
                score_u[cell] = -t + 2 * t * v * ratio_v[k] * exp_u[i] / den;
                score_v[cell] = -t + 2 * t * u * ratio_u[i] * exp_v[k] / den;
                score_theta[cell] = slope / ratio - u - v - 2 * den_slope / den;
            } else if (t <= 20) {
                double a = exp_u[i], b = exp_v[k];
                double den = a + b - a * b - exp_theta;
                log_density = log_constant - t * (u + v) - 2 * log(den);
                score_u[cell] = -t + 2 * t * a * (1 - b) / den;
                score_v[cell] = -t + 2 * t * b * (1 - a) / den;
                score_theta[cell] = score_constant - u - v -
                    2 * (-u * a - v * b + (u + v) * a * b + exp_theta) / den;
            } else {
                /* Scaled denominator for large association magnitudes. */
                double a = t * u, b = t * v, offset = a < b ? a : b;
                double aa = exp(offset - a), bb = exp(offset - b);
                double ab = exp(offset - a - b), et = exp(offset - t);
                double den = aa + bb - ab - et;
                log_density = log_constant - t * (u + v) + 2 * offset - 2 * log(den);
                score_u[cell] = -t + 2 * t * (aa - ab) / den;
                score_v[cell] = -t + 2 * t * (bb - ab) / den;
                score_theta[cell] = score_constant - u - v -
                    2 * (-u * aa - v * bb + (u + v) * ab + et) / den;
            }
            if (copula.family == FRANK && theta < 0) {
                score_v[cell] = -score_v[cell];
                score_theta[cell] = -score_theta[cell];
            }
            log_mass[cell] = log_x[i] + log_y[k] + log_density;
            if (log_mass[cell] > maximum) maximum = log_mass[cell];
        }
    }

    SEXP prob = PROTECT(allocMatrix(REALSXP, n, n));
    double *q = REAL(prob), norm = 0;
    for (int cell = 0; cell < cells; ++cell) {
        q[cell] = admissible[cell] ? exp(log_mass[cell] - maximum) : 0;
        norm += q[cell];
    }

    /* The gradient of the normalized negative log-likelihood weights each
       cell score by its fitted probability minus its empirical probability. */
    SEXP gradient = PROTECT(allocVector(REALSXP, 2 * n + 1));
    SEXP hazard_par = PROTECT(allocVector(REALSXP, 2 * n - 1));
    double *grad = REAL(gradient), *grad_x = grad + 1, *grad_y = grad + 1 + n;
    double *rank_score_x = workspace(n), *rank_score_y = workspace(n);
    double *empirical_x = workspace(n), *empirical_y = workspace(n);
    double value = maximum + log(norm), theta_gradient = 0;
    for (int i = 0; i < n; ++i) {
        rank_score_x[i] = rank_score_y[i] = empirical_x[i] = empirical_y[i] = 0;
        grad_x[i] = grad_y[i] = 0;
    }
    for (int j = 0; j < n; ++j) {
        int k = n - 1 - j;
        for (int i = 0; i < n; ++i) {
            int cell = i + n * j;
            if (!admissible[cell]) continue;
            double p = count[cell] / total_count;
            q[cell] /= norm;
            double difference = q[cell] - p;
            value -= p * log_mass[cell];
            theta_gradient += difference * score_theta[cell];
            grad_x[i] += difference;
            grad_y[k] += difference;
            rank_score_x[i] -= difference * score_u[cell];
            rank_score_y[k] -= difference * score_v[cell];
            empirical_x[i] += p;
            empirical_y[k] += p;
        }
    }

    /* Chain rule through both margins. Suffix sums propagate a rank score
       to all earlier log masses in O(n) per axis. */
    double center_x = 0, center_y = 0, suffix_x = 0, suffix_y = 0;
    double worst = fabs(theta_gradient);
    for (int i = 0; i < n; ++i) {
        center_x += rank_score_x[i] * x.rank[i];
        center_y += rank_score_y[i] * y.rank[i];
    }
    for (int i = n - 1; i >= 0; --i) {
        suffix_x += rank_score_x[i] * x.rank_over_product[i];
        suffix_y += rank_score_y[i] * y.rank_over_product[i];
        grad_x[i] -= x.jump[i] * (suffix_x - center_x);
        grad_y[i] -= y.jump[i] * (suffix_y - center_y);
        double relative_x = fabs(grad_x[i]) / empirical_x[i];
        double relative_y = fabs(grad_y[i]) / empirical_y[i];
        if (relative_x > worst) worst = relative_x;
        if (relative_y > worst) worst = relative_y;
    }
    grad[0] = theta_gradient;
    double *hazard = REAL(hazard_par);
    hazard[0] = theta;
    for (int i = 1; i < n; ++i) {
        hazard[i] = log(x.hazard[i]);
        hazard[n + i - 1] = log(y.hazard[n - i]);
    }
    SEXP out = PROTECT(allocVector(VECSXP, 5));
    SEXP names = PROTECT(allocVector(STRSXP, 5));
    const char *labels[] = {"value", "gradient", "par", "worst", "prob"};
    SET_VECTOR_ELT(out, 0, ScalarReal(value));
    SET_VECTOR_ELT(out, 1, gradient);
    SET_VECTOR_ELT(out, 2, hazard_par);
    SET_VECTOR_ELT(out, 3, ScalarReal(worst));
    SET_VECTOR_ELT(out, 4, prob);
    for (int i = 0; i < 5; ++i) SET_STRING_ELT(names, i, mkChar(labels[i]));
    setAttrib(out, R_NamesSymbol, names);
    UNPROTECT(5);
    return out;
}
