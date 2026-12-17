#include "tail_scores.h"
#include <R.h>
#include <Rmath.h>
#include <limits.h>
#include <math.h>
#include <string.h>

typedef enum { CLAYTON, GUMBEL, GAUSSIAN, STUDENT } TailFamily;
typedef struct { double p, z, aux, factor; } AxisPoint;
typedef struct { double logc, du, dv, dt; } Scores;

static TailFamily parse_family(SEXP family)
{
    if (TYPEOF(family) != STRSXP || XLENGTH(family) != 1 ||
        STRING_ELT(family, 0) == NA_STRING) error("Expected one copula name.");
    const char *name = CHAR(STRING_ELT(family, 0));
    if (!strcmp(name, "clayton")) return CLAYTON;
    if (!strcmp(name, "gumbel")) return GUMBEL;
    if (!strcmp(name, "gaussian")) return GAUSSIAN;
    if (!strcmp(name, "t")) return STUDENT;
    error("Unknown interior-rank copula.");
    return GAUSSIAN;
}

static double student_quantile(double p, double df)
{
    /* Around one degree of freedom, keep the quantile smooth in df when
       differentiating the fitted law. The two beta tails also avoid
       subtracting a rounded probability from one. */
    if (df >= 1.5) return qt(p, df, 1, 0);
    double left = fmin(p, 1 - p);
    double z;
    if (left < .25) {
        double q = qbeta(2 * left, df / 2, .5, 1, 0);
        z = sqrt(df * (1 - q)) / sqrt(q);
    } else {
        double q = qbeta(2 * fabs(p - .5), .5, df / 2, 1, 0);
        z = sqrt(df * q / (1 - q));
    }
    return p < .5 ? -z : z;
}

static AxisPoint *prepare_axis(SEXP ranks, TailFamily family, double theta, double df)
{
    if (TYPEOF(ranks) != REALSXP || XLENGTH(ranks) == 0 || XLENGTH(ranks) > INT_MAX)
        error("Expected a nonempty numeric rank vector.");
    int n = LENGTH(ranks);
    AxisPoint *axis = (AxisPoint *) R_alloc(n, sizeof(AxisPoint));
    for (int i = 0; i < n; ++i) {
        AxisPoint *a = axis + i;
        a->p = REAL(ranks)[i];
        if (!(a->p > 0 && a->p < 1)) error("Copula ranks must be strictly inside (0,1).");
        if (family == GAUSSIAN || family == STUDENT) {
            a->z = family == STUDENT ? student_quantile(a->p, df) : qnorm(a->p, 0, 1, 1, 0);
            a->aux = family == STUDENT ? dt(a->z, df, 1) : dnorm(a->z, 0, 1, 1);
            if (!R_FINITE(a->z) || !R_FINITE(a->aux))
                error("The quantile or marginal log density exceeds numerical precision.");
            a->factor = exp(-a->aux);
        } else {
            a->z = -log(a->p);
            if (family == CLAYTON) {
                a->aux = -expm1(-theta * a->z);
                a->factor = exp(-theta * a->z);
            } else {
                a->aux = log(a->z);
                a->factor = theta * a->aux;
            }
        }
    }
    return axis;
}

static Scores clayton_scores(AxisPoint x, AxisPoint y, double t)
{
    double a = x.z, b = y.z;
    if (t == 0) {
        Scores independence = {0, 0, 0, (1 - a) * (1 - b)};
        return independence;
    }
    Scores s;
    /* Factoring exp(t*(a+b)) from S = exp(t*a)+exp(t*b)-1 makes
       its nonlinear remainder O(t^2) at independence. */
    double product = x.aux * y.aux;
    if (product < .5) {
        double remainder = -log1p(-product);
        double ratio = product == 0 ? 1 : remainder / product;
        double xscaled = x.aux / t, yscaled = y.aux / t;
        double second = ratio * xscaled * yscaled;
        double denominator = 1 - product;
        s.logc = log1p(t) - t * (a + b) + 2 * remainder + t * second;
        s.du = (t - (2*t + 1) * x.factor * y.aux / denominator) / x.p;
        s.dv = (t - (2*t + 1) * y.factor * x.aux / denominator) / y.p;
        s.dt = 1 / (1 + t) - (a + b) - second +
            (2*t + 1) * (a * x.factor * yscaled + b * y.factor * xscaled) / denominator;
    } else {
        /* Log-sum on the scale of the larger exponential in the lower tail. */
        double offset = t * fmax(a, b);
        double ea = exp(t * a - offset), eb = exp(t * b - offset);
        double denominator = ea + eb - exp(-offset);
        double logsum = offset + log(denominator);
        s.logc = log1p(t) + (1 + t) * (a + b) - (2 + 1/t) * logsum;
        s.du = ((2*t + 1) * ea / denominator - (1 + t)) / x.p;
        s.dv = ((2*t + 1) * eb / denominator - (1 + t)) / y.p;
        s.dt = 1 / (1 + t) + a + b + logsum / (t*t) -
            (2 + 1/t) * (a * ea + b * eb) / denominator;
    }
    return s;
}

static Scores gumbel_scores(AxisPoint x, AxisPoint y, double t)
{
    /* z = (a^t + b^t)^(1/t); w1,w2 are the two softmax weights. */
    double maxlog = fmax(x.factor, y.factor);
    double w1 = exp(x.factor - maxlog), w2 = exp(y.factor - maxlog);
    double sum = w1 + w2;
    w1 /= sum;
    w2 /= sum;
    double logz = (maxlog + log(sum)) / t;
    double z = exp(logz), k = t - 1;
    double shape = x.aux + y.aux - 2 * logz;
    double slope = z + 2*k + k/(z+k);
    double dlogz = (w1 * (x.aux - logz) + w2 * (y.aux - logz)) / t;
    Scores s;
    s.dt = shape + 1 / (z + k) - slope * dlogz;
    if (t == 1) {
        s.logc = s.du = s.dv = 0;
    } else {
        s.logc = x.z + y.z - z + k * shape + log1p(k / z);
        /* z*w1/a = (a/z)^(t-1), so use expm1 on its log near independence. */
        s.du = (expm1(k * (x.aux - logz)) +
                k * (2*w1 - 1 + w1/(z+k)) / x.z) / x.p;
        s.dv = (expm1(k * (y.aux - logz)) +
                k * (2*w2 - 1 + w2/(z+k)) / y.z) / y.p;
    }
    return s;
}

/* Convert a derivative in quantile coordinates into a rank derivative. */
static double rank_derivative(double deriv, AxisPoint axis)
{
    if (deriv == 0) return 0;
    if (R_FINITE(axis.factor)) return deriv * axis.factor;
    return copysign(exp(log(fabs(deriv)) - axis.aux), deriv);
}

static Scores gaussian_scores(AxisPoint x, AxisPoint y, double rho, double det)
{
    double a = x.z, b = y.z;
    double ax = a - rho*b, by = b - rho*a;
    Scores s;
    s.logc = -.5 * log1p(-rho*rho) +
        rho * (2*a*b - rho*(a*a + b*b)) / (2*det);
    s.du = rank_derivative(rho * by / det, x);
    s.dv = rank_derivative(rho * ax / det, y);
    s.dt = rho / det + ax * by / (det*det);
    return s;
}

static double student_margin_term(double z, double df)
{
    if (fabs(z) > sqrt(df)) return (df + 1) / (z + df / z);
    return (df + 1) * z / (df + z*z);
}

static Scores student_scores(AxisPoint x, AxisPoint y, double rho, double det, double df)
{
    /* Scale the quadratic form to avoid squaring the raw t quantiles. */
    double root_df = sqrt(df);
    double scale = fmax(root_df, fmax(fabs(x.z), fabs(y.z)));
    double a = x.z / scale, b = y.z / scale, root = root_df / scale;
    double ax = a - rho*b, by = b - rho*a;
    double q = a*a + by*by / det;
    double total = root*root + q;
    double log_factor = q <= root*root ? log1p(q / (root*root)) :
        log(total) + 2 * (log(scale) - log(root_df));
    /* Gamma((df+2)/2)/Gamma(df/2) = df/2, so the bivariate density
       normalizer is 1 / (2*pi*sqrt(det)) for every df. */
    Scores s;
    s.logc = -log(2*M_PI) - .5 * log1p(-rho*rho) -
        .5 * (df + 2) * log_factor - x.aux - y.aux;
    double joint_scale = ((df + 2) / total) / (scale * det);
    s.du = rank_derivative(student_margin_term(x.z, df) - joint_scale * ax, x);
    s.dv = rank_derivative(student_margin_term(y.z, df) - joint_scale * by, y);
    s.dt = (rho + (df + 2) * (a*b - rho*q) / total) / det;
    return s;
}

SEXP tail_grid(SEXP u, SEXP v, SEXP parameter, SEXP family_name, SEXP degrees)
{
    TailFamily family = parse_family(family_name);
    if (TYPEOF(parameter) != REALSXP || XLENGTH(parameter) != 1)
        error("Expected one numeric copula parameter.");
    double theta = REAL(parameter)[0], df = 0;
    if (!R_FINITE(theta) || (family == CLAYTON && theta < 0) ||
        (family == GUMBEL && theta < 1) ||
        ((family == GAUSSIAN || family == STUDENT) && fabs(theta) >= 1))
        error("Copula parameter outside its domain.");
    if (family == STUDENT) {
        if (TYPEOF(degrees) != REALSXP || XLENGTH(degrees) != 1 ||
            !(REAL(degrees)[0] > 0) || !R_FINITE(REAL(degrees)[0]))
            error("The t copula requires finite positive degrees of freedom.");
        df = REAL(degrees)[0];
    }
    AxisPoint *x = prepare_axis(u, family, theta, df);
    AxisPoint *y = prepare_axis(v, family, theta, df);
    int nx = LENGTH(u), ny = LENGTH(v);
    const char *labels[] = {"logc", "du", "dv", "dt"};
    SEXP out = PROTECT(allocVector(VECSXP, 4));
    SEXP names = PROTECT(allocVector(STRSXP, 4));
    double *values[4];
    for (int j = 0; j < 4; ++j) {
        SEXP mat = PROTECT(allocMatrix(REALSXP, nx, ny));
        SET_VECTOR_ELT(out, j, mat);
        SET_STRING_ELT(names, j, mkChar(labels[j]));
        values[j] = REAL(mat);
        UNPROTECT(1);
    }
    double det = (1 - theta) * (1 + theta);
    for (int j = 0; j < ny; ++j) {
        if ((j & 31) == 0) R_CheckUserInterrupt();
        for (int i = 0; i < nx; ++i) {
            R_xlen_t idx = i + (R_xlen_t) nx * j;
            Scores s;
            switch (family) {
                case CLAYTON: s = clayton_scores(x[i], y[j], theta); break;
                case GUMBEL: s = gumbel_scores(x[i], y[j], theta); break;
                case GAUSSIAN: s = gaussian_scores(x[i], y[j], theta, det); break;
                default: s = student_scores(x[i], y[j], theta, det, df);
            }
            if (!R_FINITE(s.logc) || !R_FINITE(s.du) || !R_FINITE(s.dv) || !R_FINITE(s.dt))
                error("Copula density or score exceeds numerical precision at a fitted rank.");
            values[0][idx] = s.logc;
            values[1][idx] = s.du;
            values[2][idx] = s.dv;
            values[3][idx] = s.dt;
        }
    }
    setAttrib(out, R_NamesSymbol, names);
    UNPROTECT(2);
    return out;
}

