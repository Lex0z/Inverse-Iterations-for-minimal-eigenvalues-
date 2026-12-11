#include "InverseIteration.h"
#include "LU.h"

#include <math.h>
#include <stddef.h>

static double vectorNormStable(const Matrix *x)
{
    double result = 0.0;
    if (!x || x->m != 1) return NAN;
    for (int i = 0; i < x->n; ++i) result = hypot(result, x->d[i]);
    return result;
}

static double rayleighQuotient(const Matrix *y, const Matrix *x)
{
    double numerator = 0.0;
    double denominator = 0.0;
    const int n = x->n;

    for (int i = 0; i < n; ++i) {
        numerator += x->d[i] * y->d[i];
        denominator += y->d[i] * y->d[i];
    }

    if (denominator == 0.0) return NAN;
    return numerator / denominator;
}

static void calculateResidual(const Matrix *A, const Matrix *x, double lambda, double normA, double *absoluteResidual, double *relativeResidual){
    double residualNorm = 0.0;
    double xNorm = vectorNormStable(x);

    for (int i = 0; i < A->n; ++i) {
        double value = -lambda * x->d[i];
        for (int j = 0; j < A->m; ++j)
            value += A->d[i * A->m + j] * x->d[j];
        residualNorm = hypot(residualNorm, value);
    }

    *absoluteResidual = residualNorm;
    *relativeResidual = residualNorm / (normA * xNorm);
}

const char *stopReasonString(StopReason reason)
{
    switch (reason) {
        case STOP_RESIDUAL_TOL: return "residual_tol";
        case STOP_MAX_ITER: return "max_iter";
        case STOP_LU_FAILURE: return "lu_failure";
        case STOP_ZERO_VECTOR: return "zero_vector";
        case STOP_NONFINITE: return "nonfinite";
        case STOP_ERROR_TOL: return "error_tol";
        default: return "invalid_input";
    }
}

InverseIterationResult inverseIteration(
    const Matrix *A,
    const Matrix *LU,
    const Matrix *x0,
    double epsilon,
    int maxIterations,
    int normalize,
    double lambdaExact)
{
    InverseIterationResult result = {0};
    result.lambda = NAN;
    result.lambda_exact = lambdaExact;
    result.abs_error = NAN;
    result.residual_abs = NAN;
    result.residual_rel = NAN;
    result.vector_norm = NAN;
    result.converged = 0;
    result.reason = STOP_INVALID_INPUT;
    result.eigenvector = NULL;

    if (!A || !LU || !x0 || A->n != A->m || LU->n != A->n || LU->m != A->m ||
        x0->n != A->n || x0->m != 1 || !isfinite(epsilon) || epsilon <= 0.0 ||
        maxIterations <= 0 || !isfinite(lambdaExact) || (normalize != 0 && normalize != 1))
        return result;

    Matrix *x = copyMatrix(x0);
    if (!x) return result;

    double xNorm = vectorNormStable(x);
    if (!isfinite(xNorm) || xNorm == 0.0) {
        result.reason = STOP_ZERO_VECTOR;
        freeMatrix(x);
        return result;
    }
    if (normalize) {
        for (int i = 0; i < x->n; ++i) x->d[i] /= xNorm;
    }

    const double normA = frobeniusNorm(A); /* upper bound for the spectral norm */
    if (!isfinite(normA) || normA == 0.0) {
        freeMatrix(x);
        return result;
    }

    result.reason = STOP_MAX_ITER;

    double lambda_prev = 0.0;

    for (int k = 1; k <= maxIterations; ++k) {
        Matrix *z = forwardSM((Matrix *)LU, x);
        if (!z) {
            result.reason = STOP_LU_FAILURE;
            break;
        }
        Matrix *y = backwardSM((Matrix *)LU, z);
        freeMatrix(z);
        if (!y) {
            result.reason = STOP_LU_FAILURE;
            break;
        }

        const double lambda = rayleighQuotient(y, x);

        if (normalize) {
            xNorm = vectorNormStable(y);
            if (!isfinite(xNorm)) {
                freeMatrix(y);
                result.reason = STOP_NONFINITE;
                break;
            }
            if (xNorm == 0.0) {
                freeMatrix(y);
                result.reason = STOP_ZERO_VECTOR;
                break;
            }

            for (int i = 0; i < y->n; ++i) y->d[i] /= xNorm;
        }

        freeMatrix(x);
        x = y;

        double residualAbs = NAN;
        double residualRel = NAN;
        calculateResidual(A, x, lambda, normA, &residualAbs, &residualRel);
        xNorm = vectorNormStable(x);

        if (!isfinite(lambda) || !isfinite(residualAbs) ||
            !isfinite(residualRel) || !isfinite(xNorm)) {
            result.reason = STOP_NONFINITE;
            break;
        }

        result.iterations = k;
        result.lambda = lambda;
        result.abs_error = fabs(lambda - lambdaExact);
        result.residual_abs = residualAbs;
        result.residual_rel = residualRel;
        result.vector_norm = xNorm;

        //  if (residualAbs/xNorm <= epsilon) {
        if (k > 1 && fabs(lambda - lambda_prev)<epsilon) {
            result.converged = 1;
            result.reason = STOP_ERROR_TOL;
        } else if (k == maxIterations) {
            result.reason = STOP_MAX_ITER;
        }

        lambda_prev = lambda;

        if (result.converged || k == maxIterations) {
            break;
        }
    }

    result.eigenvector = x;
    return result;
}
