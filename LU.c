#include "LU.h"
#include <float.h>
#include <math.h>
#include <stdio.h>

Matrix* LU_factorisation(Matrix* A) {
    if (A == NULL || A->d == NULL || A->n != A->m) return NULL;

    const int n = A->n;
    Matrix* T = newMatrix(n, n);
    if (!T) return NULL;

    // double scale = normMatrix(A);
    // if (!isfinite(scale) || scale == 0.0) {
    //     freeMatrix(T);
    //     return NULL;
    // }
    // const double pivotTolerance = DBL_EPSILON * scale * n;

    for (int k = 0; k < n; ++k) {
        /* Строка U */
        for (int j = k; j < n; ++j) {
            double sum = 0.0;
            for (int p = 0; p < k; ++p) {
                sum += getL(T, k, p) * getR(T, p, j);
            }
            T->d[k * n + j] = A->d[k * n + j] - sum;
        }

        const double pivot = T->d[k * n + k];
        // if (!isfinite(pivot) || fabs(pivot) <= pivotTolerance) {
        //     freeMatrix(T);
        //     return NULL;
        // }

        if (pivot == 0.0) {
            freeMatrix(T);
            return NULL;
        }

        /* Столбец L */
        for (int i = k + 1; i < n; ++i) {
            double sum = 0.0;
            for (int p = 0; p < k; ++p) {
                sum += getL(T, i, p) * getR(T, p, k);
            }
            T->d[i * n + k] = (A->d[i * n + k] - sum) / pivot;
        }
    }
    return T;
}

double getL(Matrix* T, int i, int j) {
    if (i == j) return 1.0;
    if (i > j) return T->d[i * T->m + j];
    return 0.0;
}

double getR(Matrix* T, int i, int j) {
    if (i > j) return 0.0;
    return T->d[i * T->m + j];
}

Matrix* forwardSM(Matrix* T, Matrix* b) {
    if (!T || !b || T->n != T->m || b->n != T->n || b->m != 1) return NULL;
    const int n = T->n;
    Matrix* y = newMatrix(n, 1);
    if (!y) return NULL;

    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int j = 0; j < i; ++j) {
            sum += getL(T, i, j) * y->d[j];
        }
        y->d[i] = b->d[i] - sum;
    }
    return y;
}

Matrix* backwardSM(Matrix* T, Matrix* y) {
    if (!T || !y || T->n != T->m || y->n != T->n || y->m != 1) return NULL;
    const int n = T->n;
    Matrix* x = newMatrix(n, 1);
    if (!x) return NULL;

    for (int i = n - 1; i >= 0; --i) {
        double sum = 0.0;
        for (int j = i + 1; j < n; ++j) {
            sum += getR(T, i, j) * x->d[j];
        }
        const double pivot = getR(T, i, i);
        if (pivot == 0.0) {
            freeMatrix(x);
            return NULL;
        }
        x->d[i] = (y->d[i] - sum) / pivot;
    }
    return x;
}

Matrix* createQMatrix(int n) {
    if (n <= 0) return NULL;
    Matrix *w = createRandomMatrix(n, 1, -1.0, 1.0);
    if (!w) return NULL;

    double norm = normVector2(w);
    if (norm == 0.0) {
        freeMatrix(w);
        return NULL;
    }
    for (int i = 0; i < n; ++i) w->d[i] /= norm;

    Matrix *Q = newMatrix(n, n);
    if (!Q) {
        freeMatrix(w);
        return NULL;
    }
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            Q->d[i * n + j] = (i == j ? 1.0 : 0.0) - 2.0 * w->d[i] * w->d[j];
        }
    }
    freeMatrix(w);
    return Q;
}

Matrix* builtDMatrix(int n, double lambdaMin, double lambdaMax) {
    if (n <= 0 || !isfinite(lambdaMin) || !isfinite(lambdaMax) ||
        lambdaMin <= 0.0 || lambdaMax >= 1.0 || lambdaMin > lambdaMax) return NULL;

    Matrix* D = newMatrix(n, n);
    if (!D) return NULL;
    for (int i = 0; i < n; ++i) {
        double value = (n == 1) ? lambdaMin :
            lambdaMin + (lambdaMax - lambdaMin) * (double)i / (double)(n - 1);
        D->d[i * n + i] = value;
    }
    return D;
}

Matrix* createXVector(int n, double min, double max) {
    if (n <= 0) return NULL;
    return createRandomMatrix(n, 1, min, max);
}
