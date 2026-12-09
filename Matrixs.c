//
// Created by Алексей on 11.10.2026.
//

#include "Matrixs.h"
#include "MemoryManager.h"
#include <stdlib.h>
#include <stdio.h>
#include <math.h>

#define DEBUG 0

Matrix* newMatrix(const int n, const int m) {
    if (n <= 0 || m <= 0) return NULL;
    Matrix *matrix = (Matrix*)malloc(sizeof(Matrix));
    if (matrix == NULL) return NULL;
    matrix->n = n;
    matrix->m = m;
    matrix->d = (double *)malloc(sizeof(double) * (size_t)m * (size_t)n);
    if (matrix->d == NULL) {
        free(matrix);
        return NULL;
    }

    if (!trackMatrix(matrix)) {
        free(matrix->d);
        free(matrix);
        return NULL;
    }

    return matrix;
}

Matrix* createMatrix(const int n, const int m, const double* d) {
    if (d == NULL) return NULL;
    Matrix *matrix = newMatrix(n, m);
    if (matrix == NULL) return NULL;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < m; j++) {
            if (DEBUG) {printf("$%lf ", d[i * m + j]);}
            matrix->d[i * m + j] = d[i * m + j];
        }
    }
    return matrix;
}

void printMatrix(const Matrix* matrix, const char* name) {
    printf("\nMatrix %s %d x %d:\n", name, matrix->n, matrix->m);
    for (int i = 0; i < matrix->n; i++) {
        for (int j = 0; j < matrix->m; j++) {
            printf("% e ",matrix->d[i * matrix->m  + j]);
        }
        printf("\n");
    }
    printf("\n");
}

void freeMatrix(Matrix* matrix) {
    if (matrix == NULL) return;

    untrackMatrix(matrix);

    free(matrix->d);
    free(matrix);
}

double normVector2(const Matrix* v) {
    if (v == NULL || v->m != 1 || v->d == NULL) return NAN;
    double sum = 0.0;
    for (int i = 0; i < v->n; ++i) sum += v->d[i] * v->d[i];
    return sqrt(sum);
}

double normMatrix(const Matrix* T) {
    double mx = 0.0;
    for (int j = 0; j < T->m; j++) {
        double sum = 0.0;
        for (int i = 0; i < T->n; i++) {
            sum += fabs(T->d[i*T->m + j]);
        }
        if (sum > mx) { mx = sum; }
    }
    return mx;
}

Matrix* multiplyMatrix(const Matrix* A, const Matrix* B) {
    int n = A->n;
    int p = A->m;
    int m = B->m;
    Matrix *C = newMatrix(n, m);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < m; j++) {
            double sum = 0.0;
            for (int k = 0; k < p; k++) {
                sum += A->d[i * A->m + k] * B->d[k * B->m + j];
            }
            C->d[i * C->m + j] = sum;
        }
    }
    return C;
}

Matrix* createRandomMatrix(const int n, const int m, double min, double max) {
    double *d = (double *)malloc(sizeof(double) * n * m);
    if (d == NULL) return NULL;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < m; j++) {
            d[i*m + j] = min + (double) rand() / RAND_MAX * (max - min);
        }
    }
    Matrix* T = createMatrix(n, m, d);
    free(d);
    return T;
}

Matrix* transposeMatrix(const Matrix* M) {
    if (!M) return NULL;
    double *d = (double *)malloc(sizeof(double) * M->n * M->m);
    for (int i = 0; i < M->n; i++) {
        for (int j = 0; j < M->m; j++) {
            d[j*M->n + i] = M->d[i*M->m + j];
        }
    }
    Matrix* T = createMatrix(M->m, M->n, d);
    free(d);
    return T;
}

Matrix* addMatrix(Matrix* A, Matrix* B, char op) {
    if (A->m != B->m || A->n != B->n) {
        printf("Matrix dimensions do not match");
        return NULL;
    }
    double k = 0;
    switch (op) {
        case '+':
            k = 1;
            break;
        case '-':
            k = -1;
            break;
        default:
            printf("Invalid operation");
            return NULL;
            break;
    }

    Matrix* C = newMatrix(A->n, A->m);

    for (int i = 0; i < A->n; i++) {
        for (int j = 0; j < A->m; j++) {
            C->d[i*C->m + j] = A->d[i*A->m + j] + k * B->d[i*B->m + j];
        }
    }
    return C;
}

Matrix* copyMatrix(const Matrix* source) {
    if (source == NULL || source->n <= 0 || source->m <= 0 || source->d == NULL) {
        return NULL;
    }
    Matrix* copy = newMatrix(source->n, source->m);
    if (copy == NULL || copy->d == NULL) {
        if (copy != NULL) freeMatrix(copy);
        return NULL;
    }
    for (int i = 0; i < source->n * source->m; ++i) {
        copy->d[i] = source->d[i];
    }
    return copy;
}

double vectorDifferenceNorm(const Matrix* a, const Matrix* b)
{
    if (a == NULL || b == NULL || a->m != 1 || b->m != 1 || a->n != b->n)
        return NAN;
    double sum = 0.0;
    for (int i = 0; i < a->n; ++i) {
        double d = a->d[i] - b->d[i];
        sum += d * d;
    }
    return sqrt(sum);
}

double frobeniusNorm(const Matrix* A) {
    if (A == NULL || A->d == NULL) return NAN;

    double sum = 0.0;

    for (int i = 0; i < A->n * A->m; ++i) {
        sum += A->d[i] * A->d[i];
    }

    return sqrt(sum);
}