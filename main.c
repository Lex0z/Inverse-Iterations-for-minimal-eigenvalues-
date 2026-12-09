#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "MemoryManager.h"
#include "LU.h"

#ifndef PROJECT_ROOT_DIR
#define PROJECT_ROOT_DIR "."
#endif

#define N 30

typedef struct {
    double abs_error;
    double rel_error;
    double time_ms;
} TestResult;

static int openCsv(const char* relativePath, char* path, size_t pathSize, FILE** output)
{
    snprintf(path, pathSize, "%s/%s", PROJECT_ROOT_DIR, relativePath);
    // printf("%s\n", path);
    *output = fopen(path, "w");
    if (*output == NULL) {
        perror(relativePath);
        return 0;
    }
    return 1;
}

static void saveResult(FILE* file, const char* test, int n, double perturbation, int repeat, const TestResult* result) {
    fprintf(file, "%s,%d,%.2f,%d,%.12e,%.12e,%.6f\n", test, n, perturbation, repeat, result->abs_error, result->rel_error, result->time_ms);
}

static void writeHead(FILE* file) {
    fprintf(file, "test,n,perturbation,repeat,abs_error,rel_error,time_ms\n");
}

static Matrix* buildAMatrix(const Matrix* Q, const Matrix* D, const Matrix* Qt) {
    if (Q == NULL || D == NULL || Qt == NULL) { return NULL; }

    Matrix* QD = multiplyMatrix(Q, D);
    Matrix* A = NULL;
    if (QD != NULL ) A = multiplyMatrix(QD, Qt);

    freeMatrix(QD);
    return A;
}

static Matrix* DissymmetrizationMatrix (const Matrix* A, const double* s) {
    if (A == NULL || s == NULL) return NULL;
    int n = A->n;
    Matrix* T = copyMatrix(A);
    if (T == NULL) return NULL;
    for (int i = 0; i < n; ++i) {
        if (i != 0) {
            T->d[i*n + i-1]*= s[i]/s[i-1];
        }
        if (i != n-1) {
            T->d[i*n + i+1]*= s[i]/s[i+1];
        }
    }
    return T;
}

static double randomSigned(void) {
    return 2.0 * ( ((double)rand() + 0.5) / ((double)RAND_MAX + 1.0) ) - 1.0;
}

static Matrix* createPerturbationDirection(const Matrix* T) {
    if (T == NULL || T->n != T->m) return NULL;

    int n = T->n;
    Matrix* E = newMatrix(n, n);

    if (E == NULL) return NULL;

    for (int i = 0; i < n * n; ++i) {
        E->d[i] = 0.0;
    }

    for (int i = 0; i < n; ++i) {
        E->d[i * n + i] = randomSigned();

        if (i < n - 1) {
            E->d[i * n + i + 1] = randomSigned();
            E->d[(i + 1) * n + i] = randomSigned();
        }
    }

    double normE = frobeniusNorm(E);
    double normT = frobeniusNorm(T);

    if (normE == 0.0 || normT == 0.0 || !isfinite(normE) || !isfinite(normT)) {
        freeMatrix(E);
        return NULL;
        }

    double scale = normT / normE;

    for (int i = 0; i < n * n; ++i) {
        E->d[i] *= scale;
    }

    return E;
}

static Matrix* applyPerturbation(const Matrix* T, const Matrix* E, double percentage) {
    if (T == NULL || E == NULL || T->n != T->m || E->n != T->n || E->m != T->m || percentage < 0.0) { return NULL; }

    Matrix* result = copyMatrix(T);
    if (result == NULL) return NULL;

    double p = percentage / 100.0;

    for (int i = 0; i < T->n; ++i) {
        result->d[i * T->n + i] += p * E->d[i * T->n + i];

        if (i < T->n-1) {
            result->d[i*T->n + i+1] += p * E->d[i*T->n + i+1];
            result->d[(i+1)*T->n + i] += p * E->d[(i+1)*T->n + i];
        }
    }

    return result;
}

static double randomRange(double min, double max) {
    return min + ((double)rand() / RAND_MAX) * (max - min);
}

static Matrix* generateEigenvalues(int n, double step, double variation) {
    if (n <= 0 || step <= 0.0 || variation < 0.0) {
        return NULL;
    }

    Matrix* roots = newMatrix(1, n);
    if (!roots) return NULL;

    for (int i = 0; i < n; ++i) {
        roots->d[i] = 1.0 + step * i + randomRange(-variation, variation);
    }

    return roots;
}



static void experimentMethod(int repeats) {
    if (repeats <= 0) return;


    FILE* file = NULL;
    char path[1024];
    if (!openCsv("Data/methods.csv", path, sizeof(path), &file)) { return; }

    writeHead(file);

    const int n = 10;

    for (int r = 1; r <= repeats; ++r) {

        // Плохоотделимые собственные значения
        Matrix* clustered = generateEigenvalues(n, 0.01, 0.002);

        if (clustered) {
            // runSpectrumTest("symmetric_clustered", n, clustered, 0, r, file);
            // runSpectrumTest("nonsymmetric_clustered", n, clustered, 1, r, file);

            freeMatrix(clustered);
        }

        // Хорошоотделимые собственные значения
        Matrix* separated = generateEigenvalues(n, 0.5, 0.05);
        if (separated) {
            // runSpectrumTest("nonsymmetric_separated", n, separated, 1, r, file);
            // runSpectrumTest("symmetric_separated", n, separated, 0, r, file);

            freeMatrix(separated);
        }
    }

    fclose(file);
}

static void experimentDimension(int repeats) {
    if (repeats <= 0) return;

    FILE* file = NULL;
    char path[1024];
    if (!openCsv("Data/dimension.csv", path, sizeof(path), &file)) { return; }

    writeHead(file);

    for (int n = 2; n <= 20; ++n) {

        for (int r = 1; r <= repeats; ++r) {

            Matrix* roots = createRandomMatrix(1, n, 0.0, 1.0);

            if (!roots) continue;

            // runSpectrumTest("dimension", n, roots, 1, r, file);

            freeMatrix(roots);
        }
    }

    fclose(file);
}

int main(void) {

    

    cleanupMemory();

    printf("Experiments completed.\n");

    return 0;
}
