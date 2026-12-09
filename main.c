#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "MemoryManager.h"
#include "LU.h"
#include "InverseIteration.h"

#ifndef PROJECT_ROOT_DIR
#define PROJECT_ROOT_DIR "."
#endif

#define N 10

typedef struct {
    double abs_error;
    double rel_error;
    double time_ms;
} TestResult;

static int openCsv(const char* relativePath, char* path, size_t pathSize, FILE** output)
{
    snprintf(path, pathSize, "%s/%s", PROJECT_ROOT_DIR, relativePath);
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

static void writeHead(FILE* file){
    fprintf(file,
        "experiment,repeat,epsilon,q,normalization,"
        "iteration,lambda_est,lambda_exact,lambda_error,"
        "residual_abs,residual_rel,vector_norm,stop_reason\n");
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

// Создание диагональной матрицы с заданными собственными значениями
static Matrix* createDiagonalMatrix(const double* values, int n)
{
    if (values == NULL || n <= 0) {
        return NULL;
    }

    Matrix* D = newMatrix(n, n);

    if (D == NULL) {
        return NULL;
    }

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            D->d[i * n + j] = (i == j) ? values[i] : 0.0;
        }
    }

    return D;
}

// Построение A = Q * D * Q^T
static Matrix* buildAMatrix(
    const Matrix* Q,
    const Matrix* D,
    const Matrix* Qt)
{
    if (Q == NULL || D == NULL || Qt == NULL) {
        return NULL;
    }

    Matrix* QD = multiplyMatrix(Q, D);

    if (QD == NULL) {
        return NULL;
    }

    Matrix* A = multiplyMatrix(QD, Qt);

    freeMatrix(QD);

    return A;
}

// Запуск одного набора обратных итераций.
// Передаём копию x0, чтобы каждый запуск начинался
// с одного и того же начального вектора.
static InverseIterationResult runOneIteration(Matrix* A, Matrix* LU, const Matrix* x0, double epsilon, int maxIterations,
    int normalization, double lambdaExact, FILE* file, int experiment, int repeat, double q){
    Matrix* x = copyMatrix(x0);

    if (x == NULL) {
        InverseIterationResult failed = {0};
        return failed;
    }

    InverseIterationResult result = inverseIteration(A, LU, x, epsilon, maxIterations, normalization, lambdaExact, file, experiment, repeat, q
    );

    freeMatrix(x);

    return result;
}


// ---------------------------------------------------------
// ЭКСПЕРИМЕНТ 1. Влияние требуемой точности
// ---------------------------------------------------------

void experimentAccuracy(void)
{
    const double epsValues[] = {
        1e-1, 1e-2, 1e-3, 1e-4,
        1e-5, 1e-6, 1e-7, 1e-8,
        1e-9, 1e-10, 1e-11, 1e-12,
        1e-13, 1e-14, 1e-15, 1e-16
    };

    const int count = sizeof(epsValues) / sizeof(epsValues[0]);

    const double eigenvalues[N] = {
        0.1, 0.3, 0.4, 0.48, 0.56,
        0.64, 0.72, 0.8, 0.88, 0.96
    };

    const double lambdaExact = 0.1;
    const int maxIterations = 10000;

    FILE* file = NULL;
    char path[1024];

    if (!openCsv(
            "Data/experiment_1_accuracy.csv",
            path,
            sizeof(path),
            &file)) {
        return;
    }

    writeHead(file);

    // Создаём Q, D, A и LU один раз.
    Matrix* Q = createQMatrix(N);
    Matrix* D = createDiagonalMatrix(eigenvalues, N);
    Matrix* Qt = transposeMatrix(Q);

    Matrix* A = buildAMatrix(Q, D, Qt);
    Matrix* LU = LU_factorisation(A);

    // Один начальный вектор для всех значений epsilon.
    Matrix* x0 = createXVector(N, -5.0, 5.0);

    if (!Q || !D || !Qt || !A || !LU || !x0) {
        printf("Experiment 1: matrix creation failed\n");
        fclose(file);
        return;
    }

    for (int i = 0; i < count; ++i) {
        double epsilon = epsValues[i];

        printf("Experiment 1: epsilon = %.1e\n", epsilon);

        runOneIteration(A, LU, x0, epsilon, maxIterations, 1, lambdaExact, file, 1, i + 1, 0.0);
    }

    fclose(file);

    freeMatrix(Q);
    freeMatrix(D);
    freeMatrix(Qt);
    freeMatrix(A);
    freeMatrix(LU);
    freeMatrix(x0);
}


// ---------------------------------------------------------
// ЭКСПЕРИМЕНТ 2. Влияние коэффициента сходимости q
// ---------------------------------------------------------

void experimentSeparation(void)
{
    // Здесь задаются непосредственно коэффициенты q.
    const double qValues[] = {
        0.06, 0.08, 0.1, 0.15, 0.2, 0.3, 0.5
    };

    const int count = sizeof(qValues) / sizeof(qValues[0]);

    const double lambda1 = 0.05;

    const double lambda3To10[] = {
        0.86, 0.88, 0.90, 0.92,
        0.94, 0.96, 0.98, 0.99
    };

    const double epsilon = 1e-10;
    const int maxIterations = 10000;

    FILE* file = NULL;
    char path[1024];

    if (!openCsv("Data/experiment_2_separation.csv", path, sizeof(path), &file)) {
        return;
    }

    writeHead(file);

    // Q и x0 остаются одинаковыми во всех запусках.
    Matrix* Q = createQMatrix(N);
    Matrix* Qt = transposeMatrix(Q);
    Matrix* x0 = createXVector(N, -5.0, 5.0);

    if (!Q || !Qt || !x0) {
        printf("Experiment 2: initial matrix creation failed\n");
        fclose(file);
        return;
    }

    for (int i = 0; i < count; ++i) {

        // Берём очередное значение q из массива.
        double q = qValues[i];

        // Из q вычисляем второе собственное значение.
        double lambda2 = lambda1 / q;

        // Формируем весь спектр матрицы.
        double eigenvalues[N];

        eigenvalues[0] = lambda1;
        eigenvalues[1] = lambda2;

        for (int j = 0; j < 8; ++j) {
            eigenvalues[j + 2] = lambda3To10[j];
        }

        printf("Experiment 2: q = %.4f, lambda2 = %.6f\n", q, lambda2);

        // Для каждого q создаём новую D и A.
        Matrix* D = createDiagonalMatrix(eigenvalues, N);
        Matrix* A = buildAMatrix(Q, D, Qt);

        // LU-факторизация нужна для каждой новой матрицы A.
        Matrix* LU = LU_factorisation(A);

        if (D == NULL || A == NULL || LU == NULL) {
            printf("Experiment 2: matrix creation failed for q = %.4f\n", q);

            freeMatrix(D);
            freeMatrix(A);
            freeMatrix(LU);

            continue;
        }

        runOneIteration( A, LU, x0, epsilon, maxIterations, 1, lambda1, file, 2,i + 1, q);

        freeMatrix(D);
        freeMatrix(A);
        freeMatrix(LU);
    }

    fclose(file);

    freeMatrix(Q);
    freeMatrix(Qt);
    freeMatrix(x0);
}


// ---------------------------------------------------------
// ЭКСПЕРИМЕНТ 3. Влияние нормировки
// ---------------------------------------------------------

void experimentNormalization(void)
{
    const double eigenvalues[N] = {
        0.05, 0.25, 0.35, 0.45, 0.55,
        0.65, 0.72, 0.80, 0.90, 0.98
    };

    const double lambdaExact = 0.05;
    const double epsilon = 1e-10;
    const int maxIterations = 10000;

    FILE* file = NULL;
    char path[1024];

    if (!openCsv(
            "Data/experiment_3_normalization.csv",
            path,
            sizeof(path),
            &file)) {
        return;
    }

    writeHead(file);

    Matrix* Q = createQMatrix(N);
    Matrix* D = createDiagonalMatrix(eigenvalues, N);
    Matrix* Qt = transposeMatrix(Q);

    Matrix* A = buildAMatrix(Q, D, Qt);
    Matrix* LU = LU_factorisation(A);

    Matrix* x0 = createXVector(N, -5.0, 5.0);

    if (!Q || !D || !Qt || !A || !LU || !x0) {
        printf("Experiment 3: matrix creation failed\n");
        fclose(file);
        return;
    }

    // Сначала запуск с нормировкой.
    runOneIteration(
        A,
        LU,
        x0,
        epsilon,
        maxIterations,
        1,              // Нормировка включена
        lambdaExact,
        file,
        3,
        1,
        0.2             // q = 0.05 / 0.25
    );

    // Затем запуск без нормировки.
    // Используется тот же начальный вектор.
    runOneIteration(
        A,
        LU,
        x0,
        epsilon,
        maxIterations,
        0,              // Нормировка выключена
        lambdaExact,
        file,
        3,
        2,
        0.2
    );

    fclose(file);

    freeMatrix(Q);
    freeMatrix(D);
    freeMatrix(Qt);
    freeMatrix(A);
    freeMatrix(LU);
    freeMatrix(x0);
}

int main(void)
{
    srand(1);

    experimentAccuracy();
    experimentSeparation();
    experimentNormalization();

    cleanupMemory();

    printf("Experiments completed.\n");

    return 0;
}