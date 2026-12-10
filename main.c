#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "MemoryManager.h"
#include "LU.h"
#include "InverseIteration.h"

#ifndef PROJECT_ROOT_DIR
#define PROJECT_ROOT_DIR "."
#endif

#define N 10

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

static void writeHead(FILE* file)
{
    if (file == NULL) return;

    fputs(
        "experiment,repeat,epsilon,q,normalization,"
        "iteration,lambda_est,lambda_exact,lambda_error,"
        "residual_abs,residual_rel,vector_norm,stop_reason\n",
        file
    );
}

// Запись ровно одной строки после завершения одного запуска метода.
static int writeIterationResult(
    FILE* file,
    int experiment,
    int repeat,
    double epsilon,
    double q,
    int normalization,
    const InverseIterationResult* result)
{
    if (file == NULL || result == NULL) return 0;

    const int written = fprintf(
        file,
        "%d,%d,%.17e,%.17e,%d,%d,%.17e,%.17e,%.17e,%.17e,%.17e,%.17e,%s\n",
        experiment,
        repeat,
        epsilon,
        q,
        normalization,
        result->iterations,
        result->lambda,
        result->lambda_exact,
        result->abs_error,
        result->residual_abs,
        result->residual_rel,
        result->vector_norm,
        stopReasonString(result->reason)
    );

    return written >= 0;
}


// Формирование спектра тестовой матрицы.
// Для математических индексов i = 2,...,N:
// lambda_i = 1 - 0.1 * (11 - i) = 0.1 * (i - 1).
// В исходной записи с (10 - i) получилось бы lambda_10 = 1,
// что противоречит требованию lambda_i принадлежать (0, 1).
// Поэтому используется сдвиг на единицу: все lambda_2,...,lambda_N
// фиксированы и лежат в (0, 1), а lambda_1 = q * lambda_2.
static int createEigenvalues(double q, double* eigenvalues, int n)
{
    if (eigenvalues == NULL || n < 2 || !isfinite(q) || q <= 0.0 || q >= 1.0) {
        return 0;
    }

    for (int i = 2; i <= n; ++i) {
        eigenvalues[i - 1] = 1.0 - 0.1 * (11.0 - (double)i);
    }

    eigenvalues[0] = eigenvalues[1] * q;

    // Дополнительно проверяем заявленный диапазон и упорядоченность спектра.
    for (int i = 0; i < n; ++i) {
        if (!isfinite(eigenvalues[i]) || eigenvalues[i] <= 0.0 || eigenvalues[i] >= 1.0) {
            return 0;
        }
        if (i > 0 && eigenvalues[i - 1] >= eigenvalues[i]) {
            return 0;
        }
    }

    return 1;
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
// inverseIteration() возвращает итоговую структуру после завершения метода;
// здесь, на стороне вызывающего кода, результат записывается одной строкой.
static void runOneIteration(
    Matrix* A,
    Matrix* LU,
    const Matrix* x0,
    double epsilon,
    int maxIterations,
    int normalization,
    double lambdaExact,
    FILE* file,
    int experiment
    int repeat,
    double q)
{
    InverseIterationResult result = inverseIteration(
        A,
        LU,
        x0,
        epsilon,
        maxIterations,
        normalization,
        lambdaExact
    );

    if (!writeIterationResult(
            file, experiment, repeat, epsilon, q, normalization, &result)) {
        fprintf(stderr,
                "Failed to write result: experiment=%d, repeat=%d\n",
                experiment, repeat);
    }

    printf("  finished: iterations=%d, lambda=%.17g, error=%.3e, reason=%s\n",
           result.iterations,
           result.lambda,
           result.abs_error,
           stopReasonString(result.reason));

    freeMatrix(result.eigenvector);
    result.eigenvector = NULL;
}


// ---------------------------------------------------------
// ЭКСПЕРИМЕНТ 1. Влияние требуемой точности
// ---------------------------------------------------------

void experimentAccuracy(void)
{
    const double q = 1.0 / 3.0;
    const int maxIterations = 10000;
    double eigenvalues[N];

    if (!createEigenvalues(q, eigenvalues, N)) {
        printf("Experiment 1: invalid eigenvalue parameters\n");
        return;
    }

    const double lambdaExact = eigenvalues[0];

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

    // Спектр задаётся общей формулой; матрица и LU создаются один раз.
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
        freeMatrix(Q);
        freeMatrix(D);
        freeMatrix(Qt);
        freeMatrix(A);
        freeMatrix(LU);
        freeMatrix(x0);
        return;
    }

    // epsilon = 10^p, p = -1, -2, ..., -16.
    int repeat = 0;
    for (int p = -1; p >= -16; --p) {
        const double epsilon = pow(10.0, (double)p);
        ++repeat;

        printf("Experiment 1: epsilon = %.1e\n", epsilon);

        runOneIteration(A, LU, x0, epsilon, maxIterations, 1,
                        lambdaExact, file, 1, repeat, q);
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
    // Девять равномерно распределённых значений из открытого интервала (0, 1):
    // q = k / 10, k = 1, 2, ..., 9.
    const int qCount = 9;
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
        freeMatrix(Q);
        freeMatrix(Qt);
        freeMatrix(x0);
        return;
    }

    for (int i = 0; i < qCount; ++i) {
        // q принимает значения 0.1, 0.2, ..., 0.9.
        const double q = (double)(i + 1) / (double)(qCount + 1);
        double eigenvalues[N];

        if (!createEigenvalues(q, eigenvalues, N)) {
            printf("Experiment 2: invalid q = %.4f\n", q);
            continue;
        }

        const double lambdaExact = eigenvalues[0];

        printf("Experiment 2: q = %.4f, lambda1 = %.6f, lambda2 = %.6f\n",
               q, eigenvalues[0], eigenvalues[1]);

        // Все lambda_2,...,lambda_N остаются неизменными;
        // меняется только lambda_1 = q * lambda_2.
        Matrix* D = createDiagonalMatrix(eigenvalues, N);
        Matrix* A = buildAMatrix(Q, D, Qt);
        Matrix* LU = LU_factorisation(A);

        if (D == NULL || A == NULL || LU == NULL) {
            printf("Experiment 2: matrix creation failed for q = %.4f\n", q);

            freeMatrix(D);
            freeMatrix(A);
            freeMatrix(LU);
            continue;
        }

        runOneIteration(A, LU, x0, epsilon, maxIterations, 1,
                        lambdaExact, file, 2, i + 1, q);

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
    const double q = 0.2;
    const double epsilon = 1e-10;
    const int maxIterations = 10000;
    double eigenvalues[N];

    if (!createEigenvalues(q, eigenvalues, N)) {
        printf("Experiment 3: invalid eigenvalue parameters\n");
        return;
    }

    const double lambdaExact = eigenvalues[0];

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
        freeMatrix(Q);
        freeMatrix(D);
        freeMatrix(Qt);
        freeMatrix(A);
        freeMatrix(LU);
        freeMatrix(x0);
        return;
    }

    // Сначала запуск с нормировкой.
    runOneIteration(
        A,
        LU,
        x0,
        epsilon,
        maxIterations,
        1,
        lambdaExact,
        file,
        3,
        1,
        q
    );

    // Затем запуск без нормировки на той же матрице и с тем же x0.
    runOneIteration(
        A,
        LU,
        x0,
        epsilon,
        maxIterations,
        0,
        lambdaExact,
        file,
        3,
        2,
        q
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