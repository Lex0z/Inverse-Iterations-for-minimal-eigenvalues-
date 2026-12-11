/*
 * NormalizationExperiment.c
 *
 * Отдельная реализация третьего эксперимента: исследование влияния
 * нормировки на ход обратного степенного метода.
 *
 * Модуль не использует и не изменяет InverseIterationResult из первых
 * двух экспериментов. Для третьего эксперимента определены собственные
 * структуры результата и истории итераций.
 *
 * Внешняя функция, вызываемая из main.c:
 *     runNormalizationExperimentWithHistory(A, LU, x0,
 *                                           epsilon, maxIterations,
 *                                           q, lambdaExact);
 *
 * Модуль получает уже сформированные A, LU и x0. Поэтому построение
 * матрицы и генерация спектра остаются в main.c и не дублируются здесь.
 *
 * Создаваемые файлы:
 *     Data/experiment_3_normalization_history.csv
 *     Data/experiment_3_normalization_summary.csv
 */

#include "Matrixs.h"
#include "LU.h"

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef PROJECT_ROOT_DIR
#define PROJECT_ROOT_DIR "."
#endif

#define NORMALIZATION_EXPERIMENT_ID 3

/* Причины завершения отдельной реализации метода для эксперимента 3. */
typedef enum {
    NORM_STOP_RESIDUAL_TOL = 0,
    NORM_STOP_MAX_ITER,
    NORM_STOP_LU_FAILURE,
    NORM_STOP_ZERO_VECTOR,
    NORM_STOP_NONFINITE,
    NORM_STOP_INVALID_INPUT,
    NORM_STOP_ALLOCATION_FAILURE
} NormalizationStopReason;

/* Данные, вычисленные в одном состоянии итерационного процесса.
 *
 * iteration == 0 соответствует начальному вектору до первой обратной
 * итерации. При включённой нормировке в этой строке также отражается
 * начальная нормировка x0.
 *
 * Для iteration >= 1:
 *   vector_norm_before — ||A^(-1) x_(k-1)|| до нормировки;
 *   vector_norm_after  — ||x_k|| после возможной нормировки.
 */
typedef struct {
    int iteration;
    double vector_norm_before;
    double vector_norm_after;
    double lambda;
    double lambda_error;
    double residual_norm;
    double residual_bound;
    double residual_rel;
} NormalizationIteration;

/* Итог отдельного запуска метода вместе с историей итераций.
 * Память history принадлежит структуре и освобождается функцией
 * freeNormalizationResult().
 */
typedef struct {
    NormalizationIteration *history;
    size_t history_size;

    int iterations;
    int normalization;
    int converged;

    double lambda;
    double lambda_exact;
    double lambda_error;
    double vector_norm;
    double residual_norm;
    double residual_bound;
    double residual_rel;

    NormalizationStopReason reason;
} NormalizationExperimentResult;


static const char *normalizationStopReasonString(NormalizationStopReason reason)
{
    switch (reason) {
        case NORM_STOP_RESIDUAL_TOL: return "residual_tol";
        case NORM_STOP_MAX_ITER: return "max_iter";
        case NORM_STOP_LU_FAILURE: return "lu_failure";
        case NORM_STOP_ZERO_VECTOR: return "zero_vector";
        case NORM_STOP_NONFINITE: return "nonfinite";
        case NORM_STOP_ALLOCATION_FAILURE: return "allocation_failure";
        default: return "invalid_input";
    }
}


/* Устойчивая евклидова норма столбца. */
static double normalizationVectorNorm(const Matrix *x)
{
    if (x == NULL || x->d == NULL || x->m != 1) {
        return NAN;
    }

    double norm = 0.0;
    for (int i = 0; i < x->n; ++i) {
        norm = hypot(norm, x->d[i]);
    }
    return norm;
}


/* Частное Рэлея. Матрица A в эксперименте симметрична. */
static double normalizationRayleighQuotient(const Matrix *A, const Matrix *x)
{
    if (A == NULL || x == NULL || A->n != A->m || x->m != 1 ||
        x->n != A->n) {
        return NAN;
    }

    double numerator = 0.0;
    double denominator = 0.0;

    for (int i = 0; i < A->n; ++i) {
        double axi = 0.0;
        for (int j = 0; j < A->m; ++j) {
            axi += A->d[i * A->m + j] * x->d[j];
        }
        numerator += x->d[i] * axi;
        denominator += x->d[i] * x->d[i];
    }

    if (denominator == 0.0) {
        return NAN;
    }

    return numerator / denominator;
}


/* Вычисляет характеристики текущего приближения.
 *
 * residual_norm = ||A*x - lambda*x||_2;
 * residual_bound = residual_norm / ||x||_2 — апостериорная оценка
 *                   из приведённой теоремы;
 * residual_rel = residual_norm / (||A||_F * ||x||_2) — прежний
 *                критерий остановки, используемый в экспериментах 1 и 2.
 *
 * Критерий остановки намеренно оставлен прежним: epsilon сравнивается
 * с residual_rel, а residual_bound записывается для анализа.
 */
static int calculateNormalizationMetrics(
    const Matrix *A,
    const Matrix *x,
    double normA,
    double lambdaExact,
    NormalizationIteration *step)
{
    if (A == NULL || x == NULL || step == NULL) {
        return 0;
    }

    const double xNorm = normalizationVectorNorm(x);
    if (!isfinite(xNorm) || xNorm == 0.0) {
        return 0;
    }

    const double lambda = normalizationRayleighQuotient(A, x);
    if (!isfinite(lambda)) {
        return 0;
    }

    double residualNorm = 0.0;
    for (int i = 0; i < A->n; ++i) {
        double residualComponent = -lambda * x->d[i];
        for (int j = 0; j < A->m; ++j) {
            residualComponent += A->d[i * A->m + j] * x->d[j];
        }
        residualNorm = hypot(residualNorm, residualComponent);
    }

    const double residualBound = residualNorm / xNorm;
    const double residualRelative = residualNorm / (normA * xNorm);

    if (!isfinite(residualNorm) || !isfinite(residualBound) ||
        !isfinite(residualRelative)) {
        return 0;
    }

    step->vector_norm_after = xNorm;
    step->lambda = lambda;
    step->lambda_error = fabs(lambda - lambdaExact);
    step->residual_norm = residualNorm;
    step->residual_bound = residualBound;
    step->residual_rel = residualRelative;

    return 1;
}


static void initializeNormalizationResult(
    NormalizationExperimentResult *result,
    int normalize,
    double lambdaExact)
{
    if (result == NULL) {
        return;
    }

    *result = (NormalizationExperimentResult){0};
    result->normalization = normalize;
    result->lambda = NAN;
    result->lambda_exact = lambdaExact;
    result->lambda_error = NAN;
    result->vector_norm = NAN;
    result->residual_norm = NAN;
    result->residual_bound = NAN;
    result->residual_rel = NAN;
    result->reason = NORM_STOP_INVALID_INPUT;
}


static int appendNormalizationStep(
    NormalizationExperimentResult *result,
    const NormalizationIteration *step,
    size_t capacity)
{
    if (result == NULL || step == NULL || result->history == NULL ||
        result->history_size >= capacity) {
        return 0;
    }

    result->history[result->history_size++] = *step;

    result->lambda = step->lambda;
    result->lambda_error = step->lambda_error;
    result->vector_norm = step->vector_norm_after;
    result->residual_norm = step->residual_norm;
    result->residual_bound = step->residual_bound;
    result->residual_rel = step->residual_rel;

    return 1;
}


/*
 * Обратный степенной метод с историей итераций.
 *
 * Функция возвращает отдельный NormalizationExperimentResult и сохраняет
 * характеристики каждого шага в массиве history. Файлового ввода-вывода
 * внутри метода нет.
 *
 * Остановка выполняется по прежнему критерию residual_rel <= epsilon.
 */
static NormalizationExperimentResult inverseIterationWithHistory(
    const Matrix *A,
    const Matrix *LU,
    const Matrix *x0,
    double epsilon,
    int maxIterations,
    int normalize,
    double lambdaExact)
{
    NormalizationExperimentResult result;
    initializeNormalizationResult(&result, normalize, lambdaExact);

    if (A == NULL || LU == NULL || x0 == NULL ||
        A->d == NULL || LU->d == NULL || x0->d == NULL ||
        A->n != A->m || LU->n != A->n || LU->m != A->m ||
        x0->n != A->n || x0->m != 1 ||
        !isfinite(epsilon) || epsilon <= 0.0 ||
        maxIterations <= 0 || !isfinite(lambdaExact) ||
        (normalize != 0 && normalize != 1)) {
        return result;
    }

    const size_t historyCapacity = (size_t)maxIterations + 1U;
    if (historyCapacity > SIZE_MAX / sizeof(*result.history)) {
        result.reason = NORM_STOP_ALLOCATION_FAILURE;
        return result;
    }

    result.history = malloc(historyCapacity * sizeof(*result.history));
    if (result.history == NULL) {
        result.reason = NORM_STOP_ALLOCATION_FAILURE;
        return result;
    }

    Matrix *x = copyMatrix(x0);
    if (x == NULL) {
        result.reason = NORM_STOP_ALLOCATION_FAILURE;
        return result;
    }

    const double initialNorm = normalizationVectorNorm(x);
    if (!isfinite(initialNorm)) {
        result.reason = NORM_STOP_NONFINITE;
        freeMatrix(x);
        return result;
    }
    if (initialNorm == 0.0) {
        result.reason = NORM_STOP_ZERO_VECTOR;
        freeMatrix(x);
        return result;
    }

    /* В нормированном варианте x0 также нормируется до первой итерации,
     * как это делается в существующей inverseIteration(). */
    if (normalize) {
        for (int i = 0; i < x->n; ++i) {
            x->d[i] /= initialNorm;
        }
    }

    const double normA = frobeniusNorm(A);
    if (!isfinite(normA) || normA == 0.0) {
        result.reason = NORM_STOP_INVALID_INPUT;
        freeMatrix(x);
        return result;
    }

    /* Нулевая итерация фиксирует начальное состояние, включая возможную
     * нормировку x0. Поэтому график нормы начинается с k = 0. */
    NormalizationIteration initialStep = {0};
    initialStep.iteration = 0;
    initialStep.vector_norm_before = initialNorm;
    if (!calculateNormalizationMetrics(
            A, x, normA, lambdaExact, &initialStep)) {
        result.reason = NORM_STOP_NONFINITE;
        freeMatrix(x);
        return result;
    }
    if (!appendNormalizationStep(&result, &initialStep, historyCapacity)) {
        result.reason = NORM_STOP_ALLOCATION_FAILURE;
        freeMatrix(x);
        return result;
    }

    result.reason = NORM_STOP_MAX_ITER;

    for (int k = 1; k <= maxIterations; ++k) {
        Matrix *z = forwardSM((Matrix *)LU, x);
        if (z == NULL) {
            result.reason = NORM_STOP_LU_FAILURE;
            break;
        }

        Matrix *y = backwardSM((Matrix *)LU, z);
        freeMatrix(z);
        if (y == NULL) {
            result.reason = NORM_STOP_LU_FAILURE;
            break;
        }

        const double normBefore = normalizationVectorNorm(y);
        if (!isfinite(normBefore)) {
            result.reason = NORM_STOP_NONFINITE;
            freeMatrix(y);
            break;
        }
        if (normBefore == 0.0) {
            result.reason = NORM_STOP_ZERO_VECTOR;
            freeMatrix(y);
            break;
        }

        if (normalize) {
            for (int i = 0; i < y->n; ++i) {
                y->d[i] /= normBefore;
            }
        }

        freeMatrix(x);
        x = y;

        NormalizationIteration step = {0};
        step.iteration = k;
        step.vector_norm_before = normBefore;

        if (!calculateNormalizationMetrics(
                A, x, normA, lambdaExact, &step)) {
            result.reason = NORM_STOP_NONFINITE;
            break;
        }

        if (!appendNormalizationStep(&result, &step, historyCapacity)) {
            result.reason = NORM_STOP_ALLOCATION_FAILURE;
            break;
        }

        result.iterations = k;

        if (step.residual_rel <= epsilon) {
            result.converged = 1;
            result.reason = NORM_STOP_RESIDUAL_TOL;
            break;
        }

        if (k == maxIterations) {
            result.reason = NORM_STOP_MAX_ITER;
        }
    }

    freeMatrix(x);
    return result;
}


static void freeNormalizationResult(NormalizationExperimentResult *result)
{
    if (result == NULL) {
        return;
    }

    free(result->history);
    result->history = NULL;
    result->history_size = 0;
}


static FILE *normalizationOpenCsv(const char *relativePath, char *path, size_t pathSize)
{
    if (relativePath == NULL || path == NULL || pathSize == 0U) {
        return NULL;
    }

    const int length = snprintf(path, pathSize, "%s/%s", PROJECT_ROOT_DIR, relativePath);
    if (length < 0 || (size_t)length >= pathSize) {
        fprintf(stderr, "CSV path is too long: %s\n", relativePath);
        return NULL;
    }

    FILE *file = fopen(path, "w");
    if (file == NULL) {
        perror(path);
    }
    return file;
}


static int writeNormalizationCsvHeaders(FILE *historyFile, FILE *summaryFile)
{
    if (historyFile == NULL || summaryFile == NULL) {
        return 0;
    }

    if (fprintf(historyFile,
                "experiment,repeat,epsilon,q,normalization,iteration,"
                "vector_norm_before,vector_norm_after,lambda_est,lambda_exact,"
                "lambda_error,residual_abs,residual_bound,residual_rel,stop_reason\n") < 0) {
        return 0;
    }

    if (fprintf(summaryFile,
                "experiment,repeat,epsilon,q,normalization,iterations,converged,"
                "lambda_est,lambda_exact,lambda_error,vector_norm,residual_abs,"
                "residual_bound,residual_rel,stop_reason\n") < 0) {
        return 0;
    }

    return 1;
}


/* Запись выполняется вызывающим кодом после возврата метода. */
static int writeNormalizationResult(
    FILE *historyFile,
    FILE *summaryFile,
    int repeat,
    double epsilon,
    double q,
    const NormalizationExperimentResult *result)
{
    if (historyFile == NULL || summaryFile == NULL || result == NULL) {
        return 0;
    }

    const char *reason = normalizationStopReasonString(result->reason);

    for (size_t i = 0; i < result->history_size; ++i) {
        const NormalizationIteration *step = &result->history[i];
        const char *stepReason = (i + 1U == result->history_size) ? reason : "";

        const int written = fprintf(
            historyFile,
            "%d,%d,%.17e,%.17e,%d,%d,%.17e,%.17e,%.17e,%.17e,"
            "%.17e,%.17e,%.17e,%.17e,%s\n",
            NORMALIZATION_EXPERIMENT_ID,
            repeat,
            epsilon,
            q,
            result->normalization,
            step->iteration,
            step->vector_norm_before,
            step->vector_norm_after,
            step->lambda,
            result->lambda_exact,
            step->lambda_error,
            step->residual_norm,
            step->residual_bound,
            step->residual_rel,
            stepReason
        );

        if (written < 0) {
            return 0;
        }
    }

    if (fprintf(
            summaryFile,
            "%d,%d,%.17e,%.17e,%d,%d,%d,%.17e,%.17e,%.17e,"
            "%.17e,%.17e,%.17e,%.17e,%s\n",
            NORMALIZATION_EXPERIMENT_ID,
            repeat,
            epsilon,
            q,
            result->normalization,
            result->iterations,
            result->converged,
            result->lambda,
            result->lambda_exact,
            result->lambda_error,
            result->vector_norm,
            result->residual_norm,
            result->residual_bound,
            result->residual_rel,
            reason
        ) < 0) {
        return 0;
    }

    return 1;
}


/*
 * Точка входа третьего эксперимента.
 *
 * A, LU и x0 создаются в experimentNormalization() в main.c. Благодаря
 * этому новый модуль использует тот же спектр и тот же начальный вектор,
 * которые заданы текущей версией проекта.
 *
 * Запуски выполняются при normalization = 1 и normalization = 0.
 * Для обоих запусков используются одинаковые A, LU, x0, epsilon и q.
 */
void runNormalizationExperimentWithHistory(
    const Matrix *A,
    const Matrix *LU,
    const Matrix *x0,
    double epsilon,
    int maxIterations,
    double q,
    double lambdaExact)
{
    if (A == NULL || LU == NULL || x0 == NULL ||
        !isfinite(q) || !isfinite(epsilon) || !isfinite(lambdaExact)) {
        fprintf(stderr, "Experiment 3: invalid input parameters\n");
        return;
    }

    char historyPath[1024];
    char summaryPath[1024];

    FILE *historyFile = normalizationOpenCsv(
        "Data/experiment_3_normalization_history.csv",
        historyPath,
        sizeof(historyPath)
    );
    if (historyFile == NULL) {
        return;
    }

    FILE *summaryFile = normalizationOpenCsv(
        "Data/experiment_3_normalization_summary.csv",
        summaryPath,
        sizeof(summaryPath)
    );
    if (summaryFile == NULL) {
        fclose(historyFile);
        return;
    }

    if (!writeNormalizationCsvHeaders(historyFile, summaryFile)) {
        fprintf(stderr, "Experiment 3: failed to write CSV headers\n");
        fclose(historyFile);
        fclose(summaryFile);
        return;
    }

    printf("Experiment 3: q = %.8g, epsilon = %.1e, lambda1 = %.8g\n",
           q, epsilon, lambdaExact);

    for (int normalization = 1; normalization >= 0; --normalization) {
        const int repeat = normalization ? 1 : 2;

        NormalizationExperimentResult result = inverseIterationWithHistory(
            A,
            LU,
            x0,
            epsilon,
            maxIterations,
            normalization,
            lambdaExact
        );

        if (!writeNormalizationResult(
                historyFile, summaryFile, repeat, epsilon, q, &result)) {
            fprintf(stderr,
                    "Experiment 3: failed to write CSV data (normalization=%d)\n",
                    normalization);
        }

        printf("  normalization=%d: iterations=%d, lambda=%.17g, "
               "error=%.3e, residual_bound=%.3e, reason=%s\n",
               normalization,
               result.iterations,
               result.lambda,
               result.lambda_error,
               result.residual_bound,
               normalizationStopReasonString(result.reason));

        freeNormalizationResult(&result);
    }

    fclose(historyFile);
    fclose(summaryFile);

    printf("Experiment 3 results saved to:\n  %s\n  %s\n",
           historyPath, summaryPath);
}
