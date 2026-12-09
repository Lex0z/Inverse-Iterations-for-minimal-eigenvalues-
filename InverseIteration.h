#ifndef INVERSE_ITERATION_H
#define INVERSE_ITERATION_H

#include <stdio.h>
#include "Matrixs.h"

typedef enum {
    STOP_RESIDUAL_TOL = 0,
    STOP_MAX_ITER,
    STOP_LU_FAILURE,
    STOP_ZERO_VECTOR,
    STOP_NONFINITE,
    STOP_INVALID_INPUT
} StopReason;

typedef struct {
    int iterations;
    double lambda;
    double abs_error;
    double residual_abs;
    double residual_rel;
    double vector_norm;
    int converged;
    StopReason reason;
    Matrix *eigenvector; /* caller must free with freeMatrix */
} InverseIterationResult;

/*
 * A  - исходная квадратная матрица;
 * LU - результат однократного вызова LU_factorisation(A, ...);
 * x0 - начальный столбец;
 * epsilon - допуск для относительной невязки;
 * maxIterations - максимальное число итераций;
 * normalize - 1: нормировать вектор после каждой итерации, 0: не нормировать;
 * lambdaExact - точное минимальное собственное значение (для тестовой матрицы);
 * history - CSV-файл истории или NULL. Заголовок CSV записывается вызывающей стороной.
 * experiment/repeat/seed/delta - метаданные для CSV.
 */
InverseIterationResult inverseIteration(
    const Matrix *A,
    const Matrix *LU,
    const Matrix *x0,
    double epsilon,
    int maxIterations,
    int normalize,
    double lambdaExact,
    FILE *file,
    int experiment,
    int repeat,
    double q
);

const char *stopReasonString(StopReason reason);

#endif
