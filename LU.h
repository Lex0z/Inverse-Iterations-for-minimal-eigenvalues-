#ifndef LU_H
#define LU_H

#include "Matrixs.h"

Matrix* LU_factorisation(Matrix *A);
double getL(Matrix* T, int i, int j);
double getR(Matrix* T, int i, int j);
Matrix* forwardSM(Matrix* T, Matrix* b);
Matrix* backwardSM(Matrix* T, Matrix* y);
Matrix* createQMatrix(int n);
/* Диагональ равномерно распределена от lambdaMin до lambdaMax (оба в (0,1)). */
Matrix* builtDMatrix(int n, double lambdaMin, double lambdaMax);
/* Случайный столбец со значениями из (-5,5). */
Matrix* createXVector(int n, double min, double max);

#endif
