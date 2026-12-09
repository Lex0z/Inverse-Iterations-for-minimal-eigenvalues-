#ifndef LAB2_MATRIXS_H
#define LAB2_MATRIXS_H

typedef struct {
    int n; // rows
    int m; // columns
    double* d;
} Matrix;

Matrix* newMatrix(int n, int m);
Matrix* createMatrix(int n, int m, const double* d);
void printMatrix(const Matrix* matrix, const char* name);
void freeMatrix(Matrix* matrix);
double normMatrix(const Matrix* T); // matrix 1-norm

double normVector2(const Matrix* v); // Euclidean norm of a column vector
Matrix* multiplyMatrix(const Matrix* A, const Matrix* B);
Matrix* createRandomMatrix(int n, int m, double min, double max);
Matrix* transposeMatrix(const Matrix* M);
Matrix* addMatrix(Matrix* A, Matrix* B, char operation);
Matrix* copyMatrix(const Matrix* M);
double vectorDifferenceNorm(const Matrix* a, const Matrix* b);
double frobeniusNorm(const Matrix* A);

#endif
