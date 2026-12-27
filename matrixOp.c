#include "matrix.h"
#include <stdlib.h>
#include <stdio.h>

float* matrixAdd(float* A, float* B, int rows, int cols) {
    int i, j;
    float* C = (float*)malloc(rows * cols * sizeof(float));
    if (C == NULL) {
        return NULL;
    }
    for (i = 0; i < rows; i++) {
        for (j = 0; j < cols; j++) {
            C[i * cols + j] = A[i * cols + j] + B[i * cols + j];
        }
    }
    return C;
}

float* transpose(float* A, int rows, int cols) {
    int i, j;
    float* B = (float*)malloc(cols * rows * sizeof(float));
    if (B == NULL) {
        return NULL;
    }
    for (i = 0; i < rows; i++) {
        for (j = 0; j < cols; j++) {
            B[j * rows + i] = A[i * cols + j];
        }
    }
    return B;
}