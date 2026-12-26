#include <stdlib.h>
#include "matrix.h"

// 矩陣乘法 (Matrix Multiplication)
float* matrixMultiply(float* A, float* B, int rowsA, int colsA, int rowsB, int colsB) {
    // 矩陣相乘條件：A 的行數 (colsA) 必須等於 B 的列數 (rowsB)
    if (colsA != rowsB) {
        return NULL;
    }

    int total = rowsA * colsB;
    float* result = (float*)malloc(total * sizeof(float));
    if (result == NULL) {
        return NULL;
    }

    for (int i = 0; i < rowsA; i++) {
        for (int j = 0; j < colsB; j++) {
            float sum = 0.0f;
            for (int k = 0; k < colsA; k++) {
                sum += A[i * colsA + k] * B[k * colsB + j];
            }
            result[i * colsB + j] = sum;
        }
    }

    return result;
}