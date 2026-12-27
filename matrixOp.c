#include "matrix.h"
#include <stdlib.h>
#include <stdio.h>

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

// 元素相乘 (Element-wise Multiplication)
float* elementWiseMultiply(float* A, float* B, int rows, int cols) {
    int total = rows * cols;
    float* result = (float*)malloc(total * sizeof(float));
    if (result == NULL) {
        return NULL;
    }

    for (int i = 0; i < total; i++) {
        result[i] = A[i] * B[i];
    }

    return result;
}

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