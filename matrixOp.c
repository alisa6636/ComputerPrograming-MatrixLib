#include <stdlib.h>
#include "matrix.h"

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