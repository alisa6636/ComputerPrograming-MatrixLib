#include "matrix.h"
#include <stdlib.h>

float* matrixAdd(float* A, float* B, int rows, int cols){
    int i, j;
    float* C = (float*)malloc(rows * cols * sizeof(float));
    if(C == NULL){
        return NULL;
    }
    for(i = 0; i < rows; i++){
        for(j = 0; j < cols; j++){
            C[i * cols + j] = A[i * cols + j] + B[i * cols + j];
        }
    }
    return C;
}
