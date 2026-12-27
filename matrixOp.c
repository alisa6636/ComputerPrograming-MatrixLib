#include "matrix.h"
#include <stdlib.h>
#include<stdio.h>

float* transpose(float* A, int rows, int cols){
    int i, j;
    float* B = (float*)malloc(cols * rows * sizeof(float));
    if(B == NULL){
        return NULL;
    }
    for(i = 0; i < rows; i++){
        for(j = 0; j < cols; j++){
            B[j * rows + i] = A[i * cols + j];
        }
    }
    return B;
}
