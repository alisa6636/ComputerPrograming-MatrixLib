#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "matrix.h"

static int passed = 0;
static int failed = 0;

static void checkTrue(int condition, const char* name) {
    if (condition) {
        printf("[PASS] %s\n", name);
        passed++;
    } else {
        printf("[FAIL] %s\n", name);
        failed++;
    }
}

static void checkFloat(float actual, float expected, float tol, const char* name) {
    if (fabsf(actual - expected) <= tol) {
        printf("[PASS] %s\n", name);
        passed++;
    } else {
        printf("[FAIL] %s (actual = %.6f, expected = %.6f)\n",
               name, actual, expected);
        failed++;
    }
}

static void checkMatrix(const float* actual, const float* expected, int count,
                        float tol, const char* name) {
    int ok = 1;
    for (int i = 0; i < count; i++) {
        if (fabsf(actual[i] - expected[i]) > tol) {
            ok = 0;
            break;
        }
    }

    if (ok) {
        printf("[PASS] %s\n", name);
        passed++;
    } else {
        printf("[FAIL] %s\n", name);
        failed++;
    }
}

static void multiply3x3(const float* A, const float* B, float* C) {
    for (int r = 0; r < 3; r++) {
        for (int c = 0; c < 3; c++) {
            float sum = 0.0f;
            for (int k = 0; k < 3; k++) {
                sum += A[r * 3 + k] * B[k * 3 + c];
            }
            C[r * 3 + c] = sum;
        }
    }
}

static void multiplyMatrices(const float* A, const float* B,
                             int rowsA, int colsA, int colsB, float* C) {
    for (int i = 0; i < rowsA; i++) {
        for (int j = 0; j < colsB; j++) {
            float sum = 0.0f;
            for (int k = 0; k < colsA; k++) {
                sum += A[i * colsA + k] * B[k * colsB + j];
            }
            C[i * colsB + j] = sum;
        }
    }
}

/*
 * 驗證 Moore-Penrose 四項條件：
 * (1) A A+ A = A
 * (2) A+ A A+ = A+
 * (3) (A A+)^T = A A+
 * (4) (A+ A)^T = A+ A
 */
static void checkMoorePenrose(float* A, int rows, int cols, const char* name) {
    float* P = pseudoInverse(A, rows, cols);
    if (P == NULL) {
        printf("[FAIL] %s: pseudoInverse 回傳 NULL\n", name);
        failed++;
        return;
    }

    float* AP = (float*)malloc((size_t)rows * rows * sizeof(float));
    float* PAP = (float*)malloc((size_t)rows * cols * sizeof(float));
    float* PA = (float*)malloc((size_t)cols * cols * sizeof(float));
    float* APA = (float*)malloc((size_t)cols * rows * sizeof(float));

    if (AP == NULL || PAP == NULL || PA == NULL || APA == NULL) {
        printf("[FAIL] %s: 測試記憶體配置失敗\n", name);
        failed++;
        free(P);
        free(AP);
        free(PAP);
        free(PA);
        free(APA);
        return;
    }

    multiplyMatrices(A, P, rows, cols, rows, AP);
    multiplyMatrices(AP, A, rows, rows, cols, PAP);
    multiplyMatrices(P, A, cols, rows, cols, PA);
    multiplyMatrices(PA, P, cols, cols, rows, APA);

    char label[160];
    const float tol = 1e-4f;

    snprintf(label, sizeof(label), "%s: 條件(1) A A+ A = A", name);
    checkMatrix(PAP, A, rows * cols, tol, label);

    snprintf(label, sizeof(label), "%s: 條件(2) A+ A A+ = A+", name);
    checkMatrix(APA, P, cols * rows, tol, label);

    int symAP = 1;
    for (int i = 0; i < rows && symAP; i++) {
        for (int j = 0; j < rows; j++) {
            if (fabsf(AP[i * rows + j] - AP[j * rows + i]) > tol) {
                symAP = 0;
                break;
            }
        }
    }
    snprintf(label, sizeof(label), "%s: 條件(3) (A A+)^T = A A+", name);
    checkTrue(symAP, label);

    int symPA = 1;
    for (int i = 0; i < cols && symPA; i++) {
        for (int j = 0; j < cols; j++) {
            if (fabsf(PA[i * cols + j] - PA[j * cols + i]) > tol) {
                symPA = 0;
                break;
            }
        }
    }
    snprintf(label, sizeof(label), "%s: 條件(4) (A+ A)^T = A+ A", name);
    checkTrue(symPA, label);

    free(P);
    free(AP);
    free(PAP);
    free(PA);
    free(APA);
}

int main(void) {
    // 基本測試矩陣
    float m2[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float m3[9] = {1.0f, 2.0f, 3.0f,
                   0.0f, 1.0f, 4.0f,
                   5.0f, 6.0f, 0.0f};
    float singular3[9] = {1.0f, 2.0f, 3.0f,
                          4.0f, 5.0f, 6.0f,
                          7.0f, 8.0f, 9.0f};

    // ---- determinant2x2 ----
    float* det2 = determinant2x2(m2);
    checkTrue(det2 != NULL, "determinant2x2 回傳非 NULL");
    if (det2 != NULL) {
        checkFloat(*det2, -2.0f, 1e-5f, "det([1 2; 3 4]) = -2");
        free(det2);
    }

    checkTrue(determinant2x2(NULL) == NULL, "determinant2x2(NULL) 回傳 NULL");

    // ---- determinant3x3 ----
    float* det3 = determinant3x3(m3);
    checkTrue(det3 != NULL, "determinant3x3 回傳非 NULL");
    if (det3 != NULL) {
        checkFloat(*det3, 1.0f, 1e-5f, "3x3 範例行列式 = 1");
        free(det3);
    }

    float* detSingular = determinant3x3(singular3);
    checkTrue(detSingular != NULL, "奇異矩陣行列式回傳非 NULL");
    if (detSingular != NULL) {
        checkFloat(*detSingular, 0.0f, 1e-5f, "奇異矩陣行列式 = 0");
        free(detSingular);
    }

    checkTrue(determinant3x3(NULL) == NULL, "determinant3x3(NULL) 回傳 NULL");

    // ---- adjoint 2x2 ----
    float expectedAdj2[4] = {4.0f, -2.0f, -3.0f, 1.0f};
    float* adj2 = adjoint(m2, 2, 2);
    checkTrue(adj2 != NULL, "adjoint 2x2 回傳非 NULL");
    if (adj2 != NULL) {
        checkMatrix(adj2, expectedAdj2, 4, 1e-5f, "adj([1 2; 3 4]) 結果正確");
        free(adj2);
    }

    // ---- adjoint 3x3 ----
    float expectedAdj3[9] = {-24.0f, 18.0f, 5.0f,
                              20.0f, -15.0f, -4.0f,
                              -5.0f, 4.0f, 1.0f};
    float* adj3 = adjoint(m3, 3, 3);
    checkTrue(adj3 != NULL, "adjoint 3x3 回傳非 NULL");
    if (adj3 != NULL) {
        checkMatrix(adj3, expectedAdj3, 9, 1e-4f, "adjoint 3x3 結果正確");

        // 驗證 A * adj(A) = det(A) * I
        float product[9];
        float expectedIdentity[9] = {1.0f, 0.0f, 0.0f,
                                     0.0f, 1.0f, 0.0f,
                                     0.0f, 0.0f, 1.0f};
        multiply3x3(m3, adj3, product);
        checkMatrix(product, expectedIdentity, 9, 1e-4f,
                    "A * adj(A) = det(A) * I");

        free(adj3);
    }

    checkTrue(adjoint(NULL, 3, 3) == NULL, "adjoint(NULL, 3, 3) 回傳 NULL");
    checkTrue(adjoint(m3, 2, 3) == NULL, "adjoint 非方陣回傳 NULL");
    float m4[16] = {0};
    checkTrue(adjoint(m4, 4, 4) == NULL, "adjoint 不支援的 4x4 回傳 NULL");

    // ---- invMatrix3x3 ----
    float expectedInv3[9] = {-24.0f, 18.0f, 5.0f,
                              20.0f, -15.0f, -4.0f,
                              -5.0f, 4.0f, 1.0f};
    float* inv3 = invMatrix3x3(m3);
    checkTrue(inv3 != NULL, "invMatrix3x3 回傳非 NULL");
    if (inv3 != NULL) {
        checkMatrix(inv3, expectedInv3, 9, 1e-4f, "invMatrix3x3 結果正確");

        float product[9];
        float identity[9] = {1.0f, 0.0f, 0.0f,
                             0.0f, 1.0f, 0.0f,
                             0.0f, 0.0f, 1.0f};
        multiply3x3(m3, inv3, product);
        checkMatrix(product, identity, 9, 1e-4f, "A * inv(A) = I");

        free(inv3);
    }

    // 對角矩陣測試除法（行列式不為 1）
    float diag[9] = {2.0f, 0.0f, 0.0f,
                     0.0f, 4.0f, 0.0f,
                     0.0f, 0.0f, 5.0f};
    float expectedInvDiag[9] = {0.5f, 0.0f, 0.0f,
                                0.0f, 0.25f, 0.0f,
                                0.0f, 0.0f, 0.2f};
    float* invDiag = invMatrix3x3(diag);
    checkTrue(invDiag != NULL, "對角矩陣 invMatrix3x3 回傳非 NULL");
    if (invDiag != NULL) {
        checkMatrix(invDiag, expectedInvDiag, 9, 1e-5f,
                    "對角矩陣反矩陣結果正確");
        free(invDiag);
    }

    checkTrue(invMatrix3x3(singular3) == NULL,
              "奇異矩陣 invMatrix3x3 回傳 NULL");
    checkTrue(invMatrix3x3(NULL) == NULL,
              "invMatrix3x3(NULL) 回傳 NULL");

    // ---- 小尺度可逆矩陣（驗證相對門檻，避免固定 1e-6 誤判）----
    float smallDiag[9] = {1e-3f, 0.0f, 0.0f,
                          0.0f, 1e-3f, 0.0f,
                          0.0f, 0.0f, 1e-3f};
    float expectedSmallInv[9] = {1000.0f, 0.0f, 0.0f,
                                 0.0f, 1000.0f, 0.0f,
                                 0.0f, 0.0f, 1000.0f};
    float* invSmall = invMatrix3x3(smallDiag);
    checkTrue(invSmall != NULL,
              "det 小於 1e-6 的小尺度可逆矩陣仍可反轉");
    if (invSmall != NULL) {
        checkMatrix(invSmall, expectedSmallInv, 9, 1e-2f,
                    "小尺度對角矩陣反矩陣結果正確");
        free(invSmall);
    }

    // ---- pseudoInverse ----
    float* pinv3 = pseudoInverse(m3, 3, 3);
    checkTrue(pinv3 != NULL, "pseudoInverse 3x3 回傳非 NULL");
    if (pinv3 != NULL) {
        checkMatrix(pinv3, expectedInv3, 9, 1e-4f,
                    "pseudoInverse 3x3 可逆方陣等於反矩陣");
        free(pinv3);
    }
    checkMoorePenrose(m3, 3, 3, "pseudoInverse 3x3 可逆方陣");
    checkMoorePenrose(m2, 2, 2, "pseudoInverse 2x2 可逆方陣");

    float tall[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    checkMoorePenrose(tall, 3, 2, "長方形 3x2");

    float wide[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    checkMoorePenrose(wide, 2, 3, "長方形 2x3");

    checkMoorePenrose(singular3, 3, 3, "秩不足 3x3");

    float rank1[4] = {1.0f, 2.0f, 2.0f, 4.0f};
    checkMoorePenrose(rank1, 2, 2, "秩不足 2x2");

    float zero[6] = {0.0f};
    float* pinvZero = pseudoInverse(zero, 2, 3);
    checkTrue(pinvZero != NULL, "零矩陣 pseudoInverse 回傳非 NULL");
    if (pinvZero != NULL) {
        float expectedZero[6] = {0.0f};
        checkMatrix(pinvZero, expectedZero, 6, 1e-6f,
                    "零矩陣 pseudoInverse 全為 0");
        free(pinvZero);
    }
    checkMoorePenrose(zero, 2, 3, "零矩陣 2x3");

    float small2[4] = {1e-4f, 0.0f, 0.0f, 1e-4f};
    checkMoorePenrose(small2, 2, 2, "小尺度 2x2 對角矩陣");

    checkTrue(pseudoInverse(NULL, 2, 2) == NULL,
              "pseudoInverse(NULL, ...) 回傳 NULL");
    checkTrue(pseudoInverse(m2, 0, 2) == NULL,
              "pseudoInverse rows = 0 回傳 NULL");
    checkTrue(pseudoInverse(m2, 2, -1) == NULL,
              "pseudoInverse cols < 0 回傳 NULL");

    printf("\n測試結果：%d 通過，%d 失敗\n", passed, failed);
    return failed == 0 ? 0 : 1;
}
