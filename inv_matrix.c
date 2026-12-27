#include <math.h>
#include <stdlib.h>
#include "matrix.h"

/*
 * 計算 2x2 矩陣的行列式
 * A 以 row-major 儲存：[a b; c d] 對應 A = {a, b, c, d}
 * 依 matrix.h 的宣告回傳 float*：成功時回傳新配置的單一 float，
 * 呼叫端需負責 free()；輸入為 NULL 或配置失敗時回傳 NULL。
 */
float* determinant2x2(float* A) {
    if (A == NULL) {
        return NULL;
    }

    float* det = (float*)malloc(sizeof(float));
    if (det == NULL) {
        return NULL;
    }

    *det = A[0] * A[3] - A[1] * A[2];
    return det;
}

/*
 * 計算 3x3 矩陣的行列式
 * A 以 row-major 儲存 9 個 float。
 * 回傳值語意與 determinant2x2 相同，呼叫端需 free()。
 */
float* determinant3x3(float* A) {
    if (A == NULL) {
        return NULL;
    }

    float* det = (float*)malloc(sizeof(float));
    if (det == NULL) {
        return NULL;
    }

    double a = A[0], b = A[1], c = A[2];
    double d = A[3], e = A[4], f = A[5];
    double g = A[6], h = A[7], i = A[8];

    // 對第一列展開：a(ei - fh) - b(di - fg) + c(dh - eg)
    // 中間計算使用 double 以減少浮點誤差
    double value = a * (e * i - f * h)
                 - b * (d * i - f * g)
                 + c * (d * h - e * g);

    *det = (float)value;
    return det;
}

/*
 * 計算伴隨矩陣 adj(A)：餘因子矩陣的轉置
 * 目前僅支援 2x2 與 3x3 方陣；非方陣或其他維度回傳 NULL。
 * 成功時回傳新配置的 rows * cols 矩陣，呼叫端需 free()。
 */
float* adjoint(float* A, int rows, int cols) {
    if (A == NULL || rows <= 0 || cols <= 0 || rows != cols) {
        return NULL;
    }

    if (rows == 2) {
        float* adj = (float*)malloc(4 * sizeof(float));
        if (adj == NULL) {
            return NULL;
        }

        // [a b; c d] 的伴隨矩陣為 [ d -b; -c a]
        adj[0] = A[3];
        adj[1] = -A[1];
        adj[2] = -A[2];
        adj[3] = A[0];
        return adj;
    }

    if (rows == 3) {
        float* adj = (float*)malloc(9 * sizeof(float));
        if (adj == NULL) {
            return NULL;
        }

        float a = A[0], b = A[1], c = A[2];
        float d = A[3], e = A[4], f = A[5];
        float g = A[6], h = A[7], i = A[8];

        // 先列出各餘因子並轉置填入伴隨矩陣
        adj[0] = e * i - f * h;
        adj[1] = c * h - b * i;
        adj[2] = b * f - c * e;
        adj[3] = f * g - d * i;
        adj[4] = a * i - c * g;
        adj[5] = c * d - a * f;
        adj[6] = d * h - e * g;
        adj[7] = b * g - a * h;
        adj[8] = a * e - b * d;
        return adj;
    }

    // 目前尚未支援 2x2 與 3x3 以外的維度
    return NULL;
}

/*
 * 計算 3x3 矩陣的反矩陣
 * inv(A) = adj(A) / det(A)
 * 輸入為 NULL、矩陣奇異或配置記憶體失敗時回傳 NULL。
 * 成功時回傳新配置的 9 個 float，呼叫端需 free()。
 */
float* invMatrix3x3(float* A) {
    if (A == NULL) {
        return NULL;
    }

    float* detPtr = determinant3x3(A);
    if (detPtr == NULL) {
        return NULL;
    }

    float det = *detPtr;
    free(detPtr);

    /*
     * 使用相對於矩陣大小的門檻判斷奇異矩陣。
     * 若使用固定 1e-6，像 1e-3 * I 這種行列式為 1e-9 但可逆的矩陣會被誤判。
     * 3x3 行列式的尺度約為 max|A[i]|^3，因此以 1e-6 * scale^3 作為容忍值。
     */
    double scale = 0.0;
    for (int i = 0; i < 9; i++) {
        double value = fabs((double)A[i]);
        if (value > scale) {
            scale = value;
        }
    }

    double tolerance = 1e-6 * scale * scale * scale;
    if (scale == 0.0 || fabs((double)det) <= tolerance) {
        return NULL;
    }

    float* inv = adjoint(A, 3, 3);
    if (inv == NULL) {
        return NULL;
    }

    for (int i = 0; i < 9; i++) {
        inv[i] /= det;
    }

    return inv;
}

/*
 * 計算 Moore-Penrose 偽逆矩陣 (pseudo-inverse)
 * 輸入 A 為 rows x cols 矩陣，回傳 cols x rows 矩陣；失敗時回傳 NULL。
 * 支援方陣、長方形矩陣、秩不足矩陣與零矩陣。
 *
 * 實作方式：對 A 做單邊 Jacobi SVD。
 * 透過反覆的 Jacobi 旋轉將 A 的行向量正交化，得到 A * V = U * Sigma，
 * 再以 A+ = V * Sigma+ * U^T 組出偽逆矩陣。
 * 為提升數值穩定性，內部使用 double 計算，最後再轉回 float。
 */
float* pseudoInverse(float* A, int rows, int cols) {
    if (A == NULL || rows <= 0 || cols <= 0) {
        return NULL;
    }

    size_t bSize = (size_t)rows * (size_t)cols;
    size_t vSize = (size_t)cols * (size_t)cols;
    size_t resultSize = (size_t)cols * (size_t)rows;

    double* B = (double*)malloc(bSize * sizeof(double));
    double* V = (double*)malloc(vSize * sizeof(double));
    float* result = (float*)malloc(resultSize * sizeof(float));

    if (B == NULL || V == NULL || result == NULL) {
        free(B);
        free(V);
        free(result);
        return NULL;
    }

    // B 初始為 A，V 初始為單位矩陣
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            B[i * cols + j] = (double)A[i * cols + j];
        }
    }
    for (int i = 0; i < cols; i++) {
        for (int j = 0; j < cols; j++) {
            V[i * cols + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (size_t i = 0; i < resultSize; i++) {
        result[i] = 0.0f;
    }

    // 單邊 Jacobi SVD：將 B 的行向量兩兩正交化
    const double JACOBI_EPS = 1e-12;
    const int MAX_SWEEPS = 60;

    for (int sweep = 0; sweep < MAX_SWEEPS; sweep++) {
        int rotated = 0;

        for (int p = 0; p < cols - 1; p++) {
            for (int q = p + 1; q < cols; q++) {
                double alpha = 0.0;
                double beta = 0.0;
                double gamma = 0.0;

                // alpha = |B_p|^2, beta = |B_q|^2, gamma = B_p · B_q
                for (int i = 0; i < rows; i++) {
                    double bp = B[i * cols + p];
                    double bq = B[i * cols + q];
                    alpha += bp * bp;
                    beta += bq * bq;
                    gamma += bp * bq;
                }

                if (alpha == 0.0 || beta == 0.0) {
                    continue;
                }
                if (fabs(gamma) <= JACOBI_EPS * sqrt(alpha * beta)) {
                    continue;
                }

                // 計算可使兩行向量內積為 0 的旋轉角
                double tau = (beta - alpha) / (2.0 * gamma);
                double t = (tau >= 0.0 ? 1.0 : -1.0) /
                           (fabs(tau) + sqrt(1.0 + tau * tau));
                double c = 1.0 / sqrt(1.0 + t * t);
                double s = c * t;

                for (int i = 0; i < rows; i++) {
                    double bp = B[i * cols + p];
                    double bq = B[i * cols + q];
                    B[i * cols + p] = c * bp - s * bq;
                    B[i * cols + q] = s * bp + c * bq;
                }

                for (int i = 0; i < cols; i++) {
                    double vp = V[i * cols + p];
                    double vq = V[i * cols + q];
                    V[i * cols + p] = c * vp - s * vq;
                    V[i * cols + q] = s * vp + c * vq;
                }

                rotated = 1;
            }
        }

        if (!rotated) {
            break;
        }
    }

    // 求最大奇異值，作為判斷數值上是否為 0 的相對門檻
    double sigmaMax = 0.0;
    for (int k = 0; k < cols; k++) {
        double sum = 0.0;
        for (int i = 0; i < rows; i++) {
            double value = B[i * cols + k];
            sum += value * value;
        }
        double sigma = sqrt(sum);
        if (sigma > sigmaMax) {
            sigmaMax = sigma;
        }
    }

    int maxDim = rows > cols ? rows : cols;
    double tol = 1e-7 * (double)maxDim * sigmaMax;

    // A+ = V * Sigma+ * U^T，其中 U 的第 k 行為 B 的第 k 行除以 sigma_k
    for (int k = 0; k < cols; k++) {
        double sum = 0.0;
        for (int i = 0; i < rows; i++) {
            double value = B[i * cols + k];
            sum += value * value;
        }

        double sigma = sqrt(sum);
        if (sigma == 0.0 || sigma <= tol) {
            continue; // 奇異值為 0 的項不貢獻偽逆矩陣
        }

        double invSigma = 1.0 / sigma;
        for (int j = 0; j < cols; j++) {
            double v = V[j * cols + k];
            for (int i = 0; i < rows; i++) {
                double u = B[i * cols + k] * invSigma;
                result[j * rows + i] += (float)(v * u * invSigma);
            }
        }
    }

    free(B);
    free(V);
    return result;
}
