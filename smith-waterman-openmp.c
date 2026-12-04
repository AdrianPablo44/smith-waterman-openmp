#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

#define MATCH 2
#define MISMATCH -1
#define GAP -2

static inline int max4(int a, int b, int c, int d) {
    int m1 = (a > b) ? a : b;
    int m2 = (c > d) ? c : d;
    return (m1 > m2) ? m1 : m2;
}

static inline size_t min_sz(size_t a, size_t b) {
    return (a < b) ? a : b;
}

void alinear_smith_waterman_simple(const char *A, size_t m, const char *B, size_t n) {
    size_t cols = n + 1;
    int *H = (int *)calloc((m + 1) * cols, sizeof(int));
    if (!H) {
        fprintf(stderr, "Error al asignar memoria para H.\n");
        exit(EXIT_FAILURE);
    }

    int max_score = 0;

    /* 1. Llenado por antidiagonales (wavefront) con OpenMP */
    #pragma omp parallel shared(A, B, H, m, n, cols) reduction(max:max_score)
    {
        for (size_t diag = 2; diag <= m + n; diag++) {
            size_t i_min = (diag > n + 1) ? (diag - n) : 1;
            size_t i_max = min_sz(m, diag - 1);

            #pragma omp for schedule(static)
            for (size_t i = i_min; i <= i_max; i++) {
                size_t j = diag - i;
                int sub = (A[i - 1] == B[j - 1]) ? MATCH : MISMATCH;

                int val = max4(0,
                               H[(i - 1) * cols + (j - 1)] + sub,
                               H[(i - 1) * cols + j] + GAP,
                               H[i * cols + (j - 1)] + GAP);

                H[i * cols + j] = val;
                if (val > max_score) {
                    max_score = val;
                }
            }
        }
    }

    /* 2. Localizar una celda que alcance max_score */
    size_t max_i = 0, max_j = 0;
    int encontrado = 0;
    for (size_t i = 1; i <= m && !encontrado; i++) {
        for (size_t j = 1; j <= n; j++) {
            if (H[i * cols + j] == max_score && max_score > 0) {
                max_i = i;
                max_j = j;
                encontrado = 1;
                break;
            }
        }
    }

    /* 3. Reconstruccion (traceback) secuencial sin matriz de direcciones */
    size_t max_len = m + n;
    char *alnA = (char *)malloc((max_len + 1) * sizeof(char));
    char *alnB = (char *)malloc((max_len + 1) * sizeof(char));
    if (!alnA || !alnB) {
        fprintf(stderr, "Error al asignar memoria para el alineamiento.\n");
        free(alnA);
        free(alnB);
        free(H);
        exit(EXIT_FAILURE);
    }

    size_t k = 0;
    size_t ci = max_i;
    size_t cj = max_j;

    while (ci > 0 && cj > 0 && H[ci * cols + cj] > 0) {
        int curr = H[ci * cols + cj];
        int sub = (A[ci - 1] == B[cj - 1]) ? MATCH : MISMATCH;
        int diag_score = H[(ci - 1) * cols + (cj - 1)] + sub;
        int up_score   = H[(ci - 1) * cols + cj] + GAP;

        if (curr == diag_score) {
            alnA[k] = A[ci - 1];
            alnB[k] = B[cj - 1];
            ci--;
            cj--;
        } else if (curr == up_score) {
            alnA[k] = A[ci - 1];
            alnB[k] = '-';
            ci--;
        } else {
            alnA[k] = '-';
            alnB[k] = B[cj - 1];
            cj--;
        }
        k++;
    }

    printf("Secuencia A: %s\n", A);
    printf("Secuencia B: %s\n", B);
    printf("Score maximo: %d (en celda [%zu][%zu])\n", max_score, max_i, max_j);

    printf("Alineamiento A: ");
    for (size_t idx = k; idx > 0; idx--) putchar(alnA[idx - 1]);
    putchar('\n');

    printf("Alineamiento B: ");
    for (size_t idx = k; idx > 0; idx--) putchar(alnB[idx - 1]);
    putchar('\n');

    free(alnA);
    free(alnB);
    free(H);
}

int main(int argc, char *argv[]) {
    const char *A = (argc > 1) ? argv[1] : "AGCT";
    const char *B = (argc > 2) ? argv[2] : "AGT";
    size_t m = strlen(A);
    size_t n = strlen(B);

    if (m == 0 || n == 0) {
        fprintf(stderr, "Las cadenas no deben estar vacias.\n");
        return EXIT_FAILURE;
    }

    alinear_smith_waterman_simple(A, m, B, n);
    return 0;
}