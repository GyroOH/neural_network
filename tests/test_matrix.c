/*
 * tests/test_matrix.c
 * Unit tests for the matrix library.
 *
 * Build (from the project root):
 *   gcc -std=c11 -Wall -Wextra -g -fsanitize=address,undefined -Iinclude \
 *       src/matrix.c tests/test_matrix.c -o build/test_matrix -lm
 *
 * Run:
 *   ./build/test_matrix
 *
 * Every group is on. Set one to 0 to skip it while you work on something
 * else (for example, if you change a function and want to test it alone).
 */

#include "matrix.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ---------- which groups to run ---------- */

#define TEST_CREATE_FREE 1
#define TEST_FILL        1
#define TEST_ADD         1
#define TEST_SUB         1
#define TEST_HADAMARD    1
#define TEST_MUL         1
#define TEST_GET_SET     1
#define TEST_LOAD_DATA   1
#define TEST_COPY        1
#define TEST_SCALAR_MUL  1
#define TEST_TRANS       1
#define TEST_APPLY       1
#define TEST_FILL_RANDOM 1

/* ---------- tiny test framework ---------- */

/* Loose enough to work if nn_double is switched to float. */
#define EPSILON 1e-5

static int checks_run = 0;
static int checks_failed = 0;

#define CHECK(cond, msg)                                                  \
    do {                                                                  \
        checks_run++;                                                     \
        if (!(cond)) {                                                    \
            checks_failed++;                                              \
            printf("  FAIL (line %d): %s\n", __LINE__, (msg));            \
        }                                                                 \
    } while (0)

#define CHECK_MATRIX(m, rows, cols, expected, msg)                        \
    check_matrix((m), (rows), (cols), (expected), (msg), __LINE__)

static void section(const char *name) { printf("[%s]\n", name); }

/* Prints a matrix without using mat_print, so tests don't depend on it. */
static void dump(const char *label, const Matrix *m) {
    printf("    %s (%zux%zu):\n", label, m->rows, m->columns);
    for (size_t r = 0; r < m->rows; r++) {
        printf("      ");
        for (size_t c = 0; c < m->columns; c++) {
            printf("%10.4f", (double)m->data[r * m->columns + c]);
        }
        printf("\n");
    }
}

static void dump_expected(const nn_double *expected, size_t rows,
                          size_t cols) {
    printf("    expected (%zux%zu):\n", rows, cols);
    for (size_t r = 0; r < rows; r++) {
        printf("      ");
        for (size_t c = 0; c < cols; c++) {
            printf("%10.4f", (double)expected[r * cols + c]);
        }
        printf("\n");
    }
}

/* Compares shape and every element against an expected flat array. */
static void check_matrix(const Matrix *m, size_t rows, size_t cols,
                         const nn_double *expected, const char *msg,
                         int line) {
    checks_run++;
    int ok = (m->rows == rows && m->columns == cols);
    for (size_t i = 0; ok && i < rows * cols; i++) {
        if (fabs((double)m->data[i] - (double)expected[i]) > EPSILON) {
            ok = 0;
        }
    }
    if (!ok) {
        checks_failed++;
        printf("  FAIL (line %d): %s\n", line, msg);
        dump("got", m);
        dump_expected(expected, rows, cols);
    }
}

/* Builds a matrix by writing the data block directly (not mat_load_data),
   so most tests only depend on mat_create. */
static Matrix *make(size_t rows, size_t cols, const nn_double *values) {
    Matrix *m = mat_create(rows, cols);
    for (size_t i = 0; i < rows * cols; i++) {
        m->data[i] = values[i];
    }
    return m;
}

/* ---------- shared test data ---------- */

/* A is 2x3, B is 2x3 (for element-wise tests). */
static const nn_double EW_A[] = {1, 2, 3, 4, 5, 6};
static const nn_double EW_B[] = {10, 20, 30, 40, 50, 60};

/* ---------- tests ---------- */

#if TEST_CREATE_FREE
static void test_create_free(void) {
    section("create / free");

    Matrix *m = mat_create(2, 3);
    CHECK(m != NULL, "mat_create returned NULL");
    CHECK(m->rows == 2, "rows should be 2");
    CHECK(m->columns == 3, "columns should be 3");
    CHECK(m->data != NULL, "data should be allocated");

    int all_zero = 1;
    for (size_t i = 0; i < 6; i++) {
        if (m->data[i] != 0) {
            all_zero = 0;
        }
    }
    CHECK(all_zero, "new matrix should start filled with zeros (calloc)");
    mat_free(m);

    Matrix *one = mat_create(1, 1);
    CHECK(one->rows == 1 && one->columns == 1, "1x1 matrix shape");
    mat_free(one);

    /* Should simply return. A crash here means the NULL check is missing. */
    mat_free(NULL);
    CHECK(1, "mat_free(NULL) did not crash");
}
#endif

#if TEST_FILL
static void test_fill(void) {
    section("fill");

    Matrix *m = mat_create(2, 2);
    mat_fill(m, 7.5);
    const nn_double sevens[] = {7.5, 7.5, 7.5, 7.5};
    CHECK_MATRIX(m, 2, 2, sevens, "fill with 7.5");

    mat_fill(m, 0);
    const nn_double zeros[] = {0, 0, 0, 0};
    CHECK_MATRIX(m, 2, 2, zeros, "fill with 0 overwrites previous values");

    Matrix *wide = mat_create(1, 5);
    mat_fill(wide, -2);
    const nn_double neg[] = {-2, -2, -2, -2, -2};
    CHECK_MATRIX(wide, 1, 5, neg, "fill a 1x5 row vector");

    mat_free(m);
    mat_free(wide);
}
#endif

#if TEST_ADD
static void test_add(void) {
    section("add");

    Matrix *a = make(2, 3, EW_A);
    Matrix *b = make(2, 3, EW_B);
    Matrix *out = mat_create(2, 3);

    mat_add(out, a, b);
    const nn_double sum[] = {11, 22, 33, 44, 55, 66};
    CHECK_MATRIX(out, 2, 3, sum, "a + b");
    CHECK_MATRIX(a, 2, 3, EW_A, "a must be unchanged");
    CHECK_MATRIX(b, 2, 3, EW_B, "b must be unchanged");

    /* In place: out is the same matrix as a. */
    mat_add(a, a, b);
    CHECK_MATRIX(a, 2, 3, sum, "in place: a = a + b");

    mat_free(a);
    mat_free(b);
    mat_free(out);
}
#endif

#if TEST_SUB
static void test_sub(void) {
    section("sub");

    Matrix *a = make(2, 3, EW_A);
    Matrix *b = make(2, 3, EW_B);
    Matrix *out = mat_create(2, 3);

    mat_sub(out, a, b);
    const nn_double diff[] = {-9, -18, -27, -36, -45, -54};
    CHECK_MATRIX(out, 2, 3, diff,
                 "a - b (if all signs are flipped, the order is b - a)");

    mat_sub(out, b, a);
    const nn_double diff2[] = {9, 18, 27, 36, 45, 54};
    CHECK_MATRIX(out, 2, 3, diff2, "b - a");

    mat_sub(a, a, a);
    const nn_double zeros[] = {0, 0, 0, 0, 0, 0};
    CHECK_MATRIX(a, 2, 3, zeros, "in place: a = a - a gives zeros");

    mat_free(a);
    mat_free(b);
    mat_free(out);
}
#endif

#if TEST_HADAMARD
static void test_hadamard(void) {
    section("hadamard");

    Matrix *a = make(2, 3, EW_A);
    Matrix *b = make(2, 3, EW_B);
    Matrix *out = mat_create(2, 3);

    mat_hadamard(out, a, b);
    const nn_double prod[] = {10, 40, 90, 160, 250, 360};
    CHECK_MATRIX(out, 2, 3, prod, "a (.) b element by element");

    mat_hadamard(out, b, a);
    CHECK_MATRIX(out, 2, 3, prod, "b (.) a gives the same (commutative)");

    mat_hadamard(a, a, a);
    const nn_double squares[] = {1, 4, 9, 16, 25, 36};
    CHECK_MATRIX(a, 2, 3, squares, "in place: a = a (.) a squares each one");

    mat_free(a);
    mat_free(b);
    mat_free(out);
}
#endif

#if TEST_MUL
static void test_mul(void) {
    section("mul");

    /* The same matrices you checked by hand. */
    const nn_double a_vals[] = {1, 2, 3, 4, 5, 6};      /* 3x2 */
    const nn_double b_vals[] = {7, 8, 9, 10, 11, 12};   /* 2x3 */
    Matrix *a = make(3, 2, a_vals);
    Matrix *b = make(2, 3, b_vals);

    Matrix *ab = mat_create(3, 3);
    mat_mul(ab, a, b);
    const nn_double ab_expected[] = {27, 30, 33, 61, 68, 75, 95, 106, 117};
    CHECK_MATRIX(ab, 3, 3, ab_expected, "A(3x2) . B(2x3)");

    Matrix *ba = mat_create(2, 2);
    mat_mul(ba, b, a);
    const nn_double ba_expected[] = {76, 100, 103, 136};
    CHECK_MATRIX(ba, 2, 2, ba_expected, "B(2x3) . A(3x2)");

    CHECK_MATRIX(a, 3, 2, a_vals, "A must be unchanged");
    CHECK_MATRIX(b, 2, 3, b_vals, "B must be unchanged");

    /* Multiplying by the identity gives the same matrix back. */
    const nn_double id_vals[] = {1, 0, 0, 1};
    Matrix *id = make(2, 2, id_vals);
    Matrix *a_id = mat_create(3, 2);
    mat_mul(a_id, a, id);
    CHECK_MATRIX(a_id, 3, 2, a_vals, "A . I = A");

    /* Dot product: row (1x3) times column (3x1) gives 1x1. */
    const nn_double u_vals[] = {1, 2, 3};
    const nn_double v_vals[] = {4, 5, 6};
    Matrix *u = make(1, 3, u_vals);
    Matrix *v = make(3, 1, v_vals);
    Matrix *dot = mat_create(1, 1);
    mat_mul(dot, u, v);
    const nn_double dot_expected[] = {32};
    CHECK_MATRIX(dot, 1, 1, dot_expected, "dot product (1x3).(3x1) = 32");

    /* Outer product: column (3x1) times row (1x2) gives 3x2. */
    const nn_double w_vals[] = {4, 5};
    Matrix *col = make(3, 1, u_vals);
    Matrix *row = make(1, 2, w_vals);
    Matrix *outer = mat_create(3, 2);
    mat_mul(outer, col, row);
    const nn_double outer_expected[] = {4, 5, 8, 10, 12, 15};
    CHECK_MATRIX(outer, 3, 2, outer_expected, "outer product (3x1).(1x2)");

    /* Matrix times column vector, like W1 . x in the network. */
    const nn_double w1_vals[] = {1, 2, 3, 4, 5, 6};     /* 3x2 */
    const nn_double x_vals[] = {1, -1};                 /* 2x1 */
    Matrix *w1 = make(3, 2, w1_vals);
    Matrix *x = make(2, 1, x_vals);
    Matrix *z = mat_create(3, 1);
    mat_mul(z, w1, x);
    const nn_double z_expected[] = {-1, -1, -1};
    CHECK_MATRIX(z, 3, 1, z_expected, "W(3x2) . x(2x1)");

    /* out had old values: the result must not add on top of them. */
    mat_fill(ba, 999);
    mat_mul(ba, b, a);
    CHECK_MATRIX(ba, 2, 2, ba_expected,
                 "old values in out must be overwritten, not added to");

    mat_free(a);
    mat_free(b);
    mat_free(ab);
    mat_free(ba);
    mat_free(id);
    mat_free(a_id);
    mat_free(u);
    mat_free(v);
    mat_free(dot);
    mat_free(col);
    mat_free(row);
    mat_free(outer);
    mat_free(w1);
    mat_free(x);
    mat_free(z);
}
#endif

#if TEST_GET_SET
static void test_get_set(void) {
    section("get / set");

    Matrix *m = mat_create(2, 3);
    mat_set(m, 1, 2, 42);
    CHECK(mat_get(m, 1, 2) == 42, "get returns what set wrote");
    CHECK(m->data[5] == 42,
          "(1,2) in a 2x3 must be flat index 1*3+2 = 5 (row-major)");

    mat_set(m, 0, 1, -3);
    CHECK(m->data[1] == -3, "(0,1) must be flat index 1");
    CHECK(mat_get(m, 0, 0) == 0, "untouched element stays 0");

    /* Fill every position with a unique value and read them back. */
    for (size_t r = 0; r < 2; r++) {
        for (size_t c = 0; c < 3; c++) {
            mat_set(m, r, c, (nn_double)(r * 10 + c));
        }
    }
    const nn_double expected[] = {0, 1, 2, 10, 11, 12};
    CHECK_MATRIX(m, 2, 3, expected, "set every (row, col) in row-major");

    mat_free(m);
}
#endif

#if TEST_LOAD_DATA
static void test_load_data(void) {
    section("load_data");

    nn_double source[] = {1, 2, 3, 4, 5, 6};
    Matrix *m = mat_create(2, 3);
    mat_load_data(m, source, sizeof(source) / sizeof(source[0]));
    CHECK_MATRIX(m, 2, 3, source, "values copied in row-major order");

    /* The matrix must hold its own copy, not point at the array. */
    source[0] = 100;
    CHECK(m->data[0] == 1, "changing the source array must not change m");
    CHECK(m->data != source, "m->data must not be the source pointer");

    mat_free(m);
}
#endif

#if TEST_COPY
static void test_copy(void) {
    section("copy");

    Matrix *a = make(2, 3, EW_A);
    Matrix *c = mat_create(2, 3);
    mat_copy(c, a);
    CHECK_MATRIX(c, 2, 3, EW_A, "copy has the same values");
    CHECK(c->data != a->data, "copy must have its own data block");

    a->data[0] = 100;
    CHECK(c->data[0] == 1, "changing the original must not change the copy");

    mat_free(a);
    mat_free(c);
}
#endif

#if TEST_SCALAR_MUL
static void test_scalar_mul(void) {
    section("scalar_mul");

    Matrix *a = make(2, 3, EW_A);
    Matrix *out = mat_create(2, 3);

    mat_scalar_mul(out, a, 2.5);
    const nn_double scaled[] = {2.5, 5, 7.5, 10, 12.5, 15};
    CHECK_MATRIX(out, 2, 3, scaled, "2.5 * a");
    CHECK_MATRIX(a, 2, 3, EW_A, "a must be unchanged");

    mat_scalar_mul(out, a, -1);
    const nn_double neg[] = {-1, -2, -3, -4, -5, -6};
    CHECK_MATRIX(out, 2, 3, neg, "-1 * a");

    mat_scalar_mul(a, a, 0);
    const nn_double zeros[] = {0, 0, 0, 0, 0, 0};
    CHECK_MATRIX(a, 2, 3, zeros, "in place: a = 0 * a");

    mat_free(a);
    mat_free(out);
}
#endif

#if TEST_TRANS
static void test_trans(void) {
    section("trans");

    Matrix *a = make(2, 3, EW_A);          /* [[1,2,3],[4,5,6]] */
    Matrix *t = mat_create(3, 2);
    mat_trans(t, a);
    const nn_double t_expected[] = {1, 4, 2, 5, 3, 6};
    CHECK_MATRIX(t, 3, 2, t_expected, "transpose of 2x3 is 3x2");
    CHECK_MATRIX(a, 2, 3, EW_A, "a must be unchanged");

    Matrix *back = mat_create(2, 3);
    mat_trans(back, t);
    CHECK_MATRIX(back, 2, 3, EW_A, "transposing twice gives the original");

    const nn_double row_vals[] = {7, 8, 9};
    Matrix *row = make(1, 3, row_vals);
    Matrix *col = mat_create(3, 1);
    mat_trans(col, row);
    CHECK_MATRIX(col, 3, 1, row_vals, "row vector becomes column vector");

    mat_free(a);
    mat_free(t);
    mat_free(back);
    mat_free(row);
    mat_free(col);
}
#endif

#if TEST_APPLY
static nn_double square(nn_double x) { return x * x; }
static nn_double negate(nn_double x) { return -x; }

static void test_apply(void) {
    section("apply");

    Matrix *a = make(2, 3, EW_A);
    Matrix *out = mat_create(2, 3);

    mat_apply(out, a, square);
    const nn_double squares[] = {1, 4, 9, 16, 25, 36};
    CHECK_MATRIX(out, 2, 3, squares, "apply square");
    CHECK_MATRIX(a, 2, 3, EW_A, "a must be unchanged");

    mat_apply(a, a, negate);
    const nn_double neg[] = {-1, -2, -3, -4, -5, -6};
    CHECK_MATRIX(a, 2, 3, neg, "in place: apply negate");

    mat_free(a);
    mat_free(out);
}
#endif

#if TEST_FILL_RANDOM
static void test_fill_random(void) {
    section("fill_random");

    srand(42); /* fixed seed: same numbers every run */

    Matrix *m = mat_create(10, 10);
    mat_fill_random(m, -1, 1);

    int in_range = 1;
    int all_same = 1;
    for (size_t i = 0; i < 100; i++) {
        if (m->data[i] < -1 || m->data[i] > 1) {
            in_range = 0;
        }
        if (m->data[i] != m->data[0]) {
            all_same = 0;
        }
    }
    CHECK(in_range, "every value must be within [-1, 1]");
    CHECK(!all_same, "values must not all be equal");

    /* Values should be spread out, not stuck near one end. */
    int below = 0;
    int above = 0;
    for (size_t i = 0; i < 100; i++) {
        if (m->data[i] < 0) {
            below++;
        } else {
            above++;
        }
    }
    CHECK(below > 20 && above > 20,
          "values should fall on both sides of the middle of the range");

    /* Two calls in a row must give different matrices. */
    Matrix *m2 = mat_create(10, 10);
    mat_fill_random(m2, -1, 1);
    int identical = 1;
    for (size_t i = 0; i < 100; i++) {
        if (m->data[i] != m2->data[i]) {
            identical = 0;
        }
    }
    CHECK(!identical,
          "two calls gave identical values (is srand called inside it?)");

    /* A range that doesn't start at 0. */
    Matrix *m3 = mat_create(5, 5);
    mat_fill_random(m3, 10, 20);
    int in_range2 = 1;
    for (size_t i = 0; i < 25; i++) {
        if (m3->data[i] < 10 || m3->data[i] > 20) {
            in_range2 = 0;
        }
    }
    CHECK(in_range2, "every value must be within [10, 20]");

    mat_free(m);
    mat_free(m2);
    mat_free(m3);
}
#endif

/* ---------- main ---------- */

int main(void) {
#if TEST_CREATE_FREE
    test_create_free();
#endif
#if TEST_FILL
    test_fill();
#endif
#if TEST_ADD
    test_add();
#endif
#if TEST_SUB
    test_sub();
#endif
#if TEST_HADAMARD
    test_hadamard();
#endif
#if TEST_MUL
    test_mul();
#endif
#if TEST_GET_SET
    test_get_set();
#endif
#if TEST_LOAD_DATA
    test_load_data();
#endif
#if TEST_COPY
    test_copy();
#endif
#if TEST_SCALAR_MUL
    test_scalar_mul();
#endif
#if TEST_TRANS
    test_trans();
#endif
#if TEST_APPLY
    test_apply();
#endif
#if TEST_FILL_RANDOM
    test_fill_random();
#endif

    printf("\n%d checks, %d failed\n", checks_run, checks_failed);
    if (checks_failed == 0) {
        printf("ALL PASSED\n");
    }
    return checks_failed == 0 ? 0 : 1;
}
