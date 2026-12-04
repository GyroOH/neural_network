#include "matrix.h"
#include <assert.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

static bool mat_dims_eq(const Matrix *a, const Matrix *b) {
    return (a->rows == b->rows) && (a->columns == b->columns);
}

Matrix *mat_create(size_t rows, size_t columns) {
    assert((rows > 0 && columns > 0) &&
           "The dimensions of the matrix are less than 1.");
    Matrix *matrix = calloc(1, sizeof(Matrix));
    if (matrix == NULL) {
        fprintf(stderr, "Error: memory allocation failed.\n");
        abort();
    }
    matrix->rows = rows;
    matrix->columns = columns;
    matrix->data = calloc(rows * columns, sizeof(nn_double));
    if (matrix->data == NULL) {
        fprintf(stderr, "Error: memory allocation failed.\n");
        abort();
    }
    return matrix;
}

void mat_load_data(Matrix *matrix, const nn_double *data, size_t data_length) {
    assert(matrix != NULL && "The matrix is invalid.");
    assert(data != NULL && "The data is invalid.");
    assert(((matrix->rows * matrix->columns) == data_length) &&
           "The data provided is of the wrong dimension.");

    size_t number_of_elements = matrix->rows * matrix->columns;
    for (size_t index = 0; index < number_of_elements; index++) {
        matrix->data[index] = data[index];
    }
}

void mat_free(Matrix *matrix) {
    if (matrix == NULL) {
        return;
    }
    free(matrix->data);
    free(matrix);
}

void mat_fill(Matrix *matrix, nn_double value) {
    assert(matrix != NULL && "The matrix is invalid.");

    size_t number_of_elements = matrix->rows * matrix->columns;
    for (size_t index = 0; index < number_of_elements; index++) {
        matrix->data[index] = value;
    }
}

void mat_fill_random(Matrix *matrix, nn_double lower_limit,
                     nn_double upper_limit) {
    assert(matrix != NULL && "The matrix is invalid.");
    assert((upper_limit > lower_limit) &&
           "The lower limit is greater than the upper limit.");

    nn_double range = upper_limit - lower_limit;
    size_t number_of_elements = matrix->rows * matrix->columns;
    for (size_t index = 0; index < number_of_elements; index++) {
        nn_double norm_rand = (nn_double)rand() / RAND_MAX;
        nn_double scaled = norm_rand * range;
        nn_double shifted = scaled + lower_limit;
        matrix->data[index] = shifted;
    }
}

nn_double mat_get(const Matrix *matrix, size_t row, size_t column) {
    assert(matrix != NULL && "The matrix is invalid.");
    assert(((matrix->rows > row) && (matrix->columns > column)) &&
           "The index is out of range.");
    return matrix->data[matrix->columns * row + column];
}

void mat_set(Matrix *matrix, size_t row, size_t column, nn_double value) {
    assert(matrix != NULL && "The matrix is invalid.");
    assert(((matrix->rows > row) && (matrix->columns > column)) &&
           "The index is out of range.");
    matrix->data[matrix->columns * row + column] = value;
}

void mat_print(const Matrix *matrix) {
    assert(matrix != NULL && "The matrix is invalid.");
    printf("[");
    for (size_t row = 0; row < matrix->rows; row++) {
        if (row == 0) {
            printf("[");
        } else {
            printf(" [");
        }
        for (size_t column = 0; column < matrix->columns; column++) {
            printf("%10.4f", matrix->data[matrix->columns * row + column]);
        }
        if (row == matrix->rows - 1) {
            printf("]");
        } else {
            printf("]\n");
        }
    }
    printf("]\n");
}

void mat_add(Matrix *out, const Matrix *a, const Matrix *b) {
    assert(out != NULL && "The matrix is invalid.");
    assert(a != NULL && "The matrix is invalid.");
    assert(b != NULL && "The matrix is invalid.");
    assert(mat_dims_eq(a, b) &&
           "The size of the columns or the rows is not the same.");
    assert(
        mat_dims_eq(a, out) &&
        "The size of the result matrix is not the same as the other matrices.");

    size_t number_of_elements = out->rows * out->columns;
    for (size_t index = 0; index < number_of_elements; index++) {
        out->data[index] = a->data[index] + b->data[index];
    }
}

void mat_sub(Matrix *out, const Matrix *a, const Matrix *b) {
    assert(out != NULL && "The matrix is invalid.");
    assert(a != NULL && "The matrix is invalid.");
    assert(b != NULL && "The matrix is invalid.");
    assert(mat_dims_eq(a, b) &&
           "The size of the columns or the rows is not the same.");
    assert(
        mat_dims_eq(a, out) &&
        "The size of the result matrix is not the same as the other matrices.");

    size_t number_of_elements = out->rows * out->columns;
    for (size_t index = 0; index < number_of_elements; index++) {
        out->data[index] = a->data[index] - b->data[index];
    }
}

void mat_mul(Matrix *out, const Matrix *a, const Matrix *b) {
    assert(out != NULL && "The matrix is invalid.");
    assert(a != NULL && "The matrix is invalid.");
    assert(b != NULL && "The matrix is invalid.");
    assert((a->columns == b->rows) &&
           "The inner dimensions of both matrices are not the same.");
    assert(((out->rows == a->rows) && (out->columns == b->columns)) &&
           "The dimensions of the result matrix do not match.");
    assert(((out != a) && (out != b)) &&
           "The result matrix can not be the input matrix.");

    size_t number_of_elements = out->rows * out->columns;
    size_t shared_dimension = b->rows;
    for (size_t element = 0; element < number_of_elements; element++) {
        nn_double mul_element = 0;
        for (size_t count = 0; count < shared_dimension; count++) {
            mul_element +=
                a->data[((element / b->columns) * a->columns) + count] *
                b->data[(element % b->columns) + count * b->columns];
        }
        out->data[element] = mul_element;
    }
}

void mat_hadamard(Matrix *out, const Matrix *a, const Matrix *b) {
    assert(out != NULL && "The matrix is invalid.");
    assert(a != NULL && "The matrix is invalid.");
    assert(b != NULL && "The matrix is invalid.");
    assert(mat_dims_eq(a, b) &&
           "The size of the columns or the rows is not the same.");
    assert(
        mat_dims_eq(a, out) &&
        "The size of the result matrix is not the same as the other matrices.");

    size_t number_of_elements = out->rows * out->columns;
    for (size_t index = 0; index < number_of_elements; index++) {
        out->data[index] = a->data[index] * b->data[index];
    }
}

void mat_trans(Matrix *out, const Matrix *a) {
    assert(out != NULL && "The matrix is invalid.");
    assert(a != NULL && "The matrix is invalid.");
    assert(((out->columns == a->rows) && (out->rows == a->columns)) &&
           "The dimensions of the result matrix are not correct.");
    assert((out != a) && "The result matrix can not be the input matrix.");

    size_t number_of_elements = out->rows * out->columns;
    for (size_t element = 0; element < number_of_elements; element++) {
        out->data[element] =
            a->data[(element % a->rows) * a->columns + element / a->rows];
    }
}

void mat_scalar_mul(Matrix *out, const Matrix *a, nn_double scalar) {
    assert(out != NULL && "The matrix is invalid.");
    assert(a != NULL && "The matrix is invalid.");
    assert(mat_dims_eq(out, a) &&
           "The size of the columns or the rows is not the same.");

    size_t number_of_elements = out->rows * out->columns;
    for (size_t element = 0; element < number_of_elements; element++) {
        out->data[element] = scalar * a->data[element];
    }
}

void mat_copy(Matrix *out, const Matrix *a) {
    assert(out != NULL && "The matrix is invalid.");
    assert(a != NULL && "The matrix is invalid.");
    assert(mat_dims_eq(out, a) &&
           "The size of the columns or the rows is not the same.");

    size_t number_of_elements = out->rows * out->columns;
    for (size_t element = 0; element < number_of_elements; element++) {
        out->data[element] = a->data[element];
    }
}

void mat_apply(Matrix *out, const Matrix *a, apply_function f) {
    assert(out != NULL && "The matrix is invalid.");
    assert(a != NULL && "The matrix is invalid.");
    assert(f != NULL && "The function if invalid.");
    assert(mat_dims_eq(out, a) &&
           "The size of the columns or the rows is not the same.");

    size_t number_of_elements = out->rows * out->columns;
    for (size_t element = 0; element < number_of_elements; element++) {
        out->data[element] = f(a->data[element]);
    }
}
