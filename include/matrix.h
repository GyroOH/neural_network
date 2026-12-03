#pragma once
#include <cstddef>
#include <stddef.h>

typedef double nn_double;

typedef struct {
    size_t rows;
    size_t columns;
    double *data;
} Matrix;

Matrix *mat_create(size_t rows, size_t columns);
void mat_load_data(Matrix *matrix, const nn_double *data);
void mat_free(Matrix *matrix);
void mat_fill(Matrix *matrix, nn_double value);
void mat_fill_random(Matrix *matrix, nn_double lower_limit,
                     nn_double upper_limit);

nn_double mat_get(const Matrix *matrix, size_t row, size_t column);
void mat_set(Matrix *matrix, size_t row, size_t column, nn_double value);
void mat_print(const Matrix *matrix);

void mat_add(const Matrix *matrix, Matrix *out);
void mat_scalar_mul(Matrix *out, nn_double scalar);
