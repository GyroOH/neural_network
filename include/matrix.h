#pragma once
#include <stdbool.h>
#include <stddef.h>

typedef double nn_double;

typedef nn_double (*apply_function)(nn_double);

typedef struct {
    size_t rows;
    size_t columns;
    nn_double *data;
} Matrix;

Matrix *mat_create(size_t rows, size_t columns); // DONE
void mat_load_data(Matrix *matrix, const nn_double *data, size_t data_size);
void mat_free(Matrix *matrix);                  // DONE
void mat_fill(Matrix *matrix, nn_double value); // DONE
void mat_fill_random(Matrix *matrix, nn_double lower_limit,
                     nn_double upper_limit); // DONE

nn_double mat_get(const Matrix *matrix, size_t row, size_t column);
void mat_set(Matrix *matrix, size_t row, size_t column, nn_double value);
void mat_print(const Matrix *matrix);

void mat_add(Matrix *out, const Matrix *a, const Matrix *b);         // DONE
void mat_sub(Matrix *out, const Matrix *a, const Matrix *b);         // DONE
void mat_mul(Matrix *out, const Matrix *a, const Matrix *b);         // DONE
void mat_hadamard(Matrix *out, const Matrix *a, const Matrix *b);    // DONE
void mat_trans(Matrix *out, const Matrix *a);                        // DONE
void mat_scalar_mul(Matrix *out, const Matrix *a, nn_double scalar); // DONE
void mat_copy(Matrix *out, const Matrix *a);                         // DONE
void mat_apply(Matrix *out, const Matrix *a, apply_function f);      // DONE
