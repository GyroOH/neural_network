#include <stdio.h>
#include <stdlib.h>
#include <time.h>

int main() {
    srand(time(NULL));
    double down;
    double up;
    down = 32;
    up = 34;
    for (int i = 0; i < 10; i++) {
        double range = up - down;
        double norm_rand = (double)rand() / (double)RAND_MAX;
        double scaled = norm_rand * range;
        double shifted = scaled + down;
        printf("%f\n", shifted);
    }
    return 0;
}
