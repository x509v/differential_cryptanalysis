#include "cryptanalysis.h"
#include <stdlib.h>
#include <tgmath.h>

static uint64_t count_transitions_for_masks(
    uint8_t gamma, uint8_t beta, uint64_t transition_matrix[16][16]) {
    uint64_t w1 = (uint64_t)transition_matrix[(gamma & 0x1) | (((gamma >> 3) & 0x1) << 1) |
                                              (((gamma >> 4) & 0x1) << 2) |
                                              (((gamma >> 7) & 0x1) << 3)]
                                             [((beta >> 1) & 0x1) | (((beta >> 3) & 0x1) << 1) |
                                              (((beta >> 5) & 0x1) << 2) |
                                              (((beta >> 7) & 0x1) << 3)];
    uint64_t w2 = (uint64_t)transition_matrix[((gamma >> 1) & 0x1) | (((gamma >> 2) & 0x1) << 1) |
                                              (((gamma >> 5) & 0x1) << 2) |
                                              (((gamma >> 6) & 0x1) << 3)]
                                             [(beta & 0x1) | (((beta >> 2) & 0x1) << 1) |
                                              (((beta >> 4) & 0x1) << 2) |
                                              (((beta >> 6) & 0x1) << 3)];
    return w1 * w2;
}


static uint8_t xtime(uint8_t x) {
    return ((x << 1) ^ (((x >> 7) & 1) * 0x1b));
}


void precalc_diff_s_boxes(double DP_s[256][256], uint8_t const *s_boxes) {
    for (int alpha = 1; alpha < 256; alpha++) {
        for (int x = 0; x < 256; x++) {
            DP_s[alpha][s_boxes[x] ^ s_boxes[x ^ alpha]]++;
        }
    }
    for (int i = 0; i < 256; i++) {
        for (int j = 0; j < 256; j++) {
            DP_s[i][j] /= 256;
        }
    }
}


void swap_float(double *a, double *b) {
    double temp = *a;
    *a = *b;
    *b = temp;
}

void swap_int(unsigned long long *a, unsigned long long *b) {
    unsigned long long temp = *a;
    *a = *b;
    *b = temp;
}


int partition(double *arr, int low, int high) {
    double pivot_value = arr[high];
    int i = low;
    for (int j = low; j < high; ++j) {
        if (arr[j] > pivot_value) {
            swap_float(&arr[i], &arr[j]);
            i++;
        }
    }
    swap_float(&arr[i], &arr[high]);
    return i;
}

void quick_sort_recursive(double arr[], int low, int high) {
    if (low < high) {
        int pivot_i = partition(arr, low, high);
        quick_sort_recursive(arr, low, pivot_i - 1);
        quick_sort_recursive(arr, pivot_i + 1, high);
    }
}

void quick_sort(double *arr, int size) {
    quick_sort_recursive(arr, 0, size - 1);
}


int count_unique(double *arr, int size) {
    // only sorted array
    if (size == 0) return 0;
    int count = 1; // first element is always unique
    for (int i = 1; i < size; i++) {
        if (arr[i] != arr[i - 1]) {
            count++;
        }
    }
    return count;
}


int partition_with_sizes(double *arr, unsigned long long *sizes, int low, int high) {
    double pivot = arr[high];
    int i = low - 1;

    for (int j = low; j < high; j++) {
        if (arr[j] > pivot) {
            i++;
            swap_float(&arr[i], &arr[j]);
            swap_int(&sizes[i], &sizes[j]);
        }
    }

    swap_float(&arr[i + 1], &arr[high]);
    swap_int(&sizes[i + 1], &sizes[high]);

    return i + 1;
}

void quick_sort_with_sizes_rec(double *arr, unsigned long long *sizes, int low, int high) {
    if (low < high) {
        int pi = partition_with_sizes(arr, sizes, low, high);
        quick_sort_with_sizes_rec(arr, sizes, low, pi - 1);
        quick_sort_with_sizes_rec(arr, sizes, pi + 1, high);
    }
}

void quick_sort_with_sizes(double *arr, unsigned long long *sizes, int len) {
    quick_sort_with_sizes_rec(arr, sizes, 0, len - 1);
}


void mix_columns_aes_1column(uint8_t *state1) {
    uint8_t Tmp, Tm, t;

    t   = state1[0];
    Tmp = state1[0] ^ state1[1] ^ state1[2] ^ state1[3];
    Tm  = state1[0] ^ state1[1]; Tm = xtime(Tm); state1[0] ^= Tm ^ Tmp;
    Tm  = state1[1] ^ state1[2]; Tm = xtime(Tm); state1[1] ^= Tm ^ Tmp;
    Tm  = state1[2] ^ state1[3]; Tm = xtime(Tm); state1[2] ^= Tm ^ Tmp;
    Tm  = state1[3] ^ t;         Tm = xtime(Tm); state1[3] ^= Tm ^ Tmp;
}


void calc_transition_matrix_aes_1column(uint64_t transition_matrix[16][16]) {
    uint8_t array[4];
    size_t i;
    for (i = 0; i < 4294967296; ++i) {
        array[0] = (i >> 24) & 0xFF; // most significant byte
        array[1] = (i >> 16) & 0xFF;
        array[2] = (i >>  8) & 0xFF;
        array[3] =  i        & 0xFF;

        uint8_t template_alpha = 0;
        if (array[3] != 0) template_alpha += 1;
        if (array[2] != 0) template_alpha += 2;
        if (array[1] != 0) template_alpha += 4;
        if (array[0] != 0) template_alpha += 8;

        mix_columns_aes_1column(array);

        uint8_t template_beta = 0;
        if (array[3] != 0) template_beta += 1;
        if (array[2] != 0) template_beta += 2;
        if (array[1] != 0) template_beta += 4;
        if (array[0] != 0) template_beta += 8;

        transition_matrix[template_alpha][template_beta] += 1;
    }
}


ACCURACY_TYPE count_p(ACCURACY_TYPE p, uint16_t beta, uint16_t mask) {
    ACCURACY_TYPE final_p = 1;
    int count_bits_under_mask = 0;
    for (int i = 0; i < 16; ++i) {
        if (!(mask >> i & 0x1)) {
            count_bits_under_mask += (beta >> i) & 0x1;
        }
    }

    int power_of_p = 0;
    for (int i = 0; i < 16; ++i) {
        if ((beta >> i) & 0x1) {
            power_of_p += 1;
        }
    }
    power_of_p -= count_bits_under_mask;

    for (int i = 0; i < power_of_p; ++i) {
        final_p *= p;
    }
    return final_p;
}


ACCURACY_TYPE count_p64(ACCURACY_TYPE p, uint8_t beta, uint8_t mask) {
    ACCURACY_TYPE final_p = 1;
    int count_bits_under_mask = 0;
    for (int i = 0; i < 8; ++i) {
        if ((mask >> i & 0x1) == 0) {
            count_bits_under_mask += (beta >> i) & 0x1;
        }
    }

    int power_of_p = 0;
    for (int i = 0; i < 8; ++i) {
        if ((beta >> i) & 0x1) {
            power_of_p += 1;
        }
    }
    power_of_p -= count_bits_under_mask;

    for (int i = 0; i < power_of_p; ++i) {
        final_p *= p;
    }
    return final_p;
}

int count_alpha_beta(uint8_t gamma, uint8_t beta, uint8_t mask) {
    uint8_t new_mask = ~mask;
    for (int i = 0; i < 8; i++) {
        if (new_mask >> i & 0x1) {
            if (gamma >> i != beta >> i) {
                return 0;
            }
        }
    }
    return 1;
}

ACCURACY_TYPE find_max_by_alpha(uint16_t beta, int round) {
    ACCURACY_TYPE max = read_from_file(0, beta, round);
    for (int alpha = 1; alpha < 65536; ++alpha) {
        ACCURACY_TYPE tmp = read_from_file(alpha, beta, round);
        if (tmp > max) {
            max = tmp;
        }
    }
    return max;
}


ACCURACY_TYPE find_max_by_alpha64(uint8_t beta, int round) {
    ACCURACY_TYPE max = read_from_file64(1, beta, round);
    for (int alpha = 1; alpha < 256; ++alpha) {
        ACCURACY_TYPE tmp = read_from_file64(alpha, beta, round);
        if (tmp > max) {
            max = tmp;
        }
    }
    return max;
}


ACCURACY_TYPE min_for_t_round(
    ACCURACY_TYPE M, ACCURACY_TYPE p,
    uint16_t mask, uint16_t alpha, uint16_t beta,
    uint64_t transition_matrix[16][16], int t)
{
    ACCURACY_TYPE sum = 0;
    for (int gamma = 0; gamma < 65536; ++gamma) {

        uint64_t number_of_transitions =
            transition_matrix[( gamma        & 0x1) | ((gamma >>  5) & 0x1) | ((gamma >> 10) & 0x1) | ((gamma >> 15) & 0x1)]
                             [( beta         & 0x1) | ((beta  >>  4) & 0x1) | ((beta  >>  8) & 0x1) | ((beta  >> 12) & 0x1)]
          * transition_matrix[((gamma >>  1) & 0x1) | ((gamma >>  6) & 0x1) | ((gamma >> 11) & 0x1) | ((gamma >> 12) & 0x1)]
                             [((beta  >>  1) & 0x1) | ((beta  >>  5) & 0x1) | ((beta  >>  9) & 0x1) | ((beta  >> 13) & 0x1)]
          * transition_matrix[((gamma >>  2) & 0x1) | ((gamma >>  7) & 0x1) | ((gamma >>  8) & 0x1) | ((gamma >> 13) & 0x1)]
                             [((beta  >>  2) & 0x1) | ((beta  >>  6) & 0x1) | ((beta  >> 10) & 0x1) | ((beta  >> 14) & 0x1)]
          * transition_matrix[((gamma >>  3) & 0x1) | ((gamma >>  4) & 0x1) | ((gamma >>  9) & 0x1) | ((gamma >> 14) & 0x1)]
                             [((beta  >>  3) & 0x1) | ((beta  >>  7) & 0x1) | ((beta  >> 11) & 0x1) | ((beta  >> 15) & 0x1)];

        sum += read_from_file(alpha, gamma, t - 1) * number_of_transitions * count_p(p, beta, mask);
    }
    return M < sum ? M : sum;
}


ACCURACY_TYPE min_for_t_round_aes64(
    ACCURACY_TYPE M, ACCURACY_TYPE p,
    uint8_t mask, uint8_t alpha, uint8_t beta,
    uint64_t transition_matrix[16][16], int t)
{
    ACCURACY_TYPE sum = 0;
    for (uint16_t gamma = 0; gamma < 256; ++gamma) {
        uint64_t number_of_transitions =
            count_transitions_for_masks((uint8_t)gamma, beta, transition_matrix);
        sum += read_from_file64(alpha, gamma, t - 1)
             * number_of_transitions
             * count_p64(p, beta, mask)
             * count_alpha_beta(gamma, beta, mask);
    }
    // printf("sum: %lf\n", sum);
    return M < sum ? M : sum;
}

ACCURACY_TYPE min_for_t_round_4_2_aes64(
    ACCURACY_TYPE M, ACCURACY_TYPE p,
    double **probs, unsigned long long **probs_sizes, int probs_lengths[],
    uint8_t mask, uint8_t alpha, uint8_t beta,
    uint64_t transition_matrix[16][16], int t)
{
    ACCURACY_TYPE sum = 0;
    for (uint16_t gamma = 0; gamma < 256; ++gamma) {
        uint64_t number_of_transitions =
            count_transitions_for_masks((uint8_t)gamma, beta, transition_matrix);
        if (number_of_transitions > 0) {
            ACCURACY_TYPE readed1 = read_from_file64(alpha, gamma, t - 1);
            ACCURACY_TYPE readed2 = read_from_file64(gamma, beta, 0);
            sum += readed2 * readed1;
        }
    }
    // printf("sum: %lf\n", sum);
    return M < sum ? M : sum;
}


void diff_prob_upper_bounds_FULL_S_LAYER(
    uint64_t transition_matrix[16][16],
    ACCURACY_TYPE p, int number_of_rounds, uint16_t mask)
{
    for (int i = 0; i < 256; ++i) {
        for (int j = 0; j < 256; ++j) {
            ACCURACY_TYPE p1 = count_p64(p, j, mask);
            ACCURACY_TYPE p2 = p * p * p * p;
            write_to_file64(i, j, 2, p1 < p2 ? p1 : p2, 256 * 256);
        }
    }
    for (int t = 3; t <= number_of_rounds; ++t) {
        for (int j = 1; j < 256; ++j) { // iteration over betas
            ACCURACY_TYPE max = find_max_by_alpha64(j, t - 1);
            for (int k = 1; k < 256; ++k) { // iteration over alphas
                ACCURACY_TYPE min = min_for_t_round_aes64(max, p, mask, k, j, transition_matrix, t);
                // printf("alpha: %d, beta: %d, max: %lf, min: %lf\n", k, j, max, min);
                write_to_file64(k, j, t, min, 256 * 256);
            }
        }
    }
}

void diff_prob_upper_bounds(
    uint64_t transition_matrix[16][16],
    ACCURACY_TYPE p, int number_of_rounds, uint16_t mask)
{
    for (int i = 0; i < 256; ++i) {
        for (int j = 0; j < 256; ++j) {
            ACCURACY_TYPE final_p = count_p64(p, j, mask) * (i == j ? 1.0 : 0.0);
            write_to_file64(i, j, 1, final_p, 256 * 256);
        }
    }
    for (int t = 2; t <= number_of_rounds; ++t) {
        write_to_file64(0, 0, t, 1.0f, 256 * 256);
        for (int j = 1; j < 256; ++j) { // iteration over betas
            ACCURACY_TYPE max = find_max_by_alpha64(j, t - 1);
            for (int k = 1; k < 256; ++k) { // iteration over alphas
                ACCURACY_TYPE min = min_for_t_round_aes64(max, p, mask, k, j, transition_matrix, t);
                // printf("alpha: %d, beta: %d, max: %lf, min: %lf\n", k, j, max, min);
                write_to_file64(k, j, t, min, 256 * 256);
            }
        }
    }
}


void diff_prob_upper_bounds4_2(
    uint64_t transition_matrix[16][16],
    ACCURACY_TYPE p,
    double **probs, unsigned long long **probs_sizes, int probs_lengths[],
    int number_of_rounds, uint16_t mask)
{
    for (int i = 0; i < 256; ++i) {
        for (int j = 0; j < 256; ++j) {
            ACCURACY_TYPE final_p = count_p64(p, j, mask) * (i == j ? 1.0 : 0.0);
            write_to_file64(i, j, 1, final_p, 256 * 256);
        }
    }
    for (int t = 2; t <= number_of_rounds; ++t) {
        write_to_file64(0, 0, t, 1.0f, 256 * 256);
        for (int j = 1; j < 256; ++j) { // iteration over betas
            ACCURACY_TYPE max = find_max_by_alpha64(j, t - 1);
            for (int k = 1; k < 256; ++k) { // iteration over alphas
                if (max == 0) {
                    write_to_file64(k, j, t, max, 256 * 256);
                } else {
                    ACCURACY_TYPE min = min_for_t_round_4_2_aes64(
                        max, p, probs, probs_sizes, probs_lengths,
                        mask, k, j, transition_matrix, t);
                    // printf("alpha: %d, beta: %d, max: %lf, min: %lf\n", k, j, max, min);
                    write_to_file64(k, j, t, min, 256 * 256);
                }
            }
        }
    }
}