#include "cryptanalysis.h"
#include <omp.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <sys/types.h>

#define STATE_SIZE 256
#define TRANSITION_MATRIX_SIZE 16
#define MAX_COMPOSITION_DEPTH 6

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

int count_bits(uint8_t x) {
    int count = 0;
    for (int i = 0; i < 8; i++) {
        if (x >> i & 1) {
            count++;
        }
    }
    return count;
}

static void init_transition_matrix(uint64_t matrix[TRANSITION_MATRIX_SIZE][TRANSITION_MATRIX_SIZE]) {
    for (int i = 0; i < TRANSITION_MATRIX_SIZE; ++i) {
        for (int j = 0; j < TRANSITION_MATRIX_SIZE; ++j) {
            matrix[i][j] = 0;
        }
    }
}

static void print_transition_matrix(uint64_t matrix[TRANSITION_MATRIX_SIZE][TRANSITION_MATRIX_SIZE]) {
    for (int i = 0; i < TRANSITION_MATRIX_SIZE; ++i) {
        for (int j = 0; j < TRANSITION_MATRIX_SIZE; ++j) {
            printf("%" PRIu64 " ", matrix[i][j]);
        }
        printf("\n");
    }
}

static int build_probability_tables(
    double *probs[MAX_COMPOSITION_DEPTH],
    unsigned long long *probs_sizes[MAX_COMPOSITION_DEPTH],
    int probs_lengths[MAX_COMPOSITION_DEPTH]) {
    double dp_s[STATE_SIZE][STATE_SIZE] = {0.0f};
    double dp_s_flatten[STATE_SIZE * STATE_SIZE];

    precalc_diff_s_boxes(dp_s, s_boxes_aes);
    memcpy(dp_s_flatten, dp_s, sizeof(double) * STATE_SIZE * STATE_SIZE);
    quick_sort_recursive(dp_s_flatten, 0, STATE_SIZE * STATE_SIZE - 1);

    int unique_number = count_unique(dp_s_flatten, STATE_SIZE * STATE_SIZE);
    double *unique = malloc(sizeof(double) * (size_t)unique_number);
    unsigned long long *sizes = calloc((size_t)unique_number, sizeof(unsigned long long));
    if (unique == NULL || sizes == NULL) {
        free(unique);
        free(sizes);
        return 0;
    }

    int unique_idx = 0;
    unique[0] = dp_s_flatten[0];
    sizes[0] = 1;
    for (int i = 1; i < STATE_SIZE * STATE_SIZE; i++) {
        if (DOUBLE_EQ(dp_s_flatten[i], unique[unique_idx])) {
            sizes[unique_idx]++;
        } else {
            unique_idx++;
            if (unique_idx == 2) {
                break;
            }
            unique[unique_idx] = dp_s_flatten[i];
            sizes[unique_idx] = 1;
        }
    }
    for (int i = 0; i < unique_number; i++) {
        sizes[i] /= 255;
    }

    probs[0] = malloc(sizeof(double) * (size_t)unique_number);
    probs_sizes[0] = malloc(sizeof(unsigned long long) * (size_t)unique_number);
    if (probs[0] == NULL || probs_sizes[0] == NULL) {
        free(unique);
        free(sizes);
        free(probs[0]);
        free(probs_sizes[0]);
        probs[0] = NULL;
        probs_sizes[0] = NULL;
        return 0;
    }
    memcpy(probs[0], unique, sizeof(double) * (size_t)unique_number);
    memcpy(probs_sizes[0], sizes, sizeof(unsigned long long) * (size_t)unique_number);
    probs_lengths[0] = unique_number;
    free(unique);
    free(sizes);

    for (int i = 1; i < MAX_COMPOSITION_DEPTH; i++) {
        int len1 = probs_lengths[i - 1];
        int len2 = probs_lengths[0];
        int total_len = len1 * len2;

        probs[i] = malloc(sizeof(double) * (size_t)total_len);
        probs_sizes[i] = malloc(sizeof(unsigned long long) * (size_t)total_len);
        if (probs[i] == NULL || probs_sizes[i] == NULL) {
            free(probs[i]);
            free(probs_sizes[i]);
            probs[i] = NULL;
            probs_sizes[i] = NULL;
            return 0;
        }

        for (int j = 0; j < len1; j++) {
            for (int k = 0; k < len2; k++) {
                int idx = j * len2 + k;
                probs[i][idx] = probs[i - 1][j] * probs[0][k];
                probs_sizes[i][idx] = probs_sizes[i - 1][j] * probs_sizes[0][k];
            }
        }

        quick_sort_with_sizes(probs[i], probs_sizes[i], total_len);

        int compressed_idx = 0;
        for (int j = 1; j < total_len; j++) {
            if (DOUBLE_EQ(probs[i][j], probs[i][compressed_idx])) {
                probs_sizes[i][compressed_idx] += probs_sizes[i][j];
            } else {
                compressed_idx++;
                probs[i][compressed_idx] = probs[i][j];
                probs_sizes[i][compressed_idx] = probs_sizes[i][j];
            }
        }

        probs[i] = realloc(probs[i], sizeof(double) * (size_t)(compressed_idx + 1));
        probs_sizes[i] = realloc(probs_sizes[i], sizeof(unsigned long long) * (size_t)(compressed_idx + 1));
        probs_lengths[i] = compressed_idx + 1;
    }

    return 1;
}

static void print_probability_tables(
    double *probs[MAX_COMPOSITION_DEPTH],
    unsigned long long *probs_sizes[MAX_COMPOSITION_DEPTH],
    int probs_lengths[MAX_COMPOSITION_DEPTH]) {
    for (int table_idx = 0; table_idx < MAX_COMPOSITION_DEPTH; table_idx++) {
        for (int i = 0; i < probs_lengths[table_idx]; ++i) {
            printf("%.21f %llu ", probs[table_idx][i], probs_sizes[table_idx][i]);
        }
        printf("\n");
    }
}

static void write_round_zero_upper_bounds(
    uint64_t transition_matrix[TRANSITION_MATRIX_SIZE][TRANSITION_MATRIX_SIZE],
    uint8_t mask,
    double *probs[MAX_COMPOSITION_DEPTH],
    unsigned long long *probs_sizes[MAX_COMPOSITION_DEPTH],
    int probs_lengths[MAX_COMPOSITION_DEPTH]) {
    #pragma omp parallel for collapse(2) schedule(dynamic)
    for (uint16_t gamma = 0; gamma < STATE_SIZE; gamma++) {
        for (uint16_t beta = 0; beta < STATE_SIZE; ++beta) {
            uint64_t number_of_transitions =
                count_transitions_for_masks((uint8_t)gamma, (uint8_t)beta, transition_matrix);
            if (number_of_transitions == 0) {
                continue;
            }

            ACCURACY_TYPE sum = 0;
            int bits = count_bits((uint8_t)(beta & mask));
            if (bits == 0) {
                write_to_file64(gamma, beta, 0, sum, STATE_SIZE * STATE_SIZE);
                continue;
            }

            bits -= 1;
            double *our_probs = probs[bits];
            unsigned long long *our_sizes = probs_sizes[bits];
            int our_length = probs_lengths[bits];
            uint64_t remaining = number_of_transitions;
            int k = 0;

            while (k < our_length) {
                if (remaining < our_sizes[k]) {
                    sum += remaining * our_probs[k];
                    break;
                }
                sum += our_sizes[k] * our_probs[k];
                remaining -= our_sizes[k];
                k++;
            }
            write_to_file64(gamma, beta, 0, sum, STATE_SIZE * STATE_SIZE);
        }
    }
}

static void free_probability_tables(
    double *probs[MAX_COMPOSITION_DEPTH],
    unsigned long long *probs_sizes[MAX_COMPOSITION_DEPTH]) {
    for (int i = 0; i < MAX_COMPOSITION_DEPTH; ++i) {
        free(probs[i]);
        free(probs_sizes[i]);
    }
}

int main() {
    (void)mkdir("output", 0775);

    uint64_t transition_matrix[TRANSITION_MATRIX_SIZE][TRANSITION_MATRIX_SIZE];
    init_transition_matrix(transition_matrix);
    calc_transition_matrix_aes_1column(transition_matrix);
    print_transition_matrix(transition_matrix);

    double *probs[MAX_COMPOSITION_DEPTH] = {0};
    unsigned long long *probs_sizes[MAX_COMPOSITION_DEPTH] = {0};
    int probs_lengths[MAX_COMPOSITION_DEPTH] = {0};
    if (!build_probability_tables(probs, probs_sizes, probs_lengths)) {
        fprintf(stderr, "failed to build probability tables\n");
        free_probability_tables(probs, probs_sizes);
        return 1;
    }
    print_probability_tables(probs, probs_sizes, probs_lengths);

    uint8_t mask = (uint8_t)((1 << 7) ^ (1 << 6) ^ (1 << 5) ^ (1 << 4) ^ (1 << 3) ^ (1 << 1));
    write_round_zero_upper_bounds(transition_matrix, mask, probs, probs_sizes, probs_lengths);
    diff_prob_upper_bounds4_2(
        transition_matrix, (ACCURACY_TYPE)1.0f / 64.0f,
        probs, probs_sizes, probs_lengths, 12, mask);
    free_probability_tables(probs, probs_sizes);

    return 0;
}