#ifndef CRYPTANALYSIS_H
#define CRYPTANALYSIS_H

#include <inttypes.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

typedef double ACCURACY_TYPE;

#define DOUBLE_EQ(a, b) (fabs((a) - (b)) < 1e-15)

extern uint8_t const s_boxes_aes[256];

void swap_float(double *a, double *b);
void swap_int(unsigned long long *a, unsigned long long *b);
int partition(double *arr, int low, int high);
void quick_sort_recursive(double arr[], int low, int high);
void quick_sort(double *arr, int size);
int partition_with_sizes(double *arr, unsigned long long *sizes, int low, int high);
void quick_sort_with_sizes_rec(double *arr, unsigned long long *sizes, int low, int high);
void quick_sort_with_sizes(double *arr, unsigned long long *sizes, int len);
int count_unique(double *arr, int size);

void precalc_diff_s_boxes(double DP_s[256][256], uint8_t const *s_boxes);
void mix_columns_aes_1column(uint8_t *state1);
void calc_transition_matrix_aes_1column(uint64_t transition_matrix[16][16]);

ACCURACY_TYPE count_p(ACCURACY_TYPE p, uint16_t beta, uint16_t mask);
ACCURACY_TYPE count_p64(ACCURACY_TYPE p, uint8_t beta, uint8_t mask);
int count_alpha_beta(uint8_t gamma, uint8_t beta, uint8_t mask);

void write_to_file64(uint16_t alpha, uint16_t beta, int round, ACCURACY_TYPE value, int total);
ACCURACY_TYPE read_from_file(uint16_t alpha, uint16_t beta, int round);
ACCURACY_TYPE read_from_file64(uint16_t alpha, uint16_t beta, int round);

ACCURACY_TYPE find_max_by_alpha(uint16_t beta, int round);
ACCURACY_TYPE find_max_by_alpha64(uint8_t beta, int round);
ACCURACY_TYPE min_for_t_round(
    ACCURACY_TYPE M, ACCURACY_TYPE p, uint16_t mask, uint16_t alpha, uint16_t beta,
    uint64_t transition_matrix[16][16], int t);
ACCURACY_TYPE min_for_t_round_aes64(
    ACCURACY_TYPE M, ACCURACY_TYPE p, uint8_t mask, uint8_t alpha, uint8_t beta,
    uint64_t transition_matrix[16][16], int t);
ACCURACY_TYPE min_for_t_round_4_2_aes64(
    ACCURACY_TYPE M, ACCURACY_TYPE p, double **probs, unsigned long long **probs_sizes,
    int probs_lengths[], uint8_t mask, uint8_t alpha, uint8_t beta,
    uint64_t transition_matrix[16][16], int t);

void diff_prob_upper_bounds_FULL_S_LAYER(
    uint64_t transition_matrix[16][16], ACCURACY_TYPE p, int number_of_rounds, uint16_t mask);
void diff_prob_upper_bounds(
    uint64_t transition_matrix[16][16], ACCURACY_TYPE p, int number_of_rounds, uint16_t mask);
void diff_prob_upper_bounds4_2(
    uint64_t transition_matrix[16][16], ACCURACY_TYPE p, double **probs,
    unsigned long long **probs_sizes, int probs_lengths[], int number_of_rounds, uint16_t mask);

#endif