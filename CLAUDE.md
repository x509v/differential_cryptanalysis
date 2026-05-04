# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Build and Run

```bash
# Configure and build
cmake -S . -B build
cmake --build build -j

# Run
./build/differential_crypta
```

Requires OpenMP. The binary creates and writes to `output/` in the working directory.

## Architecture

This tool computes **upper bounds on differential probabilities** across multiple rounds of AES (restricted to one column of the 8-bit state representation).

### Computation pipeline (`main.c`)

1. **Transition matrix** — `calc_transition_matrix_aes_1column` exhaustively enumerates all 2³² 4-byte inputs through AES MixColumns and counts how many inputs with activity pattern `α` produce output with activity pattern `β`. The result is a 16×16 matrix (activity patterns are 4-bit, one bit per non-zero byte in the column).

2. **Probability tables** — `build_probability_tables` precomputes sorted, compressed distributions of S-box differential probabilities (`DP_S`) for compositions of 1 through 6 S-boxes. These power later upper-bound calculations.

3. **Round 0 upper bounds** — `write_round_zero_upper_bounds` fills `output/round_00.bin`: for each (α, β) pair, it greedily sums the largest S-box differential probabilities compatible with the number of active S-boxes, using the transition matrix to count how many transitions exist.

4. **Multi-round upper bounds** — `diff_prob_upper_bounds4_2` iterates round by round (1 through `number_of_rounds`). For each (α, β) at round `t`, it sums over intermediate values γ: `DP[α→γ, t-1] × DP[γ→β, 0]`, capped by the previous round's maximum over α.

### I/O (`src/io.c`)

Round data is persisted as flat binary files `output/round_NN.bin`. Each file stores `ACCURACY_TYPE` (double) values at offset `alpha * total + beta`. `write_to_file64` and `read_from_file64` use 256×256 indexing (8-bit state); `read_from_file` uses 65536×65536 (16-bit, legacy).

### Bit-interleaving convention

`count_transitions_for_masks` and `min_for_t_round` extract bits from α/β using a fixed interleaving pattern that maps the 8-bit combined column mask onto two independent 4-bit column activity indices. This encoding must stay consistent between the transition matrix builder and all callers.

### `ACCURACY_TYPE`

Defined as `double` in `include/cryptanalysis.h`. Changing it affects both the in-memory computation and the binary file layout on disk (files become incompatible across type changes).
