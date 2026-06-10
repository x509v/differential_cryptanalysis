# Differential Crypta

C implementation for computing **upper bounds on differential probabilities** of a reduced AES-like cipher, based on the theory in [`papers/main.md`](papers/main.md).

## Background

Differential cryptanalysis studies input/output difference pairs \((\alpha, \beta)\) and their probabilities:

\[
\mathrm{DP}_f(\alpha, \beta) = \frac{1}{2^n} \sum_x [f(x \oplus \alpha) = f(x) \oplus \beta]
\]

The quantity of interest is the **maximum differential probability (MDP)** over all non-zero \(\alpha\). For iterative ciphers, security estimates are built from round-by-round upper bounds rather than exact characteristic probabilities.

This project targets a **generalized PSP-network** (partial substitution + partial identity): only a subset of state bytes pass through S-boxes, controlled by an activity mask. The paper compares two bounding algorithms:

- **Algorithm 1** — uses the maximum S-box MDP and transition counts only (looser bounds).
- **Algorithm 2** — uses the **exact sorted S-box differential distribution**, producing tighter bounds (up to ~255× improvement in the paper's experiments).

This codebase implements the Algorithm 2 approach via `diff_prob_upper_bounds4_2`.

## Model Cipher

The experiments use an AES-like cipher with a **4×2 state** (instead of the standard 4×4):

| Layer | Description |
|-------|-------------|
| **PS-layer** | Substitution on a mask-selected subset of bytes; AES S-boxes are used throughout |
| **L-layer** | Custom byte-swap ShiftRows variant + standard AES MixColumns applied per column |

Two ShiftRows variants are studied in the paper (swap rows 1↔3, swap rows 0↔2). The transition matrix in this tool is built from AES MixColumns applied to a single 4-byte column.

## What the Program Does

1. **Transition matrix** — exhaustively enumerates all \(2^{32}\) 4-byte inputs through MixColumns and counts transitions between activity templates \(\hat\alpha \to \hat\beta\).
2. **S-box distributions** — precomputes AES S-box differential probabilities and builds sorted, compressed distributions for compositions of 1–6 active S-boxes.
3. **Round 0 bounds** — for each \((\gamma, \beta)\) pair, greedily sums the largest compatible S-box probabilities up to the transition count.
4. **Multi-round bounds** — iterates rounds 1…N, combining previous-round bounds with the transition matrix and exact S-box distributions.

Results are written as binary tables to `output/round_NN.bin` (one file per round).

## Project Structure

- `include/cryptanalysis.h` — public declarations and shared types
- `src/cryptanalysis.c` — core math and upper-bound routines
- `src/sbox.c` — AES S-box lookup table
- `src/io.c` — binary persistence for round tables in `output/`
- `main.c` — executable entry point
- `papers/main.md` — full theoretical background, algorithms, and experimental results
- `CMakeLists.txt` — build configuration

## Build

Requires a C compiler with **OpenMP** support.

```bash
cmake -S . -B build
cmake --build build -j
```

## Run

```bash
./build/differential_crypta
```

The program creates `output/` and writes per-round upper-bound matrices there. Computations use `double` precision (`ACCURACY_TYPE`).

## References

See [`papers/main.md`](papers/main.md) for:

- Formal definitions of differential probability, Markov ciphers, and difference templates
- Algorithm 1 and Algorithm 2 pseudocode
- Experimental results across S-box configurations and ShiftRows variants (Chapter 3)
