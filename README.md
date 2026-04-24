# differential cryptanalysis

## Project Structure

- `include/cryptanalysis.h`: public declarations and shared types
- `src/cryptanalysis.c`: core math and upper-bound routines
- `src/sbox.c`: AES S-box lookup table
- `src/io.c`: binary persistence for round tables in `output/`
- `main.c`: executable entry point
- `CMakeLists.txt`: build configuration

## Build

```bash
cmake -S . -B build
cmake --build build -j
```

## Run

```bash
./build/differential_crypta
```

The program writes intermediate round data to the `output/` directory.
