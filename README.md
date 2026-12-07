# LDPC Decoder (SPA & MSA) in C++

A lightweight C/C++ implementation of a **Low-Density Parity-Check (LDPC)** encoder, BPSK/AWGN channel simulator, and iterative belief-propagation decoder supporting both **Sum-Product Algorithm (SPA)** and **Min-Sum Algorithm (MSA)**.

For full theoretical derivation and experimental analysis, please refer to the project report in [`docs/report.pdf`](docs/report.pdf).

---

## Project Structure

```text
ldpc-decoder-cpp/
├── src/
│   └── ldpc_decoder.cpp    # Main LDPC encoder, AWGN channel, SPA/MSA decoder, and BER/BLER simulator
├── docs/
│   └── report.pdf          # Final project report
├── Makefile                # Build configuration (g++ with -O2)
├── .gitignore              # Git ignore rules for C/C++ build artifacts
└── README.md
```

---

## Decoding Algorithms & Implementation Highlights

The simulator is configured for a systematic `(n = 1023, k = 781)` LDPC code (code rate $R = 781/1023 \approx 0.7634$, parity-check matrix $m = 1023$, check-node degree $\rho = 32$).

### Supported Algorithms
- **Sum-Product Algorithm (`SPA`, `algorithm = 0`)**:
  Computes exact check-to-variable messages in the LLR domain using $\tanh$ and $\operatorname{atanh}$ updates, with numerical clamping ($\pm 0.999999$) to prevent `atanh` singularity/overflow.
- **Min-Sum Algorithm (`MSA`, `algorithm = 1`)**:
  Replaces the transcendental $\tanh / \operatorname{atanh}$ check-node operations with sign-product and minimum-magnitude ($\min$) operations for lower computational complexity.

### Key Implementation Details
- **Sparse Adjacency List & $O(1)$ Reverse Indexing (`HMatrix`)**:
  Instead of allocating a dense $m \times n$ parity-check matrix, `HMatrix` stores sparse `check_conn` and `var_conn` adjacency lists along with precomputed reverse-index tables (`rev_c2v_idx`, `rev_v2c_idx`) for direct $O(1)$ message lookup between variable and check nodes.
- **Memory-Efficient Generator Storage (`GMatrix`)**:
  Systematic encoding (`encode_systematic`) only stores the $k \times (n - k)$ parity submatrix $P$ (`G->P`), skipping the $k \times k$ identity block $I_k$. Message arrays (`Lv2c`, `Lc2v`) are dynamically allocated according to exact node degrees and freed after each block/run.
- **Stability-Based Early Stopping**:
  During iterative decoding, hard-decision bits (`c_hat`) are monitored each iteration; decoding terminates early once the hard-decision vector remains unchanged for 2 consecutive iterations (`stable_count >= 2`).
- **Channel & Monte Carlo Simulation**:
  - Information bits are generated via a 6-stage LFSR (`gen_u_recursion`).
  - BPSK modulation (`0 -> +1.0`, `1 -> -1.0`) and AWGN noise generation using `ran1` + Box-Muller transform (`normal2`).
  - Automatically stops when `100` erroneous blocks are accumulated (or `num_blocks` is reached) and reports `BER`, `BLER`, and CPU runtime.

---

## Build & Run

### Prerequisites
- `g++` (GCC)
- `make` (optional, or compile directly with `g++`)

### Compile

Using `Makefile` (with `-O2` optimization):
```bash
make
```

Or compile directly with `g++`:
```bash
g++ -O2 -Wall -Wextra src/ldpc_decoder.cpp -o ldpc_decoder -lm
```

### Input Files Required
Place the following configuration and matrix files in the working directory before running:
1. `Sim.txt` — Simulation parameters (one value per line, `#` comments supported):
   ```text
   10000    # num_blocks: maximum number of blocks to simulate
   50       # max_iter: maximum decoding iterations
   3.0      # snr_db: Eb/N0 in dB
   -1       # seed: negative integer random seed
   0        # algorithm: 0 = SPA, 1 = MSA
   ```
2. `ldpc_G_1023.txt` — Generator matrix $G$ ($781 \times 1023$ binary matrix).
3. `ldpc_H_1023.txt` — Parity-check matrix $H$ (first $1023$ rows, each containing $32$ 1-based variable-node indices).

### Execute

```bash
./ldpc_decoder
# or
make run
```

To remove build artifacts:
```bash
make clean
```

---

## Simulation Results

> *Placeholder: Add your BER / BLER vs. $E_b/N_0$ performance plots and comparison tables below.*

### BER / BLER Performance Curves (SPA vs. MSA)

<!-- Replace with your actual plot image, e.g.: -->
<!-- ![BER and BLER Curves](docs/ber_bler_curve.png) -->

| $E_b/N_0$ (dB) | Algorithm | Max Iter | Total Blocks | BER | BLER | Runtime (s) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2.0 | SPA | 50 | - | - | - | - |
| 2.0 | MSA | 50 | - | - | - | - |
| 3.0 | SPA | 50 | - | - | - | - |
| 3.0 | MSA | 50 | - | - | - | - |
