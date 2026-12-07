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
├── assets/
│   ├── ber_spa_vs_msa.png       # BER comparison curve (SPA vs. MSA, max_iter=100)
│   ├── bler_spa_vs_msa.png      # BLER comparison curve (SPA vs. MSA, max_iter=100)
│   ├── runtime_spa_vs_msa.png   # Runtime comparison curve (SPA vs. MSA, max_iter=100)
│   ├── ber_spa_iterations.png   # SPA BER under different max_iter (50/25/10/1)
│   └── ber_msa_iterations.png   # MSA BER under different max_iter (50/25/10/1)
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

All simulations below were conducted over an AWGN channel with BPSK modulation, random seed `-2024`, maximum iterations `max_iter = 100`, and a stopping criterion of `100` erroneous blocks per SNR point. Full 0.1 dB-step tables are documented in [`docs/report.pdf`](docs/report.pdf).

### BER & BLER Performance Curves (SPA vs. MSA, `max_iter = 100`)

![BER Comparison: SPA vs MSA](assets/ber_spa_vs_msa.png)

![BLER Comparison: SPA vs MSA](assets/bler_spa_vs_msa.png)

### Key Simulation Data (`max_iter = 100`, Stop @ 100 Error Blocks)

| $E_b/N_0$ (dB) | Algorithm | Max Iter | Decoded Blocks | BER | BLER | Runtime (s) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.0 | SPA | 100 | 100 | 8.213E-02 | 1.000E+00 | 19.431 |
| 1.0 | MSA | 100 | 100 | 1.283E-01 | 1.000E+00 | 104.599 |
| 1.5 | SPA | 100 | 100 | 6.992E-02 | 1.000E+00 | 21.867 |
| 1.5 | MSA | 100 | 100 | 1.240E-01 | 1.000E+00 | 105.090 |
| 2.0 | SPA | 100 | 114 | 5.114E-02 | 8.772E-01 | 39.799 |
| 2.0 | MSA | 100 | 100 | 1.125E-01 | 1.000E+00 | 118.950 |
| 2.5 | SPA | 100 | 363 | 1.466E-02 | 2.755E-01 | 180.051 |
| 2.5 | MSA | 100 | 100 | 1.065E-01 | 1.000E+00 | 100.124 |
| 2.8 | SPA | 100 | 1,703 | 3.238E-03 | 5.872E-02 | 636.518 |
| 3.0 | SPA | 100 | 5,273 | 9.760E-04 | 1.896E-02 | 1,556.960 |
| 3.0 | MSA | 100 | 109 | 8.969E-02 | 9.174E-01 | 104.523 |
| 3.2 | SPA | 100 | 16,990 | 3.056E-04 | 5.886E-03 | 3,675.766 |
| 3.4 | SPA | 100 | 54,849 | 9.279E-05 | 1.823E-03 | 11,914.683 |
| 3.4 | MSA | 100 | 184 | 5.402E-02 | 5.435E-01 | 158.439 |
| 3.8 | MSA | 100 | 977 | 9.613E-03 | 1.024E-01 | 279.591 |
| 4.0 | MSA | 100 | 2,902 | 3.430E-03 | 3.446E-02 | 564.379 |
| 4.2 | MSA | 100 | 11,051 | 8.351E-04 | 9.049E-03 | 1,875.346 |
| 4.4 | MSA | 100 | 69,821 | 1.360E-04 | 1.430E-03 | 11,649.830 |

### Runtime & Iteration Convergence Analysis

![Runtime Comparison: SPA vs MSA](assets/runtime_spa_vs_msa.png)

![SPA BER vs Iteration Count](assets/ber_spa_iterations.png)

![MSA BER vs Iteration Count](assets/ber_msa_iterations.png)

#### Summary of Findings
- **Coding Gain**: SPA enters the waterfall region around $2.5\text{ dB}$ and reaches $\text{BER} = 9.279 \times 10^{-5}$ at $3.4\text{ dB}$, outperforming MSA (waterfall around $3.2\text{ dB}$, $\text{BER} = 1.360 \times 10^{-4}$ at $4.4\text{ dB}$) by roughly **$1.0\text{ dB}$**.
- **Computational Trade-off**: Because SPA uses exact $\tanh / \operatorname{atanh}$ check-node updates and reaches much lower error rates earlier, total simulation time grows rapidly above $3.0\text{ dB}$ as more blocks must be decoded to hit 100 error blocks. MSA keeps lower per-iteration complexity and stays within a few hundred seconds up to $4.0\text{ dB}$.
- **Iteration Sensitivity**: SPA improves significantly from `1` to `10` iterations and nearly converges by `25`–`50` iterations, whereas MSA shows slower convergence across iterations.
