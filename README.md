# Weighted Max-Cut Blitz — Zero-Import 2-Core & Pair-Marginalized 14-Bit SWAR Solver

[![make.fun bounty](https://make.fun/badge/u-quick-finch-20-6571-weighted-max-cut-blitz-fastest-71dc22eb.svg)](https://make.fun/bounty/u-quick-finch-20-6571-weighted-max-cut-blitz-fastest-71dc22eb)
[![Rank](https://make.fun/badge/u-quick-finch-20-6571-weighted-max-cut-blitz-fastest-71dc22eb/Past-Tang/algo-weighted-max-cut-v2/rank.svg)](https://make.fun/bounty/u-quick-finch-20-6571-weighted-max-cut-blitz-fastest-71dc22eb)
[![Reward](https://make.fun/badge/u-quick-finch-20-6571-weighted-max-cut-blitz-fastest-71dc22eb/Past-Tang/algo-weighted-max-cut-v2/reward.svg)](https://make.fun/bounty/u-quick-finch-20-6571-weighted-max-cut-blitz-fastest-71dc22eb)

High-speed exact Python 3.13 solver for [Weighted Max-Cut Blitz: Fastest Exact Solver](https://make.fun/bounty/u-quick-finch-20-6571-weighted-max-cut-blitz-fastest-71dc22eb) (`2 <= N <= 16`, `1 <= M <= N(N-1)/2`, integer weights `1 <= w <= 100`, `1 <= T <= 32`).

## Key Optimizations

1. **Zero `.py` Standard-Library Imports & Zero Finalization Overhead**:
   - Uses only built-in C modules (`gc` and `posix`/`nt`) for raw file-descriptor `fstat` + `read` + `write`, avoiding all cold `.py` module compilation on read-only container filesystems.
   - Disables cyclic garbage collection (`gc.disable()`) and exits directly via `_exit(0)` after flushing the output descriptor.
2. **Iterative Degree-1 Leaf Peeling & 2-Core Cycle Fast-Paths**:
   - Collapses trees, stars, forests, and pendant subtrees in `O(N)` bitmask operations before component decomposition.
   - Detects bipartite 2-core components and simple even/odd cycles (`|E| = |V|` with minimum degree `>= 2`) in closed form.
3. **Independent-Set + 2-Vertex Clique Marginalization in 14-Bit BigInt SWAR (`m <= 13`)**:
   - Bounds every SWAR state vector to at most `2^13 = 8,192` lanes (even on complete `K_16` graphs) by marginalizing either an independent set of size `s >= 2` or a 2-vertex pair `{u, v}` with edge weight `e = w(u, v)` directly in branchless 14-bit lanes (`max_cut <= 6400 < 8192`).

## License

MIT — see [LICENSE](LICENSE).
