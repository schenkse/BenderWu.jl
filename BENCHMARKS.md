# BenderWu — Julia vs Mathematica benchmarks

Exact-rational timings of this package against the reference Mathematica
implementation `BenderWu.m` ([arXiv:1608.08256](https://arxiv.org/abs/1608.08256)),
computing ε_l for l = 0…N at fixed level ν. See
[benchmark/README.md](benchmark/README.md) for methodology and reproduction.

## Setup

| | |
|---|---|
| Julia      | 1.13.4 |
| Mathematica| 15.0.0 for Mac OS X ARM (64-bit) (May 19, 2026) |
| CPU        | Apple M1 Pro (10 threads) |
| OS         | Darwin / aarch64 |

## Validation

**60/60** cases match exactly.

## Potentials

| name | V(x) |
|---|---|
| quartic | x²/2 + x⁴ |
| mixed_parity | x²/2 + x³ + x⁴ |
| sextic | x²/2 + x⁶ |
| octic | x²/2 + x⁸ |

## Results

### Per-potential timings

![quartic](benchmark/plots/quartic.png)

![mixed_parity](benchmark/plots/mixed_parity.png)

![sextic](benchmark/plots/sextic.png)

![octic](benchmark/plots/octic.png)

### Speedup at ν = 0 (Mathematica / Julia median time)

![Speedup](benchmark/plots/speedup.png)

### Timing table

| potential | ν | N | Julia | Mathematica | speedup |
|---|---|---|---:|---:|---:|
| quartic | 0 | 10 | 0.045 ms | 5.22 ms | 115× |
| quartic | 0 | 20 | 0.225 ms | 17.37 ms | 77.3× |
| quartic | 0 | 30 | 0.700 ms | 35.54 ms | 50.8× |
| quartic | 0 | 40 | 1.60 ms | 61.67 ms | 38.6× |
| quartic | 0 | 50 | 3.17 ms | 105.0 ms | 33.1× |
| quartic | 1 | 10 | 0.046 ms | 5.08 ms | 110× |
| quartic | 1 | 20 | 0.239 ms | 16.81 ms | 70.2× |
| quartic | 1 | 30 | 0.744 ms | 35.34 ms | 47.5× |
| quartic | 1 | 40 | 1.76 ms | 62.10 ms | 35.3× |
| quartic | 1 | 50 | 3.24 ms | 106.4 ms | 32.9× |
| quartic | 5 | 10 | 0.063 ms | 6.03 ms | 96.1× |
| quartic | 5 | 20 | 0.305 ms | 20.31 ms | 66.5× |
| quartic | 5 | 30 | 0.905 ms | 41.97 ms | 46.4× |
| quartic | 5 | 40 | 1.96 ms | 76.36 ms | 39.0× |
| quartic | 5 | 50 | 3.83 ms | 127.7 ms | 33.3× |
| mixed_parity | 0 | 10 | 0.141 ms | 7.35 ms | 52.1× |
| mixed_parity | 0 | 20 | 0.879 ms | 28.34 ms | 32.3× |
| mixed_parity | 0 | 30 | 2.96 ms | 70.71 ms | 23.9× |
| mixed_parity | 0 | 40 | 6.92 ms | 135.0 ms | 19.5× |
| mixed_parity | 0 | 50 | 14.28 ms | 231.5 ms | 16.2× |
| mixed_parity | 1 | 10 | 0.150 ms | 7.92 ms | 52.7× |
| mixed_parity | 1 | 20 | 0.914 ms | 31.02 ms | 33.9× |
| mixed_parity | 1 | 30 | 3.05 ms | 73.17 ms | 24.0× |
| mixed_parity | 1 | 40 | 7.19 ms | 132.6 ms | 18.4× |
| mixed_parity | 1 | 50 | 14.94 ms | 224.9 ms | 15.0× |
| mixed_parity | 5 | 10 | 0.198 ms | 9.58 ms | 48.5× |
| mixed_parity | 5 | 20 | 1.15 ms | 34.49 ms | 30.0× |
| mixed_parity | 5 | 30 | 3.62 ms | 86.68 ms | 24.0× |
| mixed_parity | 5 | 40 | 8.44 ms | 161.4 ms | 19.1× |
| mixed_parity | 5 | 50 | 17.21 ms | 261.0 ms | 15.2× |
| sextic | 0 | 10 | 0.012 ms | 5.00 ms | 403× |
| sextic | 0 | 20 | 0.064 ms | 16.99 ms | 267× |
| sextic | 0 | 30 | 0.150 ms | 34.94 ms | 232× |
| sextic | 0 | 40 | 0.381 ms | 60.49 ms | 159× |
| sextic | 0 | 50 | 0.637 ms | 97.00 ms | 152× |
| sextic | 1 | 10 | 0.012 ms | 5.24 ms | 435× |
| sextic | 1 | 20 | 0.063 ms | 17.92 ms | 283× |
| sextic | 1 | 30 | 0.138 ms | 37.58 ms | 271× |
| sextic | 1 | 40 | 0.371 ms | 62.35 ms | 168× |
| sextic | 1 | 50 | 0.646 ms | 96.53 ms | 149× |
| sextic | 5 | 10 | 0.021 ms | 6.03 ms | 290× |
| sextic | 5 | 20 | 0.090 ms | 20.34 ms | 227× |
| sextic | 5 | 30 | 0.191 ms | 42.46 ms | 222× |
| sextic | 5 | 40 | 0.459 ms | 73.21 ms | 159× |
| sextic | 5 | 50 | 0.721 ms | 112.9 ms | 157× |
| octic | 0 | 10 | 0.0067 ms | 5.11 ms | 759× |
| octic | 0 | 20 | 0.032 ms | 17.46 ms | 546× |
| octic | 0 | 30 | 0.090 ms | 36.04 ms | 398× |
| octic | 0 | 40 | 0.134 ms | 62.18 ms | 465× |
| octic | 0 | 50 | 0.307 ms | 97.43 ms | 318× |
| octic | 1 | 10 | 0.0066 ms | 5.30 ms | 805× |
| octic | 1 | 20 | 0.031 ms | 18.01 ms | 582× |
| octic | 1 | 30 | 0.093 ms | 37.15 ms | 397× |
| octic | 1 | 40 | 0.145 ms | 65.17 ms | 451× |
| octic | 1 | 50 | 0.315 ms | 104.5 ms | 332× |
| octic | 5 | 10 | 0.011 ms | 6.38 ms | 584× |
| octic | 5 | 20 | 0.047 ms | 21.48 ms | 457× |
| octic | 5 | 30 | 0.132 ms | 44.92 ms | 341× |
| octic | 5 | 40 | 0.180 ms | 75.74 ms | 421× |
| octic | 5 | 50 | 0.357 ms | 116.7 ms | 327× |
