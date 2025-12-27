# Option Pricing Engine

A modern C++ option pricing engine designed for high throughput and low latency. It implements multiple pricing models (Black-Scholes, Binomial CRR, Monte Carlo) using Data-Oriented Design and Parallel STL algorithms.

**Author:** Alex Djousse Tedongmene  
**Version:** 1.0

##  Key Features

### Multi-Model Pricing:
*   **Black-Scholes-Merton:** Analytical benchmark for European options.
*   **Binomial CRR:** Tree-based method supporting American exercise.
*   **Monte Carlo:** Stochastic simulation for path-dependent estimation.

### Greeks Calculation:
Finite difference engine for Delta, Gamma, Vega, Theta, and Rho.

### Yield Curve:
Linear interpolation with Structure of Arrays (SoA) layout.

### Configurable:
Runtime configuration via text file.

## Technical Optimizations
Based on principles from "C++ High Performance" (Sehr & Andrist):
*   **Concurrency:** Uses `std::execution::par_unseq` for SIMD-accelerated parallel Monte Carlo simulations.
*   **Data-Oriented Design:** Flattened vectors and SoA layouts to maximize cache locality and prefetching.
*   **Zero-Cost Abstractions:** Template-based dependency injection for the Greeks engine (no virtual overhead).
*   **Thread Safety:** Thread-local random number generators to eliminate lock contention.

## Build Instructions

### Prerequisites
*   C++ Compiler supporting C++17/C++20 (GCC 9+, Clang 10+, MSVC 2019+).
*   Intel TBB (Threading Building Blocks) is usually required for `<execution>` policies on GCC/Clang.

### Linux / macOS (GCC/Clang)
```bash
g++ -o3 -std=c++17 option_engine.cpp -o option_engine
```

### Windows (MSVC)
```powershell
cl /std:c++17 /O2 /EHsc option_engine.cpp
```

## Configuration
The engine reads from a text file (default: `config.txt`). Format is `Key = Value`.

### Example config.txt
```text
# Option Parameters
S = 110.0           # Spot Price
K = 100.0           # Strike Price
T = 1.0             # Time to Maturity (Years)
v = 0.2             # Volatility (20%)
type = Call         # Call or Put
exercise = European # European or American

# Model Settings
binomial_steps = 1000
mc_simulations = 1000000

# Yield Curve (time:rate pairs, comma separated)
yield_curve = 0.5:0.04, 1.0:0.05, 2.0:0.055, 5.0:0.06
```

## Usage
Run the executable passing the configuration file as an argument:

```bash
./option_engine config.txt
```

### Expected Output:
```text
Option Pricing Engine
----------------------------
S: 110, K: 100, T: 1, Vol: 0.2, Rate: 0.05
Type: Call, Exercise: European

[Black-Scholes] Price: 17.66295
  Delta: 0.79563 Gamma: 0.01289

[Binomial CRR]  Price: 17.66440 (Steps: 1000)
  [American Comparison] Price: 17.66440

[Monte Carlo]   Price: 17.65362 (Sims: 1000K)
  Time: 0.52663s
```
