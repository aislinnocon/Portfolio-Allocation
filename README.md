**Overview:** This project models a portfolio transition strategy during an index reconstitution event. The goal is to optimally shift allocations 
from the current index (M, N, O, P) to the future index (P, R, S) over a 4-week period while balancing:
- Tracking error minimization
- Excess return generation (≥ 2 bps/week)

**Methodology:**
1. Data Collection - Pulled REIT price data using quantmod (Yahoo Finance) and computed weekly adjusted returns (Dec 2023 – Dec 2025)
    - Expected returns (μ)
    - Covariance matrix (Σ)
2. Benchmark Construction - Built market-cap weighted benchmarks, and created a blended benchmark path over 5 time points (t = 4 → 0 weeks)
     - Current index (M, N, O, P)
     - Future index (P, R, S)
3. Optimization Model - At each time step, solved:
  a. Objective: Minimize tracking error relative to blended benchmark
  b. Constraints: Fully invested:
    - ∑w = 1
    - Long-only: w ≥ 0
    - Minimum excess return ≥ 0.0002 (weekly)
    - Implemented using CVXR (convex optimization)
4. Strategy - Gradual transition from current → future benchmark & adjusted allocations weekly to reflect increasing weight on future index
5. Evaluation/ Expected Metrics:
  a. Tracking error vs current & future benchmarks
  b. Expected excess return
  c. Realized Performance: Evaluated using daily returns (Dec 2025 – Jan 2026)
  d. Compared: Smooth transition benchmark & instantaneous jump benchmark

**Conclusion:** Demonstrated that a gradual portfolio transition during index reconstitution can significantly reduce tracking error compared 
to abrupt rebalancing strategies. By formulating the problem as a constrained optimization and solving it using convex methods, the framework 
effectively balances risk, measured through tracking error, with the goal of generating consistent excess return. The results highlight how 
optimal portfolio weights evolve dynamically in response to changes in benchmark composition and the underlying covariance structure of asset 
returns. Overall, this approach provides a structured and efficient method for managing reconstitution risk while maintaining performance 
relative to a shifting benchmark.

**Skills Used**
- R (quantmod, PerformanceAnalytics, CVXR)
- Portfolio optimization & financial modeling
- Time series analysis
- Create report on findings
