# Gauss quadrature: more points or more subintervals?

Midterm project, Scientific Computing (HUST) — Section 6.4 "Methods Based on Precision",
M. H. Holmes, *Introduction to Scientific Computing and Data Analysis* (Springer, 2016).

**Group:** Lương Quốc Khánh (20235754) · Nguyễn Bình An (20225591) · Đặng Kim Ngân (20225751) · Nguyễn Minh Quân (20235814)

## Question

With a fixed budget of 16 function evaluations, is it better to use one high-order Gauss rule
on the whole interval, or to subdivide the interval and use a low-order Gauss rule on each piece?

| Plan | Use of 16 evaluations | Error, ∫₀¹ e^{3x} dx | Error, ∫₀¹ \|x − 0.37\| dx |
|---|---|---|---|
| A | 16-point Gauss × 1 interval | 1.7e-14 | 5.1e-04 |
| B | 4-point Gauss × 4 intervals | 3.5e-10 | 6.4e-04 |
| C | 2-point Gauss × 8 intervals | 2.9e-05 | 2.5e-05 |
| — | midpoint on each side of 0.37 (2 evaluations) | — | 0 |

**Findings**

- Smooth integrand: more Gauss points wins by about 9 orders of magnitude.
- Interior kink: the advantage of high order disappears. All plans converge like N⁻²; averaged over
  2000 random kink locations they differ by only 1.25×. C wins at c = 0.37 by luck: 0.37 is
  close to 0.375 = 3/8, an edge of C's subintervals.
- Placing a breakpoint at the kink makes even the midpoint rule exact with 2 evaluations.

## Files

| File | Content |
|---|---|
| `gauss.py` | Golub–Welsch nodes/weights, Gauss on [a, b], composite Gauss, composite Simpson, precision check |
| `derive.py` | SymPy derivation of 1- and 2-point rules, error constants K (Theorem 6.5), 2n−1 barrier demo |
| `experiments.py` | All tables and figures; writes `results/` |
| `test_gauss.py` | Self-checks (vs NumPy `leggauss`, precision 2n−1, book value 6.3549, 0.37 demo) |
| `results/` | `results.txt` and figures 1–4 |

## Run

```bash
pip install -r requirements.txt
python3 test_gauss.py      # all tests passed
python3 derive.py
python3 experiments.py     # regenerates results/
```

Full report (Vietnamese): https://claude.ai/artifact/YNmVB1ZFB4hFc41Q4rqmGg
