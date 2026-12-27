# Reproducing the constants

Run from the checkout using Python 3.11 or later. Leave Python assertions enabled. The first two programs use only the standard library. Both numerical implementations use `python-flint` 0.9.0.

```sh
python3 -B certificate.py
python3 -B wick.py
python3 -m pip install python-flint==0.9.0
python3 -B corrections.py
python3 -B independent.py
```

The scripts print their enclosures and raise an exception on failure. In a clean environment use a virtual environment for the installation. On Windows replace `python3` by `py -3.11`.

## The primary checks

[certificate.py](certificate.py) checks Section 3 using integers and rational numbers. It applies the interval-to-half-line substitution in the proof and calculates the polynomial coefficients by exact interpolation. For the infinite series it checks the stated tails and the exponential enclosures using rational arithmetic. It bounds the finite sums with integer floor and ceiling. The enclosure of $u_*$ at the higher cutoff uses $K=240$. It gives

$$
\begin{aligned}
5.10806538609936862552874 &< u_* < 5.10806538609936862552875,\\
0.0754296746658326577841699 &\le H'(u_*) \le 0.0754296746658326577841701,\\
82.2125946720669191262893554 &\le 1/V(u_*) \le 82.2125946720669191262893555.
\end{aligned}
$$

[corrections.py](corrections.py) reruns this narrow enclosure and uses Arb real and complex balls. It evaluates the four angular averages on the 8192-point grid at 180 bits, using reflection for the second half. The candidate fixed points are checked by inclusion and contraction. Section 7 bounds the quadrature error and all required derivatives. The code adds a symmetric error of $10^{-32}$ to each Taylor coefficient before differentiation.

For the last step the entries in a list are coefficients in the local $u$ variable, themselves truncated power series in $1/n$. The bivariate calculation needs only the terms that contribute through degree three after multiplication by the powers of $s_0=\rho/n$ in (6.2). The derivative count at the end of Section 6 shows why the omitted part of the array cannot enter the requested coefficients. The program solves the stationary equation recursively and uses Newton interpolation in $\rho$.

## Cross-checks

[independent.py](independent.py) recomputes the enclosures by a second implementation. It uses the same certified interval for $u_*$ and the same continuous integral formulas. It uses a disjoint 2048-point grid shifted by a third of a step and a strip of width $0.08$ on each side, at 216 bits. For the wider strip the bound in Section 7 becomes $|w|<0.24$ and $0.037$ in the hyperbolic sine estimate becomes $0.097$. The script checks the corresponding inequalities.

This calculation obtains the local Taylor coefficients from the implicit equation, differentiates the Riccati identity, enumerates the Gaussian saddle terms, and inverts the mean function by Lagrange inversion. It solves stationarity in the coefficient coordinate. It checks the polynomials using symmetric differences at integer values of $\rho$. Both calculations enclose the coefficients displayed in Section 7 to within $10^{-7}$.

[wick.py](wick.py) enumerates connected pairings through the second correction in Section 5. The leading numbers for the single-trace cases of lengths $(4),(3,3),(6),(3,5),(4,4),(3,3,4),(3,3,3,3)$ are $2,12,5,45,36,432,5184$, respectively. It also checks the degree and parity restrictions for the double traces at those orders.

These checks support the numerical enclosures and low-order algebra. They do not certify all analytic arguments or turn the asymptotic rounding rule into a finite test.
