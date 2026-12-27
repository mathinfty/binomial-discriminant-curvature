# The smallest log-concavity gap of the reduced binomial discriminant

[Preprint](curvature.pdf) · [LaTeX](curvature.tex) · [Computational checks](CHECKS.md) · [Prior work and scope](LITERATURE.md)

This is an AI-assisted research preprint. The analytic proof has not undergone peer review or formal verification. It uses the [coefficient expansion](https://github.com/mathinfty/binomial-discriminant/tree/c79191b747511775dcb8e4ac553193c75d0ec406) and the [uniform minor theorem](https://github.com/mathinfty/binomial-discriminant-minors/tree/8f635a44edcddf79d7cfd4d9332a8cdb50dbbc5b).

## The question

For $N=\binom n2$ and $L=\binom n3$ let

$$
F_n(x,q)=\sum_{k=0}^n\binom nk q^{\binom k2}x^k,\qquad
P(q)=\frac{\operatorname{disc}_x F_n(x,q)}{n^n q^{2L}(1-q)^N}
    =\sum_{j=0}^L p_jq^j.
$$

[Sokal's Conjecture 2](https://semflajolet.math.cnrs.fr/wp-content/uploads/2022/03/Sokal-slides-IHP.pdf#page=34) asks for strict log-concavity. Here we ask how close the inequality comes to equality and where the minimum occurs. The results concern large $n$. The all-degree conjecture remains open in this work.

## Results

The smallest relative gap is

$$
\min_{1\le j<L}\left(1-\frac{p_{j-1}p_{j+1}}{p_j^2}\right)
  =\frac{1}{n^4}\left(82.212594672\ldots+
              \frac{290.48120263\ldots}{n}+O(n^{-2})\right).
$$

Every minimizing position is within $1/2+O(1/n)$ of

$$
\alpha_* n^3 + X_1(0)n^2 + (X_2(0)+X_1'(0))n + X_3(0)+X_2'(0),
$$

whose successive coefficients are approximately $0.075429674666$, $-0.027579959379$, $-0.465308300557$ and $12.405593286$. These decimals describe the constants. The error bound uses the exact constants defined in Sections 3 and 6. It allows two adjacent integers when the prediction is close to a half-integer. There is no explicit threshold in $n$.

* Set $H_n(u)=n^{-2}\log(P(e^{u/n})/P(1))$. The functions converge in $C^2$ on compact real intervals. The limiting second derivative $V$ has a unique nondegenerate global maximum at $u_*=5.108065386099\ldots$. The minimizing fraction is $\alpha_*=H'(u_*)=0.07542967466583\ldots$ and the leading gap constant is $1/V(u_*)$.
* For $j/n^3\to H'(u)$ the scaled relative gap tends to $1/V(u)$. At the closing of the circular support gap, $V(4+h)$ has singular term $-3\sqrt 3\,h^2\log|h|/(512\pi)$ with a twice continuously differentiable remainder.
* Extend the coefficients by zero and put $\Delta_r(j)=\det(p_{j+b-a})_{0\le a,b<r}$. Theorems 1.1 and 1.3 give the profile and a rounding rule for the normalized gap $(1-\Delta_r(j-1)\Delta_r(j+1)/\Delta_r(j)^2)/r$, uniformly for $1\le r\le cn$ with some absolute $c>0$. At $\rho=r/n$ the first correction to the scaled minimum changes to $290.48120263\ldots-1033.39842984\ldots\,\rho$. The coefficient of $n^2$ in the location changes to $-0.02757995937\ldots-0.68625429910\ldots\,\rho$.
* On compact intervals of $4<u<\infty$ there is a complete expansion, uniform for $1\le r\le Cn$ for any fixed $C$. Section 5 proves a uniform analytic bound for the logarithm of the determinant integral and controls its coefficients by connected Gaussian pairings. Section 6 determines the first terms also by a difference identity.

[CHECKS.md](CHECKS.md) explains how to reproduce the rational and ball-arithmetic bounds. Build the PDF with `tectonic curvature.tex`. The programs are local and require no other repositories. Verify the checkout with `sha256sum -c SHA256SUMS`.
