# Prior work and scope

27 December 2026, UTC

## The conjecture and the new question

[Alan Sokal's 2014 presentation, printed slide 33](https://semflajolet.math.cnrs.fr/wp-content/uploads/2022/03/Sokal-slides-IHP.pdf#page=34) asks for strict log-concavity of the coefficients of $J_n$. [His 2015 lecture](https://www.qmul.ac.uk/maths/media/maths/research/sokal.pdf#page=35) reports checks through $n=44$. The polynomial here is $J_n/n^n$, which gives the same relative gaps.

The [positivity paper](https://github.com/mathinfty/binomial-discriminant/tree/c79191b747511775dcb8e4ac553193c75d0ec406) proves Conjecture 1. The [minor paper](https://github.com/mathinfty/binomial-discriminant-minors/tree/8f635a44edcddf79d7cfd4d9332a8cdb50dbbc5b) proves the sufficiently large degree case of Conjecture 2, including estimates uniform in the index. This paper uses those results to locate and quantify the smallest gap, including the corrections for growing orders. The all-degree statement and the Hankel questions across different degrees are unresolved here.

## Related work

* The [unitary Hermite zero distribution and Curie–Weiss correspondence](https://doi.org/10.5802/ahl.227) and the [multiplicative Hermite and Laguerre zero distributions](https://arxiv.org/abs/2511.01456v2) are due to Kabluchko. We use the limiting measures in both signs of the tilt. The support transition at parameter 4 is known. The profile derived here involves the second derivative of a logarithmic discriminant.
* [Li, Hu and Wang](https://arxiv.org/abs/2612.00653) analyze the unitary Hermite polynomials by saddle points, including the closing of the gap. Section 4 uses an exact splitting for the two saddles to sample the derivatives at all the roots. It gives an expansion of the discriminant with analytic control in a complex neighborhood above the transition.
* [Katkova](https://arxiv.org/abs/math/0505174) uses the consecutive Toeplitz determinant integral. [Guionnet and Shlyakhtenko](https://arxiv.org/abs/1204.2182) give the one-variable free transport equation. We use the analytic contour estimates of Section 11 of the minor paper, with an auxiliary complex parameter and a growing truncation.
* The organization of matrix integral expansions by Gaussian pairings, connected maps and genus is classical. See [Ercolani and McLaughlin](https://arxiv.org/abs/math-ph/0211022) and [Guionnet and Maurel-Segala](https://arxiv.org/abs/math/0601040). Section 5 includes the degree calculation for the two-trace terms of the sine factors. Section 6 also extracts the coefficients needed for the minimizing grid point from the Desnanot–Jacobi identity.

## Search limits

The search included indexed articles, arXiv titles and full text, conference slides, public mathematical archives and independent AI-assisted literature checks. Queries combined `reduced binomial discriminant`, `J_n`, `hyperfactorial`, `strict log-concavity`, `unitary Hermite`, `multiplicative heat flow`, `logarithmic energy`, `Curie-Weiss`, `variance`, `Toeplitz minors`, `genus expansion` and the first digits of the constants.

No earlier source was located giving the sharp constant, the singularity of the coefficient profile, or the growing-order position polynomials for this family. This is a statement about the scope of the search. Work expressed in other terminology, unpublished drafts, inaccessible texts and postings outside the searched indexes may have been missed.
