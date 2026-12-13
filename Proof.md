# Global bounds for the stipulated pipe-slope calibration

## Result and scope

For prior `mn2023_superpipe`, case-D weight $w=0.01$, prior penalty
$u_0=0.565193344532$ and Reynolds penalty $v=0$, let $J_0$ denote the
exact holdout MSE. Define the following **rational** thresholds:

```text
B = 0.00315931872141222642855624211806822555
U = 0.00315931872141222642855624211821206993
```

The accompanying integer certificate proves that every allowed continuous
fit and every direct reference has $J>B$, the candidate has $J_0<U$,
and every other admissible decimal parameter tuple has $J>U$.
Thus the exact decimal-grid optimum is unique and

$$
0\le J_0-\inf J\le U-B=1.4384438\times10^{-31}.
$$

Both thresholds lie strictly between the reported binary64 objective and
its immediate predecessor. No smaller outward-rounded objective is possible.
This does not imply uniqueness after rounding.

## From frozen profiles to a polynomial

Read the header Reynolds numbers $1972.0,3027.3,6007.9,12054.6$ for
D, E, F, G respectively. With $Y_j=(10/9)^j/10$, $0\le j\le6$, interpolate
the tabulated velocity linearly at these coordinates after dividing wall
distance by the header Reynolds number. The six successive differences
are $d_j$. Define $L=\log(10/9)$, $h=1/90$, $q=3000/\mathrm{Re}_\tau$,
$z_j=(Y_{j+1}-Y_j)/h=(10/9)^j$ and $x_j=(1,z_j,q,qz_j)$. All tabulated
inputs and derived quantities except $L$ are rational. File digests fix
the four profiles and the registry of eight references, five usable as priors.

Let $G_g=\sum_j x_jx_j^T/6$ and $r_g=\sum_j x_jd_j/6$ for each calibration
case. Replace $w\in[0.01,100]$ by

$$
t=\frac{100w-1}{99(1+w)}\in[0,1],\qquad
\alpha=\frac{w}{1+w}=\frac{1+99t}{101}.
$$

This is increasing and onto. For prior $a=(L/\kappa,hS_0,0,0)^T$ and
$\Lambda=\mathrm{diag}(u,u,v,v)$, the normal equations are

$$
M\theta=b,\quad M=\alpha G_D+(1-\alpha)G_E+\Lambda,\qquad
b=\alpha r_D+(1-\alpha)r_E+\Lambda a.
$$

Both group weights are positive. A vector orthogonal to all design rows
must give an affine function of $z_j$ vanishing at distinct bin widths for
each of two distinct $q$'s. Both affine coefficients then vanish at both
$q$'s, forcing the vector to be zero. Thus $M$ is positive definite even
at zero penalties. Put $D=\det M$ and let $N_i$ be the determinants with
column $i$ replaced by $b$. Then $\theta=N/D$.

On the twelve F/G observations the sign of $J-c$ equals that of

$$
P_c=\sum_{g,j}(x_{g,j}^TN-d_{g,j}D)^2-12cL^2D^2.
$$

Each determinant has degree at most four in $t$, at most two in either
penalty (each occupies only two rows), and at most one in $L$ (one
replacement column). Thus $P_c$ has degree at most $(8,4,4,2)$ in
$(t,u,v,L)$. `verify_optimality.py` builds these polynomials by cofactor
expansion. It clears common denominators of the determinants, then of the
holdout observations and finally of $c$, preserving the sign. Direct
references use the same expression with $D=1$, $N=a$.

## Exact lower polynomials and Bernstein conversion

With $s=1/19$ set

$$
L_- = 2\sum_{j=0}^{22}\frac{s^{2j+1}}{2j+1},\quad
L_+=L_-+\frac{2s^{47}}{47(1-s^2)}.
$$

The positive atanh series gives $L_-\le L\le L_+$. In each monomial
of $P_c$, replace $L$ by $L_-$ for a positive coefficient and $L_+$ for
a negative one. Since $t,u,v$ are nonnegative, this gives a pointwise
lower polynomial. For the candidate upper bound do the same to $-P_U$.
All subsequent sign tests use integers, up to common positive scales.

On an interval $[a,b]$, substitute $x=a+(b-a)y$. The Bernstein coefficient
of degree $n$ and index $i$ for $x^k$ is

$$
\sum_{j=0}^{\min(i,k)}\binom{k}{j}a^{k-j}(b-a)^j
\frac{\binom{i}{j}}{\binom{n}{j}}.
$$

This follows by expanding powers of $y$ in the Bernstein basis. The code
multiplies the matrix by the common endpoint denominator to power $n$
and the least common multiple of the binomial denominators. It applies
one matrix per coordinate, including zero-width intervals for fixed
parameters. There are $9\cdot5\cdot5=225$ coefficients. The basis is
nonnegative and sums to one, so strict positivity of all coefficients
proves strict positivity on the **closed** box. Inconclusive boxes are
bisected along an interior index of the smallest coefficient, favoring
the largest sum of neighboring coefficients. Both children must pass;
the choice of split does not enter the validity argument.

## Domain cover

For `yao2023`, `mn2023_yao`, `luchini2024` and `zanoun2025` the full box
$[0,1]\times[0,1000]^2$ is tested against $U$. The four resulting leaf
counts are 1, 1, 1 and 107. All eight direct indicators also have higher
error than the candidate: each satisfies $J>U$.

For `mn2023_superpipe`, write $s_0=0.565193344532119954162$.
The continuous proof at $B$ covers all $t$ with the five adjacent $u$
intervals cut at $0,1/50,s_0-10^{-18},s_0+10^{-18},5,1000$ and the two
$v$ intervals cut at $0,1/10,1000$. All ten boxes pass. The split point
need not be an exact stationary point.

For the decimal proof put $\delta=10^{-12}$. Every alternative allowed
tuple for that prior belongs to at least one of the following sets:

1. $u\le u_0-\delta$ or $u\ge u_0+\delta$. Split the two intervals at
   $1/50$ and $5$, respectively, and use the two $v$ bands above (8 boxes).
2. $u=u_0$, $t\ge t(0.01+\delta)$ with either $v$ band (2 boxes).
3. $u=u_0$, $t=0$, $v\in[\delta,1000]$ (1 box).

These eleven boxes all pass at $U$. The remaining point satisfies the
opposite strict inequality using the sign-reversed polynomial. The proof
even includes settings that might fail the physical positivity filter,
so discarding those cannot weaken the lower bound.

## Admissibility and interpretation

The official checker verifies $\theta_0/L>0$ and positivity of

$$
\widehat\Xi=\frac{\theta_0+q\theta_2}{L}
            +Y\frac{\theta_1+q\theta_3}{h}
$$

at the four corners of $[Y_0,Y_6]\times[0,3000/1972]$. Bilinear interpolation
extends positivity throughout the rectangle. The fitted coefficients of
$1,Y,q,qY$ are approximately $(2.31055638,2.51244894,0.41628063,-1.16271358)$.
The outward MSE bounds on F and G are 0.004147449769747044 and
0.002171187673077409. D/E alone determine the regression coefficients,
but F/G were used to select the hyperparameters and certify their optimum.
This is an optimization result on the frozen benchmark, not a blind test
or a determination of a universal asymptotic constant.

**Context:** S. Pirozzoli, J. Fluid Mech. 989, A5 (2024), DOI:
10.1017/jfm.2024.467; P. A. Monkewitz and H. M. Nagib, J. Fluid Mech.
967, A15 (2023), DOI: 10.1017/jfm.2023.448. The benchmark files supply
the actual observations, reference coefficients and permitted domains.
