# The second digit of the twelve-block count

**AI-assisted proof draft, for review.** This is a deduction from the
coordinate change and estimates in [Paper II](paper/Cycle-Count-Supercongruences.tex),
not an independent proof of those inputs. It concerns the four distinct
variable words in the twelve-block construction, **not** the unrestricted
count with exactly one cancelled five. No priority claim.

For $a=2d$, $d,b\ge1$, $d+b$ even, use the count $H_r$ of Paper II, (1).
Write $\Delta X_r=X_{r+1}-X_r$ and

$$
\eta_r=(H_{r+2}-6H_{r+1}+5H_r)/5^{2r+2}.
$$

**Claim.** For every such seed, $\eta_r\equiv\eta_2\pmod{25}$ for $r\ge2$.
The formula below needs only data through level three. In particular, for
$(a,b)=(2,1)$,

$$
\eta_1\equiv0,\qquad \eta_r\equiv20\pmod{25}\quad(r\ge2).
$$

Thus the original difference has valuation **exactly** $2r+3$ for this
seed from level two on. The starting level cannot be lowered.

## 1. What the cyclic permutation buys

Work at five, $n=5^r$, $x=5n$. Use Paper II's (5) at $c=\lambda=1$,
with $D=D_*$, $\theta J=D$, $K=C/(2i)$, and $R_n=\operatorname{Res}_1 f^n\,d\log Z$.
We use its bounds on $D,J$ and the expansion of $W_r$ on page 8.
All four fourth roots are in $\mathbb Z_5$, fixed by fifth powers
and distinct after reduction.

Write $\Lambda g$ for the average over $Z\mapsto\zeta Z$, $\zeta^5=1$,
with output variable $W=Z^5$. Despite division by five this is integral:
clear a denominator in $W$ and select exponents divisible by five.
For forms apply it to the multiplier of $d\log Z$ and append $d\log W$.
If the input has poles only at zero, infinity and fourth roots, its
residue at 1 equals the output residue at 1: pulling back multiplies
this differential by five and only the identity substitution has a
pole there. All congruences below use denominators with these separated
poles in the **output** variable. We do not take a residue modulo five
at one of several coalescing fifth roots.

Set (the subscript in $A_n$ is the *scale* $n$, not the level $r$)

$$
A_n=\frac{f(Z)^{5n}/f(W)^n-1}{x}.
$$

Paper II's norm identity gives $\prod_{\zeta^5=1}(1+x A_n(\zeta Z))=1$.
The cyclic action puts nonempty proper subsets of the five indices
in orbits of length five. The summands on an orbit need not coincide,
so its size alone does not prove divisibility. For the elementary
symmetric coefficients $e_j$ of $A_n(\zeta Z)$, apply Newton's
identities to the power sums $5\Lambda(A_n^k)$, dividing only by
$1,2,3,4$. This proves $5\mid e_j$ for $1\le j<5$ in the integral
rational function ring. The last coefficient $e_5$ is integral by
clearing the common denominator and using invariance under the five
substitutions (its numerator is a polynomial in $W$ with integral
coefficients fixed by Galois).

Use $2e_2=25(\Lambda A_n)^2-5\Lambda(A_n^2)$ in the norm identity.
First $\Lambda A_n$ is divisible by $x$, then

$$
\Lambda A_n\equiv (x/2)\Lambda(A_n^2)\pmod{5x}.
$$
Indeed $x^2e_3/5,x^3e_4/5,x^4e_5/5$ vanish at this precision.
The binomial expansion gives $A_n\equiv A_1\bmod5$ (for $j\ge2$,
$5^{j-1}\binom{n-1}{j-1}/j$ vanishes modulo five). Taking the
residue **after** the projection gives

$$
R_{5n}-R_n\equiv
\tfrac{x^2}{2}\operatorname{Res}_1 f^n\Lambda(A_1^2)\,d\log Z
\pmod{5x^2}. \tag{A}
$$

Here and below the output variable is renamed $Z$. Averaging arbitrary
permutations of word positions would not yield this identity.

## 2. Stabilization of the coefficient digit

Keep the quadratic exponential term in (5). Integration by parts in
the linear term gives

$$
V_r=K\left(R_n+n^2\operatorname{Res}_1 f^n\Omega\right)
       +O(5^{2r+3}),\qquad
\Omega=-J\,d\log f+\tfrac12D^2\,d\log Z .
$$
Indeed $D,J$ are multiples of five and orders $m\ge3$ cost at least
$m(r+1)-v_5(m!)\ge2r+3$. At the next level the entire correction
has valuation at least $2r+3$. Thus for $t_r=\Delta V_r/5^{2r+1}$,

$$
t_r\equiv K\operatorname{Res}_1 f^n
\left(\tfrac52\Lambda(A_1^2)\,d\log Z-\Omega/5\right)
\pmod{25}. \tag{B}
$$

We check why the right hand side is constant for $r\ge1$.

* A simple logarithmic form $\omega=d\log(Z-\alpha)$, with $\alpha=0$
  or a fourth root, is fixed by $\Lambda$ (expand $Z/(Z-\alpha)$).
  Hence the residues of $f^{5^r}\omega$ are constant modulo 25 for
  $r\ge1$: apply $\Lambda$ to the whole form at level $r+1$ and use
  $f^{5n}=f(W)^n(1+xA_n)$ with $25\mid x$. The same argument works
  modulo five starting at $r=0$.
* Modulo five, the projection of a differential with pole orders at
  most five at these points has only simple poles. To see this, write it
  as a sum of logarithmic terms and exact differentials by partial fractions.
  Terms of pole order 2 through 5 integrate by division by 1 through 4,
  as does a polynomial part of degree at most three. Projection kills
  exact differentials modulo five by $\Lambda(dg)=5\,d(\Lambda g)$
  for integral lifts. Thus a term with such poles multiplied by five
  contributes a constant modulo 25 for $r\ge1$, by projecting once
  and using the preceding bullet.
* Modulo five, $\Omega/5$ has only simple poles by the first-degree
  formula for $J$ on page 5. Subtract an integral lift of this simple
  part using logarithmic forms. The remaining multiple of five, divided
  by five and reduced, has pole orders at most five. In detail, the
  degree-$j$ bound for $J$ is $j-(j-1)/4-\lfloor\log_5(2j)\rfloor$.
  Degrees $j\ge4$ vanish modulo 125 (check $4$ separately and use
  $\lfloor\log_5(2j)\rfloor\le j/4$ for $j\ge5$).
  Degree three can survive only at frequencies divisible by five,
  hence only at $\pm5$ within $[-6,6]$, since before the primitive
  the coefficients at degree three are integral. Degrees one and two
  have absolute frequency at most four. Now $d\log f$ is regular at
  zero and infinity, and $D/5$ modulo five has support in $[-1,1]$.
  These facts give the asserted bound, including the quadratic term.
* Finally $A_1$ (scale one, not the polynomial coefficient used below)
  modulo five has poles of order at most five at the
  fourth roots, none at zero or infinity. Indeed factor $f$ as a
  Teichmueller constant times powers of $1-Z/\alpha$ as on page 6.
  For a factor the quotient is
  $(1-Z/\alpha)^5/(1-W/\alpha)=1+5P_\alpha(Z)/(1-W/\alpha)$,
  with $P_\alpha$ integral of degree at most four. Linearizing the
  product after division by five works also for negative exponents.
  In the square the denominator divides $\prod_\alpha(1-W/\alpha)^2$.
  Projection leaves at most double poles at the fourth roots, and
  boundedness at zero and infinity persists. Thus
  $\Lambda(A_1^2)d\log Z$ meets the second bullet's bound.

In particular, writing the form in parentheses in (B) as
$\omega_0+5\omega_1$ modulo 25, the simple part $\omega_0$ is handled
directly. For $\omega_1$ we need only reduction modulo five:
$\operatorname{Res}_1 f^{5^r}\omega_1\equiv
\operatorname{Res}_1 f^{5^{r-1}}\Lambda\omega_1\bmod5$ for $r\ge1$,
where the projected form is simple. This explains the single lost
initial level.

This proves $t_r\equiv t_1\pmod{25}$ for $r\ge1$ without assuming
any period for the second digit.

## 3. From the coefficients to the count

Write $B_r=\binom{(a+b)n}{bn}$, $Q_r=(a+b)W_r$.
The expansion on page 8 gives $Q_r=\alpha'+\beta'n+O(5^{2r+1})$,
with $5\mid\beta'$. Consequently
$w_r=\Delta Q_r/x\equiv w_2\bmod25$ for $r\ge2$
(the error after division is $O(5^r)$).
Also $B_r,V_r,Q_r$ are constant modulo 25 from level one on by
the binomial estimate on page 9 and (2), (8).

As in Theorem 3 expand the counting polynomial
$R(B,B-V/4-zQ/4,V)=A+zL+z^2M+\cdots$
and evaluate at $z=x$. Define $a_0=A_V/5$, $\ell=L_Q$.
Straight expansion gives

$$
\begin{aligned}
a_0&= B^2 V+3BV^2/2+3BV+41V^3/16+15V^2/2+15V,\\
\ell&=-4B^3+16B^2-5BV^2/4-20B-5V^3/8-15V^2/4,\\
M&=Q^2(3B^2/2-7B/2+5V^2/32+5/2).
\end{aligned}
$$

For $r\ge2$ evaluate these polynomials at the level-one triple.
We have $\Delta A_r/x^2\equiv a_0 t_1$ and
$\Delta L_r/x\equiv\ell w_2\bmod25$: $\Delta B_r$ is divisible
by $x^3$, $\Delta V_r=x^2t_r/5$, and $L$ is linear in $Q$.
After division the discarded quadratic $V$ error in $A$ costs at
least $2r$ digits and the linear $V$ error in $L$ costs at least $r$.

Apply $F_{r+2}-6F_{r+1}+5F_r$ to $20H_r$ and divide by $5x^2$.
The constant term contributes $(5-1)a_0t_1$; the linear term
$(5\Delta L_{r+1}-\Delta L_r)/x$ contributes $-\ell w_2$.
For the quadratic term the multiplier is $(625-150+5)/5=96$.
Higher terms vanish since even $x^3/(5x^2)$ is divisible by 25.
We obtain

$$
\boxed{4\eta_r\equiv 4a_0t_1-\ell w_2-4M\pmod{25}\qquad(r\ge2).}
$$

For $(2,1)$ the data modulo 25 are $(B_1,V_1,Q_1)=(3,21,23)$,
$t_1=24$, $w_2=23$, $(a_0,\ell,M)=(21,21,7)$. This gives
$\eta_r=20\bmod25$. At $r=1$ the same computation uses $w_1=3$:
the potential $\Delta V_1/x$ error in $L$ vanishes because $5\mid L_V$,
the binomial error after dividing by $x^2$ still contains $x=25$,
and the cubic term at the oldest level has an extra factor five.
It gives $\eta_1=0\bmod25$, also independently obtained by direct counts.

## Checks and scope

Run `python cycle-counts/checks/check_second_digit.py` from the repository
root. [The check](checks/check_second_digit.py) compares raw five-state
word counts with geometric coefficient expansions for 12 seeds at levels
0 through 4, tests the formula at $r=2,3$, and goes through $r=5$ for
$(2,1)$. The starting exception is tested separately. These are finite
checks, not the reason for stabilization. The main review points are
the precision of (A), the pole orders in (B), and Paper II's coordinate
and averaging estimates. The next digit beyond this modulus is not claimed.
