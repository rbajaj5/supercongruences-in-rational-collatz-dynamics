# Exactly one five cancels: the three-level law

**Proof draft, separate from [Paper II](paper/Cycle-Count-Supercongruences.tex).**
This is about a count of positive **rational** cycles, not convergence of
integer Collatz orbits. It answers the question in the
[modulo 25 experiment](experiments/OneFive.md). No peer review or formal
verification is claimed.

Put $n_r=5^r$, $L_r=5n_r$. Count primitive cycles of the shortcut map up
to rotation with $2n_r$ even and $3n_r$ odd steps, in any order. For the
reduced denominator $q$, let $W_r$ count those with $v_5(q)=r+1$ and
$E_r$ those with $v_5(q)=r$. Write
$(\mathcal L F)_r=F_{r+2}-6F_{r+1}+5F_r$.

**Claim.** For every $r\ge1$,

$$
\boxed{(\mathcal L E)_r\equiv 3\cdot 5^{2r-1}\pmod{5^{2r}}.}
$$

In particular the valuation is exactly $2r-1$. Two terms determine the
digit: the extra 25-state determinant contributes **4**, and removing
fifth powers contributes **minus 1**. Dropping repetitions at the wrong
stage would change the answer. There is no assertion at $r=0$.

## 1. Isolate the two contributions

For a word $w$, compose the designated branches $z/2,(3z+1)/2$. The
fixed point is $N(w)/(32^{n_r}-27^{n_r})$, where
$N(w)=2^{L_r}T_w(0)$. It is positive and has odd denominator. The branch
parities follow by reducing each rotated fixed-point equation modulo 2;
rotating preserves the denominator's 5-part since the slopes are units.
The unreduced denominator has valuation $r+1$ by the binomial theorem.
Thus for $r\ge1$ exactly one cancellation means displacement divisible
by 5 but not 25.

Set $B_r=\binom{5n_r}{2n_r}$. For $d=5,25$ let $C_d(r)$ extract the
coefficient of $x^{2n_r}y^{3n_r}$ in $-\log\det(I-M_d)$, where on residues
modulo $d$,

$$
M_d e_t=x e_{t/2}+y e_{(3t+1)/2}.
$$

The log trace counts rooted words times their numbers of fixed residues,
divided by $L_r$. The slope is 1 modulo 5 at every level and modulo 25
for $r\ge1$. In each applicable modulus a word fixes all states or none.

Every proper repetition is uniquely a fifth power of a word at the
previous level (its multiplicity divides $n_r$). Writing the shorter
map as $az+t$, we have $a\equiv1\bmod 5$ and
$1+a+a^2+a^3+a^4\equiv5\bmod25$. Thus unit displacements are primitive,
and precisely $L_{r-1}W_{r-1}$ repetitions lose exactly one five. Dividing
primitive counts by orbit length gives

$$
C_5(r)=B_r/n_r-5W_r,\qquad
25E_r=5C_5(r)-C_{25}(r)-5W_{r-1}\quad(r\ge1).
$$

Put $X=x^2$, $[m]G=[X^m y^{3m}]G$, and set

$$
\begin{aligned}
P&=(1-y^2)^2-4Xy-X^2,\\
R&=2X^6 y^2-5X^5 y^5+3X^4 y^8+X^3 y^{11}+X^2 y^{14}-X^2 y^4.
\end{aligned}
$$

The exact determinants are

$$
\begin{aligned}
\det(I-M_5)&=(1-x-y)(P+5Xy),\\
\det(I-M_{25})&=\det(I-M_5)\big(P(X^5,y^5)+5R\big).
\end{aligned}
$$

One finite way to verify the polynomial identities is included in
[check_one_law.py](experiments/check_one_law.py): evaluate both sides
by integer elimination at every pair $x,y\in\{-12,\ldots,13\}$.
Each difference has degree at most 25 in each variable; interpolation
first in $x$ then in $y$ proves equality.

Since $P=\prod_{\alpha^4=1}(1-\alpha x-\alpha^2y)$, the selected
coefficient in $-\log P$ is $4B_r/L_r$ (the phase exponent is $8n_r$).
Define, with $m=5^s$,

$$
W_s=[m]\frac15\log(1+5Xy/P),\qquad
J_s=[5m]\frac1{25}\log\left(1+\frac{5R}{P(X^5,y^5)}\right).
$$

The first equality follows from $C_5$ above. Substituting the second
determinant gives the exact identity

$$
25E_r=4b_r-20W_r-5W_{r-1}+25J_{r-1},\qquad
b_r=(B_r-B_{r-1})/5^r. \tag{1}
$$

In fact $v_5(b_r)\ge 2r+2$. For $n=5^r$ cancel the multiples of 5 in
the binomial product for $B_r/B_{r-1}$ and pair the remaining indices
$j,2n-j$. Each pair contributes $1+15n^2/(j(2n-j))$. Summing reciprocal
denominators over unit indices $1\le j<n$ gives zero modulo $n$: it is
minus the sum of inverse squares, invariant under multiplying the indices
by 2. Higher product terms are divisible by $5^{3r+1}$ too. Thus the
ratio is 1 modulo $5^{3r+1}$ and $v_5(B_{r-1})=v_5(B_0)=1$, as required.

## 2. Which block rotations help?

Group monomials by their two exponent residues modulo 5. The projector
$\mathcal C$ keeps only the $(0,0)$ block and divides both exponents by
5. Equivalently average over the 25 replacements
$(X,y)\mapsto(\zeta X,\xi y)$ with $\zeta^5=\xi^5=1$, then rename $X^5,y^5$
as $X,y$. This is an exact cyclic symmetry, **not** an assumption that
arbitrary permutations of a parity word preserve its displacement.

Write $H_j=\mathcal C(R^j)$. The denominator $P(X^5,y^5)^j$ passes
through the projection as $P^j$. Direct multiplication gives

$$
H_1=-5Xy,\qquad H_2=37X^2y^2+2Xy^5-2Xy^3.
$$

For $m=5^s$, expanding the logarithms yields

$$
\begin{aligned}
W_s&=[m]\left(U+5G_W+
 \sum_{j\ge3}\frac{(-1)^{j+1}5^{j-1}}{j}\frac{(Xy)^j}{P^j}\right),\\
J_s&=[m]\left(G_J+
 \sum_{j\ge3}\frac{(-1)^{j+1}5^{j-2}}{j}\frac{H_j}{P^j}\right),\\
U&=Xy/P,\qquad G_W=-X^2y^2/(2P^2),\qquad
G_J=-U-H_2/(2P^2).
\end{aligned} \tag{2}
$$

At each coefficient these are finite sums. For either numerator in the
sums, every monomial $X^u y^v$ satisfies

$$
u,v>0,\qquad u+v\text{ even},\qquad 2u+v<4j.
\tag{3}
$$

Indeed all terms of $R$ have even total degree and weighted degree at
most 18 for weights $(2,1)$; projection divides the latter by 5.
In particular $u<2j$.

## 3. A residue formula and its scale estimates

Work over $\mathbb Q_5$, and take $i^2=-1$, $i\equiv2\bmod5$. Set
$a=(1-y)^2$, $b=(1+y)^2$, so $P=(a-X)(b+X)$. For a monomial satisfying
(3), expand $X^u y^v/P^j$ in partial fractions in $X$. The coefficient
of $(1-X/a)^{-(j-k)}$ for $0\le k<j$ is

$$
h_k(y)=\frac{a^{u-j}y^v}{(a+b)^j}
\sum_{t=0}^k (-1)^{k-t}\binom{u}{k-t}\binom{j+t-1}{t}
\left(\frac{a}{a+b}\right)^t.
$$

This follows by setting $X=a(1-T)$ and taking the principal part at
$T=0$. There is no polynomial part. The other pole's terms follow by
$(X,y)\mapsto(-X,-y)$, so both poles give the same diagonal coefficient.
With the change of variable

$$
Y=\frac{z-1}{i(z+1)},\qquad
f=\frac1{(1-Y)^2Y^3}=-\frac{(z+1)^5}{2(z-1)^3(z-i)^2},
$$

extraction of $X^m$ followed by the residue at $y=0$ gives

$$
\begin{aligned}
[m]\frac{X^u y^v}{P^j}&=\operatorname{Res}_{z=1} f^m\,\omega(m),\\
\omega(m)&=2\sum_{k=0}^{j-1}h_k(Y)
\binom{m+j-k-1}{j-k-1}\,d\log Y
=\sum_{d=0}^{j-1}m^d\omega_d .
\end{aligned}\tag{4}
$$

Use the same notation by linearity for combinations of fractions.
Possible poles lie in $S=\{0,\infty,1,-1,i,-i\}$. Call a form integral
if its partial fractions and polynomial part have integral coefficients.
The finite points are distinct modulo 5, so splitting denominators with
these poles costs no precision. Residues at 1 after multiplication by
$f^m$ are integral for integral forms.

### Two precision bounds

Let $c_s(\eta)=\operatorname{Res}_1 f^{5^s}\eta$. For integral forms
$\eta$ with only simple poles in $S$ (including at infinity), we need

$$
c_{s+1}(\eta)-c_s(\eta)\in5^{s+1}\mathbb Z_5,\qquad
(\mathcal L c(d\log z))_s\in 5^{2s+3}\mathbb Z_5. \tag{5}
$$

Here are details of the rotation argument, adapting Paper II, p. 6.
Write $f=\kappa g$, $\kappa=i/2\equiv1\bmod5$, so $g(0)=i$.
As the other zeros and poles are fourth roots of unity,

$$
\prod_{\zeta^5=1} g(\zeta z)=g(z^5).
$$

Put $w=z^5$, $m=5^s$, $h=5m$ and $A=(g(z)^h/g(w)^m-1)/h$.
This is integral after clearing denominators that are products of
$w-\alpha$ for fourth roots $\alpha$. Indeed $g(z)^5/g(w)$ is 1
modulo 5, and raising to $m$ improves this to 1 modulo $h$ by the
binomial theorem. Linear factors in $z$ divide the corresponding
factors in $w$.

Write $\Lambda B=5^{-1}\sum_{\zeta^5=1} B(\zeta z)$ as a function of $w$.
This preserves integrality by exponent selection after clearing those
common denominators. For $\eta=B(z)d\log z$ with simple poles as above,
$\Lambda B=B(w)$: check $B=1$ and $B=z/(z-\alpha)$ for $\alpha^4=1$.
Thus projecting $g(z)^h B(z)$ gives $g(w)^m B(w)$ modulo $h$.
Taking the residue at $w=1$ with $d\log w$ preserves this precision.
Indeed the common denominator splits into factors distinct modulo 5;
pullback gives $5\,d\log z$ and only the identity rotation can have a
pole at $z=1$. Hence the projected residue equals the original one.
The same first bound holds for $f$ because $\kappa^m\equiv1\bmod h$.

For $B=1$ the norm gives more. If $e_j$ denotes the elementary symmetric
function of the five $A(\zeta z)$, then $\prod_\zeta(1+h A(\zeta z))=1$
implies

$$
5\Lambda A=-h e_2-h^2e_3-h^3e_4-h^4e_5,\qquad
2e_2=25(\Lambda A)^2-5\Lambda(A^2).
$$

All $e_j$ are integral after clearing the same type of denominator
(the coefficients are invariant under the roots' Galois action).
Thus $\Lambda A$ is divisible by $h$. The projected difference is now
divisible by $h^2$, so $\rho_s=\operatorname{Res}_1 g^m d\log z$ satisfies
$\rho_{s+1}-\rho_s\in5^{2s+2}\mathbb Z_5$.

For the three indices $s,s+1,s+2$, freeze the residue at $\rho_s$ in
the three-level difference of $c_s(d\log z)=\kappa^m\rho_s$.
The error is divisible by $5^{2s+3}$
since $\mathcal L F_s=(F_{s+2}-F_{s+1})-5(F_{s+1}-F_s)$ and the
coefficient of the first increment after scaling is
$\kappa^{25m}-6\kappa^{5m}\equiv0\bmod5$. Finally
$\kappa^m=1+m\log\kappa+O(5^{2s+2})$ by the 5-adic exponential.
The constant and linear terms cancel; the remainder at $s$ is multiplied
by 5 and later remainders are smaller. This proves (5).

## 4. Why no higher layer can change the digit

Write $F_s=[5^s]X^u y^v/P^j$ for (3) and $j\ge3$. Define

$$
d_j=v_5((j-1)!),\qquad \ell_j=\lfloor\log_5(2j-2)\rfloor,\qquad
b'_j=\max(d_j,\ell_j)+\ell_j,
$$

except that we take $b'_4=b'_5=1$. We show

$$
v_5((\mathcal L F)_s)\ge 2s+1-b'_j. \tag{6}
$$

**Pole bounds.** In (4) all $\omega_d$ become integral after
multiplication by $5^{d_j}$ from the binomial denominators. Their poles
have order at most $2j-1$: at $y=\pm i$ the denominator has exponent
$j+t\le2j-1$, and at $y=1$ the order is at most $2(j-u)$ if positive.
They are regular at $y=-1,0,\infty$ by the formula for $h_k$, using
$v>0$ and $2u+v-4j<0$ at infinity.

The constant form $\omega_0$ is already integral since the binomials
evaluate to 1. It is regular even at $y=1$: evaluating the partial
fractions at $X=0$ gives $\sum h_k(y)=-\sum h_k(-y)$, as $u>0$.
The right side is regular there. Hence $\omega_0$ has poles only at
$z=0,\infty$, corresponding to $y=\pm i$.

**Two integrations.** Write $\omega_0=c\,d\log z+dF$ by integrating its
Laurent terms other than $dz/z$, with zero constant of integration.
Here $c$ is integral, $F$ has frequencies $1\le |k|\le2j-2$, and its
coefficient of $z^k$ loses at most $v_5(k)$ digits. Inside a residue
against $f^m$, replace $dF$ by $-mF\,d\log f$ (the residue of an exact
differential vanishes). Split

$$
\omega_1-F\,d\log f=\eta+dG
$$

by retaining simple poles in $\eta$ and integrating the higher principal
parts, including the polynomial part, term by term. The left side has
order at most $2j-1$ since $d\log f$ is regular at zero and infinity
and has at most simple poles elsewhere. It costs at most
$\max(d_j,\ell_j)$ digits before integration and at most another
$\ell_j$ in forming $G$.

For $j=4,5$, $d_j=0$. Only $z^{\pm5}$ in $F$ can have a denominator
divisible by 5. Multiplied by $d\log f$ these terms have order at
most 5 at zero and infinity and at most simple poles elsewhere.
Their primitives after removing simple poles divide only by 1 through
4. The other terms are integral before the second integration. This
justifies the sharper bound $b'_4=b'_5=1$.

Replace $m\,dG$ by $-m^2G\,d\log f$ inside the residue. After scaling
by $5^{b'_j}$ the result is a sum of three types with integral coefficients:

1. A constant times $c_s(d\log z)$, covered by (5).
2. $m c_s(\eta')$ for a simple form. Its three-level difference is
   $5m(5\Delta c_{s+1}-\Delta c_s)$, where $\Delta c_s=c_{s+1}-c_s$.
   This is divisible by $5^{2s+2}$ by (5).
3. $m^k c_s(\eta')$ with $k\ge2$ and arbitrary integral form. Each term
   of its three-level difference is divisible by $5^{2s+1}$ directly.

This proves (6). In (2) we have

$$
j-2-v_5(j)-b'_j\ge1\qquad(j\ge3).
$$

For $j=3,\ldots,8$ the left side is $1,1,1,2,3,4$ respectively.
For $j\ge9$, each of $d_j,\ell_j,v_5(j)$ is at most $(j-1)/4$ by
the factorial valuation formula and $5^k\ge8k$ for $k\ge2$.
Thus $b'_j+v_5(j)\le3(j-1)/4\le j-3$.
It follows that the tails after applying $\mathcal L$ vanish modulo
$5^{2s+2}$ for $J$ and $5^{2s+3}$ for $W$.

## 5. Evaluate the surviving digit

In (4) the form for $U$ is $-i\,d\log z/2$. For each of $G_W,G_J$
the form is

$$
c_0\,d\log z+dF+m\left(F\,d\log f+c_1\,d\log z+dG\right).
\tag{7}
$$

Here are the explicit substitutions, with subscripts identifying the
two rows:

$$
\begin{aligned}
(c_{0,W},c_{1,W})&=(-i/32,-i/32),\\
F_W&=i(z^2-z^{-2})/128,\\
G^{*}_W&=((1+4i)z+(1-4i)z^{-1})/64,\\
(c_{0,J},c_{1,J})&=(-19i/32,-51i/32),\\
F_J&=39F_W-i(z-z^{-1})/16,\qquad G^{*}_J=39G^{*}_W.
\end{aligned}
$$

Use $G=G^{*}_W$ or $G^{*}_J$ in (7). To check the identities directly,
for a numerator $N$ over $P^2$ set $H=N/(a^2(b+X)^2)$. The form is
$2((m+1)H-a\partial_XH)|_{X=a,y=Y}\,d\log Y$.
Integrating (7) by parts as in section 4 leaves the two log terms
and $m^2\theta$ where $\theta=-G\,d\log f$. In the first row

$$
\theta_W=-\tfrac14 d\log(z-i)+\tfrac5{32}d\log(z+1)
+\tfrac3{32}d\log(z-1)+\tfrac{17i}{32}d\log z .
$$

Hence $\theta_J=39\theta_W$. Expanding at $z=1$ gives
$\operatorname{Res}_1 f\theta_W=-1/4\equiv1\bmod5$.
Both forms are simple, so their residues against $f^m$ retain the
same digits 1 and 4, respectively, by (5).

For either row the log terms vanish after $\mathcal L$ modulo
$5^{2s+2}$ by (5) and item 2 above. Of the quadratic terms, only
$5m^2 c_s(\theta)$ survives at this precision. Accounting for the
extra factor of 5 on $G_W$ and the stronger bound on $U$, (2) yields

$$
(\mathcal L W)_s\equiv 5^{2s+2}\pmod{5^{2s+3}},\qquad
(\mathcal L J)_s\equiv 4\cdot5^{2s+1}\pmod{5^{2s+2}}.
$$

Finally apply $\mathcal L$ to (1) and divide by 25. The binomial term
and $-4(\mathcal L W)_r/5$ vanish modulo $5^{2r}$. The remaining terms give

$$
(\mathcal L E)_r\equiv
(\mathcal L J)_{r-1}-\tfrac15(\mathcal L W)_{r-1}
\equiv(4-1)5^{2r-1}\pmod{5^{2r}}.
$$

This proves the claimed all-scale congruence for this seed.

## Reproduction

Run `python3 cycle-counts/verify.py` from the repository root.
[Direct word counts](experiments/check_one_five.py) and the
[projected coefficient check](experiments/check_one_law.py) use
different recurrences. The latter checks the two exact polynomial
identities, the projected layers, and the separate contributions to
the first four three-level differences. Finite checks beyond the
interpolation argument are regression tests, not an induction.

With SymPy installed, `python3 cycle-counts/experiments/check_one_forms.py`
also checks (7) as rational functions of $z,m$ and computes both
quadratic residues exactly. This optional check is not required by
the standard-library runner.
