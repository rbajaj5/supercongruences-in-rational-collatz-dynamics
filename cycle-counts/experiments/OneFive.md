# What if exactly one factor of five cancels?

Consider [Paper II](../paper/Cycle-Count-Supercongruences.pdf), where $W_r$ counts the cycles retaining all $r+1$ factors of five in the reduced denominator $q$. Use all primitive positive cycles with period $L_r=5^{r+1}$ and $3\cdot5^r$ odd steps. Let $E_r$ count cycles up to rotation with $v_5(q)=r$, one below the maximum. The three-level law for $W_r$ **fails at this precision** for $E_r$. In fact,

$$
E_3-6E_2+5E_1\equiv215\pmod{3125}.
$$

This difference has 5-adic valuation one. The full-power law has valuation four at the same index.

## Counting without repetitions

The return difference $32^{5^r}-27^{5^r}$ has valuation $r+1$. For $r\ge1$, let $A_r$ count rooted words with displacement $T_w(0)$ congruent to $5,10,15$ or $20$ modulo 25. For a parity word $w$, compose its indicated branches to get $T_w$. Then $T_w(0)=N(w)/2^{L_r}$, where $N(w)$ is the numerator before reduction. Let $U_r$ count rooted words with displacement prime to five. Then

$$
E_r=\frac{A_r-U_{r-1}}{L_r}
   =\frac{A_r}{L_r}-\frac{W_{r-1}}5.
$$

Indeed, every proper repetition is uniquely a fifth power of a word from the preceding level, because all repetition multiplicities divide $5^r$. If that shorter word acts by $z\mapsto az+t$, then $a\equiv1\pmod5$. Its fifth power has displacement $t(1+a+a^2+a^3+a^4)$. Expanding $a=1+5u$ shows that the factor in parentheses is $5$ modulo 25. Exactly the $U_{r-1}$ words therefore yield repetitions counted in $A_r$. All remaining words have $L_r$ distinct rotations. The same argument yields $U_{r-1}=L_{r-1}W_{r-1}$.

At period 25 this gives $(511335-10)/25=20453$ cycles. The [checker](check_one_five.py) verifies the entire distribution at this level a second way, concatenating directly enumerated halves of lengths 12 and 13.

| $r$ | Period | $E_r\bmod3125$ |
| --- | ---: | ---: |
| 0 | 5 | 0 |
| 1 | 25 | 1703 |
| 2 | 125 | 2546 |
| 3 | 625 | 726 |
| 4 | 3125 | 2626 |

## A determinant formulation

For $m=5,25$, use the weighted transition matrix $M_m e_t=x e_{t/2}+y e_{(3t+1)/2}$ on residues modulo $m$. Write $C_m(r)$ for the coefficient of $x^{2\cdot5^r}y^{3\cdot5^r}$ in $-\log\det(I-M_m)$. For $r\ge1$, the slope of a full word is one modulo 25. Each such word fixes either all $m$ states or none, according as its displacement is zero modulo $m$ or nonzero. The trace expansion divides this fixed-point count by $L_r$. Consequently

$$
25 E_r = 5 C_5(r) - C_{25}(r) - 5 W_{r-1}.
$$

The two observed three-level differences at $r=1,2$ are $215,1625$ modulo 3125. Their valuations are $1,3$, both with leading digit $3$.

**Follow-up:** The [all-scale proof draft](../OneLaw.md) treats the extra determinant and repetition term separately. It derives $(\mathcal L E)_r\equiv3\cdot 5^{2r-1}\pmod{5^{2r}}$ for $r\ge1$. The [coefficient checker](check_one_law.py) extends these finite tests to differences at $r=3,4$.
