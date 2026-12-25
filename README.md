# Supercongruences in rational Collatz dynamics

[Read the paper (PDF)](paper/supercongruences.pdf) · [LaTeX source](paper/supercongruences.tex) · [Exact counter](cycles.py) · [Independent walk counts](tests/walk_dp.py)

**Research draft · 25 December 2026.** This repository studies prime-power divisibility of counts of positive rational Collatz cycles. It contains one paper and its reproducibility materials. The proofs are AI-assisted drafts. They have not been externally refereed or formalized. Priority is unassessed. The integer Collatz conjecture remains open.

## A small example

A length-145 parity word describes a walk under the two shortcut branches modulo five. Require the even branch at residue 2 and prescribe 50, 5, 5, 5 and 80 departures at residues 0, 1, 2, 3 and 4 respectively. Count primitive words once up to rotation.

| Odd steps | Rational cycles | Count modulo 5 |
|---:|---:|---:|
| 79 | 316,316 | 1 |
| 83 | 1,811,628 | 3 |
| 87 | 743,232 | 2 |
| 91 | 18,424 | 4 |
| **Total** | **2,889,600** | **0** |

The count at each weight is a unit modulo five. Their sum is divisible by 25 and fails divisibility by 125. For every cycle in the table, the return fraction loses its full factor of five. These are two distinct facts about the count and about individual fractions.

## Main statements

For a period $n$ and number $k$ of odd steps set $D=2^n-3^k$. The family in Section 2 prescribes a closed auxiliary walk modulo $p^h$ and scales the visit counts by $p^r$. Its hypotheses include graphs for every power of 5 and 7. Let $S_j$ count primitive cycles in this family with $v_p(D)=h+j$.

$$
v_p(S_0)\ge 2r,\qquad v_p(S_j)\ge 3r-j-1\quad(1\le j<r).
$$

Equation (6) gives the equivalent supercongruence between successive levels of the rooted counts. For each fixed $d$ and $r>d$, the modulus is $p^{3r+d-1}$. Theorem 2 gives a single family at five that attains all the bounds at every scale. It also constructs examples whose largest weight is exactly $\lfloor n\log_3 2\rfloor$.

The statement concerns a selected class of rational cycles. The congruence sums over weights. No conclusion that the reduced denominator is one follows. The auxiliary residue walk need not be the rational orbit reduced modulo the chosen prime power.

## Reproduce

Use Python 3.10 or newer. All examples and tests use the standard library. From the repository root run

```sh
python3 -m unittest discover -v
python3 cycles.py --weights
python3 cycles.py --word 4
python3 cycles.py --a 22 --b 26 --r 3
python3 cycles.py --p 5 --h 2 --r 2 --a 148 --b 243
python3 cycles.py --a 402 --b 686 --weights
```

[Saved examples](examples/) include an explicit period-145 word and its unreduced numerator, return difference and reduced denominator. The program checks the marking, primitivity, actual rational parities and return. Its default output groups counts by $j$. The last column gives $S_j/p^{\text{lower bound}}$ modulo $p$. A zero means the lower bound is exceeded.

The main program uses the directed tree formula and subtracts repetitions. The independent recurrence in [walk_dp.py](tests/walk_dp.py) follows residues and uses no tree cofactors or binomial coefficients. The tests also compare it with a literal step recurrence and check the adjacent-level congruence through scale 625 in the sharp family. The program is intended for small examples. Matrix dimension grows as $p^h$ and there are $p^r-1$ candidate weights.

To build the paper with a standard TeX Live installation, run

```sh
cd paper
pdflatex -halt-on-error supercongruences.tex
pdflatex -halt-on-error supercongruences.tex
```

## Where the question came from

[Plasma AI’s L14497](https://github.com/plasma-ai/collatz/blob/e501190a82635e166e47e06e713026508bd8f32d/wiki/theory/models_computation/tao_power_rate/L14497_zero_classes_for_cycle_divisors/_index.md) studies a common divisor of the return numerator and difference. [L14456](https://github.com/plasma-ai/collatz/blob/e501190a82635e166e47e06e713026508bd8f32d/wiki/theory/g0_cycles/L14456_critical_products_and_cancellation/_index.md) motivates testing the critical weight. The present results do not improve their unrestricted estimates.

The visit counts grew out of the [A331562 determinant ratio](https://github.com/rbajaj5/a183068-supercongruence/blob/e6955c6a329a713e7ed7b3f1dca165f587131c90/related-results/A331562UniformRationalDiagonal.md) and the [subsequent Open Math Agents theorem](https://github.com/lefttosolve2/open-math-agents/blob/919f7e31225cbaaf1cb8e26656c2b0aaf009236e/proofs/oeis-a331562.lean#L4992-L5003). The proof separates indices as in [A365029](https://github.com/rbajaj5/a183068-supercongruence/blob/e6955c6a329a713e7ed7b3f1dca165f587131c90/related-results/A365029AllLevelDigitReduction.md) and uses weighted reciprocal sums motivated by [A376466](https://github.com/rbajaj5/a183068-supercongruence/blob/e6955c6a329a713e7ed7b3f1dca165f587131c90/related-results/A376466OrdinaryTower.md). It supplies the arithmetic argument for each valuation group directly. Section 10 lists the sources and credits.
