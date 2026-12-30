# A supercongruence for rational Collatz cycle counts

[Paper II (PDF)](paper/Cycle-Count-Supercongruences.pdf) · [LaTeX](paper/Cycle-Count-Supercongruences.tex) · [Exact checks](checks/) · [One factor cancels](experiments/OneFive.md) · [Paper I](../paper/supercongruences.pdf)

**Research draft, 25 December 2026.** Fix the period and the number of odd steps. How many positive rational cycles retain every available factor of five in their reduced denominator?

For a rational number with odd denominator, the shortcut map sends $x$ to $x/2$ if its reduced numerator is even and to $(3x+1)/2$ otherwise. Count cycles of least period $5^{r+1}$ with $3\cdot5^r$ odd steps, once up to rotation. Every order of the steps is allowed.

The unreduced denominator is $D_r=32^{5^r}-27^{5^r}$, with exactly $r+1$ factors of five. Let $W_r$ count cycles whose reduced denominator still has all $r+1$. Theorem 2 proposes that for every $r\ge 0$,

$$
W_{r+2}-6W_{r+1}+5W_r \equiv 5^{2r+2} \pmod{5^{2r+3}}.
$$

The exponent is exact. At the first three levels, $W_0=2$, $W_1=105182$ and $W_2\equiv232\pmod{3125}$. Since $W_1\equiv2057\pmod{3125}$, the combination gives $232-6\cdot2057+5\cdot2\equiv25\pmod{125}$.

## A complete example at period 25

There are $\binom{25}{15}=3{,}268{,}760$ parity words. Ten repeat a five-letter word. The other words give 130,750 primitive cycles after division by 25. Here $D_1$ has two factors of five.

| Factors retained in the denominator | Words before removing repetitions | Repeated words | Primitive cycles |
|---|---:|---:|---:|
| Both | 2,629,550 | 0 | **105,182** |
| One | 511,335 | 10 | 20,453 |
| Neither | 127,875 | 0 | 5,115 |

The last row permits other prime factors in the denominator. The [modulo 25 experiment](experiments/OneFive.md) checks the split by two independent methods and shows why applying the same congruence to the middle row fails. That experiment is separate from the paper.

**Follow-up: [Exactly one five cancels](OneLaw.md).** For the middle row, write $E_r$ for the count at level $r$. The new proof draft gives a different law for every $r\ge1$:

$$
E_{r+2}-6E_{r+1}+5E_r\equiv 3\cdot5^{2r-1}\pmod{5^{2r}}.
$$

A cyclic projection selects a block of coefficients from the 25-state determinant. Its leading digit is 4; removing repeated words subtracts 1. The [saved checks](experiments/check_one_law.txt) show the two contributions separately.

## What changes from Paper I

[Paper I](../paper/supercongruences.pdf) fixes a pattern of visits to residues and sums counts across several weights. Here a word contributes to $W_r$ exactly when its displacement from zero is nonzero modulo five. This condition rules out repetitions for the seed $(2,3)$, so a single fixed-weight coefficient counts every eligible cycle after division by the length. The more general formula on page 9 includes the correction for other seeds.

## Where Plasma AI enters

[Plasma AI’s L14497, §§2–3](https://github.com/plasma-ai/collatz/blob/e501190a82635e166e47e06e713026508bd8f32d/wiki/theory/models_computation/tao_power_rate/L14497_zero_classes_for_cycle_divisors/_proof.md) varies two sets of blocks on periods three and four. We use its block boundaries and rotation argument in a second count. In a positive variant, each of the four distinct variable words has $2\cdot5^r$ zeros and $3\cdot5^r$ ones. Let $H_r$ count the resulting cycles for which **at least one** factor of five cancels. Theorem 3 proposes, for $r\ge 1$,

$$
H_{r+2}-6H_{r+1}+5H_r \equiv 4\cdot5^{2r+2}\pmod{5^{2r+3}}.
$$

The first three counts are $141,516,1766$ modulo 3125, giving $1766-6\cdot516+5\cdot141=-625\equiv4\cdot625\pmod{3125}$. L14497 studies a growing divisor for negative cycles. The new count gives no improvement to that estimate and no conclusion about the existence of integer cycles.

## How the proof works

- **Pages 2 and 9** express the counts using a five-state transition matrix. A logarithm of a determinant ratio isolates the relevant fixed-weight coefficient. The block count additionally enforces selection without replacement.
- **Pages 3–7** give the arithmetic argument. A product over roots of unity cancels a first-order contribution. Integration by parts supplies a second factor of the scale. The remaining digit can be read using a Cartier operator, which selects exponents divisible by the prime.
- **Pages 8 and 10** evaluate the two counts. For $n=5^r$, the coefficients $1,-6,5$ cancel the constant and linear terms in $n$. A quadratic term determines the surviving digit.

The strategy of isolating low-order terms and using Cartier operators grew out of [Ravi Bajaj and Alexander Burns’ supercongruence project](https://github.com/rbajaj5/a183068-supercongruence/blob/e6955c6a329a713e7ed7b3f1dca165f587131c90/related-results/EulerProductCubicCartierMoments.md). The linked Euler-product problem is a partial reduction. The proof here derives the required estimates independently. Theorem 1 treats coefficients at every prime $p\ge5$. Only the specialization at five is identified with these cycle counts.

## Check the calculations

From the repository root, run the following with Python 3.10 or newer and the standard library.

```sh
python3 cycle-counts/verify.py
```

The runner checks each script’s assertions and compares its output with the adjacent text file.

| Script | Independent calculation |
|---|---|
| [check_full.py](checks/check_full.py) | Direct primitive-word and gcd counts for 36 seeds, 72 digit checks and a period-25 count by splitting words in two |
| [check_counts.py](checks/check_counts.py) | Exact word distributions, 78 block-count comparisons and the first three displayed block residues |
| [check_coefficients.py](checks/check_coefficients.py) | 22,500 direct coefficients, 1,068 divisibility checks and 648 comparisons of digits |
| [check_one_five.py](experiments/check_one_five.py) | An independent 25-state calculation for the experiment, with a second enumeration of all 25 residues at period 25 |
| [check_second_digit.py](checks/check_second_digit.py) | Compares direct and coefficient counts for 12 seeds and checks the second digit of the twelve-block law |
| [check_one_law.py](experiments/check_one_law.py) | Exact determinant interpolation, six levels of one-cancellation counts and four three-level differences |

To rebuild with TeX Live, run

```sh
cd cycle-counts/paper
pdflatex -halt-on-error Cycle-Count-Supercongruences.tex
pdflatex -halt-on-error Cycle-Count-Supercongruences.tex
```

**Review status.** The AI-assisted proof draft has received no external peer review or formal verification. The finite computations are checks of the formulas. No priority claim is made. For corrections, please cite the paper number, commit, page and equation, or provide a reproducing command.

**Other follow-up proof draft:** [The second digit](BlockDigits.md) derives a formula for $\eta_r\bmod25$ from Paper II, stable from $r=2$. For $(2,1)$ the residues start $0,20,20,20,20$; the initial exception matters. This concerns the twelve-block construction, not the unrestricted count $E_r$.
