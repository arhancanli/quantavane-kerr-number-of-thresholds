# The number of thresholds of a Kerr black hole for a massive spin-2 field

**Arhan Canli** (Quantavane). Preprint, 26 December 2026, version 2.0: `paper/main.tex`, `paper/main.pdf`. Not peer reviewed.

## The question
A massive spin-2 field around a black hole usually grows or decays with the distance in a way that rules out a static wave. For special values of mM (field mass times hole mass) there is a static wave that is regular at the horizon and decays far away. Such a value is a threshold. There the axisymmetric instability of Kerr can begin, the Kerr black string can be deformed at no cost, and in quadratic gravity other black holes can branch off ([earlier paper](https://github.com/arhancanli/quantavane-black-holes-branching-off-kerr)). How many thresholds with the symmetries of the Kerr metric does a rotating hole have?

## What was known
- **One, in numbers.** **R. Monteiro, M. J. Perry, J. E. Santos** ([arXiv:0905.2334](https://arxiv.org/abs/0905.2334)) found a single negative mode of the Kerr instanton up to extremal spin. **W. E. East, N. Siemonsen** ([arXiv:2309.05096](https://arxiv.org/abs/2309.05096)) computed the critical mass up to a/M = 0.998.
- **The equations.** **O. J. C. Dias, J. E. Santos** ([arXiv:2610.40780](https://arxiv.org/abs/2610.40780)) separated the equations of the massive spin-2 field on Kerr. The ansatz, the two commuting angular operators, the transport equation and the ordinary differential equations used here are theirs. Their theorem that every solution can be rebuilt from the separated ones is not used. **F. Gray, V. Skoupý, V. Witzany** ([arXiv:2612.02213](https://arxiv.org/abs/2612.02213)) separated the metric perturbation by another route.
- **The mechanism near extremal spin.** **M. Durkee, H. S. Reall** ([arXiv:1012.4805](https://arxiv.org/abs/1012.4805)) and **S. Hollands, A. Ishibashi** ([arXiv:1408.0801](https://arxiv.org/abs/1408.0801)): a field that is too strongly attracted in the throat makes the whole hole unstable. **X. Bai** ([posted on 23 December 2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/5518), not peer reviewed) extended the proof to all dimensions D ≥ 4. These works are about gravity without a massive field. **N. Iqbal, H. Liu, M. Mezei** ([arXiv:1108.0425](https://arxiv.org/abs/1108.0425)): the infinite geometric sequence of onsets that belongs to it, for scalar fields.
- **Several thresholds in higher dimensions.** **O. J. C. Dias, P. Figueras, R. Monteiro, J. E. Santos, R. Emparan** ([arXiv:0907.2248](https://arxiv.org/abs/0907.2248)) found further negative modes of holes that rotate in one plane, in dimensions 7, 8, 9. **O. J. C. Dias, R. Monteiro, J. E. Santos** ([arXiv:1106.4554](https://arxiv.org/abs/1106.4554)) counted one to six negative modes towards extremality for holes with two equal spins in dimension 7, and expected infinitely many onsets.

## The result
All statements are about waves with the symmetries of the Kerr metric.
1. **At every spin** the thresholds add up to one, if each is counted with the signature of ∫ h_ab h^ab on its space of waves.
2. **Imaginary spin.** The Riemannian Kerr instantons have exactly one negative eigenvalue in this class, and it is simple.
3. **One family.** At every spin 0 < |a| < M all thresholds belong to one explicit family of waves, and each threshold has one wave up to a factor. The proof is by hand, except for polynomial identities that programs check exactly.
4. **Exactly one threshold up to |a|/M = 1 − 1/24000**, and it is simple. For |a|/M ≤ 2/5 this is proved by hand, above that with computer assistance: two programs without common code (ball arithmetic in Python, interval arithmetic in C++) cover the plane of mM and a/M by rectangles.
5. **Near extremal spin** it is false. The number of thresholds is at least 0.21 ln(1/(1−a/M)) − C with a constant C. So it tends to infinity for a/M → 1. C is not computed in this proof by hand.
6. **Explicit numbers, with computer assistance** (ball arithmetic). At every spin with 0 < 1−a/M ≤ 1/25000 there are at least three thresholds, at 1−a/M = 1/100000000 at least five, and at every spin more than 0.28 ln(1/(1−a/M)) − 5.3. The five at 1/100000000 are proved by two programs with different methods (both use the library python-flint); the statements for all spins rest on one program.

So the spin at which uniqueness ends lies between 1−a/M = 1/24000 = 4.17·10⁻⁵ and 1/25000 = 4.00·10⁻⁵.

The proofs of 3 to 6 use an explicit closed form of the static wave. That it solves the equations is a polynomial identity, checked by exact computer algebra.

**In numbers only** (two programs, no error bounds): there is one threshold until a pair appears at 1−a/M = 4.09·10⁻⁵, mM = 0.973.

| 1−a/M | 10⁻³ | 3·10⁻⁵ | 10⁻⁶ | 10⁻⁸ | 10⁻¹² | 10⁻²⁰ | 10⁻³⁰ | 10⁻⁴⁰ |
|---|---|---|---|---|---|---|---|---|
| number of thresholds | 1 | 3 | 3 | 5 | 7 | 13 | 19 | 27 |

## What is not shown
- The exact number for 0 < 1−a/M < 1/24000, and the exact spin at which the second and the third threshold appear.
- Waves that are not axisymmetric, or that change sign under the reflection at the equator or under t, φ → −t, −φ.
- That other black holes branch off at each of the further thresholds near extremal spin, and whether they are stable.
- Anything about nature. Holes that swallow matter from a disk are not expected to come closer to extremal spin than about 1−a/M = 2·10⁻³.
- The search for earlier work has gaps; they are listed in the paper. There is no statement of priority.

## Changes in version 2.0
Version 1.0 was published on 26 December 2026. Its theorems are unchanged. Added: statement 3 (one family; version 1.0 had a sketch that used the theorem of Dias and Santos), statement 4 (version 1.0 ended at |a|/M = 1/2), the programs for them, and the credit to arXiv:1106.4554. The paper has a section on the changes.

## Programs
Python 3; NumPy for the two counting programs, `signs.py` and `complete_second.py`, mpmath for `half_second.py`, NumPy and python-flint for `explicit_spins.py`, `all_spins.py` and `cells.py`, python-flint for `explicit_second.py`; a C++17 compiler for `cells2.cpp`.

    cd programs
    ./run_and_check.sh python3 tensor_identity.py   # used in the proofs of 3 to 6
    ./run_and_check.sh python3 explicit_spins.py    # used in the proof of 6: signs at single spins, ball arithmetic
    ./run_and_check.sh python3 all_spins.py         # used in the proof of 6: inequalities for all spins, ball arithmetic
    ./run_and_check.sh python3 explicit_second.py   # the signs of explicit_spins.py again, other method
    ./run_and_check.sh python3 half_first.py        # exactly one threshold for |a|/M <= 1/2 by another inequality
    ./run_and_check.sh python3 half_second.py       # the same, second program
    ./run_and_check.sh python3 tensor_points.py     # the closed form again, in other coordinates, at random points modulo a prime
    ./run_and_check.sh python3 algebra.py           # short identities of the paper
    ./run_and_check.sh python3 complete.py          # used in the proof of 3: the transport equation and other identities, exact polynomials
    ./run_and_check.sh python3 sectors.py           # used in the proof of 3: the chain of five radial functions, exact polynomials
    ./run_and_check.sh python3 complete_second.py   # the identities of the last two again, at random points modulo a prime
    ./run_cells.sh first  && ./run_and_check.sh python3 cover.py    # used in the proof of 4: first program, some minutes
    ./run_cells.sh second && ./run_and_check.sh python3 cover2.py   # the same, second program (C++), up to an hour on one processor
    ./run_and_check.sh python3 count_first.py       # numbers of thresholds, floating point
    ./run_and_check.sh python3 count_second.py      # the same, second program
    ./run_and_check.sh python3 signs.py             # signs of the integral of h_ab h^ab, floating point

Each program except `signs.py` contains controls. Most are runs with a deliberate mistake, which have to be rejected. For `cells.py` and `cells2.cpp` they are known thresholds, a crossing in the other direction that has to be seen, and a rectangle near the point where the statement becomes false, which must not be closed.

## How it was made
AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content. Nobody outside the project has checked it.

## License
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
