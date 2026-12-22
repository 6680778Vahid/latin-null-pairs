# Null pairs of Latin squares

[![DOI](https://zenodo.org/badge/github/1506220497.svg)](https://doi.org/10.5281/zenodo.25542637)

A **null pair** of order *n* is a pair (*A*, *B*) of Latin squares of order *n*, with the symbols
0, 1, …, *n*−1, such that every entry of the integer matrix product *AB* is divisible by *n*.

**Theorem.** For *n* ≥ 2, a null pair of order *n* exists if and only if *n* is not 3 or 4 and
*n* ≢ 2 (mod 4).

This repository accompanies the paper

> V. Dabbaghian, *Latin squares whose matrix product is divisible by their order*.
> <!-- TODO: add the arXiv or journal link -->

The program builds a null pair for every admissible order up to a given limit, following the
constructions in Section 4 of the paper, and checks each pair entry by entry. The proof in the paper
does not depend on the program.

## Usage

You need Python 3.8 or later and NumPy.

```
pip install -r requirements.txt
python null_pairs.py            # check all orders 2..200, as in the paper
python null_pairs.py 99         # check all orders 2..99
python null_pairs.py show 12    # print the null pair of order 12
```

Up to 200, the program constructs null pairs for 147 orders and lists the 52 orders for which none
exists. It should finish within seconds, and its output should match `expected_output.txt`.

For each admissible order, the program checks that both squares are Latin squares and that every
entry of the product is divisible by the order. For orders 2, 3 and 4 it also confirms by exhaustive
search that no null pair exists. For the other excluded orders, *n* ≡ 2 (mod 4), it relies on the
short proof in the paper.

From Python:

```python
from null_pairs import pair
A, B = pair(12)
assert not ((A @ B) % 12).any()
```

`pair(n)` returns `None` if no null pair of order *n* exists.

## Where the constructions are in the code

| Paper | Orders | Function |
|---|---|---|
| Theorem 2.2 | gcd(*n*, 6) = 1 | `cyclic` |
| Lemma 4.1 (recursive product) | products of smaller orders | `join` |
| Lemma 4.2 | 3^*e*, *e* ≥ 2 | `power_of_3` |
| Lemmas 4.3 and 4.4 (block construction) | 3*m* and 4*m* | `fibre` |
| Lemma 4.5 | 8 | data `PHI`, `PSI` |
| Lemma 4.6 | 12 | data `A12`, `B12` |
| Section 4.5 | all admissible orders | `pair` |

The recursive product is due to V. Dabbaghian and T. Wu, *Recursive construction of non-cyclic
pandiagonal Latin squares*, Discrete Mathematics 313 (2013), 2835–2840.

## Search programs

The folder `search` contains the programs that found the explicit data. They are not needed to run
`null_pairs.py`, and they may find different solutions from those in the paper.

| File | Finds | Needs |
|---|---|---|
| `search_group.c` | the null pair of order 8 | a C compiler |
| `search_blocks.py` | the squares of order 4 in Lemma 4.4 | NumPy |
| `search_order12.py` | a null pair of order 12 | NumPy, OR-Tools |

## Use of AI

Claude (Anthropic) was used to assist with software development, implementation of mathematical constructions, 
and computational testing. The author is responsible for the mathematical results, proofs, and conclusions.

## Licence

MIT; see `LICENSE`.
