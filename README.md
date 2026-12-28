# The spectral radius of graph powers: two conjectures of Fan and Wang

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10476](https://hexagonmath.org/2612.10476).

Take a connected network and connect every two points that are at most two steps apart. The result is called the
square of the network. In 2014 Y.-Z. Fan and L. Wang [1] asked for which networks a certain number that belongs to
the square, its spectral radius, is as small or as large as possible. They left two conjectures. The paper in this
repository, [paper.tex](paper.tex), proves both, and it also does so for any larger number of steps.

## The number

Suppose that one can give every point of a network a positive number such that the sum of the numbers at the
neighbors of a point is always the same multiple r of the number at the point itself. For a connected network there
is exactly one such r. It is the spectral radius. If every point has 4 neighbors, then r = 4. If one only finds
positive numbers for which the sum at the neighbors is at most 4 times the own number, and sometimes less, then r is
smaller than 4.

## The first conjecture

It compares two networks with n points, each of which has exactly one closed loop: the ring C, and the network U, a
triangle with a chain attached to one of its corners. The conjecture says that for n at least 5 the square of U has
the smaller spectral radius. For the networks themselves, without the additional connections, it is the other way
round.

In the square of the ring every point has 4 neighbors, so r = 4. For the square of U give the number 3 to the two
free corners of the triangle, 4 to the third corner and 5 to all other points of the chain:

    3
     \
      4 - 5 - 5 - 5 - 5 - ...          (the two points with the number 3 are also connected)
     /
    3

| Point | Its number | Sum over the points at most two steps away | 4 times its number |
| --- | --- | --- | --- |
| free corner | 3 | 3 + 4 + 5 = 12 | 12 |
| third corner | 4 | 3 + 3 + 5 + 5 = 16 | 16 |
| next point | 5 | 3 + 3 + 4 + 5 + 5 = 20 | 20 |
| next point | 5 | 4 + 5 + 5 + 5 = 19 | 20 |
| all others | 5 | at most 5 + 5 + 5 + 5 = 20 | 20 |

So r is smaller than 4, and this proves the conjecture. For k steps in place of two there are similar numbers. It
follows that for every k from 2 on, and n at least k + 3, the network U is the only one with exactly one closed loop
for which the spectral radius is as small as possible.

## The second conjecture

A tree is a connected network without closed loops, and its diameter d is the largest distance between two of its
points. Among all trees with n points and diameter d, for which one does the square have the largest spectral radius?
The conjecture says: for a chain with d + 1 points and all other points attached to the middle of the chain. This is
true for squares and for all higher powers. For squares no other tree reaches the value. For k steps this holds if d is
at least 2k - 2, and the paper shows that this condition is needed.

## What is new and what is not

- No earlier proof of the first conjecture was found.
- For squares, that the tree in the second conjecture has the largest value can also be deduced from Theorem 5.2 of
  Fan and Wang [1] and Lemma 3.1 of Sangeetha C and J. Das [2], a preprint of November and December 2026. Neither paper
  says so. New are the uniqueness and the reduction for more than two steps.
- This answers a part of Question 5.3 in [2]. The proof for all networks with exactly one closed loop and more than
  two steps uses Lemma 3.1 of [2].
- Y. Chen, D. Li, Z. Wang and J. Meng [3] studied a more general number for squares. Only the abstract was available
  to the author.

How the work was made is stated in the Acknowledgments of the paper.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about fifteen seconds. The last line has to be
CONFIRMED. The program starts from the definitions and compares spectral radii with fractions, without rounding
errors, for all networks with exactly one closed loop and at most 9 points, for all trees with at most 11 points, and
for up to 5 steps.

    python3 second_check.py

This takes less than half a minute, shares no code with the first program and follows the proof of the second
conjecture step by step. Both programs run on GitHub after every change. They cover only small cases. That the
statements hold for all sizes rests on the proofs, which do not use the programs.

## What stays open

Which trees with n points and diameter d have the smallest spectral radius of the k-th power? And what are the answers
for a given largest number of connections, or for the distance matrix of the k-th power? These are other parts of
Question 5.3 in [2].

## References

1. Y.-Z. Fan and L. Wang, [The spectral radius of the square of graphs](https://arxiv.org/abs/1404.7286), preprint,
   2014. Conjectures 1 and 2.
2. Sangeetha C and J. Das, [Extremal adjacency and distance spectral radii of graph
   powers](https://arxiv.org/abs/2611.29397v2), preprint, version 2, 20 December 2026.
3. Y. Chen, D. Li, Z. Wang and J. Meng, [A_alpha-spectral radius of the second power of a
   graph](https://doi.org/10.1016/j.amc.2019.04.077), *Applied Mathematics and Computation* 359 (2019), 418-425.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
