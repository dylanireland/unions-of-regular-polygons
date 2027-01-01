# Perimeter and area of unions of regular polygons

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

A square with side 1 has the perimeter 4 and the area 1. Lay several such squares on top of each other, in any positions,
and look at the shape that they cover together. Can its perimeter divided by its area be larger than 4? T. Keleti asked this
in 1998 [1]. V. Kiss and Z. Vidnyánszky found such shapes in 2014, also for triangles instead of squares [2]. They made two
conjectures about a general construction and asked several questions. The paper in this repository,
[paper.tex](paper.tex), proves both conjectures and answers two of the questions.

The paper is on Hexagon: [hexagon:2612.11695](https://hexagonmath.org/2612.11695).

## The construction

Take k regular polygons with n corners, side 1 and the same center, turned so that all their corners together are the
corners of a regular polygon with kn corners. The shape that they cover has the same ratio of perimeter to area as one of
them. Now push each polygon a little towards one of its corners, where the chosen corners form a regular polygon with k
corners. This is called a shifted (k,n)-setup.

The conjecture says: if k and n have no common divisor, the shape now has a larger ratio exactly if k is larger than 1 and
leaves the remainder 1 when it is divided by n. For squares (n = 4) this means k = 5, 9, 13 and so on.

## The answers

- The conjecture is true for all k and n. The perimeter does not change at all, and the paper has an exact formula for the
  area.
- How many polygons with n corners are needed for a larger ratio? Kiss and Vidnyánszky asked whether the answer is n. Half
  of n (rounded down) plus 2 are enough: 4 pentagons, 5 hexagons, 5 heptagons. For n = 5 and more this is less than n.
  Two are never enough, so for triangles the answer is 3. Whether three squares are enough is still open.
- Fewer polygons than that never give a larger ratio as long as they are close enough to a common center, whatever
  their rotations are, provided that no two of them have the same rotation. How close they have to be depends on the
  rotations.

| Corners n | Polygons | Ratio of one polygon | Ratio of the shape |
| --- | --- | --- | --- |
| 3 | 3 | 6.92820 | 6.97796 |
| 4 | 4 | 4.00000 | 4.03281 |
| 5 | 4 | 2.90617 | 2.91268 |
| 6 | 5 | 2.30940 | 2.31525 |
| 7 | 5 | 1.92630 | 1.92786 |

## The idea of the proof

Walk around the shape. At every corner of a polygon you turn left, and at every notch between two polygons you turn right.
If the polygons move a little, the same sides stay on the outside, in the same order. Because everything repeats n times
around the center, most of the change cancels. Only the notches between k neighboring polygons matter, and what they
contribute can be written with one function on an interval of length (k-1)/n full turns. The area can shrink exactly if this
is more than half a turn.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes less than a minute. The last line has to be CONFIRMED.
The program builds the polygons from the definitions, walks around their union, adds up perimeter and area with 50 digits, and
compares the results with the statements of the paper.

    python3 second_check.py

This takes a few seconds. It shares no code with the first program and measures the union in another way. It also measures
the unions in [examples.json](examples.json).

The programs only cover small cases. That the statements hold for all n and k rests on the proofs, which do not use them.

    cc -O2 -o search search.c -lm
    ./search optimize 4 3 2000 1

This is the program for the numerical experiments in the last section of the paper. The example looks for three squares with a
ratio above 4 and finds none.

## Earlier work

- Keleti [1] proved that the ratio is bounded for unions of unit squares and asked whether 4 is the largest value. Gyenes [3,4]
  improved the bound to about 5.55 and proved the bound 4 in several cases, among them two squares. Gyenes also proved that
  parallel copies of one regular polygon with n corners never give a larger ratio, for every n, also if some of them are
  turned by half of the angle 360/n.
- Kiss and Vidnyánszky [2] found the first unions with a larger ratio: five squares and four triangles, with proofs, and four
  squares and three triangles without proofs. They also proved for five squares and four triangles that the perimeter does not
  change. The setups, the conjectures and the questions are theirs.

How the work was made is stated in the Acknowledgments of the paper.

1. T. Keleti, [A covering property of some classes of sets in R^2](https://dml.cz/handle/10338.dmlcz/702048), *Acta
   Universitatis Carolinae. Mathematica et Physica* 39 (1998), 111-118.
2. V. Kiss and Z. Vidnyánszky, [Unions of regular polygons with large perimeter-to-area
   ratio](https://arxiv.org/abs/1402.5452), *Discrete & Computational Geometry* 53 (2015), 878-889.
3. Z. Gyenes, [The ratio of the surface-area and volume of finite union of copies of a fixed set in
   R^n](http://www.cs.elte.hu/~dom/z.pdf), M.Sc. thesis, Eötvös Loránd University, Budapest, 2005.
4. Z. Gyenes, [The ratio of the perimeter and the area of unions of copies of a fixed
   set](https://doi.org/10.1007/s00454-010-9321-9), *Discrete & Computational Geometry* 45 (2011), 400-409.

The paper has the full list of references.

## License and citation

Programs and data: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
