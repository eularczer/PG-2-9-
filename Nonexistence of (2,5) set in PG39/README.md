# Two-intersection sets in PG(3,9)

The proof concerns intersections with lines. The PDF and its LaTeX source
give the counting argument, the projection, the complete plane enumeration
and the six certificates of incompatibility.

## Reproduce the proof

In this directory, run the following with Python 3.9 or later.

    python3 pg39_verify.py

This program uses the standard library. Keep assertions enabled. It computes
the three lists, verifies the coverage by the three direction sets, checks
the chosen quotient lines, and counts all compatible choices on successive
planes. The expected output is in expected.txt. The program does not read
that file. There is no solver, input database, network call or time limit.

## Cross-check the last table

An optional second implementation uses C++17.

    c++ -std=c++17 -O3 pg39_crosscheck.cpp -o pg39_crosscheck
    ./pg39_crosscheck

Keep assertions enabled here too. Each output line starts with the size
and the direction set, followed by the successive counts in the last table.
This implementation uses the three representatives whose completeness is
checked in Python. It constructs their projective images with a different
choice of basis in each plane. It compares the actual subsets on each
shared ray with a single assignment for that ray, including when three
planes contain it. It does not use the first-moment interpolation lemma
or the Python program's data files.

To typeset the note, run pdflatex twice on pg39.tex.
