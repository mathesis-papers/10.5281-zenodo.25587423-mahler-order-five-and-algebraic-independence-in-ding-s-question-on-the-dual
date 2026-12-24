Mahler order five and algebraic independence in Ding's question on the dual mod-2 Stern sequence
Haobo Ma and Wenlin Zhang, 2026. CC BY 4.0.

Build note.pdf with Tectonic 0.17.0 from this directory
    tectonic note.tex
Alternatively run pdflatex note.tex twice. The bibliography is included.

For the finite calculations run Python 3 with SymPy 1.14.0
    python3 check.py
Leave assertions enabled. The program generates b(0) through b(513)
from Ding's recurrence, checks the five coordinates and the scalar
equation through degree 512, and verifies the full polynomial cofactor
identity. It also checks the cubic eigenvector by polynomial division.
The 20-row test for the five original coordinates gives -98304.
The enlarged 28-row test gives 67108864, and det R4(1) is 6.
The polynomial gcd has degree 95. The primitive degrees are
67, 67, 70, 72, 82, 82. Integer substitution checks the cubic signs
at 2511/1000 and 2512/1000. The signed minors at 1 are
6, -30, 24, 42, -6 and -36 in row order.

Section 3 proves that the finite independence test suffices for all degrees.
The Lean declaration ding_q5_modulus_two establishes the least homogeneous
order over Q[x] in
https://github.com/the-omega-institute/trureturing/blob/10faae66ff52d6bccc1261e8edfd1c0fe129fbb2/D5/S1/Recurrence/DingDualIndicator/MahlerOrder.lean
Section 4 gives the written algebraic independence proof.
