"""Symbolic variables shared by the invariant implementations."""

from sympy import Matrix, symbols


A, T, Z, DELTA = symbols("A T Z DELTA")
HOMFLY_UNLINK = (A - A**-1) / Z
YOKOTA_PAIRING = Matrix(((DELTA, -1), (-1, DELTA)))
