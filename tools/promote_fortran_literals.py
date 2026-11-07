"""Promote real literals in generated Fortran to double precision.

FortranForm writes literals such as ``1.5107863744512e14`` or ``0.0006313131313131314``,
which a Fortran compiler reads as default (single precision) reals. This pass rewrites
them as ``1.5107863744512d14`` and ``0.0006313131313131314d0`` so that every closure
coefficient is evaluated in real(8).

Usage: python tools/promote_fortran_literals.py fortran/dirichlet_sbp43r.f90
"""
import re
import sys

LITERAL = re.compile(r"(?<![\w.])(\d+\.\d*|\.\d+)(?:[eE]([+-]?\d+))?(?![\w.])")


def promote(text: str) -> str:
    """Return ``text`` with every real literal written in d-exponent form."""
    return LITERAL.sub(lambda m: f"{m.group(1)}d{m.group(2) or '0'}", text)


if __name__ == "__main__":
    for path in sys.argv[1:]:
        with open(path) as f:
            src = f.read()
        with open(path, "w") as f:
            f.write(promote(src))
