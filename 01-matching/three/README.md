# A uniform density bound for families with no three disjoint members

The four-page research draft in `bound.pdf` proves an upper bound of 19/30 for every uniformity r and every ground set of at least 3r + 1 points. The full Erdős Matching Conjecture at matching number two remains stronger. This draft makes no priority claim.

## Exact checks

Run `python3 verify.py` in this directory with Python 3.10 or later. The script uses only the standard library. Compare the output with `verification.txt`. It checks the polynomial minorant, the moment identities, three auxiliary inequalities and all 48 endpoint polynomials using rational arithmetic. Sections 1–3 explain the analytic steps by hand.

## Typesetting

Run `pdflatex bound.tex` twice with a standard TeX Live installation to rebuild the PDF.
