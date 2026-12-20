Reproducible checks for waiting-time reversals

Companion to “Waiting-time reversals in word races and their arithmetic fluctuations”.
The scripts read no external data and require only Python 3.9 or later.
The reference environment was CPython 3.12.14. Run without -O or -OO.
After extracting this archive, run the following commands in its directory.

    python -I -B verify.py
    python -I -B check_excess.py
    python -I -B period_check.py

The respective reference files are verified.txt, excess.txt and periods.txt.
Ignore the platform's choice of CRLF or LF line endings. Checks use assertions.
A failed assertion or a nonzero exit code indicates a failed run.

verify.py enumerates the ordered pairs at alphabet sizes 2, 3, 4 through
lengths 11, 6, 5 respectively. It compares ratios by cross multiplication.
The tables report maxima of the mean gap and the probability separately.
An absorbing-chain calculation checks selected candidates independently.
Construction checks through length 160 are not exhaustive enumerations.

check_excess.py checks the primitive-block table by border chains and
computes counts using both end extensions of every central word. It
cross-checks fifteen short cases against ordered-pair enumeration. The
larger ranges ending at lengths 18, 10 and 8 use the shift-one reduction.
For the binary constants, inclusion-exclusion is performed on affine
systems over the two-element field. Truncations 22 and 32 have explicit
error bounds. The lag and mean intervals are rounded outwards with exact
rational endpoints. Total excess is printed to nine decimal places only
after the upper and lower rational estimates round to the same value.
For the binary assertion of Section 10, the program uses rational points
on the circle. It checks the signs and modulus at the nodes. The proof
extends these estimates to all points and controls the omitted terms.

period_check.py expands the exclusion and discrepancy indicators at
truncation five as integer polynomials in the alphabet size minus three.
It checks the coefficient inequalities in Section 10. The second test
compares the short-period event and error bound with the full words in
each residue class at m = 3D + r and m = 4D + r, where m is one less than
the word length. The tested periods go through 9, 6 and 4 for q = 2, 3
and 4. Nonprimitive blocks are included in testing the longest border.

The calculations verify finite cases and constants. The asymptotic
arguments are in the manuscript. AI use is disclosed there.
