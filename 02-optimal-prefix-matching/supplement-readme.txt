Individual records, asymptotic counts and cutoff lengths in word races

Companion to “Optimal prefix matching for Markov sources and finite partitions in word races”.
Use Python 3.9 or later with the standard library. The reference runs used
CPython 3.12.14. The listed tests use no external data or network services.
Keep assertions enabled. Run in the extracted directory.

    python -I -B check_matching.py
    python -I -B check_parts.py
    python -I -B finite_parts.py --test
    python -I -B finite_parts.py --stages 5 --list 35
    python -I -B series_audit.py
    python -I -B boundary_counts.py
    python -I -B cutoffs.py
    python -I -B rate.py

The reference outputs, in order, are results.txt, parts.txt,
finite_test.txt, finite_demo.txt, series.txt, boundary.txt, cutoffs.txt and rate.txt.
Compare text ignoring line endings. The full suite can take several
minutes. The mathematical appendix is boundary-note.pdf. Its source
boundary-note.tex is self-contained and compiles with Tectonic 0.17.0.
A failed assertion or nonzero exit code indicates a failed run.

check_matching.py tests exact counts and polynomial identities. Gaussian
integrals and tilted parity examples use floating point. The tests of
convergence illustrate the asymptotic formulas. They do not establish them.

check_parts.py certifies both inequalities for lengths 5 through 31 by
rational bisection. It also checks the exceptional cases, the infinite
family for its first 99 indices and the digit formula in 23 cases. For
the sample race the program uses a fast finite selection, verified by
homogenization. Each cutoff experiment starts afresh. It makes no claim
of optimality for the final length.

finite_parts.py implements the rational interval construction for
successive parts, including restarts. The --test run checks both algebraic
conditions through length seven, then builds two parts for every eligible
pair (one for length one). Each initial prescription includes histories
through two letters beyond the target length. It expands both masses in
p, checks words lexicographically by type and verifies coverage.

To produce a machine-readable certificate, for example, run

    python -I -B finite_parts.py 10001 01011 --through 8 --stages 3 --json

A and complemented_B refer to the same bias p. A type entry [n,k,l,r]
represents zero-based ranks l through r-1 in lexicographic order among
admissible histories with n letters and k ones before the terminal word.
The omitted terminal words have identical counts. Undo the complement
on the second side to return to the two original races. The displayed
depths --through and --limit include the terminal word. The initial
bound at each stage describes coverage by the union of parts so far.

Use --list MAX to print the individual records for a small part, if
the two sides together contain at most MAX records. The program prints
an explicit failure of the criterion for ineligible pairs. The default
resource cap of 512 letters is optional. Hitting it is inconclusive.
--limit 0 removes that cap and can be expensive. The complexity claim in
the paper is in terms of the attained cutoff, not the input word length.

series_audit.py tests the criterion for pairing individual records. It
groups all ordered pairs with complementary counts through length 12 by
their weighted overlap lists. It compares the exact rational series with
prefix-automaton counts through preceding length ten. The last diagnostic
uses the indicated one-sided ratio in the rounding argument through
preceding length 64. These finite measurements do not bound that ratio
for larger lengths. Keep finite_parts.py in this directory.

boundary_counts.py verifies the event counts and the two fraction bounds
in the mathematical supplement. Read the rows as integer numerators over
2^(4k). The X columns stop at k=8, the other columns at k=11. Small
instances are checked independently against direct enumeration.

cutoffs.py checks the integer inequalities in the lower bound of Theorem
S7 and compares lower and upper certificates for all 201 prescribed
total lengths from 5 through 205 for 10001 versus 01011. The second
table uses lengths BEFORE the terminal word. It checks 24 examples of
the modified construction at the two ends, including the final expansion.
The original interval rule in finite_parts.py does not use this change.

rate.py checks the determinant and the finite interval inequalities
for the cutoff ratio in Section 9. It uses integer arithmetic with
outward rounding and dyadic subdivision. The limiting theorem also
requires the analytic proof in the supplement. Its sharper construction
is an existence proof. The preceding algorithms do not depend on it.

To check a positive certificate independently, run the following two
commands in a shell that preserves UTF-8 on output redirection.

    python -I -B finite_parts.py --stages 5 --through 8 --json > parts.json
    python -I -B cutoffs.py parts.json

The second program reads a local JSON file. It computes the numbers
of available histories by cutting at the first completion, without
using the prefix-automaton code. It checks the two eligibility conditions,
rank intervals, coverage and equality of the homogenized polynomials.
In its output, tight means the lower bound is attained by a separate
selection. The supplied part may end later. For example, at through=12,
the demonstration closes at 14 and a different selection closes at 13.
The optimum refers to a balanced selection including all records
through the prescribed total length. The example does not establish a
general algorithm for finding the optimum.

AI use is disclosed in both the main manuscript and the supplement.
