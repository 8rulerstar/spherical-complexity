Energy splitting at signed overlaps in Ising 2+p mixtures
Working draft, 10 December 2026

Read signed.pdf first. The new claim covers odd p >= 5 at zero margin,
1/2 <= c < 1 and 1/2 <= e <= E_t, with fixed parameters. The statement
for every integer p >= 4 uses the even-order addendum as a separate input.
No claim is made for p = 3 or for energies moving with N. This draft has
AI-assisted checks only. It has no independent human review.

Original manuscript, Theorem T, even addendum and auxiliary estimates
https://github.com/8rulerstar/spherical-complexity/tree/v1.5/K/ising-2p-v0.2
https://github.com/8rulerstar/spherical-complexity/tree/v1.5/K/ising-2p-even-v0.1/notes

On a Unix-like system with Python 3, NumPy and SciPy, keep assertions enabled.
Run in the extracted directory. Some modules stop if the one-minute load
average is at least 8. If that happens, rerun after the load drops.

python3 -B replay.py --verify-only
python3 -B replay.py --workers 4 --save ../signed-fresh
python3 -B diagnostic.py

Choose a new output directory for each saved run. The default uses one
worker and does not write logs. jobs.txt specifies 43 jobs. logs/ contains
the archived output. The filenames reflect the program and arguments.
The code is adapted from release v1.5 and uses its interval arithmetic.
Assumptions include IEEE 754 double precision, gradual underflow and correct
rounding of basic operations and square roots. The special-function bounds
and the probabilistic inputs remain dependencies. A pass checks program
predicates. It does not establish the analytical implications by itself.

Section 3 uses small.py at orders 5 and 7. The common treatment for orders
at least 9 uses unear.py, compact.py, sixth.py, axisnear.py and compact6.py.
exact.py and exact1.py test the degree-four identity at lambda 0 and 1.
Section 4 uses 24 middle.py jobs. The negative branch drops the final
nonpositive term and retains the signed power in both other locations.
257 257 is a sentinel for the entire upper tail. endpoints.py, critical.py
and limits.py check auxiliary bounds. Section 5 uses band.py and layers.py
with gauss.py. The unbounded tail in Section 6 is analytical.
The initial coarse partition for the first band did not certify the sign.
The final run uses the proven x > 1/4 bound there and 16 subdivisions in x.
The 1/257 endpoint in the infinite-order test is rounded outwards.

diagnostic.py is a separate Decimal calculation at positive and negative
overlaps, using Mehler expansion and uneliminated Gaussian squares.
It checks 2208 points, omitting parameter choices whose critical t is above
the search bracket. This finite diagnostic is outside the proof and has no
rigorous truncation error estimate.

To rebuild the six-page PDF with Tectonic in a separate directory, run
mkdir -p ../typeset
SOURCE_DATE_EPOCH=1796860800 FORCE_SOURCE_DATE=1 TZ=UTC tectonic -o ../typeset signed.tex

Text CC BY 4.0. Code MIT. See LICENSE and LICENSE-CODE.

Release v1.6 adds REVIEW.txt and a separate exact-arithmetic spot check.
Run python3 -B independent.py to reproduce independent.log. This check
does not import the interval code and is outside the 43-job suite.
