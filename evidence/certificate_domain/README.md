# Width and axial offset in the six-aircraft strip

Run `python scan.py` in this directory. The Python standard library suffices to regenerate `results.csv`. To render the manuscript figure with Matplotlib and NumPy, run `python scan.py --plot certificate_domain.pdf`. Use `--out` to write the table to a different path.

## Six-aircraft geometry

Lengths are in units of the required center separation \(d\). The uniform straight strip is the space available to aircraft centers after wall clearance. Its transverse interval is \([0,W]\). The forward and reverse columns have the same three transverse coordinates \((0.03,W/2,W-0.03)\) in increasing rank order. The forward aircraft start at axial coordinates \((0,-a,0)\) and the reverse aircraft at \((1.10,1.10+a,1.10)\). Thus \(a\) is the setback of each column's middle aircraft behind its two outer neighbors. Initial velocities and accelerations are zero. Each goal translates its initial position by \(+3.60\) or \(-3.60\) along its task direction. All six goal positions require reversal of the two columns' axial order. The retreat cap is \(0.10d\) from each aircraft's own initial progress.

The protocol fixes all 73 center widths from \(1.10d\) to \(2.90d\) and all 45 offsets from zero to \(1.10d\), both inclusive at increments of \(0.025d\). The point \((2.10d,0)\) recovers the paper's static construction. At each point we check all 15 initial and terminal pair distances before looking for a witness. For example, the initial distance between the middle aircraft and either outer neighbor in one column is \(\sqrt{a^2+(W/2-0.03)^2}\). This explains the boundary of the excluded region at small offsets and narrow widths.

## Witness search

The two-aircraft exchange test uses the full strip diameter \(W\) at every equal-axial section. All nine opposing pairs have the same width bound, and it exceeds \(d\) throughout this sweep. For four-aircraft witnesses we enumerate every choice of two ranks from each column, giving nine candidate groups. If none certifies, the six-aircraft test uses all three ranks in each column. Each group's \(g,G\) use the ranked opposing gaps within that group. The spread used in \(S\) is its own largest initial axial extent within either column.

For every candidate we try positive multiples of \(0.01d\) in ascending order, subject to \(2h\le g\), \(h+\delta+\text{spread}<d\), and \(h<3.60d\). The reported trial distance is the smallest successful \(h\) at the first successful group size. At the illustrated construction the first such value is \(0.23d\), while the paper exhibits \(0.28d\). A second scan halves the spacing to \(0.005d\). The two columns ending in `h_d` give these respective trial distances. Empty fields indicate that no witness was selected.

The scan evaluates the strict packing inequality using exact integers. In coordinate units of \(d/2000\), set \(n=k-1\), \(B=d^2-S^2>0\) and \(L=(G+\delta-h)^2+W^2+n^2B-d^2\). The strict test is \(L<2Wn\sqrt B\). If \(L<0\) it holds immediately, and otherwise it holds precisely when \(L^2<4W^2n^2B\).

## Observed domain

Of 3,285 grid points, 963 violate the endpoint separation check. Among the 2,322 valid points, 226 admit a four-aircraft witness, 21 require the six-aircraft check for certification, and 2,075 have no witness from these tests. Halving the trial spacing changes none of these classifications. At \(W/d=2.10\), six-aircraft witnesses certify offsets \(a/d=0,0.025,0.050\). The remaining sampled offsets are unresolved. At \(a=0\), the six-only region extends from \(W/d=2.075\) to \(2.325\) on the grid. The witness family and finite trial set determine these detection boundaries. Establishing feasibility or deadlock at an unresolved point requires additional evidence.

## Seven independently certified misses

The inset marks seven unresolved snapshots with open circles. They admit an auxiliary forward-invariant set constructed from virtual aligned columns at \(x=0,1.10d\). The last CSV column gives the successful auxiliary \(h/d\). We apply this check only when the virtually aligned configuration itself is safe. At the actual initial positions, signed progress relative to these columns is zero for the four outer aircraft and \(-a\) for the two middle aircraft. Initial transverse ranks are strict. Any execution respecting the actual cap \(\delta\) therefore respects the auxiliary cap \(\delta+a\) for all six aircraft. The goal progress relative to the virtual columns is at least \(3.60d-a>h\).

Use the invariant set in the proof of Theorem 2 for the aligned reference, trial \(h\), and cap \(\delta+a\). The actual snapshot belongs to this set, since all six initial progress values lie in \([-(\delta+a),h)\) and the ranks are ordered. The same first-advance proof prevents leaving the set along a safe cap-respecting execution. This argument needs no trajectory from the virtual configuration to the actual one.

For example, \(W/d=2.10,\ a/d=0.075,\ h/d=0.37\) give the auxiliary cap \(0.175d\), the axial spread \(0.545d\), and a normalized squared-distance bound \(0.905^2+(2.10-2\sqrt{1-0.545^2})^2\approx0.998062<1\). Hence this layout really requires retreat beyond its actual allowance \(0.10d\), despite the direct snapshot search returning unresolved. The seven points establish a lower bound on missed certificates in this grid. The status of the other 2,068 unresolved snapshots remains open.
