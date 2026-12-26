# Can a sliding knot carry a balanced mode?

The question concerns a single time harmonic and the mean stress at second order for a Hookean string. The full nonlinear periodic-orbit problem is broader. See proof.pdf for the exact conditions, two shape obstructions, and the proof of generic exclusion. A balanced nontrivially knotted example, or an exclusion of every such example, remains to be found.

## Reproduction

Run from this directory with Python 3.12.

~~~sh
python3 -m pip install sympy==1.14.0 numpy==2.5.5 matplotlib==3.11.2
sh run.sh
~~~

Compare with output.txt. Only SymPy is needed for the exact exclusion tests.

- verify.py checks curves.json by default. For a different batch run python3 -B verify.py file.json. A successful exit gives the exclusion of Section 6 for each input. The proof of that criterion requires mathematical review.
- identities.py verifies the real vector identities and the trigonometric algebra for the separate polynomial-speed trefoil.
- controls.py tests malformed data, a planar circle, two singular parametrizations, and curves with square speed polynomials. The last class includes the trefoil of Section 10 at d = 1/10, scaled by 2400. The square test must give no conclusion there even though a further argument excludes the shape.
- independent.py compares speed functions, checks Fourier orders via discrete differentiation, and numerically reverses the mode transformation at 120 local states. These tests do not certify a global orbit.

Regenerate knots.png using python3 -B figure.py and run pdflatex -halt-on-error proof.tex twice with newtx fonts available.

## Input for the exclusion test

The JSON outer list contains 1 to 100 curves. Each is a list of 1 to 24 rows [j,ax,ay,az,bx,by,bz] of integers with absolute values at most 10⁸. The positive frequencies j are strictly increasing and at most 24. The corresponding summand is (ax,ay,az) cos(jt) + (bx,by,bz) sin(jt). Constant translations may be omitted. Multiplying all coordinates by a common nonzero scale preserves the obstruction. The second supplied shape is twice the scale of the figure eight in Section 7.

The verifier checks nonplanarity, regularity, and an odd-multiplicity root of the numerator of squared speed in a rational parameter. Failure of the test means only that the requested exclusion has not been certified. The program makes no claim about embeddedness, knot type, or other modes.

See audit.md for scope and checks, and log.md and actions.jsonl for a partial technical record.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
