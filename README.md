# Can an optimal Ising ring be cut open?

[33-page note](proof.pdf) · [Markdown source](proof.md) · [Checks and limitations](audit.md) · [Technical excerpts](development.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions of 50% each.

At a fixed relaxation rate of the heat-bath dynamics, we ask how strong the ferromagnetic bonds can be on average. If a ring of a prescribed size can outperform all uniform choices, can one achieve its optimum by setting at least one bond to zero?

![Least optimal period and two winning cells on twelve spins](periods.png)

With freedom to choose ring size we obtain all the optimal periods. They start with 1, 4, 3 and 4, then rise one by one. Sections 2–6 derive the optimization over angles and the first transition. Sections 7–10 prove the large-period rule. Sections 11–12 certify the intervening transitions. Section 13 proves fixed-size results, including exact eventual periodicity of the finite-size deficit. Section 14 gives the odd-size threshold, its leading constant and the limiting gain. Section 15 states the remaining problem as an explicit optimization on a cube.

## Reproduce the rigorous comparisons

The reference environment is Python 3.12.3 and python-flint 0.9.0. In this directory run

~~~sh
python -B panels.py
python -B negative.py
python -B verify.py
~~~

The first command is the interval calculation for Theorem 4. The checker [panels.py](panels.py) imports supporting-plane functions from [verify.py](verify.py), reads [panels.json](panels.json) and checks coverage, exclusion and crossing slopes. See [transitions.txt](transitions.txt). The 14 interval endpoints are printed in millionths of the logarithmic parameter. [negative.py](negative.py) tests [eight alterations](rejected.txt) to those data. The last command checks nine pointwise comparisons in [planes.json](planes.json) and eight more alterations. See [verified.txt](verified.txt).

## Independent numerical checks

We used NumPy 2.5.5, SciPy 1.18.1, mpmath 1.3.0 and Matplotlib 3.11.2.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -B audit.py
python -B roots.py
python -B odd.py
python -B finite.py
python -B plot.py
~~~

- [audit.py](audit.py) computes the gap on the full spin state space for trial patterns. See [audited.txt](audited.txt).
- [roots.py](roots.py) uses direct high-precision Newton iterations in the certified parameter intervals. See [roots.txt](roots.txt).
- [odd.py](odd.py) certifies the threshold coefficient with exact rational Taylor coefficients and Arb. Separate numerical checks compare two integrals and test finite cycle constructions. See [output](odd.txt).
- [finite.py](finite.py) searches for fixed-size counterexamples with and without the condition of a zero join. See [finite.txt](finite.txt). This is a local numerical search.
- [plot.py](plot.py) uses the saved root locations and analytic coupling formulas to draw [periods.png](periods.png).

To regenerate the JSON inputs, run [search.py](search.py) followed by [continuation.py](continuation.py) in a copy of the directory. These programs use floating-point optimization to locate candidate tangent points. The checkers work from the resulting integers and do not rely on the optimization. The technical excerpts contain exploratory code and earlier drafts. For reproduction use the final programs.

To typeset the note with the supplied [layout](layout.tex) and figure use Pandoc and TeX Live.

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

