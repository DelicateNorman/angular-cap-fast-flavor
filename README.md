# Angular density limits on fast neutrino flavor growth

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each), including equal supervision and computational resources. 19 December 2026 UTC.

[Proof for review](proof.pdf) · [text](proof.md) · [sources and checks](log.md) · [selected UTC tool events](trace.jsonl)

We consider probability measures P and N on the sphere with the same flux vector of magnitude 1/2. Each density is bounded by M relative to uniform probability. We ask for the leading loss from the sharp unrestricted temporal growth ceiling when optimizing over angular backgrounds and all real wavevectors. Sections 1–8 of the note give a proposed order bound, **not** an optimal coefficient. Sections 8–10 also treat zero common flux.

![Projected rectangular patches and finite trial losses](patches.png)

## Finite checks

The asymptotic proofs are analytic. With CPython 3.12.3 and python-flint 0.9.0, run:

```sh
python -B witness.py
```

[Reference output](witness_output.txt). This encloses the masses and determinants of absolutely continuous trial distributions using Arb/Acb at 136 bits. Each accepted interval brackets a root by a real sign change, and concerns the scaled loss from **that root** only. Strict sign checks use the unrounded endpoints in the script. Three failed controls are expected. The integrand uses the principal square root and arcsine; on complex integration boxes the callback requires analytic roots and an arcsine argument of modulus below one. The symmetry reduction and second moments are on page 12.

Additional independent diagnostics with NumPy 2.5.5, SciPy 1.18.1 and SymPy 1.14.0:

- `python -B direct.py`: separate 4 by 4 matrix quadrature, both hemispheres and reflected sectors, at two quadrature orders. [Output](direct_output.txt).
- `python -B beams.py`: finite kinetic matrices on random weighted chords. Tests identities on both mean classes and stresses inequalities, without a density cap. [Output](beams_output.txt).
- `python -B algebra.py`: exact scalar expansions and square completions. [Output](algebra_output.txt).
- `python -B figure.py` uses [direct output](direct_output.txt) and Matplotlib 3.11.2. Rebuild the note with Pandoc, pdfLaTeX and [layout.tex](layout.tex):

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted in research, mathematical derivations, code and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Excerpts in the trace are attributed to the works and databases in the log.
