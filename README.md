# PC-90276 | Folding a scalar Dirac mass defect

[Question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2687) · [Six-page proof](proof.pdf) · [Source and references](submission/proof.md) · [Diagram](fold.pdf) · [Work log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions of 50% each for guidance and computational resources. Research, proof, verification, code, diagram and writing with OpenAI Codex (gpt-6.3-astra xhigh).

**Full solution to the stated limit question, by disproof.** For each sufficiently small positive $\lambda$ we obtain a real $0\le V\le3/2$ on a rectangle of area at most $C/\lambda$, zero outside, with spectral distance to zero at most $\lambda$. For each fixed finite $p>2$ this implies

$$
\lim_{\lambda\downarrow0}\frac{\lambda A_p(\lambda)}{C_p\log(1/\lambda)}=0.
$$

The [prior unrestricted lower bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/2727) then gives two-sided bounds by positive multiples of $1/\lambda$. No assertion of convergence of $\lambda A_p(\lambda)$ or of an exact zero mode.

**How to read the proof.** Section 2 reverses a square-field identity and reduces the problem to two scalar functions on a rectangle. Section 3 constructs the transverse function with a controlled ratio of Laplacian to gradient. Section 4 arranges that rapid changes in the cutoff coordinate occur only where the weight is exponentially small. Section 5 checks uniformity through arbitrarily many steps. The schematic on page 6 illustrates the matching at a turn.

## Reproduction

The proof is analytic and there is no official checker. Optional diagnostics use Python 3.12.3 with SymPy 1.14.0 and mpmath 1.3.0. From the repository root with assertions enabled:

~~~sh
python3 -B submission/algebra.py
python3 -B submission/geometry.py
~~~

Expect successful exits and the [symbolic](check_output.txt) and [geometry](geometry_output.txt) tables, up to numerical rounding. The scripts include sign and trace controls. The samples do not prove the inequalities for a continuum or simulate a full Dirac spectrum. The existence constants are not intended as practical thresholds.

Build the figure and proof with TikZ, LaTeX (standalone, newtx, sourcesanspro) and Pandoc:

~~~sh
pdflatex -halt-on-error fold.tex
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

[Selected UTC tool events](trace/actions.jsonl) preserve the development, including searches, unsuccessful approaches, technical draft excerpts and outputs. Action descriptions are edited, outputs abridged and private details, local paths and unrelated work omitted. Empty output means no retained text. Use the final files for reproduction.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
