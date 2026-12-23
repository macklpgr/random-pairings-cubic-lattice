# Infinite paths in random pairings of the cubic lattice

James Robert Brisbourne and Mack Grenfell · 23 December 2026 · [Preprint](main.pdf) · [TeX](main.tex) · [Citation](CITATION.cff)

At every site of the cubic lattice $\mathbb Z^3$, independently, join the incident edge-ends in pairs at random. The edges then split into closed circuits and infinite paths. Do infinite paths exist?

**Theorem.** They do when every edge is replaced by $K$ parallel copies and the pairings are uniform, for every fixed $K\ge985$. The case $K=1$ stays open.

**Conjecture 1.** Take single edges and use the same pairing law at every site. If no two edge-ends are always matched to each other, then infinite paths exist with positive probability.

The paper shows that in every other case the model splits into sheets or straight lines. It also proves the conjecture for laws that respect an orientation, and gives closing laws on other lattices, with doubled edges and with two alternating site laws. A separate Conjecture 2 concerns how often paths escape.

## Reproduce the checks

```sh
shasum -a 256 -c SHA256SUMS
python3 -B constants.py
```

`constants.py` needs only the standard library and takes under a minute. It decides every numerical inequality in the proof of Theorem A by exact arithmetic, tests the counting lemmas on small graphs and verifies the finite claims in Section 9. The proof itself is written, not machine-checked.

The evidence for the conjectures is in [simulations](simulations/README.md). It is evidence, not proof.

To build the paper, run `pdflatex main.tex` three times.

## Provenance

AI systems produced the mathematics, the text and the code under the direction of the authors. GPT-6.3 Astra (OpenAI) wrote the proof of Theorem A. Claude Opus 5.6 (Anthropic) worked on the conjectures, the simulations, the checks and the text. AI referees read the proofs. They found one error in an energy bound, which is corrected.

Both authors have read the paper. No human has checked and understood the mathematics. There has been no peer review and there is no formal proof. We found no earlier version of the theorem or of Conjecture 1 in web and arXiv searches through 23 December 2026. Priority is not claimed.

The manuscript is released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
