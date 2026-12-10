# gluon-amplitudes

Compute tree-level color-ordered gluon amplitudes, cross-checked with
**exact** rational / Gaussian-rational arithmetic (never floating point) --
from the kinematics up through (eventually) the project's Goal amplitude,
with every step checked against an independent cross-check or a known
identity.

## Goal (the checkpoint for this project)

**The 6-point NMHV amplitude A(1^- 2^- 3^- 4^+ 5^+ 6^+), computed via BCFW,
agrees exactly with the same amplitude computed via color-ordered Feynman
rules (the Berends-Giele recursion).** This is the simplest gluon amplitude
not expressible by the Parke-Taylor formula alone, so matching it is real
evidence that the BCFW implementation is doing something nontrivial, not just
reproducing a formula it was built from.

**Status: not yet achieved.** Steps 1-2 (kinematics, Berends-Giele) are
implemented and tested; Step 3 (Parke-Taylor), Step 4 (BCFW), and Step 5
(consistency checks) are stubbed out with their planned interface and
approach. See "Status" below.

## Architecture (planned)

- **Backend: Python.** The computation core (this repository) stays
  Python/sympy-based, since exact rational/Gaussian-rational arithmetic
  throughout the pipeline is the whole point (see docs/conventions.md) -- the
  original design note for this project ("Python prototype, move heavy parts
  to a Rust core as needed") already anticipated this split.
- **Frontend: React + TypeScript.** Not yet implemented. A thin UI to pick a
  helicity configuration / kinematic seed and render the computed amplitude
  values and cross-check results, talking to the Python backend over a small
  API rather than reimplementing any amplitude math in TypeScript.
- **Performance extension: Rust via PyO3.** Not yet implemented, and not
  needed yet -- the Berends-Giele recursion (Step 2) runs in well under a
  second at 6 points with plain sympy, as long as `simplify()` calls are kept
  out of the hot recursive path (see feynman.py). If a future step (e.g.
  BCFW at n = 7+, or a numerical loop integral) turns out to be a real
  bottleneck, move just that computation into a Rust extension module
  callable from Python, keeping the rest of the pipeline and the
  conventions/tests unchanged.

This mirrors the pion-anomaly project's architecture for consistency across
both projects.

## Project layout

```
gluon-amplitudes/
  docs/conventions.md        Step 0: metric, spinor conventions, the sign of
                              s_ij actually realized by this codebase (NOT the
                              textbook-default one -- read this before anything
                              else), color ordering.
  references/references.jsonl
                              Bibliography (arXiv id, title, authors, local PDF
                              path, and what each reference is used for).
  src/gluon_amplitudes/
    spinors.py                Step 1: exact on-shell kinematics, spinor
                               products, polarization vectors -- no square
                               roots anywhere (see the module docstring).
    feynman.py                  Step 2: color-ordered Feynman rules +
                                 Berends-Giele recursion (the "baseline").
    parke_taylor.py               Step 3 (stub): the planned closed-form MHV /
                                   anti-MHV formula, plus the generic
                                   closed-form dispatcher planned for Step 4
                                   to reuse.
    bcfw.py                         Step 4 (stub): the planned BCFW shift
                                    and recursion.
    identities.py                    Step 5 (stub): planned little-group
                                     scaling and U(1) decoupling checks.
  tests/                       One test module per implemented step, exact
                               equality assertions throughout (no
                               isclose/tolerance).
```

## Status

| Step | What | Status |
|---|---|---|
| 0 | Conventions (metric, spinors, color ordering) | Done -- `docs/conventions.md` |
| 1 | Exact on-shell kinematics, spinor products | Done -- `spinors.py` |
| 2 | Color-ordered Feynman rules + Berends-Giele recursion | Done -- `feynman.py` |
| 3 | Parke-Taylor / anti-Parke-Taylor closed form | Not implemented -- `parke_taylor.py` (stub) |
| 4 | BCFW | Not implemented -- `bcfw.py` (stub) |
| 5 | Consistency suite (little-group scaling, U(1) decoupling, soft/collinear limits, Kleiss-Kuijf) | Not implemented -- `identities.py` (stub) |

Everything marked "Done" is backed by passing tests with **exact** symbolic
equality (`sympy` `Rational`/Gaussian-rational arithmetic, never a numeric
tolerance) -- see `tests/`.

## Running

This project uses [uv](https://docs.astral.sh/uv/) for environment management.

```bash
uv sync --extra dev
uv run pytest
```

## References

Reference PDFs are kept outside this project, under
`../arXiv/ScatteringAmplitude/` (not copied in, to avoid redistributing arXiv
papers inside the repo). `references/references.jsonl` is the bibliography:
one JSON object per line, each with the arXiv id, title, authors, year, a
relative `local_file` path, and a `used_for` note tying it to a specific step
of the pipeline.

`references/facts.jsonl` is the extracted-facts database: one JSON object per
line, each a single formula or derived result pulled out of a specific paper,
with a `source_id` (matching a `references.jsonl` id), a `description`, the
`statement` itself, and a `location` (equation and/or page number). Formulas
and derived results in a paper are not copyrightable (only its specific
exposition/text is), so this file extracts and cites them directly rather
than re-deriving or re-reading the PDF each time. The color-ordered Feynman
rules and Berends-Giele recursion in `feynman.py` are transcribed directly
from the `dixon-1996-efficient-amplitudes` entries in this file (eqs.
(52)-(54), (65) of the source) -- not reconstructed from memory -- so that
Step 2's normalization is independently checkable once Step 3 (Parke-Taylor,
same source's eq. 65) is implemented and run against it; that cross-check has
not happened yet (see docs/conventions.md). Several `facts.jsonl` entries
(e.g. the `britto-cachazo-feng-2005-bcfw` 6-point NMHV result, eq. 2.9) are
exactly the kind of independent closed-form result Step 4 (BCFW, once
implemented) and Step 2 (Berends-Giele) should both be checked against.
Some entries carry a `notes` field flagging a sign/normalization convention
that may differ from this codebase's (see docs/conventions.md) -- re-derive
rather than trust blindly before using such an entry in a correctness-critical
calculation.

## Extensions (out of scope for this checkpoint)

- A fully general, arbitrary-leg-pair, multi-level recursive BCFW engine.
- Soft and collinear limits, Kleiss-Kuijf relations, beyond n = 6.
- BCJ / double-copy relations to gravity amplitudes.
- Processes with massive external particles (e.g. QED-like processes).
- One-loop amplitudes via generalized unitarity.
