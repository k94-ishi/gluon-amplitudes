# Conventions (Step 0)

Most disagreements between two independently-written amplitude calculations
come from a sign in the spinor conventions below, not from a physics mistake.
Fix these once, here, and never redefine them locally in a module.

## Metric and momenta

Mostly-plus is **not** used. Mostly-minus signature:

```
g_{mu nu} = diag(+1, -1, -1, -1)
```

All external momenta are taken **outgoing** and massless: `p_i^2 = 0` for all
`i`, with overall momentum conservation `sum_i p_i^mu = 0`.

## Spinors and spinor products

For a massless momentum `p^mu`, write `p_{a dot-a} = p_mu sigma^mu_{a dot-a}`
and decompose `p_{a dot-a} = lambda_a lambda~_dot-a` (lambda, lambda~ the
holomorphic / antiholomorphic spinors). For real momenta, `lambda~ = +-
lambda^*` depending on the sign of the energy; this codebase works with
**complex, rational-valued momenta** throughout (see `docs/conventions.md`
"Kinematics" below and `spinors.py`), so `lambda` and `lambda~` are treated as
independent.

Angle and square brackets:

```
<i j> = epsilon^{ab} lambda_i,a lambda_j,b
[i j] = epsilon_{dot-a dot-b} lambda~_i^dot-a lambda~_j^dot-b
```

with `epsilon^{12} = +1`, so that `<i j> = -<j i>` and `[i j] = -[j i]`.

The momentum-vector dictionary actually implemented in `spinors.py`
(`momentum_vector`, built from `bispinor` + `vector_from_bispinor`) fixes an
overall relative sign against some textbook conventions, so that in *this*
codebase

```
s_ij = (p_i + p_j)^2 = -<i j> [j i]
```

(note both the **minus sign** and the index order `[j i]`, not `[i j]`, on the
right-hand side). This was derived, not assumed: `tests/test_spinors.py`
checks it against the explicit four-vector dot product built from the same
dictionary, and `spinors.mandelstam()` carries a comment warning not to
"correct" the sign back to the more commonly quoted `+<ij>[ji]` without
re-deriving it the same way, since that would silently flip sign conventions
relative to every other formula in this module that is pinned against it
(`polarization_vector`, and whatever Step 4/BCFW eventually implements). This
is the single most common sign bug when porting formulas between papers --
fixing it once here, by direct computation rather than by copying a
textbook, is the point of Step 0.

## Helicity / polarization vectors

For an outgoing gluon of momentum `p` and a reference momentum `q` (`q^2 = 0`,
`q != p`):

```
eps^+_mu(p; q) = <q| gamma_mu |p] / (sqrt(2) <q p>)
eps^-_mu(p; q) = <p| gamma_mu |q] / (sqrt(2) [q p])
```

Physical, gauge-invariant quantities (full color-ordered amplitudes) must not
depend on the reference momentum `q`; `tests/test_feynman.py` checks this
numerically for the Berends-Giele recursion.

## Color ordering

Amplitudes are color-decomposed as

```
A_full(1, ..., n) = sum_{sigma in S_{n-1}/Z_{n-1}} Tr(T^{a_sigma(1)} ... T^{a_sigma(n)})
                       A(sigma(1), ..., sigma(n))
```

and this codebase only ever computes the color-ordered partial amplitude
`A(1, 2, ..., n)` (and, where needed, other orderings explicitly), never the
full color-dressed amplitude.

## Normalization: the overall "i" and the gluon propagator (target, not yet cross-checked)

The Parke-Taylor closed-form MHV formula (references/references.jsonl id
"dixon-1996-efficient-amplitudes", eq. (65); planned for Step 3, see
`parke_taylor.py` -- not yet implemented) carries an explicit overall `i`:

```
A_n(...,i^-,...,j^-,...) = i <ij>^4 / (<12><23>...<n1>)
```

`feynman.py`'s Berends-Giele recursion (vertices, propagator
`-i g^{mu nu}/P^2`) is already normalized to match this target exactly
(transcribed directly from the same source, eqs. (52)-(54)), but **this has
not yet been cross-checked against anything** -- Step 2 is currently the only
implemented step, so there is nothing else in this codebase to check it
against. Implementing Step 3 and verifying it reproduces Step 2's output
exactly (no residual factor, including no stray factor of `i` or `sqrt(2)`)
is the first thing to do once Step 3 is picked up. Whatever Step 4 (BCFW)
eventually implements must also be normalized to match this same overall `i`
(its propagator factor should be `-i/P^2`, not `1/P^2`) -- re-derive this by
testing against Parke-Taylor at low n before trusting any higher-n result.

## BCFW shift (planned)

Step 4 (`bcfw.py`, not yet implemented) is planned around the `[1,n>` shift
described in that module's docstring, between the first and last leg of the
color ordering (requiring leg 0 to be `-` and leg `n-1` to be `+`). Expect to
have to pin down at least one more overall sign/normalization choice (as with
every other convention in this file) by testing against Parke-Taylor at low n
(e.g. n = 5) before trusting the n = 6 result against Berends-Giele -- which
in turn requires Step 3 to be implemented and cross-checked against Step 2
first (see above).

## Which amplitude is the Goal

`A(1^- 2^- 3^- 4^+ 5^+ 6^+)` -- the simplest 6-point amplitude that is not MHV
(three minus helicities among six gluons), hence not reachable by the
Parke-Taylor formula alone. This is the first genuinely new check that BCFW
has to pass.
