# Learning a concept from data: what has been done (study note, 2026-11-30)

The question: given data, find the operator they obey (the concept), when the operator is built from
operators already known. Below, each line of work in our terms; what was read is stated for each.
Every reference is in `references.bib` with a note; none of the new ones is cited in the paper yet,
except Peter–Plonka, Ramsay–Silverman and the three by Calogero and co-authors.

## 1. The same problem, solved in special cases

| Line | What is known | What is found | From how much data | Read |
|---|---|---|---|---|
| **Prony's method** and its operator form (Peter & Plonka 2013; Stampfer & Plonka 2020; Keller 2021) | one linear operator A (shift, derivative, dilation, Sturm–Liouville) | the polynomial of A that carries the function to zero; equivalently the M eigenfunctions it is made of | about 2M values, chosen to suit A | abstracts, introduction |
| **Principal differential analysis** (Ramsay 1996; Ramsay & Silverman 2005, ch. 19, 21) | the derivative | the linear differential operator, with constant or varying coefficients, that carries a set of curves to zero, by least squares; then smoothing with that operator in place of the second derivative | a set of smooth curves and their derivatives | excerpts |
| **Hamiltonian from one eigenstate** (Qi & Ranard 2019; Bairey, Arad & Lindner 2019) | a list of local terms L_i | the coefficients c_i of H = Σ c_i L_i, as the zero direction of the correlation matrix of the terms in the state | one eigenstate; measurements linear in the size of the system | abstracts, introduction |
| **Equation discovery** (SINDy, Brunton et al. 2016; PDE-FIND, Rudy et al. 2017) | a library of candidate terms (derivatives, products, the coordinate) | the few terms of the evolution equation, by sparse regression of the time derivative on the library | a trajectory or a field in space and time | abstract, excerpts |
| **The Koopman generator** (Klus et al. 2020, gEDMD; Mauroy & Goncalves; Kaiser, Kutz & Brunton) | a dictionary of functions of the state | the matrix of the generator of the evolution on the dictionary; SINDy is a special case | pairs of states and their rates of change | abstract, introduction |
| **Guessing in computer algebra** (Salvy & Zimmermann 1994, gfun; Zeilberger 1990) | the derivative and the coordinate | a linear differential equation or recurrence with polynomial coefficients, from the first terms of a series | exact terms, no noise | package documentation |
| **Multiscale expansions** (Calogero & Eckhaus 1987; Calogero 1991; Calogero, Degasperis & Ji 2000) | — | which few model equations large classes of equations reduce to; an order among the terms | (theory, not data) | summary only |

## 2. What these have in common, in our words

1. **The unknown is never a free matrix.** It is a combination, with a few unknown numbers, of
   operators that are already known: powers of one operator (Prony), derivatives with coefficient
   functions (principal differential analysis), local terms (Hamiltonian learning), a library
   (equation discovery). This is Eq. 18 of our draft.
2. **The numbers are found as the direction that the data carry to zero**: the null vector of a
   Hankel matrix (Prony), of a matrix of derivatives (principal differential analysis), of a
   correlation matrix (Hamiltonian learning). Our first two checks do exactly this.
3. **The count of data follows the count of numbers, not the size of the space.** Qi and Ranard say
   it in the terms we need: the space of local Hamiltonians has polynomial dimension, the space of
   states exponential.
4. **An equation with enough initial values is an exact representation of its solution**, and
   sums and products of solutions obey equations that can be computed (gfun). This is "a concept and
   one value", and "concepts compose", as a working tool of computer algebra for thirty years.
5. Qi and Ranard note in passing that **for H = p² + V(x) one eigenfunction determines V up to a
   constant**: the structure the user proposes.

## 3. What none of them does (as far as read)

- **The data are taken as given functions.** None has a record with a background, a context to be
  taken out first, and frames to be undone; none places the operator inside one evidence with them.
- **Noise.** Prony and guessing are exact methods; with noise the plain least direction is biased
  (our second check shows it; the remedies in that literature are the matrix pencil, ESPRIT,
  total least squares). Principal differential analysis needs derivatives of smoothed data.
- **Scattered samples.** Almost all assume consecutive values, a grid, or whole curves.
- **The answer to a new sample by alignment**, and the use of what was learned for the next concept.
- **The law of the samples** against a learner that keeps the data.

## 4. Questions to settle before the theory is written

1. *Which known operators, and to what order.* The proposal on the table: the symmetries first
   (first order in p), then p² + V(q) with V of low degree, then products of such concepts; the
   multiscale expansions give the order.
2. *The potential is a function.* In several variables a generic V(q) costs as much as a generic
   function. A concept needs V to be simple: of low degree, or a function of few combinations of
   the coordinates, or a sum of terms of few variables each.
3. *From the least direction to the evidence.* The least direction is the limit of small noise;
   the evidence of Section 3.4 should give its replacement, with the bias removed.
4. *Scattered samples.* Without consecutive values there are no differences to take; the operator
   then has to be fitted through its solutions (as our earlier tests did, by a search), or the
   stream has to supply the order.
5. *The two sides of a concept.* How one set of numbers gives the generator on the records and on
   the response.

## 5. Still unread

Inverse spectral and inverse scattering theory (the potential from spectral data); the matrix
pencil and ESPRIT literature for noise; Mourrain on several variables; Heckman & Ramsay 2000 on
smoothing with a learned operator; the full texts of everything in the table.

## 6. Invariants, and the Lax pair (discussion of 2026-11-30, after the user's questions)

**The structure agreed.** A bulk of concepts that everyone learns without a teacher, the symmetries
and the quadratic form made of them, g^{ab} p_a p_b; and what is specific, a potential V(q), to be
found by the evidence. The evidence deals with the noise and chooses among families of potentials;
it still needs the families (degree, number of variables) to choose from.

**What an invariant is for us.**
1. *The invariant of an orbit is the context; the position on the orbit is the frame.* For the sine,
   ω²F² + F'² does not change along the orbit: it says which orbit, not where on it. This is the
   split of mechanics into actions and angles.
2. *The invariant quadratic form makes the generator a symmetry.* In the metric g = diag(ω², 1) the
   generator of the sine changes sign under the adjoint. A concept whose generator has an invariant
   form is a rotation in that metric, and for rotations the posterior over the frame and the
   evidence are in closed form (Cohen & Welling 2014). Finding the invariant form is thus also a way
   to make the alignment explicit.
3. *An invariant is a test of a concept, and a way to find one without labels.* Along a stream the
   context changes slowly and the frame fast; a quantity that stays constant along the stream is an
   invariant, and the generators that leave it unchanged are the concepts. (Related, unread: slow
   feature analysis; "conservation laws from data", Kaiser, Kutz & Brunton; the Noether current of
   Dehmamy et al. 2021.)
4. Along the coordinate, when V depends on it, the energy is not conserved but the Wronskian of two
   solutions is (in quantum mechanics, the probability current of a stationary state).
The reading of a conserved norm as a probability, as in quantum mechanics, is not something our
equations give as they stand: our probabilities are posteriors, an exponential of the squared match,
which is linear in the squared match only for a weak signal. Kept as a speculation.

**The Lax pair.** Lax 1968: a pair of linear operators, L (which the function obeys with an
eigenvalue) and M (which moves it), such that dL/ds = [M, L]; then the eigenvalues of L do not
change along s. Read in our terms:
- L is the concept, M a generator of frames, and the equation says that the frame moves the
  concept without changing what it is: its spectrum. Eq. 7 of the paper is the simplest case,
  L = p² + ω², M = p, [M, L] = 0.
- For a potential that depends on the coordinate, [p, p² + V] = V' is not zero: the shift moves the
  potential, L(s) = e^{sp} L e^{-sp} = p² + V(q - s). A sample is then the concept in a frame, and
  aligning it is finding the frame in which it obeys L. This is our Eq. 10, with the concept in the
  place of the reference record.
- The higher operators M of the hierarchy (third order for the Korteweg–de Vries equation, and so
  on) deform the potential without changing its spectrum: frames that are not rigid motions. They
  would be the "unnamed" symmetries. In the scattering data each of them is a linear phase.
- The inverse problem, the potential from the scattering data, is a LINEAR integral equation
  (Gelfand–Levitan–Marchenko): a constructive route to V, to be compared with the least direction.
To read: Gardner, Greene, Kruskal & Miura 1967; Lax 1968; a review of the inverse scattering
transform; Gelfand–Levitan and Marchenko; the factorisation method for solvable potentials
(Infeld & Hull), which lists the potentials whose functions are a representation of a small algebra.

## 7. The operator of knowledge: a first formulation (2026-11-30)

Equations of the inverse scattering transform in the standard form of the reviews (Gardner, Greene,
Kruskal & Miura 1967; Lax 1968; e.g. the review of Aktosun, arXiv:0905.4746, of which only the
outline was seen); I did not re-read a review for the constants, and state below only relations that
I checked or that do not depend on them.

**7.1 The operator.**  𝓛 = g^{ab} p_a p_b + V(q).  The first term is the bulk: the quadratic form
of the generators of the shifts, unchanged by the shifts and the rotations, [M_k, g^{ab}p_a p_b] = 0
for M_k any of their generators. The second is what is specific.

**7.2 Frames: the Lax equation.**  A frame is a flow that keeps the spectrum of 𝓛,
        d𝓛/ds_k = [M_k, 𝓛].
For the symmetries of the bulk only the potential moves: 𝓛(s) = g^{ab}p_a p_b + V(g_s^{-1} q).
CONSEQUENCE: the bulk says nothing of the frame of a sample; the frame is carried by the potential
alone. Alignment is possible only through what breaks the symmetry. For the higher operators M of a
hierarchy (in one dimension, the third-order one gives the Korteweg–de Vries equation for V) the
potential is deformed, not moved: for a potential with N bound states the N first flows move its N
structures independently, so that one algebraic structure supplies one frame for each component.

**7.3 Invariants and angles.**  The eigenvalues of 𝓛 do not change along any frame: they are what the
concept is (the context). What changes is, for each bound state ψ_n ~ c_n e^{-κ_n x}, its norming
constant: under a shift by s, c_n → c_n e^{κ_n s} (exact: it is the same function displaced), and
under the higher flows c_n is multiplied by an exponential of an odd power of κ_n times the
parameter. The logarithms of the norming constants are the angles: the frames, read linearly.

**7.4 From the spectral data back to the potential.**  The Gelfand–Levitan–Marchenko equation is a
LINEAR integral equation whose kernel is made of the spectral data (κ_n, c_n and the reflection
coefficient), and the potential is a derivative of its solution on the diagonal. For us: the route
from (context, frames) to a record, the "answer read the other way".

**7.5 Two ways in which the potential can enter.**
(a) V is the learned law: the same for every sample up to its frame; a sample obeys 𝓛(s) F = λ F.
(b) V is the RECORD, as the field is in the inverse scattering transform: 𝓛_z = -h² D² - z. Its
    eigenvalues are invariants of the record under shifts (and, in more dimensions, rotations: the
    operators of two records that differ by a rigid motion are unitarily equivalent — true in any
    dimension, with no integrability needed), and its bound states sit on the structures of the
    record. Nothing is learned: only the bulk is used.

**7.6 First look at (b)** — `check_record_as_potential.py` (ring of 200 pixels, bumps of width 4,
white background of unit variance, 1000 records):
- one bump of energy 50: the centre of the ground state gives the position of the bump with an rms
  error of 0.85 pixels (h² = 20), 0.94 (h² = 50), 1.25 (h² = 100); the matched filter WITH the true
  footprint gives 0.90; the centre of z², with no knowledge, 11 to 13. The lowest eigenvalue, the
  invariant, has a spread of 17 to 21% over the records with the background and none without.
- two bumps of energy 100 and 50 at independent positions: in 98% of the records the two lowest
  states sit one on each bump, and their centres give the two positions to 0.60 and 0.94 pixels.
So the bulk with the record as its potential ALIGNS as well as a matched filter that knows the
footprint, with no footprint, and gives one frame for each structure.
LIMITS seen or expected: the bumps must be positive (a negative one is a barrier and binds nothing);
the scale h has to be chosen (the evidence could); the background makes its own shallow states, which
is where the 2% of failures and the spread of the invariant come from; one dimension only so far.
Related work, seen only by title or from memory, to verify: the signal as the potential of a
Schrödinger operator in signal analysis; the nonlinear Fourier transform in optical communication;
reduced-order models built on approximated Lax pairs (arXiv:1211.4153).

**7.7 What this suggests for the scheme.**  The alignment with the known concepts (the first step of
the game) might need no reference density to be learned: the bulk operator with the record as its
potential supplies frames and invariants directly. The new concept would then be what relates those
invariants and frames to the response. Not derived; to be discussed.

## 8. After the draft of 2026-11-30 (Section 3.5 of the paper)

- Verified: Laleg-Kirati, Crépeau & Sorine 2013, "Semi-classical signal analysis": the signal as the potential of −h² d²/dx² − y, its negative eigenvalues and squared eigenfunctions used to
  represent and denoise pulse-shaped signals (and images, arXiv:1409.3720). So the second way of 7.5 exists as a method of signal analysis; I have not seen it used to align records or inside
  a learning scheme. They cite Calogero & Degasperis, Spectral Transform and Solitons (1982).
- Derived for the paper: the operator −b² g^{ab} p_a p_b − ℓ(q) is the generator of the evidence of a stream whose frame persists; its lowest eigenfunction is the posterior of the frame given
  the past, its square the posterior given past and future, and minus its lowest eigenvalue the evidence per unit time. To verify and cite: Feynman–Kac, the Zakai equation of filtering.
- Derived and checked: to first order in the background, the centre of the lowest eigenfunction reads the frame with variance σ²∫χ², never below the bound of a matched filter and equal to it
  when χ ∝ ∂z̄.
