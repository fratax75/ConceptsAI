# The operator of the evidence and what physics already knows about it (study note, 2026-12-01)

The question (user): the product of Eq. 21, pi_{t+1} = e^{ell(z_{t+1}, s)} e^{D p p} pi_t, with its eigenvalues (Eq. 24) and its Lax form (Eq. 26) — has it been studied, under what
names, and what can we take? What was read is stated for each entry (R = review or paper read in part; A = abstract or excerpts; M = from memory, not verified).

## 0. ALL THE FINDINGS IN ONE PAGE (read this first; details in the numbered sections)

A. WHAT OUR OPERATOR IS. Eq. 21 with records that change is the stochastic heat equation = the partition function of a directed polymer in a random medium (path = the frame, medium =
   the records) = KPZ for the logarithm; in filtering, the equation of Zakai; as a sum over paths, the formula of Feynman and Kac. [sections 1, 8]
B. THE RECORD THAT IS HELD (our Eqs. 23–26) is the tilted operator of large deviations: leading eigenvalue = cumulant generating function = evidence per sample; left × right
   eigenfunction = the walk of the frame given the records (the driven process); the symmetric form is a gauge (Doob) transformation; a variational formula = our self-consistent
   evidence. [4]
C. HOW WELL A FRAME IS FOLLOWED, for a point structure in white noise, by the number d of frame parameters:
   d = 1: always; no threshold. Error finite at any strength; a plateau time ~ sigma^4 nu/(eps_S eps_T^3); entropy of the posterior -> 1 + gamma_E + ln 2 - ln c, with c the
          information (KL divergence) per sample; if the information per sample decays faster than t^{-1/2} the frame is lost. [5, 5c]
   d = 2: with the true model, always, but over a length exp(16 pi D/Delta^2); an OVERCONFIDENT learner fails: sharp and wrong. [5d]
   d = 3: three phases — followed; spread (underconfident or too little information); sharp and wrong (overconfident) — meeting on the line of the true model, at the weak/strong
          disorder threshold of the polymer. [5d, 3]
   Trees (many dimensions): a first-order, all-or-nothing transition at eps/sigma = sqrt(2 ln k). [5]  Chaotic dynamics: a transition in the entropy of the posterior. [5b]
D. THE TRUE MODEL IS PROTECTED: Bayes-optimal inference sits on the line of Nishimori (teacher = one more replica; replicas at n -> 1; no glassy phase), cannot be beaten by any
   misspecified model, and a learner that scans what it assumes can tell from its own posterior when it has locked on. Averages over records WITH a structure = averages over
   background alone weighted by the evidence. [5, 5c, 5d]
E. BACKGROUND ALONE. With d = 1 or 2 a long stream of pure background localises the posterior (strong disorder at any strength); log-evidence fluctuates as t^{1/3} (Tracy–Widom),
   the path wanders as t^{2/3}. The probability that background alone gives a large log-evidence H falls as exp(-(4/3) H^{3/2}/sqrt T), and the background that does it is a SOLITON,
   a sech^2 well of width H^{-1/2}. [2, 3, 6a']
F. WHERE THE NONLINEAR SCHRODINGER EQUATION AND THE LAX PAIR ARE. (i) The replicas of the evidence obey the attractive Lieb–Liniger model = quantum NLS, solved by the Bethe ansatz;
   its bound states are quantum solitons. (ii) The most probable history under a quadratic cost on the potential is the {P, Q} system = NLS in imaginary time, with the Lax pair of
   Zakharov and Shabat; solved by inverse scattering through Fredholm determinants built on two linear heat solutions (forward, backward); solitons = finite rank. (iii) OUR OWN
   RESULT: by Eq. 26 the potential that maximises the evidence under a quadratic cost is proportional to the posterior, and is their standing soliton (Eq. 34). [2, 6a', 6b, 6c]
G. KOOPMAN AND ARNOLDI: the other side of the same duality (functions of the state instead of probabilities), without the weight of the records; their eigenvalues are rates, ours
   an evidence. The "emergence of an eigenvalue" is a phase transition for us only from three frame parameters on. [7]
H. WHAT NONE OF THIS LITERATURE HAS: a structure with a shape; a structure that is learned; generators other than a position; a response; the second step. That is where the paper
   adds.

I. (2026-12-03) BEYOND ONE PRODUCT. Inside a structure the mean field that does not depend on the axes is a Gaussian packet (= the Kalman filter); across structures the posterior
   is a SUM of packets weighted by their evidences (Mézard–Parisi's states; the sum-of-Gaussians filter; mixtures of mean fields). A mean field is exact for many frame parameters
   when the record ties each to many others. A background alone makes packets by chance: the tail of Lifshitz, whose instanton is our soliton; power 2 - d/2 of the invariant;
   on a tree, the "ghosts" of Yuille & Coughlan. [3c, 3d, 5g; equation check 17]

## 1. The exact dictionary

Our equation, with the records changing from sample to sample:
    pi_{t+1}(s) = e^{ell_t(s)} [e^{D p^2} pi_t](s)        continuum form:  d pi/dt = D d^2 pi/ds^2 + ell(s, t) pi .
This is the STOCHASTIC HEAT EQUATION with a multiplicative potential. Three equivalent readings, all standard:
 (i)  Feynman–Kac: pi is the sum over the paths of a Brownian particle (our frame), each weighted by the exponential of the potential summed along it.
 (ii) DIRECTED POLYMER IN A RANDOM MEDIUM: the path is a polymer directed along t, its elastic energy is the step (our D), its potential energy is -ell; pi is its partition
      function Z and ln pi its (minus) free energy.
 (iii) KARDAR–PARISI–ZHANG: with h = ln pi (the transformation of Cole and Hopf),  dh/dt = D d^2h/ds^2 + D (dh/ds)^2 + ell(s, t).
So:  our pi_t = Z;  our LOG-EVIDENCE ln p(z_{1:t}) = the free energy of the polymer = the height of a KPZ interface;  our posterior of the frame = the Gibbs measure of the end point of the
polymer;  our D = temperature over stiffness;  the strength of ell = the inverse temperature (the disorder).
Sources: Kardar, Parisi & Zhang, PRL 56, 889 (1986) [A: the paper itself maps the growth equation to Burgers and to the random directed polymer]; Corwin, "The KPZ equation and universality
class" (arXiv:1106.1596) [A]; Spohn (arXiv:1601.00499, 1909.09403) [A]; Le Doussal's 2025 overview of the KPZ paper (arXiv:2507.08341) [A]; Wiese's review of disordered elastic systems
(arXiv:1312.7156, sect. 4) [A].

## 1b. READ IN FULL (2026-12-01): Kardar, Parisi & Zhang, "Dynamic scaling of growing interfaces", Phys. Rev. Lett. 56, 889–892 (1986)

- THE EQUATION: dh/dt = nu lap h + (lambda/2)(grad h)^2 + eta, eta white of strength 2D; "the simplest nonlinear, local" equation of a growing surface; higher terms irrelevant.
  It is unchanged by a shift of h and by a tilt (h -> h + a.x, x -> x + lambda a t).
- THE TWO MAPPINGS. W = exp[(lambda/2 nu) h] gives dW/dt = nu lap W + (lambda/2 nu) eta W, "a diffusion equation in a time-dependent random potential": W is "the sum of
  Boltzmann weights for all static configurations of a directed polymer" from (0, 0) to (x, t). And v = -grad h gives the equation of Burgers.
- WITHOUT NOISE the equation is solved exactly (the same exponential transformation): at long times the surface is made of PARABOLOIDS joined along kinks of the slope (the
  shocks of Burgers); "the larger parabolas grow at the expense of the smaller ones"; from a rough start their size grows as t^{2/3} in one dimension.
- WITH NOISE, by the dynamic renormalisation group: the coupling flows as d lambda/dl = lambda [(2 - d)/2 + K_d (2d - 3) lambda^2 / 4d]. One dimension: z = 3/2 and roughness
  1/2, EXACT (a fluctuation–dissipation theorem special to d = 1), hence width ~ t^{1/3}. TWO is the critical dimension: the coupling is marginally relevant, the strong-coupling
  behaviour out of reach of the expansion, "a large crossover regime". Three and more: the coupling is irrelevant when weak (a smooth surface, z = 2), with "the possibility of a
  phase transition to different scaling for strong enough couplings". Three classes in one equation: random deposition (h ~ t^{1/2}), the linear one of Edwards and Wilkinson,
  and the new one.
- FOR US. (1) h is our log-probability of the frame, W our pi (Eq. 21), in their own words. (2) The noiseless solution is what happens to what is known of a frame BETWEEN
  records: each candidate frame is a parabola of the log-probability that widens, and the stronger candidates take over the weaker — the competition of several possible frames
  has an exact description. (3) Two frame parameters is the marginal case: this is where the exponentially long length of McCulloch & Nahum comes from.

## 1c. READ (2026-12-03): Zakai, "On the optimal filtering of diffusion processes", Z. Wahrsch. verw. Geb. 11, 230–243 (1969)

Level: the Springer PDF through the fetch tool (a digest with the equations). Kac 1949 could NOT be obtained (the AMS and JSTOR pages give only the record); it stays from memory.

- Model: state dx = a dt + b dw; observation dy = g(x) dt + d w~, the two noises independent. Goal: the law of x_t given the observed path.
- The unnormalised density phi obeys a LINEAR equation, Eq. (30) (Theorem 3): d phi = L+ phi dt + g phi dy, L+ the forward (Fokker–Planck) operator. The conditional density is
  phi divided by its integral (Eq. 17). The paper does not write the normalised (Kushner–Stratonovich) equation; it notes that the linear ones are "considerably simpler".
- The method: a reference measure mu_0 under which y is pure Brownian motion, independent of x; the weight is Lambda = exp(int g dy - (1/2) int g^2 ds) (Eq. 4); conditional
  expectations are ratios of mu_0-expectations weighted by Lambda (Eq. 5).
- Uniqueness in an L2 class for bounded g (Theorem 2). No discrete time, no examples.

**For us.** (1) Eq. 21 is Zakai's Eq. (30) one sample at a time and exact: pi is phi, L+ is D p p, and g phi dy is the record. The sentence of 3.5 is right; "unnormalised" could be
added. (2) Zakai's reference measure is our background alone, and his weight is our Eq. 29: for a Gaussian background, ln q(z - u)/q(z) = (u z - u^2/2)/sigma^2, which is g dy - g^2/2.
So "the record read through the logarithm of its ratio to the background alone" is the discrete, any-q form of the change of measure of Girsanov that Zakai uses. (3) The evidence is
the integral of phi, the expectation of Lambda under the background: the evidence against the background, which is what our loop compares.

## 1d. READ IN FULL (2026-12-03, the PDF supplied by the user): Kac, "On distributions of certain Wiener functionals", Trans. Amer. Math. Soc. 65, 1–13 (1949)

All 13 pages, read directly (page images).

**What it does.** For a Wiener path x(tau) and a function V bounded from below, the distribution sigma(alpha; t) of the functional int_0^t V(x(tau)) dtau has the double Laplace
transform (Eq. 1.2) int int exp(-u alpha - s t) d sigma dt = int psi(x) dx, with psi the fundamental solution (Green function) of (Eq. 1.3) (1/2) psi'' - (s + u V(x)) psi = 0,
psi -> 0 at infinity, |psi'| bounded, psi'(+0) - psi'(-0) = -2. "The differential equation (1.3) is quite similar to the equation of Schrödinger in quantum mechanics. In fact, the
results of this paper were strongly influenced by the derivation of Schrödinger's equation which we found in a hitherto unpublished Princeton Thesis of R. P. Feynman."

**How.** Not from the continuum: from a walk on a lattice. Steps X_j = +-1 with probability 1/2, tau = 1/n, Delta = n^(-1/2) (so Delta^2 = tau). With phi(m Delta, k tau) the
sum over the walks that end at m of exp(-u tau sum_j V(m_j Delta)) (Eq. 3.2), the recursion is (Eq. 3.3)
    phi(m Delta, k tau) = exp(-u tau V(m Delta)) [ phi((m-1) Delta, (k-1) tau) + phi((m+1) Delta, (k-1) tau) ] / 2 ,
a step and then a multiplication at the new place. The Laplace transform in k gives a difference equation (3.6); the limit Delta -> 0 is taken by the method of Courant, Friedrichs
and Lewy (bounds 4.3, 4.5; equicontinuity; a convergent subsequence; uniqueness from 4.13–4.14). Section 5: the same psi is the Laplace transform in t of the fundamental solution
of (Eq. 5.1) d omega/dt = (1/2) omega'' - u V omega, "not pursued in a general and rigorous manner". Examples: V = x^2 (Weber's equation, Hermite functions, eigenvalues
-(n + 1/2) sqrt(2u); f(u; t) = (sech sqrt(2u) t)^(1/2)); V = (1 + sign x)/2 (the arcsine law, sigma = (2/pi) arcsin sqrt(alpha/t)).

**For us.**
1. Eq. (3.3) IS our Eq. 21 for a record that is held and a step of +-1: pi_{t+1} = e^{ell} e^{D p p} pi_t with ell = -u tau V. Kac has the same order of the two factors (the step,
   then the record at the new frame), which is the order that our Eq. 19 fixes (equation check, section 1). So the citation after Eq. 21 is exact, not only in spirit, and the
   formula was first obtained in our discrete form.
2. His limit tau -> 0 with Delta^2 = tau and the exponent u tau V is our limit of small samples: the record of one sample of order tau, the step of order tau, at a given ratio.
3. V bounded from below = our ell bounded from above: the evidence of one sample is finite.
4. His first example is our parabola: the eigenfunctions of Hermite and the spectrum (n + 1/2) sqrt(2u) are those of Eq. 28 at the second degree; (sech)^(1/2) is the evidence
   of a stretch of length t for that record, e^{lambda_0 t} at large t with lambda_0 = -sqrt(2u)/2.
5. What he computes is the generating function of the cumulants of the sum of ell along the walk: the object of Chetrite and Touchette (section 4b), forty years earlier.

**Proposal (awaiting decision).** In 3.5 after "the formula of Feynman and Kac": "which Kac obtained from this recursion, a step and then a multiplication, for a walk on a lattice".

## 2. What is known exactly in one dimension of the frame (one frame parameter)

- The free energy (our log-evidence) grows linearly in t with fluctuations of order t^{1/3}, not t^{1/2}, and the polymer (the most probable path of the frame) wanders as t^{2/3}, not
  t^{1/2}: the path is pinned by the disorder, "strong disorder" at every temperature in 1+1 dimensions. The distribution of the fluctuations is that of Tracy and Widom, the largest
  eigenvalue of a random matrix. [Calabrese, Le Doussal & Rosso, arXiv:1002.4560, A; Dotsenko, J. Stat. Mech. P07010 (2010), arXiv:1004.4455, A; Corwin's review, A]
- HOW it is solved — the point of contact with the user's programme. The n-th moment of the partition function (n replicas of the path) evolves with the Hamiltonian of Lieb and Liniger,
      H_n = - sum_j d^2/dx_j^2 - c sum_{i<j} delta(x_i - x_j),
  n bosons on a line attracting each other at contact. This is the QUANTUM NONLINEAR SCHRODINGER equation, integrable, solved by the Bethe ansatz (Kardar 1987; Brunet & Derrida,
  cond-mat/0005352, 0005355; Calabrese et al.; Dotsenko; Prolhac & Spohn, arXiv:1011.4014). Its bound states of n particles (the "strings") are the quantum solitons, and they dominate
  the moments. So the nonlinear Schrodinger equation and its integrability enter our problem exactly, at the level of the replicas of the frame: the replicas of the evidence attract each
  other because they see the same records.

## 2b. READ IN FULL (2026-12-01): Calabrese, Le Doussal & Rosso, "Free-energy distribution of the directed polymer at high temperature", EPL 90, 20002 (2010), arXiv:1002.4560

- THE MODEL WITH A POTENTIAL THAT HAS A SHAPE. The polymer sees a Gaussian random potential V(x, t) with correlator delta(t - t') R(x - x'), R of finite range r_f. After
  replicas and the formula of Feynman and Kac, the average of a product of n partition functions evolves with
        H_n = -(T/2 kappa) sum_i d^2/dx_i^2 - (1/2T^2) sum_{ij} R(x_i - x_j) :
  THE REPLICAS ATTRACT EACH OTHER WITH THE CORRELATOR OF THE POTENTIAL. For us: two copies of the frame, seeing the same records, attract through the correlation of ell between
  two frames — for a structure with a shape, the autocorrelation of its footprint; for a white background read at a point, a delta.
- WHEN THE POINT MODEL IS ENOUGH. In the variables x = T^3 x~/kappa, t = 2 T^5 t~/kappa the model becomes, at high temperature, that of Lieb and Liniger (a delta attraction of
  strength c = integral of R). It holds for T above a "thermal depinning" temperature, i.e. when the scale T^3/(c kappa) is much larger than the range r_f. BELOW it, "the finite
  range of R(x) is essential" and the delta model fails (it gives a wrong amplitude at low temperature). For us: the results for a point structure (sections 5, 5c, 5d) are the
  regime in which the posterior of the frame is WIDER than the structure; when the frame is known to better than the width of the structure, the shape matters and those results do
  not carry over as they are. That second regime is ours (energy 50: uncertainty 0.8 pixel, width 4).
- THE SOLUTION. Eigenstates of n attracting bosons are sets of bound states ("strings") of m_j particles, with energy sum_j [m_j k_j^2 - c^2 m_j (m_j^2 - 1)/12]: a bound state of
  m replicas gains an energy CUBIC in m, which is the origin of the exponent 1/3. Summing over all of them: the generating function of the free energy is a Fredholm determinant,
  at any time; at long times the Tracy–Widom distribution; at short times the cumulants in powers of lambda = (c^2 t~/4)^{1/3}: the variance of ln Z starts as sqrt(2 pi)
  lambda^{3/2} ~ t^{1/2} (the linear, Edwards–Wilkinson regime) and crosses over to lambda^2 ~ t^{2/3}; negative skewness of the free energy. Checked against numerics.
- FOR US, in numbers: the log-evidence of background alone fluctuates, over a stretch of t samples, as t^{1/4} at first and t^{1/3} later (standard deviation), with the crossover
  set by lambda ~ 1, i.e. after a number of samples of order D/(gamma sigma)^4 in our variables [my conversion, to be checked].

## 3. The phase transition that this literature knows: weak and strong disorder

- Definition. With W_t the partition function divided by its average, either W_t tends to a positive limit (WEAK disorder: the path is diffusive, as if there were no potential; two
  independent paths in the same potential do not meet) or to zero (STRONG disorder: the path is localised; two paths in the same potential end at the same place with positive
  probability, the "replica overlap"). [Comets & Yoshida, Ann. Probab. 34, 1746 (2006), A; Carmona & Hu, arXiv:math/0601670, A; Comets & Cosco survey, arXiv:1805.10899, A]
- The dimension that matters is the transverse one: for us, THE NUMBER OF FRAME PARAMETERS d.
    d = 1 and d = 2: strong disorder at every strength of the potential (proved); no transition.
    d >= 3: a transition at a critical strength beta_c: weak disorder below, strong above (Imbrie & Spencer 1988; Bolthausen 1989; Comets, Shiga & Yoshida 2003). It is now proved that
    strong and "very strong" disorder coincide and that the transition is smooth [Junk & Lacoin, arXiv:2402.02562, A; Lacoin, to appear]. Review of the transitions: Zygouras,
    arXiv:2401.01757 [A].
- In our words. The "replica overlap" is the chance that two frames drawn from the posterior of the same stream coincide: how concentrated the posterior of the frame is. The
  potential of that literature is pure disorder — for us, records that hold NO structure, background alone. The theorem then says: with one or two frame parameters, a long enough
  stream of pure background localises the posterior of the frame all the same. The game "finds" a path in the background. This is the same effect that we met three times: the footprint
  that fits the background on its fine modes, the reading that falls on a spike of the background when gamma is of order one, and the bias of an alignment that averages without the
  background's term. With three or more frame parameters there is a strength below which this does not happen.

## 3b. READ (2026-12-03): Zygouras, "Directed polymers in a random environment: a review of the phase transitions", arXiv:2401.01757

Level of reading: the whole text (193 000 characters) passed in two halves through the fetch tool, which returns a digest of each half with the statements quoted; not read line by line by
me. Sections 1–3.4 and the end of 3, 4, 5, 6. What follows is what the review states, then what it means for us.

**The dictionary.** The polymer is the frame; its transverse dimension d is the number of frame parameters; the disorder omega is the record when it is background alone (no structure
planted); beta is how much the learner takes from each record (our gamma times the spread of the background); W_n, the partition function divided by its mean, is the evidence of a stream
of background alone against the learner's model, divided by its mean.

**What the review states.**
- Weak and strong disorder (Def. 3.1): W_n is a positive martingale with a limit W_inf; weak disorder if W_inf > 0, strong if W_inf = 0. beta_c is the boundary (monotone, Prop. 3.4).
- d = 1, 2: strong disorder for every beta > 0, beta_c = 0 (Thm 3.7; Carmona–Hu 2002, Comets–Shiga–Yoshida 2003). d >= 3: beta_c > 0, and beta_2 (bounded second moment) is strictly
  below it, beta_2 < beta_c (Thm 3.13; Birkner–Sun, Berger–Toninelli). For bounded disorder in d >= 3, strong and very strong disorder coincide and weak disorder holds AT beta_c
  (Thm 3.10, Junk–Lacoin 2024).
- Weak disorder: the path is diffusive, a central limit theorem holds (Thm 3.6; Comets–Yoshida 2006). Strong disorder: localisation, measured by I_n, the probability that two polymers
  in the same environment meet at time n: {W_inf = 0} = {sum I_n = infinity} (Thm 3.8); under very strong disorder finitely many favourite corridors (Bates, Bates–Chatterjee).
- Very strong disorder = free energy f(beta) = lim (1/n) ln W_n < 0. d = 1: f(beta) ~ -beta^4/6 as beta -> 0 (Nakashima 2019); d = 2: ln|f(beta)| ~ -pi/beta^2 (Berger–Lacoin 2017).
  Correlation lengths beta^-4 (d = 1) and exp(pi/beta^2) (d = 2).
- Intermediate disorder. d = 1: beta_n = b n^(-1/4) gives the stochastic heat equation du = (1/2) Laplace u + sqrt(2) b xi u (Alberts–Khanin–Quastel 2014). d = 2, the marginal
  dimension: beta_n = b sqrt(pi / ln n); for b < 1, W_n -> a log-normal, for b >= 1, W_n -> 0 (Caravenna–Sun–Zygouras 2017); at b = 1 exactly, a universal limit, the critical
  two-dimensional stochastic heat flow, neither Gaussian nor a multiplicative chaos, independent of the law of the disorder (CSZ 2023).
- Heavy tails. Three mechanisms: collective (KPZ), elitist, individual (a few largest values carry everything). For a disorder with tail u^-g, g in (1, 2): if g <= 1 + 2/d, very strong
  disorder at every beta in EVERY dimension; if g > 1 + 2/d and d >= 3, a threshold (Thm 5.6, Viveros 2021).
- Trees (Derrida–Spohn 1988) and hierarchical lattices: b < s like d = 1, b = s like d = 2, b > s like d >= 3.
- Open: equivalence of strong and very strong disorder for unbounded disorder; f'(beta) < 0 in all of strong disorder; a characterisation of the critical 2d flow.

**What it means for us.**
1. It is the theory of a learner fed background alone. Strong disorder = the learner localises its frame on nothing: its posterior follows a few corridors of the background.
   With one or two frame parameters this happens at ANY gamma; with three or more only above a threshold. The sentence of 3.6 (Following the frame) is right as it stands.
2. The price is exponentially small in two frame parameters, and this matches our own shallow-well result for a held record (equation check section 5): one parameter, lambda_0
   quadratic in the strength; two, exp(-const/strength); three, a threshold. Here for a background that changes: -beta^4/6, exp(-pi/beta^2), and a threshold. Same sequence.
3. How long before the background is read as a structure: about beta^-4 samples with one frame parameter, exp(pi/beta^2) with two. For two shifts of an image (our video) this is the
   marginal case: a learner that takes little is safe for a time exponentially long in 1/gamma^2. A usable number for the first step: it bounds the stretch of a stream over which a
   given gamma can be trusted when no structure is there.
4. Intermediate disorder in d = 1 IS our limit of small samples (gamma -> 0 with the number of samples growing as gamma^-4): its limit, the stochastic heat equation, is our
   imaginary-time Schrodinger equation with a white potential. So the limit of 3.6 is the known scaling limit, with the known scaling, 1/4.
5. I_n, two polymers in the same environment meeting, is our "two copies of the frame that see the same records attract each other" (the replica statement cited from Calabrese et al.).
6. Heavy tails: a learner that reads a heavy-tailed background linearly (l = gamma z) is in very strong disorder at every gamma and in every number of frame parameters once the tail
   is heavier than 1 + 2/d: the largest values of the background capture the frame. This is the quantitative reason for Eq. 29, l = f(z) = ln q(z - u)/q(z), which bends for heavy
   tails: the true q removes the individual regime. Our numerics with impulsive pixels (equation check section 12.3) showed the same thing.
7. Not in the review: the planted case (a structure in the record), which is Kim–Lamacraft and the monitoring papers already read.

**Proposals for the manuscript (awaiting decision).**
(a) In 3.6, Following the frame: one sentence with the numbers of item 3 — fed a background alone, a learner with one frame parameter reads a structure into it after about
    (gamma sigma)^-4 samples, with two after exp(pi/(gamma sigma)^2), with three never below a threshold [zygouras2024] (the constants are for the walk on a lattice; to be restated for D).
(b) In 3.6, The point and the scale, after "For a background with heavier tails f bends": that read linearly such a background captures the frame at any gamma and in any number of
    frame parameters when its tail is heavier than 1 + 2/d [zygouras2024].
(c) In 3.6, The point and the scale: that the limit of small samples is the intermediate disorder of the polymer, gamma falling as the power -1/4 of the number of samples, whose limit
    is the stochastic heat equation (cite Alberts–Khanin–Quastel after verifying the reference).

## 3c. Parisi 1990 (abstract only) and Mézard & Parisi 1991 (through Mézard's lectures) — 2026-12-03

- Parisi, J. Phys. France 51, 1595 (1990): the PDF is behind a paywall; abstract only: directed polymers in a two-dimensional random medium by replicas; the replica-symmetric
  predictions compared with exact results; "we suggest that replica symmetry is weakly broken also in this two dimensional model".
- Mézard & Parisi, J. Phys. I 1, 809 (1991): the PDF could not be opened; abstract: a field theory by replicas for manifolds in random media; "a variational (Hartree-Fock like) method
  which shows that replica symmetry is spontaneously broken"; a hierarchical breaking, many metastable states, the Flory exponent. Its content READ through M. Mézard, "Random systems
  and replica field theory" (Les Houches 1994, arXiv:cond-mat/9503056, whole text through the fetch tool):
  - the manifold of dimension D with N transverse components in a random potential; the directed polymer is D = 1, N the number of our frame parameters;
  - the Gaussian variational method on the replicated problem is "basically a Hartree approximation which becomes exact in the large N limit";
  - the replica-symmetric solution is wrong (not a minimum): it is a random-force problem with no metastable states;
  - with the symmetry broken, in each sample the law of the position is a weighted sum of packets, P(w) = sum_a W_a exp(-(w - w_a)^2 / 2 q_0), W_a = e^{-beta f_a}/sum, the places
    w_a drawn for each sample, the number of states of free energy below f growing as e^{rho f}: many valleys, weights that change from sample to sample;
  - the toy picture: a particle in a double well; the best single Gaussian breaks the symmetry, and the sum of the two shifted Gaussians restores it and is close to exact.

**For us.** (1) This is the frame of a learner fed a background alone (or a learner that takes too much): its posterior is a sum of packets, one on each favourable place of the
background, with weights set by their evidences — the same form as "one eigenfunction on each structure" of 3.6, but for structures that the background makes by chance. (2) A single
product (our Hartree of Eq. 38) is the wrong object when there are several valleys: the right one is one product for each structure and a sum over them, which is what 3.6 says
("structures apart from each other are each their own problem") and what the projection on the span of the guesses does (equation check, section 8). (3) Their Hartree is exact for many
transverse components: for many frame parameters a mean field of this kind becomes exact — the regime where our grid of frames is impossible and a mean field is needed anyway.
(4) With the true model there is no such breaking (the Nishimori line, section 5f): the valleys of the background lose to the structure. The breaking is the signature of a learner
whose model is not that of the data.

## 3c'. READ IN FULL (2026-12-03, the PDF supplied by the user): Parisi, "On the replica approach to random directed polymers in two dimensions", J. Phys. France 51, 1595–1606 (1990)

All 12 pages, read directly (page images).

**The model.** G_eta(x, t) = the sum over the paths from 0 to x of exp(int_0^t eta(omega(tau), tau) dtau) (Eq. 1.1) — our pi_t for a background alone; P_eta = G/int G (1.3), our
posterior of the frame given the records so far. White noise, <eta eta> = lambda delta delta (1.5). The moments <G...G> obey an imaginary-time Schrödinger equation with
H_n = sum p_i^2/2 - sum_{i,k} lambda delta(x_i - x_k) (1.7): n particles on a line that attract each other at contact. Ground state psi = exp(-lambda sum |x_i - x_k|),
E_n = lambda^2 n (1 - n^2) (1.8), "used by Kardar". No term in n^2: the fluctuations of the logarithm of the evidence grow as t^(1/3), the frame wanders as t^(2/3) (2.2–2.4).

**The symmetric theory, decoded (Section 2 — the new part).** With phi = ln G + constant, the stationary law of phi as a function of x is the Wiener measure
exp(-(1/2 lambda) int (d phi/dx)^2) (2.6), "where now x plays the role of the time": only differences of phi are defined, <(phi(x) - phi(y))^2> ~ |x - y| (2.12), and
<exp(phi(x) - phi(y))> = exp(lambda |x - y|) (2.9): "the apparent decrease of the wave function at infinity has transformed itself in an exponentially increase!". Interpolating
between the free propagator at short times and the ground state at long ones (2.13), P(x, t) = < exp(-x^2/2t + phi(x)) / int dy exp(-y^2/2t + phi(y)) > (2.17), concentrated at
x_M ~ t^(2/3) (2.18). The spread between two copies, Delta_eta = int P(x) P(y) (x - y)^2, has <Delta> ~ t (2.21) and a tail d Delta / Delta^(5/4) up to t^(4/3) (2.23): "the
linear increase ... is due to rare events ... where Delta = O(t^(4/3)); these events [have] small probability proportional to t^(-1/3)". Appendix I: the derivation, from the
probability that a Brownian path has two distant maxima nearly equal, checked on 10^5 paths. Section 3: the same from the stirred equation of Burgers,
d phi/dt = (1/2) phi'' + (1/2) phi'^2 + eta (3.2), of which (2.6) is the stationary law.

**The weak breaking (Section 4).** n/m groups of m particles: energy for each particle (1 - m^2) (4.1); at n = 0 the symmetric choice m = 0 wins, but only quadratically. With a
coupling eps between two groups of n/2 (4.7), i.e. two copies of the polymer with d G/dt = (... - eps delta(x_1 - x_2) + eta) G (4.10): the overlap is q_M = lambda^2 on one side
of eps = 0 and q_m = 0 on the other (4.9), "replica symmetry is broken. The breaking is extremely weak". The picture: "configurations with two well separated nearly equal peaks
in G_eta(x) are possible with a probability which vanishes slowly (as 1/t^(1/3)); these configurations become dominant as soon as eps is negative." Appendix II: the Green
function of the n-body problem as contour integrals. Reference 14: Calogero & Degasperis, Phys. Rev. A 11, 265 (1975).

**For us.**
1. Eq. (2.17) is a closed model of the posterior of a learner fed a background alone, along a stream with one frame parameter: a Gaussian that widens as t, times the exponential
   of a Brownian path in the frame. The packets of chance are the highest points of that path under the parabola. Usable as it stands for the paragraph "A sum of packets".
2. One packet nearly always; two, far apart, with probability t^(-1/3), and those stretches carry the average. In the words of the equation check, section 18.3: the state is
   pure in a typical stretch and mixed in a fraction t^(-1/3) of them. This is the precise meaning of "weakly broken", and it agrees with Mézard 1990 (section 3d).
3. The attraction between the replicas is at contact because the background is white; for a structure with a width it has the range of the structure (Calabrese et al., 2b).
4. Calogero & Degasperis (record and abstract verified, not read): the Hartree solution of this n-body problem is the soliton of the nonlinear Schrödinger equation. So the
   closure of our Section 3.6, the potential proportional to the posterior, is the Hartree mean field over the REPLICAS — a different Hartree from Eq. 38, which is over the
   coordinates of the frame. It is right for many replicas, i.e. for the large values of the evidence (the tail), which is where the soliton appears in Krajenbrink & Le Doussal and
   in the tail of Lifshitz.
5. The user's judgement before reading ("very old and I think nothing new on it"): true of the method; items 1 and 2 are still worth having, and 4 is a link we did not have.

## 3c″. READ IN FULL (2026-12-04, the PDF supplied by the user): Mézard & Parisi, "Replica field theory for random manifolds", J. Phys. I France 1, 809–836 (1991)

All 28 pages, read directly (page images). What section 3c took from Mézard's lectures stands; this adds the equations.

**The model (Section 2).** A manifold of D internal dimensions with N transverse components omega(x): h = (1/2) int (d omega/dx)^2 + int V(x, omega(x)) (2.1); V Gaussian,
V(x,omega) V(x',omega') = -delta(x - x') N f((omega - omega')^2/N) (2.3), f a power law of exponent 1 - gamma at large argument (2.4). The directed polymer is D = 1; with local
disorder gamma = 1 + N/2. Flory: zeta_F = (4 - D)/(2(1 + gamma)) (2.12); for D = N = 1 it gives 3/5 where the exact value is 2/3.

**Replicas and the variational method (Section 3).** After the average the replicas attract: + (beta/2) sum_ab int N f((omega_a - omega_b)^2/N) (3.2). Trial Hamiltonian: quadratic,
with an n x n matrix sigma_ab between the replicas (3.4); the variational free energy (3.5, 3.7); stationarity sigma_ab = 2 beta f^'((1/beta) int dk [G_aa + G_bb - 2 G_ab]) (3.12),
G = ((k^2 + mu) - sigma)^-1 (3.6). "G is the variational Ansatz for the full propagator ... sigma is the corresponding self energy ... a sum of tadpole graphs ... This is basically
the Hartree–Fock approximation." Section 3.3: "the Hartree–Fock approximation becomes exact when the number N of components of the field is large", shown with the auxiliary fields
r_ab(x) = omega_a(x) . omega_b(x) / N and a saddle point (3.13–3.16); the effective f^ of (3.8) becomes f at large N.

**Symmetric solution and its stability (Section 4).** zeta_RS = (4 - D)/2 for 2 < D < 4, (2 - D)/2 for D < 2 (4.5). The replicon eigenvalue (4.8, 4.9): the symmetric saddle is
unstable when chi_F = (2 + gamma (D - 2))/(1 + gamma) > 0 and stable when chi_F < 0.

**Broken symmetry (Section 5).** chi_F > 0 (long-range disorder): continuous breaking, [sigma](u) = A u^(2/chi_F) up to a break point (5.11), which gives the Flory exponent
(5.15). chi_F < 0 (short range: D < 2 and gamma > 2/(2 - D)): ONE step, and only above a critical beta_c (5.23); u_c = (beta/beta_c)^(-(2-D)/(4-D)) (5.24); zeta = (2 - D)/2 (5.25),
as in the symmetric solution, but "the whole structure of states is absent in the replica symmetric solution". For the polymer (D = 1, gamma = 1 + N/2) "the above one step r.s.b.
is supposed to apply whenever N > N_c = 2 (within the Gaussian approximation only ...), and it is supposed to be exact when N -> infinity", in agreement with the Bethe lattice.

**What it means in one sample (Section 6).** For one step: draw omega_0 (Gaussian, q_0); then states alpha with centres omega_alpha (Gaussian around omega_0, q_1 - q_0) and
weights W_alpha = exp(-beta f_alpha)/sum (6.7), the f_alpha independent with the density exp(rho (f - f_s)), rho = beta u_c (6.8, a Poisson process, Ruelle); then
P(omega) = sum_alpha W_alpha N(omega - omega_alpha; q~ - q_1) (6.9). Two steps: clusters of states (6.10–6.14). The susceptibility (6.15) and its fluctuations from sample to
sample (6.16), which exist only with broken symmetry. For the short-range case (6.22): around each state the fluctuations "remain bounded (because of the presence of the mass term
Sigma_1)"; the states themselves wander. With continuous breaking: "one sample every l^(chi_F) will be such that two of the clusters free energies ... will be essentially equal",
and these dominate the moments (6.31) — the t^(-1/3) of Parisi 1990 and Mézard 1990. Appendix III: sum_alpha W_alpha^2 averages to 1 - m, m the size of the blocks (= u_c).

**Section 7.** The polymer as dZ/dt = Lap Z + V Z (7.1), psi = Z/int Z (7.3): "the problem is to find the probability distribution of psi(x,t)", a functional P_t[phi]; in one
dimension with white noise exp(-int (d ln phi/dx)^2) is exact at long times (7.5) [Parisi 1990, 2.6]; the Ansatz with broken symmetry gives families of such functionals and
"becomes exact when the dimension of the space goes to infinity". For D = N = 1 the method gives 3/5: "a numerical result for zeta which is not correct, but with apparently the
correct physical picture".

**For us.**
1. (7.1) and (7.3) are our pi_t and the posterior of the frame given the records so far. Their question — the law of the posterior over the media — is ours for a learner fed a
   background.
2. Their mean field is a GAUSSIAN one, for the paths, with the replicas; ours (Eq. 37 with Eq. 38) is for the record in hand, with a profile that is not assumed. Theirs is the
   Gaussian case of ours, plus the sum over states. Nothing to correct in the text.
3. N_c = 2: with more than two frame parameters there is a threshold in what a learner takes from each record, below which a background makes no packets of chance; with one or two
   there is none. This is the threshold between weak and strong disorder (Zygouras, 3b) seen from the low-temperature side.
4. The average purity of the state, sum W^2, is 1 - u_c = 1 - (beta_c/beta)^(1/3) for the polymer: the measure of how mixed the state is (equation check 18.3) is the order
   parameter of their solution.
5. Inside a state a bounded packet around a path; across states, weights with an exponential density of free energies. The mixture of packets of "Several structures", for a
   stream.
6. The limit they state: right picture, wrong exponent, when the transverse components are few. A reason for a profile that is not Gaussian.

## 3d. READ (2026-12-03): Alberts, Khanin & Quastel 2014; Mézard 1990; and the tail of Lifshitz (Halperin–Lax, Zittartz–Langer, Yaida)

**Alberts, Khanin & Quastel, "The intermediate disorder regime for directed polymers in dimension 1+1", Ann. Probab. 42, 1212–1256 (2014), arXiv:1202.4398.** Through the fetch tool
(digest with theorem numbers). beta_n = beta n^(-1/4), space scaled by n^(1/2). Thm 2.1: the partition function converges in law to Z_{sqrt2 beta}, the chaos solution of
d_t Z = (1/2) d_xx Z + beta W Z (W white in space and time) at the coupling sqrt2 beta, the sqrt2 from the periodicity of the simple walk; two moments of the disorder suffice
(exponential moments for the unmodified weights); "universal and does not depend on the law of the disorder". Thm 2.2: the law of the endpoint tends to a random absolutely
continuous measure (no localisation, no self-averaging). Thm 2.7: the four-parameter field, the transition probabilities Z(s,y;t,x) Z(t,x;1,*) / Z. The one-point marginals
interpolate between a Gaussian (beta -> 0) and Tracy–Widom (beta -> infinity). For alpha > 1/4 in beta n^(-alpha): weak disorder; conjectured exponents for alpha < 1/4.
*For us.* (1) The limit object is exactly d_tau pi = D p^2 pi + ell pi with ell white: our leading term for a background that changes. (2) The transition probabilities are
pi_t beta_t / p(z): our posterior given all the records. (3) The scaling is theirs, not ours: at a given step, gamma ~ n^(-1/4); our limit of small samples takes gamma and D small
together for a record that is HELD. In one frame parameter the time at which a changing background matters is D/(gamma sigma)^4 (frames in units of their spacing), from the
scaling of the equation. KEYED IN (3.6, The point and the scale), with this distinction.

**Mézard, "On the glassy nature of random directed polymers in two dimensions", J. Phys. France 51, 1831 (1990).** Through the fetch tool (the author's PDF; digest). Found while
looking for Parisi 1990, of which it is the companion. Two copies of the polymer in the same medium: overlap about 0.87 at beta = 7; "the system is unstable versus an arbitrary
weak repulsion of the two copies", q(eps t^omega) with omega about 1/3. A transverse field on the endpoint: in each sample the mean position is flat on plateaus and JUMPS at
sample-dependent fields; the average susceptibility grows as t because of rare samples. The picture: pure states with free energies t F + O(t^omega); in a typical sample one
state dominates, in a fraction of order t^(-1/3) of the samples two nearly degenerate states far apart compete; "very similar to a spin glass phase". On Parisi's replica analysis
(n bosons with an attractive delta interaction, Bethe ansatz): the endpoint distribution needs states made of two groups of n/2 particles, i.e. the symmetry of the replicas must
be broken to describe these effects.
*For us.* This is the sum of packets along a stream, for a background alone or a learner that takes too much: usually one path of chance holds the weight; in a fraction t^(-1/3)
of the stretches two do, and the frame jumps from one to the other under a small change of what is assumed. It is the quantitative form of "sharp and wrong", and of why such a
posterior is not stable. The user's judgement of Parisi 1990 ("nothing new on it") is consistent with this: the content that matters for us is here and in Mézard–Parisi 1991.

**The tail of Lifshitz for a white potential.** Halperin & Lax, Phys. Rev. 148, 722 (1966) and Zittartz & Langer, Phys. Rev. 148, 741 (1966): NOT READ; their results as quoted in
two papers read through the fetch tool: arXiv:2212.00633 (Halperin–Lax's variational wave function in one dimension is sqrt(kappa/2)/cosh(kappa x), Eq. 68; the exact integrated
density 1/(2^(1/3) pi^2 (Ai^2 + Bi^2)), Eq. 73; tail exp(-(4/3) sqrt(2 hbar^2/m) |E|^(3/2)/S^2)) and Yaida, "Instanton calculus of Lifshitz tails", Phys. Rev. B 93, 075120 (2016),
arXiv:1205.0005 (first 100 000 characters): delta-correlated Gaussian potential in d dimensions, rho(E) ~ A(E) exp(-a_d/g(E)), g(E) = gamma |E|^(d/2-2) (2m/hbar^2)^(d/2), i.e.
the exponent |E|^(2-d/2), for d < 4 (Eqs. 14, 22); the saddle V_0 = E f^2, f'' + ((d-1)/r) f' - f + f^3 = 0 (Eq. 12); d translational zero modes.
*For us.* (1) The most probable potential with a given leading eigenvalue is our soliton of "A potential found from the evidence": the same closure (potential proportional to
psi^2), found in 1966. So the soliton of 3.6 is the INSTANTON of the tail of Lifshitz; in the weak-noise theory of KPZ (Krajenbrink & Le Doussal) it is the same object for a
potential that changes. (2) In our units the number of eigenvalues above lambda for each unit of the frame falls as exp(-(8/3) sqrt(D) lambda^(3/2)/W), W = gamma^2 sigma^2 times
the spacing of the frames. CHECKED by us on 400 backgrounds (check_packets.py, part D): counted against the exact formula to a few per cent. (3) With d frame parameters the
power of lambda is 2 - d/2: 3/2, 1, 1/2. More frame parameters: structures of chance are less rare at a given invariant. (4) This gives the criterion for a held record: a
structure holds the frame when its invariant is above the largest invariant of chance over the frames allowed (equation check, section 17.4). KEYED IN (3.6, A sum of packets).

## 2c. READ IN FULL (2026-12-04, the PDF supplied by the user): Calogero & Degasperis, "Comparison between the exact and Hartree solutions of a one-dimensional many-body problem", Phys. Rev. A 11, 265–269 (1975)

The text of all five pages. H = -sum d^2/dx_i^2 - g sum_{i<j} delta(x_i - x_j), g > 0, hbar^2/2m = 1 (Eq. 1). Exact ground state: the one bound state of N particles,
psi = C exp(-(g/4) sum_{i<j} |x_i - x_j|) (2), E_N = -(1/48) g^2 N (N^2 - 1) (9), density in closed form (6), tending at large N to (1/8) g N^2 / cosh^2(g N x / 4) with
corrections of order 1/N (7); central density (1/4) g N^2 (N-1)/(2N-3) (8). "The system collapses to a (linear) volume of order 1/gN." Hartree: trial function a product of
phi(x_i) (11), not invariant under translations, "a well-known difficulty"; with the Hamiltonian of the centre of mass subtracted the equation is
-((N-1)/N) phi'' - (N-1) g |phi|^2 phi = eps phi (12), solved by phi = (gN/8)^(1/2) / cosh(g N x / 4) (15), E^H = -(1/48)(gN)^2 (N-1) = E_N N/(N+1) (17), density
(1/8) g N^2 / cosh^2 (18). Without the subtraction: E = E_N (N-1)/(N+1), the argument of the cosh with N - 1 (20, 21). "All Hartree results coincide with the exact ones in the
limit of large N ... while they may be quite off the mark for small N; this ... may be largely traced to the non-translation-invariant character of the Hartree many-particle wave
function." Appendix B: the solution of (12) is real and unique up to a shift.
*For us.* (1) The copies are the replicas of the evidence in a white background (Parisi 1990, whose reference 14 this is). Our closure D psi'' + g psi^3 = lambda psi is (12)
with g_ours = (N-1) g: kappa = g_ours/4D, as in the text. (2) Hartree over the replicas is exact for many replicas, i.e. for the high moments of the evidence, its tail; it is at its
worst at N -> 0, the typical evidence. The soliton of the closure is how a background gives a LARGE evidence (the optimal fluctuation; the tail of Lifshitz, 3d), not what it
typically does. (3) Their difficulty with translations is our frame: the packet has a place, the exact state none; the evidence leaves the place free. (4) Cited in 3.5 with the
clause "and they agree when the copies are many".

## 3f. READ IN FULL (2026-12-04, the PDF supplied by the user): Derrida & Spohn, "Polymers on disordered trees, spin glasses, and traveling waves", J. Stat. Phys. 51, 817–840 (1988); and Junk & Lacoin; Nahum & Jacobsen (first third); Offer 2018 and Yuille & Coughlan 2000 (records)

**Derrida & Spohn.** The text of all 24 pages (the figures not seen). The polymer on a Cayley tree, "in some sense ... a mean field limit d -> infinity". Recursion
Z(t+1) = e^{-beta V} [Z^(1)(t) + ... + Z^(K)(t)] (2.3). With G_t(x) = <exp(-e^{-beta x} Z(t))> (2.8): G_{t+1}(x) = int dV p(V) [G_t(x + V)]^K (2.9), the temperature only in
the initial condition. In continuous time (branching diffusions) the KPP equation d_t G = D d_x^2 G + lambda (G^2 - G) (3.6). Travelling waves at every speed above a least one;
c(beta) = 1/beta + beta/2 for beta < beta_c = sqrt 2 (4.4, units D = 1/2, lambda = 1); "the free energy per unit length is given ... by the speed c(beta) of the traveling wave"
(5.4); above beta_c the front has the least speed: "a transition to a frozen phase". The front's shape is the law of the free energy, whose fluctuations are of order one at all
temperatures (5.15, 5.16). Bramson's method: the KPP equation as "an (imaginary time) Schrödinger equation" (3.11') with the Feynman–Kac formula (4.5), "the time-dependent
potential u(x,t) - 1 depends itself on the solution ... a sort of bootstrap strategy". Above beta_c "Z_beta(t) is essentially a finite sum". Overlap of two paths = the fraction of
time they share (6.1): "the overlap is either zero or one" (6.3), zero for beta < beta_c, and above it one with probability 1 - beta_c/beta (6.19); the law of Y is that of the
random energy model and of the Sherrington–Kirkpatrick model. Section 7: a diffusion coefficient that decreases along the path gives any overlap, <Y(q)> = 1 - (1/beta) D(q)^{-1/2}
(7.5), as in the generalised random energy model.
*For us.* (1) The tree = many frame parameters: one generation of states, as Mézard & Parisi at large N (3c''); the average purity sum W^2 is 1 - beta_c/beta here, against their
1 - (beta_c/beta)^(1/3). Added to the text (3.7, Several structures). (2) Overlap zero or one: two draws from the posterior are on the same packet or on different ones. The
mixed state in its plainest form. (3) The evidence for each sample is the speed of a wave of permanent form of a nonlinear equation, and the equation is a Schrödinger equation in
imaginary time whose potential is its own solution: the same structure as our closure and its soliton, for the generating function of the evidence in the place of the posterior.
Not used in the text. (4) Section 7 (a hierarchy of clusters from a step that changes along the path) is a tree in the space of the paths; whether it is the tree of concepts of
the paper's Fig. 2 is a question for later.

**Junk & Lacoin, "Strong disorder and very strong disorder are equivalent for directed polymers", arXiv:2402.02562; Ann. Sci. Éc. Norm. Sup. (4) 59, 827–865 (2026).** Record,
abstract and the statement of the result (search records of the arXiv and of the journal). If the normalised partition function W_n^beta goes to zero it does so exponentially:
weak disorder for beta in [0, beta_c], very strong disorder above; weak disorder holds at beta_c; needs an environment bounded from above (the later versions relax this). A
conjecture of Comets, Yoshida, Carmona and Hu. *For us:* no intermediate phase between a learner not captured by a background and one captured exponentially. Nothing to change.

**Nahum & Jacobsen, "Bayesian critical points in classical lattice models", Phys. Rev. B 112, 235113 (2025), arXiv:2504.01264.** Through the fetch tool, the first 100 000 of
311 000 characters (Sections I–IV and the start of V). A configuration from a Boltzmann weight, measured imperfectly (Gaussian outcomes of variance Delta^2, strength
lambda = 1/2 Delta^2, Eq. 2); the posterior (Eq. 6); the outcomes drawn from their true law. Replicas with N -> 1 (Eq. 10), "from the 'S_N with N -> 0' of standard disordered
systems to 'S_N with N -> 1'". Symmetry (II D): if the law of the outcomes is INVARIANT under a group the replicated theory has that symmetry for each replica separately; if it
is COVARIANT, one for all the replicas. Flow at weak measurement (Eq. 30–31), relevant when the dimension of the measured operator is below d/2. "While quantum measurements have
an 'objective' effect on the wavefunction, classical measurements only update our subjective knowledge of the system." Three readings of the conditioned ensemble: inference; a
partial quench; a block-spin transformation. Announced and not read: a formalism for the measurement of classical stochastic processes (Martin–Siggia–Rose), the imaging of
polymers (IX), inference for non-critical states and the line of Nishimori (VIII).
*For us.* (1) The caution for our language: a selection is a measurement in the classical sense, an update of what is known. (2) N -> 1: the same as Kim & Lamacraft (5b). (3)
Invariant against covariant: a response that ignores the pose against one that follows it (the R^k of the setting). (4) Their unread formalism for a classical process that is
measured is our stream: to read.

**Offer, "Phase transition in Bayesian tracking in clutter", FUSION 2018, pp. 2129–2136.** The record only (dblp); the proceedings are not open. As described by Kim & Lamacraft:
a mean-field approximation and numerics, a transition in three or more dimensions. **Yuille & Coughlan, IEEE PAMI 22(2), 160–173 (2000):** record and abstract only (an order
parameter K, a transition below which the road cannot be found by any algorithm, the cost of the A* search); the conference paper of 1999 was read on 2026-12-03 (5g).

## 4. The record that is held: the tilted generator of large deviations (our Eqs. 23–25 are a known theorem)

- For a Markov process with generator L (our D p p) and a function V of the state (our ell), the operator L + V is the TILTED GENERATOR; its dominant eigenvalue is the SCALED CUMULANT
  GENERATING FUNCTION, lim (1/t) ln E[exp(sum of V along the path)], which is our lambda_0, the evidence per sample; its right eigenfunction r is positive (Perron–Frobenius) and with the
  left one, l, the product l r is the stationary law of the process CONDITIONED on the records — the "driven" process, obtained by a generalised transform of Doob. For a symmetric
  operator l = r = psi_0 and the law is psi_0^2: our Eq. 24. The transform of Doob "is a gauge transformation"; our S = e^{-ell/2} T e^{ell/2} is one.
  [Chetrite & Touchette, Ann. Henri Poincare 16, 2005 (2015), arXiv:1405.5157, A; their sequel arXiv:1506.05291, A; background: Donsker & Varadhan, M]
- What it adds to ours.
  (a) THE POSTERIOR PROCESS OF THE FRAME: given the records, the frame is again a diffusion, with the same D and a drift 2 D grad ln psi_0 — the driven process. This is the frame "as
      seen after the records", a ready object for the answer to a new record and for the smoothing of a stream.
  (b) A VARIATIONAL FORMULA: lambda_0 = max over processes of (the mean of ell minus the rate at which the process departs from the free walk). This is our self-consistent evidence
      (Eq. 16) for a stream, in the limit of many samples; the maximiser is the driven process. The literature gives the conditions (a gap in the spectrum) under which it holds.
  (c) THE LINK TO CONTROL: the same eigenproblem is the linear form of an optimal-control problem (Fleming & Sheu; Kappen; Todorov — M, to verify): aligning a stream is an optimal
      control of the frame, with ell as the reward.

## 4b. READ (2026-12-01): Chetrite & Touchette, "Nonequilibrium Markov processes conditioned on large deviations", Ann. Henri Poincare 16, 2005 (2015), arXiv:1405.5157 —
## the whole main text (sections I–VI) and appendices A and B; appendices C–E not reached

- THE PROBLEM. A Markov process X_t with generator L, conditioned on a time-integrated observable A_T = (1/T) int f(X_t) dt (+ a part that depends on the jumps or the
  displacements) taking the value a. Find a process WITHOUT conditioning, the "driven" process Y_t, with the same typical behaviour at long times.
- TWO ENSEMBLES OF PATHS. "Microcanonical": the conditioning itself. "Canonical": the exponential tilting dP e^{k T A_T} / E[e^{k T A_T}] — a reweighting of every path by the
  exponential of the observable. OUR EVIDENCE IS THE CANONICAL ENSEMBLE with k f = ell: each path of the frame is reweighted by the exponential of the sum of ell along it.
  The two ensembles are equivalent when the rate function I(a) is convex, with k = I'(a).
- THE TILTED GENERATOR: L_k = L + k f for an observable of the state (their Eq. 46–48, with the general form for currents). Its dominant eigenvalue Lambda_k is the scaled cumulant
  generating function, lim (1/T) ln E[e^{k T A_T}]; right eigenfunction r_k(x) = lim e^{-T Lambda} E_x[e^{k T A_T}] (what the future holds, seen from x); left eigenfunction l_k =
  the marginal of the canonical ensemble at the FINAL time; the product l_k r_k = its marginal IN THE INTERIOR of the interval (their Eqs. 56–63). These are the two posteriors of
  our Eq. 24. Needed: a gap in the spectrum, e^{tL_k}(x, y) = e^{t Lambda}[r(x) l(y) + O(e^{-t Delta})].
- THE GENERALISED TRANSFORM OF DOOB: L^h = h^{-1} L h - h^{-1}(L h). For a diffusion it keeps the noise and adds the drift D grad ln h. The DRIVEN PROCESS is this transform with
  h = r_k: drift F + D grad ln r_k (plus k D g for a current). Its invariant density is l_k r_k; "if L_k is self-dual, l_k = r_k = psi_k so that rho_k = psi_k^2, in a clear
  analogy with quantum mechanics" (their words, section V D).
- EXACT AT FINITE LENGTH (their Eqs. 122–126): the canonical ensemble over [0, T] is itself a Markov process, time-dependent, obtained by the same transform with
  h_{t,T} = e^{(T-t) L_k} 1 — the factor that the future brings. In the interior it tends to the driven process; AT THE END of the interval it tends to a different one (generator
  L_k - (L_k 1)). "Interior" and "boundary" regimes differ, and a large deviation can be a pure boundary effect (their example: an Ornstein–Uhlenbeck process conditioned on its
  end point), in which case the driven process does not describe the conditioning.
- OTHER FACTS: the driven process is unique; if the reference process is reversible and the observable depends on the state only, the driven one is reversible too; constraints
  (for jumps: the escape rates change by a constant, lambda_k(x) = lambda(x) - k f(x) + Lambda_k); a rate function that is not convex means NO single driven process (phases).
  Examples: Brownian motion conditioned on X_T = aT is Brownian motion with drift a; Ornstein–Uhlenbeck conditioned on its mean gets a constant extra drift, on its mean square a
  changed friction; k -> infinity gives the process confined to a set and the quasi-stationary distributions (Yaglom limit).
- LINKS THEY NAME: Schrodinger bridges; importance sampling and the "cloning" algorithms that estimate Lambda_k by a population of copies; the control representation of Fleming
  and Sheu (the logarithm of the solution obeys a Hamilton–Jacobi equation, and the optimally controlled process is the same transform); fluctuation paths in the limit of small
  noise; the "s-ensemble" of glassy dynamics.
- FOR US. (1) Eqs. 23–26 of the manuscript are this theory with L = D p p and k f = ell; the square of the eigenfunction as a density is noted by the authors themselves.
  (2) The finite-length statement gives the walk of the frame given the records EXACTLY, for any stretch and for records that change, with the backward factor in the place of
  psi_0 (now in the SI). (3) Two cautions to carry: the gap, and the end of a stretch, where the posterior is NOT psi_0^2. (4) The cloning algorithms are the way to compute
  lambda_0 when the frames have too many parameters for a grid — the open cost flagged in the manuscript. (5) A non-convex rate function = two frames competing = no single
  driven process: the regime of two candidate positions.

## 5. OUR PROBLEM WITH A SIGNAL IN IT: the "planted directed polymer" (Kim & Lamacraft) — READ IN FULL

S. W. P. Kim and A. Lamacraft, "The planted directed polymer: inferring a random walk from noisy images", Phys. Rev. E 111, 024135 (2025), arXiv:2404.07263.
- THE MODEL IS OUR EQ. 27. A walker x*_t does a random walk; at each time an image phi_{x,t} = psi_{x,t} + eps delta_{x, x*_t}: white noise plus a POINT of height eps at the walker. The
  likelihood of an image at a position is exp[(eps phi_{x_t,t} - eps^2/2)/sigma^2]: the logarithm is the image itself read at the position, times eps/sigma^2 — our "record as the
  potential" with a structure taken for a point, gamma = eps/sigma^2. Their forward recursion (their Eq. 12) is our Eq. 19; their continuum equation (their Eq. 31),
  dq/dt = nu d^2q/dx^2 + [(eps_S sigma_T/sigma_S^2) eta(x,t) + (eps_S eps_T/sigma_S^2) delta(x - x*(t))] q, is our operator with the record split into background and structure; its
  logarithm obeys KPZ with a moving delta potential. Without background it is "the imaginary-time Schrodinger equation" with a delta well at the walker, whose bound state
  e^{-kappa|x - x*|}, kappa = eps_S eps_T/(2 nu_S sigma_S^2), follows the walker.
- THEIR LANGUAGE: teacher (the truth) and student (the model); Bayes-optimal when the two coincide, and then the inferred path has the law of the true one (the condition of Nishimori);
  the "planted ensemble" of Zdeborova & Krzakala (Adv. Phys. 65, 453 (2016), arXiv:1511.02476), in which Bayes-optimal inference has NO replica-symmetry breaking.
- THEIR RESULTS. (1) ONE dimension: NO phase transition. The error of the position stays finite at any strength of the signal: with background, RMSE ~ sigma^{8/3} nu^{2/3} /
  (eps_S^{2/3} eps_T^2) (their Eq. 39, an argument checked by numerics: exponent -2.06(1) in eps_T); without, ~ (sigma^2/eps_S eps_T)(nu_S + nu_T). The mechanism: the free energy
  gained on the true path grows as t, the fluctuation of the background's free energy as t^{1/3}; the first always wins after a time t_plateau ~ sigma_S^2 sigma_T^2 nu_S /
  (eps_S eps_T^3). Before that time the inferred path wanders as t^{2/3}, as in pure background; after it, as t^{1/2}, with the walker.
  (2) On a TREE (the limit of many dimensions): a FIRST-ORDER transition, all or nothing, at eps/sigma = sqrt(2 ln k) in the Bayes-optimal case, by the methods of Derrida & Spohn
  (J. Stat. Phys. 51, 817 (1988): travelling waves, the equation of Fisher and Kolmogorov) and of the generalised random-energy model of Derrida & Gardner. A student that takes any
  signal strength above the threshold does as well as the optimal one.
  (3) They EXPECT a transition in three or more dimensions, inherited from the weak/strong transition of section 3 (and found numerically for tracking in clutter by Offer 2018).
- WHAT THEY POINT TO: Yuille & Coughlan (IEEE PAMI 22, 160 (2000)): tracking roads in images as Bayesian inference, with a fundamental limit as a phase transition; Burnashev 1982 and
  Agaskar & Lu (arXiv:1504.06924): whether a walker is there AT ALL — the log-likelihood ratio IS the polymer's free energy, i.e. our evidence against the background alone; Gerbino,
  Giachetti, Le Doussal & De Luca 2024: the entropy of the posterior for a general measurement; and as open: the replica Bethe ansatz for the planted case.
- WHAT THEY DO NOT HAVE: a structure with a shape (their footprint is a point); a structure to be learned; frames other than a position; a response; anything of the second step.
- CONSEQUENCES FOR US. (i) Our Eq. 27 has a name and a literature; cite Kim & Lamacraft there. (ii) Their "no transition in one dimension" agrees with our finding that there is no
  threshold of energy for one shift (the information law of 2026-11-26), and their plateau time is the time a stream needs before its frame is tracked. (iii) With three or more frame
  parameters a threshold is to be expected: the place to look when we go to images. (iv) The Bayes-optimal case is protected (Nishimori): no glass phase when the model is right; the
  hard phases appear when the student's model is wrong — for us, a wrong generator or a wrong gamma, which is what we saw at gamma = 1.

## 5b. READ IN FULL (2026-12-01): Gerbino, Giachetti, Le Doussal & De Luca, "Measurement-induced phase transition in state estimation of chaotic systems and the directed polymer",
## Phys. Rev. Research 7, 033105 (2025), arXiv:2501.00547, with end matter and supplement

- THE SETTING. A deterministic but CHAOTIC system: an uncertainty on the start grows as e^{lambda t}, lambda the Lyapunov exponent. Minimal model: the state is a node of a tree that
  branches K = e^{lambda dt} ways at each step. At each step every node returns an outcome drawn from P_1 if the system is there, P_0 otherwise; the observer updates by Bayes. The
  unnormalised weights are the partition function of a directed polymer on the tree.
- THE RESULT, in one line: the control parameter is
        v = D_KL(P_1 || P_0)/dt - lambda,
  THE INFORMATION BROUGHT PER UNIT TIME MINUS THE RATE AT WHICH THE MOTION SEPARATES. The Shannon entropy of the observer's posterior grows at the rate |v| when v < 0 (chaos persists,
  with a reduced Lyapunov exponent lambda - D_KL/dt) and stays bounded when v > 0. At v = 0 it grows as sigma sqrt(2t/pi); near it, an exact universal scaling function
  S(eta) = (1/2 + eta^2) erf eta - eta^2 + eta e^{-eta^2}/sqrt(pi), eta = v sqrt(t/2 sigma^2).
- The transition is at the SAME place as the freezing transition of the polymer on the tree (Derrida & Spohn), with different critical properties, because inference is governed
  by rare events of the polymer (replicas at n -> 1, through <F[p]> = <F[z/Z] Z>_0, here derived step by step in the supplement).
- Method: the generating function of Z obeys a travelling-wave equation of the type of Fisher, Kolmogorov, Petrovsky and Piskunov.
- A PRACTICAL POINT (supplement, G): when the model is the true one, the physical trajectory can be dropped from a simulation: the outcomes can be drawn from the observer's own
  probabilities.
- FOR US: the exact form of the caveat on chaotic concepts (2026-11-26). A concept whose orbit is chaotic can be followed if and only if a sample brings more information than the
  orbit loses: D_KL per sample > Lyapunov exponent per sample. Below that, the uncertainty still grows exponentially, only more slowly.

## 5c. READ IN FULL (2026-12-01): Gerbino, Giachetti, Le Doussal & De Luca, "Bayesian monitoring of a diffusive particle in one dimension" (arXiv:2609.28655, with its supplement)

- THE SETTING IS OUR EQ. 21 for one frame parameter. A particle diffuses on a line; at each time the observer receives, at every site, an outcome drawn from P_1 if the particle is
  there and from P_0 otherwise, and updates by the rule of Bayes (their Eq. 4). The unnormalised amplitudes obey z_j(t+1) = B(a_j) [z_{j-1}(t) + z_{j+1}(t)] with B the likelihood
  ratio P_1/2P_0 (their Eq. 5): "exactly the point-to-point partition function of a directed polymer", and the sum over sites the point-to-line one. Continuum: dz/dt = d^2z/dx^2 +
  sqrt(2 c(t)) xi z, a stochastic heat equation whose noise strength c(t) IS THE INFORMATION OF ONE ROUND OF MEASUREMENTS, c = 2 sqrt(2/dt) D_KL(P_1 || P_0).
- THE IDENTITY THAT MAKES THE AVERAGE OVER REAL DATA TRACTABLE (their Eq. 6): the average of any functional of the posterior over records that contain the particle equals the average
  over records of background alone of the same functional TIMES the partition function Z, <F[p]> = <F[z/Z] Z>_0. In replicas this is the limit n -> 1, not n -> 0 ("one must keep track
  of the normalisation arising from the Born rule"). For us: averages over streams that hold a structure = averages over background alone weighted by the evidence. This is the
  Nishimori condition in a usable form.
- WHAT THEY MEASURE: the Shannon entropy of the posterior of the position, S = Z ln Z - integral of z ln z (averaged), i.e. how well the frame is known.
- RESULTS. (1) CONSTANT monitoring: the entropy saturates at a UNIVERSAL value, S = 1 + gamma_E + ln 2 - ln c (their Eq. 14), approached as e^{-c^2 t/16} t^{-3/2}: "any fixed nonzero
  monitoring rate is sufficient to localise the posterior, and there is no threshold". In our variables (dpi/dt = D pi'' + gamma e pi, background of variance sigma^2) c =
  gamma^2 sigma^2 / (2 sqrt(D)) and the entropy in the units of the frame is S = 1 + gamma_E + ln 2 + ln(2 D / (gamma^2 sigma^2)): the width of the posterior of the frame is of the
  order of D sigma^2 / u^2 for a point of height u — the step of the frame times the noise over the energy of the structure. [my conversion, to be checked]
  (2) Monitoring that weakens as t^{-alpha}: a threshold at alpha = 1/2. Below it the entropy grows as alpha ln t (the posterior stays bound, of width 1/c(t)); above it as (1/2) ln t,
  free diffusion: the measurements no longer matter. The control parameter is g(t) = c(t) sqrt(t), the information rate times the diffusive length.
  (3) Method: replicas -> the attractive Lieb–Liniger Hamiltonian with a time-dependent coupling; for alpha < 1/2 the replicas sit in its bound state (gap n(n-1)/4); exact generating
  functions of KPZ (Fredholm determinants) for the constant case.
- THEY POINT TO: Jin & Martin, PRL 129, 260603 (2022), "KPZ physics and phase transition in a classical single random walker under continuous measurement" (the first link of Bayesian
  monitoring to KPZ); McCulloch & Nahum 2026, "Bayesian tracking of a diffusing target in two and three dimensions" (where a transition at constant rate may occur); Nahum & Jacobsen,
  PRB 112, 235113 (2025), "Bayesian critical points in classical lattice models"; Wiese, Das & Nahum, arXiv:2604.23346; Barraquand, Le Doussal & Rosso, PRE 101, 040101 (2020) (growth in
  time-dependent environments). NOT read.
- FOR US: (i) a universal number for how well a frame is tracked on a stream, for a point structure; (ii) the right measure of the strength of a record is the KL divergence between
  "structure here" and "background", per sample — which generalises their point to our structure with a shape (the information G of Section 3.2 times the step); (iii) a stream in
  which the information per sample decays faster than t^{-1/2} loses its frame; (iv) the n -> 1 identity for our own averages.

## 5d. READ IN FULL (2026-12-01): McCulloch & Nahum, "Bayesian tracking of a diffusing target in two and three dimensions" (arXiv:2609.00144; main text and the first appendix)

THE CASE THAT MATTERS FOR IMAGES: two and three frame parameters, with the learner's model right or WRONG.
- MODEL. A target diffuses on a d-dimensional lattice (kernel K, diffusion constant D). At each time every site returns a binary outcome, 1 with probability p_1 at the target and p_0
  elsewhere. Contrasts: Delta = ln[(p_1/(1-p_1))/(p_0/(1-p_0))] for the truth, Delta' for what the inferrer assumes. The update (their Eq. 5): Z_{t+1}(x) = e^{Delta' eta_{t+1}(x)}
  sum_y K(x|y) Z_t(y) — our Eq. 21 with the record as the potential and gamma = Delta'. Retrospective tracking (their Eq. 7): the normalised product of the forward and the backward
  filter — our Eq. 24. Continuum: dh/dt = D lap h + D (grad h)^2 + xi + g_st delta(x - X_t), KPZ with a diffusing attractive defect; g_ss = (Delta')^2/4 is the variance of the noise the
  student sees (student–student), g_st = Delta Delta'/4 the attraction to the truth (student–teacher). BAYES-OPTIMAL (the condition of Nishimori): g_st = g_ss. OVERCONFIDENT:
  g_ss > g_st. UNDERCONFIDENT: g_ss < g_st. In replicas: n-1 students and one teacher, n -> 1; at Bayes optimality the teacher is one more replica.
- RENORMALISATION: each coupling flows by itself, dg/dl = (2 - d) g + g^2. The critical dimension is TWO.
- d = 1: pinned for any positive signal — tracking always succeeds (as Kim & Lamacraft and Gerbino et al.).
- d = 2: (i) Bayes-optimal tracking ALWAYS succeeds, but over a length l ~ exp(16 pi D / Delta^2): exponentially large when the signal is weak (checked numerically). (ii) An
  OVERCONFIDENT inferrer can fail: a depinning transition into a phase where the log-posterior has KPZ statistics and the posterior is SHARP BUT IN THE WRONG PLACE ("localized-but-wrong").
  The boundary approaches the optimal line tangentially, g_st^c ~ g_ss/(1 + lambda_c g_ss). Exponents of the transition: nu ~ 1.80, contact exponent x ~ 0.66 (the class of a polymer
  leaving a static column, since the truth wanders more slowly than the polymer does).
- d = 3: THREE phases. Pinned (success). "EW-unpinned": underconfidence or too little information — the posterior is SPREAD over the whole system (no detection). "KPZ-unpinned":
  overconfidence — sharp and wrong (a false detection). They meet at a multicritical point ON the Bayes-optimal line, which coincides with the weak/strong-disorder threshold of the
  polymer with no signal. The optimal transition is argued to be of infinite order (after the rigorous results of Junk & Lacoin). KPZ-to-pinned: nu = 1.60(5), x = 0.78(1); a scaling
  relation x + 1/nu = z_KPZ (1 - beta_KPZ).
- TWO GENERAL FACTS. (a) Misspecification cannot turn failure into success: the true model maximises the expected log score of the true trajectory. (b) "REPAIRING": an inferrer that
  scans the values it assumes (D', Delta') can tell from the behaviour of its own posterior whether it is in the successful phase, and so lock on — it succeeds if and only if the
  optimal inference would. (c) The records with a target have the law of background records reweighted by the partition function, P(eta) = Z P_0(eta): the "size-biased" measure.
- OUTLOOK THEY GIVE: targets that move as t^{1/z} have critical dimension d_c = z; searchers that choose where to look (infotaxis).
- THEY CITE as the origin of the problem: Offer (FUSION 2018), Jin & Martin (PRL 129, 260603 (2022)), Kim & Lamacraft, Gerbino et al.; Yuille & Coughlan for roads in images.
- FOR US. (1) The number of frame parameters is their d. One shift: always followed. TWO (an image under two shifts): followed if the model is right, but over a length that is
  exponential in D sigma^2/u^2 — in practice a threshold. THREE (two shifts and a rotation): a true threshold. (2) OUR gamma IS THEIR Delta'. In our variables g_ss ~ gamma^2 sigma^2
  and g_st ~ gamma u, so Bayes-optimal is gamma = u/sigma^2, and what we met at gamma = 1 ("a record read on a spike of the background") is their overconfident phase: a posterior that is
  sharp and wrong. It is a phase, not an accident, from two frame parameters on. (3) Their (b) is the statement we left "to be shown": that the evidence can choose gamma and the scale.

## 5e. READ IN FULL (2026-12-01): Jin & Martin, "KPZ physics and phase transition in a classical single random walker under continuous measurement", Phys. Rev. Lett. 129, 260603
## (2022), arXiv:2204.00070, with its supplement

- THE FORMALISM, borrowed from weak measurement in quantum mechanics and stated as "a simple hidden Markov process": an ancilla is weakly correlated with each site for a time dt,
  P(X, A_j) = P(X)(1 + sqrt(gamma dt)/2 A_j X_j)/2; reading it updates P by Bayes. In the limit: dP_t = L(P_t) dt + (sqrt(gamma)/2) sum_j P_t (X_j - <X_j>_t) dB^j_t — the equation
  of the NORMALISED posterior (the mean is subtracted; the noise is the "innovation"). For one walker: dp_j = D lap p_j dt + sqrt(gamma) p_j (dB^j - sum_m p_m dB^m).
  This is the normalised twin of our Eq. 21 (ours is unnormalised and linear; theirs is normalised and nonlinear); it holds only when the model is the true one (the posterior
  itself gives the law of the next record), a point made by McCulloch & Nahum.
- RESULTS. Weak monitoring, or short time t << 1/gamma: the equation reduces to the stochastic heat equation, and h = ln p / sqrt(gamma) obeys KPZ; the width of the log-probability
  follows the scaling of Family and Vicsek with the KPZ exponents 1/2 and 1/3 in one dimension. Stronger monitoring in one dimension: a crossover to a regime with roughness
  exponent ~ 1 (growth ~ 1.4) — which McCulloch & Nahum identify as the pinned phase: a posterior localised exponentially has a log-posterior that varies linearly, hence the exponent
  1. Three dimensions: a phase transition at gamma_c ~ 10 (D = 1) between a smooth phase (Edwards–Wilkinson) and the rough one; the stochastic heat equation alone has its own
  transition at about the same value.
- FOR US: the "roughness exponent 1 of the log-posterior" is a simple signature that a frame is followed, usable in numerics; and the normalised equation is the form to use if one
  wants the posterior itself to evolve without a normalisation at the end.

## 5f. READ (2026-12-03): Zdeborová & Krzakala, "Statistical physics of inference: thresholds and algorithms", Adv. Phys. 65, 453 (2016), arXiv:1511.02476

Level: the whole text (375 000 characters) in four parts through the fetch tool (digests with the statements quoted): sections I–VI and the perspectives. Not read line by line by me.

**What the review states.**
- The dictionary (I.C): the posterior is a Boltzmann law, the evidence its partition function, the free energy minus its logarithm; the posterior mean is the magnetisation at
  beta = 1, the most probable configuration the ground state.
- Teacher and student (I.B): the teacher draws x* from a prior and the data from a likelihood; the student knows the forms. Bayes-optimal = the student has the exact prior and
  likelihood. Then E f(x1, x2) = E f(x*, x) for two samples x1, x2 of the posterior (Eq. 15): the **Nishimori condition** — the truth is, for every average, one more sample of the
  posterior. With a mismatch "the equality typically does not hold".
- The planted ensemble (I.C.2, II.E): the data are correlated because they come from x*; "the planted configuration is an equilibrium configuration"; an instance has probability
  proportional to its partition sum. Quiet planting: when the quenched and annealed free energies are equal, planted and unplanted data cannot be told apart.
- No glass when the model is the true one (II.G): on the Nishimori line there is "the absence of glass phase at equilibrium" (no static breaking of replica symmetry); the overlap
  with the truth equals the overlap of two samples; BP marginals are exact. A dynamical breaking can remain. Off the line (mismatched prior or parameters, most probable
  configuration instead of the posterior) glassiness and overfitting appear.
- Learning the parameters (II.D, V.B): by expectation–maximisation, "we then iteratively maximize this partition function by imposing the Nishimori conditions"; the true
  parameters are a fixed point; the learning "depends strongly on the initial choice", is much improved by a spectral start, and "greatly stabilizes" the iteration.
- Phase transitions (I.B.5, III.E): impossible / possible but hard / easy. Second order: no hard phase ("inference is either impossible, or possible and tractable"). First order:
  two fixed points coexist; the right one has the lower free energy but the iteration started at random stays in the wrong, metastable one up to the spinodal; started from the
  truth it stays in the right one. The fixed point of lower free energy is the Bayes-optimal one.
- Spatial coupling (IV.C–D): metastability lives long only in mean-field geometries; along a chain a seed of the right phase invades the rest and "the spinodal regime entirely
  disappears".
- Model selection: the free energy chooses between classes of models (V.G) and the number of groups; classical criteria "do not apply".
- The naive (variational) mean field "fails in a very deceptive way" near a transition: its marginals are confident about configurations that have nothing of the truth (V.F).
- Nothing on streams, tracking or dynamics. Open: robustness when the assumptions of independence fail; rigour; real applications.

**For us.**
1. Our game is the teacher–student scenario and our evidence is their partition function. The sentence of 3.6, "inference with [the true model] has none of the glassy phases of
   disordered systems", is right for the equilibrium; it should say that a hard phase can remain.
2. **The trap of the loop from nothing (3.7, One maximisation) is their hard phase**: two fixed points, the wrong one metastable, the right one of higher evidence, and the loop
   from a random start in the wrong one. Their remedy is ours: start in the basin of the right one (for them, from the truth or a spectral start; for us, the two steps in order),
   and compare fixed points by the evidence.
3. **Our closures (Eq. 42) are Nishimori conditions**: sigma^2 is such that the model's own residual equals that of the data under the posterior; D such that "the step's own
   second moment is the posterior average" — literally the condition. This is their recipe for learning parameters, and it explains why the loop is stable.
4. **Why a stream has one maximum and independent records several** (equation check sections 12–13): a stream is a chain — each frame is tied to the next by the step — and on a
   chain a stretch where the frame is known invades the rest (their nucleation and spatial coupling). Independent records are the mean-field geometry, where metastable states live.
   This is an explanation to test, not a result.
5. A caution for our mean field of Eq. 38: a variational mean field can be deceptively confident near a threshold. Our Hartree bounds the evidence from below, which is safe; its
   posterior, a product, can be too sharp when the record is weak. To check when we use it on weak records.
6. Model selection by the evidence — the number of structures, the density of the background, the turn of the camera — is their model selection by the free energy.
7. Quiet planting is the statement that a structure too weak cannot be detected at all: its evidence equals that of the background.

**Proposals for the manuscript (awaiting decision).**
(a) 3.6, Following the frame: "none of the glassy phases" made precise — no glass at equilibrium; what can remain is a hard phase, in which the right answer has the larger
    evidence and a loop started at random does not reach it [zdeborova2016]; and in 3.7, One maximisation, one clause naming the lower maximum as such a state.
(b) 3.7, the closure: one sentence — the closures are the conditions of Nishimori: at the maximum, what the model says of its own records is what the posteriors say of the data
    (cite Iba 1999 after verifying; reference as given in the review: J. Phys. A 32, 3875).
(c) 3.5, after the citation of Zakai: "unnormalised"; and in 3.6, The point and the scale: that the ratio to the background alone of Eq. 29 is the weight of the change of measure of
    the theory of filtering [zakai1969].
(d) 3.6, Several frame parameters: after "one invariant and one frame for each structure": for a learner fed a background alone, or one that takes too much, the posterior is a sum
    of such packets on the favourable places of the background [mezardparisi1991], and a single product is then the wrong mean field.
(e) Kept for us, not for the text yet: the stream as a chain (item 4).

## 5g. READ (2026-12-03): Iba 1999; Bishop, Lawrence, Jaakkola & Jordan 1998; Yuille & Coughlan 1999 — and two not read (Kalman 1960, Alspach & Sorenson 1972)

**Iba, "The Nishimori line and Bayesian statistics", J. Phys. A 32, 3875 (1999), arXiv:cond-mat/9809190.** Through the fetch tool (arXiv PDF; digest with equation numbers). The
line of Nishimori is where "the model p_alpha(y|x) assumed in the analysis of the data coincides with the 'true' probability p_alpha0(y|x) used in the generation of the data"
(Section 3). With F(alpha, gamma) = -log sum_x p_alpha(y|x) pi_gamma(x), minus the logarithm of the evidence (Eq. 8), the minimum of its AVERAGE over the data is at the true
values (Eq. 9); the maximising hyperparameters for given data "are random variables dependent on the data", fluctuating around the true ones. The identities of the line (energy,
Eq. 10; the bound on the specific heat, Eq. 12; the posterior-average identity, Eq. 7) are "essentially necessary conditions that the average of the marginal likelihood takes the
maximum value on the Nishimori line", and they "are obtained without the gauge invariance of the models" (Section 4, with a random-field example). EM is not mentioned.
*For us.* It supports the sentence keyed in at the closure of 3.7 exactly as far as this: on the average over the data the evidence is largest at the true values, and the
conditions of that maximum are the identities of the line. That the LOOP imposes them on the data in hand is from Zdeborová & Krzakala (section 5f), cited for it. No gauge
invariance is needed, which matters: our records have none.

**Bishop, Lawrence, Jaakkola & Jordan, "Approximating posterior distributions in belief networks using mixtures", NIPS 10 (1998).** Through the fetch tool (proceedings PDF;
digest). The mean field made a mixture, Q = sum_m alpha_m Q(H|m), each component factorised. The bound: F[Q_mix] = sum_m alpha_m F[Q(.|m)] + I(m; H): the weighted bounds of the
components plus the mutual information between the label and the hidden variables; "the first term alone gives no gain over the best single component". Weights a softmax of the
component bounds with terms of the smoothing. Error of the bound on small networks: 0.0157 with one component, 0.0114 with five.
*For us.* This is the sum of packets on the side of variational inference, and it says where the gain is: the evidence of a sum of packets exceeds the best packet by the
information that the label carries about the frame — at most ln(number of packets), so small for the evidence; the gain is in the POSTERIOR, which is what our check shows (the
evidence of one product right to 0.2%, its posterior wrong).

**Yuille & Coughlan, "High-level and generic models for visual search: when does high level knowledge help?", CVPR 1999** (through the fetch tool, the authors' PDF; digest); the
journal paper is Yuille & Coughlan, "Fundamental limits of Bayesian inference: order parameters and phase transitions for road tracking", IEEE PAMI 22, 160–173 (2000) — record
only. A path (a road) in clutter, after Geman and Jedynak: each point has responses with law P_on on the path and P_off off it; a Markov prior on the geometry with Q branches.
The reward of a path is sum log(P_on/P_off) + sum log(P_geom/U). Order parameter K = 2B(P_on, P_off) + 2B(P_geom, U) - log Q, B the Bhattacharyya distance: "the problem becomes
effectively impossible to solve by any algorithm for K < 0". GHOSTS: "false paths formed by random alignments of off-road pixels"; the expected number of ghosts with a reward
above that of the true path falls as 2^(-K N), N the length. A generic (weaker) model G against the high-level one H: K_H - K_G = D(P_H || P_G); three regimes — both fail
(K_G < K_H < 0), only the true model succeeds (K_G < 0 < K_H), both succeed.
*For us.* (1) The reward log(P_on/P_off) is our Eq. 29, ell = f(z(s)); the model is the planted polymer on a tree, twenty-five years before Kim & Lamacraft, from vision.
(2) The ghosts are our packets of chance, and their number is what our section 17.4 counts for a held record; here for a stream on a tree: exponentially few in the length when
K > 0. (3) "When does high-level knowledge help": the gain of the true model over a weaker one is a Kullback–Leibler divergence, and there is a regime where only the true model
finds the path — the same statement as McCulloch & Nahum's phases, from the side of vision. A citation to consider at "Following the frame" (proposal, not keyed in).

**Not read, cited from memory of standard references:** Kalman, J. Basic Eng. 82, 35 (1960) — the recursive filter for a linear Gaussian system; Alspach & Sorenson, IEEE Trans.
Autom. Control 17, 439 (1972), title confirmed by search — the posterior as a weighted sum of Gaussians, each a Kalman filter, the weights updated by the likelihood of each. Both
are cited in the new paragraphs of 3.6; to verify before submission.

## 5h. READ (2026-12-04, through the fetch tool; digests): the models with parts — capsules, mixtures over pixels, sprites, the grammar of images; and the rest of Nahum & Jacobsen

**Kosiorek, Sabour, Teh & Hinton, "Stacked capsule autoencoders", NeurIPS 2019, arXiv:1906.06818.** Part capsule m: a template T_m with colour channels and an ALPHA channel, a
six-dimensional pose x_m (affine), a presence d_m in [0,1]. Warp T^_m = TransformImage(T_m, x_m); mixing weights p_{m,i,j} proportional to d_m T^a_{m,i,j}; likelihood
p(y) = prod_{i,j} sum_m p_{m,i,j} N(y_{i,j} | c_m T^c_{m,i,j}; sigma^2). Object capsule k: a presence a_k, an object-viewer matrix OV_k (3x3); for each part an object-part matrix
OP_{k,m}, a conditional presence a_{k,m}; predicted pose of a part V = OV_k OP_{k,m}; the poses of the parts a mixture over objects with weights a_k a_{k,m}/sum. OV depends on the
viewpoint (equivariant), OP does not (invariant). Trained on unlabelled images; classes by k-means on the presences and a matching to the labels, or a linear classifier. Limits
stated: "inability to model backgrounds"; one object per image; each part used once; inference by encoders, objects "not used top-down to refine the presences or poses of the parts".
*For us:* the first likelihood is our Eq. 44 term by term (presence = population, alpha = probability over the record in the reference frame, colour template = record in the
reference frame, pose = frame). The second level is the tree with a frame at each node, frames composing (OV times OP).

**Greff et al., "Multi-object representation learning with iterative variational inference" (IODINE), ICML 2019, arXiv:1903.00450.** K slots; p(x|z) = prod_i sum_k m_ik
N(x_i; mu_ik, sigma^2), m = softmax over slots, "the probability that pixel i belongs to slot k". Posterior multimodal by the permutation of the slots; iterative refinement, each
slot given the image, its mean and mask, the posterior mask p(x|mu_k)/sum_j, gradients; slots coupled only through the input ("explaining away"). For sequences: "none of the
dynamics of tracked objects (e.g. velocity) will be part of the object representation". Limits: the number of slots fixed by hand; objects assumed independent; on real images it
"segmented mostly by color". **Locatello et al., "Object-centric learning with slot attention", NeurIPS 2020, arXiv:2006.15055** (first 100 000 characters): attention normalised
over the slots, a weighted mean, a recurrent update, related by the authors to soft k-means; the decoder is the same mixture with masks; slots exchangeable, "do not specialize to
one particular type or class of object"; backgrounds spread over all slots.
**Sabour, Frosst & Hinton, "Dynamic routing between capsules", NeurIPS 2017, arXiv:1710.09829.** A capsule: a vector whose direction is the pose and whose length is the
probability that the entity exists; each capsule chooses a parent by routing by agreement (a softmax over parents): a parse tree; supervised (margin loss on the labels;
reconstruction as a regulariser). "At each location in the image, there is at most one instance of the type of entity that a capsule represents."
**Jojic & Frey, "Learning flexible sprites in video layers" (CVPR 2001):** the paper not found open. From the patent of the same authors (US 7,113,185) and from Williams &
Titsias: each sprite an appearance map and a mask, both transformed; an image is the sprites composed over a background "panorama" with the masks and their inverses, layer over
layer; learned by a variational EM; the inputs are the video, the number of layers and of sprites. **Kannan, Jojic & Frey, "Fast transformation-invariant factor analysis", NIPS
2002:** cluster c, factors y, latent image z = mu_c + Lambda_c y + noise, x = T z + noise with T a discrete transformation; "for large transformations present in the data, linear
approximation is insufficient" (hence T), while the factors "learn a linearized transformation manifold"; the EM made fast by Fourier transforms (4000 times for 256 x 256).
**Zhu & Mumford, "A stochastic grammar of images", Found. Trends Comput. Graph. Vis. 2(4), 259–362 (2006):** abstract only. An And–Or graph; "the image parsing task constructs a
most probable parse graph ... a subgraph of the And–Or graph after making choice on the Or-nodes".
**Frey & Jojic 2003:** the open copy now redirects to a login; not read.

*For us, together.* (1) Eq. 44 is the pixel likelihood of the capsule autoencoder and of IODINE, and the masks of the sprites: to attribute. (2) The tree of concepts with a frame at
each node exists as the capsule hierarchy and, as a grammar, as the And–Or graph (And = things that multiply, Or = things that are summed: the two rules of the equation check,
section 22.2). (3) Kannan et al. is our "what is left": large amounts by the frame, small ones linearly. (4) What none of them has: the frame with a step and an operator along a
stream (IODINE says so itself for velocity); the evidence as the one quantity that also counts; the fixed point of the closure; the invariants; a record that is a law in the
place of a decoder. (5) What they report as limits is where to test ours: backgrounds, several instances, the order of hiding, the permutation of the components.

**Nahum & Jacobsen, the rest (to 300 000 of 311 000 characters).** V B–C: monitored diffusion by the Martin–Siggia–Rose action with replicas (their Eqs. 79–91), the symmetric mode
of the replicas decoupling; no transfer operator with measurement and no forward and backward factors are written. VIII: the line of Nishimori as the constraint between the
strength of the coupling and the variance of the randomness; "Nishimori inference" and a gauged variant. IX: weak measurements of the density of a polymer with excluded volume
reveal its coarse geometry; of percolation, not its connectivities. X: partial quench; block spins as measurements. Appendix G: "a classical statistical mechanics problem comes
with a preferred choice of basis"; measurements "are necessarily of classical observables (corresponding to diagonal operators in the classical basis)". Appendix A: the replica
limit N -> 1, one replica "can be interpreted as the actual measured sample". *For us:* nothing to take for the stream; the remark of Appendix G is the one used in the equation
check, 22.2 (a).

## 5i. READ (2026-12-04 evening, through the fetch tool; digests): a frame with a step in the models of images — the transformed hidden Markov model; sums and products on a tree

**Frey & Jojic, "Learning graphical models of images, videos and their spatial transformations", UAI 2000 (arXiv:1301.3854).** Transformed mixture of Gaussians:
p(x, l, z, c) = N(x; G_l z, w) N(z; mu_c, Sigma_c) pi_c p_{lc}, l the index of a transformation in a set "specified beforehand", G_l a sparse matrix. **Transformed hidden Markov
model:** state s_t = (c_t, l_t); transitions p(s_t|s_{t-1}) = p(c_t|c_{t-1}) p(m(l_t, l_{t-1})) (their Eq. 8) or with the motion depending on the class (Eq. 9), m the RELATIVE
motion, zero beyond a threshold; learned (a prior on the motion can be set by hand: "disallows rest and rightward motion" in one experiment); "the forward-backward estimation of
the state sequence forces the motion to continue". No Lie group, generator or continuum limit; the closest is a factor analyser whose columns are "the derivatives of mu with
respect to continuous transformation parameters". Per-image class, no mask per pixel: object against background through the variances per pixel. "The time needed for exact
inference and learning in these models scales exponentially with the number of dimensions in the transformation manifold." Experiments: 625 translations and 5 clusters on an
outdoor video; a truck behind a gate recovered with a prior of leftward motion. (The CVPR 2000 paper of Jojic, Petrovic, Frey & Huang and Petrovic et al. 2003: abstracts only.)
*For us:* the discrete form of our Eqs. 17–19 — a frame on a grid, a step that depends on the difference of frames (a convolution), forward and backward factors, the step
distribution learned. Not there: the operator with generators and its limit, the Lax pair, the invariants, the closure, the packet (their exponential cost), the learning of the
transformations themselves. NOT CITED in the manuscript; proposed at line 730 (equation check, 23.2).

**Williams & Titsias, Neural Computation 16, 1039 (2004)** (author's copy, digest). A foreground f with a mask pi ("we sometimes refer to pi as a mask"), a background b, a
translation T_j from the set of all translations: p(x|j) = prod_p [(T_j pi)_p N(x_p; (T_j f)_p, sigma_f^2) + (1 - (T_j pi)_p) N(x_p; b_p, sigma_b^2)]; L objects in layers with a
fixed order of hiding; exact learning costs J^L; one object at a time with robust statistics. No temporal model: "does not require a video sequence and can be applied to
unordered collections of images". **Titsias & Williams, sequential learning of layered models from video** (digest): the same mixture; along a video the transformation is
searched in "a small discrete set of neighbouring transformations" around the last one — a tracker, not a transition probability; Jojic & Frey 2001 described as "a principled
generative probabilistic framework for learning a layered model allowing transparency", working on unordered sets of images.
**Kosiorek, Kim, Posner & Teh, SQAIR, NeurIPS 2018 (arXiv:1806.01794).** Per object: what, where (scale and shift), presence; the image is the SUM of the decoded objects (no
mask, no background); in time, propagation p(z_t^where | h_{t-1}) "factorised Gaussians parameterised by some function of h_{t-1}" of a recurrent network, and discovery of new
objects; inference forward in time; the evidence estimated by a bound; "can work only with simple backgrounds and static cameras".
**Kossen et al., STOVE, ICLR 2020 (arXiv:1910.02425).** p(x,z) = p(z_0)p(x_0|z_0) prod_t p(z_t|z_{t-1}) p(x_t|z_t); state = position, size, velocity, latent; transition a
Gaussian around the output of a graph network; the image model computes p(x | where) exactly with sum-product networks; inference q(z_t|z_{t-1},x_t) proportional to the product
of the proposal of the dynamics and that of the image, "resembling a Bayesian filter", forward only; trained on a bound; a fixed number of objects, rectangular supports.
*For us:* the table of the equation check, 23.2 — no work has the mixture over the record together with a frame that has a step and an operator along the stream.

**Poon & Domingos, "Sum-product networks: a new deep architecture", UAI 2011 (arXiv:1202.3732).** Sums with weights, products, leaves; complete and consistent => computes the
partition function and all marginals; a sum node = "summing out an implicit hidden variable", "a mixture model, with its children being the mixture components"; grammars as
decomposable networks (non-terminals sums, productions products); related to arithmetic circuits (Darwiche) and AND/OR graphs (Dechter & Mateescu), until then "purely
compilation targets"; the most probable state by maxima; for images, every way to split a rectangle in two (sum over the ways, product of the two parts); invariances "not
pursued". **Gogate & Dechter (arXiv:1206.3232), background on Dechter & Mateescu 2007:** OR nodes = variables ("alternative assignments"), AND nodes = assignments ("independent
subproblems, all of which need be solved"); value of an AND node the product, of an OR node the weighted sum; with a chain the tree is the ordinary one.
**Zhu & Mumford 2006, Chapter 1 (publisher's extract):** And node "a decomposition of an entity into its parts"; Or nodes "switches for alternative sub-structures"; the parse
graph after the choices; Pearl's And–Or graph "for a very different purpose"; learning starts "with manually annotated images" (the Lotus Hill set); on learning the structure
"the current literature has not made significant progress". Chapters 2–10 not read. **Zhu, Chen & Yuille, NIPS 2006** (digest): one OR node over aspects, triplets of features
with properties "independent of the scale and rotation of the triplet"; structure learned without labels: "initially we assume that all the data is generated by the background
model", propose, fit, accept when the score gains more than a threshold; images that contain the object at an unknown place; no time.
**Van Horn, "Constructing a logic of plausible inference: a guide to Cox's theorem", Int. J. Approx. Reasoning 34, 3 (2003)** (digest): requirements R1 (a single real number),
R2 (compatible with the propositional calculus), R3 (negation), R4 (a dense set of values; Halpern's counterexample without it; fails on finite domains), R5 (a continuous,
strictly increasing function for the conjunction) => product rule and sum rule; belief functions and possibility theory give up R1. **von Neumann's two processes:** confirmed
from secondary sources (process 1 the measurement, process 2 the evolution in time; p. 351 of the English edition).

## 5j. READ (2026-12-04 night, through the fetch tool; digests): who learns the generator of a concept with its amount hidden

**Rao & Ruderman, "Learning Lie groups for invariant visual perception", NIPS 1999** (author's copy). I(x) = exp(xG) I(0) + n (their Eq. 4), learned in the linear form
Delta I = x G I(0) + n; Gaussian priors on x and on G; energy E = |Delta I - x G I(0)|^2/2 sigma^2 + x^2/2 sigma_x^2 + g^T C^-1 g/2; gradient on G, with x found first by gradient
(for large amounts with the exponential and several starts); each pair alone, no filter; I(0) the "before" image (an "object network" I(0) = U r + n0 proposed); several
generators in a footnote, I(x) = exp(sum x_i G_i) I(0) + n; sigma, sigma_x, C fixed. Shifts in one dimension from 50 000 pairs, rotations.
**Sohl-Dickstein, Wang & Olshausen, arXiv:1001.1027 (2010).** E = sum_t |x(t+1) - T(mu(t)) x(t)|^2; one operator T = exp(A mu), A = U Lambda U^-1; several as an ordered product
("the ordering of the terms in the product must be maintained"; the model "no longer constitutes a Lie group for most choices"); a smoothing along each operator,
T(mu, sigma) = U exp(mu Lambda) exp(Lambda^2 sigma^2/2) U^-1; amounts by "a MAP approximation to the expectation step", no prior, no model tying them along the video; no noise
model; no template; the number of operators by comparing errors. Fifteen operators from natural movies: translations, scalings of intensity and of contrast, local mixtures.
**Cohen & Welling, ICML 2014 (arXiv:1402.4437).** y = W R(phi) W^T x + eps, W orthogonal and learned, R blocks of 2 x 2 rotations; the von Mises prior is conjugate, the posterior
of each angle in closed form (precision = energies of the two subspaces over sigma^2), the marginal likelihood p(y|x) in closed form with Bessel functions; "we train the model by
gradient descent on the marginal likelihood"; invariant = the norms of the two-dimensional subspaces, equivariant = the phases; the DFT a special case ("a probabilistic
interpretation of the DFT coefficients"); Weyl's principle; commuting compact groups only; pairs, no sequence; "a stable maximal invariant" for the coupled model left open.
**Chau, Qiu, Chen & Olshausen, arXiv:2012.12071 (2022).** I = W R(s) W^T Phi alpha + eps; Phi (shapes) and W learned from single images; s uniform on an n-torus, its posterior in
closed form and integrated on a grid of 50 points per dimension ("scales exponentially with n"); alpha by MAP; earlier works "focus solely on learning transformations but not the
discrete patterns"; compact, connected, commuting groups; noise fixed. On MNIST: horizontal stretching and shearing.
**Cadieu & Olshausen, Neural Computation 24, 827 (2012).** Complex features with amplitude and phase; amplitudes sparse and slow in time, phases uniform; second layer: log
amplitudes = B v, phase rates = D w + von Mises noise; A, B, D learned from natural movies; MAP, "noncausal". **Khan & Storkey, arXiv:2112.01641.** Content once per sequence,
motion s_t = exp(t H) s_{t-1}, H = J M learned in the latent space of an autoencoder; deterministic path; a conserved "energy". **Keurti et al., ICML 2023.** The action is given;
h(o_{t+1}) = rho(g_t) h(o_t), rho = exp of a learned network; deterministic. **Allingham et al., arXiv:2403.01946.** A prototype and x = T_eta(prototype); "we need to specify the
kinds of symmetry transformations"; learns "to what extent, if at all, those symmetries are actually present". **van der Wilk et al., NeurIPS 2018.** The likelihood "does not
distinguish between models which fit the training data equally well"; the marginal likelihood rewards the invariant one; the affine family given, the bounds of its parameters
learned on a variational bound; labels. **Scheres, J. Mol. Biol. 415, 406 (2012).** X_i = CTF_i P_phi V_k + N_i; orientations integrated over "the full five dimensions"; the
noise variance "unknown and estimated from the data", from the residuals weighted by the posteriors; the prior variance tau^2 = |V|^2/2 from the current reconstruction, times
T = 4; K given by the user.

*For us:* the table and the conclusions of the equation check, 24.2. The line Rao–Ruderman → Miao–Rao → Sohl-Dickstein → Cohen–Welling → Chau is our Eq. 9 without the step,
the count, the closure and the tree; it was cited until 2026-12-03 (old Section 3.8) and is not cited now.

## 6. Where the Lax pair and the nonlinear Schrodinger equation already sit in this problem

Two places, both in one dimension.
(a) THE REPLICAS (section 2): the moments of the evidence evolve with the quantum nonlinear Schrodinger Hamiltonian of Lieb and Liniger, solved by the Bethe ansatz; its bound states
    are quantum solitons.
(b) THE MOST PROBABLE FLUCTUATION — the "weak noise theory" of KPZ. Asking for the most probable history of the field Z (our pi) and of the noise (our background) that produces a
    given value of the free energy (our log-evidence) leads to two coupled fields, P and Q, with Q = Z the field running forwards and P its conjugate running backwards, and the most
    probable noise proportional to their product P Q. They obey
        dQ/dt = d^2Q/dx^2 + 2 g P Q^2,      -dP/dt = d^2P/dx^2 + 2 g P^2 Q,
    "a cousin of the nonlinear Schrodinger equation", of the class of Ablowitz, Kaup, Newell and Segur, with a LAX PAIR (dv/dx = U_1 v, dv/dt = U_2 v, compatibility
    d_t U_1 - d_x U_2 + [U_1, U_2] = 0), solved exactly by the inverse scattering of the Zakharov–Shabat system: scattering amplitudes with a(k, t) = a(k), b(k, t) = b(k) e^{-k^2 t},
    infinitely many conserved quantities, soliton solutions.
    [Krajenbrink & Le Doussal, Phys. Rev. Lett. 127, 064101 (2021), arXiv:2103.17215, A; Phys. Rev. E 105, 054142 (2022), arXiv:2107.13497, A; Le Doussal, J. Stat. Mech. 043201 (2020), the
    link to the Kadomtsev–Petviashvili equation, M]
    IN OUR WORDS: Q is the probability of the frame given the records before (our pi), P the factor from the records after (our beta), and their product is the posterior given all — the
    forward-times-backward structure of our Eq. 24. When the potential is not given but is the most probable one, it is proportional to that product, and the two linear equations
    close on themselves into a nonlinear, integrable one. This is the structure the user was looking for with "the concept from a Lax pair": a potential that is determined
    self-consistently by the posterior it produces. It is established for one dimension, white noise and the saddle point; whether our self-consistent game (where the potential is
    the logarithm of a probability with unknowns found by the evidence) falls in the same class is NOT known and is the question to work on.

## 6b. READ IN FULL (2026-12-01): Krajenbrink & Le Doussal, "Inverse scattering solution of the weak noise theory of the KPZ equation with flat and Brownian initial conditions",
## Phys. Rev. E 105, 054142 (2022), arXiv:2107.13497, with its supplement (the companion of the 2021 Letter, whose own text I could not open; the system and the Lax pair are the same)

- WHERE THE {P, Q} SYSTEM COMES FROM. The field Z = e^h obeys dZ/dt = Z'' + sqrt(2) T^{1/4} eta Z on 0 <= t <= 1 (weak noise = short time T). One asks for the probability that
  ln Z(0, 1) = H, through the generating function <exp(-z e^H / sqrt T)>; for small T it is a saddle point over the histories of Z and of the noise:
      dQ/dt = Q'' + 2 g P Q^2,      -dP/dt = P'' + 2 g P^2 Q,      g = -z,
  with MIXED boundary data: Q given at the START (flat: Q(x, 0) = 1; droplet: a delta), P given at the END (P(x, 1) = delta(x), the place where H is read). The most probable field is
  Z = Q, the most probable noise is P Q.
- THE LAX PAIR (their Eq. 9): d_x v = U_1 v, d_t v = U_2 v with U_1 = [[-ik/2, -g P], [Q, ik/2]], U_2 = [[A, B], [C, -A]], A = k^2/2 - g P Q, B = g(d_x - ik) P, C = (d_x + ik) Q; the
  compatibility d_t U_1 - d_x U_2 + [U_1, U_2] = 0 is the system. Scattering amplitudes: a(k, t) = a(k), b(k, t) = b(k) e^{-k^2 t}, and b~(k, t) = b~(k) e^{k^2 t}: in the scattering data
  the evolution is that of the HEAT EQUATION, forwards for one and backwards for the other. Conserved: C_1 = g int P Q, C_2 = g int P d_x Q, C_3 = g int (P d_x^2 Q + g P^2 Q^2), ...;
  the rate function comes from C_1.
- THE SOLUTION (their Eq. 18): Q = <delta| A (1 + g B A)^{-1} |delta>, P = <delta| B (1 + g A B)^{-1} |delta>, with A_t(x) a solution of the heat equation and B_t(x) of its time
  reverse (the Fourier transforms of the reflection coefficients). So the nonlinear pair is BUILT FROM TWO LINEAR SOLUTIONS, one forwards and one backwards — a dressing.
- SOLITONS: for g > 0 (attraction) poles appear in A and B and "simply generate solitons"; a soliton of rapidity kappa is q = q~ e^{-kappa x + kappa^2 t}, with conserved charges
  (mu^n - (-kappa)^n)/n; a second-order dynamical transition for the Brownian start is the breaking of the left-right symmetry by two solitons of different rapidity.
- A REMARK OF THEIRS THAT MATTERS TO US (supplement, "Schrodinger equation"): the x-equation of the Lax pair is a Schrodinger equation, f'' + (g P Q + k^2/4 + terms in Q'/Q) f = 0:
  THE POTENTIAL OF THE LAX OPERATOR IS THE PRODUCT P Q. In our reading (Q = the probability from the records before, P = the factor from the records after) the product is the
  posterior. (More exactly, see 6a': the linear problem is a Dirac system with P and Q as its two potentials; the product is what appears in its second-order form.)
- A symmetry (the fluctuation–dissipation one): if (P, Q) solves the system, so does the pair built from 1/Q(-x, -t); an extra conservation law d_t(Q'/Q) = d_x J.

## 6a'. READ IN FULL (2026-12-01, the PDF supplied by the user): Krajenbrink & Le Doussal, "The inverse scattering of the Zakharov–Shabat system solves the weak noise theory of the
## Kardar–Parisi–Zhang equation", Phys. Rev. Lett. 127, 064101 (2021), arXiv:2103.17215v3 — the Letter and its 30 pages of supplement

1. THE QUESTION. For the stochastic heat equation dZ/dt = Z'' + sqrt(2) T^{1/4} eta Z (Ito) on 0 <= t <= 1, what is the probability P(H, T) that ln Z(0, 1) = H? At short time,
   P ~ exp(-Phi(H)/sqrt T). In OUR words: how probable is it that a white background ALONE gives the log-evidence H at one frame after a stretch of stream.
2. THE ACTION. With the response field Z~, S = int int [ Z~ (d_t - d_x^2) Z - Z~^2 Z^2 - j Z ]: the term Z~^2 Z^2 is the average over the white noise. Saddle point, with Z~ = -z P,
   Q = Z, g = -z:  dQ/dt = Q'' + 2 g P Q^2,  -dP/dt = P'' + 2 g P^2 Q;  Q(x, 0) = Q_0(x) (the start), P(x, 1) = delta(x) (where H is read). Their note [70]: IF Psi SOLVES THE
   NONLINEAR SCHRODINGER EQUATION, Q = Psi and P = Psi* at imaginary time solve this system. The cost of the fluctuation is Phi(H) = g^2 int int P^2 Q^2 = int int h~^2, with
   h~ = g P Q half the most probable noise: THE COST IS THE INTEGRAL OF THE SQUARE OF THE NOISE — a quadratic cost on the potential, exactly the one of our Eq. 34.
   Equivalent form in the height: dh/dt = h'' + (h')^2 + 2 h~, -dh~/dt = h~'' - 2 (h~ h')', with h~(x, 1) = -lambda delta(x).
3. THE LAX PAIR: as in section 6b. The x-equation is a one-dimensional DIRAC equation, the system of Zakharov and Shabat, with P and Q as its two potentials (so my phrase "the
   potential is the product P Q" was loose: the product appears when the pair is reduced to one equation of second order, and as the conserved density). Scattering amplitudes:
   a(k, t) = a(k), b(k, t) = b(k) e^{-k^2 t}, b~(k, t) = b~(k) e^{k^2 t}; a a~ + b b~ = 1 (the Wronskian).
4. THE GENERAL SOLUTION, by Fredholm determinants: with A_t(x), B_t(x) the Fourier transforms of the reflection coefficients — two solutions of the HEAT equation, forwards and
   backwards — and the operators A_xt(v, v') = A_t(x + v + v'), B_xt likewise, on v, v' > 0:
        Q = <delta| A (1 + g B A)^{-1} |delta>,   P = <delta| B (1 + g A B)^{-1} |delta>,   g P Q = d_x^2 ln Det(1 + g B A).
   At order g^0, Q = A and P = B: the free forward and backward solutions. The interaction "dresses" them. The product P Q is a second logarithmic derivative of a determinant.
5. SOLITONS = operators of finite rank. Rank one: A = q~ e^{-kappa x + kappa^2 t}, B = p~ e^{-mu x - mu^2 t} give
        g P Q = (kappa + mu)^2 / (4 cosh^2[(kappa + mu)(x - x_0(t))/2]),   x_0(t) = (kappa - mu) t + y_0,   C_n = (mu^n - (-kappa)^n)/n.
   With kappa = mu the soliton stands still, g P Q = kappa^2 / cosh^2(kappa (x - y_0)), and Q = kappa e^{kappa^2 t} / cosh(kappa (x - y_0)). THIS IS OUR EQ. 34 (with D = 1: our
   ell = 2 g P Q = 2 kappa^2/cosh^2, our lambda_0 = kappa^2 the rate of growth of Q). Several solitons: a determinant of size the rank.
6. THE CASE OF A POINT START ("droplet", Q_0 = delta). Symmetry Q(x, t) = P(x, 1 - t). The nonlinear integral equation for B_1 is EQUIVALENT TO A LINEAR ONE, that of Hopf and
   Ivanov, B_1(x) = delta(x) + g Theta(-x) int_{y<0} p(x - y) B_1(y) with p the heat kernel: its n-th term is the probability that a RANDOM WALK with Gaussian steps stays negative for
   n steps and arrives at x (the theorem of Sparre Andersen). Result: r(k) = e^{i phi(k)} / sqrt(1 - g e^{-k^2}), phi(k) = - int dq/2pi  k ln(1 - g e^{-q^2}) / (q^2 - k^2).
7. CONSERVED QUANTITIES, from the Riccati equation of the pair: C_1 = g int P Q, C_2 = g int P Q', C_3 = int (g P Q'' + g^2 P^2 Q^2), ...; ln a(k) = sum C_n/(ik)^n. For the point
   start C_1 = Li_{3/2}(g)/sqrt(4 pi), and the rate function follows: Psi(z) = -Li_{5/2}(-z)/sqrt(4 pi), Phi(H) = Psi(z) - z Psi'(z), e^H = Psi'(z) — the result known from the Bethe
   ansatz, here from the saddle point alone.
8. TWO BRANCHES AND THE SPONTANEOUS SOLITON. For H below H_c = ln[zeta(3/2)/sqrt(4 pi)] the solution is "radiation" only. Above, a SOLITON APPEARS of rapidity kappa_0 with
   g = e^{-kappa_0^2}, and it dominates as H grows: Phi(H) ~ (4/3) H^{3/2} on the right, ~ (4/15 pi) |H|^{5/2} on the left, Gaussian in the middle. For large H the solution is the
   standing soliton of item 5 in a layer of width 1/kappa_0 ~ H^{-1/2}, independent of time except near the two ends; outside the layer the Gaussian of free diffusion.
9. GENERAL START: one unknown function b(k); z Psi'(z) = int dq/2pi ln(1 + z b(q) e^{-q^2}); flat start b = 1/q^2 (done in the companion, section 6b).
10. NUMERICS: the operators discretised by a quadrature of 20 points give P and Q to 1e-5.

WHAT IT MEANS FOR US.
(a) Our Eq. 34 is not an analogy: maximising the evidence under a quadratic cost on the potential IS their saddle point (the quadratic cost is minus the log-probability of a white
    Gaussian field), and our soliton is their standing soliton, kappa = mu.
(b) It gives the answer to "how does a background alone imitate a structure": by a sech^2 well of width H^{-1/2}, with probability ~ exp(-(4/3) H^{3/2} / sqrt T) in their units: the
    FALSE-ALARM tail of the evidence, with the exponent 3/2. This is the quantitative form of "what a learner has to guard against".
(c) It gives the solving machinery for the time-dependent case: two linear heat solutions (forward, backward) dressed through a determinant; solitons = finite rank; many structures =
    many solitons. For a learner this suggests: the posterior of a stream with several structures as a determinant of rank the number of structures.
(d) The linear equation of Hopf and Ivanov, a random walk that stays on one side, is what the nonlinear problem reduces to for a point start: the frame's own walk again.
(e) NOT covered: a potential tied to the records by a model; more than one dimension (the integrability is of one dimension).

## 6c. What follows for our game — DERIVED AND CHECKED (2026-12-01), not in the manuscript

By Eq. 26 of the manuscript, the derivative of the evidence per sample in the potential AT a frame is the posterior there, d lambda_0 / d ell(s) = psi_0(s)^2. Let the potential be free
with a quadratic cost: maximise lambda_0[ell] - (1/2g) int ell^2. Stationarity is ell(s) = g psi_0(s)^2 — the potential proportional to the posterior it produces, exactly the closure
"noise = P Q" above — and the eigen-equation becomes
        D psi_0'' + g psi_0^3 = lambda_0 psi_0 ,
the stationary nonlinear Schrodinger equation, with the soliton psi_0 = sqrt(kappa/2) / cosh(kappa (s - s_0)), kappa = g/(4D), lambda_0 = g^2/(16 D), ell = 2 D kappa^2 / cosh^2.
`check_selfconsistent_potential.py`: iterating ell <- g psi_0^2 from a random start converges to it; lambda_0 = 1.0005, 0.5001, 4.008 against 1, 0.5, 4 and psi_0 within 1e-3 to 1e-4
of the soliton, for (D, g) = (1, 4), (2, 4), (1, 8).
READING: a potential that is found from the evidence, with a Gaussian prior on the potential, is a soliton of the nonlinear Schrodinger equation, and its time-dependent form is the
integrable {P, Q} system with the Lax pair above. This is the precise sense in which "the concept comes from a Lax pair" in our framework — for a potential that is a FREE field with
a quadratic prior. In the game the potential is tied to the records through a model (ell = ln p(z | s; theta)), and the freedom is in theta; whether that keeps the integrable
structure is the open question. The user's earlier intuition (solitons as what learning makes; the nonlinear Schrodinger equation) is realised here exactly.

## 6d. READ (2026-12-03): Veselov & Novikov 1984; Carpentier 2020; Chakravarty & Kodama 2009 (in part). Manakov 1976 not obtained

**Veselov & Novikov, "Finite-zone, two-dimensional, potential Schrödinger operators. Explicit formulas and evolution equations", Soviet Math. Dokl. 30, 588 (1984).** Through the
fetch tool (the English translation on S. P. Novikov's page; digest). L = d dbar + V, purely potential (no magnetic term), finite-zone "with respect to the zero energy level".
Flows: dL/dt_n = [L, A_n + conj A_n] + (B_n + conj B_n) L, A_n of order 2n+1, B_n of order 2n-1 — the triples of Manakov. First flow: A_1 = d^3 + u d with dbar u = 3 dV, and
V_t = d^3 V + dbar^3 V + d(uV) + dbar(conj u V), "a new integrable two-dimensionalization of KdV"; V independent of y gives KdV. The flows keep real potentials real and keep the
spectral data AT THE ZERO ENERGY LEVEL. u is fixed by V only up to a function analytic in z (a constant c(t) for a decaying V). The potentials in closed form are
V = 2 d dbar ln theta(z U_1 + conj z U_2 - e), theta functions of a Prym variety.
**Carpentier, "Lax–Sato formulation of the Novikov–Veselov hierarchy", arXiv:2004.08489.** Digest. All the flows of the hierarchy commute (Thm 3.7); the hierarchy is two copies
of BKP coupled through the operator; "the energy level does not matter algebraically", u -> u - E. Nothing on three dimensions.
*For us.* Confirms, from the source, the text of 3.6 around Eq. 37: one level is kept (the chosen E), a whole hierarchy of commuting flows exists in two frame parameters, it
reduces to that of KdV for a record of one coordinate, and E can be any level, so E = lambda_0 is allowed (with the caveat of Taimanov that a regular record can become singular).
Two things I had not noted: (a) the first flow is not local — u is an integral of the record over the whole plane (dbar u = 3 dV), so a flat direction of the evidence in two
frame parameters moves the record everywhere at once, unlike the flow of KdV; (b) the closed forms are V = 2 d dbar ln(theta), the two-dimensional relative of our
ell = 2D d^2 ln det(1 + A). No change to the text needed.

**Chakravarty & Kodama, "Soliton solutions of the KP equation and application to shallow water waves", arXiv:0902.4433 (Stud. Appl. Math. 2009; journal data from memory).**
First 100 000 characters of the ar5iv page. KP-II: (-4u_t + 6uu_x + u_xxx)_x + 3u_yy = 0. If f solves the heat hierarchy d_{t_n} f = d_x^n f (t_2 = y), then w = d_x ln f solves
the Burgers hierarchy and u = 2 d_x^2 ln f the KP equation; f = sum a_j exp(k_j x + k_j^2 y + k_j^3 t), a_j > 0. Two terms: one line soliton, u = (1/2)(k_1 - k_2)^2 sech^2.
"Confluence of shocks in the Burgers equation corresponds to fusion of solitons." In general the solutions are classified by the cells of the totally non-negative Grassmannian:
N line solitons on one side, M - N on the other, the pattern in between fixed by a derangement. (Kodama's "KP solitons in shallow water", arXiv:1004.4607: the same, with the
resonance of Miles — below a critical angle two line solitons make a third, the Y shape.)
*For us.* It is our Eq. 39 with y the sample: f a positive solution of the equation without a record, ell = 2D d_s^2 ln f, height D(kappa_m - kappa_n)^2/2 (their (k_1 - k_2)^2/2
with D = 1). Two additions: (a) d_s ln f obeys the equation of Burgers, and beta = 1/f: the merging of two structures along a stream is the confluence of two shocks, the known
picture of KPZ (Kardar–Parisi–Zhang's paraboloids joined at kinks, section 1b) — one more link between the two literatures; (b) the full family has f a Wronskian of several
such sums, which Eq. 39 does not include: structures that cross with a shift only, and webs. Not needed in the text now.

**Manakov, Uspekhi Mat. Nauk 31(5), 245 (1976):** the page of Math-Net.Ru gives the record only (in Russian, two pages); not read. Its content is used as stated by Taimanov and
by Veselov & Novikov.

## 7. Are Eqs. 21, 24 and 26 a general way to see games — Koopman, Arnoldi and the rest?

- A dynamics has two linear operators that are adjoint to each other: the KOOPMAN operator, which carries functions of the state (what is measured) forwards, and the PERRON–FROBENIUS
  or transfer operator, also named after Ruelle, which carries probabilities. Dynamic mode decomposition and the iteration of Arnoldi approximate the eigenvalues of the first from
  data; the method of Ulam approximates the second. [Klus, Koltai & Schutte, arXiv:1512.05997, A; Brunton, Budisic, Kaiser & Kutz, "Modern Koopman theory", arXiv:2102.12086, A;
  Colbrook, arXiv:2312.00137, A; Koopman 1931, M]
- The linear games of our old text (the step from one record to the next, estimated on the stream) are on the Koopman side: they see how the averages of the RECORDS move, with no
  hidden frame. Eq. 21 is on the other side and has one thing more: it carries the probability of the hidden FRAME, and each sample WEIGHTS it by the probability of its record. It
  is a weighted transfer operator, the object of the thermodynamic formalism of Ruelle, where the leading eigenvalue is the "pressure" (our evidence per sample) and the product of
  the leading eigenfunction with that of the adjoint is the equilibrium state (our posterior) [M for Ruelle's book; the statement for Markov processes is that of section 4].
- So: yes, one frame for all of them — operators that carry a sample to the next, known by their spectrum. What separates ours is the weight and the hidden variable. The eigenvalues
  of a Koopman operator are rates and frequencies of the dynamics; the leading eigenvalue of ours is an evidence.
- THE TWO "EMERGENCES OF EIGENVALUES" ARE DIFFERENT THINGS.
  (i) In the linear game an eigenvalue of the covariance of the records comes out of the bulk of the background's eigenvalues when the stream is long enough for the size of the
      records: a transition of random matrices (in our old text, the thresholds in M/B). It concerns whether a component is seen at all.
  (ii) In Eq. 24 the leading eigenvalue stands apart from the others when the posterior of the frame is localised. With one or two frame parameters this is always so on a long stream
      (section 3) and, with a signal, at any strength (section 5): no transition, a crossover — which is what our own numerics said ("no threshold"). With three or more, and on
      trees, there is a true transition in the strength of the signal.
  So the emergence of an eigenvalue of Eq. 24 is tied to a phase transition only from three frame parameters on.

## 7b. CHAOTIC ORBITS — a section of its own (2026-12-01; the user: "an important point")

**(i) Following a chaotic orbit from noisy records** (Gerbino et al. 2025, section 5b, read in full). The frame is followed if and only if v = D_KL/dt - lambda > 0: the
information that a sample brings above the Lyapunov exponent of the motion. Below, the uncertainty grows as e^{|v| t}: chaos slowed, not stopped.

**(ii) Steering and holding a chaotic orbit** (Ott, Chaos in Dynamical Systems, 2nd ed., ch. 10, supplied by the user; read by character recognition — 10.1 and 10.3 in full, the
main statements of 10.2, 10.4–10.6):
- Two properties of chaos are used: exponential sensitivity (the Lyapunov exponent) and a complex orbit structure (the entropy). Because of them the goals of control "can, in
  principle, be achieved with only small controls. This is not so for typical nonchaotic situations."
- HOLDING (10.2, the method of Ott, Grebogi and Yorke): a chaotic attractor has embedded in it unstable periodic orbits whose number grows exponentially with the period,
  #(P) ~ exp(h_T P); any one of them is held by small kicks applied when the orbit comes near; the system can be switched from one to another; in the example, 36 unstable fixed
  points, four of them held in turn. Done in experiment with NO model, from a delay embedding of the data (Ditto et al. 1990).
- TARGETING (10.3; Shinbrot et al. 1990, 1992; Kostelich et al. 1993): to bring the orbit rapidly to a wanted place. Forward–backward method: a short segment of controls is
  carried forwards, the target backwards; both stretch exponentially, along the unstable and the stable direction, until they cross; the crossing gives the control. With noise the
  method is applied again and again along the way. In more dimensions: a tree of paths that lead to the target is computed once and stored, and the orbit is put on the nearest
  branch. Done by NASA in 1985: a parked probe with little fuel sent to a comet through the chaotic three-body dynamics.
- SYNCHRONISATION (10.4, 10.5): two chaotic systems, or a system and a copy driven by part of its signal, follow each other if the MAXIMAL TRANSVERSE LYAPUNOV EXPONENT is negative.
  Between "negative for typical orbits" and "negative for all orbits" lies BUBBLING: long stretches of agreement broken by rare bursts, set off by any noise or mismatch; beyond, the
  blow-out, with riddled basins and on–off intermittency.
- GENERALISED SYNCHRONISATION (10.6): a response of a different kind from the drive is "synchronised" if its state is a function of the state of the drive, y = Phi(x); this holds if
  the response is asymptotically stable, i.e. forgets its own start (Kocarev & Parlitz 1996). PHASE synchronisation (10.7): only a phase locks.

**(iii) How (i) and (ii) fit together, in our terms.**
- Following by Bayes and synchronising by coupling are the same task. The condition is the same: what comes in must beat what the motion loses — v > 0 in (i), a negative transverse
  exponent in (ii). Holding an orbit by control is its dual: the feedback must beat the same exponent.
- BUBBLING is the deterministic face of what we saw at gamma = 1: agreement almost always, and a rare burst where the reading leaves the truth.
- Generalised synchronisation is a concept in our sense: the response is a FUNCTION of the drive's state, learned by nobody, produced by the dynamics.

**(iv) The user's idea (2026-12-01), recorded, NOT in the paper.** A chaotic system has every kind of orbit within a small distance of where it is. A chaotic generator could
then be a compact, general form of the generator R: one generator, and a small control that selects and holds the orbit wanted — "a targeting system for learning that uses a chaotic
generator and keeps targeting". MY ASSESSMENT: the facts support the structure (exponentially many orbits in one attractor; small controls hold and reach them; possible from data
alone). The price is set by (i): each orbit is unstable, so holding it needs information at a rate above its Lyapunov exponent, at every sample; and the count of orbits is that of
the attractor, not of all functions. Whether a learned response can be coded as "which orbit" of a fixed chaotic generator is open.
The user also recalls that RESERVOIR COMPUTERS (echo state networks, liquid state machines) learn best close to the transition to chaos and not beyond. This fits (ii): a reservoir
must forget its own start to follow its input (generalised synchronisation = the "echo state" property), which holds up to the transition; near it the memory is longest.

**(v) TO READ, after the papers on the random walker are done** (all from memory — authors, titles and years to be verified):
- Control: Ott, Grebogi & Yorke, "Controlling chaos" (PRL 1990); Shinbrot, Ott, Grebogi & Yorke, "Using chaos to direct trajectories to targets" (PRL 1990); Kostelich, Grebogi,
  Ott & Yorke, higher-dimensional targeting (PRE 1993); Ditto, Rauseo & Spano, experimental control (PRL 1990); Pyragas, delayed feedback (1992).
- Synchronisation: Pecora & Carroll (PRL 1990); Rulkov, Sushchik, Tsimring & Abarbanel, generalised synchronisation (PRE 1995); Kocarev & Parlitz (PRL 1996); Ashwin, Buescu &
  Stewart and Ott & Sommerer on bubbling and blow-out (1994); Rosenblum, Pikovsky & Kurths, phase synchronisation (PRL 1996).
- Reservoirs and the edge of chaos: Jaeger, the echo state approach (2001); Maass, Natschlaeger & Markram, liquid state machines (2002); Bertschinger & Natschlaeger, "Real-time
  computation at the edge of chaos in recurrent neural networks" (2004); Legenstein & Maass (2007); Sompolinsky, Crisanti & Sommers, chaos in random networks (PRL 1988); Boedecker
  et al., information processing at the edge of chaos (2012); Lu, Hunt & Ott, attractor reconstruction by machine learning (2018); Pathak, Hunt, Girvan, Lu & Ott, model-free
  prediction of large chaotic systems (PRL 2018).
- Chaos and estimation: the filtering of chaotic systems and data assimilation; Kolmogorov–Sinai entropy and the rate of information needed to track.

## 8. What has been verified since, and what is still from memory

Verified on 2026-12-01 (records and abstracts; in the bibliography with their notes): Kac 1949 (the formula of Feynman and Kac); Zakai 1969 (the linear equation of filtering for the
unnormalised conditional density — the generator of the state plus the observation times the density: our operator); Parisi 1990 (replicas for the directed polymer in two dimensions,
"replica symmetry is weakly broken"); Mezard & Parisi 1991 (replica field theory for random manifolds, variational with replica-symmetry breaking); Zygouras 2024 (review of the
transitions of the directed polymer); Gerbino et al. 2025.
Still from memory, not cited: Donsker & Varadhan; Ruelle's Thermodynamic Formalism (1978); Kappen 2005 and Todorov 2006–2009 (control); Halpin-Healy & Zhang 1995; Baik, Ben Arous &
Peche; Offer 2018, Yuille & Coughlan 2000, Agaskar & Lu 2015, Burnashev 1982 (known through Kim & Lamacraft); Koopman & von Neumann; Kardar 1987.
LEVEL OF READING, honestly (updated 2026-12-01, late): read IN FULL — Kim & Lamacraft 2025; Gerbino, Giachetti, Le Doussal & De Luca 2026 (with supplement); Krajenbrink & Le Doussal
2021 (Letter and supplement) and 2022 (with supplement); McCulloch & Nahum 2026 (main text, first appendix); Jin & Martin 2022 (with supplement); Gerbino et al. 2025 (with supplement); Calabrese, Le Doussal & Rosso 2010; Kardar, Parisi & Zhang 1986; Chetrite & Touchette 2015 (main text and appendices A, B). Also Ott 2002, chapter 10 (by character recognition, in part: see 7b). NOT yet read in full, cited at the level of abstract, introduction or excerpts — Chetrite & Touchette 2015 (53 pages), Zdeborova & Krzakala 2016 (review), Zygouras
2024 (review), Calabrese, Le Doussal & Rosso 2010, Kardar, Parisi & Zhang 1986, Parisi 1990, Mezard & Parisi 1991, Zakai 1969, Kac 1949, Gerbino et al. 2025.

## 8b. What went into the manuscript (2026-12-01)

- After Eq. 21: the sum over paths is the formula of Feynman and Kac [kac1949]; the equation of filtering [zakai1969]; the directed polymer in a random medium, whose logarithm obeys the
  equation of Kardar, Parisi and Zhang [kpz1986], studied by replicas [parisi1990, mezardparisi1991].
- At the record that is held: the tilted operator of large deviations and the generating function of the cumulants [chetrite2015]; NEW Eq. 25, the walk of the frame given all the
  records, p(s_{t+1} | s_t, z_{1:T}) = e^{-lambda_0} psi_0(s_{t+1}) S(s_{t+1}, s_t) / psi_0(s_t), with psi_0^2 stationary (SI: the two lines of proof and the drift 2 D grad ln psi_0).
- At the record as the potential (Eq. 28): the planted directed polymer [kim2025] — one frame parameter: followed at any strength, no threshold; three or more: a threshold expected
  [zygouras2024]; no glassy phase when the model is the true one [zdeborova2016]; a long stream of background alone gathers the probability with one or two frame parameters.
- At the new concept: the potential is found from the posterior it produces; for KPZ with the most probable potential the forward and backward solutions obey nonlinear equations with a
  Lax pair [krajenbrink2021]; whether the closure of the game is of this kind is open.

### 8c. What went into the manuscript on 2026-12-03 (evening), from the readings of sections 1c, 1d, 3b, 3c, 3d, 5f, 5g

Zakai: "not yet divided by the evidence" (3.5) and the change of measure (3.6, after Eq. 29). Alberts–Khanin–Quastel: the intermediate disorder (3.6). Zygouras: heavy tails
(3.6), the times D/(gamma sigma)^4 and exponential in D/(gamma sigma)^2 (3.6, Following the frame). Mézard–Parisi, Kalman, Alspach–Sorenson, Bishop et al., Halperin–Lax,
Zittartz–Langer, Yaida: the two new paragraphs of 3.6, "One packet" and "A sum of packets". Zdeborová–Krzakala: the hard phase (3.6 and 3.7). Iba: the identities of the line of
Nishimori (3.7, the closure). Details, line numbers and what I am less sure of: equation check, sections 17.7 and 17.8.


## 9. What I would take, in order

1. CITE where our equations meet theirs: Kim & Lamacraft at the record as the potential (Eq. 27); KPZ / the directed polymer at the sentence on the sum over paths (after Eq. 21);
   Chetrite & Touchette at the record that is held (Eq. 24); Zdeborova & Krzakala where the model is said to be right or wrong.
2. USE three results as they are: the posterior process of the frame (the driven process) for the answer to a new record and the smoothing of a stream; the plateau time, as the
   length of stream needed before a frame is tracked; the expectation of a threshold from three frame parameters on, for the tests on images.
3. EXPLORE one: the P, Q system. In our game the potential is not given: it is found from the posterior that it produces. In the weak-noise theory the same closure, potential
   proportional to P Q, gives an integrable equation with a Lax pair. If our closure (Eq. 25, the derivative of the evidence) can be brought to that form for some class of ell, the
   concept would come out of a Lax pair, as the user proposed.
4. KEEP IN MIND what none of them has: a structure with a shape that is learned, generators other than a shift of position, a response, and the second step.

## 9. READ from the user's PDFs (2026-12-06): sixteen papers

How they were read: the text of each PDF extracted and read in the parts named; the older scans give rough text, and where an equation mattered the page was read as an image.

**Nishimori, Prog. Theor. Phys. 66, 1169 (1981)** — pages 1169–1172 read as images (of 13). Bond-random Ising model, H = -sum J_ij S_i S_j, bonds with distribution P(J). The
average over J rewritten with tau_ij = +-1 and exp(-2A_ij) = P(-J_ij)/P(J_ij) (his Eqs. 2–3); the gauge transformation S_i -> S_i sigma_i, tau_ij -> sigma_i sigma_j tau_ij; "the
relative probability weight of bond configurations is given by Q(J) times the partition function of the random Ising model with the effective interaction tau_ij A_ij". If
A_ij = beta J_ij the internal energy is exact, [<E>] = -(zN/2)[J_ij] (Eq. 7); the condition holds for P(J) = exp(aJ) f(J), f even, with a = beta: "the constraint a = beta reduces
one degree of freedom" — a line in the phase diagram (for +-J: exp(-2 beta J) = (1-p)/p; for Gaussian bonds beta J^2 = J_0); on it q = m in the solution of Sherrington and
Kirkpatrick. *For us:* the source of the closure of Eq. (G-closure): what the bonds were drawn with equals what they are read with.

**Zittartz & Langer, Phys. Rev. 148, 741 (1966)** — Sections I–II read. -(1/2) lap psi + V psi = E psi, V Gaussian with correlation w(r - r'); the density of low levels as an
integral over the functions V; the integrand is stationary at V(s) = -int ds' w(s-s') psi_0(s')^2 (their 2.10), which gives "a nonlinear equation determining psi_0 and E_0,
identical in form to an analogous equation obtained by HL" (2.11); for white noise one length only, and the weight is exp(-const |E|^{2-d/2}/...) (2.18), which "checks with (1.8)
for d = 1"; valid for d <= 3; the translation of the solution is a direction of zero cost and is treated apart. "The method works in one, two, or three dimensions."
**Halperin & Lax, Phys. Rev. 148, 722 (1966)** — abstract and parts of Sections 1–3. The tail of an impurity band from deep wells made by chance; "a bound-state energy E(x_0)
is estimated variationally using psi(x) = f(x - x_0), where f(x) has any fixed form", minimised over x_0 near each well; "the best choice for the function f is that which maximizes
the expected density of states"; it obeys T f - mu f(x) int f(x')^2 W(x - x') dx' = E f (3.32): "This equation looks like the Hartree equation for a particle bound in its own
self-consistent field ... the only difference ... is that in the present case we have specified E and consider mu as the eigenvalue to be found", solved "using the techniques
developed by Hartree"; or "a trial function with several parameters". One dimension, white noise: the exact exponent; three dimensions, screened charges: universal curves a(nu),
b(nu) computed, b from nu^{1/2} to nu^2. *For us:* the mean field of Hartree for the operator D p p + ell in three dimensions, with a place that is varied and a shape that is
found — a packet — for the structures that a background makes by chance; the closure posed at a given evidence, the coupling found.

**Kardar, Nucl. Phys. B 290, 582 (1987)** — abstract, introduction, start of Section 2. Interfaces in two dimensions with quenched impurities by "combining the replica method
with Bethe ansatz calculations"; the replicated interface is the ground state of n particles with an attraction on contact, a bound state; the limit n -> 0 gives the averaged free
energy, its cumulants, and the scaling T^{2/3} of the transverse fluctuations. *For us:* the bound state of the copies that Parisi 1990 starts from.

**Konopelchenko, Sidorenko & Strampp, Phys. Lett. A 157, 17 (1991)** — read (5 pages; the last section on Davey–Stewartson skimmed). "A well known example is the restriction of
the KdV flow to the pure multisoliton submanifold. In this case we impose the constraint u = sum c_k psi_k^2 on the KdV potential u and eigenfunctions psi_k." For KP: the
linear problem psi_y = psi_xx + 2u psi and its adjoint -psi*_y = psi*_xx + 2u psi*; the product psi psi* on the diagonal "acts as a generator of symmetries"; "Imposing the
symmetry constraint u = psi psi* on the linear problems leads to the nonlinear Schrödinger equation in the AKNS form", and the time flow gives the next equation of that hierarchy.
**Cheng & Li, Phys. Lett. A 157, 22 (1991)** — read (5 pages; the special solutions skimmed). The same with several pairs, u = -2 sum_j psi_j psi_j^* (their Eq. 7), giving a
multicomponent nonlinear Schrödinger system; solutions of it give solutions of KP. *For us:* Eq. (G-trace) is the first constraint; the closure ell proportional to pi beta is the
second; with several structures, Cheng and Li's.

**Nelson, Phys. Rev. 150, 1079 (1966)** — Sections I–II and the start of III. Mean forward and backward derivatives D, D_*; dx = b dt + dw forwards and dx = b_* dt + dw_*
backwards; current velocity v = (b + b_*)/2 with the equation of continuity, osmotic velocity u = (b - b_*)/2 = nu grad ln rho; mean acceleration (DD_* + D_*D)x/2 and
Newton's law; the diffusion constant hbar/2m. **Zambrini, J. Math. Phys. 27, 2307 (1986)** — abstract, Section I, and the statements of Sections III–V. "The imaginary time
version of Nelson's theory, whose existence was unknown, ... a radically new probabilistic interpretation of the heat equation"; processes of Bernstein with the densities at both
ends given, after Schrödinger; the Markovian one has as density the product of a positive solution of the heat equation with potential and one of its adjoint, with drifts
hbar grad(theta)/theta and -hbar grad(theta*)/theta*; a Newton equation in imaginary time; Section V: "a new least action principle", by optimal stochastic control, with the
classical Lagrangian. **Aharonov, Bergmann & Lebowitz, Phys. Rev. 134, B1410 (1964)** — abstract and Section II in part. An ensemble selected by both an initial and a final state
gives probabilities symmetric in time, P = Tr(D_i ... D_f ...) normalised; prediction and retrodiction are its limits. *For us:* the pair (pi, beta), its two ends, its action.

**Hirschfelder, J. Chem. Phys. 33, 1462 (1960)** — abstract and Section II in part. For a stationary state the expectation of [W, H] is zero for every W; with W a coordinate
times a momentum the virial theorem and its generalisations; their use "for determining the constants in an approximate wave function". **Epstein & Hirschfelder, Phys. Rev. 123,
1495 (1961)** — abstract, Sections I–II in part. "A sufficient condition for an optimal energy variational wave function psi_0 to satisfy the hypervirial relation (psi_0, [H, W]
psi_0) = 0 is for the trial function psi to admit variations of the form d psi/d a = (i/hbar) W psi"; W generating a point transformation of the coordinates treated in detail;
conditions for several theorems at once. *For us:* Eq. (G-packet-frame), and with time Eq. 27.3 of the equation check.

**Kalman, J. Basic Eng. 82, 35 (1960)** — abstract, introduction, statements. State-transition formulation; "a nonlinear difference (or differential) equation is derived for the
covariance matrix of the optimal estimation error"; optimal estimates as orthogonal projections, the conditional expectation for Gaussian processes; "the filtering problem is
shown to be the dual of the noise-free regulator problem". **Alspach & Sorenson, IEEE Trans. Autom. Control 17, 439 (1972)** — abstract, Sections I–III in part. "A weighted sum
of Gaussian probability density functions can be used to approximate arbitrarily closely another density function"; the posterior as a convex combination of the outputs of several
linearised filters; the number of terms grows at each step and terms are dropped or merged; better than the extended filter where the posterior has several maxima (a tracking
problem, their Fig. 6).

**Chen, Ann. Math. 65, 163 (1957)** — abstract and the statements of Theorems 2.1, 3.1, 4.2. Iterated integrals of a path; the formal series theta(alpha) = 1 + sum (int dx_{i1}
... dx_{ip}) X_{i1} ... X_{ip} in letters that do not commute; theta(alpha beta) = theta(alpha) theta(beta) (2.1); log theta(alpha) is a Lie element (4.2), of which the formula
of Baker and Hausdorff is a corollary; the integrals are tensors of the path, from which invariants under a linear group follow. **Wigner, Ann. Math. 40, 149 (1939)** — Section 1
in part. States as a linear manifold with a scalar product whose modulus squared is a probability invariant under the transformations; invariant manifolds and irreducible
representations. **Widder, Trans. Amer. Math. Soc. 55, 85 (1944)** — introduction. A solution of the heat equation "is non-negative for t > 0 if and only if it has the
Poisson–Stieltjes representation", an integral of the source solution over a non-decreasing function. NOT the statement on mixtures of exponentials on one shell (equation check,
27.6).
