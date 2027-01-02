# Equation check

*Learning from first principles via self-consistent games of concepts* — started 2026-12-02.

This document goes through the equations of the main text one group at a time. Nothing in the
manuscript is changed from here. Each section gives the equations as they stand, the question
raised, the check made (a derivation or a script), the verdict, and any proposed change, which
waits for a decision. Equation and line numbers are those of the manuscript of 2026-12-01
(main text, 20 pages).

---

## 1. Eqs. 19–21

### The equations as they stand

- **Eq. 18**, the frames of a stream: $s_k(t+1)=s_k(t)+\xi_k(t)$, with $\langle\xi_k\rangle=0$, $\langle\xi_k\xi_l\rangle=2D^{kl}$, and $p_\xi$ the density of the step.
- **Eq. 19**, the rule of Bayes for the next sample:
  $$p(\mathbf z_{1:t+1},\mathbf s_{t+1})=p(\mathbf z_{t+1}\,|\,\mathbf s_{t+1})\int d\mathbf s_t\;p_\xi(\mathbf s_{t+1}-\mathbf s_t)\;p(\mathbf z_{1:t},\mathbf s_t),\qquad \pi_t(\mathbf s_t)\equiv p(\mathbf z_{1:t},\mathbf s_t).$$
- **Eq. 20**, the integral as an operator, with $\mathbf s=\mathbf s_{t+1}$ and $p_k=\partial/\partial s_k$:
  $$\int d\mathbf s_t\,p_\xi(\mathbf s-\mathbf s_t)\,\pi_t(\mathbf s_t)=\int d\boldsymbol\xi\,p_\xi(\boldsymbol\xi)\,e^{-\xi_kp_k}\pi_t(\mathbf s)=e^{D^{kl}p_kp_l}\,\pi_t(\mathbf s).$$
- **Eq. 21**, the operator of the evidence:
  $$\pi_{t+1}=\mathcal T_{t+1}\,\pi_t,\qquad \mathcal T_t=e^{\ell(\mathbf z_t,\mathbf s)}\,e^{D^{kl}p_kp_l}.$$
  The text adds: "The two exponents do not commute … the product is kept as it stands, and the order of the samples matters."

### The question (2026-12-02)

The two factors of Eq. 19 are ordinary functions, probabilities, so they commute. Eq. 21 does not
commute. Then Eq. 21 is not consistent with Eq. 19. The suspected source is Eq. 20, where the
$p_k$ enter: the frame used is $\mathbf s=\mathbf s_t$ while the expansion is in $\mathbf s_{t+1}$, and operators that
refer to different frames should commute. The literature cited after Eq. 21 (lines 338–344) has
the same model and may show how this was fixed.

### What the check shows

Three statements, each checked below.

**(i) As functions of the new frame, the two factors commute — and Eq. 21 respects this.**
Write $f(\mathbf s)=e^{\ell(\mathbf z_{t+1},\mathbf s)}$ and $g(\mathbf s)=(K\pi_t)(\mathbf s)$, the integral of Eq. 19. Then
$\pi_{t+1}(\mathbf s)=f(\mathbf s)\,g(\mathbf s)=g(\mathbf s)\,f(\mathbf s)$. The operator of Eq. 21 applied to $\pi_t$ is exactly this product:
first $e^{D^{kl}p_kp_l}$ makes $g$ from $\pi_t$, then $e^{\ell}$ multiplies it by $f$.

**(ii) As operators on $\pi_t$, the two factors do not commute, and Eq. 19 fixes which order is meant.**
The two orders are two different things to do to $\pi_t$:

| written | what it does to $\pi_t$ | kernel, with both frames named | model |
|---|---|---|---|
| $e^{\ell}\,e^{D^{kl}p_kp_l}$ (Eq. 21) | step, then weigh by the record | $p(\mathbf z_{t+1}\,\vert\,\mathbf s_{t+1})\;p_\xi(\mathbf s_{t+1}-\mathbf s_t)$ | the record is read at the frame **after** the step: Eq. 19 |
| $e^{D^{kl}p_kp_l}\,e^{\ell}$ | weigh by the record, then step | $p(\mathbf z_{t+1}\,\vert\,\mathbf s_{t}\,)\;p_\xi(\mathbf s_{t+1}-\mathbf s_t)$ | the record is read at the frame **before** the step: another model |

So what does not commute is not $f$ with $g$. It is "move, then read the record" with "read the
record, then move".

**(iii) Eq. 20 is right, and so is its variable.** The $p_k$ act on $\pi_t$ as a function; the result
is then evaluated at $\mathbf s=\mathbf s_{t+1}$, the same frame at which $\ell$ is evaluated. The reading "they refer
to different frames" is exactly the right one: the step carries a function of $\mathbf s_t$ into a function
of $\mathbf s_{t+1}$, and the record weighs $\mathbf s_{t+1}$. Written as a kernel with both frames named, every entry
is a product of two numbers, which commute. Written as operators on one space of functions, with
one dummy variable $\mathbf s$, the order of the operators is what records which frame the record weighs.

**When would they commute?** The commutator is
$$[\ell,\,D^{kl}p_kp_l]\,h=-D^{kl}(\partial_k\partial_l\ell)\,h-2D^{kl}(\partial_k\ell)\,\partial_l h ,$$
which vanishes for every $h$ only if $D=0$ or $\ell$ does not depend on the frame: only if the frame
does not move, or the record says nothing about it. Their not commuting is the content of the
model — a record that says something about a frame that moves — not an artefact of the expansion.

**The numerical check** (`theory_figures/check_order_of_operators.py` →
`check_order_of_operators_results.txt`). A ring of 7 frames, 4 samples, records that change from
sample to sample, and $p(\mathbf z_{1:T},\mathbf s_T)$ summed by brute force over every one of the $7^5$ paths of the frame:

| computed | largest relative difference from the sum over all paths |
|---|---|
| Eq. 21 as written, $e^{\ell}e^{D pp}$ | $1.7\times10^{-15}$ |
| integral-kernel form, entries $e^{\ell(s')}\,p_\xi(s'-s)$ | $1.7\times10^{-15}$ |
| the other order, $e^{D pp}e^{\ell}$ | $13.5$ (wrong) |
| the other order, against the brute-force sum of the model with the record read at $\mathbf s_{t-1}$ | $3.2\times10^{-15}$ |

And: as functions, $\max|fg-gf|=0$; as operators, $\max|EK-KE|=0.30$.

### What the literature does

Every paper read uses the order of Eq. 19 — the step, then the weight at the new frame:

- Calabrese, Le Doussal & Rosso (2010), their Eq. 5: $Z(x,t+1)=\big(Z(x-\tfrac12,t)+Z(x+\tfrac12,t)\big)\,e^{-\beta V(x,\,t+1)}$.
- Gerbino, Giachetti, Le Doussal & De Luca (2026), their Eq. 5: $z_j(t+1)=B(a_j)\,[z_{j-1}(t)+z_{j+1}(t)]$.
- McCulloch & Nahum (2026), their Eq. 5: $Z_{t+1}(x)=e^{\Delta'\eta_{t+1}(x)}\sum_yK(x\,|\,y)\,Z_t(y)$.
- Kim & Lamacraft (2025), their forward recursion (their Eq. 12), as recorded in the reading notes.
- In filtering this is the predict–update cycle: the prediction of the frame by the step, then the update by the rule of Bayes.

None of them "fixes" the non-commutation, because it is the content. What they do with it:

- they write the recursion as a kernel or a transfer matrix, as in the table above;
- for the spectrum, they symmetrise it, $e^{V/2}\,K\,e^{V/2}$, which has the same eigenvalues; this is what the manuscript does in Eq. 23;
- in the continuum, where a sample is a short time $dt$ and the step and a record that varies smoothly with the frame are both of order $dt$, the two orders differ by $O(dt^2)$ per step and the difference disappears in the limit. With samples of finite size, which is our case, it does not.

### Verdict

Eqs. 19, 20 and 21 are consistent, and Eq. 21 is exact. The order of the two factors is the one
Eq. 19 fixes: the step, then the record at the new frame. The non-commutation is not introduced by
the expansion; it records that the frame moves between records. **No change of the model is
needed.**

### What the text could say better (proposal; decision of 2026-12-02 below)

The question shows that a reader can be misled; the text can prevent it.

1. **After Eq. 19**, name both frames in the kernel:
   > Each sample acts by the kernel $\mathcal T_{t+1}(\mathbf s_{t+1},\mathbf s_t)=p(\mathbf z_{t+1}\,|\,\mathbf s_{t+1})\;p_\xi(\mathbf s_{t+1}-\mathbf s_t)$, a product of two probabilities: the record weighs the new frame, and the step joins it to the old one.

2. **After Eq. 21**, replace "The two exponents do not commute, $\ell$ being a function of $\mathbf s$ … and the order of the samples matters." with:
   > As operators on $\pi_t$ the two factors do not commute, $[p_k,\ell]=\partial\ell/\partial s_k$, as a potential and a momentum. Their order is the one of Eq. 19: $e^{\ell}e^{D^{kl}p_kp_l}$ reads the record at the frame after the step, and $e^{D^{kl}p_kp_l}e^{\ell}$ would read it at the frame before, which is another model. They commute only when $D=0$ or $\ell$ does not depend on the frame: their not commuting is the statement that the record says something of a frame that moves. The product is kept as it stands, and the order of the samples matters.

### Decision (2026-12-02)

Option 2 adopted; option 1 not adopted. The sentence after Eq. 21 now reads:

> As operators on $\pi_t$ the two factors do not commute, $\ell$ being a function of $\mathbf s$ and $p_k$ the derivative in $s_k$, $[p_k,\ell]=\partial\ell/\partial s_k$, as a potential and a momentum. Their order is the one of Eq. 19: $e^{\ell}e^{D^{kl}p_kp_l}$ reads the record at the frame after the step, and $e^{D^{kl}p_kp_l}e^{\ell}$ would read it at the frame before, which is another model. They commute only when $D^{kl}=0$ or $\ell$ does not depend on the frame: their not commuting is the statement that the record says something of a frame that moves. The two exponentials are not one exponential of the sum, the product is kept as it stands, and the order of the samples matters.

Equation numbers unchanged; main text 20 pages, SI 15. **Section 1 closed.**


---

## 2. Derivation of $\beta_t$

### The equation as it stands

SI S5, paragraph "A record that is held" (line 308 of the SI of 2026-12-01):

> The records that come after sample $t$, up to the last, $T$, multiply the probability of its frame by $\beta_t(\mathbf s)=p(\mathbf z_{t+1:T}\,|\,\mathbf s_t=\mathbf s)$, which obeys $\beta_t=e^{D^{kl}p_kp_l}e^{\ell}\beta_{t+1}$, the adjoint of $\mathcal T$; with $\beta_t=e^{-\ell/2}\tilde\beta_t$ this is $\tilde\beta_t=\mathcal S\tilde\beta_{t+1}$, so that $\beta_t\to e^{-\ell/2}\psi_0$. The posterior given all the records, $p(\mathbf s_t\,|\,\mathbf z_{1:T})$, is the product $\pi_t\beta_t\propto\psi_0^2$ …

### The question (2026-12-02)

Give the detailed steps of $\beta_t=e^{D^{kl}p_kp_l}e^{\ell}\beta_{t+1}$.

### The derivation, step by step

The model is that of Eqs. 18–19: the frames walk, $p(\mathbf s_{t+1}\,|\,\mathbf s_t)=p_\xi(\mathbf s_{t+1}-\mathbf s_t)$, and a record depends on its own frame alone, $p(\mathbf z_t\,|\,\mathbf s_t,\text{anything else})=e^{\ell(\mathbf z_t,\mathbf s_t)}$. Records are written $\mathbf z_{a:b}$ for samples $a$ to $b$.

**Step 1 — the definition and the last sample.**
$$\beta_t(\mathbf s_t)\equiv p(\mathbf z_{t+1:T}\,|\,\mathbf s_t),\qquad \beta_T\equiv1 ,$$
since after the last sample there are no records left to explain.

**Step 2 — bring in the next frame and sum over it.**
$$\beta_t(\mathbf s_t)=\int d\mathbf s_{t+1}\;p(\mathbf z_{t+1:T},\mathbf s_{t+1}\,|\,\mathbf s_t).$$

**Step 3 — the product rule, peeling off the next frame, then the next record.**
$$p(\mathbf z_{t+1:T},\mathbf s_{t+1}\,|\,\mathbf s_t)=p(\mathbf z_{t+2:T}\,|\,\mathbf z_{t+1},\mathbf s_{t+1},\mathbf s_t)\;\;p(\mathbf z_{t+1}\,|\,\mathbf s_{t+1},\mathbf s_t)\;\;p(\mathbf s_{t+1}\,|\,\mathbf s_t).$$

**Step 4 — the two statements of the model, factor by factor.**
- First factor: the records after $t+1$ depend only on the frames after $t+1$, and these depend on the past only through $\mathbf s_{t+1}$ (the walk is Markov). Given $\mathbf s_{t+1}$, neither $\mathbf z_{t+1}$ nor $\mathbf s_t$ adds anything: $p(\mathbf z_{t+2:T}\,|\,\mathbf z_{t+1},\mathbf s_{t+1},\mathbf s_t)=\beta_{t+1}(\mathbf s_{t+1})$.
- Second factor: the record depends on its own frame alone: $p(\mathbf z_{t+1}\,|\,\mathbf s_{t+1},\mathbf s_t)=e^{\ell(\mathbf z_{t+1},\mathbf s_{t+1})}$.
- Third factor: the step: $p(\mathbf s_{t+1}\,|\,\mathbf s_t)=p_\xi(\mathbf s_{t+1}-\mathbf s_t)$.

Hence, as a recursion with both frames named,
$$\boxed{\;\beta_t(\mathbf s_t)=\int d\mathbf s_{t+1}\;p_\xi(\mathbf s_{t+1}-\mathbf s_t)\;e^{\ell(\mathbf z_{t+1},\mathbf s_{t+1})}\;\beta_{t+1}(\mathbf s_{t+1})\;}$$
— the same kernel as the forward recursion, $p(\mathbf z_{t+1}|\mathbf s_{t+1})\,p_\xi(\mathbf s_{t+1}-\mathbf s_t)$, now integrated over its first argument instead of its second.

**Step 5 — the record first, as a multiplication.** Call $h(\mathbf s)=e^{\ell(\mathbf z_{t+1},\mathbf s)}\beta_{t+1}(\mathbf s)$. Going backwards, the record of sample $t+1$ is met *before* the step back to $\mathbf s_t$, so the multiplication acts first: $h=e^{\ell}\beta_{t+1}$.

**Step 6 — the step as an operator.** With $\mathbf s=\mathbf s_t$ and $\boldsymbol\xi=\mathbf s_{t+1}-\mathbf s_t$, so that $\mathbf s_{t+1}=\mathbf s+\boldsymbol\xi$:
$$\int d\mathbf s_{t+1}\,p_\xi(\mathbf s_{t+1}-\mathbf s)\,h(\mathbf s_{t+1})=\int d\boldsymbol\xi\;p_\xi(\boldsymbol\xi)\;h(\mathbf s+\boldsymbol\xi)=\int d\boldsymbol\xi\;p_\xi(\boldsymbol\xi)\;e^{+\xi_kp_k}h(\mathbf s)=\big\langle e^{+\xi_kp_k}\big\rangle\,h(\mathbf s).$$
The sign is $+$: going back, the function is read *ahead* by the step, where in Eq. 20 it was read behind, $e^{-\xi_kp_k}$. For a step of zero mean, $\langle e^{\pm\xi_kp_k}\rangle=1+\tfrac12\langle\xi_k\xi_l\rangle p_kp_l\pm\tfrac16\langle\xi_k\xi_l\xi_m\rangle p_kp_lp_m+\dots$; the two signs agree when the odd moments vanish, a symmetric step, and for a Gaussian step both are $e^{D^{kl}p_kp_l}$.

**Step 7 — put together.**
$$\beta_t=e^{D^{kl}p_kp_l}\,e^{\ell(\mathbf z_{t+1},\mathbf s)}\,\beta_{t+1}.$$
The order is the reverse of the forward one, $e^{\ell}e^{D^{kl}p_kp_l}$: first the record of sample $t+1$, then the step back.

**Step 8 — why "the adjoint".** The forward operator $\mathcal T_{t+1}=e^{\ell}K$ has the kernel $\mathcal T_{t+1}(\mathbf s',\mathbf s)=e^{\ell(\mathbf s')}p_\xi(\mathbf s'-\mathbf s)$. Its adjoint has the kernel $\mathcal T^\dagger_{t+1}(\mathbf s,\mathbf s')=\mathcal T_{t+1}(\mathbf s',\mathbf s)$, i.e. it integrates over $\mathbf s'$, which is the boxed recursion: $\beta_t=\mathcal T^\dagger_{t+1}\beta_{t+1}=K^\dagger e^{\ell}\beta_{t+1}$, with $(e^{\ell})^\dagger=e^{\ell}$ a real function. For a symmetric step $K^\dagger=K=e^{D^{kl}p_kp_l}$, which gives Step 7. In general the adjoint is of $\mathcal T_{t+1}$, the operator of the next sample; for a held record it is $\mathcal T$.

**Step 9 — the symmetric form.** Put $\beta_t=e^{-\ell/2}\tilde\beta_t$ (a held record, the same $\ell$ at every sample):
$$e^{-\ell/2}\tilde\beta_t=e^{D^{kl}p_kp_l}\,e^{\ell}\,e^{-\ell/2}\tilde\beta_{t+1}=e^{D^{kl}p_kp_l}\,e^{\ell/2}\tilde\beta_{t+1}\;\;\Longrightarrow\;\;\tilde\beta_t=e^{\ell/2}e^{D^{kl}p_kp_l}e^{\ell/2}\,\tilde\beta_{t+1}=\mathcal S\,\tilde\beta_{t+1},$$
the same $\mathcal S$ as forwards (Eq. 23).

**Step 10 — far from the end.** $\tilde\beta_t=\mathcal S^{\,T-t}\tilde\beta_T$ with $\tilde\beta_T=e^{\ell/2}\beta_T=e^{\ell/2}$; expanding on the eigenfunctions, $\tilde\beta_t=\sum_ne^{\lambda_n(T-t)}\psi_n\langle\psi_n|e^{\ell/2}\rangle\to e^{\lambda_0(T-t)}\langle\psi_0|e^{\ell/2}\rangle\,\psi_0$ when $T-t$ is large against the inverse of the gap $\lambda_0-\lambda_1$. So $\beta_t\propto e^{-\ell/2}\psi_0$.

**Step 11 — the posterior given all the records.** By the product rule and Step 4 (the records after $t$ depend on the past only through $\mathbf s_t$):
$$p(\mathbf s_t,\mathbf z_{1:T})=p(\mathbf z_{1:t},\mathbf s_t)\;p(\mathbf z_{t+1:T}\,|\,\mathbf s_t,\mathbf z_{1:t})=\pi_t(\mathbf s_t)\,\beta_t(\mathbf s_t),$$
and with $\pi_t\propto e^{\ell/2}\psi_0$ (forwards) and $\beta_t\propto e^{-\ell/2}\psi_0$ (backwards), $p(\mathbf s_t\,|\,\mathbf z_{1:T})\propto\psi_0^2$, for $t$ far from both ends.

### The numerical check

`theory_figures/check_backward_factor.py` → `check_backward_factor_results.txt`. A ring of 6 frames, 5 samples, records that change from sample to sample; $\beta_t$ and the posterior summed by brute force over every path of the frame:

| computed | largest relative difference from the sum over all paths |
|---|---|
| $\beta_t$ by the recursion with the adjoint, $K^\dagger e^{\ell}$, symmetric step | $9\times10^{-16}$ |
| $\beta_t$ by the recursion with the adjoint, step with a drift | $5\times10^{-16}$ |
| $\beta_t$ with $K$ not transposed, step with a drift | $0.72$ (wrong) |
| posterior given all the records, $\pi_t\beta_t$ normalised (both steps) | $\le6\times10^{-15}$ |

A held record on a ring of 40 frames, 60 samples, the middle sample: $\beta_t$ against $e^{-\ell/2}\psi_0$, $1.8\times10^{-8}$; the posterior against $\psi_0^2$, $1.3\times10^{-8}$.

### Verdict

The SI statement is correct. Three things are implicit in it and are worth knowing:

1. **The step back is $\langle e^{+\xi_kp_k}\rangle$**, the adjoint of the step forward. It equals $e^{D^{kl}p_kp_l}$ because the step is symmetric; with a drift or a skewed step the backward operator differs from the forward one (the check: $0.72$ when it is not transposed). The same symmetry is what makes $\mathcal S$ its own adjoint ("the step being so"). The main text's remark after Eq. 20, that for any other step the exponent is $\ln\langle e^{-\xi_kp_k}\rangle$, holds forwards; backwards the sign of the odd cumulants changes.
2. **"The adjoint of $\mathcal T$" is, in general, of $\mathcal T_{t+1}$**, the operator of the next sample, with $\ell(\mathbf z_{t+1},\cdot)$; for a held record they coincide.
3. **The limit needs a gap and $t$ far from $T$**, and starts from $\beta_T=1$.

### What the text could say better (proposal, awaiting decision)

Replace the sentence in SI S5 by the short derivation (Steps 2–4 and 7–8), so that a reader can follow it:

> The records that come after sample $t$, up to the last, $T$, multiply the probability of its frame by $\beta_t(\mathbf s_t)=p(\mathbf z_{t+1:T}\,|\,\mathbf s_t)$, with $\beta_T=1$. Summing over the next frame and using the two statements of the model, the frames walk and a record depends on its own frame alone, $\beta_t(\mathbf s_t)=\int d\mathbf s_{t+1}\,p_\xi(\mathbf s_{t+1}-\mathbf s_t)\,e^{\ell(\mathbf z_{t+1},\mathbf s_{t+1})}\,\beta_{t+1}(\mathbf s_{t+1})$: the integral kernel of Eq. 19 integrated over its first frame instead of its second, that is $\beta_t=\mathcal T^\dagger_{t+1}\beta_{t+1}$. Going back, the record is met before the step, and the step reads the function ahead, $\langle e^{+\xi_kp_k}\rangle$, which for a symmetric step is $e^{D^{kl}p_kp_l}$: $\beta_t=e^{D^{kl}p_kp_l}e^{\ell}\beta_{t+1}$. With $\beta_t=e^{-\ell/2}\tilde\beta_t$ …

(the rest as it stands).


### Decision (2026-12-02)

Adopted, with the reason for the adjoint added. The SI sentence is replaced by the derivation: the definition with $\beta_T=1$; the next frame brought in by the product rule and reduced by the two statements of the model (a displayed equation); the integral kernel of Eq. 19 integrated over its first frame instead of its second; **why the adjoint**:

> An operator whose kernel is that of another with its two arguments exchanged is its adjoint, $\iint d\mathbf s'\,d\mathbf s\,f(\mathbf s')\,\mathcal T(\mathbf s',\mathbf s)\,g(\mathbf s)=\langle f|\mathcal Tg\rangle=\langle\mathcal T^\dagger f|g\rangle$, so that $\beta_t=\mathcal T^\dagger_{t+1}\beta_{t+1}$. The adjoint is what the evidence asks for: $\langle\beta_t|\pi_t\rangle=\langle\mathcal T^\dagger_{t+1}\beta_{t+1}|\pi_t\rangle=\langle\beta_{t+1}|\mathcal T_{t+1}\pi_t\rangle=\langle\beta_{t+1}|\pi_{t+1}\rangle$, so that $\int\pi_t\beta_t\,d\mathbf s=p(\mathbf z_{1:T})$ at every sample: the same evidence whichever sample the stream is cut at.

then the operator form (record first, the step back $\langle e^{+\xi_kp_k}\rangle$ with the opposite sign to Eq. 20, equal to $e^{D^{kl}p_kp_l}$ for a symmetric step, the adjoint of the step forward otherwise), the symmetric form with the same $\mathcal S$, and the limit from $\tilde\beta_T=e^{\ell/2}$ with $T-t$ large against the inverse of the gap.

Added check (`check_backward_factor.py`, part 5): with records that change and a drifting step, $\int\pi_t\beta_t\,d\mathbf s/p(\mathbf z_{1:T})=1.000000000000000$ at each of the samples $0,\dots,5$.

Main text 20 pages (unchanged), SI 15 pages. **Section 2 closed.**


---

## 3. Eqs. 25–26, and the integral kernel of $\mathcal S$

### The equations as they stand

- **Eq. 23** (a record that is held): $\mathcal S=e^{-\ell/2}\mathcal T e^{\ell/2}=e^{\ell/2}e^{D^{kl}p_kp_l}e^{\ell/2}$, with $\mathcal S\psi_n=e^{\lambda_n}\psi_n$, $\lambda_0$ the largest.
- **Eq. 25**, the walk of the frame given all the records:
  $$p(\mathbf s_{t+1}\,|\,\mathbf s_t,\mathbf z_{1:T})=e^{-\lambda_0}\,\frac{\psi_0(\mathbf s_{t+1})}{\psi_0(\mathbf s_t)}\,\mathcal S(\mathbf s_{t+1},\mathbf s_t),$$
  "with $\mathcal S(\mathbf s',\mathbf s)$ the integral kernel of $\mathcal S$ … of which $\psi_0^2$ is the stationary law".
- **Eq. 26**, the derivative of the evidence:
  $$\frac{\partial\lambda_0}{\partial\theta}=\int d\mathbf s\;\psi_0(\mathbf s)^2\,\frac{\partial\ell}{\partial\theta},$$
  "the average over the posterior of the derivative of the logarithm of the probability … the theorem of Hellmann and Feynman".
- **SI S5**: "For a small step it is a diffusion with the coefficients $D^{kl}$ and the drift $2D^{kl}\partial_l\ln\psi_0$."

### The question (2026-12-02)

Give the detailed steps of Eqs. 25 and 26, including the computation of the integral kernel of $\mathcal S$.

### A. The integral kernel of $\mathcal S$

**A1 — what a kernel is.** An operator $\mathcal A$ on functions of the frame has the kernel $\mathcal A(\mathbf s',\mathbf s)$ if $(\mathcal Af)(\mathbf s')=\int d\mathbf s\,\mathcal A(\mathbf s',\mathbf s)\,f(\mathbf s)$. The integral kernel of a product is the integral of the product of kernels over the frame in between: $(\mathcal A\mathcal B)(\mathbf s',\mathbf s)=\int d\mathbf u\,\mathcal A(\mathbf s',\mathbf u)\,\mathcal B(\mathbf u,\mathbf s)$.

**A2 — the integral kernel of a function of the frame.** Multiplying by $e^{\ell/2}$ is $(e^{\ell/2}f)(\mathbf s')=e^{\ell(\mathbf s')/2}f(\mathbf s')=\int d\mathbf s\;e^{\ell(\mathbf s')/2}\,\delta(\mathbf s'-\mathbf s)\,f(\mathbf s)$, so its integral kernel is $e^{\ell(\mathbf s')/2}\delta(\mathbf s'-\mathbf s)$: diagonal.

**A3 — the integral kernel of the step.** By Eq. 20 read backwards, $(e^{D^{kl}p_kp_l}f)(\mathbf s')=\int d\boldsymbol\xi\,p_\xi(\boldsymbol\xi)\,f(\mathbf s'-\boldsymbol\xi)=\int d\mathbf s\;p_\xi(\mathbf s'-\mathbf s)\,f(\mathbf s)$, so its integral kernel is $K(\mathbf s',\mathbf s)=p_\xi(\mathbf s'-\mathbf s)$. The same follows from the generator directly: on a plane wave, $p_k e^{i\mathbf q\cdot\mathbf s}=iq_k\,e^{i\mathbf q\cdot\mathbf s}$, so $e^{D^{kl}p_kp_l}e^{i\mathbf q\cdot\mathbf s}=e^{-D^{kl}q_kq_l}e^{i\mathbf q\cdot\mathbf s}$; writing $f$ as a sum of plane waves,
$$K(\mathbf s',\mathbf s)=\int\frac{d^N\mathbf q}{(2\pi)^N}\,e^{-D^{kl}q_kq_l+i\mathbf q\cdot(\mathbf s'-\mathbf s)}=\frac{1}{(4\pi)^{N/2}\sqrt{\det D}}\;\exp\!\Big(-\tfrac14\,(s'-s)_k\,(D^{-1})^{kl}\,(s'-s)_l\Big),$$
the Gaussian of covariance $2D^{kl}$, which is $p_\xi$ for a Gaussian step. It depends on $\mathbf s'-\mathbf s$ only through a quadratic form, so $K(\mathbf s',\mathbf s)=K(\mathbf s,\mathbf s')$.

**A4 — the integral kernel of $\mathcal S$.** By A1–A3,
$$\mathcal S(\mathbf s',\mathbf s)=\iint d\mathbf u\,d\mathbf v\;e^{\ell(\mathbf s')/2}\delta(\mathbf s'-\mathbf u)\;p_\xi(\mathbf u-\mathbf v)\;e^{\ell(\mathbf v)/2}\delta(\mathbf v-\mathbf s)=\boxed{\;e^{\ell(\mathbf s')/2}\;p_\xi(\mathbf s'-\mathbf s)\;e^{\ell(\mathbf s)/2}\;}$$
Likewise $\mathcal T(\mathbf s',\mathbf s)=e^{\ell(\mathbf s')}\,p_\xi(\mathbf s'-\mathbf s)$, and $\mathcal S(\mathbf s',\mathbf s)=e^{-\ell(\mathbf s')/2}\,\mathcal T(\mathbf s',\mathbf s)\,e^{\ell(\mathbf s)/2}$: half the record moved from the new frame to the old one.

**A5 — what follows.** (i) $\mathcal S(\mathbf s',\mathbf s)=\mathcal S(\mathbf s,\mathbf s')$, because $p_\xi$ is symmetric: $\mathcal S$ is its own adjoint, its eigenvalues are real and its eigenfunctions orthogonal. (ii) Every entry is positive: by the theorem of Perron and Frobenius (Krein and Rutman on a bounded domain), the largest eigenvalue is simple and its eigenfunction $\psi_0$ can be taken positive everywhere — which is what lets Eq. 25 divide by $\psi_0$.

### B. Eq. 25, step by step

**B1 — the conditional as a ratio.** $p(\mathbf s_{t+1}\,|\,\mathbf s_t,\mathbf z_{1:T})=p(\mathbf s_{t+1},\mathbf s_t,\mathbf z_{1:T})\,/\,p(\mathbf s_t,\mathbf z_{1:T})$.

**B2 — the numerator**, by the product rule along the stream and the two statements of the model (the frames walk; a record depends on its own frame alone):
$$p(\mathbf s_{t+1},\mathbf s_t,\mathbf z_{1:T})=\underbrace{p(\mathbf z_{1:t},\mathbf s_t)}_{\pi_t(\mathbf s_t)}\;p_\xi(\mathbf s_{t+1}-\mathbf s_t)\;e^{\ell(\mathbf z_{t+1},\mathbf s_{t+1})}\;\underbrace{p(\mathbf z_{t+2:T}\,|\,\mathbf s_{t+1})}_{\beta_{t+1}(\mathbf s_{t+1})}.$$

**B3 — the denominator**, by Step 11 of Section 2: $p(\mathbf s_t,\mathbf z_{1:T})=\pi_t(\mathbf s_t)\,\beta_t(\mathbf s_t)$.

**B4 — the ratio, exact for any records:** $\pi_t$ cancels,
$$p(\mathbf s_{t+1}\,|\,\mathbf s_t,\mathbf z_{1:T})=\frac{p_\xi(\mathbf s_{t+1}-\mathbf s_t)\;e^{\ell(\mathbf z_{t+1},\mathbf s_{t+1})}\;\beta_{t+1}(\mathbf s_{t+1})}{\beta_t(\mathbf s_t)} .$$
Given all the records, the next frame depends on the past records not at all, only on the future ones. This is the general form already in the SI.

**B5 — a held record, far from the end.** By Step 10 of Section 2, $\beta_t=c\,e^{\lambda_0(T-t)}e^{-\ell/2}\psi_0$ with one constant $c$, so
$$\frac{\beta_{t+1}(\mathbf s_{t+1})}{\beta_t(\mathbf s_t)}=e^{-\lambda_0}\,\frac{e^{-\ell(\mathbf s_{t+1})/2}\,\psi_0(\mathbf s_{t+1})}{e^{-\ell(\mathbf s_t)/2}\,\psi_0(\mathbf s_t)} .$$

**B6 — insert in B4 and collect the factors of the record:** $e^{\ell(\mathbf s_{t+1})}e^{-\ell(\mathbf s_{t+1})/2}=e^{\ell(\mathbf s_{t+1})/2}$ and $e^{+\ell(\mathbf s_t)/2}$ from the denominator:
$$p(\mathbf s_{t+1}\,|\,\mathbf s_t,\mathbf z_{1:T})=e^{-\lambda_0}\,\frac{\psi_0(\mathbf s_{t+1})}{\psi_0(\mathbf s_t)}\;\underbrace{e^{\ell(\mathbf s_{t+1})/2}\,p_\xi(\mathbf s_{t+1}-\mathbf s_t)\,e^{\ell(\mathbf s_t)/2}}_{\mathcal S(\mathbf s_{t+1},\mathbf s_t)\ \text{by A4}} ,$$
which is Eq. 25.

**B7 — it is a probability.** $\int d\mathbf s'\,\mathcal S(\mathbf s',\mathbf s)\,\psi_0(\mathbf s')=(\mathcal S^\dagger\psi_0)(\mathbf s)=(\mathcal S\psi_0)(\mathbf s)=e^{\lambda_0}\psi_0(\mathbf s)$, by the symmetry of A5; so the right-hand side of Eq. 25 integrates to one over $\mathbf s_{t+1}$.

**B8 — $\psi_0^2$ is its stationary law.** $\int d\mathbf s\,\psi_0(\mathbf s)^2\,e^{-\lambda_0}\frac{\psi_0(\mathbf s')}{\psi_0(\mathbf s)}\mathcal S(\mathbf s',\mathbf s)=e^{-\lambda_0}\psi_0(\mathbf s')\,(\mathcal S\psi_0)(\mathbf s')=\psi_0(\mathbf s')^2$.

**B9 — the mean step: a correction to the SI.** For a Gaussian step the mean of the walk given the records is, exactly and for a step of any size,
$$\big\langle s_{k,t+1}-s_{k,t}\big\rangle=2D^{kl}\,\partial_l\ln\beta_t(\mathbf s_t).$$
Proof: by B4 the law of $\mathbf s_{t+1}$ is $p_\xi(\mathbf s_{t+1}-\mathbf s_t)\,f(\mathbf s_{t+1})/\beta_t(\mathbf s_t)$ with $f=e^{\ell}\beta_{t+1}$. For a Gaussian, $\int d\boldsymbol\xi\,p_\xi(\boldsymbol\xi)\,\xi_k\,f(\mathbf s+\boldsymbol\xi)=2D^{kl}\int d\boldsymbol\xi\,p_\xi(\boldsymbol\xi)\,\partial_lf(\mathbf s+\boldsymbol\xi)$ (the identity of Stein: $\xi_kp_\xi=-2D^{kl}\partial_{\xi_l}p_\xi$, then an integration by parts). The integral is the step applied to $f$, which is $\beta_t$ by Section 2; the step commutes with the derivative. So the mean is $2D^{kl}\partial_l\beta_t/\beta_t$. For a held record $\beta_t\propto e^{-\ell/2}\psi_0$, and the drift is
$$2D^{kl}\partial_l\ln\big(e^{-\ell/2}\psi_0\big)=2D^{kl}\partial_l\ln\psi_0-D^{kl}\partial_l\ell ,$$
not $2D^{kl}\partial_l\ln\psi_0$ as the SI says. The two agree only when the record changes the probability by little in one sample, the limit in which $\mathcal S$ is the exponential of $\mathcal L$: there $\ell$ is of the order of the time of one sample and its term drops out. This is the transform of Doob with the factor of the future, $h=\beta$, as in Chetrite & Touchette.

### C. Eq. 26, step by step

**C1 — the derivative of $\mathcal S$.** For an unknown $\theta$ of $\ell$ (not of the step), $\partial_\theta e^{\ell/2}=\tfrac12\ell_\theta e^{\ell/2}$ with $\ell_\theta=\partial\ell/\partial\theta$, a function of the frame. So
$$\partial_\theta\mathcal S=\tfrac12\ell_\theta\,e^{\ell/2}e^{D^{kl}p_kp_l}e^{\ell/2}+e^{\ell/2}e^{D^{kl}p_kp_l}e^{\ell/2}\,\tfrac12\ell_\theta=\tfrac12\big(\ell_\theta\,\mathcal S+\mathcal S\,\ell_\theta\big),$$
or, on the kernel, $\partial_\theta\mathcal S(\mathbf s',\mathbf s)=\tfrac12\big(\ell_\theta(\mathbf s')+\ell_\theta(\mathbf s)\big)\mathcal S(\mathbf s',\mathbf s)$.

**C2 — differentiate the eigenvalue equation.** With $\mathcal S\psi_0=e^{\lambda_0}\psi_0$ and $\langle\psi_0|\psi_0\rangle=1$:
$$(\partial_\theta\mathcal S)\psi_0+\mathcal S\,\partial_\theta\psi_0=(\partial_\theta e^{\lambda_0})\,\psi_0+e^{\lambda_0}\,\partial_\theta\psi_0 .$$

**C3 — project on $\psi_0$.** $\langle\psi_0|\partial_\theta\mathcal S|\psi_0\rangle+\langle\psi_0|\mathcal S|\partial_\theta\psi_0\rangle=\partial_\theta e^{\lambda_0}+e^{\lambda_0}\langle\psi_0|\partial_\theta\psi_0\rangle$. Because $\mathcal S$ is its own adjoint (A5), $\langle\psi_0|\mathcal S|\partial_\theta\psi_0\rangle=\langle\mathcal S\psi_0|\partial_\theta\psi_0\rangle=e^{\lambda_0}\langle\psi_0|\partial_\theta\psi_0\rangle$, and the change of the eigenfunction drops out:
$$\partial_\theta e^{\lambda_0}=\langle\psi_0|\partial_\theta\mathcal S|\psi_0\rangle .$$
This is the theorem of Hellmann and Feynman; it needs $\mathcal S$ self-adjoint and $\lambda_0$ simple (A5).

**C4 — insert C1.** $\langle\psi_0|\ell_\theta\mathcal S|\psi_0\rangle=e^{\lambda_0}\langle\psi_0|\ell_\theta|\psi_0\rangle$ and $\langle\psi_0|\mathcal S\ell_\theta|\psi_0\rangle=\langle\mathcal S\psi_0|\ell_\theta\psi_0\rangle=e^{\lambda_0}\langle\psi_0|\ell_\theta|\psi_0\rangle$, so
$$e^{\lambda_0}\,\partial_\theta\lambda_0=e^{\lambda_0}\int d\mathbf s\,\psi_0^2\,\ell_\theta\quad\Longrightarrow\quad\frac{\partial\lambda_0}{\partial\theta}=\int d\mathbf s\;\psi_0(\mathbf s)^2\,\frac{\partial\ell}{\partial\theta},$$
which is Eq. 26.

**C5 — the same from the evidence itself (a second route).** The derivative of the logarithm of a marginal is the posterior average of the derivative of the logarithm of the joint (the identity of Fisher; Louis 1982):
$$\partial_\theta\ln p(\mathbf z_{1:T})=\sum_{t=1}^T\int d\mathbf s\;p(\mathbf s_t=\mathbf s\,|\,\mathbf z_{1:T})\,\partial_\theta\ell(\mathbf z_t,\mathbf s).$$
For a held record and $t$ far from both ends the posterior is $\psi_0^2$, and $\ln p(\mathbf z_{1:T})\simeq\lambda_0T$: dividing by $T$ gives Eq. 26 again. So the posterior in Eq. 26 is the one **given all the records**, before and after, not the one given the records up to the sample.

**C6 — what Eq. 26 does not cover.** An unknown of the step (of $D^{kl}$) enters $\mathcal S$ between the two factors of the record, and C1 gains a term: $\partial_\theta e^{\lambda_0}=\langle\psi_0|\,e^{\ell/2}(\partial_\theta e^{D^{kl}p_kp_l})e^{\ell/2}\,|\psi_0\rangle$ in addition. The main text restricts Eq. 26 to "any unknown $\theta$ of $\ell$", which is right.

### The numerical check

`theory_figures/check_driven_and_derivative.py` → `check_driven_and_derivative_results.txt`. A ring of 50 frames, a structure of width 4 plus background, $D=3$, $\ell=0.3\,z$:

| statement | check | result |
|---|---|---|
| A4, kernel of $\mathcal S$ | matrix product against the entry formula | $0$ |
| A5 | symmetry; smallest entry; $\psi_0>0$ | $6\times10^{-17}$; $3\times10^{-24}>0$; yes |
| Eq. 25 (held record, middle of 200 samples) | against the conditional from forward and backward passes | $7.6\times10^{-13}$ |
| B7, B8 | columns sum to one; $\psi_0^2$ carried into itself | $4\times10^{-12}$; $6\times10^{-17}$ |
| B4 (records that change) | against the conditional from the passes | $1.4\times10^{-16}$ |
| Eq. 26 | $\partial\lambda_0/\partial\theta$ by finite differences against $\int\psi_0^2\,\partial_\theta\ell$ | $2.40078302$ against $2.40078302$ |
| C5 | $(1/T)\,\partial_\theta\ln p(\mathbf z_{1:T})$, 400 samples | $2.3978$ |
| C5, the wrong posterior | the same average over the one-sided posterior $e^{\ell/2}\psi_0$ | $2.1300$ (wrong) |
| C6 | $\partial\lambda_0/\partial D$ by finite differences, against Eq. 26's $0$ | $-0.0365$ |

**B9, the mean step** (a structure of width 2; mean step divided by $2D$):

| $D$ | record strength | measured | $\partial\ln\psi_0$ (SI) | $\partial\ln\beta=\partial\ln(e^{-\ell/2}\psi_0)$ |
|---|---|---|---|---|
| 0.05 | 0.05 | 0.7680 | 0.7890 | 0.7678 |
| 0.05 | 1.0 | 3.3607 | 3.7842 | 3.3600 |
| 0.01 | 1.0 | 8.1859 | 8.6126 | 8.1856 |
| 0.002 | 1.0 | 18.6868 | 19.1112 | 18.6866 |
| 0.05, records that change | — | 1.7551 | — | 1.7541 |

The gap between the SI's formula and the measurement does not shrink with the step: it is $\tfrac12\partial\ell$ at every $D$.

### Verdict

- **The integral kernel of $\mathcal S$** is $e^{\ell(\mathbf s')/2}p_\xi(\mathbf s'-\mathbf s)e^{\ell(\mathbf s)/2}$: symmetric and positive. Not written in the text; Eq. 25 uses it.
- **Eq. 25 is correct**, with the general form (B4) exact for any records.
- **Eq. 26 is correct** for unknowns of $\ell$; the posterior it averages over is the one given **all** the records.
- **One error, in the SI:** the drift of the walk given the records is $2D^{kl}\partial_l\ln\beta_t$, which for a held record is $2D^{kl}\partial_l\ln(e^{-\ell/2}\psi_0)$, not $2D^{kl}\partial_l\ln\psi_0$, and it is exact for a Gaussian step of any size. The SI's form holds only in the limit where one sample changes the probability by little.

### What the text could say better (proposals, awaiting decision)

1. **SI, "The walk of the frame given the records"**: add the kernel, and correct the drift. Replace "For a small step it is a diffusion with the coefficients $D^{kl}$ and the drift $2D^{kl}\partial_l\ln\psi_0$." by:
   > The integral kernel of $\mathcal S$ is $\mathcal S(\mathbf s',\mathbf s)=e^{\ell(\mathbf s')/2}\,p_\xi(\mathbf s'-\mathbf s)\,e^{\ell(\mathbf s)/2}$, that of the step, $p_\xi(\mathbf s'-\mathbf s)=\int\frac{d^N\mathbf q}{(2\pi)^N}e^{-D^{kl}q_kq_l+i\mathbf q\cdot(\mathbf s'-\mathbf s)}$, between two halves of the record; it is symmetric and positive, so that $\psi_0$ is positive and Eq. 25 is defined. For a Gaussian step of any size the mean step of the walk given the records is $2D^{kl}\partial_l\ln\beta_t$, by the identity of Stein, $\xi_kp_\xi=-2D^{kl}\partial_{\xi_l}p_\xi$: the frame drifts up the factor of the records still to come. For a held record this is $2D^{kl}\partial_l\ln(e^{-\ell/2}\psi_0)$, which is $2D^{kl}\partial_l\ln\psi_0$ when one sample changes the probability by little.
2. **SI, the derivation of Eq. 26**: replace the one-line version by C1–C4, and add C5 in one sentence (the same result from the identity of Fisher, which shows that the posterior is the one given all the records).
3. **Main text, after Eq. 26**: "the average over the posterior" → "the average over the posterior given all the records".


### Decision (2026-12-02)

Proposals 1, 2 and 3 adopted; for 2, the route of Hellmann and Feynman only (C1–C4), without the route of Fisher.

1. **SI, "The walk of the frame given the records"** now opens with the kernel: kernels of products; the diagonal kernel of a function of the frame; the integral kernel of the step from the generator on plane waves, $p_\xi(\mathbf s'-\mathbf s)=\int\frac{d^N\mathbf q}{(2\pi)^N}e^{-D^{kl}q_kq_l+i\mathbf q\cdot(\mathbf s'-\mathbf s)}$, the Gaussian of covariance $2D^{kl}$; and $\mathcal S(\mathbf s',\mathbf s)=e^{\ell(\mathbf s')/2}p_\xi(\mathbf s'-\mathbf s)e^{\ell(\mathbf s)/2}$, symmetric and positive, so that $\lambda_0$ is simple and $\psi_0$ positive (Perron–Frobenius). The drift is corrected: for a Gaussian step of any size the mean step is $2D^{kl}\partial_l\ln\beta_t$, by the identity of Stein; the frame drifts up the factor of the records still to come; for a held record $2D^{kl}\partial_l\ln(e^{-\ell/2}\psi_0)$, which is $2D^{kl}\partial_l\ln\psi_0$ only when one sample changes the probability by little.
2. **SI, Eq. 26**: the derivative of $\mathcal S$ (displayed), the derivative of the eigenvalue equation, the projection on $\psi_0$ with $\mathcal S$ its own adjoint (displayed), the conditions (self-adjoint, $\lambda_0$ simple), and the extra term for an unknown of the step.
3. **Main text after Eq. 26**: "the average over the posterior given all the records of the derivative of the logarithm of the probability".

Main text 20 pages (equation numbers unchanged), SI 16 pages. **Section 3 closed.**

### Note on the word (2026-12-02)

"Kernel" here means the **integral kernel** of an operator, $(\mathcal Af)(\mathbf s')=\int d\mathbf s\,\mathcal A(\mathbf s',\mathbf s)f(\mathbf s)$, not the null space. The manuscript now says "integral kernel" everywhere (main text: defined at Eq. 25; SI: every use; "kernel methods" left as it is). Is it a Green function? For the step, yes: $p_\xi(\mathbf s'-\mathbf s)$ is the Green function of the diffusion equation $\partial_\tau u=D^{kl}\partial_k\partial_l u$ over one sample, and the SI now says so. For $\mathcal T$ and $\mathcal S$ it is the propagator of one sample, the step between the factors of the record; it is the Green function of $\partial_\tau-\mathcal L$ over one sample only in the limit where one sample changes the probability by little, $\mathcal S\simeq e^{\mathcal L}$. It is not a Green function in the other sense, the inverse of an operator, $(\mathcal L-z)^{-1}$.

---

## 4. A record that is held

### The text as it stands

Main text, before Eq. 23 (line 361): "Let $\ell(\mathbf z_t,\mathbf s)$ be the same function of the frame for every sample of a stretch of the stream, $\ell(\mathbf z_t,\mathbf s)=\ell(\mathbf s)$, as for a record that does not change from $t=1$ to $t=T$."

### The questions (2026-12-02)

(a) A held record means the record $\mathbf z_t$ is the same and does not change in the walk: is it aligned, with the distribution of $\mathbf s$ what makes it aligned? (b) In Eq. 11, if a record is held, can $\bar{\mathbf z}$ be extracted when $Q$ is known, up to the noise floor $\mathbf e$?

### Notes

**(a) What "held" means.** It is a statement about the data, not about the frame: the stream shows the same record again and again, background included. Nothing in it says the record is in the reference frame or that its frame is known; it can sit in any frame, as long as it stays the same. The learner's model still lets the frame walk with the step $D^{kl}$. Two things then meet: each repetition of the record gathers the probability of the frame on the frames where the record matches, and the walk spreads it again between samples. $\psi_0^2$ is the balance between the two. So it is the alignment of that record — the posterior of its frame — by a learner who allows the frame to move. The data say the frame did not move; the model allows that it might; $\lambda_0$, the evidence per sample, measures how well the two agree. It is also the time-independent case that makes the spectral statements of Eqs. 23–26 exact.

**Why it matters: the posterior does not narrow.** With the frame known to stay fixed, $D=0$, the same record repeated $T$ times gives the posterior $\propto e^{T\ell}$, narrowing without end. With $D>0$ it stops at $\psi_0^2$, whatever the number of samples. In the limit where one sample changes the probability by little, near the best frame $\ell\simeq\ell_{\max}-\tfrac12\kappa(s-s^\ast)^2$ and $\mathcal L=D\,p^2+\ell$ is a harmonic oscillator; its ground state gives a posterior of variance
$$\operatorname{var}_{\psi_0^2}(s)=\sqrt{D/2\kappa},$$
independent of $T$: wider when the frame may move more, narrower when the record is sharper.

**(b) Extracting $\bar{\mathbf z}$.** With $Q$ known, undoing the frame from Eq. 11 gives $e^{-s_kQ^k}\mathbf z=\bar{\mathbf z}(\tilde{\mathbf x})+e^{-s_kQ^k}\mathbf e$ for a frame $\mathbf s$, and over the posterior of the frame the estimate $\hat{\bar{\mathbf z}}=\int d\mathbf s\,p(\mathbf s\,|\,\mathbf z)\,e^{-s_kQ^k}\mathbf z$. Its error has two parts: the background seen through the inverse transform, $e^{-s_kQ^k}\mathbf e$ — of the same size as $\mathbf e$ for a symmetry ($Q^\dagger=-Q$), amplified along some directions and reduced along others for a gain — and the spread of the posterior of the frame. Two qualifications:
1. **Holding the record does not lower the floor.** A held record repeats the same background as well, so each repetition brings nothing new about $\bar{\mathbf z}$: the error stays at the floor of one record, which is also why $\psi_0^2$ stops narrowing. To go below it one needs the same $\bar{\mathbf z}$ seen through independent backgrounds — a stream of records that change — where aligning and then averaging lowers the background roughly as $1/T$. That is what practice does.
2. **The frame needs a reference.** From a record alone, $\bar{\mathbf z}$ and $\mathbf s$ are not separately defined: any frame with $\bar{\mathbf z}=e^{-s_kQ^k}\mathbf z$ explains the record equally well. The reference is the density $\bar p$ of the records in the reference frame, learned in the first step from many records, or a convention such as the centre of the structure in "the record as the potential".

So for learning alignment the held record gives how well one record can be aligned, and its background sets what that is worth; learning $\bar{\mathbf z}$ below the noise floor needs many records with independent backgrounds.

### The numerical check

`theory_figures/check_held_record_width.py` → `check_held_record_width_results.txt`. A quadratic record, $\ell=-\tfrac12\kappa s^2$, on a grid:

| $D$, $\kappa$ | variance of $\psi_0^2$: from $\mathcal L$ | from the exact $\mathcal S$ | $\sqrt{D/2\kappa}$ |
|---|---|---|---|
| 0.01, 1 | 0.0707 | 0.0705 | 0.0707 |
| 0.04, 1 | 0.1414 | 0.1400 | 0.1414 |
| 0.01, 4 | 0.0353 | 0.0350 | 0.0354 |

The same record repeated $T$ times ($D=0.01$, $\kappa=1$): with $D=0$ the variance is $0.1$, $0.01$, $0.001$ for $T=10$, $100$, $1000$, which is $1/(T\kappa)$; with the walk, at the middle sample, $0.116$, $0.0705$, $0.0705$ — it settles at the variance of $\psi_0^2$ and stays there.

### Decision (2026-12-02)

Added to the main text after "as for a record that does not change from $t=1$ to $t=T$":

> The same record, background and all, is seen at every sample while the frame may move with the step: the posterior of the frame that follows is the alignment of that record by such a learner, and it does not narrow with the number of samples, the walk spreading again what each repetition gathers.

The notes (b) on extracting $\bar{\mathbf z}$ stay here, not in the text. **Section 4 closed.**

---

## 5. Eq. 27 and the invariants

### The text as it stood

Eq. 23 defined $\mathcal S$ without a name. Eq. 27: "Let $M$ be a generator that leaves the step unchanged, a shift or a rotation of the frame. Carried by it, $\mathcal S(a)=e^{aM}\mathcal Se^{-aM}=e^{\ell(\mathbf z,\mathbf s_a)/2}e^{D^{kl}p_kp_l}e^{\ell(\mathbf z,\mathbf s_a)/2}$, $d\mathcal S/da=[M,\mathcal S(a)]$ … The eigenvalues are the invariants …"

### The questions (2026-12-02)

(a) $\mathcal S$ is used for a held record; in Eq. 27 the record does not look held, and $\mathcal S$ has no name: name $\mathcal S$ in Eq. 23 ("the step operator") and write $\mathcal S(a)$ in Eq. 27. (b) Why only shifts or rotations — are there others? (c) Explain the eigenvalues that are invariants: their properties during the walk, and how they grow.

### Notes

**(a) The name, and what $\mathcal S(a)$ is.** "Step operator" would collide with *the step*, which the text uses throughout for $\boldsymbol\xi$ and $e^{D^{kl}p_kp_l}$; a reader would take "the step operator" to be $e^{D^{kl}p_kp_l}$. Since $\mathcal T_t$ is "the operator of the evidence", $\mathcal S$ is named **the symmetric operator of the evidence** (easy to change if another name is preferred). In Eq. 27 the record **is** still held: $\mathcal S(a)$ is the operator of the *same* held record seen in another frame, carried by the transformation by an amount $a$. The parameter $a$ is the amount of the transformation, not a sample; nothing changes along the stream.

**(b) Which transformations.** Eq. 27 needs two things of $M$.
1. *It must move the record and nothing else:* $e^{aM}e^{\ell/2}e^{-aM}$ must again be a function of the frame, $e^{\ell(\mathbf s_a)/2}$. So $M$ must generate a transformation of the frame, a point map $\mathbf s\mapsto\mathbf s_a$: a first-order operator, $M=v_k(\mathbf s)p_k$. (A function of $p$ alone, such as $p^2$, commutes with the step but carries a function of the frame into a convolution, not into a function.)
2. *It must leave the step as it is:* $e^{aM}e^{D^{kl}p_kp_l}e^{-aM}=e^{D^{kl}p_kp_l}$, i.e. $[M,D^{kl}p_kp_l]=0$. The first-order operators that commute with $D^{kl}p_kp_l$ are the generators of the isometries of the metric $(D^{-1})_{kl}$: the shifts of each frame coordinate, $p_k$, and the rotations between coordinates in that metric. For an isotropic step, $D^{kl}=D\delta^{kl}$, these are the ordinary rotations, $s_kp_l-s_lp_k$. In $N$ frame parameters there are $N$ shifts and $N(N-1)/2$ rotations; the reflections are the discrete ones.

So shifts and rotations are all there is for a fixed step. A dilation of the frame scales the step: it is an invariance only if $D$ is scaled with it ($D\to c^2D$ for $\mathbf s\to c\,\mathbf s$). A shear changes the step's quadratic form. With an anisotropic step, the rotations are those of the metric of $D^{-1}$, not of the coordinates. Note that these are transformations of **the frame $\mathbf s$**, not of the record: for an image with two shifts and a rotation, the frame is $(s_1,s_2,\theta)$, and the isometries are the shifts of $s_1$, $s_2$, $\theta$ and, if $D_1=D_2$, the rotation between $s_1$ and $s_2$.

**(c) The invariants.**

*Why they are invariant.* For an isometry, $M$ changes sign under the adjoint ($p_k^\dagger=-p_k$, and the same for a rotation), so $e^{aM}$ is unitary. $\mathcal S(a)=e^{aM}\mathcal Se^{-aM}$ is then a unitary similarity: the spectrum is the same, $\lambda_n(a)=\lambda_n$, and the eigenfunctions are carried, $\psi_n(a)=e^{aM}\psi_n$, that is $\psi_n(a)(\mathbf s)=\psi_n(\mathbf s_a)$ with $e^{aM}f(\mathbf s)=f(\mathbf s_a)$ (corrected 2026-12-03: earlier written $\mathbf s_{-a}$). The posterior moves with the record; the eigenvalues stay. They are functions of the record modulo the isometries of the step — what the record is, whatever its frame. $\lambda_0$ is the evidence per sample; for a record made of separate structures, each structure holds an eigenfunction with its own eigenvalue, one invariant per structure, as long as the structures stay apart.

*During the walk (along the stream).* For a held record the operator is the same at every sample, so the invariants do not change with $t$. What grows is the evidence: $\ln p(\mathbf z_{1:t})=\lambda_0t+c+O(e^{-(\lambda_0-\lambda_1)t})$. The increment per sample tends to $\lambda_0$, and the other eigenvalues set how fast: the part of the probability on $\psi_n$ dies as $e^{-(\lambda_0-\lambda_n)t}$, with the gap $\lambda_0-\lambda_1$ as the time to settle.

*A record that moves.* If the same shape travels at a constant speed $\mathbf v$ per sample — the record carried by a shift at each sample, $a=vt$ — then in the frame that moves with it the record is held and the step has a drift. For a Gaussian step, $p_\xi(\mathbf x+\mathbf v)=e^{-v^2/4D}\,e^{-\mathbf x\cdot\mathbf v/2D}\,p_\xi(\mathbf x)$, and the factor $e^{-\mathbf x\cdot\mathbf v/2D}$ with $\mathbf x=\mathbf s'-\mathbf s$ is a similarity, $e^{-\mathbf s'\cdot\mathbf v/2D}(\cdot)e^{+\mathbf s\cdot\mathbf v/2D}$. So, exactly,
$$\lambda_0(\mathbf v)=\lambda_0-\frac{v_k(D^{-1})^{kl}v_l}{4}\qquad(\text{one coordinate: }\lambda_0-v^2/4D).$$
The invariant still decides; a moving record costs $v^2/4D$ per sample, the price of a walk that must follow it. It is followed while this stays above the evidence of the background alone.

*Records that change.* With a different record at each sample there is no fixed spectrum; the rate of growth of the evidence is the top Lyapunov exponent of the product of the operators, the free energy per unit length of the directed polymer, with the fluctuations of section 2 of the reading note ($t^{1/3}$ for one frame parameter).

*How they grow with the record.* With $\ell=\gamma z$:
- $\lambda_0$ is **convex** in $\gamma$, and its slope is the average of $z$ over $\psi_0^2$, Eq. 26. Convexity: $\lambda_0$ is a cumulant generating function, the logarithm of the largest eigenvalue of a positive operator, convex in the potential.
- It **decreases with $D$**: for the leading term, $\partial\lambda_0/\partial D=\langle\psi_0|p^2|\psi_0\rangle=-\int(\nabla\psi_0)^2\le0$; for the exact $\mathcal S$, $\partial\lambda_0/\partial D=-0.037$ in section 3.
- **Strong record**: $\psi_0$ sits at the best frame, and near it $\ell\simeq\gamma z_{\max}-\tfrac12\gamma|z''|(s-s^\ast)^2$, a harmonic well: $\lambda_0\simeq\gamma z_{\max}-\sqrt{D\gamma|z''|/2}$, the zero-point of the well subtracted from the peak.
- **Weak record**: here the number of frame parameters decides, exactly as for the bound states of a shallow well in quantum mechanics (the leading term $\mathcal L=D\,p^2+\ell$ is a Schrödinger operator with potential $-\ell$):
  - *one frame parameter*: a bound state at any strength, $\lambda_0\simeq(\gamma Z)^2/4D$, $Z=\int z\,ds$ — quadratic in the strength;
  - *two*: a bound state at any strength, but exponentially weak, $\ln\lambda_0\simeq-4\pi D/(\gamma Z_2)+\text{const}$, $Z_2=\int z\,d^2s$;
  - *three*: no bound state below a threshold strength; the posterior then does not localise at all.

  This is the same sequence as the tracking results of the reading note (one frame parameter: always followed; two: followed over a length exponential in the weakness; three: a threshold), here for a held record. (The quantum statements are classical — Simon, Ann. Phys. 97, 279 (1976), for one and two dimensions — from memory, to verify before any citation.)

### The numerical check

`theory_figures/check_invariants.py` → `check_invariants_results.txt`.

| statement | result |
|---|---|
| shift by 17 frames on a ring: first five $\lambda_n$; $\psi_0$ carried | equal to $2\times10^{-15}$; $5\times10^{-16}$ |
| dilation by 1.5, same $D$ | $\lambda_0$ $0.7751\to0.8443$ (changes) |
| dilation by 1.5, $D$ scaled by $1.5^2$ | $0.7751\to0.7751$ (invariant) |
| rotation by $30^\circ$, isotropic step | $0.92630\to0.92630$ |
| rotation by $30^\circ$, $D_1=4D_2$ | $0.80070\to0.76764$ (changes) |
| record moving at $v=0.5,1,1.5$ ($D=1$) | evidence per sample $0.63453$, $0.44703$, $0.13453$ $=\lambda_0-v^2/4D$ to five digits |
| convexity in $\gamma$; slope at $\gamma=1$ | smallest second difference $8\times10^{-4}>0$; $0.829505$ (finite difference) $=0.829505$ (Eq. 26) |
| strong record, $\gamma=2$, $10$ (leading term) | $1.5472$, $8.9292$ against $1.5000$, $8.8820$ |
| weak record, one parameter: $\lambda_0/[(\gamma Z)^2/4D]$ at $\gamma=0.05,0.02,0.01,0.005$ | $0.66$, $0.82$, $0.90$, $0.95\to1$ |
| weak record, two parameters: slope of $\ln\lambda_0$ in $1/\gamma$, from $\gamma=0.2$ to $0.1$ | $-0.571$, $-0.538$, $-0.521\to-0.5$ (theory) |
| weak record, three parameters (radial) | no bound state at $\gamma=0.2$, $0.3$; bound from $0.35$ |
| along the stream, $\lambda_0=0.6970$, $\lambda_1=0.2006$ | the increment of $\ln p$ is $0.69359$ at $t=10$, $0.697032$ from $t=50$ on |

### Decision (2026-12-02) and changes made

Main text, done:
1. After Eq. 23: "We call $\mathcal S$ the **symmetric operator of the evidence**." (not "the step operator": see (a)).
2. The opening of Eq. 27 now reads: "Let the same held record be seen in another frame. Let $M$ be a generator of the transformations of the frame that leaves the step unchanged, $[M,D^{kl}p_kp_l]=0$: a shift of the frame, and a rotation between two of its coordinates when the step is the same along both, the isometries of the step. Carried by it by an amount $a$, the symmetric operator of the evidence of that record is [Eq. 27], with $\mathbf s_a$ the frame carried by the transformation: only the factors of the record move, and the record is still held, $a$ being the amount of the transformation and not a sample. A dilation or a shear of the frame changes the step as well, and it moves the eigenvalues unless the step is changed with it."

Main text 20 pages, equation numbers unchanged.

### Proposals (awaiting decision)

1. After "The eigenvalues are the invariants …", one sentence on the moving record: "A held record that moves by $\mathbf v$ at each sample has, for a Gaussian step, the evidence per sample $\lambda_0-v_k(D^{-1})^{kl}v_l/4$ exactly: the invariant still decides, and the motion costs what the walk pays to follow it."
2. At the record as the potential, where the results for one, two and three frame parameters are stated: one sentence that for a held record they are those of the bound states of a shallow well — a bound state at any strength for one parameter, exponentially weak for two, a threshold for three — after verifying the reference.


### Decision (2026-12-03)

Added to the main text, the rest kept here:
1. **The point map and the generator**, as a new displayed equation (**Eq. 27**, label `eq:G-point`): $M=v_k(\mathbf s)\,p_k$, $e^{aM}f(\mathbf s)=f(\mathbf s_a)$, $e^{aM}e^{\ell/2}e^{-aM}=e^{\ell(\mathbf z,\mathbf s_a)/2}$, with $v_k$ the velocity with which the transformation moves the frame.
2. **Only shifts and rotations**: "The operators of the first order that commute with $D^{kl}p_kp_l$ generate the isometries of the step: the shifts of each coordinate of the frame, $M=p_k$, and the rotations between two coordinates along which the step is the same, $M=s_kp_l-s_lp_k$; in $N$ frame parameters, $N$ shifts and $N(N-1)/2$ rotations, and no others."
3. **The first paragraph of (c)**, replacing "The eigenvalues of $\mathcal S(a)$ do not depend on $a$, and its eigenfunctions are those of $\mathcal S$ carried by the transformation": the generator changes sign under the adjoint, $e^{aM}$ is unitary, the spectrum does not depend on $a$, the eigenfunctions are carried, $\psi_n(a)=e^{aM}\psi_n$; the posterior moves with the record and the eigenvalues stay, functions of the record up to the isometries of the step; $\lambda_0$ the evidence per sample; one eigenfunction and one invariant for each structure apart from the others.

**Equation numbers from here on shift by one**: the Lax equation is now **Eq. 28**, the record as the potential Eq. 29, the law Eq. 30, $\chi$ Eq. 31, its variance Eq. 32, the sample with a response Eq. 33, the soliton Eq. 34. Main text 20 pages, SI 16. The rest of (c) — along the stream, the moving record, records that change, the growth with the record and with the number of frame parameters — stays in this note; the two proposals above are still open. **Section 5 closed.**

---

## 6. The wavefunction

### The text as it stands

Eq. 24 gives, for a held record and a long stretch, $p(\mathbf s_t\,|\,\mathbf z_{1:T})=\psi_0(\mathbf s_t)^2$, with $\psi_0$ the leading eigenfunction of $\mathcal S$ (Eq. 23); the sentence after it says that this is the product of the solution that runs forwards and the one that runs backwards, "the structure that Schrödinger found for a diffusion and set beside the wave function" [schrodinger1931]. After Eq. 26: "When each sample changes the probability by little, $\mathcal S$ is the exponential of $\mathcal L=D^{kl}p_kp_l+\ell$ up to commutators of the two terms, and $-\mathcal L$, with $-\ell$ as its potential, has the form of Eq. 6." Everything from 3.5 on is written with the operator $\mathcal S$.

### The questions (2026-12-03)

$\psi_0$ defined by Eq. 24 is a wavefunction with the same meaning as in quantum mechanics: its square is a normalised probability. Can everything from 3.5 on be defined with the wavefunction, as in quantum mechanics, instead of with $\mathcal S$? Is the dynamical equation that it satisfies a diffusion, that is, a Schrödinger equation in imaginary time?

### Notes

Conventions as in the paper: $p_k=\partial/\partial s_k$ (real, so $D^{kl}p_kp_l$ is a diffusion and $\langle\psi|p^2|\psi\rangle=-\int(\nabla\psi)^2$); one sample is one unit of time; one frame parameter written where the general case only adds indices.

**(a) Yes: the equation is the Schrödinger equation in imaginary time, with the samples as the time.** The forward amplitude $\pi_t(\mathbf s)=p(\mathbf z_{1:t},\mathbf s_t)$ obeys exactly $\pi_{t+1}=e^{\ell}e^{D\,p^2}\pi_t$ (Eqs. 20–21). When one sample changes the probability by little — $\ell$ and the step small per sample, so that the commutator $[\ell,Dp^2]$ can be dropped — this is one step of
$$\frac{\partial\pi}{\partial\tau}=D\,\nabla^2\pi+\ell\,\pi=\mathcal L\,\pi ,$$
$\tau$ the number of samples, a continuous time. Put $\tau=it$ in $i\hbar\,\partial_t\psi=-\frac{\hbar^2}{2m}\nabla^2\psi+V\psi$: it is this equation with
$$\hbar=1,\qquad D=\frac{1}{2m}\ \ (\text{Nelson's diffusion constant }\hbar/2m),\qquad V=-\ell,$$
the frame as the position, the record as minus the potential: the frames where the record agrees with what the learner knows are the wells. The exact equation per sample is the product of the two factors, which is the Trotter step of this propagator over one unit of time — the form in which a path integral in imaginary time is computed.

So the dynamical equation is a diffusion with a source: diffusion from $D\nabla^2$, growth where the record is large from $\ell\,\pi$ (a reaction–diffusion equation; in probability, the Feynman–Kac formula: $\pi$ is the average over the walks of the frame of $e^{\sum\ell}$). The backward amplitude $\beta_t(\mathbf s)=p(\mathbf z_{t+1:T}\,|\,\mathbf s_t)$ obeys the same equation backwards in time, $-\partial_\tau\beta=\mathcal L\beta$ (exactly: $\beta_t=\mathcal T^\dagger_{t+1}\beta_{t+1}$, section 2).

**(b) $\psi_0$ is the stationary state of that equation, not a solution that moves.** For a held record, separate the variables, $\pi=e^{\lambda\tau}\psi(\mathbf s)$:
$$D\,\nabla^2\psi_0+\ell\,\psi_0=\lambda_0\,\psi_0 ,\qquad E_0=-\lambda_0 ,$$
the stationary Schrödinger equation, $\psi_0$ its ground state and minus its energy the evidence per sample. In real time the ground state turns with a phase $e^{-iE_0t}$ and its norm stays; in imaginary time it grows as $e^{\lambda_0\tau}$, and the growth is the evidence: $p(\mathbf z_{1:t})\propto e^{\lambda_0t}$, the first of Eq. 24. Any start relaxes onto it, the others decaying as $e^{-(\lambda_0-\lambda_n)\tau}$ — the way the ground state is computed in imaginary time, and the way the learner forgets where it started. So the posterior given all the records, $\psi_0^2$, does not move: the amplitudes $\pi$ and $\beta$ move, and grow, and $\psi_0$ is what they become.

Two remarks on exactness. (i) With the exact $\mathcal S$ the forward and backward amplitudes of a held record are $e^{\ell/2}\psi_0$ and $e^{-\ell/2}\psi_0$ (Eq. 24 and section 4), and their product is $\psi_0^2$ with no approximation; in the limit of small samples both tend to $\psi_0$, the factors $e^{\pm\ell/2}$ being the half sample by which the record precedes or follows. (ii) $\psi_0$ of $\mathcal S$ and $\psi_0$ of $\mathcal L$ differ by the commutators. The Born rule $p=\psi_0^2$ and everything in (c) below hold exactly for the eigenfunction of $\mathcal S$; the differential equation holds for it only in the limit.

**(c) What carries over from quantum mechanics, and in what form.** Written with $\psi_0$ instead of $\mathcal S$:
- *the Born rule*: $p(\mathbf s\,|\,\mathbf z_{1:T})=\psi_0^2$, normalised, and the posterior averages are expectation values, $\langle f\rangle=\langle\psi_0|f|\psi_0\rangle$;
- *Hellmann–Feynman*: Eq. 26 is the theorem in its own form, $\partial E_0/\partial\theta=\langle\psi_0|\partial V/\partial\theta|\psi_0\rangle$;
- *the walk given the records* (Eq. 25) is the ground-state transformation: $\psi_0^{-1}(\mathcal L-\lambda_0)\psi_0=D\nabla^2+2D\nabla\ln\psi_0\cdot\nabla$, a Fokker–Planck generator with drift $2D\nabla\ln\psi_0$ and stationary law $\psi_0^2$ — Nelson's stochastic mechanics of the ground state, and Doob's transform. This is the continuous form of the drift; the exact drift for finite samples is $2D\nabla\ln\beta_t$ (section 3), and $\beta\to\psi_0$ in the limit;
- *invariants*: Eq. 27 is a unitary similarity, the spectrum the invariants (section 5);
- *the soliton*: Eq. 34, $D\psi_0''+g\psi_0^3=\lambda_0\psi_0$, is the stationary nonlinear Schrödinger (Gross–Pitaevskii) equation with attraction, the record learned from the posterior itself, $\ell=g\psi_0^2$.

**(d) When the record changes: the wavefunction is the pair $(\pi,\beta)$.** With a different record at each sample there is no stationary state. The posterior given all the records is
$$p_t(\mathbf s)=\frac{\pi_t(\mathbf s)\,\beta_t(\mathbf s)}{Z},\qquad Z=\langle\beta_t|\pi_t\rangle=p(\mathbf z_{1:T})\ \text{at every }t ,$$
the product of a solution that runs forwards and one that runs backwards, the Euclidean form of $\psi^*\psi$: $\beta$ is in the place of $\psi^*$, and it is not the complex conjugate of $\pi$ but a different real function, the evidence still to come. Their overlap is constant in time as the norm is under a unitary evolution, while $\int\pi$ alone grows (the evidence so far). From the two equations of (a), in the limit:
$$\frac{\partial p}{\partial\tau}=-\nabla\cdot J,\qquad J=\frac{D}{Z}\big(\pi\,\nabla\beta-\beta\,\nabla\pi\big),$$
the continuity equation with the current of quantum mechanics ($\hbar/2m=D$, $\psi^*\to\beta$, $\psi\to\pi$, no $i$); the record $\ell$ cancels, as the potential does in quantum mechanics. The current is also $J=p\,v-D\nabla p$ with $v=2D\nabla\ln\beta$, the drift of the walk given the records (section 3): the two readings agree. Written as Madelung did, $\pi=e^{R-\sigma}$, $\beta=e^{R+\sigma}$, $p\propto e^{2R}$:
$$\partial_\tau p=-\nabla\cdot(2D\,p\,\nabla\sigma),\qquad -\partial_\tau\sigma=D(\nabla\sigma)^2+\ell+D\,\frac{\nabla^2\sqrt p}{\sqrt p} ,$$
the quantum equations of Madelung with the phase $S$ replaced by the real $\sigma=\tfrac12\ln(\beta/\pi)$, and with the potential and the quantum potential of opposite sign (the Euclidean sign). In Nelson's language $D\nabla\ln(\beta/\pi)=J/p$ is the current velocity, $D\nabla\ln p$ the osmotic velocity, and their sum $2D\nabla\ln\beta$ the forward drift. A single real $\sqrt p$ does not obey a linear equation: the linear objects are $\pi$ and $\beta$, and the "wavefunction" of a stream that changes is the two of them — the structure of the two-state vector of Aharonov, Bergmann and Lebowitz, and of Schrödinger's 1931 problem.

**(e) The evidence as fit minus Fisher information.** Multiply the stationary equation by $\psi_0$ and integrate (Rayleigh):
$$\lambda_0=\langle\ell\rangle_{\psi_0^2}-D\int(\nabla\psi_0)^2=\langle\ell\rangle_{\psi_0^2}-\frac D4\,I_F,\qquad I_F=\int p\,(\nabla\ln p)^2,\ p=\psi_0^2 ,$$
since $\nabla\psi_0=\tfrac12\psi_0\nabla\ln p$: the kinetic energy is a quarter of the Fisher information of the posterior about a shift of the frame. And $\lambda_0$ is the largest value of $\langle\ell\rangle_p-\tfrac D4 I_F(p)$ over all normalised $p$ (Rayleigh–Ritz with $\psi=\sqrt p$). So the posterior given all the records is the law of the frame that best agrees with the record, on average, at the cost of how sharply it locates the frame, the price set by the step: the evidence per sample is the average fit minus that price. A sharp posterior pays for its sharpness because the walk spreads it again at every sample (section 4). (The derivation of the Schrödinger equation from a Fisher-information term — Frieden, Reginatto 1998 — is the same identity read the other way; from memory, to verify before any citation.)

**(f) The uncertainty relation is the Cramér–Rao bound.** For a real $\psi$, $\Delta s\,\Delta p\ge\tfrac12$ reads $\mathrm{Var}(s)\int(\nabla\psi)^2\ge\tfrac14$, that is $\mathrm{Var}(s)\,I_F\ge1$: the bound of Cramér and Rao for the location of the posterior itself, equality for a Gaussian. For the harmonic record $\ell=-\kappa s^2/2$, $\psi_0$ is Gaussian with $\mathrm{Var}=\sqrt{D/2\kappa}$ (section 4) and the bound is met; for any other record it is strict. With (e): the narrower the posterior, the larger its Fisher information and the more of the evidence it costs.

**(g) What does not carry over.**
- The amplitudes are real and positive (Perron–Frobenius): no phase, no interference. What the phase does in quantum mechanics, the second real function $\beta$ does here.
- The Born rule is not a postulate: it is the rule of Bayes, the posterior given the past times the likelihood of the future (as in Schrödinger 1931).
- The norm of $\pi$ is not conserved; it grows, and its growth is the evidence. What is conserved is $\langle\beta|\pi\rangle$.
- The excited states are not probabilities: they are modes of relaxation. $\psi_1$ of one structure changes sign (half of its weight where it is negative); the gap $\lambda_0-\lambda_1$ is the rate at which the learner forgets its start. When there are two structures apart, $\psi_1$ is positive and sits on the second: the posterior of a learner aligned on the weaker structure, for a stretch too short to cross to the stronger — a metastable state (one eigenfunction for each structure, as after Eq. 28).
- $\hbar$ and $m$ are not constants of nature: $D$ is a property of the stream, how far the frame moves per sample; the classical limit $D\to0$ is the learner that does not let the frame move, whose posterior narrows to the best frame.

**(h) The history.** A small correction to the question: Schrödinger's paper on diffusion (1931, "Über die Umkehrung der Naturgesetze") came after wave mechanics (1926). He did not reach the wavefunction from diffusion; he found, five years later, that the posterior of a diffusing particle known at two times is the product of a forward and a backward solution, and set it beside $\psi^*\psi$ as an analogy he found striking. The sentence of the paper says exactly this and is right as it stands. The imaginary-time correspondence itself is the one of Feynman–Kac (Kac 1949); the reading of quantum mechanics as a diffusion is Nelson's (1966); the Euclidean quantum mechanics built on Schrödinger's 1931 problem is Zambrini's (1986).

**(i) Can everything from 3.5 be defined with the wavefunction?** Yes, with one choice to make. The statements of 3.5 — Eqs. 24–27 and 34 — are all statements about $\psi_0$, and each has its quantum form in (c). But the definition by $\mathcal S$ is what makes them exact for finite samples: $\psi_0$ is the eigenfunction of $\mathcal S$, and the Schrödinger equation it satisfies only up to the commutators. Two ways:
1. *keep $\mathcal S$ as the definition*, and say once that its leading eigenfunction is a wavefunction in the sense of Born, the ground state of the Schrödinger equation in imaginary time with $V=-\ell$, $\hbar=1$, $m=1/2D$ in the limit of small samples (the present structure, one or two sentences added);
2. *define with the wavefunction*: write the imaginary-time equation for $(\pi,\beta)$ first, Eq. 24 as its ground state, Eq. 25 as the ground-state transformation, and $\mathcal S$ as the exact propagator over one sample. Clearer to a physicist, but the exact results would then read as corrections to the continuous ones, which is the wrong way round for a learner that sees one sample at a time.

My recommendation is (1).

### The numerical check

`theory_figures/check_wavefunction.py` → `check_wavefunction_results.txt` (1201 grid points on $[-15,15]$; the runs on 301 and 601 points are kept for comparison).

| statement | result |
|---|---|
| continuity, records moving, $D=\tfrac12$: $(p_{t+1}-p_t)/\Delta t$ against $-\nabla\cdot J$, $J=D(\pi\nabla\beta-\beta\nabla\pi)/Z$ | largest difference $1.07\times10^{-3}$ at $\Delta t=0.02$, $2.8\times10^{-4}$ at $\Delta t=0.005$ (first order in $\Delta t$, the limit), against $\lvert\partial_\tau p\rvert$ up to $0.11$ |
| $J=p\,v-D\nabla p$, $v=2D\nabla\ln\beta$ | $4\times10^{-5}$ ($6.6\times10^{-4}$ on 301 points: the grid) |
| total probability from one sample to the next | $1.000000\to1.000000$ |
| harmonic record $\ell=-s^2/2$, $D=0.1$, $1$: $\lambda_0$ against $\langle\ell\rangle-D\int\psi_0'^2$ | $-0.22359$ / $-0.22353$; $-0.70709$ / $-0.70703$ (exact $-\sqrt{D/2}=-0.22361$, $-0.70711$) |
| $\int\psi_0'^2$ against $I_F/4$ | $1.1175$ / $1.1182$; $0.35349$ / $0.35357$ |
| $\mathrm{Var}\cdot\int\psi_0'^2$ (Gaussian: $=\tfrac14$) | $0.2498$, $0.2499$ |
| Gaussian bump $\ell=2e^{-s^2/2}$, $D=0.1$, $1$: $\lambda_0$ against Rayleigh | $1.70265$ / $1.70275$; $1.18774$ / $1.18780$ |
| $\int\psi_0'^2$ against $I_F/4$ | $1.3914$ / $1.3924$; $0.31485$ / $0.31489$ |
| $\mathrm{Var}\cdot\int\psi_0'^2$ (strict) | $0.2506$ (nearly Gaussian: the top of the bump is a harmonic well when $D$ is small), $0.2623$ |
| one structure: $\psi_1$ | half of its weight where it is negative; centred at $0$; gap $0.764$ |
| two structures apart (depths $2.0$, $1.6$): $\psi_1$ | weight where negative $2\times10^{-12}$: positive, on the second structure (centre $6.00$); gap $0.350$ |

The remaining differences shrink with the grid (on 301 points they were about 1%, and $\mathrm{Var}\cdot\int\psi_0'^2$ came out $0.2472$, below the bound — the derivative on the grid, not the theory); in the continuity check, once the grid is fine, what is left is first order in $\Delta t$, as it should be for the limit of small samples.

### Verdict

Yes on both counts, with two precisions. The equation is a diffusion with a source, the Schrödinger equation in imaginary time with the samples as the time, $\hbar=1$, $D=1/2m$, $V=-\ell$; but it is satisfied by the amplitudes $\pi$ (forwards) and $\beta$ (backwards), while $\psi_0$ is its stationary state, minus its energy the evidence per sample. And the Born rule $p=\psi_0^2$ is exact for the eigenfunction of $\mathcal S$, while the differential equation holds in the limit where one sample changes the probability by little. New, beyond the dictionary: the evidence per sample is the average fit minus $D/4$ times the Fisher information of the posterior, and the uncertainty relation is the Cramér–Rao bound for the posterior.

### Proposals (awaiting decision)

1. After "… has the form of Eq. 6.", one or two sentences: "$\mathcal L$ generates the Schrödinger equation in imaginary time, $\partial_\tau\pi=D^{kl}p_kp_l\pi+\ell\pi$, with the samples as the time, $\hbar=1$, the mass $1/2D$ and the potential $-\ell$: the forward amplitude $\pi_t$ obeys it forwards, the backward $\beta_t$ backwards, and $\psi_0$ is its ground state, $\lambda_0$ minus its energy. Its square is the posterior, a wave function in the sense of Born with the rule of Bayes in place of the postulate."
2. In the SI, at the walk given the records: the continuity equation, $\partial_\tau p=-\nabla\cdot J$, $J=D(\pi\nabla\beta-\beta\nabla\pi)/p(\mathbf z_{1:T})$, with $\ell$ cancelling, and $J=p\,v-D\nabla p$ with the drift of Eq. 25 — the pair $(\pi,\beta)$ as the wavefunction of a stream that changes.
3. In the main text or SI, the evidence as fit minus Fisher information, $\lambda_0=\langle\ell\rangle_{\psi_0^2}-\tfrac D4I_F$, and $\lambda_0$ as the maximum of that functional over the posteriors; the uncertainty relation as Cramér–Rao. (This one I think earns a place: it says what the learner maximises, in the language of the game.)
4. References to verify before any of these is cited: Nelson, Phys. Rev. 150, 1079 (1966); Zambrini, J. Math. Phys. 27, 2307 (1986); Aharonov, Bergmann, Lebowitz, Phys. Rev. 134, B1410 (1964); Kac (1949), already in the reading list; Reginatto, Phys. Rev. A 58, 1775 (1998). All from memory.

### Decision (2026-12-03) and changes made

1. **Proposal 1 applied.** Main text, after "… has the form of Eq. 6.": "$\mathcal L$ then generates the Schrödinger equation in imaginary time, $\partial_\tau\pi=D^{kl}p_kp_l\,\pi+\ell\,\pi$, with the samples as the time $\tau$, $\hbar=1$, the inverse of the mass $2D^{kl}$ [nelson1966] and the potential $-\ell$: $\pi_t$ obeys it forwards, the probability of the records after sample $t$ given its frame obeys it backwards, and $\psi_0$ is its ground state, $\lambda_0$ minus its energy [zambrini1986]. Its square is the posterior, a wave function in the sense of Born with the rule of Bayes in place of the postulate." ($\beta_t$ is not named in the main text, so the sentence names it by what it is.)
2. **Proposal 4.** Verified and added to `references.bib`: `nelson1966` (Phys. Rev. 150, 1079, DOI 10.1103/PhysRev.150.1079) and `zambrini1986` (J. Math. Phys. 27(9), 2307), both cited in the sentence; `aharonov1964` (Phys. Rev. 134, B1410, DOI 10.1103/PhysRev.134.B1410) verified and in the bib file, not cited. Reginatto not added: it went with proposal 3.
3. **Proposals 2 and 3 not taken**: the evidence is maximised through Hellmann–Feynman, Eq. 26, and that is the equation the paper works with. The continuity equation and the Fisher-information form stay in this note.

Main text 20 pages, no new equation, numbers unchanged. **Section 6 closed.**

---

## 7. The equation of motion of the invariants

### The question (2026-12-03)

If $\mathcal S$ and $M$ are a Lax pair, the eigenfunctions $\psi_n(a)$ of Eq. 28 obey $\partial_a\psi=M\psi$. Defining $\mathcal S(a)=e^{aM}\mathcal S\,e^{-aM}$, the Lax equation $d\mathcal S/da=[M,\mathcal S]$ holds whatever the transformation $M$. Does this give a hierarchy of integrable equations, one for each $M$, and does it mean anything for us?

### Notes

**(a) Any $M$ gives a Lax equation; that part is empty.** For any operator $M$, $\mathcal S(a)=e^{aM}\mathcal Se^{-aM}$ has the eigenvalues of $\mathcal S$ and the eigenfunctions $\psi_n(a)=e^{aM}\psi_n$, $\partial_a\psi_n=M\psi_n$: a similarity transformation, linear, with nothing to integrate. A Lax pair has content only when a *form* is kept: $\mathcal S(a)$ must remain an operator of the same kind — here, the evidence operator of some record seen through the same step, $e^{\ell_a/2}e^{Dp^2}e^{\ell_a/2}$, or, in the limit of small samples, $\mathcal L(a)=D\,p^2+\ell_a$. Then $[M,\mathcal L]$ must be a function of the frame (a multiplication), the Lax equation becomes an equation for the record alone, $\partial_a\ell=[M,\mathcal L]$, and that equation is nonlinear when $M$ is built from the record. For a general $M$, $\mathcal L(a)$ is an operator with the right spectrum that is not the evidence operator of any record.

**(b) Which $M$ keep the form.** For $\mathcal L=D\,p^2+\ell$ (one frame parameter):
- *first order* ($M=v(s)p+\dots$): $[M,Dp^2]$ has a second-order part unless $v$ is constant, so only the shift survives ($[p,\mathcal L]=\ell'$); in more frame parameters, the shifts and the rotations, as in Eq. 27. The record is carried, $\partial_a\ell=v\cdot\nabla\ell$, a linear transport: the change of frame. A dilation changes the step, a fixed $p^3$ gives an operator of the third order (both checked below).
- *third order*: $M$ must be built from the record, $B=4p^3+3(qp+pq)$ with $q=\ell/D$, and then $[B,\mathcal L]$ is the multiplication by $D(q'''+6qq')$:
$$\partial_a\ell=\ell'''+\frac{6}{D}\,\ell\,\ell' ,$$
the Korteweg–de Vries equation for the record. Derivation: $[4p^3,q]=4(q'''+3q''p+3q'p^2)$, $[6qp,p^2]=-6q''p-12q'p^2$, $[6qp,q]=6qq'$, $[3q',p^2]=-3q'''-6q''p$; the terms in $p^2$ and $p$ cancel and $q'''+6qq'$ remains.
- *fifth, seventh, … order*: the higher members of the KdV hierarchy, each an operator built from the record, each a nonlinear flow of the record; all the flows commute (Lax 1968; Gardner, Greene, Kruskal, Miura 1967; from memory, to verify before citing).

So the hierarchy is not one equation per transformation $M$: it is one per order, and **the shift is its first member** — the transformations of the frame are the linear bottom of a hierarchy whose other members change the record in ways that are not changes of the frame. All keep every $\lambda_n$.

**(c) What the flows are for us: records that the evidence does not tell apart.** The flows move the record while keeping all the invariants: the evidence $\lambda_0$ and the rates $\lambda_0-\lambda_n$ at which the learner forgets. By Hellmann–Feynman (Eq. 26), along any such flow
$$\frac{d\lambda_n}{da}=\int\psi_n^2\,\partial_a\ell=0 :$$
they are **flat directions of the evidence**, directions in which maximising the evidence through Eq. 26 cannot move the record, because nothing changes. For the shift we know what the flat direction is: the frame, which the evidence does not fix and the posterior does. The question is what the others are.

**(d) For the records that a game learns, the flat directions are one frame for each structure.** A record that is held and decays away from its structures has, as its invariants, $N$ eigenvalues $\lambda_n=D\kappa_n^2$ above the edge (one for each structure, section 5) — and, besides, a reflection coefficient, the part of the record that binds nothing (a background). When the reflection coefficient vanishes (a *reflectionless* record), the record is fixed by its $N$ eigenvalues and $N$ positions, and nothing else:
$$\ell=2D\,\partial_s^2\ln\det(1+A),\qquad A_{mn}=\frac{c_mc_n\,e^{-(\kappa_m+\kappa_n)s}}{\kappa_m+\kappa_n},\qquad c_n^2=2\kappa_ne^{2\kappa_nx_n}$$
(Kay and Moses 1956; from memory). The eigenvalues do not depend on the positions $x_n$, *even when the structures overlap*; the shift moves all the $x_n$ together, the KdV flow moves each at its own speed $4\kappa_n^2$, the next flows at $16\kappa_n^4,\dots$: $N$ independent flows, which move the $N$ structures independently. In the language of integrable systems, the $\lambda_n$ are the actions and the $x_n$ the angles. In ours: **the record is its invariants and one frame for each structure, and the evidence fixes the first and leaves the second free**. The hierarchy is what gives each concept its own frame; the shift alone gives one frame to all.

And these records are the ones the game produces. The soliton of Eq. 34, $\ell=g\psi_0^2=2D\kappa^2/\cosh^2\kappa(s-s_0)$ with $\kappa=g/4D$, is the one-soliton of KdV, reflectionless (the Pöschl–Teller well with one bound state). For $N$ structures, the trace identity
$$\ell=4D\sum_n\kappa_n\,\psi_n^2$$
holds for every reflectionless record: the record is the sum of the squares of its own eigenfunctions, weighted by $4D\kappa_n=4\sqrt{D\lambda_n}$ — for structures apart, the posteriors of a learner aligned on each structure. With one structure it is Eq. 34 ($g=4D\kappa$). So the self-consistent record — the record learned from the posteriors it produces — is reflectionless, and for it the hierarchy is exact. Open: for $N$ structures Eq. 34 would need a weight $g_n=4D\kappa_n$ for each structure; with a single $g$ all the structures come out with the same $\kappa$, the same evidence. Whether training gives each structure its own weight is the next question if we follow this.

**(e) The conserved quantities of the flows are the invariants, written as integrals of the record.** KdV conserves $\int\ell$, $\int\ell^2$, …; for a reflectionless record, $\int\ell\,ds=4D\sum_n\kappa_n$ and $\int\ell^2ds=\tfrac{16}{3}D^2\sum_n\kappa_n^3$ (and with a background, these plus integrals of the reflection coefficient). The total weight of the record is fixed by the invariants, wherever the structures sit.

**(f) Where it holds.** For $\mathcal L$, the limit of small samples, with one frame parameter. For the exact $\mathcal S$ the eigenvalues of a reflectionless record move with the separation by the commutators — $6\times10^{-2}$ when one sample carries the whole record, falling as the square of the size of the sample (below); whether a discrete integrable hierarchy keeps the form $e^{\ell/2}e^{Dp^2}e^{\ell/2}$ exactly I do not know. With more frame parameters there is no KdV hierarchy in general: only the isometries are left (the two-dimensional analogue, the Novikov–Veselov equation, keeps a single level; from memory, to verify).

**(g) What this means, in short.**
1. The question's Lax equation for an arbitrary $M$ is a similarity, true and empty; the content is in requiring that the record stay a record. That gives the isometries (Eq. 27) and, above them, the KdV hierarchy for the record.
2. The invariants do not fix the record up to a change of frame: the flows of the hierarchy are flat directions of the evidence, which Eq. 26 cannot resolve.
3. For the self-consistent (reflectionless) records, those flat directions are exactly one frame for each structure: the record is the invariants of its concepts and the frame of each. This is the statement "one invariant for each structure" of Eq. 28 completed by "and one frame for each structure".
4. The soliton of Eq. 34 is the first member, and the $N$-structure record is the $N$-soliton, $\ell=4D\sum\kappa_n\psi_n^2$.

### The numerical check

`theory_figures/check_isospectral_flows.py` → `check_isospectral_flows_results.txt`. Reflectionless records with $\kappa=(1,0.6)$, $D=1$; spectral derivatives on a periodic grid.

| statement | result |
|---|---|
| any conjugation keeps the eigenvalues (shift, dilation, $p^3$, $B$) | $(0.36, 1)\to(0.36,1)$ for all four |
| $[M,\mathcal L]$ a multiplication? ($([M,\mathcal L]f)/f$ for two test functions, relative difference) | shift $7\times10^{-10}$ (and $=\ell'$ to $2\times10^{-11}$); dilation $0.45$; $p^3$ $0.78$; KdV $B$ $3\times10^{-5}$ |
| $[B,\mathcal L]$ against $D(q'''+6qq')$ | $4\times10^{-6}$ (values up to $6.15$): the KdV equation |
| eigenvalues of the reflectionless record at separations $12,4,1,0$ | $1.000000$, $0.360000$ at all four, overlapping included |
| the same for two Gaussian bumps | $\lambda_0=1.188,1.206,1.943,2.124$: changes once they overlap |
| Hellmann–Feynman $\int\psi_n^2\,\partial\ell/\partial x_1$, reflectionless | $\le6\times10^{-10}$ at every separation; Gaussian bumps $3.5\times10^{-2}$, $0.33$ at separations $4$, $1$ |
| the posterior moves while the evidence does not | centre of $\psi_0^2$: $-7.39$, $-3.36$, $-1.40$, $-0.51$ |
| KdV flow as motion of the structures (overlapping, at $\mp2$) | $-4.00000\,\partial_{x_1}-1.44000\,\partial_{x_2}$, residual $5\times10^{-9}$; $4\kappa_n^2=4,1.44$; shift $+1,+1$ |
| trace identity $\ell=4D\sum\kappa_n\psi_n^2$ | $\le2\times10^{-13}$ at every separation |
| $\int\ell$, $\int\ell^2$ | $6.400000=4D\sum\kappa_n$; $6.485333=\tfrac{16}{3}D^2\sum\kappa_n^3$, at separations $12$ and $0$ |
| exact $\mathcal S_\varepsilon$: spread of $\ln\lambda_0/\varepsilon$ over the separations | $6.2\times10^{-2}$, $7.4\times10^{-3}$, $8.7\times10^{-4}$ at $\varepsilon=1,0.3,0.1$: as $\varepsilon^2$ |

### Verdict

The Lax equation with an arbitrary $M$ is a similarity transformation and says nothing; the hierarchy appears when the record is required to stay a record. Its first member is the shift (our change of frame), the next is KdV for the record, and all keep the invariants. For us the flows are the directions the evidence cannot see, and for the self-consistent records — the soliton of Eq. 34 and its $N$-structure form $\ell=4D\sum\kappa_n\psi_n^2$ — they are exactly one frame for each structure. Exact in the limit of small samples with one frame parameter.

### Proposals (awaiting decision)

1. Nothing in the text yet. If this is followed, the place is after the sentence of Eq. 28 on "one invariant for each structure", with one sentence: "Beyond the isometries, the record can change while all the invariants stay: in the limit of small samples and for one frame parameter these changes are the flows of the hierarchy of Korteweg and de Vries, of which the shift is the first; for a reflectionless record, the soliton of Eq. 34 and its form with several structures, $\ell=4D\sum_n\kappa_n\psi_n^2$, they move each structure on its own, one frame for each structure, and the evidence does not see them." References to verify first: Lax 1968 (in the bib), Gardner–Greene–Kruskal–Miura 1967, Kay–Moses 1956.
2. The open question in (d): does training give each structure its own weight $g_n=4D\kappa_n$, so that the self-consistent record with $N$ structures is the $N$-soliton? It is a theory item for the handover, not for the text now.

### Continuation (2026-12-03): the limit, the soliton records as a family, several frame parameters

#### The questions

(i) "In the limit of small samples, $\mathcal L(a)=Dp^2+\ell(a)$": does this mean $\ell$ small, so that the operators in the exponentials of $\mathcal S$ commute? Say so. (ii) Each equation of the hierarchy gives a frame for each structure (soliton), and they can be computed analytically, as for the soliton, by $\det(1+A)$, looking for the reflectionless record. (iii) With $N$ frame parameters the Lax pair gives nothing integrable beyond transport, one frame for all. As for the many-body Schrödinger equation, where the Lorentz model of the refractive index assumes particles that do not interact: can we take $D^{ab}p_ap_b$ as $N$ independent diffusions $D_{aa}p_a^2$, get a KdV for each coordinate and all the frames and structures back? Is it reasonable when the solitons do not interact, footprints far enough apart? The aim: an analytic approximation, for the initial guess of the numerics and for the physics, that could replace lines 478–496 (Eqs. 30–32).

#### Notes

**(h) The limit is not "$\ell$ small"; it is $\ell$ and the step small together.** The two operators never commute, $[\ell,p^2]=-\ell''-2\ell'p\neq0$, whatever the size of $\ell$. What is small is their product. For the symmetric form,
$$\ln\mathcal S=\ln\big(e^{\ell/2}e^{Dp^2}e^{\ell/2}\big)=Dp^2+\ell-\tfrac1{24}\big[\ell,[\ell,Dp^2]\big]+\tfrac1{12}\big[Dp^2,[Dp^2,\ell]\big]+\dots,$$
with $[\ell,[\ell,Dp^2]]=2D\ell'^2$ (a correction $-\tfrac{D}{12}\ell'^2$ to the record) and $[Dp^2,[Dp^2,\ell]]=D^2(\ell''''+4\ell'''p+4\ell''p^2)$ (a correction to the step). Scaling the record and the step together, $\ell\to\varepsilon\ell$, $D\to\varepsilon D$, the corrections are of order $\varepsilon^3$ against $\varepsilon$: relative $\varepsilon^2$, as the spread of the eigenvalues in check (6) of this section ($6.2\times10^{-2}$, $7.4\times10^{-3}$, $8.7\times10^{-4}$ at $\varepsilon=1,0.3,0.1$). In words: the record of one sample says little (a small change of the log-probability across a structure), *and* the step of one sample is short against the width $w$ of the structures, $D\ll w^2$. Small $\ell$ with a long step is the opposite limit, $\mathcal S\simeq e^{Dp^2}(1+\ell)$, not this one. The ratio of the two stays free, and it is the scale: this is how the text already puts it at Eq. 29, "$\gamma$ and $D$ small at a given $b$", $b^2=D/\gamma$, with $\mathcal S_z=1+\gamma(b^2p^2+z)+\dots$. So the hierarchy of KdV is for $\mathcal L_b=b^2p^2+z$: for the record itself, with $b^2$ in the place of $D$.

**(i) One frame for each structure: the positions are the frames, the flows a basis of their motions.** In the $N$-soliton record the $N$ positions $x_n$ are the frames, one for each structure. The flows of the hierarchy do not each belong to one structure: the $k$-th moves structure $n$ at a speed $\propto\kappa_n^{2(k-1)}$ (shift: all at the same speed; KdV: $4\kappa_n^2$, checked; the next: $16\kappa_n^4$). The first $N$ flows are independent because these speeds form a Vandermonde matrix, invertible when the $\kappa_n$ are distinct — which they are, in one frame parameter the eigenvalues are never degenerate — and their combinations move one structure at a time. So "each equation a frame" should read "$N$ equations, $N$ frames".

**(ii) Yes, all of it is analytic.** For given $\kappa_n$ and $x_n$: the record $\ell=2D\,\partial_s^2\ln\det(1+A)$; the eigenvalues $\lambda_n=D\kappa_n^2$; the eigenfunctions in closed form, $\psi_n(s)=\sum_m[(1+A)^{-1}]_{nm}c_me^{-\kappa_ms}$, already normalised (checked: overlap with the numerical eigenfunctions $1.00000000$, overlapping structures included); the posterior $\psi_0^2$; the trace identity $\ell=4D\sum\kappa_n\psi_n^2$. "Looking for the reflectionless record" of a given record is keeping its bound states and discarding its reflection coefficient: fitting $2N$ numbers $(\kappa_n,x_n)$, or reading $\kappa_n=\sqrt{\lambda_n/D}$ from the eigenvalues of a one-parameter problem (cheap) and the $x_n$ from the centres of the $\psi_n$. This is the semi-classical signal analysis of Laleg-Kirati, Crépeau and Sorine (`laleg2013`, already cited after Eq. 29): a signal written as $4h\sum_n\kappa_n\psi_n^2$, our identity with $h^2=D$. For a record that is not reflectionless it becomes exact as the step shrinks — two overlapping bumps: relative error $0.17$, $0.034$, $0.012$, $0.002$ at $D=2,0.5,0.1,0.02$ — **but with many levels per structure** ($2,3,7,15$ eigenvalues above the edge for two structures). One level for each structure, the soliton picture, is the regime where the scale is that of the structure: for a structure of height $A$ and width $w$ fitted by the Pöschl–Teller well $D\nu(\nu+1)\kappa^2/\cosh^2\kappa s$ (height and curvature matched), one level when $\nu\le1$, that is $D\ge Aw^2$ (in the units of Eq. 29, $b\ge w\sqrt{z_{\max}}$). And $\nu=1$ is the reflectionless one-soliton.

For one structure, the Pöschl–Teller well is the analytic family to use, any $\nu$: $\lambda_0=D\kappa^2\nu^2$, $\psi_0\propto\cosh^{-\nu}\kappa s$. For a Gaussian bump it is a very good guess: overlap of $\cosh^{-\nu}$ with $\psi_0$ $0.99993$, $0.99981$, $0.99987$ at $D=0.1,0.5,2$, $\lambda_0$ within $0.3\%$–$5\%$, where the harmonic guess is off by up to $40\%$ (at $D=2$: $0.586$ against $0.955$; Pöschl–Teller $1.000$, with $\nu=1.00$: there the bump behaves as the one-soliton).

**(iii) Several frame parameters.**
1. *The step is always diagonal.* $D^{kl}$ is symmetric and positive: in its principal axes $D^{kl}p_kp_l=\sum_aD_a p_a^2$ exactly, and a rescaling of the axes makes it $D\,p^2$. Writing the step as $N$ independent diffusions is not an approximation; the approximation is on the record.
2. *If the record is a sum, $\ell=\sum_a\ell_a(s_a)$, everything separates exactly* — even for the exact $\mathcal S$, since then every factor is a product and factors of different coordinates commute: $\mathcal S=\bigotimes_a\mathcal S_a$, eigenvalues the products (checked: $10^{-14}$), eigenfunctions the products, and each coordinate has its own hierarchy of KdV. This is the system of particles that do not interact: the particles are the coordinates of the frame, and the interaction is the part of $\ell$ that is not a sum.
3. *But a sum is not a set of footprints.* $\ell_x(x)+\ell_y(y)$ is a cross of two ridges, not a localised structure; with $M_a$ structures along each coordinate it has $\prod_aM_a$ maxima, on the grid of the crossings. Structures at arbitrary places in the plane cannot be written as a sum. So "footprints far apart" is not the condition for this approximation: the interaction it neglects is not between the structures, it is between the coordinates of one structure.
4. *The approximation that does the job is the mean field* — Hartree, which is also what "particles that do not interact" means in a solid: the best product $\Psi=\prod_a\psi_a(s_a)$, each $\psi_a$ the leading eigenfunction of a one-parameter problem whose record is $\ell$ averaged over the other coordinates, $\ell^{\rm eff}_a(s_a)=\int\ell\prod_{b\ne a}\psi_b^2$, iterated. It gives a **lower bound** on the evidence, $\lambda_{\rm mf}\le\lambda_0$ ($\lambda_0$ is the largest Rayleigh quotient), and each $\ell^{\rm eff}_a$ can be fitted by Pöschl–Teller or by solitons: analytic in each coordinate. The axes matter: those of the structure (its normal modes, after making the step isotropic), in which the mean field is exact in the harmonic limit — the Lorentz oscillator is exactly that, harmonic and in normal modes. Checked for a tilted Gaussian structure: mean field in its own axes $1.14688$ against $\lambda_0=1.14754$, overlap $0.9998$; in the wrong axes $1.10573$, overlap $0.983$; harmonic $1.010$. For a curved structure no axes separate it: $0.769$ against $0.803$, overlap $0.990$. Curvature is the interaction between coordinates — for instance a rotation and the shifts of a structure that is not at the centre of the rotation, whose generators do not commute.
5. *Footprints far apart is a different and good approximation, in any number of frame parameters*: each structure is then its own local problem, with its own eigenvalue, its own eigenfunction and its own frame; the coupling falls exponentially with the distance. Two structures of width $1$ in the plane: the change of the eigenvalues when one moves sideways, $3\times10^{-7}$, $1.2\times10^{-3}$, $0.11$ at distances $8$, $5$, $3$. So "one frame for each structure" holds in $N$ frame parameters up to an exponentially small coupling; only in one parameter, for reflectionless records, does it hold exactly for structures that overlap. In $N$ parameters there is no exact flat direction beyond the isometries, as you say.

**(iv) The approximation chain, as I would set it up for the numerics.** For each structure apart from the others: its axes (normal modes, step made isotropic) → mean field along them → each effective one-parameter record fitted by Pöschl–Teller (one level per structure when $b\gtrsim w\sqrt{z_{\max}}$, the one-soliton at $\nu=1$) → $\lambda$, $\psi_0$ as products of $\cosh^{-\nu_a}$, a lower bound on the evidence, and the frame of the structure as the centre. For structures that overlap along one coordinate: the $N$-soliton of (ii). Then the full numerics start from there. Analytic, and with a known direction of the error (a lower bound), which is what an initial guess needs.

**(v) On replacing lines 478–496 (Eqs. 30–32).** I would not replace them yet, and not all of them. They do two different jobs.
- *Eq. 30*, the law to be found, $\ell=\sum\theta_\alpha W_\alpha$, with a generic basis. The soliton records are a law of exactly this kind, with a property the generic basis lacks: their numbers split into invariants $\kappa_n$, which the evidence fixes through Eq. 26, and frames $x_n$, which it does not see and the posterior fixes. That is the natural candidate to sit beside, or in place of, the generic basis, once checked on the records of the game.
- *Eqs. 31–32*, the reading of the frame through the background ($\chi$, and the bound of the matched filter): they hold for any structure and are needed whatever $\ell$ is. With Pöschl–Teller they may become analytic (its eigenfunctions are known, bound and continuum), which would be worth doing; but they stay.

So my proposal is to keep this in the note, run the chain of (iv) on the numerics first, and then write a paragraph "the record as solitons" after Eq. 30, keeping Eqs. 31–32.

#### The numerical check

`theory_figures/check_separable_frames.py` → `check_separable_frames_results.txt`; and (7) of `check_isospectral_flows.py`.

| statement | result |
|---|---|
| record a sum, exact $\mathcal S$ in two parameters: eigenvalues against the products | equal to $10^{-14}$ |
| tilted Gaussian structure ($D=0.5$): $\lambda_0$; mean field in its axes; in the wrong axes; harmonic | $1.14754$; $1.14688$ (overlap $0.9998$); $1.10573$ ($0.983$); $1.010$ |
| curved structure: $\lambda_0$; mean field, wrong axes / own axes | $0.80313$; $0.75365$ / $0.76877$ (overlap $0.984$ / $0.990$) |
| mean field below $\lambda_0$ in every case (lower bound) | yes |
| two structures in the plane, sideways move: change of $\lambda_0$ at distances $8,5,3,1.5$ | $3\times10^{-7}$, $1.2\times10^{-3}$, $0.11$, $0.29$ |
| Pöschl–Teller guess for a Gaussian bump, $D=0.1,0.5,2$: $\lambda_0$ (exact / guess); overlap | $1.7026/1.7078$, $1.3873/1.4069$, $0.9548/1.0000$; $0.99993$, $0.99981$, $0.99987$ |
| any record against $4D\sum\kappa_n\psi_n^2$, $D=2,0.5,0.1,0.02$ (relative) | $0.17$, $0.034$, $0.012$, $0.002$, with $2,3,7,15$ levels ($D=0.005$: $0.004$, grid-limited) |
| closed-form $\psi_n$ of the 2-soliton against the numerical ones | overlap $1.00000000$, norm $1.00000000$, apart and overlapping |

#### Proposals (awaiting decision)

1. In the text, the sentence after Eq. 26 — "When each sample changes the probability by little, $\mathcal S$ is the exponential of $\mathcal L$ up to commutators of the two terms" — made precise: "When the record of one sample says little and the step is short against the width of the structures, the two small together at a given ratio, $\mathcal S$ is the exponential of $\mathcal L=D^{kl}p_kp_l+\ell$ up to commutators of the two terms, which are of the third order in their size; …" (the ratio is the scale $b$ of Eq. 29).
2. Nothing else in the text now; run the chain of (iv) in the numerics, then decide on a paragraph after Eq. 30.
3. References to verify if this goes in: Kay and Moses (1956) for the reflectionless records and their eigenfunctions; Pöschl and Teller (1933); a reference for the mean field as a lower bound (Rayleigh–Ritz is standard).

#### Decision (2026-12-03) and changes made: the text restructured

The user asked for a first restructuring of the text (numbers of lines in his message refer to the earlier PDF): a new subsection for the first way, holding the theory — the limit of small samples, the Lax pair in one frame parameter, the hierarchy of KdV, the solitons, the relations between $\ell$ and $\psi_0$, and for several frame parameters the diagonal step, the mean field and the results in closed form — with the text on the first way, following the frame, the background, the first step and the potential found from the evidence brought into one narrative. Done:

1. **Section 3.5** now ends: Lax paragraph → *A frame on a chaotic orbit* → *Practice and training* (Eq. 29) → *The potential, in two ways* (both ways announced; the second way with its Eq. 30 and its literature; "We study the first way first").
2. **New Section 3.6, "The first way: the record as the potential"** (label `sec:G-first-way`; title can be shortened to "The first way"): *The point and the scale* (Eq. 31, the old Eq. 29, with the limit made precise: $\gamma$ and $D$ small together at a given $b$, $[z,p^2]\ne0$ for any size, corrections of the third order, relative $\gamma^2$; "a record that is small with a step that is long is the other limit") → *The hierarchy* (new **Eq. 32**, KdV for the record, $M=4p^3+\frac3D(\ell p+p\ell)$; flat directions by Hellmann–Feynman) → *Solitons* (new **Eq. 33**, reflectionless records and their eigenfunctions in closed form; new **Eq. 34**, the trace identity; the signal analysis of `laleg2013`; one level per structure when $D\gtrsim\ell_{\max}w^2$; Pöschl–Teller) → *Several frame parameters* (diagonal step; sums separate exactly; ridges not structures; new **Eq. 35**, the mean field of Hartree, lower bound; normal modes and the model of Lorentz; curved structures; structures apart, exponential coupling) → *Following the frame* (the literature on the point learner, unchanged) → *The record with its background* (Eqs. 36–37, unchanged, plus one sentence: closed-form eigenfunctions for the solitons and Pöschl–Teller) → *The first step of the game* (plus: at the scale of the structures one level each, close to a soliton, first guess in closed form) → *The new concept* (plus: the two ways may meet — the $\kappa_n,s_n$ of Eq. 33, carried by Eq. 35, are a law of the form of Eq. 30 whose numbers split into invariants and frames) → *A potential found from the evidence* (Eq. 38, plus: the soliton is Pöschl–Teller with $\nu=1$, Eq. 33 with one structure and Eq. 34 with $g=4D\kappa$; for several structures one weight each, a single $g$ giving them all the same evidence).
3. **After Eq. 26**, the limit sentence (continuation proposal 1) now reads: "When the record of one sample says little and the step is short, the two small together at a given ratio (Section 3.6), $\mathcal S$ is the exponential of $\mathcal L$ up to commutators of the two terms, of the third order in their size, …".
4. **SI**, new paragraph in S5, *The limit of small samples, the hierarchy, the solitons and the mean field*: the third-order commutators, the derivation of $[M,\mathcal L]$, why only the shift at first order, and all the numbers of `check_isospectral_flows.py` and `check_separable_frames.py`.
5. **References verified and added**: `kay1956` (J. Appl. Phys. 27, 1503, DOI 10.1063/1.1722296), `poschl1933` (Z. Phys. 83, 143, DOI 10.1007/BF01331132; pages from memory with the DOI), `hartree1928` (Proc. Camb. Phil. Soc. 24, 89, DOI 10.1017/S0305004100011919).

**Equation numbers, old → new**: Lax 28 → 28; the sample with a response 33 → **29**; the law 30 → 30; the record as the potential 29 → **31**; KdV **32** (new); reflectionless **33** (new); trace **34** (new); Hartree **35** (new); $\chi$ 31 → **36**; its variance 32 → **37**; the soliton 34 → **38**. Main text 22 pages (from 20), SI 17 (from 16); no errors, no overfull lines. Earlier sections of this note keep the old numbers. Section 7 proposal 1 (one sentence after Eq. 28) is superseded by the subsection.

---

## 8. Numerics: the first way in closed form as the initial guess (2026-12-03)

### The question

The user, while reading the restructured text: go ahead with numerics. The aim stated before: the analytic results of Section 3.6 as a good initial guess for the numerics, and an insight into the physics.

### What was run

`theory_figures/check_first_way_chain.py` → `check_first_way_chain_results.txt`. The learner of the first way, $\ell=\gamma z$, the exact $\mathcal S_z$ on a periodic grid. The **chain in closed form**, from the record alone, with no eigenvalue problem: (1) smooth the record at the scale $b$ and take its local maxima above a threshold; (2) fit each structure on the raw record by a well of Pöschl and Teller, $h/\cosh^2\kappa(s-s_0)$, least squares in a window — in two frame parameters along the two axes of the structure, taken from the Hessian of the smoothed record at the maximum; (3) $\nu$ from $h=b^2\nu(\nu+1)\kappa^2$, the evidence per sample $\gamma b^2\kappa^2\nu^2$, the eigenfunction $\cosh^{-\nu}$ (in two parameters the product over the axes). Then, optionally, (4) one application of $\mathcal S$ to each guess and a Ritz step in their span.

One frame parameter: a ring of 240, three Gaussian structures (height, width, place) $(1,3,50)$, $(0.8,3.5,64)$, $(1.2,4,150)$ — the first two overlapping — white background $\sigma=0.25$; $\gamma=0.1$, $b^2=14$ ($D=1.4$, one level for each structure, $\nu\approx0.65$–$0.9$). Two frame parameters: $64\times64$, a tilted ellipse (widths 3 and 6, at $30^\circ$) and a curved structure, $\sigma=0.15$; $\gamma=0.1$, $b^2=6$.

### Results

| | chain | exact |
|---|---|---|
| 1D, isolated structure (150): evidence per sample | $0.0611$ (Rayleigh of the guess $0.0613$) | $0.0614$ |
| its place; overlap of the guess | $149.74$; $0.9999$ | $149.72$ |
| 1D, overlapping pair (50, 64): evidence | $0.0448$, $0.0258$ | $0.0468$, $0.0196$ |
| overlaps of the guesses | $0.976$, $0.791$ | |
| after the Ritz step (three applications of $\mathcal S$): evidence; overlaps | $0.0465$, $0.0187$; $0.9987$, $0.9938$ | $0.0468$, $0.0196$ |
| LOBPCG to the three leading eigenvectors, tol $10^{-6}$ | 38 iterations from the guesses | 71 from random vectors |
| 200 records, place of the structure at 50: bias, rms | $+0.53$, $1.53$ px | centre of the exact eigenfunction on it: $+4.39$, $4.66$ px |
| at 64 | $-0.86$, $1.74$ px | $-3.75$, $4.12$ px |
| at 150 (isolated) | $+0.02$, $0.69$ px | $+0.01$, $0.43$ px |
| 2D, tilted ellipse: evidence (Rayleigh of the product guess, a lower bound); overlap | $0.0324$; $0.987$ | $0.0342$ |
| 2D, curved structure | $0.0183$; $0.957$ | $0.0231$ |
| LOBPCG to the two leading eigenvectors | 34 iterations | 61 from random |

### What it says

1. **For a structure on its own the chain is nearly the answer**: the evidence to $0.5\%$, the eigenfunction to an overlap of $0.9999$, the place to a fraction of a pixel, from a fit of three numbers. The exact operator reads the place better ($0.43$ against $0.69$ px rms): the eigenfunction uses the whole record, the fit a window.
2. **For structures that overlap, the exact eigenfunctions are not frames.** Their centres are pulled towards each other by $\approx4$ px (bias $+4.39$ and $-3.75$, the true distance being 14): the eigenfunctions of two overlapping wells that are not reflectionless mix, the second being made orthogonal to the first. The fits of the chain, one structure at a time, keep the places with a bias below one pixel. This is the statement of Section 3.6 seen in the data: one frame for each structure is exact for a record without reflection, and for any other record the frames must be read from the structures, not from the centres of the eigenfunctions, once they overlap. The invariants are fine either way (the Ritz step gives the evidence to $0.6\%$ and $5\%$).
3. **The mean field and Pöschl–Teller in two frame parameters** give the evidence from below, as they must: $5\%$ below for the tilted ellipse, $21\%$ for the curved structure, whose coordinates are tied (overlap $0.957$).
4. **As initial guesses** they halve the iterations of LOBPCG ($38$ against $71$, $34$ against $61$); with one application of $\mathcal S$ per guess and a Ritz step they already give the evidence of all the structures within a few per cent. The gain in iterations is modest because LOBPCG converges fast anyway on these sizes; what the chain gives that the iterations do not is the places of overlapping structures and the parametrisation by invariants and frames.

### Open, for the next numerics (awaiting decision)

1. For overlapping structures, replace the single fits by a joint fit of the reflectionless record of Eq. 33 (or of a sum of wells), and compare its places with the chain and with the posterior of the frame given all the records along a stream (not the eigenfunction of a held record).
2. A stream where the frame walks (records that change), with the chain as the start of the forward–backward pass.
3. The choice of $b$ by the evidence (the first step of the game, "still to be shown"): scan $b$ and see whether $\lambda_0$, or the evidence per structure, picks the scale of the structures.

---

## 9. Clarifying Section 3.6, and mean fields beyond Hartree (2026-12-03)

### The points raised (line numbers of the PDF of 10:56)

1. Lines 448–461 assume a Gaussian background, but everything is then written with $\ell$. Is the Gaussian needed? Keep the minimal assumption, the theory general, and give the Gaussian case as an example.
2. Line 462: add the line where the Lax equation reads $d\ell/da=[M,\mathcal L]$.
3. Eq. 38 is discussed earlier: bring the relevant text (567–583) up to the 1D theory. Since Eq. 33 gives $\psi$ and $\ell$, $\psi_0$ is the fundamental soliton; do we need to derive the NLS, or refer to Eq. 33?
4. Lines 491–496: say why the separability of $\ell$ in $\mathbf s$ is considered — because of the second way, Eq. 30 — which unifies the two ways.
5. To understand: Hartree gives $N$ frames for $N$ dimensions, each a fundamental soliton of a non-interacting one-dimensional KdV; beyond that, no solution in this mean field?
6. Density functional theory (Hohenberg–Kohn, Kohn–Sham: Eq. 35-like equations with a common effective potential, exact if the functional is known). Does it make sense to generalise Hartree to it?

### Notes and what was done

**(1) The Gaussian is not needed, but the linearity is.** With the point learner and a background that is *independent from place to place* (the only assumption needed), Eq. 22 gives $\ell(\mathbf z,s)=f(z(s))$, $f(z)=\ln q(z-u)/q(z)$: a function of the record at the frame, the log-likelihood ratio of "point here" against "background". It is *not* $\gamma z$ in general: for a Gaussian $f$ is a straight line, $\ell=\gamma z$, $\gamma=u/\sigma^2$; for heavier tails (Laplace, Student) $f$ bends and saturates, so a large value of the record counts little more than a moderate one (a robust reading); for Poisson counts it happens to be linear again. Independence is what makes $\ell$ local; with a coloured Gaussian background $\ell$ is the whitened record, $u\,(\Sigma^{-1}z)(s)$. **Done** in the text: new **Eq. 31**, $\ell=f(z(s))$; then $\ell=\gamma\zeta$ ($\gamma$ the size, $\zeta$ the record as read) and Eq. 32 in $\zeta$; the Gaussian case ($\zeta=z$, minus the record the potential, inverse scattering, signal analysis) as the example, and one sentence on heavier tails. The paragraph on the background ($\chi$, Eqs. 38–39) is now stated for the Gaussian background, where it was derived.

**(2) Done**: new **Eq. 33**, $d\mathcal L/da=[M,\mathcal L]$ and, the step being fixed, $\partial\ell/\partial a=[M,\mathcal L]$, "which requires $[M,\mathcal L]$ to be a function of the frame"; the KdV equation (now Eq. 34) is introduced from it.

**(3) Yes, with one nuance, and done.** Eq. 33 (now Eq. 35) and the trace identity (now Eq. 36) hold for *any* record without reflection; they do not say that the record *is* one. The closure — $\delta\lambda_0/\delta\ell=\psi_0^2$ (Eq. 26) with a quadratic cost, so $\ell=g\psi_0^2$ — is what *selects* such a record among all potentials. Once it is stated, no separate derivation of the NLS is needed: its solution is the record of Eq. 35 with one structure, Eq. 36 reads $\ell=4D\kappa\psi_0^2$, so $g=4D\kappa$, $\kappa=g/4D$, $\lambda_0=g^2/16D$; "put into $\mathcal L\psi_0=\lambda_0\psi_0$ the closure is the stationary NLS, and this is its soliton" (inline, no display). The paragraph *A potential found from the evidence* now sits right after *Solitons*, before *Several frame parameters*; Eq. 38 (display) is removed; the KPZ / Zakharov–Shabat sentences are kept ("the soliton above is its solution at rest"). The SI derivation is kept (it checks the closure numerically) and now ends on Eqs. 35–36. The new-concept paragraph points back to it.

**(4) Done**, with the reason as you put it: "Whether the record separates is a question about its law, Eq. 30: the terms $W_\alpha$ that hold one coordinate each make a sum over the coordinates, and the terms that hold two or more are what ties them." And at the end of the mean-field part: "This is where the two ways meet: the mean field keeps of the law of the second way the terms in one coordinate and the average of the others, and the first way fits each of its factors in closed form."

**(5) Not quite: Hartree gives one frame, with $N$ coordinates, for each structure.** The $N$ factors $\psi_a(s_a)$ of one Hartree product are the $N$ coordinates of the frame of *one* structure (the place of factor $a$ is coordinate $a$ of that frame), not $N$ frames. Each factor is the leading eigenfunction of its one-parameter problem with the averaged record $\bar\ell_a$; *if* $\bar\ell_a$ holds one level, that factor is close to the fundamental soliton (Pöschl–Teller with $\nu\approx1$; exactly a soliton only if $\bar\ell_a$ is reflectionless, which the mean field does not guarantee). Several structures: one Hartree product for each structure apart from the others (each its own local problem); a single global product cannot place structures anywhere in the plane (the ridges of Section 7, (iii)3). "Beyond that": the mean field has more — the excited levels of each one-parameter problem give products that are the relaxation modes within a structure, and they are the basis to go beyond it (the product basis below). What it misses is the dependence between the coordinates, the part of $\ell$ that is not a sum.

**(6) Yes, it makes sense — in two different places, one exact and one practical.**

*(a) Across the coordinates of the frame: the exact factorisation, the right analogue of Hohenberg–Kohn–Sham for coordinates that are distinguishable.* HK–KS is built for identical particles in a common external potential that couples to the one-body density, with a universal interaction. Here the coordinates of the frame are distinguishable, and the record couples to the whole joint posterior: there is no universal functional, and the HK statement is trivial (one eigenfunction fixes the potential up to a constant — already in the text after Eq. 30, `qi2019`, `bairey2019`). What does carry over exactly is the chain rule of probability written for the amplitudes: $\psi_0(s_1,s_2)=\chi(s_1)\,\Phi(s_2|s_1)$, $\chi^2$ the marginal posterior of $s_1$, $\Phi^2$ the conditional. Multiplying $\mathcal L\psi_0=\lambda_0\psi_0$ by $\Phi$ and integrating over $s_2$ (using $\int\Phi\,\partial_1\Phi=0$):
$$\big(D\,p_1^2+\ell_{\rm eff}\big)\chi=\lambda_0\,\chi,\qquad \ell_{\rm eff}(s_1)=\int\ell\,\Phi^2\,ds_2-D\!\int(\partial_2\Phi)^2ds_2-D\!\int(\partial_1\Phi)^2ds_2 ,$$
**exact**: the marginal of one coordinate is the leading eigenfunction of a one-parameter problem whose record is the conditional mean of the record, minus $D/4$ the Fisher information of the conditional in the other coordinate (the cost of locating it), minus $D/4$ the Fisher information of how the conditional depends on this coordinate (the cost of their dependence — the "interaction"). This is the Kohn–Sham equation for a distinguishable coordinate, with its exact effective potential; in physics it is the exact factorisation (Hunter 1975; Abedi, Maitra, Gross 2010 — from memory, to verify). Hartree is the case $\Phi$ independent of $s_1$: the last term vanishes and the first is the average record. With $N$ coordinates the chain rule goes on, $p(s_1)p(s_2|s_1)p(s_3|s_1,s_2)\dots$ So the frames (the centres of the marginals) are exact in this scheme — what Hartree gets approximately. And the evidence splits, by Section 6 (e), as $\lambda_0=\langle\ell\rangle-\frac D4(I_1+I_2)$, where the Fisher informations of the joint exceed those of the marginals by the information carried by the dependence: the part Hartree drops.

The catch, as in DFT, is the functional: $\ell_{\rm eff}$ needs the conditional $\Phi$. Its approximations, tested below: Hartree ($\Phi$ independent of $s_1$); Born–Oppenheimer ($\Phi$ the leading eigenfunction at fixed $s_1$) — *worse than Hartree here*: it lets the conditional follow the curve of the structure exactly and then pays the full cost of that following, which the true posterior avoids by not following so tightly; it needs a true separation of scales, which a curved structure with one step does not give; and the product basis (configuration interaction), systematic but slow for a curved structure. So: **as a theory**, the exact factorisation is worth having (it is exact, it says what the mean field leaves out, and in Bayesian terms it is just the chain rule); **as an initial guess**, Hartree plus a small product basis is what works so far.

*(b) Across the structures: the Kohn–Sham loop with a common potential is already in the theory.* Your "set of Eqs. 35 with a common potential" is, I think, best placed here: the eigenfunctions of the different structures are orbitals of the same one-particle operator $\mathcal L$, and Eq. 36, $\ell=4D\sum\kappa_n\psi_n^2$, is a record made of a weighted density of its own orbitals. The closure with a weight for each structure, $\ell=\sum_ng_n\psi_n^2$, is then exactly a Kohn–Sham loop: orbitals → density → potential → orbitals, with occupations $g_n$. Checked: iterated from two Gaussian bumps with $g=(4,2.4)$, it converges to the record without reflection with $\kappa_n=g_n/4D$ (eigenvalues $1.0003$, $0.3600$, nothing else bound, $\int\ell=6.40000=4D\sum\kappa_n$), the places staying where they started ($\mp5.000$): the flat directions. So the common-potential mean field is exact here and its fixed points are the $N$-solitons — which answers, for one frame parameter, the open question of Section 7 (d): the self-consistent record with several structures is the $N$-soliton *if* each structure has its own weight $g_n$. Whether training gives these weights is still open.

### The numerical check

`theory_figures/check_mean_fields.py` → `check_mean_fields_results.txt`. Two frame parameters, $D=0.5$, grid $161^2$.

| | curved structure (own axes) | tilted ellipse (axes of the frame) |
|---|---|---|
| exact $\lambda_0$ | $0.80309$ | $1.14754$ |
| exact factorisation: eigenvalue of $Dp_1^2+\ell_{\rm eff}$; eigenfunction vs $\sqrt{\text{marginal}}$ | $0.80575$ ($0.3\%$, grid derivatives); overlap $1.000000$ | $1.14814$; $1.000000$ |
| Hartree (lower bound) | $0.76877$ | $1.10630$ |
| Born–Oppenheimer (lower bound) | $0.73185$ | $1.06028$ |
| product basis $K=1,2,3,5,8$ | $0.769$, $0.769$, $0.771$, $0.776$, $0.783$ | $1.106$, $1.136$, $1.140$, $1.142$, $1.145$ |
| $\langle\ell\rangle-\frac D4(I_1+I_2)$ | $0.80309$ (exact) | $1.14754$ (exact) |
| Fisher of the joint $(I_1,I_2)$ / of the marginals $(J_1,J_2)$ | $(1.228,2.257)$ / $(1.057,2.079)$: dependence $0.350$ | $(1.621,1.236)$ / $(1.414,1.080)$: dependence $0.363$ |
| Kohn–Sham loop for two structures (one parameter) | eigenvalues $1.000274$, $0.360036$ (target $1$, $0.36$); places $\mp5.000$; $\int\ell=6.40000$ | |

### Changes made (2026-12-03), and equation numbers

Main text: points 1–4 above; 23 pages; no errors, no overfull lines. SI: the end of *A potential found from the evidence* refers to Eqs. 35–36. **Numbers from Eq. 31 on, new**: $\ell=f(z(s))$ **31** (new); $\mathcal S_\zeta$ **32** (was 31); $d\mathcal L/da=[M,\mathcal L]$ **33** (new); KdV **34** (was 32); reflectionless **35** (was 33); trace **36** (was 34); Hartree **37** (was 35); $\chi$ **38** (was 36); its variance **39** (was 37); the NLS soliton no longer displayed (was 38).

### Proposals (awaiting decision)

1. In 3.6, *Several frame parameters*: one or two sentences on the exact factorisation — the marginal of one coordinate obeys Eq. 37 exactly with $\ell_{\rm eff}$ above, Hartree being the case of a conditional that does not depend on the coordinate — after verifying Hunter 1975 and Abedi–Maitra–Gross 2010.
2. In *A potential found from the evidence*: one sentence that the closure with a weight for each structure, $\ell=\sum g_n\psi_n^2$, is a self-consistent loop of the kind of Kohn and Sham, whose fixed points are the records of Eq. 35 with $\kappa_n=g_n/4D$ (checked).
3. Numerics later: a better conditional for curved structures (a soliton in $s_2$ centred on the curve, with a width chosen by the evidence rather than adiabatically), against Hartree and the product basis.

---

## 10. Frames and invariants moved into 3.6; the first step step by step; towards the numerics (2026-12-03)

### The requests (line numbers of the PDF of 11:39)

1. Move the frames-and-invariants paragraph (395–416, Eqs. 27–28) into 3.6 next to Eq. 33 (the Lax equation in the limit), with its discussion: in one frame parameter, what the transformations are and what they do; then, at the mean field (line 532), the isometries in several frame parameters (Eq. 27). A more coherent narrative.
2. The first step of the game (584): a detailed analysis, step by step — what we start with, what we integrate, what we get at the end, with the equations — and then think about optimising the numerics.

### Done in the text

1. **3.5** now goes from the wavefunction sentence (after Eq. 26) to the chaotic orbit, practice and training, and the two ways. The sentence in practice and training that pointed to "Eqs. 23 to 28" now reads "Eqs. 23 to 26, and what is built on them below".
2. **3.6, one frame parameter**: a new paragraph *Frames and invariants* before *The hierarchy*: the point map $s\to s_a$, $M=v(s)p$, $e^{aM}f(s)=f(s_a)$, the record carried; only the shift keeps the step; **Eq. 31** (the Lax equation for the exact operator, written for one frame parameter); a dilation changes the step; unitarity, invariants, frames, one invariant for each structure; "it holds for the exact operator, for samples of any size". *The hierarchy* then opens "In the limit of small samples Eq. 31 is an equation for $\mathcal L$" (**Eq. 32**) and goes on to KdV (**Eq. 33**). I put the exact Lax equation just *before* its limit rather than after it, so that the limit follows from it; tell me if you want it the other way.
3. **3.6, several frame parameters**: opens with the point map in $N$ parameters, **Eq. 36** ($M=v_k(\mathbf s)p_k$), the isometries of the step (shifts and rotations, $N$ and $N(N-1)/2$, no others), Eq. 31 holding for each with $D^{kl}p_kp_l$, dilations and shears moving the eigenvalues; then the rescaling of the step, the separable record, Hartree (**Eq. 37**).
4. **The first step of the game** is now an enumerated procedure of eight steps (below), plus the stream case. Its claims on the start in closed form and on overlapping structures are backed by a new SI paragraph, *The first step in closed form, as the start* (the numbers of section 8).

**Equation numbers now**: hf 26, the sample with a response 27, the law 28, $\ell=f(z(s))$ 29, $\mathcal S_\zeta$ 30, Lax (exact) 31, Lax in the limit 32, KdV 33, reflectionless 34, trace 35, point map 36, Hartree 37, $\chi$ 38, its variance 39. Main text 24 pages, SI 17; no errors, no overfull lines.

### The first step, step by step (as in the text, with what each step costs)

| step | what | equations | cost per record |
|---|---|---|---|
| 1. given | records $\mathbf z_t$; generators $Q^k$ (frame parameters, $e^{s_kQ^k}$); background density $q$; step $D^{kl}$ (of the stream, or chosen) | 18, 22 | — |
| 2. chosen | height $u$ → $f$, $\gamma$; scale $b$, $D=\gamma b^2$; number $N$ of eigenfunctions | 29, 30 | — |
| 3. potential | $\ell_t(\mathbf s)=f(z_t(\mathbf s))$ on a grid of $M$ frames | 29 | $M$ evaluations |
| 4. operator | $\mathcal S_t=e^{\ell_t/2}e^{D^{kl}p_kp_l}e^{\ell_t/2}$, applied, never formed: two multiplications and one diffusion (integral kernel, or a multiplication after a Fourier transform) | 23, 25, 30 | one application: $O(M\log M)$ |
| 5. integrated | leading eigenpairs of $\mathcal S_t$ — an eigenvalue problem, not an integral over $\bar{\mathbf z}$. Start in closed form: maxima of the record smoothed at $b$; Pöschl–Teller fit per structure (Eq. 34 for overlapping ones; Eq. 37 across parameters); $\cosh^{-\nu}$ (products) as guesses; one application per guess + projection on their span; LOBPCG to finish | 24, 34, 37 | fit: $O(N\cdot\text{window})$; Ritz: $N$ applications; LOBPCG: $\sim$30–40 iterations of $N$ applications |
| 6. out | invariants $\lambda_{t,n}$; frames $\mathbf s_{t,n}$ (centres of $\psi_{t,n}^2$ when apart; places of the fit when overlapping); posterior $\psi_{t,0}^2$ | 24, 34 | — |
| 7. reference frame | $\bar{\mathbf z}_t=\int d\mathbf s\,\psi_{t,0}^2\,e^{-s_kQ^k}\mathbf z_t$ (one for each structure) | 13 | $M$ carries of the record, or one per structure at its frame |
| 8. choice | $u$, $b$, $N$ by the largest $\sum_t\lambda_{t,0}$ (or per structure) — still to be shown | 24 | a scan: steps 3–6 per value |

Stream whose records change: step 5 becomes the pass forwards and backwards (Eq. 21 and its adjoint): $2T$ applications in all, no eigenvalue problem, the posterior given all the records $\pi_t\beta_t/p(\mathbf z_{1:T})$ and the evidence $\ln p(\mathbf z_{1:T})$; the guesses of step 5 start it.

What the first step hands to the second: for each record, its frames, its invariants, its record in the reference frame.

### Towards optimising the numerics (for discussion, nothing run yet)

1. **What precision is needed?** The second step needs the frames to a fraction of the width of a structure and the records in the reference frame; the invariants serve to choose $b$ and to label structures. If a few per cent on $\lambda$ and a fraction of a pixel on the frames suffice, the closed-form start plus one Ritz projection ($N$ applications of $\mathcal S_t$) is enough and LOBPCG can be dropped. This is the first thing to measure.
2. **Batching.** All records share the step: the diffusion is one multiplier in Fourier space, so all records (and all guesses) can be applied in one batched transform; on a GPU this is the whole cost.
3. **Local problems.** Structures apart from each other are separate problems up to an exponentially small coupling (Section 3.6): each can be solved in a window of a few widths around its maximum instead of the whole grid of frames. In two or three frame parameters (shifts and rotation of an image) this is where the gain is largest.
4. **Overlapping structures.** A joint fit of Eq. 34 (or of a sum of wells) gives their places without the bias of the mixed eigenfunctions (section 8: $\approx4$ px).
5. **The scan in $b$.** Warm starts from one $b$ to the next; and the fits of step 5 change smoothly with $b$ ($\nu$ depends on $b$ in closed form at fixed height and width), so the scan can be done on the fits first and refined only near the best $b$.
6. **The stream.** The forward–backward pass costs $2T$ applications and needs no eigenvalue problem; the closed-form start is useful there to initialise $\pi_1$ and to read the frames along the pass.

### Proposed next numerics (awaiting decision)

A benchmark of the first step on many records ($T\sim10^3$, one and two frame parameters, structures apart and overlapping, a background of known $\sigma$): (a) the full eigenvalue problem per record; (b) closed-form start + Ritz; (c) closed-form start alone; measuring the error of the frames against the truth, the error of the invariants, the records in the reference frame against the true template, and the time. Then the scan in $b$ with the evidence, to answer "still to be shown".

---

## 11. The first step made realistic: assumptions and their self-consistent closure (2026-12-03)

### The requests

1. As realistic as possible. We are given the $\mathbf z_t$ (e.g. images). $q$ can be fitted from the density of the values of the $\mathbf z_t$, since the solitons are localised and the bulk is the background. $D^{kl}$ is *not* given: it is a property of the records to be found. Assume $q$ and $D^{kl}$, get results, iterate, as in density functional theory; the closure is the evidence.
2. So $q$ and $D^{kl}$ go into "what is chosen", verified by the self-consistent iteration.
3. Steps 3–5 are all "what is integrated" and how it is computed: group them.
4. After 5, a self-consistent closure and how to move it: Pulay mixing as in DFT, simulated annealing as in Car–Parrinello, or anything better.

### Done in the text (first step of the game, now six steps)

1. *What is given*: the $\mathbf z_t$ and the $Q^k$ — nothing else.
2. *What is assumed, to be fixed by the loop*: $q$ (first guess: the histogram of all the values — the bulk is the background; for a Gaussian, median and spread); $D^{kl}$ (a property of the stream, unknown: a guess); the record in the reference frame (first: a point of height $u$, the first way, so $b^2=D/\gamma$ *follows* and is no longer a free choice); the number $N$ of structures.
3. *What is integrated* (old 3–5 grouped): the potential of each record (the point, Eq. 29; or a record in the reference frame, Eq. 22); the operator of each sample (Eq. 21; Eq. 23 if held), applied by FFT or the integral kernel; then the forward–backward pass for a stream (posteriors of frames and of pairs of consecutive frames, evidence), or the eigenpairs for a held record (closed-form start, Ritz, block iteration).
4. *What comes out*: frames (fit places for overlapping structures), invariants, posteriors, evidence, records in the reference frame.
5. *The closure*: the assumptions replaced by what maximises the self-consistent evidence, Eq. 16, at the posteriors just found, each in closed form — the reference record by the average of the records carried back; $q$ by the posterior-weighted density of the residual (Gaussian: mean square residual); $D^{kl}$ by the step whose second moment equals the posterior average of $(\mathbf s_{t+1}-\mathbf s_t)(\mathbf s_{t+1}-\mathbf s_t)$. This is EM (Dempster–Laird–Rubin), for a stream Baum–Welch; the evidence never decreases; partial steps are allowed (Neal–Hinton). It *is* the SCF loop of DFT, and the same accelerators apply: Pulay/Anderson mixing (DIIS), SQUAREM extrapolation, Car–Parrinello-like simultaneous update of eigenfunctions and assumptions (one application of the operator per turn), deterministic annealing (the log-likelihood over a temperature brought to 1 — "a learner that takes little and then more", the $\gamma$ of the first way). After the first turn the reference record is the structure, not a point: the scale $b$ is no longer needed.
6. *The choices the loop does not make*: for a held record $\lambda_0$ *falls* with $D$, so a held record cannot fix the step — only a stream where the frame moves does; records that do not follow each other have no step (independent frames, prior $p(\mathbf s)$) and the loop runs on the reference record and $q$ alone; $N$ is compared between loops by the evidence.

This answers the "still to be shown" of the previous version (choosing $b$ by the evidence of held records): it cannot be done that way, and it is not needed.

New references, verified (search, 2026-12-03): `baum1970` (Ann. Math. Stat. 41, 164), `neal1998` (Learning in Graphical Models, DOI 10.1007/978-94-011-5014-9_12; pages from memory), `pulay1980` (Chem. Phys. Lett. 73, 393, DOI), `walker2011` (SIAM J. Numer. Anal. 49, 1715), `varadhan2008` (Scand. J. Stat. 35, 335), `ueda1998` (Neural Networks 11, 271), `car1985` (PRL 55, 2471, DOI). `dempster1977` was already in. Main text 24 pages, SI 17 (new paragraph *The loop of the first step*); no errors.

### The numerical check

`theory_figures/check_closure_loop.py` → `check_closure_loop_results.txt`. A stream on a ring of 128, one Gaussian structure (height 1, width 2) whose place walks with $D^\ast=1$, white Gaussian background $\sigma^\ast=0.5$, $T=400$; nothing given. Start: $\sigma$ from the MAD of all values ($0.520$), $D=5$, the reference record a point of height $3\sigma$.

| loop | maps to $|\Delta\ln p|<10^{-6}$ | $D$ | $\sigma$ | template (height; rms error per pixel) | frames (rms) | evidence monotone |
|---|---|---|---|---|---|---|
| plain EM (Baum–Welch) | 113 | 1.0213 | 0.4974 | 0.952; 0.049 | 0.77 px | yes |
| SQUAREM | **42** | 1.0213 | 0.4974 | same | same | yes |
| Anderson / Pulay mixing (depth 5) | 69 | 1.0213 | 0.4974 | same | same | yes |
| deterministic annealing ($\tau=4\to1$) | 204 | 1.0212 | 0.4974 | same | same | yes |

Profile of $\ln p(\mathbf z_{1:T})$ in $D$ at the end: largest at $D=1$ among $0.25,\dots,3$ ($-37370.18$ at 1, $-37372.44$ at 1.25, $-37375.95$ at 0.75). Held record (height 2, width 2): $\lambda_0=1.890,1.743,1.559,1.313,0.976$ at $D=0.1,0.3,1,3,10$ — monotonically falling.

### What it says

1. The loop works from the data alone: $q$ from the histogram, a wrong $D$ (×5), a point for the structure; it ends at the truth within the statistical error ($D$ 2% high, $\sigma$ 0.5% low with 400 records).
2. SQUAREM is the best accelerator here (×2.7 fewer maps); Pulay/Anderson ×1.6. Annealing costs (×1.8 more) on a problem with one maximum; its use is for several structures and bad starts — not tested yet.
3. The held record cannot fix $D$: the stream is what does it.

### Proposed next numerics (awaiting decision)

1. Harder cases: several structures (overlapping, of different heights), two frame parameters (shifts of an image, then with rotation), a non-Gaussian background (fit $q$ by a histogram, the residual density in the closure) — and there test annealing against a bad start.
2. Car–Parrinello-like variant: one application of the operator per turn for the held-record eigenpairs, updated with the assumptions, against the full E-step.
3. Independent records (no stream): the loop on the reference record and $q$ only (the classic transformed component analysis of 3.7), started by the first way.

---

## 12. Numerics of the loop of the first step: harder cases (2026-12-03)

Run in the order proposed in section 11. Shared code `theory_figures/loop_lib.py` (forward–backward on a periodic grid of frames with the step by FFT, the closure of $D$, SQUAREM, plain EM with optional annealing). Everything starts from the data alone: $\sigma$ (or $q$) from the values of all the records, a wrong $D$, a point (or a random record) for the reference record.

### 1. Several structures, bad starts, annealing — `check_loop_hard.py` (1)

Ring of 128; the reference record holds three structures (heights 1 and 0.6 overlapping 4 apart, 0.8 thirty away; width 2); one frame walking with $D^\ast=1$ (rendered on the pixel grid: the empirical step of the rounded walk is 1.119); $\sigma^\ast=0.5$; $T=400$.

| start | loop | maps | $\ln p$ (vs loop from the truth) | $D$ | $\sigma$ | reference record (rms/pixel) | frames (rms) |
|---|---|---|---|---|---|---|---|
| point, $D=5$ | EM | 184 | $+36.56$ | 1.064 | 0.4974 | 0.057 | 0.92 px |
| | SQUAREM | 150 | same | same | | | |
| | annealing + EM | 249 | same | same | | | |
| random record, $D=5$ | EM | 102 | $+36.56$ | 1.064 | 0.4974 | 0.057 | 0.92 px |
| | SQUAREM | **39** | same | | | | |
| | annealing + EM | 404 | same | | | | |
| point, $D=0.05$ | EM | 166 | $+36.46$ | 1.141 | 0.4973 | 0.050 | 0.81 px |
| | SQUAREM | 84 | same | | | | |
| | annealing + EM | 306 | same | | | | |

Every start and every loop reaches the same maximum (the two values of $D$, 1.064 and 1.141, are the ends of a flat ridge of the evidence, differing by 0.1 in $\ln p$, both bracketing the empirical 1.119). The maximum is above the loop started at the truth by 36.5: the reference record is fitted to the noise of 400 records (an effect of learning it, of the size expected for 128 free values). **No start was bad enough to need annealing**: the walk and the many records make the evidence of this problem have one maximum. SQUAREM is again the fastest (×1.2 to ×2.6).

### 2. Two frame parameters — `check_loop_hard.py` (2)

Images of $32\times32$, the reference record a round and an elongated structure, the frame walking in the plane, $D^\ast=(1,1)$ (empirical of the rounded walk $(1.169,1.172)$), $\sigma^\ast=0.5$, $T=300$; start: point, $D=(4,4)$, $\sigma$ from the MAD.

| loop | maps | $D_x$, $D_y$ | $\sigma$ | reference record (rms; height) |
|---|---|---|---|---|
| EM | 58 | 1.261, 1.224 | 0.4985 | 0.038; 1.02 |
| SQUAREM | 51 | same | same | same |

The two components of the step are found separately; 8% and 4% above the empirical step (one standard error of $T=300$ is $\approx8\%$). The loop is no harder in two frame parameters than in one.

### 3. A background that is not Gaussian, $q$ from the histogram — `check_loop_q.py`

The same three structures, $D^\ast=1$; background Gaussian $\sigma=0.3$ plus 5% impulsive pixels uniform on $[-3,3]$ (hot and dead pixels).

| learner | turns | $D$ (empirical 1.045) | reference record (rms; heights, true 1.08, 0.74, 0.80) | frames (rms; lost) | $\ln p$ |
|---|---|---|---|---|---|
| (G) $q$ Gaussian ($\sigma\to0.482$) | 126 | 1.021 | 0.043; 1.05, 0.72, 0.81 | 0.70 px; 0% | $-35797.9$ |
| (H) $q$ from the histogram | 60 | 1.021 | **0.021**; 1.09, 0.73, 0.83 | **0.46 px**; 0% | $\mathbf{-21883.8}$ |

The learned $q$ puts 3.4% of its mass beyond $|r|>1$, as the true one does (3.4%). Fitting $q$ halves the error of the reference record and improves the frames by a third. And **the evidence chooses $q$ by a margin of $1.4\times10^4$** in $\ln p$: the loop can tell which background it is in, as Section 3.4 says it should ("the evidence, compared between classes, says which class the data are in"). In (H) the closure of the reference record and of $q$ used only the 5 most probable frames of each record (a sparse step, allowed by Neal–Hinton).

### 4. The invariants followed along the stream (Car–Parrinello-like) — `check_loop_misc.py` (3)

In the stream the loop itself needs no eigenvalue problem: its E-step is one pass forwards and backwards, $2T$ applications, already "one application per sample per turn". Eigenpairs are needed only to read the invariants of each record (held operator of the first way, $\gamma=0.1$, $D=1$). Applications of $\mathcal S_t$ (power steps) to reach $\lambda_0$ within $10^{-6}$ / an overlap of 0.9999:

| start | median | 90th percentile |
|---|---|---|
| flat vector | 190 / 160 | 500 / 500 |
| eigenvector of the record before, carried by the step | **62 / 40** | 356 / 339 |

Following the eigenfunction along the stream cuts the work by 3–4 times. The slow 10% are the records where the two strongest structures compete (a small gap $\lambda_0-\lambda_1$): there a block of two or three vectors (the Ritz step of section 8, LOBPCG) is needed, not a single vector.

### 5. Records that do not follow each other — `check_loop_misc.py` (4)

Frames independent and uniform, $T=400$; no step, the loop on the reference record and $\sigma$ alone.

| start | loop | maps | $\sigma$ | reference record (rms) | frames |
|---|---|---|---|---|---|
| point | EM | 514 | 0.4972 | 0.048 | 0.8% lost, rest 0.84 px |
| | SQUAREM | 303 | | | |
| random record | EM | 317 | | same | same |
| | SQUAREM | 189 | | | |

The reference record is learned as well as in the stream; the frames of single records are as precise when found (0.84 px) but 0.8% are lost — the record aligned on the wrong structure — which the memory of the stream prevents (0% lost there). The loop is slower without the stream (more maps), and the point start is slower than a random record here.

### What we got

1. **The loop works from the data alone in every case tried**: several overlapping structures, a very wrong step (×5 or ×1/20), a random start, two frame parameters, an impulsive background, records with no stream. Same maximum from every start; the evidence rises at every turn.
2. **SQUAREM is the accelerator to use** (×1.2–2.7 fewer maps than EM in every case; Pulay/Anderson ×1.6 in section 11). **Annealing was never needed**: no case had a second maximum that the loop fell into.
3. **Fitting $q$ matters, and the evidence knows it**: with an impulsive background the histogram $q$ halves the error of the reference record, and the evidence prefers it by $1.4\times10^4$.
4. **The stream matters for the frames**: its memory removes the lost frames of independent records and makes the loop faster.
5. **The invariants are cheap along a stream**: following the eigenfunction from one record to the next; blocks where structures compete.
6. Not yet tried: rotation as a frame parameter; a really bad case for annealing (several structures of nearly equal height with a weak record); real images.

### Proposals (awaiting decision)

1. An SI paragraph with sections 1–5 above (tables condensed), and in the text of the first step one sentence each on: the evidence choosing $q$; SQUAREM as the accelerator used; the memory of the stream against lost frames.
2. Next numerics: rotation (three frame parameters, an image of an object turning and moving); a hard case for annealing; then real images.

---

## 13. Text after section 12, and the next numerics: rotation, a hard case for annealing, a real image (2026-12-03)

### Text (decided 12:35)

1. **The posterior in the first step** (step 4, the record in the reference frame): instead of $p(\mathbf s\,|\,\cdot)$, now $\int d\mathbf s\,p(\mathbf s_t=\mathbf s\,|\,\mathbf z_{1:T})\,e^{-s_kQ^k}\mathbf z_t$, "the posterior is $\psi_{t,0}(\mathbf s)^2$ for a record that is held (Eq. 24), $\pi_t\beta_t/p(\mathbf z_{1:T})$ along a stream, and $e^{\ell_t(\mathbf s)}p(\mathbf s)/p(\mathbf z_t)$ for records that do not follow each other". On your suggestion of writing $\psi_0(\mathbf s)^2$: it is exactly right for a held record, but the loop runs mostly on streams and on independent records, where the posterior is the other two; so I wrote the general posterior and named $\psi_{t,0}^2$ as its held case.
2. **Three sentences in the first step**: same maximum from every start, SQUAREM the fastest, annealing never needed (step 5); the missing memory of independent records and the wrongly aligned records (step 6); the evidence choosing the density of the background, the fitted $q$ halving the error (step 6).
3. **SI**: new paragraph *The loop on harder cases* with all the numbers of section 12. Main text 24 pages, SI 18.

### Numerics

**1. Three frame parameters: two shifts and a rotation** — `check_loop_rotation.py`. $32\times32$, an asymmetric object of three blobs, turned (24 angles of $15^\circ$, linear interpolation) and shifted; $D^\ast=(1,1,0.5)$ (rounded walk $1.103,1.068,0.616$); $\sigma^\ast=0.4$; $T=200$; start: $\sigma$ from the MAD, $D=(3,3,2)$, a point.

| loop | maps | $D_x$, $D_y$, $D_\theta$ | $\sigma$ | reference record (rms; peak, true 1.00) |
|---|---|---|---|---|
| EM | 156 | 1.103, 1.103, 0.557 | 0.4001 | 0.032; 0.81 |
| SQUAREM | 222 | 1.095, 1.064, 0.610 | 0.4001 | 0.032; 0.82 |

The three components of the step are found (within 3% for the shifts and 10% for the angle of the rounded walk); the object is found up to the gauge (a turn of $180^\circ$ and a shift — the gauge of Section 3.4: the evidence does not see a common turn of the reference record and of all frames). Its peak comes out 0.81: turning by interpolation and turning back blurs it. **The evidence does not rise at every turn here, and SQUAREM is slower than EM**: the turn by interpolation is not exactly reversible, so the closure for the reference record (turned back by $-\theta$) is not the exact maximisation (that would need the adjoint of the interpolation); the loop is then no longer exactly the maximisation of Eq. 16 and the accelerator loses its footing. To fix in the next round: turn in Fourier space (exactly unitary on a periodic grid) or use the adjoint of the interpolation.

**2. A hard case: does annealing help?** — `check_loop_anneal.py`. Independent records (no memory), two *equal* structures 30 apart plus a weaker one, weak records ($\sigma^\ast=1.0$ and $1.4$, signal to noise of the strongest pixel 1.0 and 0.71), $T=300$, ten random starts.

| $\sigma^\ast$ | loop | starts within 1 of the best $\ln p$ | range of $\ln p$ | reference record (rms) | maps (median) |
|---|---|---|---|---|---|
| 1.0 | plain | 4/10 | $-55157.3\ldots-55146.0$ | 0.153–0.161 | 192 |
| | annealing | 5/10 | $-55147.1\ldots-55146.0$ | 0.154–0.160 | 330 |
| 1.4 | plain | 0/10 | $-67788.9\ldots-67768.6$ | 0.292–0.339 | 448 |
| | annealing | 1/10 | $-67789.1\ldots-67765.5$ | 0.281–0.327 | 864 |

Here, finally, the loop has several maxima: a spread of 11 and 20 in $\ln p$ from the random starts. Annealing narrows the spread at $\sigma^\ast=1$ (all starts within 1.1 of the best) and finds the best maximum at $1.4$, at twice the cost; but the maxima differ little in quality (the reference record to 0.15–0.16 in every case at $\sigma^\ast=1$). Two lessons: (a) the flat reference record is a fixed point of the loop *at every temperature* (a uniform posterior averages the records to a constant), so the annealing must give the record a small push at each temperature — without it, it stayed flat and ended 320 below the plain loop (first run, kept in the history of the script); (b) with weak records the best $\ln p$ is ~100 *above* the value at the true reference record: the record learned from weak records takes up noise, and the differences between maxima are of the same order. Annealing is worth having for weak records without a stream, with the push; in the other cases it only costs.

**3. A real image** — `check_loop_image.py`. Real content (a $48\times48$ patch of the photograph "camera" of scikit-image, scaled to $[0,1]$, content rms 0.150), periodic, moved by a simulated walk $D^\ast=(1.5,1.5)$ (rounded walk $1.656,1.425$), $T=200$. The content fills the record: the bulk of the values is *not* the background.

| $\sigma^\ast$ | start ($\sigma$; reference record) | maps (EM / SQUAREM) | $D$ | $\sigma$ | reference record rms (noise floor $\sigma/\sqrt T$) | $\ln p$ |
|---|---|---|---|---|---|---|
| 0.15 | any of four | 4–5 / 9 | 1.656, 1.425 | 0.1494 | **0.0105** (0.0106) | $221400.7$ |
| 0.6 | MAD of all values; point | 27 / 27 | 1.646, 1.665 | 0.5980 | 0.0496 (0.0424) | $-417722.6$ |
| | MAD of differences; point | 25 / 24 | 1.661, 1.718 | 0.5980 | 0.0492 | $-417736.6$ |
| | either; first record | 19 / 21 | 1.671, 1.731 | 0.5982 | 0.0543 | $-417852.4$ |

At the lower noise the loop is immediate (4–5 maps) and the reference record is at the noise floor: real images, full of structure, are *easy* to align. At four times the noise ($\sigma$ four times the content) it still converges in ~25 maps, $\sigma$ exact, the reference record 15–25% above the floor, $D_y$ 17–21% high; and the start matters: the first record as a start (natural, but noisy) ends on a worse maximum (130 lower in $\ln p$) than the point. The start for $\sigma$: with content filling the record the MAD of all values overestimates the noise (0.177 for 0.15); the MAD of the differences of neighbouring pixels (0.155) is the better rule; the loop corrects either.

### What we got (sections 12–13 together)

1. The loop works on every case tried, now including a rotation and a real image.
2. **Exactness of the closure matters**: with the rotation done by interpolation the evidence no longer rises at every turn and the accelerator suffers. Generators that are applied exactly (Fourier for shifts and turns) keep the loop an exact maximisation.
3. **Annealing earns its place only for weak records without a stream**, and only with a push out of the flat fixed point.
4. **Real images are easy at moderate noise** (the content aligns the records) and the first record is a poor start at high noise; the point of the first way is the better start.
5. The start for $q$ should depend on whether the content is localised (MAD of values) or fills the record (MAD of differences).

### Proposals (awaiting decision)

1. Fix the rotation: exact turns (in Fourier, by three shears) so that the loop is again an exact maximisation; rerun.
2. Text: in step 2 of the first step, the rule for the start of $q$ when the content fills the record (differences of neighbouring pixels); in step 5, that annealing needs a push out of the flat record, and is worth it for weak records without a stream; SI: these three results.
3. Next: a real video (if you can provide one, or a public sequence you prefer) instead of a simulated walk on a real image; and the second step (the new concept from pairs) on top of the first.

---

## 14. Structures that are not Gaussian as solitons; exact rotation; a real video (2026-12-03)

### The requests (13:12)

1. The structure need not be Gaussian. Eq. 35 (the trace identity, $\ell=4D\sum\kappa_n\psi_n^2$, with Eq. 34) gives the way: instead of fitting one fundamental soliton (or a Pöschl–Teller well, close to a Gaussian), let the $\kappa_n$ (and places) be fitting parameters of the record, retrieved by the self-consistent loop, with Hartree across frame parameters: any shape, not only a Gaussian.
2. OK for the three proposals of section 13; for the video: can we download a small dataset?

### Note on (1): what was Gaussian so far

Two different things were Gaussian: the *structures* used in the tests (Gaussian bumps), and the *closed-form guess* of the start (Pöschl–Teller, nearly Gaussian near its top). The loop itself never assumed a Gaussian structure: its record in the reference frame was free, one value for each pixel, and it learned the skewed, flat and double structures as well as any. What the solitons add is a **parametrisation** of that record: $2N+2$ numbers instead of one per pixel, with the property that the numbers fall apart into invariants ($\kappa_n$; $\beta^2\kappa_n^2$ are the eigenvalues of $\beta^2p^2+m-c_0$) and frames (the places $x_n$) — exactly the "two ways meet" of 3.6. One remark: a record without reflection is never negative ($\ell=4D\sum\kappa_n\psi_n^2\ge0$), so dips need the base $c_0$ (or a second family with the opposite sign).

### Done in the text (decided at 13:12)

1. Step 2 of the first step: "When the content fills the record, as in a photograph, the bulk of the values is the content and not the background; the differences between neighbouring values, in which the content largely cancels, give the first $q$ instead."
2. Step 5: "The annealing earns its place for weak records that do not follow each other, where the loop has several maxima; it needs a small push of the record in the reference frame at each temperature, since a flat record is a fixed point of the loop at every temperature, the posterior of a flat record being flat."

Main text 25 pages.

### Numerics

**1. The record in the reference frame as solitons, the $\kappa_n$ fitted by the loop** — `check_soliton_template.py`. Stream on a ring of 128, $D^\ast=1$ (rounded walk 1.095), $\sigma^\ast=0.5$, $T=400$ (noise floor of the record $\sigma/\sqrt T=0.025$). Three structures that are not Gaussian. Two loops: (F) the record free (128 values); ($S_N$) the record $m=c_0+2\beta^2\partial_x^2\ln\det(1+A)$, Eq. 34 with $\beta^2$ in the place of $D$, $2N+2$ numbers, fitted at each turn to the free closure (for a Gaussian background the evidence at the posteriors depends on $m$ only through $|m-\bar m|^2$). The class is chosen by $\ln p-\frac k2\ln(Tn)$ (the evidence with the count of fitted numbers, Schwarz).

| structure | loop | numbers | $\ln p-\frac k2\ln(Tn)$ | record rms error | frames rms | $\kappa_n$ | invariants $\beta^2\kappa_n^2$ |
|---|---|---|---|---|---|---|---|
| (a) skewed | free | 130 | $-37931$ | 0.048 | 0.91 px | | |
| | $S_1$ | 6 | $-37460$ | 0.043 | 0.99 | 0.283 | 0.504 |
| | $S_2$ | 8 | $-37390$ | 0.034 | 0.94 | 0.571, 0.303 | 0.678, 0.191 |
| | **$S_4$** (chosen) | 12 | $\mathbf{-37384}$ | **0.022** | 0.86 | 0.838, 0.575, 0.302, 0.073 | 0.76, 0.36, 0.10, 0.006 |
| (b) flat top | free | 130 | $-37920$ | 0.049 | 0.95 | | |
| | **$S_2$** (chosen) | 8 | $\mathbf{-37374}$ | **0.026** | 0.82 | 0.537, 0.367 | 0.652, 0.303 |
| (c) two peaks | free | 130 | $-37995$ | 0.046 | 0.83 | | |
| | **$S_2$** (chosen) | 8 | $\mathbf{-37423}$ | **0.030** | 0.81 | 0.643, 0.462 | 0.600, 0.309 |

(Full table, $N=1\ldots5$, in the results file.) The solitons recover the skewed, flat and double structures to the noise floor (0.022–0.030 against 0.025), **half the error of the free record** (0.046–0.049, which takes up noise in its 128 values), with 8–12 numbers instead of 128; the evidence with the count of numbers chooses $N$ (2 for the flat top and the two peaks, 4 for the skewed one), and further solitons come out with $\kappa_n\to0$ (they switch themselves off). The frames are as good or better. The step comes out 0.91–0.97 with the solitons, 1.0–1.1 with the free record (rounded walk 1.095). Two technical notes: the fit of Eq. 34 overflows when a place runs far (log-sum-exp handles most of it; warnings remain), and two solitons with the same $\kappa$ make $A$ singular (seen once at $N=4$ for the two peaks).

Not yet done: the same in two frame parameters with Hartree (each factor a set of solitons in its coordinate), and the record as a *sum* of products for structures that are not separable.

**2. Exact turns** — `check_loop_rotation.py fourier`. The turn done by three shears in Fourier space (Unser, Thévenaz, Yaroslavsky 1995 — from memory, to verify), on an odd size ($33\times33$; an even size breaks the exactness at the Nyquist frequency and puts the centre of the quarter turns between pixels). Turn and turn back: error $4\times10^{-16}$, norm kept to $10^{-12}$.

| turns | loop | maps | $D_x$, $D_y$, $D_\theta$ (rounded walk) | record (rms; peak) | evidence |
|---|---|---|---|---|---|
| interpolated (32×32) | EM | 156 | 1.103, 1.103, 0.557 (1.103, 1.068, 0.616) | 0.032; 0.81 | falls by 0.07–0.23 at turns 19–26 |
| exact (33×33) | EM | **30** | 1.010, 1.312, 0.607 (0.992, 1.138, 0.505) | 0.039; **1.06** | **monotone** (largest fall $4\times10^{-5}$, rounding) |
| | SQUAREM | 39 | 0.990, 1.272, 0.596 | 0.039; 1.07 | |

With exact turns the loop is again an exact maximisation: monotone, five times faster, and the object is no longer blurred (peak 1.06 instead of 0.81). The step of the turn and of one shift come out 15–20% high against the rounded walk (200 records).

**3. A real video.** Downloads from GitHub work here (raw.githubusercontent.com), so the test videos of imageio (github.com/imageio/imageio-binaries) are available: `realshort.mp4` (36 frames, 240×320, a hand-held camera looking at a plant by a window — the frame moves because the hand does), `cockatoo.mp4` (280 frames, 720×1280, a bird moving close to the camera: not a rigid motion), `newtonscradle.gif` (36 frames, still camera, moving balls). Copied to `theory_figures/data/`. `realshort.mp4` is the case of the first step: a still scene seen by a walking frame.

`check_loop_video.py`: the scene larger than a record (the record the window of the scene at its frame, not a periodic roll), two shifts $|s|\le32$, a mean step $v$ (the hand drifts) and $D$, $\sigma$ from the differences (0.0082: compressed video is smooth). Reference: frame-to-frame phase correlation, accumulated (path of 28 by 15 px; mean step 0.80, −0.34 px; half its variance 0.31, 0.29 px²).

| start | annealing | turns | $\sigma$ | $v$ (px) | $D$ (px²) | path (px) | vs phase correlation (rms) | $\ln p$ |
|---|---|---|---|---|---|---|---|---|
| first record, zeros around | none | 4 | 0.112 | 0, 0 | 0.05, 0.05 | 0, 0 | 16.5 px | 997407 |
| first record, edges extended | none | 6 | 0.0861 | −0.60, 0.14 | 0.29, 0.49 | 21, 12 | 5.1 px | 1333618 |
| | 100→1.5 | 29 | 0.0860 | −0.60, 0.17 | 0.26, 0.41 | 21, 12 | 4.4 px | 1334558 |

(i) The start matters on real data: a scene padded with zeros makes every shifted window pay for the zeros, and the loop locks all records at the frame of the first (a stuck maximum, 337 000 below). Extending the edges removes it. (ii) Annealing helps a little (+940 in $\ln p$, closer to the phase correlation). (iii) The path of the camera is followed (21 by 12 px against 28 by 15 px; the mean step $-0.60, 0.17$ against $-0.80, 0.34$ up to the common sign), but **$\sigma$ comes out 0.086, ten times the noise of the pixels**, and the learned scene is smeared in circles: the hand **turns** the camera, which two shifts cannot follow. The evidence says the model is missing a frame parameter.

`check_loop_video_rot.py`: the same, with the frame $(s_y,s_x,\theta)$, each record turned back by $-\theta$ (17 angles from $-12^\circ$ to $+12^\circ$, interpolation with the mask of the pixels that stay inside), a mean step and $D$ for each of the three, annealing 100→1.5 then the plain loop.

| model | turns | $\sigma$ | $\ln p$ | step $v$ | $D$ | turn of the camera | learned scene |
|---|---|---|---|---|---|---|---|
| two shifts | 29 | 0.0860 | 1 334 558 | (−0.60, 0.17) px | (0.26, 0.41) px² | — | smeared in circles |
| two shifts + turn | 25 | **0.0374** | **2 278 276** | (−0.46, 0.11) px, **0.47°** | (0.38, 0.54) px², 0.24 deg² | **−4.5° to +12.0°** | **sharp** (plant, pot, window) |

Adding the turn **raises the evidence by $9.4\times10^5$** and more than halves $\sigma$: the evidence says, without being told, that the hand turns the camera, by about half a degree per frame, 16.5° over the clip. The learned scene is sharp (`check_loop_video_rot_scene.png`, against `check_loop_video_scene.png` for shifts alone). The comparison with phase correlation is now worse (9.2 px rms), because phase correlation follows shifts only and is no longer the better reference. Remaining: the turn reaches the edge of the grid of angles (+12°), so the range should be widened; $\sigma=0.037$ is still four times the pixel noise (sub-pixel shifts, changes of exposure, the scene not flat: parallax), and the turn is done by interpolation (not exactly reversible: the evidence happened to rise at every turn here, but it is not guaranteed).

### What we got

1. **The solitons are the right parametrisation of the record in the reference frame**: any shape (skewed, flat, double), half the error of the free record, 8–12 numbers, $N$ chosen by the evidence, and the numbers are invariants and frames.
2. **Exact generators keep the loop exact**: with Fourier turns, monotone and five times faster.
3. **On a real video the loop works and the evidence chooses the model**: shifts alone leave a smeared scene and a large $\sigma$; adding the turn sharpens the scene, halves $\sigma$ and raises $\ln p$ by $9.4\times10^5$. This is the game in its first step on real data: the known concepts (shifts, turn) undone, the scene learned, the step of the hand learned, and the evidence telling which concepts are needed.
4. Pitfalls on real data: the start of the scene (zeros lock the loop; extended edges do not), the range of the frame parameters, and the start of $\sigma$ (the differences, not all values).

### Proposals (awaiting decision)

1. Text: in step 5 of the first step, the record in the reference frame may be written as Eq. 34 with the $\kappa_n$ and places fitted at each turn (with Eq. 37 across frame parameters), $N$ chosen by the evidence: any shape, with its invariants and frames as the fitted numbers; one sentence, with the numbers in the SI.
2. SI: the new paragraph *Turns, annealing, and real images* (drafted, below the soliton result) — added now as part of the decided proposals of section 13.
3. Numerics next: (a) solitons with Hartree in two frame parameters (the scene of the video as a sum of products?); (b) the video with a wider range of turns, exact turns on a padded scene, sub-pixel frames; (c) the second step of the game on top of the first (a response to learn from pairs) — on the video we would need a response: e.g. a second, processed copy of each frame (blurred, or another channel) as $\mathbf F_t$, the new concept being the operator that maps one to the other.

---

## 15. One maximisation or two steps; solitons with Hartree; the wider video; the second step on real content (2026-12-03)

### The question (13:45)

Should removing $Q$ and learning $K$ (the new concept $R^k$) be done in one single step, iteratively? The evidence is multidimensional, and the second posterior comes after the first: we maximise two objects that are not independent. For now, for understanding, separate steps (remove the known concept, then learn the new one); later, unite.

### Notes

**(a) In the paper there is already one function.** Eq. 15 is one evidence and Eq. 16 one self-consistent evidence $\mathcal F[\theta,q]$, with $\theta=(\bar p,R^k)$ and $q$ the posterior of each sample over its frame and its record in the reference frame. "The first step is its maximisation in $\bar p$, on the records, and the second its maximisation in the $R^k$, on the pairs" (Section 3.4). Two steps done *in turn and repeated* are a block-coordinate ascent of that one function — the same thing as the loop of section 11 with the blocks $\{\bar p,q,D\}$ and $\{R^k,p_\eta\}$ — and never lower it. What is *not* the maximum is the first step done to its end and then **frozen**: the posterior of each frame is then that given the record alone, $p(\mathbf s\,|\,\mathbf z_t)$, whereas at the maximum it is that given the record **and** the response, $p(\mathbf s\,|\,\mathbf z_t,\mathbf F_t)$. The response carries information on the frame (it is moved by the same frame through $R$), and the two steps are coupled through this posterior — your point exactly. And since the frames enter the second step as uncertain regressors, freezing their posterior from the first step biases what the second learns (as in regression with errors in the variables).

**(b) But one maximisation from scratch has its own trap**, found below: when the response is stronger than the record, a joint loop started from nothing can let the *new* concept define the frame — the frame comes out as $R$ wants it, the known concept is then read wrongly, and the loop stops on a lower maximum. The first step done first is what puts the joint maximisation in the right basin: the known concept fixes the frame, then the new concept is learned on it, then everything is refined together.

**(c) So, in short: I agree with the plan, and I would write it as**: (1) the first step to its end (known concepts undone, frames, scene, $q$, $D$); (2) the second step on its posteriors (a first $R^k$); (3) the joint loop, all blocks in turn with the posterior given records *and* responses, started from (1)–(2). (1)–(2) are the understanding and the start; (3) is the maximisation of Eq. 16. Numerically (below), (3) halves the error of the record, divides that of the response's structure by four and that of the frames by five, removes the bias of $D$, and raises $\ln p$ by 960; started from nothing it can fail.

### Numerics

**1. One maximisation or two steps** — `check_joint_vs_steps.py`. Ring of 127 (odd, exact Fourier shifts), the frame walking with $D^\ast=1$ (rounded walk 1.105), $T=300$. Known concept the shift; new concept a shift at another rate, $R=a\,p$, $a^\ast=-2$. Record weak ($\sigma_z=1.5$, one bump), response strong ($\sigma_F=0.5$, two bumps).

| loop | turns | $a$ | $D$ | error of $m$ | error of $r$ | frames rms | $\ln p(\mathbf z,\mathbf F)$ |
|---|---|---|---|---|---|---|---|
| (S) two steps (first frozen) | 120 | −2.035 | 1.394 | 0.221 | 0.133 | 1.92 px | −98573.0 |
| (J) joint, from the end of (S) | 62 | **−2.005** | **1.081** | **0.104** | **0.034** | **0.41 px** | **−97610.8** |
| (J) joint, from scratch | 83 | +1.000 | 4.406 | 0.225 | 0.307 | lost 97% | −97912.4 |

The joint loop started from scratch (also with a searched over its whole range for the first 15 turns) stops at $a=+1$ with $D=4.4\approx4D$: the frame has become the frame of the response ($s'=a^\ast s$, so $D'=4D$), the weak record is read in that frame and pays little. The evidence knows it is wrong ($-97912$ against $-97611$), but the loop does not get out.

**2. Solitons with Hartree, two frame parameters** — `check_hartree_solitons.py`. $\mathcal L=D(p_u^2+p_v^2)+\ell$, $D=0.5$. Each averaged record of Eq. 37 written as Eq. 34 at the same $D$ (the $\kappa_n$ from the eigenvalues above the base, the places from the centres, then fitted), each factor its leading eigenfunction in closed form (Kay–Moses).

| structure | exact | Hartree, numerical factors | Pöschl–Teller factors | soliton factors (N) |
|---|---|---|---|---|
| flat top × skewed | 1.44495 | 1.44475 (0.9999) | 1.34536 (0.951) | 1.28678 (1), 1.41158 (2), 1.43913 (3), **1.44376 (4; overlap 0.9999)** |
| curved | 0.80480 | 0.77042 (0.990) | 0.51397 (0.888) | 0.73645 (1), **0.76972 (2; 0.990)** |

With enough solitons the closed form reaches the mean field with numerical factors; the gap that remains for the curved structure is the mean field's own (section 9). A single well (one level) is far off for structures that are not Gaussian. One failure to guard against: at $N=6$ the fit for the curved structure produced a spurious very narrow soliton ($\kappa=16$), and taking "the largest $\kappa$" as the ground state then fails — the ground state should be taken as the leading eigenfunction of the fitted record, not by the largest $\kappa$ (the two coincide only for a proper fit).

**3. The video with a wider range of turns** — `check_loop_video_rot.py 21` (29 angles, $-21^\circ$ to $+21^\circ$).

| model | turns | $\sigma$ | $\ln p$ | turn per frame | turn over the clip |
|---|---|---|---|---|---|
| two shifts | 29 | 0.0860 | 1 334 558 | — | — |
| + turn, $\pm12^\circ$ | 25 | 0.0374 | 2 278 276 | 0.47° | −4.5° to +12.0° (at the edge) |
| + turn, $\pm21^\circ$ | 9 | **0.0351** | **2 294 972** | 0.56° | **0.0° to 19.5°** (inside the range) |

With room for it, the turn comes out as a steady drift of about half a degree per frame, 19.5° over the clip, and the evidence rises again by $1.7\times10^4$. Scene: `check_loop_video_rot21_scene.png` (sharp). $\sigma$ is still four times the pixel noise (sub-pixel shifts, exposure, parallax).

**4. The second step on real content** — `check_second_step_image.py`. Two $33\times33$ patches of the photograph *camera* (rms 0.345 and 0.377), motion and response simulated: record $z_t$ = patch A carried by $\mathbf s_t$, weak ($\sigma_z=1.2$, 3.5 times the content); response $F_t$ = patch B carried by $M\mathbf s_t$, strong ($\sigma_F=0.15$); the new concept $R^k=M_{kl}p_l$, $M=a$ times a turn by $\varphi$, $a^\ast=2$, $\varphi^\ast=90^\circ$ (the response moves twice as fast and at right angles); $D^\ast=1.5$ (rounded walk 1.755); $T=200$; nothing given.

| loop | turns | $a$, $\varphi$ | $D$ | $\sigma_F$ | error of patch A | error of patch B | frames | $\ln p(\mathbf z,\mathbf F)$ |
|---|---|---|---|---|---|---|---|---|
| (S) two steps | 41 | 2.000, 90.0° | 1.975 | 0.204 | 0.108 | 0.059 | all exact | −271 376 |
| (J) joint, from the end of (S) | 5 | 2.000, 90.0° | **1.755** | **0.150** | **0.083** | **0.011** | all exact | **−244 275** |
| (J) joint, from scratch | 20 | 1.000, 0.0° | 7.02 | 0.150 | 0.337 | 0.418 | 97% lost | −253 040 |

The same three findings as on the ring: the two steps find the new concept exactly; the joint loop started from them sharpens everything in five turns (patch B five times better, $\sigma_F$ and $D$ exact, $\ln p$ up by $2.7\times10^4$); the joint loop from scratch lets the strong response define the frame ($D\approx4D^\ast$, the frame being $M\mathbf s$, twice as long) and stops on a maximum $8.8\times10^3$ lower. A first run with $a^\ast=1.5$ failed for another reason worth recording: on a periodic grid of frames the new concept must respect the period ($\mathbf s$ and $\mathbf s+n$ must give the same response); with $a=1.5$ it does not, the walk wandered beyond the grid, and $a$ was not found (`check_second_step_image_first_run_a1.5.txt`). With a non-periodic scene (as for the video) the condition disappears.

### What we got

1. **Your plan is right, and the numerics say why the order matters**: the first step fixes the frame by the known concept; the second learns the new concept on it; then one joint maximisation of Eq. 16, started there, refines everything (in five turns on the real content). The joint loop started from nothing lets the stronger of record and response define the frame, and stops on a lower maximum.
2. **Solitons with Hartree** give the leading eigenfunction of non-Gaussian structures in two frame parameters in closed form, to the accuracy of the mean field.
3. **The real video** with a wide enough range of turns: the hand turns the camera by 0.56° per frame, 19.5° over the clip; the scene is sharp.
4. **Ready for figures**: the video (frames, the scene with shifts only and with the turn, the path of the camera and its turn, the evidence of the two models), the joint versus two steps, and the solitons.

### Proposals (awaiting decision)

1. **Text, when we unite the steps**: in *The new concept*, that the two steps are turns of one maximisation of Eq. 16 and that done in order — the first to its end, the second on its posteriors, then all together — they reach the maximum, while the joint loop from nothing can let the response define the frame (SI: sections 15.1 and 15.4).
2. **Figures for the main text** (next, as you said): (a) the video: a few frames, the scene learned with shifts only and with the turn, the turn and path of the camera along the clip, the evidence of the two models; (b) two steps against one maximisation (errors and evidence); (c) the record as solitons (shape and the $\kappa_n$).
3. Numerics still open: sub-pixel frames and exposure for the video; the second step on the video itself (a response would be needed: e.g. the colour channels, or the same scene from a second, processed copy).

---

## 16. Section 3 re-read and reworked; the hierarchy in several frame parameters; the figures (2026-12-03, 14:38–)

### Requests

(14:38) Re-read Section 3 and this note; do the plan at the end of section 15 (the text uniting the steps, the figures for the main text); say where Section 3 can improve; then pause the numerics and resume the reading. (14:45) All eight improvements agreed; point 7 is very important: is there a hierarchy in several frame parameters or not — with one, more frames are possible in a structure, and we need to know what it implies.

### Point 7: is there a hierarchy beyond one frame parameter? (read 2026-12-03; sources at the end)

**(a) Two frame parameters, a record that is held, all eigenvalues kept: no, except for a sum.** Taimanov (arXiv:2207.04707): "Manakov came to these systems because he did not succeed to construct nontrivial L, A-pairs for two-dimensional systems"; a nontrivial construction "appeared to be possible only if the potential of L is a sum of one-dimensional potentials which depend on x and y". That is exactly our separable record (section 7, (iii)2): the hierarchy of KdV in each coordinate, and nothing else, keeps *all* the invariants.

**(b) Two frame parameters, one level kept: yes — the hierarchy of Novikov and Veselov.** Manakov's triple, $\dot{\mathcal L}=[M,\mathcal L]+B(\mathcal L-E)$ with $B$ a function, keeps the solutions of $\mathcal L\psi=E\psi$ at one chosen $E$ and moves the rest of the spectrum ("not preserved except its zero level"). Its flows are the Novikov–Veselov hierarchy ("isospectral flows for the two-dimensional Schrödinger operator at fixed energy $E$"; $M$ of third order for the first; solitons and lumps exist; it reduces to KdV for a record of one coordinate). **What it implies for us**: the evidence is *one* level, $\lambda_0$. At $E=\lambda_0$ these flows change the record with the evidence kept: in two frame parameters the evidence still has flat directions beyond the isometries — more frames, as you expected — but each flow keeps one invariant, that of one structure, and moves the invariants of the others. So "one invariant and one frame for each structure, exactly" (one frame parameter, reflectionless) becomes, in two: "frames at a given evidence", one level at a time. Caveats: the flows can form singularities (Taimanov), so "as long as the record stays regular"; and which level is kept is a choice ($E$), so a structure other than the leading one has its own hierarchy at its own level. Not checked numerically by us.

**(c) Three frame parameters: nothing known to us.** No source found for flows of this kind; stated as such in the text.

**(d) Records that change: yes, and it is the hierarchy of Kadomtsev–Petviashvili (KP-II).** The equation of the stream in the limit of small samples, $\partial_\tau\pi=D\pi''+\ell(s,\tau)\pi$, *is* the linear problem of KP-II: its Lax operator is the heat operator with a potential, $-\partial_{x_2}+\partial_{x_1}^2-u$ (Boiti, Pempinelli, Pogrebkov), with the sample as the second coordinate. So the frame and the sample together carry a hierarchy even with one frame parameter. Its soliton records, derived and checked here: with $f=\sum a_ne^{\kappa_ns+D\kappa_n^2\tau}$ (any positive solution of the free equation), $\ell=2D\,\partial_s^2\ln f$, **$\beta=1/f$ is exactly the backward amplitude** (two lines of algebra, in the SI), $\pi=(g'f-gf')/f$ the forward one. Two terms: one structure moving at $-D(\kappa_1+\kappa_2)$ with height $D(\kappa_1-\kappa_2)^2/2$ — the moving record of section 5. Three terms: two structures that **merge into one** (a resonance): something no held record does. `check_kp_stream.py`: residuals $10^{-13}$; heights 0.356 and 0.172 before, 0.986 after, against 0.350, 0.171, 1.011 from $D(\Delta\kappa)^2/2$.

**In short**: one frame parameter, held: KdV, all invariants kept, one frame per structure. One frame parameter, changing: KP-II, structures move and merge. Two frame parameters, held: all invariants only for sums; otherwise Novikov–Veselov, the evidence kept and the other invariants moving. Three: unknown.

### Done in the text

1. **One maximisation** (new paragraph after *The new concept*): the two steps as turns of Eq. 16, not independent; the order; the trap of the loop from nothing; numbers in the SI (*Two steps, or one maximisation*).
2. **The eight improvements**: (1) the loop's $\bar p$ is all on one record, the context of Eq. 11 entering through the footprints (Eq. of 3.8), said in step 3; (2) one frame for a record, places of structures as frames in a second sense (in *Solitons* and in step 4); (3) 3.6 split: **3.6 The first way: the record as the potential** (theory) and **3.7 The game, step by step** (first step, new concept, one maximisation, on data); (4) "without reflection" defined; (5) the closures displayed, **Eq. 42**, and tied to Eq. 26; (6) stale sentences in 3.4 and 3.5 updated; (7) the hierarchy in several frame parameters rewritten with (a)–(c), new **Eq. 37** (the triple); new paragraph *Records that change*, **Eq. 39**; (8) *Following the frame* and *The record with its background* now close the theory subsection.
3. **Figures** (script `theory_figures/make_fig_first_step.py`): Fig. *solitons* (three structures, free against solitons), Fig. *video* (three records, the scene with shifts and with shifts and a turn, the turn and the path found), Fig. *one maximisation* (the two patches, two steps, joint from the two steps, joint from nothing). Paragraph *On data* in 3.7.
4. New references: manakov1976, veselov1984 (as cited by Taimanov; not read), taimanov2022, croke2013, boiti2011 (arXiv; read in part through the fetch tool; journal references not checked).

Main text 28 pages (three figures), SI 20. **Equation numbers after 36**: triple 37, Hartree 38, records that change 39, $\chi$ 40, its variance 41, closures 42, then the earlier-notation equations.

### Still open

- The old subsections 3.8 (practice, training) and 3.9 (numerics) are in the earlier notation and describe only the first tests.
- Check (b) numerically (a Novikov–Veselov flow at $E=\lambda_0$ keeps $\lambda_0$ and moves $\lambda_1$).
- Reading resumes next: zygouras2024, zdeborova2016, parisi1990, mezardparisi1991, zakai1969, kac1949; and now also Manakov 1976, Veselov–Novikov 1984, and a review of KP-II line solitons.

### Addendum (2026-12-03, 15:00): the old subsections removed; several records in the reference frame

**Removed** from the main text: the old 3.8 (*Practice, training, and the answer to a new record*) and 3.9 (*Numerics*), with the note announcing them. Kept in `archive/removed_sections_3.8-3.9_2026-12-03.tex` for the rewrite. The SI paragraphs that derived their equations now refer to "the equation of practice (training, the footprints), in the earlier version of the main text". Main text 26 pages.

**Do we need several $\bar{\mathbf z}$ in a frame, and where do the expressions change?** Three different things can be meant:
1. *Several structures carried together* (the three bumps, the plant and the window): one record in the reference frame. Nothing to change.
2. *The record in the reference frame differs from sample to sample* — the context of Eq. 11 varies (another object, another amplitude). This is needed as soon as the records are not all of one scene; the video did not need it. Two expressions change and only two: the potential (Eq. 22: a sum or an integral over the records of $\bar p$ inside the logarithm) and the first closure of Eq. 42 (one average for each kind, weighted by the posterior of the kind; or the closure of the footprints for $\bar{\mathbf z}=\bar w\tilde{\mathbf x}$). New paragraph *Several records in the reference frame* and **Eq. 43** in 3.7. The operator, the pass, the closures of $q$ and $D$, the invariants and the hierarchy stand, since $\ell$ is still a function of the frame. With a response, the same sum goes over both factors of Eq. 27.
3. *Several structures each with a frame of its own* (two objects moving independently): not a change of $\bar p$ but of the frame — the frame parameters of all of them together, the record a sum of carried records. This is the case of several frame parameters (Hartree across the objects when they are apart). Not written in the text yet.

Open for the rewrite of the old 3.8: along a stream the kind can itself persist or change (a second hidden variable with its own step), and the number of kinds is chosen by the evidence.

---

## 17. Beyond the product of Hartree: one packet, and a sum of packets — and the changes from the reading keyed in (2026-12-03, 19:07–)

### The request

"Pls key in the changes in the manuscript. I am particularly interested in: (i) in Mézard–Parisi it is a sum of packets on the places the background favours by chance, with weights set by their evidences; a single Hartree product is then the wrong mean field; (ii) their Hartree becomes exact for many transverse components, which corresponds to many frame parameters, the regime where a grid of frames is impossible. These two we can comment more and look in detail. I am understanding that our Hartree is not the best approximation and there is a better one, let us explore."

### 17.1 Three different things are called Hartree here

1. **Ours (Eq. 38).** For the record in hand, the leading eigenfunction as a product over the *coordinates of one frame*, $\Psi=\prod_a\psi_a(s_a)$. Each factor sees the record averaged over the others.
2. **Mézard–Parisi's.** They average over the medium with replicas: $n$ copies of the path, which then attract each other through the correlation of the medium, $-\frac\beta2\sum_{ab}N f\big((\omega_a-\omega_b)^2/N\big)$. Their variational method takes a *Gaussian for the paths*, a quadratic trial action with an $n\times n$ matrix between the replicas, whose "self-energy" is fixed by $\langle(\omega_a-\omega_b)^2\rangle$ self-consistently. It is "Hartree" in the sense of field theory. It is exact for $N\to\infty$ because the interaction is a function of a *sum of $N$ terms*, which does not fluctuate.
3. **What their solution says for one given medium** (Mézard's lectures, read on 2026-12-03): the law of the position is $P(\omega)=\sum_\alpha W_\alpha\,\mathcal N(\omega-\omega_\alpha;q)$, $W_\alpha\propto e^{-\beta f_\alpha}$ — a Gaussian packet inside each valley, a weighted sum across the valleys. The matrix between replicas is only the bookkeeping of this sum when the medium is averaged out.

We do not average over the records: we have them. So the replica matrix is not needed, and the translation of their result to a record in hand is direct: **inside a structure a Gaussian packet; across the structures a sum, each packet weighted by its evidence.** That is the better mean field. It has two parts, and each answers one of your two points.

### 17.2 One packet (your point ii)

**Derivation.** Take $\Psi^2=\mathcal N(\mathbf m,C)$. Since $\partial_k\Psi=-\frac12(C^{-1})_{kl}(s-m)_l\Psi$, $\int\partial_k\Psi\,\partial_l\Psi=\frac14(C^{-1})_{kl}$, and
$$\lambda_G(\mathbf m,C)=\langle\Psi|\mathcal L|\Psi\rangle=\langle\ell\rangle_{\mathcal N(\mathbf m,C)}-\tfrac14D^{kl}(C^{-1})_{kl}\ \le\ \lambda_0 .$$
It is Section 6 (e), $\lambda_0=\langle\ell\rangle-\frac D4I_F$, with the Fisher information of a Gaussian, $C^{-1}$. For a Gaussian average, $\partial_{\mathbf m}\langle\ell\rangle=\langle\partial\ell\rangle$ and $\partial_C\langle\ell\rangle=\frac12\langle\partial\partial\ell\rangle$ (the identities of Bonnet and Price), so the maximum is at
$$\langle\partial_k\ell\rangle=0,\qquad C^{-1}D\,C^{-1}=-2\,\langle\partial\partial\ell\rangle :$$
the centre where the smoothed record is largest, the width from the curvature of the record *averaged over the packet*. Parabola of curvature $-k$: $C=\sqrt{D/2k}$, $\lambda_G=\ell_{\max}-\sqrt{kD/2}$, both exact (this is the $\sqrt{D/2\kappa}$ of Section 4).

**It is the filter of Kalman.** Along a stream, a Gaussian $\pi_t=\mathcal N(\mathbf m,P)$ gains $2D$ of covariance at the step ($e^{Dpp}$ is a convolution with a Gaussian) and $-\langle\partial\partial\ell\rangle$ of inverse covariance at the record ($e^{\ell}$ with $\ell$ replaced by its best parabola over the packet), the centre moving by $P\langle\partial\ell\rangle$. For a held record and small samples $P$ settles at $\sqrt{2D/k}=2C$: the filter is twice as wide as the packet, as it must be, the posterior given all the records being the product of the forward and the backward factors (Eq. 24). So the Gaussian packet is not new numerics: it is the Kalman filter and its smoother, with the record linearised over the packet.

**What it costs.** $N$ numbers for the centre and $N(N+1)/2$ for the covariance; averages of $\ell$ over a Gaussian (a few tens of frames drawn from the packet, or $2N+1$ chosen ones). No grid: a grid of $G$ values for each of $N$ frame parameters is $G^N$.

**Checked** (`check_packets.py`, part A; two frame parameters, $D=0.5$):

| | exact | product, axes of the frame | Gaussian packet | product, axes of the packet |
|---|---|---|---|---|
| parabola in axes turned by 0.6 rad | 1.33246 | 1.28214 (−3.8%) | 1.33246 (exact) | 1.33252 (exact, turned grid) |
| ellipse turned by 0.6 rad | 1.14754 | 1.10630 (−3.6%) | 1.14274 (−0.42%) | 1.14688 (−0.06%) |
| curved structure | 0.80309 | 0.76877 (−4.3%) | 0.75599 (−5.9%) | 0.76877 (−4.3%) |

Covariance of the posterior of the ellipse: exact $(0.714,-0.279,0.931)$, packet $(0.691,-0.282,0.910)$, product $(0.622,0,0.785)$ — the product has no way to hold the correlation. The stationarity $C^{-1}DC^{-1}=-2\langle\partial\partial\ell\rangle$ holds on the grid to 1–2%.

**Verdict, stated plainly.** The packet is *not* better than the product everywhere: on the curved structure it is worse (a Gaussian has the wrong shape along each axis; the product has the right one). What the packet has is what the product lacks: it does not depend on the axes, and it finds them. The best of the three is the two together: **packet for the centre and the axes, then the product (with its soliton or Pöschl–Teller fits) in those axes** — 0.06% on the ellipse against 3.6%. A curved structure defeats both; see 17.6.

**Many frame parameters.** Test: $\ell=N\,e^{-|\mathbf s|^2/2N}$, a structure that every frame parameter shares; exact by the radial equation.

| $N$ | exact $\lambda_0/N$ | packet misses (in all) | product misses (in all) |
|---|---|---|---|
| 1 | 0.59386 | 0.0046 | 0 |
| 5 | 0.54565 | 0.0032 | 0.0018 |
| 20 | 0.53599 | 0.0026 | 0.0020 |
| 100 | 0.53340 | 0.0025 | 0.0010 |
| limit | 0.53275 $=\max_c\,(e^{-c/2}-D/4c)$ | | |

The evidence grows as $N$; what either mean field misses does *not* grow. So in relative terms both become exact as $1/N$. The reason is the one of Mézard and Parisi: each coordinate meets the others through $|\mathbf s|^2/N$, a sum of $N$ terms, which does not fluctuate. **This is the precise content of "their Hartree is exact for many transverse components" in our terms: for a record that ties each frame parameter to many others, a mean field is exact, and it is the only thing affordable.** Two cautions. (a) It needs that kind of record; a structure that ties two particular coordinates strongly (the curved one) is not helped by the others being many. (b) It is exactness *inside one packet*. Their large-$N$ solution still has the sum over valleys (the breaking of the symmetry of the replicas survives $N\to\infty$): many frame parameters do not remove the need of 17.3.

### 17.3 A sum of packets (your point i)

**Exact statement for a held record.** $\pi_T=\mathcal T^T\pi_0=\sum_\alpha e^{\lambda_\alpha T}\,e^{\ell/2}\psi_\alpha\,\langle\psi_\alpha|e^{-\ell/2}\pi_0\rangle$. For structures apart from each other each $\psi_\alpha$ sits on one of them: the probability of the frame *is* a sum of packets, and the weight of packet $\alpha$ is $W_\alpha\propto e^{\lambda_\alpha T}\times$(what the prior holds of it). This is $W_\alpha\propto e^{-\beta f_\alpha}$ with $-\beta f_\alpha=\lambda_\alpha T$: **the free energy of a valley is minus the evidence of its structure over the stretch.** The largest takes all after $T\gg1/(\lambda_0-\lambda_1)$; until then, and whenever two structures are close in evidence, one packet is the wrong description.

**The mean field that follows:** one packet (product or Gaussian) on each structure, each solved alone as in 17.2; then the small problem of the eigenvalues in their span ($H_{\alpha\beta}c=e^{\lambda}O_{\alpha\beta}c$), or simply the weights $e^{\lambda_\alpha T}$. It is what step 3 of Section 3.7 already calls "a projection on their span", and what Section 8 did. It has a name in three places: the weighted sum of packets of Mézard and Parisi; the *sum of Gaussians* filter of tracking (Sorenson and Alspach: each Gaussian its own Kalman filter, the weights updated by the likelihood of each); the *mixture of mean fields* of variational inference (Bishop, Lawrence, Jaakkola and Jordan 1998: the bound is the weighted bounds of the components plus the mutual information between the label and the variables).

**Checked** (part B; two Gaussian structures of width 1.2 at $(-4,-2)$ and $(4,2)$):

- heights 2 and 1.8: exact $\lambda=1.002366$, $0.863071$; one product on each $1.000514$, $0.861111$ (overlap $3\times10^{-5}$). Weight of the first structure after $T=5,20,50,100$ samples from a flat prior: exact $0.6485$, $0.9371$, $0.9985$, $0.9995$; packets $0.6503$, $0.9377$, $0.9990$, $1.0000$.
- equal heights (Mézard's toy of the double well): exact $\psi_0^2$ half on each, the two eigenvalues $5.0\times10^{-5}$ apart. One product started broad: all on one structure — the evidence right to 0.2%, the posterior wrong (it says the frame is known when it is not). The sum of the two packets: half on each, splitting $3.4\times10^{-5}$.

A single product started broad never gives the sum: the loop of Hartree breaks the symmetry by itself. This is the sense in which it is the wrong mean field.

### 17.4 When is one packet enough — the structures that a background makes by chance

This is the content of "packets on the places the background favours by chance". For a **held** record with a white background the question has a closed answer, and it uses our own soliton. The potential is $\ell=\gamma e(s)$, white, of strength $W=\gamma^2\sigma^2a$ ($a$ the spacing of the frames). The number of eigenvalues above $\lambda$ for each unit of the frame is, deep in the tail,
$$N(\lambda)\simeq\frac{\sqrt\lambda}{\pi\,\epsilon^{1/2}\ell_*}\,\exp\!\Big(-\frac83\frac{\sqrt D\,\lambda^{3/2}}{W}\Big),\qquad \ell_*=(D^2/W)^{1/3},\ \epsilon=(W^2/D)^{1/3},$$
the tail of Lifshitz for a white potential (Halperin and Lax 1966; Zittartz and Langer 1966). The exponent is the cost of the *most probable* potential with that eigenvalue, which is $\ell=2D\kappa^2/\cosh^2\kappa s$ with $\psi=\sqrt{\kappa/2}/\cosh\kappa s$: our soliton of *A potential found from the evidence* (cost $\int\ell^2/2W=\frac83\sqrt D\lambda^{3/2}/W$, with $\int{\rm sech}^4=4/3$). Halperin and Lax found the same function in 1966 as the best variational wave function. With $d$ frame parameters the exponent is $\lambda^{2-d/2}$ (Yaida 2016, Eq. 22, $d<4$), the optimal potential obeying $\nabla^2f-f+f^3=0$: **the more frame parameters, the more slowly the probability of a structure of chance falls with its invariant** — $\lambda^{3/2}$, $\lambda$, $\lambda^{1/2}$ for one, two, three — and at four a white background makes them at the scale of one pixel.

**Checked** (part D; $D=W=1$, length 400, 400 backgrounds): eigenvalues above $1.25$, $1.5$, $1.75$, $2$ for each unit of length: counted $7.7\times10^{-3}$, $2.7\times10^{-3}$, $9.3\times10^{-4}$, $2.3\times10^{-4}$; exact formula $7.7\times10^{-3}$, $2.7\times10^{-3}$, $8.3\times10^{-4}$, $2.3\times10^{-4}$. Largest eigenvalue of a background alone: median $1.62$ (formula $1.60$).

**The criterion.** Over $L$ frames the largest invariant of chance is where $L\,N(\lambda)\approx1$, about $\big[\frac{3W}{8\sqrt D}\ln(L/\ell_*)\big]^{2/3}$: it grows with the number of frames allowed, slowly. A structure holds the frame of a held record when its invariant is above it. Checked: with a soliton of $\lambda_s=1$, $1.5$, $2$, $2.5$, $3$ added, $\psi_0$ sits on the structure in $0.31$, $0.61$, $0.84$, $0.94$, $0.98$ of the backgrounds, the crossing at the largest invariant of chance ($1.6$), and wide: the background also moves $\lambda_s$ (by $\gamma\int\psi_0^2e$, Eq. 40, and upwards in the second order). I did not get a formula for the width that matches better than roughly (the simple one gives $0.16$, $0.43$, $0.69$, $0.87$, $0.96$).

**For a stream** (a background new at every sample) the corresponding statements are those read in Zygouras: the weight wanders over paths of chance after about $D/(\gamma\sigma)^4$ samples with one frame parameter, exponentially many in $D/(\gamma\sigma)^2$ with two, never below a threshold with three; and Mézard 1990 (read today): in a typical stretch one path holds the weight, in a fraction $t^{-1/3}$ of them two paths far apart compete, and the frame *jumps* from one to the other under a small change.

**True model, wrong model.** With the true model the weights $W_\alpha$ are what the records warrant: the probability that the structure is in packet $\alpha$ *is* $W_\alpha$ (the identities of Nishimori; Iba 1999, read today). A sum with several terms is then not a failure of the learner but the answer: the record does not say. A learner that takes more than the records hold makes the weights sharper than that, on a packet of chance: sharp and wrong. So the sum of packets is needed in three cases: early in a stretch; two structures close in evidence (an ambiguity that is real, as a symmetric object and its turn); and a learner whose model is not that of the data.

### 17.5 What this gives the first step with many frame parameters (for when numerics resume)

The pass forwards and backwards of step 3 on a grid costs $G^N$. With packets it is: for each record a sum of a few Gaussians for $\pi_t$ and for $\beta_t$ (Kalman forwards, its smoother backwards, each term weighted by its evidence, terms merged or dropped when their weight is small); the closures of Eq. 42 are averages over Gaussians, in closed form or over a few frames drawn from each packet. Our video with two shifts and a turn is at the edge of what a grid does; six parameters (shifts, turn, scale, two shears) or a field of local shifts are beyond it and are where this is needed. The frames found by the grid on the video would be the test.

### 17.6 The ladder, and what is still missing

1. One product in the axes of the frame (Eq. 38): exact for a sum; depends on the axes.
2. One Gaussian packet: exact for a parabola in any axes; finds centre and axes; no grid; the Kalman filter.
3. The product in the axes of the packet, each factor a soliton or Pöschl–Teller fit: the best single packet found so far.
4. A sum of such packets, one for each structure, weighted by their evidences: the posterior on several places.
5. Inside a packet, beyond the mean field: the product basis or the exact factorisation of Section 9.

**Missing: the curved structure.** Both single packets miss 4–6% there. A curved structure is a packet in the wrong *coordinates of the frame*: in $s_2'=s_2-0.35s_1^2$ it is straight. Such a change is a point map (Eq. 36) that is not an isometry of the step, so the step acquires a metric. Finding the coordinates in which the record separates is a question about the law of the record, the second way; it may be where the two ways meet again. Open.

### 17.7 Keyed into the manuscript (PDF line numbers of the build of 2026-12-03 evening; 27 pages, SI 21)

The versions before are `archive/games_of_concepts_before_literature_changes_2026-12-03.tex` and `…_si_before_literature_changes_2026-12-03.tex`. No equation number changes.

| # | where | what | lines |
|---|---|---|---|
| 3 | 3.5, after Eq. 21 | Zakai's equation is for the probability "not yet divided by the evidence" | 344–345 |
| 3 | 3.6, The point and the scale, after Eq. 29 | the ratio to the background is the weight of the change of measure of filtering [zakai1969] | 430–432 |
| 7 | same | for a background that changes, the limit is the intermediate disorder of the polymer, power $-1/4$, the stochastic heat equation, whatever the density [alberts2014] | 440–444 |
| 6 | same | "The bend is needed": read without it, a background with a power-law tail no steeper than $1+2/d$ captures the frame at any $\gamma$ [zygouras2024] | 450–453 |
| 4, and your two points | 3.6, new paragraph *One packet* | the Gaussian packet (inline formulas), exact for a parabola in any axes, finds the axes, no grid, the Kalman filter; the numbers of 17.2; Mézard–Parisi's mean field exact for many transverse components = our frame parameters; what a mean field misses does not grow | 580–599 |
| 4, and your two points | 3.6, new paragraph *A sum of packets* | $\pi_T$ as a sum of packets weighted by their evidences; Mézard–Parisi; the sum of Gaussians of filtering; mixtures; the numbers of 17.3; the breaking of the symmetry of the replicas; the structures of chance and the tail $\exp(-\frac83\sqrt D\lambda^{3/2}/W)$, power $2-d/2$; who has its weight on packets of chance; the true model | 600–623 |
| 5 | 3.6, Following the frame | fed a background alone: about $D/(\gamma\sigma)^4$ samples with one frame parameter, exponential in $D/(\gamma\sigma)^2$ with two, never below the threshold with three [zygouras2024] | 648–651 |
| 1 | same, last sentence | "at equilibrium … none of the glassy phases; what can remain is a hard phase, in which the posterior holds the answer and a loop started from nothing does not reach it" | 654–656 |
| 2 | 3.7, the closure | on the average over the data the evidence is largest at the true values; the conditions of that maximum are the identities of the line of Nishimori [iba1999]; the loop imposes them on the data in hand [zdeborova2016] | 720–723 |
| 1 | 3.7, One maximisation | the lower maximum of the loop started from nothing: "as in the hard phase of inference" | 794 |
| — | SI S5 | new paragraph *One packet, and a sum of packets*: the derivation and all the numbers above | |

Two of the seven were restated while keying in, and you should know how. (5) The constants of Zygouras are for a walk on a lattice with steps of one site; for a step $D$ the time is $D/(\gamma\sigma)^4$ (frames in units of their spacing), from the scaling of $\partial_\tau\pi=Dp^2\pi+\ell\pi$ with a white $\ell$; with two frame parameters the exponent is $8\pi D/(\gamma\sigma)^2$ for a Gaussian step by my count of the meetings of two walks ($\pi/\beta^2$ on the square lattice), and I wrote only "exponential in $D/(\gamma\sigma)^2$". (7) "The limit of small samples is the intermediate disorder" is true of the equation reached, but the scalings differ: ours takes $\gamma$ and $D$ small together for a record that is *held*, theirs $\gamma\sim n^{-1/4}$ at a *given* step for a background that changes at every sample. The sentence says so.

### 17.8 What I am less sure of

- The heavy-tail sentence (6) rests on the digest of the review (its Thm 5.6, after Viveros), where the weights of the polymer are of a form suited to a disorder without exponential moments; "read without the bend" is my rendering. To check against the review itself before submission.
- Kalman 1960 and Alspach–Sorenson 1972 are cited from memory of standard references (the second with its title confirmed by search); neither was read today.
- The pages of Iba 1999 and of Mézard 1990 in the bib are from memory.
- Mézard–Parisi 1991 itself is still unread: the publisher's PDF refuses the fetch tool (as does Parisi 1990, and HAL). All that is said of it comes from its abstract and from Mézard's lectures. If you can send its PDF as you did for Kac, I will read it and correct what needs correcting — the two new paragraphs lean on it.

### 17.9 Proposals (awaiting decision)

1. **Kac, in 3.5** (now read in full, your PDF): after "the formula of Feynman and Kac", add "which Kac obtained from this recursion, a step and then a multiplication, for a walk on a lattice". His Eq. 3.3 is our Eq. 21 for a held record and a step of $\pm1$.
2. **The packet as a numbered equation**, if you want it to stand as a result: $\lambda_G=\langle\ell\rangle-\frac14D^{kl}(C^{-1})_{kl}$, $\langle\partial\ell\rangle=0$, $C^{-1}DC^{-1}=-2\langle\partial\partial\ell\rangle$. I kept it inline so that no equation number moved.
3. **Step 3 of 3.7**: one sentence that with many frame parameters the pass forwards and backwards is done with a sum of packets in place of the grid — after it has been run (17.5), not before.
4. **The numbers in the two new paragraphs** (3.6%, 0.4%, 0.06%; 0.002; 0.2%): keep, or move all to the SI and leave the statements.
5. **The curved structure** (17.6): a note for the second way; nothing for the text yet.

---

## 18. Five points after section 17: the closure as probabilities, a packet with a general profile, the density operator, Parisi 1990, the hierarchy (2026-12-03, 20:18–)

**Equation numbers changed**: the packet is now Eq. 39, so KP is 40, $\chi$ 41, its variance 42, the closure 43, the kinds 44 (your "several records in 43" is now 44). The version before is `archive/games_of_concepts_before_general_packet_2026-12-03.tex`. Main 28 pages, SI 21.

### 18.1 The closure at the level of the probabilities (your point 1) — KEYED IN

You are right about what was on the page: Eq. 42 was written for a Gaussian background and a Gaussian step, and the sentence on Nishimori was attached to it, so it read as a statement about variances. The conditions of Nishimori themselves are not Gaussian: they are the statement that *under the true model a frame drawn from the posterior has, together with the records, the same law as the true frame* (Iba's identity 7; Zdeborová and Krzakala's definition). No form of any density enters. So the right thing is the one you ask for: the closure written for the densities.

**Derivation.** The part of the self-consistent evidence that holds $q$ is $\sum_t\langle\sum_i\ln q(r_{t,i})\rangle_t$, $r_t=\mathbf z_t-e^{sQ}\bar{\mathbf z}$ what is left of record $t$. Over all densities, $\int\rho\ln q$ at $\int q=1$ is largest at $q=\rho$: so $q$ is the density of what is left, averaged over the posteriors. The same for the step, with $\sum_t\langle\ln p_\xi(\mathbf s_{t+1}-\mathbf s_t)\rangle$. For $\bar{\mathbf z}$ the derivative is $-\sum_t\langle(e^{sQ})^\top(q'/q)(r_t)\rangle$. New Eq. 43:
$$q(e)=\frac1{Tn}\sum_{t,i}\big\langle\delta(e-[\mathbf z_t-e^{sQ}\bar{\mathbf z}]_i)\big\rangle_t,\quad p_\xi(\boldsymbol\xi)=\frac1{T-1}\sum_t\big\langle\delta(\boldsymbol\xi-\mathbf s_{t+1}+\mathbf s_t)\big\rangle_{t,t+1},\quad \sum_t\Big\langle(e^{sQ})^\top\frac{q'}{q}(\mathbf z_t-e^{sQ}\bar{\mathbf z})\Big\rangle_t=0 .$$
The Gaussian case follows as an unnumbered display (the three means of before). Nishimori, now at this level: under the true model what is left of the records and the differences between the frames, *as the posterior sees them*, have the densities that were assumed; Eq. 43 imposes that on the data in hand, "for whatever densities". The step enters the operator with all its cumulants (the text after Eq. 20 already has $\ln\langle e^{-\xi p}\rangle$).

**Two remarks.** (a) This was already what the numerics did where it mattered: `check_loop_q.py` (section 12) takes $q$ from the histogram of what is left, weighted by the posteriors, and it is there that the error of the record in the reference frame halved. The step was always fitted as Gaussian; a step with a density of its own has not been run. (b) A density free in every value fits the noise of the sample: it has to be kept to a histogram or a few cumulants, and counted by the evidence. I wrote this in one sentence. Cumulants are the right parametrisation for the step (they are what the operator holds); for $q$ a histogram is simpler, since the cumulants of a density with heavy tails do not converge.

### 18.2 A packet whose profile is not assumed (your point 2) — KEYED IN, as numbered Eq. 39

You are right again: the Gaussian packet of section 17 fixed the profile, while the product of Hartree leaves each factor free and fits it with Eq. 34. The two are reconciled by separating **the frame of the packet** from **its profile**.

**The principle.** Let the packet be any profile $\Phi$ seen through point maps of the frame (Eq. 36), by amounts that are free: $\Psi\propto e^{a_\mu M_\mu}\Phi$. Then $\partial_a\langle\Psi|\mathcal L|\Psi\rangle=-\langle\Psi|[M,\mathcal L]|\Psi\rangle$, so at the best amounts
$$\langle\Psi|[M_\mu,\mathcal L]|\Psi\rangle=0 .$$
The exact $\psi_0$ obeys this for *every* $M$ (it is $\lambda_0\langle\psi_0|M-M|\psi_0\rangle$): the hypervirial theorem (Hirschfelder 1960); that a variational function obeys it for the maps it is free to make is Epstein and Hirschfelder 1961, who treat exactly the point transformations. For the maps we have:

| $M$ | condition | reading |
|---|---|---|
| $p_k$ (shift) | $\langle\partial_k\ell\rangle=0$ | no force of the record on the packet |
| $s_kp_l-s_lp_k$ (rotation) | $\langle s_k\partial_l\ell-s_l\partial_k\ell\rangle=0$ | no torque |
| $s_kp_l$ (linear map) | $2D\int\partial_k\Psi\partial_l\Psi=-\langle(s-m)_k\partial_l\ell\rangle$ | the virial, as a tensor |
| $s_1^2p_2$ (bend), and so on | the same with that $M$ | |

This ties the mean field to Section 3.6 from the start: for the **isometries** the condition is Eq. 31 itself — the evidence does not change, so these amounts are the *frame* of the packet; for the maps that are **not isometries** the amounts are its *shape*. And the Gaussian packet of section 17 is the special case in which the profile is a Gaussian and the maps are all the linear ones: then the tensor virial closes in the covariance, $C^{-1}DC^{-1}=-2\langle\partial\partial\ell\rangle$ (with $\int\partial_k\Psi\partial_l\Psi=\frac14C^{-1}_{kl}$ and $\langle(s-m)_k\partial_l\ell\rangle=C_{km}\langle\partial_m\partial_l\ell\rangle$). Nothing of section 17 is lost; it is one row of a more general statement.

**The general profile.** Shifts and rotations leave the step unchanged, so in the frame they find the profile is found as before: the product of Eq. 38, each factor the leading function of its coordinate, fitted by Eq. 34 or a well of Pöschl and Teller. No Gaussian anywhere. A map that is not an isometry changes the step, and the profile is found with the changed step: for the bend $u_2\to u_2-cu_1^2$, $Dp^2\to D[(p_1-2cu_1p_2)^2+p_2^2]$, and for a product $f(u_1)g(u_2)$ the cost is $D[\int f'^2+(1+4c^2\langle u_1^2\rangle)\int g'^2]$: two one-coordinate problems again, $g$ with a larger step and $f$ with the record less $4c^2D\,u_1^2\int g'^2$.

**Checked** (`check_general_packet.py`):

| | exact | product, axes of the frame | product, turned (no torque) | turned and bent |
|---|---|---|---|---|
| ellipse turned by 0.6 | 1.14754 | 1.10630 (−3.6%) | 1.14688 (−0.06%), angle 0.6000 | the same, $c=0$ |
| curved structure | 0.80309 | 0.76877 (−4.3%) | 0.76877, angle 0 | 0.79151 (−1.4%), $c=0.143$ |
| curved, turned by 0.6 | 0.80312 | 0.75414 (−6.1%) | 0.76877 (−4.3%), angle 0.6000 | 0.79151 (−1.4%), $c=0.143$ |

- On the exact $\psi_0$ force, torque and the four components of the virial vanish to the accuracy of the grid ($2\times10^{-3}$ at most, $10^{-4}$ on the ellipse); on the product in the axes of the frame the torque is $0.053$ and the mixed components of the virial $-0.19$, $-0.24$. The best angle makes the torque $10^{-6}$.
- The profiles found are not Gaussian (excess kurtosis of $f^2$, $g^2$: $0.51$, $0.15$ on the ellipse; $1.1$ for the bent factor).
- The bend found is $0.143$, against $0.35$ for the structure: the posterior follows the curve less than the record does, because following it costs width. This is the same thing section 9 saw with Born–Oppenheimer (which follows the curve fully and is worse than Hartree). The bent product recovers two thirds of what the straight one misses.

**So the curved structure, open in 17.6, is now largely closed**: it is a packet in a frame that is not flat, and the amount of the bend is one more number fixed by the evidence. What is left (1.4%) is the dependence between the coordinates that no single product holds; see 18.3 (c).

**Along a stream** the same family gives a filter in which the frame of the packet (centre, turn, bend) and its profile are carried from sample to sample; the Kalman filter is its Gaussian case. Not derived yet.

### 18.3 The density operator (your point 3) — my view; NOT in the manuscript

I think you are right, and it fits more exactly than I expected. There are three statements; the first is exact and already in our equations, the second gives the mixed states, the third says where it would help.

**(a) The pure state: one stream, one operator.** Define $\rho_t=|\pi_t\rangle\langle\beta_t|/\langle\beta_t|\pi_t\rangle$, the forward factor as the ket and the backward factor as the bra. Then, exactly:
- $\mathrm{Tr}\rho_t=1$, $\rho_t^2=\rho_t$ (pure); its diagonal is the posterior of the frame given all the records (Eq. 24);
- $\rho_{t+1}\mathcal T_{t+1}=\mathcal T_{t+1}\rho_t$, i.e. $\rho_{t+1}=\mathcal T_{t+1}\rho_t\mathcal T_{t+1}^{-1}$: **the equation of Lax, Eq. 31, with the sample as the parameter**; in the limit of small samples $\partial_\tau\rho=[\mathcal L,\rho]$, the equation of von Neumann without the $i$;
- every closure is a trace: $\partial\ln p/\partial\theta=\sum_t\mathrm{Tr}(\rho_t\,\partial_\theta\ell_t)$ (Eq. 26 for a stream), the record in the reference frame $\propto\sum_t\mathrm{Tr}(\rho_te^{-sQ})\mathbf z_t$, the step from the elements off the diagonal.
- For a held record $\rho$ is stationary, $[\mathcal S,\rho]=0$, $\rho=|\psi_0\rangle\langle\psi_0|$.

It is not Hermitian in general ($\mathcal T$ is not): it is the two-state object of Aharonov, Bergmann and Lebowitz, a state fixed from the past and from the future — which we already cite for the two passes. Checked (`check_density_operator.py`, part 1, a stream of 14 records): trace, $\rho^2=\rho$, the equation of Lax to $10^{-14}$; $\partial_\gamma\ln p=57.518661$ against $\sum_t\mathrm{Tr}(\rho_t\partial_\gamma\ell_t)=57.518661$.

**(b) The mixed states: three ways, one reason.** A state is mixed when something that is not looked at has been summed over.
1. *A stretch of finite length.* For a record held for $T$ samples, $\rho_T=\mathcal S^T/\mathrm{Tr}\,\mathcal S^T=\sum_\alpha W_\alpha|\psi_\alpha\rangle\langle\psi_\alpha|$, $W_\alpha=e^{\lambda_\alpha T}/\sum$: **the state of Gibbs, with the number of samples as the inverse of the temperature and $-\mathcal L$ as the Hamiltonian**. Its trace is the evidence. This *is* the sum of packets of section 17, and the weights of Mézard and Parisi with no extra factor. Its purity $\mathrm{Tr}\rho^2=\sum W_\alpha^2$ is the quantity by which the breaking of the symmetry of the replicas is measured in spin glasses, and its entropy $-\sum W\ln W$ is how undecided the frame is between the structures. $T\to\infty$: pure, $\psi_0\psi_0$, Eq. 24. Checked (part 2): weights on the two structures from the diagonal of $\rho_T$ against $e^{\lambda T}/\sum$ — $0.8535$, $0.1465$ against $0.8530$, $0.1464$ at $T=20$; purity $0.31$, $0.75$, $0.98$, $1.00$ at $T=5$, $20$, $50$, $200$.
2. *A kind that persists.* Eq. 44 as written draws the kind anew at every sample: the operator is a sum, $\mathcal T=\sum_c\rho_c\mathcal T^{(c)}$, and the state stays **pure**. If the kind is the same along the stream (the same object all through, not known which), then $p(\mathbf z)=\sum_c\rho_cp(\mathbf z|c)$ and the state is **mixed**, $\rho=\sum_cw_c\rho^{(c)}$, each block evolving with its own operator and $w_c=\rho_cZ_c/\sum$ the posterior of the kind — its evidence. This is the distinction your question puts its finger on, and it matters in practice: on 40 streams of 40 records made with one kind each (part 3), the evidence of the kind that persists exceeds that of a kind for each sample by 12 on average (never below 0.7; at most $(T-1)\ln2=27$), and the weight of the true kind in the mixed state is $1.0000$ in all of them. For a stream, the realistic model is the mixed one; a kind that can also change now and then is a larger frame space (frame and kind together) and pure again.
3. *Part of the frame.* The state of one coordinate, the others summed, $\rho_1=\mathrm{Tr}_2|\psi_0\rangle\langle\psi_0|$, is mixed even when the whole is pure. Its eigenfunctions (the natural orbitals; the decomposition of Schmidt, $\psi_0=\sum_k\sqrt{w_k}f_k(s_1)g_k(s_2)$) are the best products there are, and its entropy measures exactly what one product misses. The same for one object among several, each with its frame (the two people in the street): each alone is in a mixed state.

**(c) What it buys.**
- *Beyond one product, systematically.* Checked (`check_general_packet.py`, part 4): for the curved structure the weights of Schmidt are $0.9834$, $0.0152$, $0.0012$; the sums of the first 1, 2, 3, 5 products give $0.76498$, $0.79704$, $0.80218$, $0.80305$ against the exact $0.80309$. Two products miss $0.75\%$, three $0.11\%$ — against $2.5\%$ for the 64 products of the basis of Hartree in section 9. So after the packet with its frame (18.2), the next step is not more maps but a second and a third product. For many frame parameters the same idea is the chain of such sums from one coordinate to the next (the matrix-product states of the density-matrix renormalisation group), of which Hartree is the simplest case. I have not gone into it.
- *One object for the theory.* Eqs. 24 (posterior), 26 (derivative of the evidence), 31 (Lax), 43 (closure) and the sum of packets are five faces of $\rho$: diagonal, trace with $\partial\ell$, its equation of motion, traces again, and its mixedness. When we shrink the section this is the form in which it would be shortest.
- *The link to the replicas.* Averaged over the background, $\langle\pi(s)\pi(s')\rangle$ obeys a closed linear equation: the problem of two particles with an attraction at $s=s'$, Parisi's Eq. 1.7 with $n=2$. The frame is held when the pair is bound. So the averaged density operator is the two-replica object of that literature.

**What it does not buy.** It does not remove the two passes: $\rho_{t+1}=\mathcal T\rho_t\mathcal T^{-1}$ needs the inverse of a diffusion, which cannot be computed stably; in practice $\pi$ goes forwards and $\beta$ backwards as now. "Evolve it directly" is true as an equation, and as a computation only for the Gibbs state of a held record and for the averaged (two-replica) one. And the analogy has one limit to keep in sight: our amplitudes are real and positive, there are no phases, so "superposition" and "mixture" of packets that do not overlap cannot be told apart by anything we compute — which is why the sum of packets could be written either way.

### 18.4 Parisi 1990, read in full (your point 4)

Notes in `literature_evidence_operator.md`, section 3c′. You were right that the method is not new for us, but three things in it are worth having:
1. **His Eq. 2.17**: for a background alone, the posterior of the frame after $t$ samples is $\propto\exp(-x^2/2t+\varphi(x))$ with $\varphi$ a *Brownian path in the frame* — the logarithm of the evidence, as a function of where the frame ends, is a random walk in the frame. The packets of chance along a stream are the highest points of a Brownian path under a parabola: centre at $t^{2/3}$.
2. **Two packets with probability $t^{-1/3}$** (Eqs. 2.21–2.23 and Appendix I): usually one peak; with probability falling only as $t^{-1/3}$ two distant peaks nearly equal, and these rare stretches carry the whole average spread of the frame. "Weakly broken" means this: the mixed state of 18.3 (b) is rare but never absent, and an arbitrarily weak repulsion between two copies selects it.
3. **His reference 14 is Calogero and Degasperis 1975**, the exact against the Hartree solution of $N$ bosons with an attractive delta. The Hartree solution there is the soliton of the nonlinear Schrödinger equation. So there are **two Hartrees in our problem, over two different sets of "particles"**: over the coordinates of the frame (Eq. 38), and over the replicas of the evidence — and the second *is* our closure "potential proportional to the posterior" with its soliton (3.6, *A potential found from the evidence*). It is right when the replicas are many, that is for the large values of the evidence: the tail, the structures of chance of 17.4. I have verified the record and abstract of that paper, not read it.

### 18.5 The hierarchy in more than one frame parameter (your point 5)

Correct as a working decision, with two precisions so that we do not overstate it.
- **All the invariants kept:** beyond the isometries, no flow is known for a record that is not a sum. Yes.
- **One invariant kept:** with two frame parameters a hierarchy does exist (Novikov–Veselov, Eq. 37, read from the source today: commuting flows of all odd orders, at any chosen level). The evidence is one level, so there *are* directions beyond the isometries in which the record changes with the evidence kept. But they are not local (the first flow moves the record everywhere at once), a regular record can become singular along them, they move the other invariants, and nothing is known with three. I do not see how to use them in the game now. We have checked none of it ourselves.
- **Where the hierarchy does remain with us:** inside each factor of the mean field. Each factor is a problem in one coordinate, with its solitons, Eq. 34, and its whole hierarchy; and by 18.2 the point maps beyond the isometries are not lost either — they are the shape of the packet.

So: yes, the mean fields are where to work — the product in the frame of the packet (18.2), the sum of packets (17.3), and sums of products (18.3 c).

### 18.6 Proposals (awaiting decision)

1. **The density operator in the text** (when we shrink the section, or now as one paragraph after Eq. 26): $\rho_t=|\pi_t\rangle\langle\beta_t|/\langle\beta_t|\pi_t\rangle$; pure for a stream; $\rho_{t+1}=\mathcal T\rho_t\mathcal T^{-1}$; the state of Gibbs $\mathcal S^T/\mathrm{Tr}\mathcal S^T$ for a stretch, mixed, purity $\sum W^2$.
2. **Eq. 44**: say that it is for a kind drawn at every sample, and add the kind that persists, $p(\mathbf z)=\sum_c\rho_cp(\mathbf z|c)$ with the weights $\rho_cZ_c/\sum$.
3. **A sentence on sums of products** after the packet: two or three products, those of the functions of Schmidt, hold the curved structure to $0.8\%$ and $0.1\%$.
4. Still open from section 17: the clause on Kac in 3.5; a citation of Yuille and Coughlan at *Following the frame*.
5. Calogero–Degasperis at *A potential found from the evidence* (the closure as the Hartree mean field over the replicas) — after reading the paper.

---

## 19. One approach for several frame parameters; the closure made readable; the hierarchy; Mézard–Parisi read; and "no context, only concepts" (2026-12-04, 11:00–)

In your message I read the quoted "concept" as "context", as you said afterwards: «the "context" $\tilde x$ does not really exist», «there is no "context"». The unquoted ones (how many concepts a record holds; a set of $Q$ known and a set of $R$ unknown concepts) I left as concepts.

**Equation numbers changed again**: the triple of Manakov is gone, so the frame of the packet is Eq. 37, its profile (Hartree) Eq. 38, KP 39, $\chi$ 40, 41, the closure **42**, the kinds **43**. Before: `archive/games_of_concepts_before_single_packet_2026-12-04.tex`. Main 28 pages, SI 21, both clean.

### 19.1 The packet, as the one approach (your points 1 and 2) — KEYED IN, lines 538–640

**What I did not do, and why: Hartree is not removed, it is moved inside.** The packet has two parts: its frame (the amounts $a_\mu$) and its profile. Eq. 37 fixes the frame for *any* profile; something must still say what the profile is, and with several frame parameters the choice that keeps everything in one coordinate at a time is the product, each factor the leading function of its coordinate with the record averaged over the others. That is Hartree's equation, now written in the coordinates of the packet. So what is gone is "Hartree in the axes of the frame" as a method of its own; what stays is one method, the packet = frame (Eq. 37) + profile (Eq. 38). The text now has, in this order: *The packet* (definition and the bound), *The frame of the packet*, *The profile of the packet*, *Many frame parameters*, *Several structures*.

**The link you asked for, between making the bound largest in $a_\mu$ and $\langle\Psi|[M,\mathcal L]|\Psi\rangle=0$.** Carry the packet a little further by one map, $\Psi\to(1+\delta a\,M)\Psi$. The bound $\langle\Psi|\mathcal L|\Psi\rangle$ changes by $-\delta a\,\langle\Psi|[M,\mathcal L]|\Psi\rangle$. So the commutator *is* the derivative of the evidence in the amount, and "largest" means it vanishes. The exact $\psi_0$ obeys it for every $M$ because $\mathcal L\psi_0=\lambda_0\psi_0$ (then $\langle\psi_0|M\mathcal L-\mathcal LM|\psi_0\rangle=\lambda_0-\lambda_0$). A packet obeys it only for the maps it is free to make, and each map added brings it closer.

**The linear map, which was not clear.** $M=(s-m)_kp_l$ moves each point of the packet along $l$ in proportion to its distance from the centre along $k$:
- $k=l$: a **stretch** along one axis. Stretch by $1+\delta a$: the packet is wider, so the cost of its width along that axis, $D\int(\partial_k\Psi)^2$, is divided by $(1+\delta a)^2$ — it falls by $2\delta a$ times itself; and the average of the record changes by $\delta a\langle(s-m)_k\partial_k\ell\rangle$. At the best width the two cancel: $2D\int(\partial_k\Psi)^2=-\langle(s-m)_k\partial_k\ell\rangle$. This is the theorem of the virial (twice the kinetic energy equals the average of $x\,V'$).
- $k\neq l$: a **shear**. The same with the mixed terms.
- shear $(k,l)$ minus shear $(l,k)$: a **rotation**. It is an isometry, the cost of the width does not change, and what is left is $\langle(s-m)_k\partial_l\ell-(s-m)_l\partial_k\ell\rangle=0$: no torque.

So Eq. 37 now has two conditions and not three: no force, and the tensor one, of which the torque is the antisymmetric part and the virial of each axis the diagonal. All of this is in the text in these words, without commutators.

**How the amounts are computed.** By turns with the profiles. With the profiles held, each amount is moved in the direction in which the bound grows, and that direction is the left side of Eq. 37: the centre along the force, the axes along the torque, the widths by the virial; or, since the amounts are few, by a direct search. The start is in closed form: with a Gaussian profile the tensor condition closes in the covariance, $C^{-1}DC^{-1}=-2\langle\partial\partial\ell\rangle$, which gives the centre and the axes at once. In `check_general_packet.py` it was a search in one angle (and one bend), the profiles solved again at each trial; the angle found is the one of no torque to $10^{-6}$.

**With free profiles some maps are redundant.** A stretch along an axis is already in the freedom of that factor. The maps that count are those that tie the coordinates: the rotations (the step unchanged) and, if needed, a shear or a bend (the step changed). Said in the text.

### 19.2 Is the sum of packets another approach? (your point 2) — No; rewritten as *Several structures*, lines 618–640

It is the same approach when the record has more than one structure: a packet on each, each found alone, plus one number for each, its weight $e^{\lambda_\alpha T}$. It is not "better" than one packet; it answers a different question. One packet answers "where is the frame, given that it is on this structure". The weights answer "on which structure". When one structure dominates, the weights are 1 and 0 and nothing is added. I cut the paragraph to that, kept the two numbers that show the need (0.002; all on one in the place of half on each) and the count of the structures of chance, and removed the rest.

In your language of point 5 this is exactly the mixed state: $\rho=\sum_\alpha W_\alpha|\Psi_\alpha\rangle\langle\Psi_\alpha|$. So "one packet" is the pure state and "several structures" is the density operator. I wrote "a mixture of the packets" in the text and nothing more, until we decide on 19.6.

### 19.3 The closure made readable (your point 3) — KEYED IN, lines 728–759

Your reading is right: $q$, $p_\xi$ and $\bar{\mathbf z}$ are computed; all the rest is held. The text now says so first, then defines the brackets explicitly:
$$\langle f\rangle_t=\frac1{p(\mathbf z_{1:T})}\int d\mathbf s\,f(\mathbf s)\,\pi_t(\mathbf s)\beta_t(\mathbf s),\qquad \langle f\rangle_{t,t+1}=\frac1{p(\mathbf z_{1:T})}\int d\mathbf s\,d\mathbf s'\,f(\mathbf s,\mathbf s')\,\beta_{t+1}(\mathbf s')e^{\ell_{t+1}(\mathbf s')}p_\xi(\mathbf s'-\mathbf s)\pi_t(\mathbf s).$$
The posterior was there, but hidden in the brackets: $\langle\cdot\rangle_t$ is the average over the frame of record $t$, and the sum over $t$ is then the sum over the stream — two different averages, which the old text did not separate. Then: which side is new (the left of the first line; the second line is an equation for the new $\bar{\mathbf z}$, solved first with the $q$ of the turn before), and Nishimori in one chain: under the true model the right sides, computed with the true $q$, $p_\xi$, $\bar{\mathbf z}$, return on average the same $q$ and $p_\xi$; the closure imposes it on the data; "its fixed point is where what is assumed is what the posteriors return".

### 19.4 The hierarchy (your point 4) — agreed, with one correction; KEYED IN (lines 495–497 and 552–555)

Your conclusion is right; one step of the argument is the other way round. A higher flow does **not** change the $\kappa_m$. No flow of the hierarchy changes any eigenvalue — that is what makes them the invariants. What a flow changes in Eq. 34 is the **places** $s_n$: the shift moves all of them together, the flow of KdV moves each at $4\kappa_n^2$, the next at $16\kappa_n^4$. On a record with $N$ structures the first $N$ flows are therefore $N$ independent ways of moving $N$ places, and every flow beyond them is a combination of these (any $N+1$ vectors $\kappa_n^{2j}$ in $N$ dimensions are dependent). So the $2N$ numbers of Eq. 34 — $N$ invariants, $N$ places — are all that the hierarchy holds, and the higher equations bring nothing: your "the expansion in 34 is complete" is exact in this sense. I added that sentence to *Solitons*. What the hierarchy gave us, and what we keep, is the statement "one invariant and one frame for each structure".

With more than one frame parameter: the triple of Manakov, Eq. 37 of before, and its eleven lines are removed. One sentence stays: no transformation other than the isometries is known that keeps the invariants of a record that is not a sum; with two frame parameters there are flows that keep one level, "and we make no use of them"; then "with one frame parameter what was said above is exact; with more, the isometries are exact and the rest is an approximation, one for all that follows: the packet".

On "Parisi and the others point us to Eq. 39": yes, with this precision from the paper itself (19.5): their method is the *Gaussian* case of the packet, for the paths, plus the weighted sum over states. The non-Gaussian profile and the maps beyond the linear ones are ours.

### 19.5 Mézard and Parisi 1991, read in full (your point 6)

All 28 pages; notes in `literature_evidence_operator.md`, section 3c″. What I had written from the lectures stands; nothing in the manuscript had to be corrected. Four things I did not have:

1. **Their "Hartree–Fock" is exactly a Gaussian trial for the replicated paths** (their Eqs. 3.4–3.12), the self-energy "a sum of tadpole graphs"; and Section 3.3 shows it exact at large $N$ by auxiliary fields $r_{ab}=\omega_a\cdot\omega_b/N$ — sums of $N$ terms, which is the argument we gave in our own words.
2. **For the polymer with short-range disorder there is a critical number of transverse components, $N_c=2$** (within their approximation). Above it there is a critical $\beta_c$ (their Eq. 5.23): below $\beta_c$ no states at all; above, one generation of states. At or below $N_c$ the symmetry is broken at every temperature. In our terms: with **more than two frame parameters** a learner fed a background alone forms packets of chance only if it takes more than a threshold from each record; with **one or two** it forms them at any strength, given time. This is the weak/strong disorder threshold of Zygouras from the other side, and it is already in *Following the frame*.
3. **The weights and the purity.** In a given medium $P(\omega)=\sum_\alpha W_\alpha\,\mathcal N(\omega-\omega_\alpha)$ (6.9, 6.22), $W_\alpha=e^{-\beta f_\alpha}/\sum$, the $f_\alpha$ independent with an exponential density (6.8). And (Appendix III) $\overline{\sum_\alpha W_\alpha^2}=1-u_c$, with $u_c=(\beta_c/\beta)^{(2-D)/(4-D)}$: **the average purity of the mixed state is $1-(\beta_c/\beta)^{1/3}$ for the polymer**. So the quantity I proposed in 18.3 as the measure of how mixed the state is, $\mathrm{Tr}\rho^2=\sum W^2$, is the one they compute, and it goes to 1 (one packet of chance holds everything: sharp and wrong) as the learner takes more.
4. **Inside a state the fluctuations are bounded** (a mass term $\Sigma_1$ in 6.22): each state is a tube around a path. A packet around a path, and a weighted sum of them: the mixture of *Several structures*, along a stream.

And one honest limit that they state themselves: for one transverse component the variational method gives the wandering exponent $3/5$ where the exact one is $2/3$ — "a numerical result which is not correct, but with apparently the correct physical picture". The Gaussian packet has the right picture and the wrong numbers when the frame parameters are few; which is one more reason for the non-Gaussian profile.

### 19.6 "No context, only concepts" (your point 5) — my view; NOT in the manuscript

I think you are right, and the statement can be made exact. It is in fact already in the text in one line that we never used: Section 3.3, "Those that a learner knows it can undo; what the others make is, to that learner, the context." Taken seriously it gives the following.

**(a) The exact form.** Eq. 11 becomes
$$\mathbf z(t)=e^{s_k(t)Q^k}\,e^{r_l(t)R^l}\,\bar{\mathbf z}+\mathbf e(t),$$
$Q$ the concepts known, $R$ those not yet known, $\bar{\mathbf z}$ **held**: the same at every sample. The context is then not a thing of its own: $\tilde{\mathbf x}(t)\equiv\mathbf r(t)$, **the frame of the concepts not yet known**. And the footprint, which we found hard to justify, is no longer a definition but an identity:
$$w_i{}^l=\frac{\partial z_i}{\partial r_l}=\big(R^l\,\bar{\mathbf z}\big)_i\ :\quad\textbf{the footprint of a concept is its generator acting on the record.}$$
For a shift of an image it is the derivative of the image; for a turn, $(x\partial_y-y\partial_x)$ of it. The linear model $\bar{\mathbf z}=\bar w\,\tilde{\mathbf x}$ of the present text (after Eq. 43) is the first order of $e^{r_lR^l}\bar{\mathbf z}$ in small frames. Section 3.2 is then re-read without changing an equation: $G^{ab}=(R^a\bar z)^\top h\,(R^b\bar z)$ is the Fisher information of the frames, which is the curvature of the record $\ell$ at its maximum, i.e. what fixes the width of the packet in Eq. 37; $K^{ab}$ is that of the step; and the signal-to-noise ratios of Eq. 10 **count the concepts that are left**: one for each ratio above the level of the background. When none is, what is left is the background, and the record images itself — your mirror. So the count and the rule to stop are already in the paper.

**(b) Checked on the video** (`check_context_as_frames.py`, 5 seconds; the real video of section 14). The change from one record to the next, written as a sum of generators acting on the record, the amounts fitted:

| generators | left of the change |
|---|---|
| the two shifts | 15.0% |
| + the turn | 5.0% |
| + the dilation | 4.7% |
| + the two shears | 3.7% |
| + a gain and an offset of the values | 2.9% |

- What the shifts leave is, to a cosine of 0.66 on average (0.82 at most), the generator of the turn acting on the record: the context of a learner that knows the shifts is the frame of the turn, with the footprint $R\bar z$.
- Its amount, summed along the video, is 18.7 degrees; the loop of the first step with the turn among its frame parameters had found 19.5 (on a grid of 1.5). Correlation along the video 0.996.
- The dilation adds nothing (0.5% in all along the video): it is not a concept of this record. The shears and the gain add a little each; whether they are concepts is for the evidence to say. What is left at the end (3–5%) is the background and what no single field of velocity holds: the scene has depth.

So on real data the chain "align with what is known → what is left → its direction is $R\bar z$ → one more concept → stop when nothing is above the background" does what you say.

**(c) How to model a generic $R$.** The footprint gives it. For an image, a concept that acts on the plane is a field of velocities, $R=-\mathbf v(x)\cdot\nabla$, and $w=R\bar z$ is one linear equation for $\mathbf v$ at each pixel; concepts that act on the values (gain, offset) are generators of another kind, and they came out of the same fit. This is known ground in vision — the equation of the optical flow, and the learning of the generators of Lie groups from pairs of images (Rao and Ruderman 1999, Miao and Rao 2007, Sohl-Dickstein, Wang and Olshausen 2010, Cohen and Welling 2014: all already in `literature_learning_a_concept.md`) — and factor analysis after alignment is Frey and Jojic's transformed component analysis (in our bib since November). What they do not have is what closes your loop: the evidence as the judge of each concept and as the rule to stop, the frames with a step of their own, and the packet for many of them.

**(d) Three cautions, so that the statement is not empty.**
1. *Without the count it is a tautology.* Any change of a record can be called a concept if generators are free: $n$ additive shifts of the $n$ values "align" anything. "There is no context" has content only as: *few* concepts, each used on many records, reach the mirror — and it is the evidence that says few. What is not worth a concept is the background. So the three things of the theory stay three — concepts, the held record, the background — and what goes is the context as a fourth.
2. *A kind is not a frame.* Which object is in the record (a three or a seven) is not the amount of a continuous generator. It is a label, and labels are your mixed state (e).
3. *The response stays.* A concept that loses information (the third case of Section 3.2: a projection, a classification) cannot be undone, and is not found by aligning records with records; it needs what it carries the record to. The context goes from the side of the records; the response of training keeps its role.

**(e) Mixed states: two spaces, and one formula.** There are two places where a state is pure or mixed, and your argument uses both; they should be kept apart.

| | pure | mixed |
|---|---|---|
| **space of the records** (vectors $\mathbf z$, on which $e^{sQ}$ acts) | the whole record carried by one frame — all up to line 780, as you say | portions of the record carried by different frames |
| **space of the frames** (functions of $\mathbf s$, on which $\mathcal T$ acts) | one stream, one operator: $\rho_t=|\pi_t\rangle\langle\beta_t|$ | several packets or kinds, with weights (18.3) |

They are tied: a record with portions has one frame for each portion, so its frame space is the product of theirs, with a label added. The formula is the one we have. Give each value $i$ of the record a label $a$, with **population** $m_{a,i}$, carried with its object, $\mathbf m_a=e^{s^a_kQ^k}\bar{\mathbf m}_a$:
$$p(\mathbf z\,|\,\text{frames})=\prod_i\sum_a m_{a,i}\,q\big(z_i-[e^{s^a_kQ^k}\bar{\mathbf z}_a]_i\big)\quad\Longrightarrow\quad \ell=\sum_i\ln\sum_a m_{a,i}\,e^{\ell_{a,i}} .$$
This is Eq. 43 taken at each value of the record in the place of once for the whole record. So the kinds, the footprint-as-probability and the persistent kind of 18.3 are **one thing, a label summed over, at three grains**: held along the stream (mixed in the frame space, weights = evidences), drawn at each sample (Eq. 43), drawn at each value (portions). Its closures are of the same form as Eq. 42: $\bar{\mathbf z}_a$ the records carried back and weighted by the posterior of the label; $\bar{\mathbf m}_a=\frac1T\sum_t\langle e^{-s^a_kQ^k}\mathbf r_{a,t}\rangle$, the posterior of the label carried back and averaged — the populations have a closure of their own, as you expected, and it obeys Nishimori for the same reason as the others (under the true model the posterior of the label has the populations as its mean).

*Superposition and mixture.* Two ways of putting two objects in one record exist, and they are the two of quantum mechanics. If the objects **add** (two sounds, a reflection on glass), $\mathbf z=\sum_ae^{s^aQ}\bar{\mathbf z}_a$: amplitudes add, the state is pure, in the product of the frame spaces. If one **hides** the other (two people in a street), each value belongs to one object: populations, a mixed state. The label is what is summed over.

*The frames of several objects.* The joint frame space, which we left open on the 3rd, now has its form: one packet for each object, each seeing the others averaged (Hartree over the objects — the particles are now the objects, as in the original), coupled only where their populations overlap.

*"Footprint" then has two meanings, and I would keep two words.* The tangent $w^a=R^a\bar z$ says where a concept acts on the record (the edges and the texture of what it moves). The population $m_{a,i}$ says which portion belongs to the object. They agree on *where* — $w^a_i$ vanishes outside the portion that the concept moves — but they are not the same function. There is also a probability made from the first alone, from first principles: $h^{ii}(w^a_i)^2/G^{aa}$, the share of the information on the frame of concept $a$ that comes from value $i$. I would say "footprint" for $R\bar z$ and "population" for $m$.

**(f) What is known already, to be said plainly.** The model of (e) for images is that of Jojic and Frey, "Learning flexible sprites in video layers" (CVPR 2001): for each layer an appearance, a **mask** with values between 0 and 1, and a transformation, learned from a video by a variational form of the algorithm of expectation and maximisation. Our first step on the video is the simplest member of the same family (Frey and Jojic, transformation-invariant clustering, 1999–2003). The mask is your population. So the mixed state for images is not new as a model; what would be ours is where it comes from (a label summed over, the same at three grains; the density operator), what decides (the evidence, with Nishimori as the fixed point), and what it rests on (the packet, the invariants). I have verified the records and abstracts of these papers today, not read them.

**(g) What I would propose, for your decision — nothing of it is in the text.**
1. Section 1 and Eq. 2: a record is concepts acting on a held record, plus the background. The context is not introduced as a primitive.
2. Eq. 11 in the form of (a), with the sentence "the context of a learner is the frame of the concepts it does not know yet".
3. Section 3.2: the footprint as $R\bar{\mathbf z}$; the ratios of Eq. 10 as the count of the concepts left and the rule to stop.
4. After the theory of the pure state (up to the first step), a subsection *Mixed states* in the place of *Several records in the reference frame*: the density operator $\rho_t$ (18.3), then the label at its three grains with the populations and their closure.
5. The loop of the learner in one paragraph: align with what is known; look at what is left; its leading directions are footprints; from them a generator; the evidence says whether it is a concept; repeat until what is left is the background.

**What has to be worked out before 4 and 5 can be written as results.** (i) From a footprint to an operator: $w=R\bar z$ at one record gives $R$ only on that record; for the plane the field of velocities settles it, for records without a geometry (a text) I do not know yet. (ii) The order of hiding between objects. (iii) Nothing of (e) has been run: two objects with populations on a toy stream would be the first thing when numerics resume.

### 19.7 Decisions for you

1. Section 19.6 (g): go ahead with 1–3 (Eq. 2, Eq. 11, Section 3.2) now, and 4–5 after a first run? Or all after?
2. Keep the names "footprint" for $R\bar{\mathbf z}$ and "population" for the mask?
3. Still open: the clause on Kac in 3.5; Yuille and Coughlan at *Following the frame*; the sentence on two or three products (18.6); Calogero–Degasperis.

---

## 20. The mirror revised; the theory written: the context as a frame, the chain of concepts, mixed states (2026-12-04, 16:16–)

**Keyed in.** Before: `archive/games_of_concepts_before_mixed_states_2026-12-04.tex` (and the `_si` one). Main 31 pages, SI 22, both clean. **Equation numbers**: 11 is the setting (now with a second line), 37 the frame of the packet, 38 its profile, 42 the closure, and in the new Section 3.8: **43** the density operator, **44** the state of Gibbs, **45** the kinds (was 43), **46** the parts of a record.

### 20.1 What I think of the revised point 5

**(a) The mirror is there more often than you now fear, and when it is not, the reason is the mixed state.** A camera that looks around a still world has a held record: it is the world, larger than any one record, and each record is a window of it. This is what our own run on the video did (the scene of 224 × 288 learned from records of 160 × 224). What breaks it is not the camera but the world: things that move each on its own. Then no single frame aligns the record, and there is one held record for each thing, each in its own frame. So the general statement is not "at the end there is one mirror" but: **a stream is a mixture of pure components, each a held record carried by its own frame, plus the background.** Section 3.3 now says "held" with the scene as the example, and sends the rest to Section 3.8.

**(b) The tree of concepts: I agree, and it has an exact name in the language you want to use.** The three kinds of Section 3.2 are, in quantum mechanics: a symmetry = a unitary transformation; a concept with an inverse = an invertible transformation that is not unitary (the operator of the evidence is one); a concept that loses information = a **measurement**. A measurement selects, cannot be undone, and its outcome is a label. Before the outcome is told the state is mixed; when a label of training tells it, the state of that sample is pure again and the concepts go on, on what was selected. Different orders of selection give different branches of the same record, as you say (cats first, or cars first). This is written as *The chain of concepts* in 3.3 and *Selections* in 3.8. One consequence worth having: a classification that does not depend on the pose is a function of what the reversible concepts leave unchanged, so "trunk first, then the branches" is not a choice but the order that the second line of Eq. 11 already has (the response is tied to the record through $\bar{\mathbf z}$).

**(c) Where I would correct the picture.**
- A branch ends on a few numbers, yes; but the record is not returned from one branch. A selection discards the rest. The test "apply and invert and get the same record" holds for the reversible trunk exactly, and for the whole tree only with all the branches put together: what they give is the record up to the background. I wrote the test in that form. It is not a new criterion: it is the closure of $q$ in Eq. 42 (what is left has the density of the background) together with the count of 3.3 (nothing in what is left stands above the background).
- "As small as one dimension" is the leaf of a branch, not the end of the record. The end of the trunk is the held record; the leaves are responses.

**(d) Your question on Eq. 7 — yes, with one distinction, and it gives something new.** Eq. 7 has two operators. On the right, the shift $e^{sp}$: it *moves* the function along its orbit. On the left, the law $p^2+\omega^2$: its exponential leaves the function as it is. In Eq. 11 the $e^{s_kQ^k}$ are of the first kind: they move the record, and the frame is where it has been moved to. So it is not true that each $e^{sK}$ leaves the record unchanged. What leaves it unchanged is its **law**, and for the first way in one frame parameter we have it exactly, from yesterday's sentence on the hierarchy: on a record with $N$ structures each flow $j$ moves the place of structure $n$ at the speed $(4\kappa_n^2)^j$, so the combination $\sum_jc_j\,(\text{flow } j)$ with $\sum_jc_jX^j=\prod_n(X-4\kappa_n^2)$ moves nothing. That combination is to the record what $p^2+\omega^2$ is to the sine:

| | the sine, Eqs. 6–7 | the record, Eq. 34 |
|---|---|---|
| the law (leaves it as it is) | $p^2+\omega^2$ | $\sum_jc_j\,\partial/\partial a_j$, with roots at $4\kappa_n^2$ |
| its frequencies | $\omega$ | the invariants $\kappa_n$ |
| what moves it along the orbit | the shift | the shift and the first flows |
| the position on the orbit | $s$ | the places $s_n$ |
| numbers in all | 3 | $2N$ |

For one structure it is the travelling wave of KdV, the flow undone by a shift at $4\kappa^2$. So your "mirror in the sense of Lie" is exact here, and it gives the higher flows a role after all: not something to compute, but the law of the record. I added it to *Solitons* (lines 538–542). And your criterion, the least number of concepts that undone give the mirror, is $N$, which the evidence already counts.

### 20.2 The footprint as a probability (your point 3)

I agree, and the object you describe is already in the theory in three places.

1. **In the first way it is exact.** Eq. 35, $\ell=4D\sum_n\kappa_n\psi_n^2$, says that a record without reflection is the diagonal of the operator $4D\sum_n\kappa_n|\psi_n\rangle\langle\psi_n|$: a mixed state of its own structures, each with a **population**, its $\kappa_n$, and a **footprint**, $\psi_n^2$, which is a probability — the posterior of the frame on that structure. And it is learnable: the loop $\ell=\sum_ng_n\psi_n^2$ of section 15 (`check_hartree_solitons.py`) converges to it. For one structure it is the closure $\ell=g\psi_0^2$.
2. **The convolution.** A footprint is carried by the frame. When the frame is known only through its posterior, the carrying is the average of $e^{s_kQ^k}$ over that posterior — for a shift, a convolution with the posterior of the frame — and when the frame is known it is the delta: your $\int\delta(x-x_0)z(x_0)=z(x)$. This is what the loop already does: on the video the record in the reference frame was computed by convolving each record with the posterior of its frame. It is also the $w(p)$ of the old SI, read against the record by $\sum_pw(p-s)\,z(p)$: the potential $\ell(s)$ *is* the record read through the footprint, and the point of the first way is the footprint that is a delta.
3. **The mask** is what follows when footprints do not overlap: the probabilities become zero and one.

So Eq. 46 is written with footprints that are probabilities and are learned: $\rho_a$ the population of a component, $\bar{\mathbf f}_a$ its footprint over its record in the reference frame, carried by its frame, and the probability that a value of the record is of that component by the rule of Bayes; closure of the footprint = the posterior of the label carried back and averaged; Nishimori as for $q$.

**Two things I am not sure of, to settle with numerics.** (i) In Eq. 46 a component has two functions, its footprint (where it is) and its record in the reference frame (what it looks like). In the first way they are one, $\psi_n^2$. Whether they should be tied in general I do not know. (ii) Section 3.3 has another probability made from first principles, the normalised square of $\tilde Q^a\bar{\mathbf z}$: where on the record the frame of a concept is read (the edges, for a shift). It has the same support as the footprint of 3.8 and is not the same function. I kept both and said what each is.

### 20.3 What was keyed in, by your points

| your point | where | what |
|---|---|---|
| 2 (theory first) | Section 1, after Eq. 2 | one clause: what the function is made of is concepts, the context being the position of the sample along those not yet known |
| 2 | 3.3, Eq. 11 and lines 253–270 | second line $\bar z_j(\tilde{\mathbf x})=(e^{\tilde x_a\tilde Q^a})_j{}^{j'}\bar z^0_{j'}$: the context is the frame in the concepts not yet known; $\bar{\mathbf z}^0$ held; footprint $w^a=\tilde Q^a\bar{\mathbf z}^0$; $G$, $K$ and Eq. 10 re-read; the square of a footprint as a probability |
| 2 | 3.3, *What is left* (275–286) | first order = sum of footprints; the count and the rule to stop; the numbers of the video |
| 1, 2 | 3.3, *The chain of concepts* (287–297) | trunk, selections, tree, the test |
| 1 | 3.6, *Solitons* (538–542) | Eq. 34 is to a record what Eq. 7 is to the sine; the law |
| 6 | 3.6, profile (around 640), and step 3 of 3.7 | fitted by Eq. 34 only, "with as many structures as the evidence asks for and their $\kappa_n$ and places found in the same loop" |
| 7 | 3.5 (383) | Kac obtained the formula from this same recursion |
| 7 | 3.6 (568) | the closure as the mean field of Hartree for copies of the frame [parisi1990, calogero1975] |
| 7 | 3.6 (655) | two and three products: 0.8% and 0.1% on the curved structure |
| 7 | 3.6, *Following the frame* | Yuille and Coughlan: the road in clutter, the order parameter, the false paths |
| 5 | 3.6 → 3.8 | *Several structures* moved after the density operator; one pointer left in 3.6 |
| 2, 3 | **new Section 3.8, *Mixed states*** (866–960) | *The density operator* (Eq. 43); *Several structures* (Eq. 44, purity, Mézard–Parisi, the record as a mixed state of its structures, the structures of chance); *Labels* (Eq. 45, held over a sample or over a stream); *Parts of a record* (Eq. 46, populations and footprints, the convolution, the closure, things that add and things that hide); *Selections* |
| — | SI S5 | two paragraphs: *What the known concepts leave* (the video), *The density operator* (the three checks) |

The section says of itself: "Apart from the checks that are quoted, it has not been run."

**What I did not do.**
- Section 1 and Eq. 2 keep the context as it was, with the one clause above. Section 2 (the predictor with fixed points) is written on the context, and removing it there is a rewrite of that section. Say if you want it.
- The well of Pöschl and Teller is out of the fits (two places). It remains in *Solitons* as the family in closed form with which a structure is first guessed, and as the name of the soliton with $\nu=1$. With an integer $\nu$ it is a case of Eq. 34 in any event. Say if these should go too.
- Symbols: I wrote $\tilde Q^a$ for the generators not yet known and kept $R^k$ for the new concept that carries the record to the response, as in the present Eq. 11. In your message both were $R$.

### 20.4 On the prior art (your point 4)

I agree on the narrative: what is ours is a system that learns concepts and builds on them, and the model of one section is not what carries it. Two remarks. A reader from vision will know the sprites of Jojic and Frey, and more recently the object-centred models in which each pixel is a mixture over components with a mask, and the capsules of Hinton, where each entity has a pose and a probability of being present and the entities form a tree of parts and wholes. The capsules are the closest thing I know to your tree with frames and probabilities. One sentence that names them, when Section 3.8 has been run, costs nothing and protects the claim. I have not read these for this project; they are on the list below.

### 20.5 What is left to read

*From the old list.* Derrida and Spohn 1988 (the polymer on a tree: the weights of the frozen phase; the publisher blocked my tool, a PDF would do); the list on chaos in the notes, 7b(v); Junk and Lacoin; Offer 2018; Nahum and Jacobsen 2025; Yuille and Coughlan 2000 (the journal version of what is now cited).
*Cited from the record and abstract only, to read.* Calogero and Degasperis 1975 (now cited in 3.6; paywalled, a PDF would do); Kalman 1960; Alspach and Sorenson 1972; Hirschfelder 1960; Epstein and Hirschfelder 1961; Halperin and Lax 1966; Zittartz and Langer 1966.
*New, for Section 3.8.* Jojic and Frey 2001 (sprites); Frey and Jojic 2003; Kannan, Jojic and Frey 2002 (factor analysis after alignment: our "what is left"); the capsules (Hinton and co-workers 2011, 2017, 2018; Kosiorek and co-workers 2019); the object-centred models (MONet, IODINE, slot attention; the review of Greff, van Steenkiste and Schmidhuber on the binding problem). These last I name from memory, not verified.
*No longer needed.* Manakov 1976.

### 20.6 Numerics, when you say so

You wrote: the pure state first, then the mixed. For the pure state I would take, in this order: (1) the first step on the video with the packet in the place of the grid of frames — Gaussian start, then Eq. 37 and Eq. 38 — first on the three frame parameters we have, where the grid gives the answer to compare with, then on six (shifts, rotation, dilation, two shears), where no grid can; (2) the learner of 3.3 run as a loop on the same video: start with the shifts alone, take what is left, find its footprint and its generator, let the evidence say whether it is a concept, stop when nothing stands above the background — it should find the rotation by itself and refuse the dilation; (3) a step with a density of its own (Eq. 42, never run). Then the mixed state: two things with footprints on a toy stream (Eq. 46).

### 20.7 Decisions for you

1. Section 1 and Section 2: leave the context there as it is, or rewrite?
2. Pöschl and Teller: out of *Solitons* too?
3. The order of the numerics in 20.6, and whether to start.

---

## 21. No context, no Section 3.2; the tree with its figure; classification as an observable; two papers read in full (2026-12-04, 17:59–)

**Keyed in.** Before: `archive/games_of_concepts_before_no_context_2026-12-04.tex` (and the `_si` one). Main 31 pages, SI 20, both clean. Removed text is kept in `archive/removed_section_3.2_concepts_and_information_2026-12-04.tex` and `archive/removed_SI_section_information_2026-12-04.tex`.

**The numbers have all moved**, because Section 3.2 and its two equations are gone. Every equation after Eq. 8 is two lower, every subsection of Section 3 after the first is one lower:

| was | is | what |
|---|---|---|
| 3.3 | **3.2** | What a record holds |
| 3.4 | 3.3 | The game |
| 3.5 | 3.4 | The evidence as a concept |
| 3.6 | 3.5 | The first way |
| 3.7 | 3.6 | The game, step by step |
| 3.8 | **3.7** | Mixed states |
| Eq. 11 | **9** | the setting |
| Eq. 12 | 10 | the answer to a new record |
| Eq. 21 | 19 | the operator of the evidence |
| Eq. 26 | 24 | Hellmann–Feynman |
| Eq. 31, 33 | 29, 31 | Lax, KdV |
| **Eq. 34** | **32** | the record without reflection (the solitons) |
| Eq. 35 | 33 | the record as the sum of the squares of its eigenfunctions |
| Eq. 37, 38 | 35, 36 | the frame and the profile of the packet |
| Eq. 42 | 40 | the closure |
| Eq. 43–46 | 41–44 | density operator, Gibbs, kinds, parts of a record |

Eqs. 6 and 7 (the sine) are unchanged. Below I use the new numbers.

### 21.1 The tree, with a figure (your point 2) — KEYED IN, Section 3.2, lines 204–266, Fig. 2

Section 3.2 is now in this order: the sentence of Michelangelo; *Three kinds of concept* (the classification moved up from the end of the mixed states, in the words of quantum mechanics: a symmetry = unitary; with an inverse = invertible and not unitary, "and so is the operator of the evidence"; losing information = a **selection**, a measurement, whose outcome is what was selected; and what data each kind asks for); *The setting* (Eq. 9); *The tree of concepts* with **trunk**, **branching** and **leaf** in bold; *What is left, and when to stop*; *One more concept*. The old lines 287–301 are merged into these.

**Fig. 2** (`fig_tree.pdf`, script `theory_figures/make_fig_tree.py`): the record at the top; the trunk in blue with the two reversible kinds, down to "held record + background"; a first selection "which thing" in orange, to "the cat" and "the car"; under each, its own frame (blue again) and two further selections, ending on leaves (a label; a few numbers). Two notes in grey: a label told = one branch, a pure state; not told = summed over, a mixed state. It is a schematic with your example; say if you want another example or another layout.

One sentence I added to the tree because it is what makes the order of the tree necessary and not a choice: "A response that does not depend on the frames is a function of what the trunk leaves, which is why in Eq. 9 the response is tied to the record through $\bar{\mathbf z}$."

### 21.2 Classification as the measurement of an observable (your point 4) — my view, and one paragraph KEYED IN (3.7, *Classification*, lines 912–922; easy to remove)

Yes, with the roles kept apart: there are two operators, as in quantum mechanics.

- **The observable** is the concept that classifies: $C=\sum_cc\,P_c$, $P_c$ the projector on the kind $c$. Its **eigenvalues are the labels**. This is your point, and it is exact: when the kind is held along the stream, the operator of the evidence in the space of the frame and of the kind together does not mix the kinds, so $C$ commutes with it — a conserved quantity, as an observable that commutes with the Hamiltonian.
- **The density operator** is not what gives the label; it is the **state** in which the observable is measured. It gives the *probabilities* of the labels: $p(c\,|\,\text{records})=\mathrm{Tr}(\rho P_c)$, which is the weight $w_c$ of Section 3.7, the evidence of that kind. So "the density matrix is the operator that gives the label" I would put as: the observable gives the labels, the density operator gives their probabilities.
- **Eq. 10 is the formula of the expectation value.** The answer to a new record is $\hat F_o=\mathrm{Tr}(\rho A_o)$ with $A_o=(e^{s_kR^k})_o{}^j\bar z_j$. So the split of the paper is that of quantum mechanics: **training learns the observable, practice learns the state.**
- **Which observables can classify.** A classification that does not depend on the pose must commute with the known concepts: it is a function of their invariants. In quantum mechanics this is how states are labelled, by the eigenvalues of the operators that commute with the symmetry. And in the first way we have these operators in hand: the eigenvalues of $\mathcal L=Dp^2+\ell$, the $\kappa_n$ of Eq. 32, do not change when the record moves along its orbits (Eq. 29) and they label the record up to the places of its structures. There the record classifies itself by its spectrum. So your sentence "the label is the eigenvalue of an operator" is literally true in Section 3.5, with the operator built from the record.

**One caution**, which comes from a paper read today (Nahum and Jacobsen, 21.5): for a classical system a measurement updates what we know and does nothing to the system; in quantum mechanics it acts on the state. Our selections are of the first kind. The structure (projectors, probabilities as traces, a mixed state before the outcome is told) is the same; the word "measurement" should not be read as more than that. I kept "selection" as our word and "measurement" as its name in quantum mechanics.

### 21.3 "Footprint", the context and Section 3.2 (your points 5 and 6) — KEYED IN

- **Footprint**: the word is gone from the main text. In 3.7 a structure has "a population, its $\kappa_n$, and a probability, $\psi_n^2$"; a component has a population $\rho_a$ and "its probability over the values of its record in the reference frame", $\bar{\mathbf p}_a$ (was $\bar{\mathbf f}_a$). The paragraph on $w_i{}^a$ in the old 3.3 is removed.
- **Context**: the word is gone from the main text (0 occurrences). Section 1: Eq. 1 is "the true value of the function at the sample" plus an error, Eq. 2 "the true value of the record" plus the background. I kept the symbol $\tilde{\mathbf x}$, without a name: "it changes from one sample to the next in a number $N$ of ways, $\tilde{\mathbf x}(t)$ … which are not observed", and Section 3.2 says what they are, the frames of the sample in the concepts not yet known. Section 2: "the input is what a model has made of the records"; "works on an input of more components". The notation table: $a,b,c,d$ are "the components of an input, and the concepts not yet known".
- **Section 3.2 (Concepts and information)** is removed with its two equations (the three metrics, the signal-to-noise ratios), and with it the section of the SI that derived them. Nothing else in the paper used them once the three kinds are defined as in quantum mechanics. One sentence in 3.4 that referred to it now stands alone ("on the probability of the frame the factor of the record is a gain and the diffusion is a loss").
- **What I think.** I agree with all three. The one thing lost with Section 3.2 is the statement that the information of the records on a frame is a metric, the curvature of the record; it survives where it is used, in the packet (the curvature of the record averaged over the packet sets its width, Eq. 35).
- **Not done:** the SI still has the word "context" in ten places, in the descriptions of the tests of November (a context of random sign that multiplies a record). They describe what those scripts did. To be cleaned when the SI is revised; say if you want it now.
- On "chain of concepts" against "chain of thoughts": I have not written it into the text. It belongs in the abstract or the conclusions, when we write them; the tree of Fig. 2 is the picture for it.

### 21.4 Pöschl and Teller (your point 7) — removed everywhere

I agree. With an integer $\nu$ the well is Eq. 32 with $\nu$ structures at one place, so nothing is lost; with $\nu$ not an integer it reflects and is not of the family. Out of *Solitons*, of the closure of the potential ("the well … with $\nu=1$" was only a name for the soliton), and of the sentence on the record with its background. The SI still reports the earlier numerics that used it as a first guess.

### 21.5 Read today

**In full, from your PDFs** (the text of every page; notes in `literature_evidence_operator.md`, sections 2c and 3f):

*Calogero and Degasperis 1975.* $N$ bosons on a line with an attractive delta. Exact: $E_N=-\frac1{48}g^2N(N^2-1)$, the density tends to $\frac18gN^2/\cosh^2(\frac14gNx)$. Hartree: the stationary nonlinear Schrödinger equation, solution $(\frac18gN)^{1/2}/\cosh(\frac14gNx)$, and $E^H=E_N\,N/(N+1)$ with the motion of the centre taken out, $E_N(N-1)/(N+1)$ without. "All Hartree results coincide with the exact ones in the limit of large $N$ … while they may be quite off the mark for small $N$", which they trace to the Hartree function not being invariant under translations. *For us.* (i) What I had cited from the abstract is right, and the sentence in 3.5 now ends "and they agree when the copies are many". (ii) The copies are the replicas of the evidence. Many replicas = the large values of the evidence, the tail: there the closure "potential proportional to the posterior" and its soliton are exact. The typical evidence is the limit of no replicas, the other end, where Hartree is at its worst. So the soliton of the closure describes how a background gives a *large* evidence, not what a background typically does — which is how the text uses it. (iii) Their remark on translations is ours on the frame: the packet has a place and the exact state has none; the evidence leaves the place free.

*Derrida and Spohn 1988.* The polymer on a tree. The generating function of the evidence, $G_t(x)=\langle\exp(-e^{-\beta x}Z)\rangle$, obeys the equation of Kolmogorov, Petrovsky and Piscounov, $\partial_tG=D\partial_x^2G+\lambda(G^2-G)$ (3.6). It has travelling waves; **the speed of the front is the evidence for each sample** (5.4), $c(\beta)=1/\beta+\beta/2$ below $\beta_c=\sqrt2$, and above $\beta_c$ the front moves at the least speed: the free energy freezes. The shape of the front is the law of the fluctuations of the logarithm of the evidence, which stay of order one. In the frozen phase the sum over paths is "essentially a finite sum", and two paths drawn from the posterior have an overlap that is **either zero or one**: one with probability $1-\beta_c/\beta$ (6.19). With a step that changes along the path any overlap is obtained (Section 7). *For us.* (i) The tree is the limit of many frame parameters: the same one generation of states as Mézard and Parisi at large $N$, and the average purity is here $1-\beta_c/\beta$. Added to 3.7 beside theirs. (ii) Overlap zero or one is the mixed state in its plainest form: two draws from the posterior are on the same packet or on different ones, nothing between. (iii) A second place, after our soliton, where the evidence is carried by a wave of permanent form in a nonlinear equation; and Bramson's proof reads that equation as a Schrödinger equation in imaginary time whose potential is fixed by its own solution (their 4.5) — the same loop as our closure. I have not used (iii) in the text.

**Through the fetch tool** (digests; the limits are stated):

*Junk and Lacoin.* Record and abstract, and the statement of the result. Strong disorder and very strong disorder are the same thing: when the normalised partition function goes to zero it does so exponentially; weak disorder holds at $\beta_c$ itself. Published: Ann. Sci. Éc. Norm. Sup. 59, 827–865 (2026). *For us:* above the threshold a learner fed a background is on paths of chance at once, with no phase in between; nothing to change.

*Nahum and Jacobsen, Phys. Rev. B 112, 235113 (2025).* The first third of the text (100 000 of 311 000 characters). The measurement of a classical system as Bayesian inference; replicas with the limit $N\to1$ where disorder has $N\to0$; "while quantum measurements have an 'objective' effect on the wavefunction, classical measurements only update our subjective knowledge of the system"; three readings of the conditioned ensemble (inference, a partial quench, a block-spin transformation); invariance of the measurement under a group gives the replicas a symmetry each, covariance one for all. *For us:* the caution of 21.2; and the distinction invariance/covariance is ours between a classification that does not depend on the pose and one that follows it. The rest of the paper is not read.

*Offer 2018* ("Phase transition in Bayesian tracking in clutter", FUSION 2018, 2129–2136): the record only; the proceedings are not open. *Yuille and Coughlan 2000* (IEEE PAMI 22(2), 160–173): record and abstract only; the conference paper of 1999, which is the one cited, was read on the 3rd.

### 21.6 The plan (your point 8)

I agree: read and improve the theory first, numerics after. The old list is done as far as I can reach it. Next, in your order:

*Cited from memory or from the abstract — I need the PDFs, they are behind paywalls:* Kalman 1960; Alspach and Sorenson 1972; Hirschfelder 1960; Epstein and Hirschfelder 1961; Halperin and Lax 1966; Zittartz and Langer 1966; and, from the old list, Offer 2018 and Yuille and Coughlan 2000.
*New, for the mixed states and the tree — most are open and I can fetch them:* Jojic and Frey 2001; Frey and Jojic 2003; Kannan, Jojic and Frey 2002; the capsules; the object-centred models; the rest of Nahum and Jacobsen (their formalism for the measurement of a classical process is our stream).

**Questions that the reading and today's changes leave open, for the brainstorm.**
1. *From the labels to the observable.* 21.2 says a classification that ignores the pose is a function of the invariants. In the first way with one frame parameter the invariants are the $\kappa_n$. With several frame parameters we have the packet but no list of invariants beyond the evidence itself. What does a learner classify with there?
2. *The probability of a component and its record* (20.2): one function, as in the first way, or two?
3. *The tree and the order of the selections.* Selections that do not commute give different trees from the same record. Is there a best order, and does the evidence say it?
4. *Derrida and Spohn's Section 7*: a step that changes along the path gives a hierarchy of clusters of paths. Is that the tree of Fig. 2 seen in the space of the frames?

---

## 22. Two models of probability, or two rules? The symbol $\tilde x$ removed; the reading for the mixed states (2026-12-04, 18:27–)

### 22.1 Keyed in

$\tilde{\mathbf x}$ is out of every equation of the main text (before: `archive/games_of_concepts_before_no_tilde_x_2026-12-04.tex`; 31 pages, clean; no number moved).
- Eq. 1: $F_o(t)=\tilde F_o(t)+\eta_o(t)$, Eq. 2: $z_i(t)=\tilde z_i(t)+e_i(t)$, the tilde now marking the true value. The text after Eq. 2: the true record "changes from one sample to the next in a number $N$ of ways … which are not observed", and "the $N$ ways are the positions of the sample along [the concepts]".
- Eq. 9: $z_i(t)=(e^{s_k(t)Q^k})_i{}^j\bar z_j(t)+e_i(t)$, $F_o(t)=(e^{s_k(t)R^k})_o{}^j\bar z_j(t)+\eta_o(t)$, $\bar z_j(t)=(e^{\tilde s_a(t)\tilde Q^a})_j{}^{j'}\bar z^0_{j'}$: the frames in the concepts not yet known are $\tilde s_a(t)$, with the same tilde as their generators.
- The two other places ($\bar{\mathbf z}-\bar{\mathbf z}^0=\tilde s_a\tilde Q^a\bar{\mathbf z}^0$ in 3.2 and in 3.7) follow.
The SI still has the symbol in eight places, with the word "context", in the descriptions of the November tests.

### 22.2 Your thought: is Eq. 10 not general, and does a concept bring its own model of probability?

I went through it carefully, because it decides how 3.2 is to be rewritten. My answer has three parts: one place where I think the premise is not right, one where your instinct is right and goes deeper than I had put it, and why it is not a coincidence.

**(a) Eq. 10 and $\mathrm{Tr}(\rho A)$ are the same formula, not two models.** Eq. 10 is $\hat F_o=\int d\mathbf s\,d\bar{\mathbf z}\;p(\bar{\mathbf z},\mathbf s|\mathbf z)\,(e^{s_kR^k})_o{}^j\bar z_j$. The integral over $\bar{\mathbf z}$ already holds the kinds (its density $\bar p$ can be a sum over kinds), and $p(\bar{\mathbf z},\mathbf s|\mathbf z)$ is the diagonal of the density operator in the space of the frame and of the kind. So when the response is a function of where the frame is and of which kind the record is, $\mathrm{Tr}(\rho A)$ *is* Eq. 10, written with a trace. No classification concept was added between the two; the label was inside $\bar{\mathbf z}$ from the start. What I wrote at line 919, "has the same form", was meant in this sense and I should have said "is the same".

**Where Eq. 10 is in fact not general** is elsewhere, and it is worth having: a response about *how the frame moves* (in Fig. 2, the leaf "which way it moves"). That is a function of two consecutive frames. It needs the posterior of pairs of frames, which is the part of $\rho_t$ off the diagonal, and Eq. 10, written for one record, does not hold it. So the trace is the general form, and Eq. 10 is its case for responses that depend on the frame and the kind at one sample. (The paper of Nahum and Jacobsen read today makes the matching remark: in a classical problem what is measured is always diagonal in the basis of the configurations; here the configuration is the path of the frame, not the frame at one sample.)

**(b) Your instinct is right one level down: there are two things, but they are two rules, not two models, and both are in every equation we have.**
- What is **told** multiplies. The records along a stream, and the labels of training: each brings a factor, and the factors are multiplied in order.
- What is **not told** is summed. The step of the frame, the frame, the kind, to which thing a value belongs.

Look at Eq. 19, the operator of the evidence, with this in mind: $\mathcal T_t=e^{\ell}\,\langle e^{-\xi_kp_k}\rangle$. The first factor is a product with what the record says: told. The second is a sum over a step that is not told. So the theory of the pure state already uses both rules; it is not the model of the reversible concepts alone. And Eqs. 42–44 differ from Eqs. 19–21 only in *what* is summed: there a step of the frame, here a label. That is why the text says of Eq. 19 that "the factor of the record is a gain and the diffusion is a loss".

So I would not divide as "one model for unitary and invertible concepts, one for those that lose information". I would divide as:

| | told | not told |
|---|---|---|
| **rule** | product | sum |
| **the amount of a reversible concept** (a frame, a step) | a frame given (a record already aligned) | Eq. 19: summed with the step, an operator with generators |
| **the outcome of a selection** (a kind, a part) | a label of training: one branch | Eqs. 43–44: summed, a mixed state |

Each kind of concept enters through both rules, according to whether its amount or its outcome is told. This also corrects something I had let stand: pure and mixed is not reversible against irreversible, it is told against not told. A selection whose label is told leaves the state pure. Fig. 2 says it in its two grey notes.

**What is then really different between the two kinds of concept** is not the rule but what is summed over. A frame is continuous and has a composition law: summing over it gives an operator with generators, and everything of Sections 3.4 and 3.5 follows (the equation of Lax, the invariants, the packet). A label has no such law: summing over it is a plain sum. And the data each needs: the generator of a reversible concept is learned from records, because records supply both ends of the pair; of a selection the records alone give the components but not their names, which is why a label is needed.

**(c) It is not a coincidence, and I think there is nothing else.** The product and the sum are the two rules of probability; any consistent calculus of plausibility reduces to them (the theorem of Cox, as I recall it). Quantum mechanics has the same two because it is the same calculus for amplitudes: what happens in succession multiplies, alternatives add (Feynman's rules), and in von Neumann's account there are two processes and only two, the reversible evolution and the measurement, with the result (as I recall it, from Stinespring) that every operation is a reversible one on a larger space followed by discarding a part. So "learn from records, or learn from labels" are not two things that people happened to find. They are what there is. Your sentence "nobody has ever looked into anything else" has a reason: within probability there is nothing else to look into. I state these three as I remember them; none was checked today.

**(d) For the later rewriting of 3.2.** The tree can carry it from the start, as you propose, in this form: *along the trunk and down a branch things multiply; at a branching things add; a label told removes a sum.* The evidence of a record is then one expression for the whole tree, sums of products, and computing it is our operator. Two consequences to state there. First, the difference with those who first find the symmetries and then classify with fixed points: here aligning and classifying are terms of one evidence, made largest together (and Section 3.6 shows the order of the two still matters for the loop). Second, an honest note on what exists: a tree whose nodes are of two kinds, a composition and a choice among alternatives, is the And–Or graph of Zhu and Mumford's grammar of images (22.3). What is not there is the operator for the sums over frames, the evidence as the one quantity, and the learning of the generators.

### 22.3 Read today, for the mixed states and the tree (through the fetch tool; digests)

**Our Eq. 44 is the pixel likelihood of two known models.** I should say this plainly.
- *Kosiorek, Sabour, Teh and Hinton, "Stacked capsule autoencoders" (2019).* Each part has a template with an alpha channel, a pose of six numbers (an affine frame) and a presence; a pixel is a mixture over the warped templates with weights proportional to presence times the warped alpha channel. That is Eq. 44 term by term: presence = our population $\rho_a$, alpha channel = our probability $\bar{\mathbf p}_a$, colour template = our record $\bar{\mathbf z}_a$, pose = our frame. A second stage explains the poses of the parts as a mixture over objects, each with its own pose, the pose of a part being the product of the pose of the object and of a relation of the part to the object that does not depend on the viewpoint: a tree with a frame at each node, frames composing along it. Trained without labels; classes come from clusters of the presences, named afterwards. Stated limits: no model of backgrounds; one object at a time; inference by encoders, with nothing passed down from objects to parts.
- *Greff and co-workers, "Multi-object representation learning with iterative variational inference" (2019).* $p(\mathbf x|\mathbf z)=\prod_i\sum_km_{ik}\,\mathcal N(x_i;\mu_{ik},\sigma^2)$, the masks normalised over the slots at each pixel, "the probability that pixel $i$ belongs to slot $k$". The posterior has many modes because the slots can be permuted; inference is iterative, the slots tied to each other only through the image ("explaining away"). For sequences they note that nothing of the motion of an object is in its representation.
- *Locatello and co-workers, "Object-centric learning with slot attention" (2020).* The same mixture in the decoder; in the encoder, attention normalised over the slots, which the authors relate to a soft $k$-means. Slots do not specialise to a kind.
- *Sabour, Frosst and Hinton, "Dynamic routing between capsules" (2017).* A capsule holds the pose of an entity and the probability that it is there; each capsule chooses a parent, which makes a parse tree; trained with labels. Stated assumption: at most one instance of a kind at each place.
- *Jojic and Frey, flexible sprites (2001)*: not found open; from the patent text of the same authors and from Williams and Titsias: each layer an appearance and a mask, both transformed, composed over a background "panorama" (our scene), learned by a variational form of expectation and maximisation.
- *Kannan, Jojic and Frey (2002).* Large transformations by a discrete latent transformation, small ones by the factors of a factor analyser, "a linearized transformation manifold". This is our "what is left is, to the first order, a sum of generators acting on the record", known since then.
- *Zhu and Mumford, "A stochastic grammar of images" (2006)*: abstract only. An And–Or graph; a parse of an image is the graph after the choices at the Or nodes.
- *Nahum and Jacobsen*, the rest (to 300 000 of 311 000 characters): their formalism for a measured classical process is a field theory with replicas, with no forward and backward factors; nothing to take for the stream. "Measurements are necessarily of classical observables", diagonal in the basis of the configurations.

**What this changes.** (1) Eq. 44 is not new as a formula; in 3.7 it should be attributed when the section is revised. (2) What these models do not have, and we do: the frame as a variable with a step and an operator along a stream; the evidence as the one quantity that also counts the components and the concepts; the closure with its fixed point; the invariants; a profile that is not a neural decoder. (3) What they have and we have not run: any of it on data. (4) Their stated limits are our open points — backgrounds (ours is a model of the background), the order of hiding, the permutation of the components (our "gauge").

### 22.4 Proposals (nothing keyed in beyond 22.1)

1. In *Classification* (3.7): "has the same form" → "is the same, written as a trace", and one sentence that a response about how the frame moves is a function of two consecutive frames and needs the part of $\rho_t$ off the diagonal.
2. In *Parts of a record* (3.7): attribute Eq. 44 (Kosiorek et al.; Greff et al.; Jojic and Frey).
3. Later, with the rewriting of 3.2: the two rules on the tree (22.2 d), with Zhu and Mumford cited for the And–Or graph.

### 22.5 Left to read

Needing PDFs: Kalman 1960; Alspach and Sorenson 1972; Hirschfelder 1960; Epstein and Hirschfelder 1961; Halperin and Lax 1966; Zittartz and Langer 1966; Offer 2018; Yuille and Coughlan 2000; Jojic and Frey 2001; Frey and Jojic 2003 (the open copy now asks for a login); Zhu and Mumford 2006 (the full text). For 22.2 (c), if we state it in the paper: Cox 1946, von Neumann 1932 (the two processes), Stinespring 1955 — all from memory today.

---

## 23. Is the context the same? The evidence for the attribution of Eq. 44 and for the tree (2026-12-04, 20:09–)

Your decisions: change 1 yes; change 2 (attribute Eq. 44) no, unless the context is shown to be the same; change 3 (the two rules on the tree, with the And–Or graph) more
evidence needed. Your test for "the same context": a frame with a step and an operator along the stream.

### 23.1 Keyed in

*Classification* (3.7, lines 919–924): "is the same, written as a trace", with the kind held in $\bar{\mathbf z}$ and the posterior of Eq. 10 the diagonal of $\rho$; and one
sentence: a response about how the frame moves is a function of two consecutive frames and needs the elements of $\rho_t$ off the diagonal, $\pi_t$ at one frame and $\beta_t$ at
another, joined by the step. Before: `archive/games_of_concepts_before_trace_sentence_2026-12-04.tex`. 31 pages, clean.

### 23.2 Point 2: I withdraw the proposal to attribute Eq. 44

I applied your test to every work with a mixture over the values of a record that I could read.

| work | mixture with a probability over the record | frame | step of the frame | operator along the stream |
|---|---|---|---|---|
| Williams & Titsias 2004 | yes, "we sometimes refer to $\pi$ as a mask" | discrete translations, given | none; "does not require a video sequence" | none |
| Jojic & Frey 2001 (through Titsias & Williams) | yes (layers, transparency) | discrete, given | none; "can work on unordered sets of images" | none |
| Titsias & Williams, video | yes | discrete, given | a search near the last transformation, no probability | none |
| Kosiorek et al. 2019 (capsules) | yes | affine, by an encoder | none (single images) | none |
| Greff et al. 2019; Locatello et al. 2020 | yes | none explicit | none | none |
| Kosiorek et al. 2018 (SQAIR) | no (objects are added) | scale and shift | a Gaussian from a recurrent network | forward only; the evidence only bounded |
| Kossen et al. 2020 (STOVE) | no (rectangles) | position, size, velocity | a Gaussian from a network | a filter, forward only; the evidence only bounded |

No work has the mixture together with a frame that has a step and an operator along the stream. By your test the context is different, and I agree with the conclusion. I add what I
should have said the first time: the formula is a finite mixture, older than all of these works and than quantum mechanics (Pearson, 1894, as I recall), so none of them is its source
either. My sentence "a matter of honesty toward a referee" was too strong: it would have been honest only if we took the equation from them, and we did not.

**Two things that follow from your own rule, for your decision.**
1. "We cite where we took these equations from." Section 3.7 at present cites no source for the density operator. If the rule is to be followed, Eq. 41 needs one: von Neumann
(1927; the book of 1932), and Landau (1927) — both from memory, to verify.
2. **The same test, applied honestly, finds one work on the other side of it — not for Eq. 44 but for Sections 3.3–3.4.** The transformed hidden Markov model of Jojic, Petrovic,
Frey and Huang (CVPR 2000; read today in the companion paper of Frey and Jojic, UAI 2000):
   - the hidden state is the class and the transformation together;
   - the transition is $p(c_t|c_{t-1})\,p(m(\ell_t,\ell_{t-1}))$, with $m$ the *relative* motion: a step of the frame that depends only on the difference, with its distribution
     learned from the video;
   - inference is forward and backward along the video ("the forward-backward estimation of the state sequence forces the motion to continue"); learning is expectation and
     maximisation;
   - the set of transformations is a list given beforehand, on a grid; the cost "scales exponentially with the number of dimensions in the transformation manifold" (their words).

   This is a frame with a step and a forward and backward pass along a stream: the discrete form of our Eqs. 17–19. What it does not have is everything the paper is about — the
   operator $e^{\ell}e^{Dp^2}$ with generators, the limit of small steps, the Lax pair and the invariants, the closure, the packet for the many frame parameters where they say the
   cost explodes, and above all the learning of the concept itself (their transformations are given). We already cite Baum and Welch at line 730 for the algorithm. By your test I
   think this one deserves a sentence there, and I would not want a referee to find it before we name it. The decision is yours.

### 23.3 Point 3: the evidence on the two rules and the tree

**The two rules as a way to compute an evidence on a tree are established, under three names.**
- *Poon and Domingos, sum-product networks (2011), read:* a rooted graph of sums and products; "we can view each sum node as the result of summing out an implicit hidden
  variable"; a product node is a decomposition; a complete and consistent network computes the partition function and all marginals exactly; "probabilistic context-free grammars
  … can be straightforwardly implemented as decomposable SPNs, with non-terminal nodes corresponding to sums … and productions corresponding to products"; the most probable state
  by replacing sums with maxima. Symmetries "can also be incorporated into the architecture, although we do not pursue this".
- *Dechter and Mateescu, AND/OR search spaces (2007), through Gogate and Dechter:* "the OR states represent alternative assignments", the AND states "independent subproblems,
  all of which need be solved"; the probability of the evidence is computed from the leaves to the root, a weighted sum at an OR node and a product at an AND node.
- *Zhu and Mumford (2006), Chapter 1 only (the publisher's extract):* an And node "represents a decomposition of an entity into its parts", an Or node is a "switch" between
  alternatives, a parse of an image is the graph after the choices. The And–Or graph is Pearl's, from heuristic search, used "for a very different purpose". Learned from images
  parsed by hand; of the learning of the structure itself, "the current literature has not made significant progress in this part". Chapters 6–7, with the probability, not read.

**The closest in spirit to our loop.** *Zhu, Chen and Yuille (NIPS 2006), read:* one Or node over the aspects of an object, parts as triplets of features with geometric
properties "independent of the scale and rotation"; the structure is *learned without labels*, starting from "all the data is generated by the background model", proposing a
part, fitting, and accepting it if the likelihood gains more than a threshold. That is "start from the background and count by the evidence". Single images; the invariance is
built in by hand, not learned; no frame with a step.

**(c) of section 22.2, checked.**
- *Cox* (through Van Horn's guide, read): any system of plausible reasoning that meets the requirements is "isomorphic to probability theory", with the product rule and the sum
  rule. Conditions I had left out: plausibility is a single real number; a requirement of density that fails on finite domains (Halpern's counterexample); theories that give up
  the single number (belief functions) escape it. So "there is nothing else" holds *given one real number for a plausibility*, not unconditionally. The volume of Cox's paper in
  the American Journal of Physics is 14 in my memory and 17 in the list as I received it: to verify before citing.
- *von Neumann* (secondary sources, read): "two fundamentally different types" of change, the measurement (his process 1) and the evolution in time (process 2), p. 351 of the
  English edition. As I recalled.
- *Stinespring:* not checked.

**What I conclude for the later rewriting of 3.2.** Two separate things:
1. *The tree of concepts* (a trunk of reversible concepts each with a frame, then selections) is not the And–Or graph by your test: a grammar of parts learned from parsed
   images, with no frames as variables with a step, is another setting. No citation is owed for Fig. 2.
2. *The remark that the evidence of the tree is one expression of sums and products* is, by the same test, the setting of the sum-product network: an evidence computed exactly
   on a tree of mixtures and decompositions. If we write that remark, one reference belongs there (Poon and Domingos; Cox for why there are two rules). If we do not write it,
   nothing is owed.
I have not read enough of Zhu and Mumford to say more than this about them; the full text is needed (Chapters 6–7).

### 23.4 Proposals (nothing keyed in beyond 23.1)

1. Eq. 44: no attribution (withdrawn).
2. A source for the density operator in 3.7 (von Neumann; Landau), following your rule.
3. One sentence at line 730, where Baum and Welch are cited: the transformed hidden Markov model as the case of a frame on a grid of given transformations.
4. Later, with 3.2: decide whether the remark on sums and products is written; if so, with Poon and Domingos, and Cox.

### 23.5 Left to read

PDFs needed: Jojic, Petrovic, Frey and Huang, CVPR 2000 (the transformed hidden Markov model itself); Petrovic et al. 2003; Zhu and Mumford 2006 in full; Jojic and Frey 2001;
Frey and Jojic 2003; and the earlier list (Kalman 1960; Alspach and Sorenson 1972; Hirschfelder 1960; Epstein and Hirschfelder 1961; Halperin and Lax 1966; Zittartz and Langer
1966; Offer 2018; Yuille and Coughlan 2000). To verify if cited: Cox 1946; von Neumann 1927/1932; Landau 1927; Pearson 1894.

---

## 24. Sources for the equations; who solves the same problem with a similar model (2026-12-04, 20:29–)

Your rule, as I now apply it. No equation of the paper is original: they are Bayes, quantum mechanics, the solitons, the spin glasses, Nishimori, the density operator, and each is
cited to its source. A later work with a similar equation in another problem is not cited. A work is cited **if it solves the same problem with a similar model**, even a coarser one.
The transformed hidden Markov model has no generators, invariants or closure: no citation at line 730 (nothing done there).

### 24.1 Keyed in (before: `archive/games_of_concepts_before_sources_bayes_density_2026-12-04.tex`; 31 pages, clean)

- **Eq. 17, line 322:** "the rules of probability, that of Bayes for the composition of probabilities [Bayes 1763], give, for the next sample,".
- **Section 3.7, line 831:** "The equations of this section are those of the density operator of quantum mechanics [von Neumann 1927; Landau 1927], read for the frames."
- The three references are verified as records (Phil. Trans. 53, 370–418; Göttinger Nachrichten 1927, 245–272; Z. Phys. 45, 430–441); none was read.
- `references.bib`: five keys were entered twice (`miao2007`, `culpepper2009`, `sohldickstein2010`, `dehmamy2021`, `yang2023`); the shorter copies are removed (before:
  `archive/references_before_dedupe_2026-12-04.bib`).

**One gap under the same rule, not keyed in.** The closure (Eq. 40) is cited at line 743 to Iba and to Zdeborová and Krzakala, not to Nishimori himself. His paper is
Prog. Theor. Phys. 66, 1169–1181 (1981) (record verified today; J. Phys. C 13, 4071 (1980) as listed by others). I propose to add it there.

### 24.2 The reading: who learns a concept, with its amount hidden

The problem of the paper, in one line: *the generator of a concept is not known and is learned from records, in each of which the amount of the concept is hidden.* I read
or re-read every work I could reach that says it does this.

| work | generators learned from records | amount of each record | held record learned | step along a stream | background learned | counts by the evidence | invariants |
|---|---|---|---|---|---|---|---|
| Rao & Ruderman 1999 | yes, one, from small amounts | point estimate, Gaussian prior | no (first image of a pair) | no | no | no | no |
| Miao & Rao 2007 (read in full, Nov.) | yes, six at once | Gaussian posterior (linearised), EM | written, then left aside | no | noise covariance in the M-step | no | no |
| Sohl-Dickstein, Wang & Olshausen 2010 | yes, 15 from natural movies | point estimate per pair, no prior | no | no: pairs of frames independent | no | no | no |
| Cohen & Welling 2014 | yes (commuting only) | exact posterior; marginal likelihood in closed form | no | no (pairs) | no | trained on the marginal likelihood | yes: the norms in the irreducible subspaces |
| Chau, Qiu, Chen & Olshausen 2022 | yes (commuting only) | marginalised on a grid | **yes**, a dictionary of shapes | no (single images) | no | no | no |
| Cadieu & Olshausen 2012 | yes, as "phase-shift components" | point estimate over the sequence | features | slowness of amplitudes; phases free | no | no | amplitudes |
| Khan & Storkey 2022 | yes, in the latent space of a network | deterministic path | content, by a network | deterministic, no filter | no | bound | an "energy" |
| Keurti et al. 2023 | yes, in a latent space | **given** (the action) | — | — | no | no | no |
| Dehmamy et al. 2021; Yang et al. 2023 (Nov.) | yes | none inferred | no | no | no | no | no |
| Allingham et al. 2024 | **no** (family specified) | learned distribution | a prototype | no | no | partly | — |
| van der Wilk et al. 2018 | **no** (affine family; its extent learned) | — | — | no | — | **yes**, the marginal likelihood selects the invariance; labels | — |
| Scheres 2012 (cryo-EM) | **no** (rotations) | integrated over, five dimensions | **yes**, the structure, and K of them | no (images independent) | **yes**, from the residuals weighted by the posteriors | no | — |
| Frey & Jojic 2000 (transformed HMM) | **no** (a list) | forward and backward | cluster means | **yes** | variances per pixel | no | — |

**What I conclude, applying your rule.**

1. *One line of work is the same problem with a similar, coarser model: Rao and Ruderman → Miao and Rao → Sohl-Dickstein et al. → Cohen and Welling → Chau et al.* Their
   generative model is $I(x)=e^{xG}I(0)+n$ (Rao and Ruderman, their Eq. 4; with several generators in a footnote): this is the first line of our Eq. 9,
   $z=e^{s_kQ^k}\bar z+e$, with the generator to be learned and the amount hidden. Miao and Rao add the posterior of the amounts and the noise covariance; Cohen and Welling the
   exact posterior, the marginal likelihood and the invariants, for commuting concepts; Chau et al. the held record. None has a step of the frame with its operator, the evidence
   as the one count, the closure, a concept that is not a symmetry, or the tree. By your rule these are cited: *same setting, a coarser version of ours.*
2. **They were cited until 3 December and are not now.** The sentence "To learn the new generators we extend the approach developed in [Rao and Ruderman; Miao and Rao] to
   estimate the generators of…" stood in the old Section 3.8 (*Practice, training, and the answer*), which was removed with 3.8–3.9 on your decision of 2026-12-03, 15:00. The
   citation went out with the section; I find no decision about the citation itself. The manuscript today cites no work that learns a generator.
3. *Not the same problem by your rule:* every work in which the family of transformations is given (Allingham; van der Wilk; Scheres; Frey and Jojic) or the amount is given
   (Keurti). No citation owed. Two of them are worth knowing for the numerics, not for the references: the cryo-EM refinement is our first step with the concept known — a held
   record, frames integrated over, the noise learned from the residuals weighted by the posteriors, several structures — and it runs on real data at scale; van der Wilk et al.
   show the evidence choosing an invariance where the fit alone does not.
4. *Their stated limits are the places where our equations say something.* Sohl-Dickstein et al.: with several operators the model "no longer constitutes a Lie group" and "the
   ordering of the terms in the product must be maintained" (ours: one exponential of the sum, the frame as a point of the group). Chau et al.: the cost of the integral "scales
   exponentially with n" (ours: the packet). Cohen and Welling: commuting groups only, and "a stable maximal invariant" left open (ours: the eigenvalues of $\mathcal L$). Miao and
   Rao: multimodal posteriors left to future work (ours: the mixed state). Rao and Ruderman, Sohl-Dickstein et al.: each pair of frames alone (ours: the step and the stream).

### 24.3 Proposals (nothing keyed in beyond 24.1)

1. **Restore the citation where the model is written**, at Eq. 9 (line 227): one sentence, for instance "The first line, with one known kind of concept and no step, is the
   model from which the generators of a group were first learned from images [Rao and Ruderman 1999; Miao and Rao 2007; Sohl-Dickstein et al. 2010; Cohen and Welling 2014; Chau
   et al. 2022]." Your wording as you prefer.
2. Nishimori's own paper at line 743, beside Iba and Zdeborová–Krzakala.
3. The trimming of the existing citations is yours to do; if useful I can list, for each of the 90 keys now cited, whether it is a source of an equation, a work on the same
   problem, or neither.

### 24.4 Left to read

Reachable and not yet read: Culpepper and Olshausen 2009 in full; Wang, Sohl-Dickstein and Olshausen 2011; Gklezakos and Rao 2017; Memisevic and Hinton 2010; Connor and
Rozell 2020; Quessard et al. 2020; Cohen and Welling 2015. PDFs needed: as in 23.5.

---

## 25. The wave function in two pieces; what is left to read; the PDFs (2026-12-04, 20:49–)

### 25.1 Decisions recorded and keyed in

- **Nishimori himself is cited at the closure** (line 743: "the condition of Nishimori [Nishimori 1981; Iba 1999; Zdeborová and Krzakala 2016]"). Before:
  `archive/games_of_concepts_before_nishimori_cite_2026-12-04.tex`. 31 pages, clean.
- **No citation of the works that learn a generator at Eq. 9** (your decision). They learn a transformation as a matrix and then classify with fixed points: another problem;
  Eq. 9 is for any record, not for images. They come back when we study the learning of $R$: there the question is who *computes the operator from the data*, **the operator and
  not its matrix**, and the search has to be widened then. The references stay in `references.bib` and in the notes (sections 5j, 24.2) for that time.

### 25.2 Your question: the wave function is made of two pieces

Yes, and the description can be built. It comes out in three levels, each one known under a name, and the check `theory_figures/check_two_pieces.py` confirms each formula.

**Level 1. A record that is held: two representations of one wave function.**
The operator of the evidence $\mathcal T=e^{\ell}K$ ($K$ the step) is not symmetric. It is symmetric *in the metric* $e^{-\ell}$:
$$\mathcal T^{\dagger}\,e^{-\ell}=e^{-\ell}\,\mathcal T .$$
So its eigenvalues are real, and its eigenfunctions to the right and to the left are two different sets, biorthogonal to each other:
$$\phi_\alpha=e^{+\ell/2}\psi_\alpha,\qquad \chi_\alpha=e^{-\ell/2}\psi_\alpha,\qquad \langle\chi_\alpha|\phi_\beta\rangle=\delta_{\alpha\beta},$$
with $\psi_\alpha$ the eigenfunctions of the symmetric $\mathcal S$ of Eq. 21. Far from both ends $\pi\to\phi_0$ and $\beta\to\chi_0$, and the posterior is their product
$\phi_0\chi_0=\psi_0^2$. This is your "biorthogonal structure", exactly: it is the *biorthogonal quantum mechanics* of Brody (read today), which is ordinary quantum mechanics with
a metric; the passage from $\mathcal T$ to $\mathcal S$ in the manuscript is the change of representation that removes the metric. In Brody's words the bra is "associated" to the
ket: one state, written twice. His density matrix is $\sum\rho_{nm}|\phi_n\rangle\langle\chi_m|$ and his thermal state $e^{-\beta K}/\mathrm{tr}$: our Eq. 42 before symmetrising.
*Check:* $|\mathcal T^\dagger\eta-\eta\mathcal T|/|\mathcal T|=2\times10^{-16}$; the spectra of $\mathcal T$ and $\mathcal S$ agree to six figures; biorthogonality to $10^{-15}$;
$\pi\beta=\psi_0^2$ to $10^{-17}$.

**Level 2. Records that change: two pieces that are really two, and still a pure state.**
The metric $e^{-\ell_t}$ now changes at every sample, and no single change of representation removes it. The bra is no longer the associate of the ket: $\pi_t$ is fixed by
the past and $\beta_t$ by the future. (Brody treats only an operator that does not depend on time.) This is the pair of Schrödinger's paper of 1931 and the state between two
measurements of Aharonov, Bergmann and Lebowitz, both already cited. The natural variables are an amplitude and a phase, as for a complex wave function, with the phase real:
$$\pi=\psi\,e^{+\sigma},\qquad \beta=\psi\,e^{-\sigma},\qquad \psi^2=\pi\beta\ \text{(the posterior)},\qquad \sigma=\tfrac12\ln\frac{\pi}{\beta}.$$
In the limit of small samples ($\partial_\tau\pi=\mathcal L\pi$, $-\partial_\tau\beta=\mathcal L\beta$, $\mathcal L=D^{kl}p_kp_l+\ell$) the two equations become
$$\partial_\tau\psi^2=\partial_k\!\big(2D^{kl}\psi^2\,\partial_l\sigma\big),\qquad
\partial_\tau\sigma=D^{kl}\partial_k\sigma\,\partial_l\sigma+\ell+\frac{D^{kl}\partial_k\partial_l\psi}{\psi}.$$
The first is the conservation of probability: the posterior moves with the velocity $v^k=-2D^{kl}\partial_l\sigma$, and **the record does not appear in it**. The second is an
equation of Hamilton and Jacobi for the phase, in which the record is the potential, with one more term made of the amplitude alone (the "quantum potential" of Madelung's form of
the Schrödinger equation; this is that form with $S\to$ a real $\sigma$). So the record acts on the phase, and the phase moves the posterior. *Check, on a record that moves and
changes:* the first equation holds to $4\times10^{-6}$ of $0.2$, the second to $5\times10^{-6}$ of $1.8$; the mean velocity of the posterior is $-0.3136$ by $\langle v\rangle$ and
$-0.3136$ by the motion of its centre.

**The gauge.** $\pi\to e^{g}\pi$, $\beta\to e^{-g}\beta$ changes no probability ($10^{-17}$). To place the record of a sample in $\pi$, in $\beta$, or half in each is such a change:
for a held record, with the record in $\pi$, $\sigma=\ell/2$ up to a constant (to $4\times10^{-14}$), and with half in each $\sigma=0$. Hence a clean statement of the three levels:

| | the state | what is needed |
|---|---|---|
| a record that is held | the phase can be removed: $\sigma=0$, no velocity | one real wave function $\psi_0$ (Sections 3.4–3.5) |
| one stream | the phase cannot be removed; its gradient is the velocity of the frame | a wave function with a phase, $(\psi,\sigma)$: still pure, $\rho^2=\rho$ |
| several structures, kinds, parts | a sum over what is not told | the density operator (Section 3.7) |

So your division holds with one more step in the middle: wave function for the first part, **wave function with a phase for the stream**, density operator for the mixtures. And
Eq. 41, $\rho=|\pi\rangle\langle\beta|/\langle\beta|\pi\rangle$, is the one object that covers the three.

**What it gives that we did not have: the variational principle of the packet, for a stream.** The two equations above are the conditions that
$$\mathcal A[\psi,\sigma]=\int d\tau\!\int d\mathbf s\,\Big[\psi^2\big(\partial_\tau\sigma-D^{kl}\partial_k\sigma\,\partial_l\sigma-\ell\big)+D^{kl}\partial_k\psi\,\partial_l\psi\Big]$$
does not change to first order in $\sigma$ and in $\psi$ (two lines by hand; not yet tested with trial functions). For a held record and $\sigma=0$ it is minus the bound of the
packet, $\langle\ell\rangle-D\!\int|\partial\psi|^2$, summed over the samples. So a packet with a phase — a centre and a width in $\psi$, a velocity and a rate of stretch in
$\sigma$ — put into $\mathcal A$ should give the equations of the frame of the packet *along a stream*, which is the open item "the packet filter along a stream is not derived".
With a Gaussian $\psi$ and a quadratic $\sigma$ it must give back the filter and smoother of Kalman. I have not done this; I propose it as the next piece of theory, before the
numerics of the first step, since the first step on the video needs exactly this.

**Sources, by your rule.** Schrödinger 1931, Aharonov–Bergmann–Lebowitz 1964, Nelson 1966 and Zambrini 1986 are already cited. The amplitude-and-phase form is Madelung's
(Z. Phys. 40, 322, 1927; from memory). The biorthogonal eigenfunctions of an operator that is not symmetric go back, in Brody's account, to Liouville (1838) and Birkhoff (1908).

**Proposal for the manuscript (not keyed in).** A short paragraph in 3.4 after Eq. 21 (the two sets of eigenfunctions and the metric), and one in 3.5 "Records that change"
(the amplitude and the phase, the two equations, the three levels); the variational principle once it has been worked through.

### 25.3 The reading: what is done, what is left

**Spin glasses and the directed polymer.** Read: Kac 1949, Kardar–Parisi–Zhang 1986, Derrida–Spohn 1988, Parisi 1990, Mézard 1990, Mézard–Parisi 1991 (all in full or nearly);
Calogero–Degasperis 1975; Alberts–Khanin–Quastel 2014; Iba 1999; Zdeborová–Krzakala 2016; Nahum–Jacobsen 2025 (all but the last pages); Junk–Lacoin (abstract). Everything I can
reach is read. **Not read, and they are sources we cite or use:** Nishimori 1981; Halperin–Lax 1966 and Zittartz–Langer 1966 (the tail of chance structures); and Kardar 1987,
the bound state of the replicas that Parisi 1990 starts from, which is not yet in the bibliography.

**Read today for 25.2.** Brody, "Biorthogonal quantum mechanics" (arXiv:1308.2609). The first quarter of Duncan's annotated translation of von Neumann's papers of 1927
(arXiv:2406.02149): the statistical operator $U$ with $E(S)=\mathrm{Tr}(SU)$, a pure ensemble $U=P_\varphi$, mixtures as weighted sums; the entropy and the state of Gibbs are in
the third paper, not the second. So Eq. 41 is the second paper (the one now cited) and Eq. 42 is the third, "Thermodynamik quantenmechanischer Gesamtheiten" — to add when 3.7 is
revised. The translation is reachable; I can read the rest.

**Anything interesting?** Three things, in order. (1) The phase: the record acts on $\sigma$, not on the posterior directly, and a held record is the case in which the phase can
be removed. (2) The action $\mathcal A$, which would give the packet along a stream. (3) From the cryo-EM refinement (Scheres 2012, section 24): our first step with the concept
known is run there every day on real data — a held record, frames integrated over, the background learned from the residuals weighted by the posteriors — and it works at a
signal far below the noise. It is the best existing evidence that the first step of the game is sound, and a place to look for what goes wrong in practice (overfitting of the
record near the resolution limit; their fix is two independent halves of the data).

### 25.4 The PDFs, with complete references

**A. Sources of equations that the manuscript cites and I have not read** (first priority).
1. H. Nishimori, "Internal energy, specific heat and correlation function of the bond-random Ising model", Progress of Theoretical Physics 66 (4), 1169–1181 (1981). doi:10.1143/PTP.66.1169
2. B. I. Halperin and M. Lax, "Impurity-band tails in the high-density limit. I. Minimum counting methods", Physical Review 148, 722–740 (1966).
3. J. Zittartz and J. S. Langer, "Theory of bound states in a random potential", Physical Review 148, 741–747 (1966).
4. J. O. Hirschfelder, "Classical and quantum mechanical hypervirial theorems", The Journal of Chemical Physics 33, 1462–1466 (1960).
5. S. T. Epstein and J. O. Hirschfelder, "Hypervirial theorems for variational wave functions", Physical Review 123, 1495–1502 (1961).
6. R. E. Kalman, "A new approach to linear filtering and prediction problems", Journal of Basic Engineering 82, 35–45 (1960).
7. D. L. Alspach and H. W. Sorenson, "Nonlinear Bayesian estimation using Gaussian sum approximations", IEEE Transactions on Automatic Control 17, 439–448 (1972).
8. Y. Aharonov, P. G. Bergmann and J. L. Lebowitz, "Time symmetry in the quantum process of measurement", Physical Review 134, B1410–B1416 (1964).
9. J.-C. Zambrini, "Variational processes and stochastic versions of mechanics", Journal of Mathematical Physics 27, 2307 (1986).
10. E. Nelson, "Derivation of the Schrödinger equation from Newtonian mechanics", Physical Review 150, 1079–1085 (1966).
11. L. Landau, "Das Dämpfungsproblem in der Wellenmechanik", Zeitschrift für Physik 45, 430–441 (1927).

**B. Sources to add, not yet in the manuscript.**
12. M. Kardar, "Replica Bethe ansatz studies of two-dimensional interfaces with quenched random impurities", Nuclear Physics B 290, 582–602 (1987). *(reference from memory)*
13. E. Madelung, "Quantentheorie in hydrodynamischer Form", Zeitschrift für Physik 40, 322–326 (1927). *(reference from memory)*

**C. Cited from the record only** (second priority; classics).
14. D. R. Hartree, "The wave mechanics of an atom with a non-Coulomb central field. Part I", Mathematical Proceedings of the Cambridge Philosophical Society 24, 89–110 (1928).
15. P. D. Lax, "Integrals of nonlinear equations of evolution and solitary waves", Communications on Pure and Applied Mathematics 21, 467–490 (1968).
16. C. S. Gardner, J. M. Greene, M. D. Kruskal and R. M. Miura, "Method for solving the Korteweg–de Vries equation", Physical Review Letters 19, 1095–1097 (1967).
17. I. Kay and H. E. Moses, "Reflectionless transmission through dielectrics and scattering potentials", Journal of Applied Physics 27, 1503–1508 (1956).
18. S. V. Manakov, "The method of the inverse scattering problem and two-dimensional evolution equations", Uspekhi Matematicheskikh Nauk 31 (5), 245–246 (1976).

**No longer needed under your rule** (another problem; I drop them from the list unless you say otherwise): Offer 2018; Yuille and Coughlan 2000; Jojic and Frey 2001; Frey and
Jojic 2003; Jojic et al. 2000; Zhu and Mumford 2006. **I can reach myself:** von Neumann 1927 (in translation), Bayes 1763, Brody 2014.

---

## 26. Concept, implementation, description; records made from a description; the Jost functions in several frame parameters; the plan (2026-12-06)

### 26.1 Done

- **`writing rules.md`** (new): how the work is conducted, the rules of writing, the words, the rules on citations as you stated them, files and build.
- **`handover_summary.md`** cleared and rewritten: the plan, and one short section on where things stand. The old one is `archive/handover_summary_until_2026-12-06.md`.
- **`numerical benchmark tests.md`** (new): what we have run, the tests found in the papers read, candidates for the last section.
- **Manuscript, two paragraphs** (before: `archive/games_of_concepts_before_concept_implementation_description_2026-12-06.tex`; 31 pages, clean; no equation number moved; lines
  after 204 are about 17 further down):
  - 3.1, lines 204–218, *Concept, implementation, description*;
  - 3.2, lines 253–257, *Read the other way* (after Eq. 9).
  The last clause of the first ("it is what words tell of a sample when they name a concept and say what it did") goes beyond what is derived; it is one clause, easy to remove.

### 26.2 Point 4: the concept is not the symmetry

I agree, and Section 3.1 already says half of it ("The concept is the operator, and how the operator is implemented is a choice"). Three things make it exact.

1. **What the concept is, apart from any representation.** The matrix of the generator on $(F,F')$ is $\begin{pmatrix}0&1\\-\omega^2&0\end{pmatrix}$; on two values a step apart it
   is another; on the exponentials it is diagonal. What the three have in common is their characteristic polynomial, $X^2+\omega^2$. So the concept is the polynomial that the
   generator obeys on the orbit, $C(p)=p^2+\omega^2$, and what it holds is its roots. An implementation is a matrix with that polynomial; there are as many as there are bases.
   This is also the "law" of a record of solitons in 3.5, $\prod_n(X-4\kappa_n^2)$, with the flows in the place of $p$: the same definition, already in the paper.
2. **The two operators commute**, $[C,p]=0$: that is why the transformation of $p$ carries a function of the concept into another function of the concept. In the first way it is
   the equation of Lax, $d\mathcal L/ds=[M,\mathcal L]$: the flows keep the eigenvalues.
3. **The definition holds for the three kinds.** For a selection with projector $P$ the functions that are not moved are those with $PF=F$, so $C=1-P$. One definition, "the
   operator whose transformation does not move its functions", covers a symmetry, a concept with an inverse, and a selection.

**What a learner of symmetries computes, in these words:** the matrix of $p$ in the representation of the pixels. It is an implementation. The concept is what is invariant in it.

**A caution, so that we are not caught on it.** The three objects — the invariant, the generator, the parameter — are all Lie's. So the distinction does not take us outside Lie's
theory; it says which of his three objects is the concept, and that is where we part from the discovery of symmetries. By the rule on citations it is cited to Lie (the text cites
Olver for it) and, for "a thing is what is labelled by the invariants, and its states are moved by the generators", to Wigner (1939, from memory).

**A consequence for 3.2, later.** "A concept acts on the records as $e^{s_kQ^k}$, with $Q^k$ a matrix" and "three kinds of concept" speak of the implementation. When 3.2 is
restructured they become three kinds of *action* of a concept. Not changed now.

**The role of $s(t)$.** Four things, each standard, that together say what $s(t)$ is.
1. *Only the steps are physical.* The reference frame can be moved, $\bar{\mathbf z}^0\to e^{aQ}\bar{\mathbf z}^0$, $s\to s-a$, with no change of any record (the gauge of the
   game). What a description holds is what changed from one sample to the next; the reference ("upright", "at rest") is a convention.
2. *The path has a law of its own.* In the theory it is the step, the factor $e^{D^{kl}p_kp_l}$ of the operator of the evidence: the simplest law, a free walk. "Walking" and
   "sleeping" are different laws of the path. So $s(t)$ is a record on which the game is played again: the concepts of the record say what the thing is, the concepts of the path
   say what it does. In the wave function with a phase (25.2) the velocity of the path is the gradient of the phase.
3. *When concepts do not commute a path is a word.* The steps compose in order, and a path on the group is an ordered product of generators. The description of a path that does
   not depend on the implementation is known: the iterated integrals of Chen (1957, from memory), indexed by words in the letters of the generators, with the composition of two
   paths the product of their series. Any implementation is a linear function of it. This is the precise form of "the same description, implemented in any representation", and it
   is a linear writing, from one side to the other.
4. *Text enters twice.* As labels that are told (they multiply, and remove a sum: 22.2), and as a record in its own right, a stream of symbols along one coordinate — the case in
   which the hierarchy of the first way exists.

**Where I would refine your sentence.** Text is not $s(t)$ itself: $s(t)$ is a path of numbers and a sentence is a few symbols. A sentence gives the *concepts* of the record (the
nouns: which thing) and the concepts of its path (the verbs: which law of motion), with a few amounts (where, how fast). So the place of text is the description, as you say, read
one level up: the names of the laws that the path obeys. That is what the last clause of the new paragraph says, in one line.

### 26.3 Point 5: Eq. 9 read the other way

Keyed in, briefly. Three things for when it is developed.
- **The count.** For the video of the hand-held camera, eight numbers for each record (two shifts, the turn, the dilation, two shears, gain and offset) leave 2.9 % of the change
  from one record to the next (`check_context_as_frames.py`).
- **A stream made to a description** is a path of frames drawn from its law and held to what is told. That is the posterior process of the frame, which the theory has: forward
  and backward factors, and the velocity $-2D\nabla\sigma$ of 25.2.
- **A selection is not reversed.** Read the other way, what a selection dropped has to be supplied, by a draw. Making a record goes down the trunk, not up a branch.

### 26.4 Point 6: the Jost functions

**What the paper already has.** *Records that change* (3.5): $-\partial_\tau+Dp^2+\ell$ is the linear operator of the hierarchy of Kadomtsev and Petviashvili, with the sample as
its second coordinate, and its records without reflection are Eq. 37, $\ell=2D\,\partial_s^2\ln f$ with $f$ a positive solution of the equation without a record and
$\beta=1/f$. *A potential found from the evidence*: with $\ell$ proportional to the product of the forward and the backward solution the pair obeys the equations of Zakharov and
Shabat.

**Your reading is right, and it joins these two paragraphs.** $\pi$ and $\beta$ are the wave function of that linear problem and of its adjoint, which in the theory of that
hierarchy are its Jost functions. Their product has a name there, the squared eigenfunction, and its derivative is a symmetry of the hierarchy. The closure
$\ell\propto\pi\beta$ is then a known reduction, the *symmetry constraint*, which turns the linear problem and its adjoint into the first flows of the hierarchy of Ablowitz, Kaup,
Newell and Segur (Konopelchenko, Sidorenko and Strampp 1991; Cheng and Li 1991; verified today as records and through two later papers that state it). So: the linear equation of
the Jost functions is the rule of Bayes in the limit of small samples; the hierarchy is that of its flows; and the closure of Hartree is the constraint that makes the potential
out of the Jost functions themselves.

**New: the same representation in any number of frame parameters.** Two lines. Let $f(\mathbf s,\tau)>0$ obey the equation without a record,
$\partial_\tau f=D^{kl}\partial_k\partial_lf$. Then
$$\beta=\frac1f\qquad\text{obeys}\qquad-\partial_\tau\beta=D^{kl}\partial_k\partial_l\beta+\ell\,\beta\qquad\text{with}\qquad \ell=2D^{kl}\partial_k\partial_l\ln f ,$$
exactly, whatever the number of frame parameters. Every positive solution of the free equation is a mixture of exponentials (a theorem of Widder, from memory),
$f=\int d\mu(\mathbf k)\,e^{\mathbf k\cdot\mathbf s+D^{kl}k_kk_l\tau}$ with $\mu$ a positive measure. For a record that is held the exponentials are on one shell,
$D^{kl}k_kk_l=\lambda$, and
$$\theta(\mathbf s)=\int d\mu(\mathbf k)\,e^{\mathbf k\cdot\mathbf s},\qquad \psi_0=\frac1\theta,\qquad \ell=2D^{kl}\partial_k\partial_l\ln\theta,\qquad \lambda_0=\lambda .$$
- With one frame parameter and two exponentials this is the soliton.
- With the $2^d$ corners $(\pm\kappa_1,\dots,\pm\kappa_d)$ it is the product of solitons: **the product of Hartree is the corner case of this family.**
- With more directions the posterior is not a product, and the evidence is still exact.

*Check* (`theory_figures/check_dressing_many_parameters.py`, two frame parameters, on a grid):

| measure $\mu$ | $\lambda$ | leading eigenvalue found | overlap of the eigenfunction with $1/\theta$ |
|---|---|---|---|
| four corners (product of solitons) | 0.5 | 0.50014 | 1.000000 |
| three directions at 120°, unequal weights | 0.5 | 0.50014 | 1.000000 |
| 48 directions, equal weights (round) | 0.5 | 0.50012 | 1.000000 |
| 7 directions, a general $D^{kl}$, random weights | 0.5 | 0.50008 | 1.000000 |

(the differences are those of the grid).

*What it gives.* A profile of the packet from first principles: the measure $\mu$ on the shell is the shape, a shift multiplies its weights by $e^{-\mathbf k\cdot\mathbf m}$, and
the linear maps that keep the shell turn it; these are the frame. The posterior is $1/\theta^2$, with exponential tails in every direction and a top that is Gaussian when many
directions contribute. *What it does not give.* The records of this family are not bumps: with a few directions $\ell$ stays finite along the lines where two exponentials tie
(walls, as the lines of the solitons of that hierarchy), and with all directions it falls only as $2(d-1)D\kappa/r$ (for two frame parameters $2D\kappa/r$, as the check finds at the edge of the grid). And for many frame parameters the averages over $1/\theta^2$
have no closed form unless $\mu$ is a product. So it is a statement of what "without reflection" means in several frame parameters, and a family to fit; it is not yet a method.

**A caution on the closure in several frame parameters.** $\ell=g\,\psi_0^2$ makes $\lambda_0-\frac1{2g}\int\ell^2$ largest; its value is $\frac g2\int\psi_0^4-D\!\int|\partial\psi_0|^2$.
Under a change of the width $R$ of $\psi_0$ the first term goes as $R^{-d}$ and the second as $R^{-2}$. For one frame parameter there is a best width, the soliton. For two the two
terms scale alike: nothing, or a collapse to a point. For three or more it always collapses. (A scaling argument, by hand; not checked numerically.) So the closure with a white
cost has a solution only for one frame parameter; with more, the size of the step, or a background with a length of its own, has to enter. This matters for the next iteration on
the packet.

**Sources.** The transformation $\psi\to$ new potential $+\,2\partial^2\ln f$ is Darboux's (1882, from memory); Kay and Moses (cited) for the records without reflection.

### 26.5 The plan: what I think

I agree with the order. Four remarks.
1. **The next iteration on the packet** now has three pieces to bring together with your ideas: the action with a phase for a stream (25.2); the family $1/\theta$ (26.4); and the
   caution on the closure in several frame parameters.
2. **The rules on citations settle what I raised on 4 December.** The works of machine learning are cited, in the tables of the tests and where a method is used; the referee
   finds them there.
3. **"Beats everything done so far" is the aim of the last section, not yet a result**: nothing of 3.5–3.7 has been run on data beyond the checks listed in the benchmark file.
   It decides how the tests are chosen: where the theory says a learner by concepts should do better (few samples, many frame parameters, a background not known, counting,
   composition), with the quantity that decides each test written before it is run. Candidates are in `numerical benchmark tests.md`, part C.
4. **Text.** When we get there, mathematics exists in linguistics to read first (all from memory, to verify): Shannon (1948, 1951), text as a stream with a step; Harris (1954,
   and his grammar of operators and arguments), words as operators; Chomsky (1956), the formal grammars; Lambek (1958), a calculus in which words compose with inverses on the left
   and on the right; and the compositional models of meaning of Coecke, Sadrzadeh and Clark (2010), which use the mathematics of quantum mechanics, with density operators for
   words of several meanings.

### 26.6 PDFs: additions to the list of 25.4

19. B. Konopelchenko, J. Sidorenko and W. Strampp, "(1+1)-dimensional integrable systems as symmetry constraints of (2+1)-dimensional systems", Physics Letters A 157, 17–21 (1991).
20. Y. Cheng and Y.-S. Li, "The constraint of the Kadomtsev–Petviashvili equation and its special solutions", Physics Letters A 157, 22–26 (1991).
21. K.-T. Chen, "Integration of paths, geometric invariants and a generalized Baker–Hausdorff formula", Annals of Mathematics 65, 163–178 (1957). *(from memory)*
22. E. P. Wigner, "On unitary representations of the inhomogeneous Lorentz group", Annals of Mathematics 40, 149–204 (1939). *(from memory)*
23. D. V. Widder, "Positive temperatures on an infinite rod", Transactions of the American Mathematical Society 55, 85–95 (1944). *(from memory)*

---

## 27. The wave function of the frame: one action, a bound for the stream, and the packet from them (2026-12-06, evening)

Your proposal: write one linear equation for $\pi$ and $\beta$ together, as the wave function of the problem, with the record $\ell$ in it; in one frame parameter it is the equation
that gives the Korteweg–de Vries hierarchy; in several, build the mean field from it, and see whether it gives Eq. 35 or something better. This section does that, formula by formula.
Nothing is in the manuscript. Checks: `theory_figures/check_packet_stream.py`.

### 27.1 The wave function and its equation

The state of the frame at sample $\tau$ is the pair $|\pi\rangle$, $\langle\beta|$: a ket and a bra, as $\psi$ and $\psi^*$ are in quantum mechanics. There the bra is tied to the ket
by complex conjugation; here it is tied by the reversal of the stream: $\pi$ carries the records before $\tau$, $\beta$ those after. The probability is their product (the rule of
Born), $\pi\beta/\langle\beta|\pi\rangle$. Both obey one linear equation, which follows from one action:
$$\mathcal A[\beta,\pi]=\int d\tau\,\big\langle\beta\big|\,\partial_\tau-\mathcal L\,\big|\pi\big\rangle,\qquad \mathcal L=D^{kl}p_kp_l+\ell(\mathbf s,\tau). \tag{27.1}$$
- Unchanged by a change of $\beta$: $\ \partial_\tau\pi=\mathcal L\pi$, the rule of Bayes forwards.
- Unchanged by a change of $\pi$: $\ -\partial_\tau\beta=\mathcal L\beta$, the same backwards.
- $\langle\beta|\pi\rangle$ does not change with $\tau$: it is the evidence of the stream.
- For any operator $M$, exactly, $\ \dfrac{d}{d\tau}\langle M\rangle=\langle[M,\mathcal L]\rangle$ with $\langle M\rangle=\langle\beta|M|\pi\rangle/\langle\beta|\pi\rangle$: the equation of Heisenberg.

(27.1) is the Lagrangian of the Schrödinger equation, $\psi^*(i\hbar\partial_t-H)\psi$, with $t=-i\tau$, $\mathcal L=-H$, $D=\hbar/2m$, the potential $-\ell$. So the theory **is** quantum
mechanics in imaginary time, with the two functions that this requires. A single complex function $\psi e^{-i\sigma}$ does not do: its equation is not linear (the term of the
amplitude in the equation of the phase, 25.2, has the opposite sign to that of Schrödinger's equation). The linear object is the pair. This is the imaginary-time mechanics of
Zambrini (read today), who starts from Schrödinger's pair of 1931.

With one frame parameter, $\partial_\tau-\mathcal L$ and its adjoint are the linear problems of the hierarchy of Kadomtsev and Petviashvili (already in 3.5); for a record that is held,
$\pi=e^{\lambda\tau}\psi$ and it is $\mathcal L\psi=\lambda\psi$, whose flows are the hierarchy of Korteweg and de Vries. So (27.1) is the one equation you ask for.

### 27.2 The bound for a stream

When $\beta$ and $\pi$ are varied freely $\mathcal A$ is stationary at the solution, not largest or smallest. A bound is obtained in the variables of 25.2, the posterior $\psi^2$ and its
velocity $\mathbf v=-2D\nabla\sigma$, kept tied by the conservation of probability, $\partial_\tau\psi^2+\partial_k(\psi^2v_k)=0$. Then, for any such pair,
$$\ln Z\;\ge\;\int d\tau\Big[\langle\ell\rangle-D^{kl}\!\int\!\partial_k\psi\,\partial_l\psi\,d\mathbf s-\tfrac14(D^{-1})_{kl}\!\int\!\psi^2v_kv_l\,d\mathbf s\Big]+\tfrac12\big(H_T-H_0\big)-\mathrm{KL}(q_0\|p_0), \tag{27.2}$$
with $Z$ the evidence of the stream, $H$ the entropy of $\psi^2$ at the two ends, $p_0$ the density of the frame before the stream and $q_0=\psi^2$ at its start. Equality holds
for the exact pair.

*Derivation.* For any process $Q$ of the frame, $\ln Z\ge\langle\int\ell\,d\tau\rangle_Q-\mathrm{KL}(Q\|P)$, with $P$ the free walk (the bound of Gibbs; Donsker and Varadhan). For a walk
with drift $\mathbf b$ the second term is $\frac14\int d\tau\langle b_k(D^{-1})_{kl}b_l\rangle$ plus that of the start. The drift of a process with density $\psi^2$ and velocity
$\mathbf v$ is $\mathbf b=\mathbf v+2D\nabla\ln\psi$; the cross term is half the rate of change of $\int\psi^2\ln\psi^2$, which gives the two entropies.

*Reading, for one sample.* What is gained is what the record says where the packet is, $\langle\ell\rangle$. What is paid is the cost of holding the packet narrow,
$D\!\int|\partial\psi|^2$, and the cost of moving it, $\langle v^2\rangle/4D$, a kinetic energy with mass $1/2D$. For a record that is held, $\mathbf v=0$ and (27.2) is the bound of
the manuscript, $\lambda_0\ge\langle\ell\rangle-D\!\int|\partial\Psi|^2$. So the bound of the packet was the case at rest of this one.

(27.2) does not need small samples: for samples of any size it is $\ln Z\ge\sum_t\langle\ell_t\rangle_Q-\mathrm{KL}(Q\|P)$ with $Q$ a chain of steps. It has the form of the least action
of Zambrini's Section V (read in its statements only). The link between a filter and a problem of control goes back to the duality of Kalman between the filter and the regulator
(his result 3, read today).

*Check A* (a record that moves as $2\sin0.9\tau+0.5\tau$, $D=0.5$, $0\le\tau\le6$): with the exact $\psi$, $\sigma$ the right side of (27.2) is $5.1027$; $\ln Z=5.1018$.

### 27.3 The packet along a stream

A packet is a family of pairs. Let it be closed under the transformations generated by some operators $M_\mu$: with a pair it holds $e^{\epsilon M_\mu}\pi$ and
$\beta e^{-\epsilon M_\mu}$. Making $\mathcal A$ stationary under these two changes gives, for each $\mu$,
$$\frac{d}{d\tau}\langle M_\mu\rangle=\big\langle[M_\mu,\mathcal L]\big\rangle . \tag{27.3}$$
**The frame of the packet along a stream obeys the theorem of Ehrenfest.** For a record that is held the left side is zero and (27.3) is Eq. 35 of the manuscript. The condition on
the family is the one of Epstein and Hirschfelder (read today): the hypervirial relation for $W$ holds for the best function of a family that admits the variation generated by $W$.

The first of them:
- $M=s_k$: $\ \dfrac{d\langle s_k\rangle}{d\tau}=-2D^{kl}\langle\partial_l\sigma\rangle$, the velocity;
- $M=p_k$: $\ \dfrac{d\langle\partial_k\sigma\rangle}{d\tau}=\langle\partial_k\ell\rangle$, the force;
- together, $\ \dfrac{d^2\langle s_k\rangle}{d\tau^2}=-2D^{kl}\langle\partial_l\ell\rangle$: the law of Newton for a mass $1/2D$ in the potential $+\ell$ (imaginary time turns the potential
  over). The centre of the packet follows the most probable path, the one that makes $\int[\dot m^2/4D-\ell]\,d\tau$ smallest, with $\ell$ averaged over the packet. At rest it is
  "no force", the first of Eqs. 35.

**The Gaussian packet.** $\psi^2$ Gaussian with mean $\mathbf m$ and covariance $C$, $\sigma=\mathbf c\cdot\mathbf x+\frac12\mathbf x^{\!\top}B\mathbf x$ with $\mathbf x=\mathbf s-\mathbf m$. From (27.3) with the
operators of second order:
$$\dot{\mathbf m}=-2D\mathbf c,\qquad\dot{\mathbf c}=\langle\partial\ell\rangle,\qquad\dot C=-2(DBC+CBD),\qquad\dot B=2BDB+\langle\partial\partial\ell\rangle+\tfrac12C^{-1}DC^{-1}. \tag{27.4}$$
At rest, $B=0$ and the last is $C^{-1}DC^{-1}=-2\langle\partial\partial\ell\rangle$, the condition of the manuscript. For a record that is quadratic these are the filter and the
smoother of Kalman and Bucy, exactly. In the variables of (27.2) the bound of this packet is a functional of the two functions $\mathbf m(\tau)$, $C(\tau)$; for one frame parameter
$$\int d\tau\Big[\langle\ell\rangle_{m,C}-\frac{D}{4C}-\frac{\dot m^2}{4D}-\frac{\dot C^2}{16DC}\Big]+\frac14\ln\frac{C_T}{C_0}-\mathrm{KL}_0 .$$

*Check B.* (27.3) on the exact pair, at three samples: $d\langle s\rangle/d\tau$ and $-2D\langle\sigma'\rangle$: $0.20240$ and $0.20237$; $-0.28122$ and $-0.28116$; $-0.22407$ and
$-0.22404$. $d\langle\sigma'\rangle/d\tau$ and $\langle\ell'\rangle$: $0.29754$ and $0.29748$; $0.22527$ and $0.22521$; $-0.24173$ and $-0.24170$.

*Check C.* The Gaussian packet on the same record, a bump that is not quadratic: bound $5.033$ against $\ln Z=5.102$, **1.35 % missed**; the mean within $0.04$ of the exact one
while the record moves over $2.95$; the variance between $1.54$ and $1.69$ against $1.72$ to $2.06$ exact (the posterior is wider than a Gaussian in its tails). At the best packet
the equation of Newton holds to $0.000$ of $0.372$ and the last of (27.4) to $0.001$ of $0.483$.

**The profile.** A product in the coordinates of the packet, $\pi=\prod_a\pi_a(u_a,\tau)$, $\beta=\prod_a\beta_a(u_a,\tau)$, put into (27.1), gives for each coordinate
$$\partial_\tau\pi_a=D_a\,\partial_a^2\pi_a+\bar\ell_a(u_a,\tau)\,\pi_a,\qquad-\partial_\tau\beta_a=D_a\,\partial_a^2\beta_a+\bar\ell_a\,\beta_a, \tag{27.5}$$
with $\bar\ell_a$ the record averaged over the other coordinates with $\pi_b\beta_b$ (for a step that is diagonal in these coordinates; otherwise the mean field has also a term
of first order): the mean field of Hartree with time. At rest it is Eq. 36. Each (27.5) is a problem in one
frame parameter with a record that changes, so that Eq. 37 and the hierarchy apply to it. **Several frame parameters become several problems of one, each of the integrable form,
tied by their mean fields, in coordinates that follow (27.3).** That is Eqs. 35–36, now derived and with the stream in them.

### 27.4 Who did a mean field for this equation in several dimensions

- **For chance structures: Halperin and Lax, and Zittartz and Langer (1966), read today.** The same operator in three dimensions. Halperin and Lax take a wave function of fixed
  shape at a place that is varied, $f(\mathbf x-\mathbf x_0)$, and find the best shape from $-\nabla^2f-\mu f\!\int\!f(\mathbf x')^2W(\mathbf x-\mathbf x')d\mathbf x'=Ef$: "this
  equation looks like the Hartree equation for a particle bound in its own self-consistent field", with $W$ the correlation of the potential, "the only difference" being that
  the energy is given and the coupling is found. They also say a trial function with a few parameters can be used instead. Zittartz and Langer show that it is the stationary point
  of the integral over the potentials, in one, two and three dimensions, with the probability falling as the exponential of the power $2-d/2$ of the energy. This is a packet (a
  place, and a profile from Hartree's equation) for the wells that a background makes by chance. **It settles the caution of 26.4**: with several frame parameters the closure
  is to be posed at a given evidence, the coupling found, and then it has a solution.
- **For the statistics over backgrounds: Mézard and Parisi (1991).** A Gaussian in the space of the copies. It answers how the weights of the structures are distributed; it is not a
  mean field for one given record.
- **For one given potential in many coordinates** — our case, the record being given — the mean fields are those of the quantum dynamics of molecules (all from memory, none read):
  the variational principle of Dirac and Frenkel, which is (27.1) restricted to a family; the Gaussian wave packets of Heller, which are (27.4) in real time; the time-dependent
  Hartree product, which is (27.5); and its systematic extension, sums of products whose factors are themselves optimised (Meyer, Manthe and Cederbaum), which is what our sums of
  two and three products were (0.75 % and 0.11 % missed, against 4.3 % for one product). In the theory of filters: sums of Gaussians (Alspach and Sorenson, read today: the number of
  terms grows at each step and has to be cut), and the projection of the filter on a family (Brigo, Hanzon and Le Gland, from memory).

**So, to your question.** Eqs. 35–36 are what the first principle gives for a product in moving coordinates; they were right, and they are now derived from one action with the stream
included. I know of no single mean field that is better for a given record. What is better is known and systematic: a sum of a few products, which the same action gives. The
Gaussian of Parisi and Mézard was made for another question, the average over backgrounds, and I agree that it is not the one to take for the packet.

### 27.5 What this simplifies, and the new subsection

Yes to a new subsection at the end, "The wave function of the frame", and to shortening afterwards. Its content, in order: (1) the pair, the rule of Born, the action (27.1), the two
equations, the equation of Heisenberg; (2) the bound (27.2), with the record that is held as its case at rest; (3) the packet: Ehrenfest (27.3), Newton, the Gaussian (27.4), the
profile (27.5); (4) one frame parameter: the hierarchy; (5) the closure as the constraint of 26.4, at a given evidence. When the paper is shortened this subsection can stand in the
place of: the symmetric operator and its bound in 3.4; in 3.5 "Several frame parameters", "The packet", "The frame of the packet", "The profile of the packet", "Records that change",
"Following the frame"; and in 3.7 "The density operator". I have not written it into the manuscript: the formulas above are for your pass first.

**Three limits to keep in view.**
1. (27.2) is a problem with conditions at both ends of the stream, forwards and backwards, as the smoother is. That is what learning needs. Followed forwards only, a packet has no
   bound; it has the projection of the forward equation on the family.
2. With a real record the averages $\langle\ell\rangle$, $\langle\partial\ell\rangle$, $\langle\partial\partial\ell\rangle$ over the packet have to be computed from the records at each
   sample. That is the practical step of the numerics, not yet designed.
3. Checks B and C are for one frame parameter. (27.4) in several is by hand.

### 27.6 The sixteen papers

Read today from your PDFs; the digests are in `literature_evidence_operator.md`, section 9, and each entry of `references.bib` says how much was read. In full or nearly: Konopelchenko,
Sidorenko and Strampp; Cheng and Li. The parts that bear on the paper: Nishimori (pages 1169–1172: the gauge transformation, the condition, the energy on the line); Zittartz and
Langer (Sections I–II); Halperin and Lax (abstract, Sections 1–3 in part); Nelson (Sections I–II); Zambrini (abstract, Section I, the statements of Sections III–V); Hirschfelder;
Epstein and Hirschfelder; Aharonov, Bergmann and Lebowitz; Kalman; Alspach and Sorenson; Kardar; Chen; Wigner; Widder (abstracts, introductions and main statements). The texts
of the older scans are rough; where an equation matters I read the page itself.

**Three things they change.**
- *Widder 1944 is not the theorem I named.* It proves that a temperature that is never negative for positive time is an integral of the heat kernel over a positive measure. The
  statement of 26.4, that every positive solution on one shell is a mixture of exponentials, is another theorem (Caffarelli and Littman, 1982, from memory). 26.4 needs only the
  easy direction, which is the two lines given there.
- *Konopelchenko, Sidorenko and Strampp* open with our Eq. 33: the restriction of the flow of Korteweg and de Vries to the solitons alone is the constraint of the potential to a sum
  of squared eigenfunctions, $u=\sum_kc_k\psi_k^2$. *Cheng and Li* have the constraint with several pairs, $u=-2\sum_j\psi_j\psi_j^*$, which is the closure with several structures.
- *Nishimori:* the condition is that the parameter of the distribution of the bonds equals the inverse temperature at which they are read; on it the energy is exact and the two
  order parameters are equal. That is the closure of Eq. 40 in its source.

**The two papers in German.** Not essential. Landau 1927 is the second source of the density operator, and von Neumann's paper, which is cited, can be read in translation. Madelung
1927 is the amplitude and the phase; Nelson has the same equations with their history, and Zambrini has them in imaginary time, which is our case. If they cannot be found I would
cite the density operator to von Neumann alone and the amplitude and phase to Nelson and Zambrini. The five classics of list C (Hartree, Lax, Gardner et al., Kay and Moses,
Manakov) were not among the files; they are of lower priority.

### 27.7 PDFs for this section (all from memory; the first four are the sources of what 27.1–27.3 use)

24. P. A. M. Dirac, "Note on exchange phenomena in the Thomas atom", Mathematical Proceedings of the Cambridge Philosophical Society 26, 376–385 (1930).
25. A. D. McLachlan, "A variational solution of the time-dependent Schrödinger equation", Molecular Physics 8, 39–44 (1964).
26. M. D. Donsker and S. R. S. Varadhan, "Asymptotic evaluation of certain Markov process expectations for large time, I", Communications on Pure and Applied Mathematics 28, 1–47 (1975).
27. K. Yasue, "Stochastic calculus of variations", Journal of Functional Analysis 41, 327–340 (1981); and J. Math. Phys. 22, 1010 (1981), the one Zambrini cites.
28. E. J. Heller, "Time-dependent approach to semiclassical dynamics", The Journal of Chemical Physics 62, 1544–1555 (1975).
29. H.-D. Meyer, U. Manthe and L. S. Cederbaum, "The multi-configurational time-dependent Hartree approach", Chemical Physics Letters 165, 73–78 (1990).
30. D. Brigo, B. Hanzon and F. Le Gland, "A differential geometric approach to nonlinear filtering: the projection filter", IEEE Transactions on Automatic Control 43, 247–252 (1998).
31. W. H. Fleming and S. K. Mitter, "Optimal control and nonlinear filtering for nondegenerate diffusion processes", Stochastics 8, 63–77 (1982).

---

## 28. The subsection "The wave function of the frame" drafted in the manuscript; text: a first thought and the papers to read (2026-12-06, night)

### 28.1 Keyed in, as a draft for your pass

- **Main text, new Section 3.8, "The wave function of the frame", lines 953–1027, Eqs. 45–54.** Main text 34 pages, clean; no earlier number moved. Before:
  `archive/games_of_concepts_before_wave_function_subsection_2026-12-06.tex`.
- **SI, Section S4, new paragraph "The wave function of the frame"**: the derivations and the numbers of the checks. SI 21 pages, clean.

| paragraph | equations | what it says | where it was in section 27 |
|---|---|---|---|
| The pair | 45, 46 | the two equations of Bayes; the evidence $\langle\beta|\pi\rangle$; Born; Heisenberg, $d\langle M\rangle/d\tau=\langle[M,\mathcal L]\rangle$ | 27.1 |
| The action | 47, 48, 49 | $\mathcal A[\beta,\pi]$; one frame parameter and the hierarchies; amplitude and phase; continuity and the equation of the phase | 27.1, 25.2 |
| The bound | 50 | Eq. 14 for a stream, with a walk with drift; the bound of 3.5 as its case at rest | 27.2 |
| The frame of the packet along a stream | 51, 52, 53 | Ehrenfest; Eq. 35 at rest; Newton for the centre; the Gaussian packet; the numbers | 27.3 |
| The profile along a stream | 54 | Hartree with the sample in it; each coordinate a problem of Eq. 37; Eqs. 35–36 the case at rest | 27.3 |
| The record made of the pair | — | the closure as the constraint of the potential; several frame parameters at a given evidence | 26.4, 27.4 |

**Two things written differently from section 27.**
1. *The bound is tied to Eq. 14 of the paper*, the self-consistent evidence $\mathcal F$, of which it is the case of a stream with the density $q$ the law of a walk with drift. So it
   needs no source beyond those of Eq. 14.
2. *The matrix form of Eq. 53 is now derived*, not only written by analogy: for a quadratic record the pair is Gaussian, and its two equations give Eq. 53 exactly (SI). The numerical
   checks remain those of one frame parameter.

**Names without a reference, for your decision.** The subsection names the rule of Born, the equation of Heisenberg, the action of the Schrödinger equation, the law of Newton, and
uses the theorem of Ehrenfest without naming it. None has a citation: I have read none of the sources (Dirac 1930 and Ehrenfest 1927 are in the list of 27.7). The references it
does carry are all read, most in part: Schrödinger 1931, Zambrini, Aharonov–Bergmann–Lebowitz, Nelson, Epstein–Hirschfelder, Kalman, Konopelchenko et al., Cheng–Li, Halperin–Lax,
Zittartz–Langer.

**What to look at first when you read it.** (a) Eq. 50, the bound: its two end terms. (b) Eq. 52, the sign: the centre moves in the potential $+\ell$, with conditions at both ends.
(c) Eq. 53, the last equation, and its limit at rest. (d) The last paragraph: the statement on the widths $R^{-d}$ and $R^{-2}$ is a scaling argument, written in the sentence itself.

### 28.2 Text: a first thought, to be tested by the reading

The operator of the evidence, Eq. 19, is $\mathcal T_t=e^{\ell(\mathbf z_t,\mathbf s)}e^{D^{kl}p_kp_l}$, and nothing in it asks the record to be an image. If the record of a sample is a
symbol $w$ from an alphabet, there is one potential for each symbol, $\ell_w(\mathbf s)$, and one operator, $\mathcal T_w=e^{\ell_w}e^{D^{kl}p_kp_l}$. The evidence of a sentence is then
$$p(w_1\dots w_n)=\int d\mathbf s\;\mathcal T_{w_n}\cdots\mathcal T_{w_1}\pi_0 :$$
**each word is an operator on the frame, and a sentence is their ordered product.** Section 3.8 applies as it stands, with the frame now the place in what is being said.

This form is known (from memory): the series of Schützenberger (1961), in which the weight of a word is a product of matrices, one for each letter; the hidden Markov models; the
"observable operator models" of Jaeger (2000). Two of its results are exactly your distinction between the concept and its implementation: the matrices of a series are fixed only
up to a change of basis, and what does not depend on the basis is the series itself; and the least size of the matrices is a rank that can be read from the data. What would be ours
is the frame as a continuous variable with generators, the potentials $\ell_w$ in the place of matrices, and the evidence as the count. Two known limits to keep in view: the
correlations of real text fall as a power of the distance, which a product of operators with a gap cannot give and a tree can (Lin and Tegmark 2017, from memory) — the tree of
Fig. 2; and words do not only follow each other, they bind (a verb with its subject), which is what the grammars of Harris and Lambek are about.

### 28.3 Papers on text to read (all references from memory)

**I can reach these myself, and will read them while you go over the equations:**
1. D. Hsu, S. M. Kakade and T. Zhang, "A spectral algorithm for learning hidden Markov models", Journal of Computer and System Sciences 78, 1460–1480 (2012); arXiv:0811.4413. *The operators of the symbols computed from the data, up to a change of basis.*
2. V. Pestun and Y. Vlassopoulos, "Tensor network language model", arXiv:1710.10248 (2017). *A sentence as a product of operators, in the language of quantum many-body states.*
3. H. W. Lin and M. Tegmark, "Critical behavior in physics and probabilistic formal languages", Entropy 19, 299 (2017); arXiv:1606.06737. *Power-law correlations in text; chains against trees.*
4. B. Coecke, M. Sadrzadeh and S. Clark, "Mathematical foundations for a compositional distributional model of meaning", Linguistic Analysis 36, 345–384 (2010); arXiv:1003.4394. *Grammar as an algebra, meanings as states.*
5. R. Piedeleu, D. Kartsaklis, B. Coecke and M. Sadrzadeh, "Open system categorical quantum semantics in natural language processing", arXiv:1502.00831 (2015). *Density operators for words of several meanings: our mixed states.*
6. M. Baroni and R. Zamparelli, "Nouns are vectors, adjectives are matrices", Proceedings of EMNLP 2010, 1183–1193. *Words as operators acting on words.*
7. T. Mikolov, W.-t. Yih and G. Zweig, "Linguistic regularities in continuous space word representations", Proceedings of NAACL-HLT 2013, 746–751. *A relation between words as one shift, the same for all of them: an implementation of a concept.*
8. K. Park, Y. J. Choe and V. Veitch, "The linear representation hypothesis and the geometry of large language models", arXiv:2311.03658 (2023); and E. Hernandez et al., "Linearity of relation decoding in transformer language models", arXiv:2308.09124 (2023). *What the present models hold: concepts as directions and as linear operators.*
9. J. M. Siskind, "Grounding the lexical semantics of verbs in visual perception using force dynamics and event logic", Journal of Artificial Intelligence Research 15, 31–90 (2001). *Verbs learned from what things do in a video: words for paths.*

**PDFs needed, in order of priority:**
10. M. P. Schützenberger, "On the definition of a family of automata", Information and Control 4, 245–270 (1961).
11. H. Jaeger, "Observable operator models for discrete stochastic time series", Neural Computation 12, 1371–1398 (2000).
12. Z. S. Harris, "Co-occurrence and transformation in linguistic structure", Language 33, 283–340 (1957). *Sentences as transformations of a few kernel sentences.*
13. Z. S. Harris, "Distributional structure", Word 10, 146–162 (1954).
14. C. E. Shannon, "Prediction and entropy of printed English", Bell System Technical Journal 30, 50–64 (1951).
15. N. Chomsky, "Three models for the description of language", IRE Transactions on Information Theory 2, 113–124 (1956).
16. J. Lambek, "The mathematics of sentence structure", The American Mathematical Monthly 65, 154–170 (1958).
17. P. Smolensky, "Tensor product variable binding and the representation of symbolic structures in connectionist systems", Artificial Intelligence 46, 159–216 (1990).
18. L. Talmy, "Force dynamics in language and cognition", Cognitive Science 12, 49–100 (1988).
19. Z. Vendler, "Verbs and times", The Philosophical Review 66, 143–160 (1957).

---

## 29. The new Section 3, "Learning by concepts": the streamlined theory (2026-12-07)

The user's plan A of 2026-12-07, items 1–17. The earlier Section 3 is kept whole as Section 4 until the new one is agreed. Archived before the edit:
`archive/games_of_concepts_before_new_section3_2026-12-07.tex`, `…_si_before_new_section3_…`, `references_before_new_section3_…`.

### 29.1 What is in the manuscript now

Main text 40 pages (34 + 6), SI 26 (21 + 5). New Section 3, pages 5–11, **15 numbered equations (6–20) where the earlier section has 49 (6–54)**, four subsections and no paragraph
heads. New SI Section S4 with the same title holds the steps behind every equation, in the order of the text, and the numbers quoted. New Fig. 2 from the video.

| New | What | From (PDF of 12-06) |
|---|---|---|
| opening | the predictor as one concept; learning the concept behind the data; "learning by concepts" | lines 157–170, kept almost word for word |
| 3.1 Concepts, implementation, and description | Eq. 6 (the sine: equation, form of Lie, orbit, in one line), Eq. 7 (the response) | Eqs. 6–8, lines 172–219 |
| 3.2 The hidden concepts of a record | Eq. 8 (the setting); Michelangelo; unitary, invertible, selection; the tree, Fig. 2; read the other way | Eq. 9, lines 221–269 |
| 3.3 The self-consistent game of knowledge | what is left, the two steps; Eq. 9 (the evidence); Eq. 10 (the bound and the limit of many samples, in one equation) | lines 270–287, 294–296; Eqs. 13, 14, 15 |
| 3.4 The evidence as a concept for pure states | Eq. 11 (π, β and the operator); Eq. 12 (held record); Eq. 13 (Hellmann–Feynman); Eq. 14 (small steps); Eq. 15 (the action and the pair); Eq. 16 (Lax and KdV); Eq. 17 (records without reflection); Eq. 18 (profiles of the packet along a stream); Eq. 19 (records that change); Eq. 20 (the frame of the packet) | Eqs. 16–19, 22, 24, 27–28, 47–48, 29–31, 32–33, 54, 37, 35 (51 inline) |

Not in the new section, by the plan (it stops at item 16): the answer to a new record (Eq. 10), the two joint probabilities written out (Eqs. 11–12; now one sentence, and the SI),
the driven record (23), the potential found in training (25–26), following the frame (34), the profile at rest (36, which is Eq. 18 with nothing moving), the susceptibility (38–39),
the closure (40), mixed states (41–44), the bound for a stream and the Gaussian packet (50, 52–53). **Two of these a reader of the new section may miss**, to be decided in the
polishing: (i) how a response is read once the concepts are known (one sentence and Eq. 10 would do); (ii) the closure, where the record is made of the posterior, which is where the
word *nonlinear* of the title is earned in equations and where Nishimori is cited.

### 29.2 The questions of the plan

**The title, "Conceptual learning and its learner via nonlinear games of knowledge".** Applied, in the main text and the SI. I agree with it. *Games of knowledge* is right: what
the game plays with is the knowledge that the data have of each sample, the posterior, against the concepts. *Nonlinear* is right and needs one sentence in the text to be earned,
which is now at the end of the discussion of Eq. 13: the equation for the posterior is linear, and the record that enters it is made from its solution; the predictor of Section 2
obeys one linear equation. *And its learner* promises the last part of the paper, the tests. One reservation: "conceptual" is also used for "in principle" ("a conceptual
design"), and a reader may take "conceptual learning" for learning that is only sketched. "Learning by concepts and its learner via nonlinear games of knowledge" says the same
without that reading, and the section then carries the name of the paper. The user's version is the one in the file.

**The title of 3.2: "The hidden concepts of a record" (chosen) or "The latent concepts in a record".** *Latent* is the word of machine learning, and that is its drawback here: a
"latent variable" is there a quantity of each sample, which in our words is the description $s_k(t)$, not the concept. *Hidden* is plain, it is what Michelangelo's lines say of the
figure in the block, and it does not carry that other meaning. "Of a record" rather than "in a record": the concepts made the record.

**"This does not make the problem convex, correct? But we have for sure a solution."** Correct on both counts, with the precise statements now in the text and the SI.
(a) What is made smallest is, for many samples, $H(p^\ast)+\mathrm{KL}(p^\ast\|p_\theta)$: bounded from below by $H(p^\ast)$, and the bound is *reached*, at the true unknowns, when
the data are of the class of the model. (b) For a finite number of samples the evidence is bounded from above as long as the variance of the background (and of the error of the
response) is bounded from below: $p(\mathbf z_t)\le\max p_e$. (c) The divergence is convex in the density $p_\theta$ and not in the unknowns $\theta$, which enter through
exponentials; a two-line proof that it cannot be: $Q$ and $-Q$ (with $s\to-s$) are both at the maximum, and their mean, no generator, is not. So: a solution for sure, a whole
orbit of them under the gauge, and possibly other maxima, which the starts and the annealing of the earlier tests are for.

**"We minimise a variational free energy, which is essentially the relative entropy, correct?"** Yes, with one distinction that the new Eq. 10 makes. There are two relative
entropies. The variational free energy of the neurobiology literature is $-\mathcal F=$ surprise $+\ \mathrm{KL}(q\,\|\,\text{posterior})$ for each sample (Friston's "surprise plus
divergence"): the first divergence, between what the learner believes of a sample and the true posterior. Minimised over $q$ it vanishes and leaves the surprise, minus the
evidence. The average of the surprise over the data is $H(p^\ast)+\mathrm{KL}(p^\ast\|p_\theta)$: the second divergence, of the data from the model, and it is this one that
learning makes smallest. In the brain theory $q$ is an approximate density with a form that is assumed, and the first divergence stays; here $q$ is the posterior itself, computed
exactly by the operator of the evidence, and only the second is left. This is the sense in which the text says "exactly and from first principles". Credit: Friston 2010 for the
principle (perception and learning minimise one free energy), Dayan, Hinton, Neal and Zemel 1995 for the same free energy in learning machines. **Both are read only in part**
(Friston: the statement of the principle and Box 1, through a summary of the author's copy; Dayan et al.: the abstract and opening); the bib `comment`s say so. PDFs wanted:
Friston, Nat. Rev. Neurosci. 11, 127 (2010), https://doi.org/10.1038/nrn2787 (author's copy https://www.fil.ion.ucl.ac.uk/~karl/NRN.pdf); Dayan et al., Neural Comput. 7, 889
(1995), https://doi.org/10.1162/neco.1995.7.5.889 (author's page https://www.cs.toronto.edu/~hinton/absps/helmholtz.htm).

### 29.3 Choices made in the writing, for the user to check

1. **One pointer to the SI** at the head of the section ("The steps behind the equations of this section are in the SI, Section S4"), and "(SI)" after each equation, in the place of
   twelve full pointers.
2. **Selection**: "changes both: it carries a record to a part of it … what it selected is its outcome, and the rest of the record is on its other outcomes". Nothing is said of
   whether it can be undone; "read the other way" then says that an outcome that is asked for returns the records of its branch.
3. **Eq. 19 (records that change)**: the earlier text said "its records without reflection are, with $f$ any positive solution…". One sum of exponentials is one family (one
   structure, or several that meet and merge); several structures at rest, Eq. 17, are a determinant of such sums, not one sum. The new text says "it has records without
   reflection in closed form", and that with two terms at rest it is the soliton of Eq. 17 (checked by hand in the SI: height $D(\kappa_1-\kappa_2)^2/2$, velocity
   $-D(\kappa_1+\kappa_2)$, at rest $2D\kappa^2/\cosh^2$).
4. **Eq. 18** is written with a step $D_a$ along each coordinate of the packet (the earlier Eq. 54 has one $D$); for a step that is not diagonal in those coordinates there are
   cross terms, as noted in §27.
5. **Fig. 2**: three records (1, 18, 36) of the video, the rotation undone, then the two shifts, then the held record with the three windows drawn on it and the background of
   record 36; on the right the three words with the path $s_k(t)$ found by the loop; below, selections by labels (the tree, the vase, the plant), each with its frame and a
   description in words. Honest limits: the angles and shifts are those the loop found (`fig_data_video_rot21.npz`); the check that the convention is right is the correlation of
   each record, turned and placed, with the held record ($0.979$, $0.991$, $0.982$, against $0.979$, $0.689$, $0.395$ as they are). **The dilation is not shown as a step**: in
   this video it is $0.5\%$ along the whole stream and the test found that it adds nothing, so the invertible concepts are an arrow, "in the same way". **The labels and the
   descriptions in words are written by hand** from the picture; nothing was segmented or computed for them, as the user asked.
6. **Names without a citation** in 3.4: Born, Heisenberg, Hellmann and Feynman, Korteweg and de Vries, Kadomtsev and Petviashvili (the last through the review that is cited),
   Weierstrass and Perron–Frobenius in the SI. As in §28, for the user to decide.
7. The earlier Section 3 has a line in italics at its head saying that it is the earlier text.

### 29.4 For the rounds of polishing

- 3.4 holds eleven of the fifteen equations and is three pages; if it stays one subsection, as asked, a reader would be helped by its four moves being visible: the operator
  (Eqs. 11–13), the wave function (14–15), one frame parameter (16–17), several (18–20). Without paragraph heads this is done by the first sentence of each move, which is how it
  is written now.
- "They are the three kinds of transformation of quantum mechanics" (3.2) is stated and not shown; one clause each would do (unitary evolution, a general invertible map as in a
  change of basis that is not orthogonal, a measurement).
- Eq. 10 holds two statements side by side; if it reads crowded, two lines.
- The SI still has the earlier Section S5 (the game) in the earlier notation; once the new Section 3 is agreed the tests there are to be moved under the new section and the
  notation unified.

## 30. Text: an overview, the question of "linear games", who studied it bottom-up, first thoughts (2026-12-07)

Plan B of 2026-12-07. Reading notes, paper by paper, with links: `literature_text.md` (new). Ten PDFs from the user read in part; twelve papers read from the web at the level of
abstract and opening. Bib entries added, each saying how much was read; none is cited in the manuscript.

### 30.1 What a model of text is (for a physicist)

A text is a stream of symbols $w_1\dots w_n$ from a finite alphabet: letters, or today "tokens", pieces of words, some $10^5$ of them. A language model is a probability on such
streams. By the rule of the product, exactly, $\ln p(w_1\dots w_n)=\sum_t\ln p(w_t\,|\,w_{<t})$: to model text is to predict the next symbol, and the quantity that is made largest
in training is the evidence of the stream. This is Shannon's (1951): he measured the entropy of English by having people guess the next letter, about one bit per letter with a
hundred letters of context against 4.7 for letters at random. Every language model since plays this game. It is our Eq. 9 with nothing hidden: no frame, no posterior.

Three facts about language were found before any network, and each has a counterpart in our setting.

1. **Distribution** (Harris 1954). A word is known by its environments, and words with close meanings have close distributions. This is why prediction teaches meaning, and it is
   the root of word vectors.
2. **Hierarchy and transformations** (Chomsky 1956, Harris 1957). A source with a finite memory cannot be a grammar: dependencies nest ("if … then", "either … or") to any depth,
   which asks for a tree. And sentences come in families (active and passive, statement and question) related by transformations that keep which words go together; every sentence
   is a few *kernel* sentences with transformations applied. The statistics agree: the mutual information between two symbols falls with their distance as a power law in real
   texts, and exponentially in any Markov or hidden Markov source (Lin and Tegmark 2017).
3. **Types** (Lambek 1958). A word is a function with a domain and a range, on its left or on its right: *poor* takes a name and gives a name ($n/n$), *works* takes a name on its
   left and gives a sentence ($n\backslash s$), *likes* takes one on each side. A string is a sentence when the types cancel. The algebra does not commute.

### 30.2 What a transformer is (from memory, to be read against Vaswani et al. 2017 before anything is written)

Each token is given a vector $x_i$ of some thousands of numbers, with its position. A layer does two things to the vectors of a text and adds the result to them. *Attention*:
each position takes a weighted mean of linear images of the vectors before it, $x_i\leftarrow x_i+\sum_{j\le i}a_{ij}\,Vx_j$ with $a_{ij}\propto e^{(Qx_i)\cdot(Kx_j)}$, a
Boltzmann weight with a bilinear energy, normalised over $j$. Then a nonlinear function is applied to each vector on its own. After some tens of layers the probability of the
next token is $p(w\,|\,\text{text})\propto e^{u_w\cdot x_{\rm last}}$: the logarithm of the probability is *linear* in the last vector, up to the normalisation. All the matrices
are found by gradient ascent of $\sum_t\ln p(w_t\,|\,w_{<t})$ over some $10^{12}$ tokens or more.

### 30.3 "Most text transformers and foundation models use linear games, correct?"

Correct in the sense that matters for the paper, and not as a bare statement: three things have to be kept apart.

**(a) The game is one-sided: yes.** There is one maximisation, over the parameters. Nothing is integrated out; the state of the model is a function of the text, not a variable
with a posterior; the model that the data act on is not made of its own solution. In the terms of the paper it is the learner of Section 2: one concept chosen before the data
(the architecture), the data kept in the weights, and learning curves that are power laws of small exponent (the $0.066$ of Hestness et al. for language models is already in our
SI). This is the sense in which our game is nonlinear and theirs is not.

**(b) What is learned is laid out linearly: yes, as far as it has been measured.** The logarithm of the probability is linear in the last vector by construction. And inside:
a relation between words is one vector offset (Mikolov et al. 2013, King − Man + Woman ≈ Queen); a "concept" is a direction that a linear probe reads and that an added vector
steers (Park et al. 2024); for some relations, and not all, the object is read from the subject by one affine map (Hernandez et al. 2024). In our words these are
*implementations*, and of the simplest kind: a concept acting as a shift by a fixed vector, $e^{sQ}x=x+s\,v$, or as one matrix.

**(c) The function is not linear.** Attention is a ratio of exponentials of bilinear forms, the functions between are nonlinear, and the ascent is not convex. A referee who reads
"transformers are linear" will object, rightly.

So in the paper I would not write "linear games" for them without saying which of the three is meant. A wording that holds: *they play a game with one player, the parameters;
ours has two, the concepts and the knowledge of each sample, and each is made from the other.*

One more finding belongs here, because it says the same from inside the field. When the text comes from a hidden Markov source, a trained transformer holds in its activations,
linearly, the *belief state*, the posterior of the hidden state given the text so far (Shai et al. 2024): our $\pi_t$, normalised. And the ability of large models to learn a
task from a few examples in the prompt has been explained as the implicit inference of a latent "concept" of the document, $p(\text{out}|\text{prompt})=\int p(\text{out}|
\text{concept},\text{prompt})\,p(\text{concept}|\text{prompt})$ (Xie et al. 2022). What these models do when they work is, by these accounts, the inference that we write; they
are not given the operator, and rebuild its action from examples, layer by layer.

### 30.4 Who studied the problem bottom-up, and with what mathematics

| Our word | In the literature on language | With numbers? | Learned from data? |
|---|---|---|---|
| a symbol is an operator, a sentence a product; the evidence | Schützenberger 1961 (words represented by matrices); hidden Markov models; Jaeger 2000, $T_a=M^{\!\top}O_a$, $P=\mathbf 1T_{a_k}\cdots T_{a_0}w_0$ | yes | yes: counts and linear algebra (Jaeger; Hsu, Kakade, Zhang 2012) |
| implementation against concept | Jaeger, Prop. 5: the same process iff $\tau'_a=\varrho\tau_a\varrho^{-1}$ | yes | — |
| a held record and reversible concepts acting on it; a concept known by what it does not move | Harris 1957: kernel sentences and transformations, a transformation defined by the co-occurrences it keeps; Chomsky 1956 | no | no, found by the linguist |
| operators that do not commute, with domains | Lambek 1958 (types); Coecke, Sadrzadeh, Clark 2010 (nouns vectors, adjectives matrices, verbs tensors); Baroni, Zamparelli 2010 (the matrices fitted) | the last two | the matrices, with the grammar given |
| what is told multiplies, what is not told is summed; mixed states | Smolensky 1990 (binding by tensor product, structures by sum); Piedeleu et al. 2015 (an ambiguous word is a density matrix) | yes | partly |
| the tree | phrase structure (Chomsky); trees of tensors (Pestun, Vlassopoulos 2017); the power law (Lin, Tegmark) | yes | — |
| the description $s_k(t)$ and its law; text as what names it | Vendler 1957 (four kinds of verb = four kinds of path in time); Talmy 1988 (verbs and modals as patterns of two forces); Gruber and Jackendoff (GO, BE, STAY, for place, possession, identity; not read); Gärdenfors, Warglien 2012 (an event is a force vector and a result vector; abstract only) | no, or little | no; Siskind 2001 recognises seven verbs in video from changes of contact and support, with logic |

**What I did not find**, in what was read: a symbol as the exponential of a generator on a frame, with one step common to all symbols; a concept of text defined in the form of
Lie and *learned*; the invariants (the eigenvalues, a Lax pair) as what a sentence is whatever its form; the pair forwards and backwards as a wave function; the closure; and
the description of one record (a path of frames of a video) as the record of another stream (its text), with the same operators on both. The pieces exist apart: the operators
with numbers and no concepts (Jaeger), the concepts with no numbers (Harris, Lambek, Vendler, Talmy). This is a statement about some twenty papers, read in part.

### 30.5 What the reading asks of the theory

1. **The gap.** For a held record the correlations along a stream die in $1/(\lambda_0-\lambda_1)$ samples. One frame of fixed size is, by Lin and Tegmark, not a model of text.
   The paper already has what is needed and has not used it: "the description is a record in its turn, with concepts of its own" (Section 3.1). A stream of symbols, the stream
   of the descriptions of its words, the stream of the descriptions of its sentences: each level a stream with its own step $D$, slower than the one below. A ladder of steps in
   geometric progression gives correlations that fall as a power law. To be worked out: whether the exponent follows from the ratios of the steps and of the lengths, which is a
   prediction that can be measured on text.
2. **Types.** Our product $\mathcal T_{w_n}\cdots\mathcal T_{w_1}$ has the order of the words and not their types: every operator acts on the same frame. Lambek's types say that
   an adjective acts on the frame of a noun and a verb ties two frames. In our words: a symbol acts on the frame of one branch of the tree, and a selection says which. This is
   the question, already open, of the order of selections that do not commute.
3. **Text as a description.** The second reading of text, and the one that is ours alone: words name what the description of another record did. A noun names the outcome of a
   selection (Fig. 2: the tree, the vase). An adjective and a preposition give values of its frame (in the middle, to the left, smaller). A verb names the law of its path, and
   Vendler's four kinds are four paths: at rest; moving with no end set; from one place to another; a jump. Talmy's patterns are statements about the two terms of the equation
   of the mean frame, the tendency and the force of the record. On this reading a first test needs no language model: from the path $s_k(t)$ that the learner finds on the video,
   to its words ("the camera turns by 19.5 degrees and moves up"), and back, from the words to a path and from the path to records, which is Eq. 8 read the other way.

These are first thoughts for the later subsection on text, not proposals for the manuscript.

### 30.6 PDFs wanted, each with a link

- Gärdenfors and Warglien, "Using conceptual spaces to model actions and events", J. Semantics 29, 487 (2012). https://lup.lub.lu.se/record/3401333 — the one I would most like
  to read: events as a force vector and a result vector.
- Friston, "The free-energy principle: a unified brain theory?", Nat. Rev. Neurosci. 11, 127 (2010). https://doi.org/10.1038/nrn2787 — cited in 3.3, read only in part.
- Dayan, Hinton, Neal, Zemel, "The Helmholtz machine", Neural Comput. 7, 889 (1995). https://doi.org/10.1162/neco.1995.7.5.889 — cited in 3.3, abstract only.
- I can reach these myself and will read them next: Vaswani et al. 2017 (arXiv:1706.03762); Harris 1976, https://zelligharris.org/A.Theory.of.Lg.Str.76.pdf ; the short paper of
  Jackendoff on GO, BE and STAY, https://preview.aclanthology.org/moar-dois/T75-2006.pdf ; Baroni and Zamparelli 2010, https://aclanthology.org/D10-1115/ ; and the full texts of
  the arXiv papers of `literature_text.md` §2.

## 31. Section 3, first round of polishing (2026-12-07, afternoon)

The user's fourteen points on the new Section 3. Archived before: `archive/games_of_concepts_before_polish1_2026-12-07.tex`, `…_si_before_polish1_…`. Main 41 pages, SI 27, both
clean. Section 3 has now Eqs. 6–21 (the answer to a new record is Eq. 11, and the equations after it moved by one).

| Point | Done |
|---|---|
| 1. names and sources | Kullback and Leibler; Hellmann and Feynman; Feynman with Kac for the sum over paths; Schrödinger (the operator); Born; Heisenberg (with Born and Jordan); Korteweg and de Vries; Kadomtsev and Petviashvili; the virial (Hirschfelder, already read); in the SI Weierstrass, Perron, Frobenius, Jentzsch. **Fourteen bib entries written from memory, marked so, to be verified against a source; none read.** |
| 3. linear orthography | New paragraph in 3.2 before the tree, with Chen cited; the paragraph on the tree now opens "In this tree…". Steps in the SI, paragraph *The description of a path*, with a check on the video. |
| 4. old Eq. 10 | Back at the end of 3.3 as Eq. 11, opened by "Once the game is played the concepts are known". "Nothing of the samples is kept but the generators **and the density of the records in the reference frame**": the second is needed for the posterior and was missing in the earlier sentence. |
| 5. π and β | $\pi_t(\mathbf s)=p(\mathbf z_{1:t},\mathbf s_t=\mathbf s)$ and $\beta_t(\mathbf s)=p(\mathbf z_{t+1:T}\,|\,\mathbf s_t=\mathbf s)$. **β is conditional on the frame, not joint with it**: with the bar, $\pi_t\beta_t=p(\mathbf z_{1:T},\mathbf s_t)$ and $\int\pi_t\beta_t=p(\mathbf z_{1:T})$; with a comma the frame would be counted twice. |
| 6. ζ | $\zeta=\ell/\gamma$, of order one, the logarithm of the probability of the record in units of $\gamma$; $b^{kl}$ of order one; for the point in a white background of variance $v$, $\gamma=A/v$ and $\zeta$ is the record at the place of the frame. |
| 7. τ | $\tau=t$, the number of the sample, a continuous variable in this limit. Not ζ nor inside it: one sample is one unit of imaginary time, with $\mathcal L=\gamma\mathcal L_b$ the generator for one sample. |
| 8. order of the variables | sample first, frame second, everywhere in Section 3 and SI S4: $\ell(\mathbf z_t,\mathbf s)$, $\ell(\tau,\mathbf s)$, $\pi(\tau,\mathbf s)$, $\pi_a(\tau,u_a)$, $\bar\ell_a(\tau,u_a)$, $\bar\ell(\tau,s)$. |
| 9. the bracket and Z | Out of the equation, into the text: $\langle\beta|M|\pi\rangle=\int d\mathbf s\,\beta M\pi$, $Z=\langle\beta|\pi\rangle=\int d\mathbf s\,\beta\pi=p(\mathbf z_{1:T})$. The action is on one line and the pair on the next. |
| 10, 12. ψ₀ and the arguments | $\psi_0(\tau,\mathbf s)$ and $\sigma(\tau,\mathbf s)$ everywhere. See the note below. |
| 11. π(τ,s) against π_t(s) | See the note below. |
| 13. frame coordinates | "A structure has frame coordinates of its own, $u_a(\mathbf s)$: the frame carried by maps of the frame…"; "a product of functions of one frame coordinate each". |
| 14. $M_\mu$ | Introduced with the frame coordinates: each map $\mu$ has a generator $M_\mu=v^\mu_k(\mathbf s)p_k$ and an amount $a_\mu$, and carries a function as $e^{a_\mu M_\mu}$; $M_\mu=p_k$ for the shifts, $(s-m)_kp_l$ for the linear maps. $M_\mu$ is then used through the packet; $M$ without index stays for one generator (Eq. 17, the equation of Heisenberg for any operator). |

**Note on 10–12.** *Is the ψ of the action the ψ₀ of the held record?* For a record that is held, yes. Along a stream whose records change it depends on the sample:
$\psi_0(\tau,\mathbf s)^2=\pi\beta/Z$ is the posterior of the frame of sample $\tau$ given all the records. It is the same object, the square root of that posterior, and the third
of Eqs. 13 says so for the held record; so one symbol is right, with $\tau$ among its arguments, and the text now says that for a held record it does not depend on $\tau$ and is
the eigenfunction. The trial function of the packet stays $\Psi$, since it is an approximation to $\psi_0$ and not $\psi_0$. *Are π and β of the action new quantities?* No: they
are $\pi_t$ and $\beta_t$ themselves with the number of the sample taken as continuous, and they are functions of the frame, not operators. The text says: "the recursions of
Eq. 12 become equations in τ for the same two functions, $\pi(\tau,\mathbf s)=\pi_t(\mathbf s)$ and $\beta(\tau,\mathbf s)=\beta_t(\mathbf s)$ at $t=\tau$". They depend on the
records through $\ell$, and as functions on $\tau$ and $\mathbf s$.

**The linear orthography, checked** (`theory_figures/check_chen_series.py`). Chen 1957 was read in full today. On the 36 frames of the video, taken as steps in the two shifts
and the rotation: the sum over the words reproduces the ordered product of the steps, to $2\times10^{-8}$ with words of up to seven letters; the same integrals reproduce it in
another implementation (the adjoint); the series of the two halves multiply to the series of the whole; nothing changes with the pace. **One thing to keep in mind for the
numerics**: the frame of Eq. 8, the coordinates of the one exponential, is not the sum of the steps when the generators do not commute. For the video the sums are $(-15,4)$
pixels and $19.5$ degrees, and the coordinates of the logarithm are $(-16.72,4.20)$ pixels and the same angle; the difference is the areas times the commutators, which give
$(-16.73,4.17)$. The grid of the loop (a rotation, then a window) is a third set of coordinates. The description by words is the one that does not depend on this choice.

**What the paragraph does not say**, by the standing rule: that learning or language in people follows this structure. It says that a record is written as a line of text is.

## 32. Where we stand with the free-energy principle; the Lie algebras of grammars; verbs as generators (2026-12-07, evening)

Seven PDFs from the user, read in full: notes in `literature_text.md` §4. Bib comments updated (Friston, Dayan et al., Gärdenfors–Warglien, Harris 1976 now read in full; three
new entries for the papers of Marcolli and co-authors; Jackendoff 1975 through a summary only). No change to the manuscript.

### 32.1 Friston 2010: where we stand

**What is the same.** The quantity and the two moves. His free energy is our $-\mathcal F$ of Eq. 10, his "perception" our posterior of each sample, his "learning" our step on the
unknowns, and the sentence of Section 3.3 that credits him is accurate as it stands. His hidden states with equations of motion are our frame along a stream; his parameters are
our generators and density of the held record; his precisions are our step $D$ and the variance of the background; his hierarchy of levels is our "a description is a record in
its turn".

**Where we go further, for perception and learning.**
1. *Exact against Gaussian.* He cannot evaluate the posterior, assumes a Gaussian recognition density and lets its mean descend the free energy (predictive coding); the
   divergence from the true posterior stays. We have the posterior itself, from a linear equation, and the bound is reached. His assumption has a counterpart in our theory, the
   Gaussian packet, with its error measured (it misses 0.4% to 1.35% of the evidence in the cases of §27).
2. *The same variational principle, named.* He takes the free energy from Feynman's variational method. For a stream our bound (§27) is
   $\ln p\ge\int d\tau\,[\langle\ell\rangle-D\!\int(\nabla\psi)^2-\tfrac14D^{-1}\langle v^2\rangle]+\dots$: the first term is his *accuracy*, the other two his *complexity*, the
   divergence of the recognition process from the prior walk. So complexity is the kinetic energy of the wave function and accuracy minus its potential energy; for a held record
   the bound is $\lambda_0\ge\langle\Psi|\mathcal L|\Psi\rangle$, the variational principle for the ground state, and his free energy for each sample is minus this quotient.
3. *Forwards and backwards.* His recognition runs with the input. The pair $\pi$, $\beta$, and with it the wave function, the action, the equation of Heisenberg, are not there.
4. *A structured model.* His generative model is any nonlinear state-space model, "entailed by the agent". Ours is a group acting on a held record, which is what gives
   concept, implementation and description, the invariants, the hierarchy of flows and records in closed form. None of these is in the review.

**Where he has what we do not.**
1. *Action.* The agent changes what it senses so that its predictions come true; goals are priors; value is minus surprise. Our learner does not act.
2. *A law for the motion of the hidden states.* His $\dot x=f(x,v,\theta)+w$; ours is $f=0$, a walk. In our theory the drift comes from the records, through the phase; a prior law
   of the path is left to the next level.
3. *Evidence over models.* He integrates over the parameters as well, so that the bound carries a penalty for complexity of the model, and uses it to compare models. We take the
   best value of the generators. Our count of concepts ("the least number that leaves a held record and a background") is a stopping rule; the evidence integrated over the
   generators would be the principled form of it. **This is the one idea I would take from the review into our theory.**

**What stays out.** His is a claim about the brain; by the standing rule ours is not. He himself writes that if the principle only unifies existing theories its contribution is
"probably not a lot"; ours is narrower and can be wrong in a test.

**Dayan et al. 1995** adds two things: their Figure 2 is the game of Section 3.3 drawn, with its local maxima (a source to cite where we say that the evidence can have more than
one maximum); and the shifter, a test whose hidden structure is one shift and one selection (added to `numerical benchmark tests.md`).

### 32.2 The Lie algebras of grammars (Marcolli and co-authors)

They are Lie algebras, and not ours. In ours the elements are generators that act on records, with a continuous amount for each and a probability on the amounts. In theirs the
elements are trees or graphs, the product is "insert this tree into that one, summed over the places", and there is no record, no number and nothing learned. The user's reading,
"they work on graphs and are quite abstract", is right. They are the algebra of the scaffold: of how a hierarchy is put together. That is the part we have least of (the order of
selections that do not commute; types, §30.5), so they are complementary. Three bridges that can be made exact:

1. **Words for matrices, trees for maps.** Chen's description is indexed by words because matrices multiply associatively. Our maps of the packet are vector fields,
   $M_\mu=v^\mu_k(\mathbf s)p_k$, and vector fields carry exactly the product of these papers: $v\triangleright w=v_l\partial_lw_k$ is pre-Lie, its commutator is the bracket of the
   fields, and the free pre-Lie algebra is that of rooted trees (Chapoton and Livernet 2001, recalled in the TAG paper). The composition of flows of maps that are not linear is
   then a series over *trees* of generators, as the composition of matrices is a series over words. **From memory, to be read before use:** this is the series of Butcher for
   differential equations and the "branched" form of the iterated integrals (Gubinelli). If it holds as I state it, the linear orthography of Section 3.2 is the case of linear
   maps, and its general form is written on trees: the tree of Fig. 2 would then be literal.
2. **The logarithm of a line of letters is a sum over bracketings.** Chen's Theorem 4.2 says that $\ln\theta$ is a Lie element: a combination of repeated commutators, and a
   repeated commutator is a binary tree with the generators on its leaves. Merge builds the binary trees with lexical items on the leaves. The two differ in the rule at a node
   (antisymmetric with Jacobi, against symmetric), so this is a likeness of form, not an identity; but it says where a hierarchy is hidden in a linear writing, and it is the
   same statement as theirs that the order of the words is added to the structure and is not in it.
3. **A selection is a term of their coproduct.** $\Delta(T)=\sum_vT_v\otimes T/T_v$: every way of taking a part out, with what is left. Our selection carries a record to a part
   of it, "and the rest of the record is on its other outcomes". Their Hopf algebra is a ready bookkeeping for selections in sequence, which we lack. And adjoining (TAG), a
   tree inserted *inside* another, is what Eq. 8 does when one more concept is learned: the new generators enter between the known ones and the held record.

Marcolli, Chomsky and Berwick end by asking for a characterisation of Merge by an optimality, "of the same conceptual nature as the least action principle", and leave it open.
The evidence is a candidate they do not consider.

### 32.3 Verbs as generators (Gärdenfors–Warglien, Jackendoff, Harris 1976)

The reading of §30.5(3), text as a description, has support in three independent places. *An event category is a map from the action and the state of the patient to its new
state, continuous in both* (Gärdenfors and Warglien): this is a generator with its amount. *Verbs are GO, BE, STAY in a space of place, of possession or of identity*
(Jackendoff): kinds of path, in kinds of frame. *A word is an operator known by the likelihoods it gives to its arguments, and what can be dropped is what is nearly certain*
(Harris): the evidence, and its gauge. None has numbers or a way to learn. A dictionary to keep:

| In words | In our terms |
|---|---|
| noun | the outcome of a selection, with a frame of its own |
| adjective | a region of one coordinate of that frame |
| result verb (move, stretch) | a displacement of the frame, $\Delta s$ |
| manner verb (push, hit) | the force, the term $-2D\langle\partial\ell\rangle$, or the generator $M_\mu$ that acts |
| state, activity, accomplishment, achievement | $s$ constant; moving with no end; from one place to another; a jump |
| place, possession, identity | a frame of a unitary concept; a relation of two frames; the label of a selection |
| zeroing, pronoun | a symbol of high probability given the frame, dropped; the gauge |

### 32.4 Not done

- **The fourteen bib entries written from memory are still not verified.** Pages composed by hand cannot be opened in this session; each has to be found by a search. Next round.
- **Vaswani et al. 2017 and Baroni–Zamparelli 2010 not read**, for the same reason: the user's PDF or link is needed (https://arxiv.org/abs/1706.03762 ,
  https://aclanthology.org/D10-1115/).
- To read for bridge 1 of §32.2, if the user wants to follow it: Chapoton and Livernet, "Pre-Lie algebras and the rooted trees operad", Int. Math. Res. Not. 2001, 395; Gubinelli,
  "Ramification of rough paths", J. Differential Equations 248, 693 (2010) (**reference from memory**).

## 33. Section 3, second round: the count of concepts, the bound of a stream, the game step by step (2026-12-07, evening)

Archived before: `archive/games_of_concepts_before_polish2_2026-12-07.tex` (and `_si`). Main 43 pages, SI 28, clean. Section 3 has now five subsections and Eqs. 6–23.

1. **The bound of a stream, with the link to Friston** (user's point 1): new last paragraph of 3.4, Eq. 22 (the earlier Eq. 50). Accuracy is $\langle\ell\rangle$; complexity is the
   kinetic energy of the width, $D\int(\nabla\psi)^2$, and of the motion, of a mass $1/2D$; a packet is a trial pair in the bound and what it misses is measured ($1.4\%$ for the
   Gaussian packet on the moving record of `check_packet_stream.py`); for a held record $\lambda_0\ge\langle\Psi|\mathcal L|\Psi\rangle$. Derivation in the SI (*The bound of a
   stream*), four lines from the divergence of two diffusions.
2. **Evidence over models** (point 2): in 3.3, as a paragraph after Eq. 10 and before the answer to a new record. *Not at the very beginning* of 3.2 or 3.3, because it needs the
   evidence $L[\theta]$, which is defined in Eq. 9; it is tied back to the "least number" of the first paragraph of 3.3. $L_n=\ln\int d\theta_n\,p(\theta_n)e^{L[\theta_n]}=
   L[\hat\theta_n]-\frac12d_n\ln B+\dots$; SI (*The number of concepts*) and `check_model_evidence.py`: the terms left do not grow with $B$ ($-3.37$ from $10^3$ to $10^6$ samples),
   and with data of two unknowns the best evidence keeps rising with $n$ while the integrated one is largest at $n=2$. **Not yet run on our own game** (the video with two shifts,
   with the rotation, with the dilation): that is the test to do when numerics resume; the unknowns along the gauge are not to be counted.
3. **The law of motion** (point 3): a clarification. Two different things. (a) A *prior* law of motion for the hidden states, $\dot x=f(x)+w$: Friston has it; we have a walk,
   $f=0$. (b) The *exact* motion of the posterior that the records produce, and records in closed form that move (the equation of Heisenberg for the mean frame, the solitons of
   Eq. 20 at the velocity $-D(\kappa_1+\kappa_2)$): we have it, he does not; this is the one to emphasise, as the user says, later. On (a), a note for later: a drift that derives
   from a potential, $f=2D\nabla\varphi$, is removed by $\pi=e^{\varphi}\chi$, which leaves $\partial_\tau\chi=D\nabla^2\chi+[\ell-D\nabla^2\varphi-D(\nabla\varphi)^2]\chi$
   (checked by hand): such a prior law of motion is one more record, and needs no new theory.
4. **The game, step by step** (point 4): new subsection 3.5, 46 lines and one set of equations, about 1.1 pages. First step (i)–(v) with the equations of Section 3 that each
   uses (8; 15; 12; 13 with 18 and 19; then the closure); the closure is Eq. 23 (the earlier Eq. 40) with its Gaussian case inline, as the derivative of the evidence (Eq. 14) and as
   the condition of Nishimori; then the second step, one maximisation, the order of the start, and the video of Fig. 2. Derivation of the closure and of the Nishimori property in
   the SI (*The closure*). Left in the earlier section and the earlier SI: the first guesses in detail, the means of acceleration (Pulay, Anderson, Car–Parrinello, annealing), the
   choices that the loop does not make, the figures of the solitons and of the two steps.

**Vaswani et al. 2017** (user's PDF, pages 1–7 read): the description of the transformer in §30.2 stands, with these precisions: the original is an encoder and a decoder for
translation; attention is $\mathrm{softmax}(QK^{\!\top}/\sqrt{d_k})V$ with several heads; each sub-layer is added to its input and normalised; the output is a linear map and a
softmax. One thing I had not said and that matters to us: **the one concept a transformer is given by construction is the shift of position, in its diagonal implementation.**
Positions are coded by pairs $(\sin\omega_i\,pos,\cos\omega_i\,pos)$, chosen, they write, because the code of $pos+k$ is a linear function of the code of $pos$: the shift acts on
each pair as a rotation, which is Eq. 6 of our Section 3 [*withdrawn 12-07, night: it is the left side of Eq. 6 only, in discrete form, a label of the order that is given and not learned; see §34*]. And the $\omega_i$ are in geometric progression, wavelengths from $2\pi$ to $10000\cdot2\pi$: a ladder of scales, as in
§30.5(1). Everything else is learned as matrices.

## 34. Text: a first theory, to brainstorm (2026-12-07, night)

Not for the manuscript. Check: `theory_figures/check_text_operator.py` (one frame parameter, three symbols). Papers read today: Baroni–Zamparelli 2010 (user's PDF, in part);
Arora et al. 2016 and Belanger–Kakade 2015 (abstracts and one section, from a search).

**Taken from the user.** (i) Friston's law of motion is a walk with a memory, as ours; not a difference to worry about. (ii) The code of position in a transformer is the left
side of Eq. 6 in discrete form, given and not learned: a label of the order, absent in the transformers for which the order does not matter. What is learned is attention, all to
all, as matrices, near and far alike. My sentence in §33, "which is Eq. 6 of our Section 3", claimed too much and is withdrawn.

### 34.1 The root: a symbol is the outcome of a selection

A text is a stream $w_1\dots w_T$ of symbols. Put a frame $\mathbf s$ behind it, "what is being said", walking with a step $D$. A symbol is emitted with probability
$e^{\ell_w(\mathbf s)}$, and $\sum_we^{\ell_w(\mathbf s)}=1$ at every frame: the symbols are the outcomes of one selection concept, and **a text is a stream of labels that are
told**. Everything of Section 3.4 then holds as it stands, with $\mathcal T_w=e^{\ell_w}e^{D^{kl}p_kp_l}$:
- the evidence of a text is $\int d\mathbf s\,\mathcal T_{w_T}\cdots\mathcal T_{w_1}\pi_0$, and the probability of the next symbol $\int e^{\ell_w}e^{Dpp}\pi_t/\int\pi_t$;
- $\pi_t$ is what the text so far says of the frame, $\pi_t\beta_t$ what the whole text says. The models that predict the next token work with the first, the models that fill a
  masked token with the second; a masked symbol is a label that is not told, and is summed: a mixed state;
- summed over the symbols the operators give the step alone, $\sum_w\mathcal T_w=e^{Dpp}$.
With a frame of a few states this is the hidden Markov model, and Jaeger's operators.

### 34.2 A text is a path, and its operator a series over its words

For small steps $\mathcal T_w=e^{X_w}$ with $X_w=D^{kl}p_kp_l+\ell_w$, and the alphabet of the text is the alphabet of Chen's letters. With the latest symbol on the left,
$$\ln\big(e^{X_{w_T}}\cdots e^{X_{w_1}}\big)=\sum_wn_wX_w+\tfrac12\sum_{t<t'}\big[X_{w_{t'}},X_{w_t}\big]+\dots$$
The first term has only the counts $n_w$: a bag of words, in which the order does not matter. The order enters with the commutators, and
$[X_w,X_{w'}]=[D^{kl}p_kp_l,\ell_{w'}-\ell_w]$ is an operator of the first order in $p$: it moves the frame. **To the first order a text is its counts; to the second, the order of
its words is a motion of the frame.**

### 34.3 The simplest potential: log-linear

$\ell_w(\mathbf s)=\mathbf u_w\cdot\mathbf s-A(\mathbf s)$, $A=\ln\sum_we^{\mathbf u_w\cdot\mathbf s}$, with $\mathbf u_w$ the vector of the word. **This is the generative model of
Arora et al. 2016** (a discourse vector in a slow random walk, each word emitted with probability $\propto e^{\langle c_t,v_w\rangle}$), which they use to obtain the statistics of
co-occurrence in closed form and from them the word vectors; in what was read (abstract and the opening of their Section 2) they do not run the inference, to be confirmed on the full text. What our operator adds, each checked:
1. $[X_w,X_{w'}]=2D^{kl}(\mathbf u_{w'}-\mathbf u_w)_k\,p_l$ exactly, whatever $A$ (to $10^{-14}$). **The commutator of two words is the shift of the frame along the difference of
   their vectors.** The offsets of Mikolov are generators.
2. To the second order the operator of a text is the exponential of $T(D\,p^2-A)+\big(\sum_t\mathbf u_{w_t}\big)\!\cdot\mathbf s+D\big(\sum_t(T+1-2t)\,\mathbf u_{w_t}\big)\!\cdot\mathbf p$:
   the sum of the vectors of its words, and the sum of the same vectors weighted by their place in the text. The description of a text by the words of Chen is a ladder of moments of
   position.
3. Read "x y" or "y x" from the same start: the frame ends nearer to the later symbol, by $2D(u_y-u_x)$ times a gain below one that tends to one for weak symbols. Measured
   $0.063$, $0.034$, $0.031$ for the three pairs, against $0.092$, $0.048$, $0.044$ without the gain (ratio $0.69$ to $0.71$; in a harmonic well the gain is $S_2/(S_1+2D)=0.658$
   with $S_1$, $S_2$ the variances after one and two symbols, and the operator on the grid gives the same shift to five figures, $0.06055$). The two orders have different probabilities ($0.0884$ and $0.0894$ for a, b).
4. Eq. 14 for the vector of a word: $\partial\ln p/\partial\mathbf u_w=\sum_{t:\,w_t=w}\langle\mathbf s\rangle_t-\sum_t\langle p(w|\mathbf s)\,\mathbf s\rangle_t$. The vector moves
   to the mean frame where the word occurs and away from where it was expected, with the posterior of both sides.
5. The series of §34.2 on the text "abcacbba": with the counts alone the logarithm is off by $1.1\times10^{-4}$ of its size for symbols acting for a time $0.05$, and by half of
   that with the ordered pairs; at a time $0.2$ the gain is only 17%. On a grid $p^2$ is large and the series is slow; it is a statement about weak symbols.

### 34.4 The harmonic limit is solved

With $A\simeq\frac12\mathbf s\cdot C\mathbf s$, $C$ the covariance of the vectors of the words (the vectors counted from their mean), every operator is of degree two at most in $\mathbf s$ and $\mathbf p$. These close
under commutation, so that by Chen's theorem the operator of a whole text is one exponential in a finite algebra, and a Gaussian stays Gaussian. The recursion is that of Kalman
(agreement with the operator on a grid to $2\times10^{-16}$): the mean frame is the sum of the vectors of the words read, each weighted by a factor $\rho$ for every word read
after it ($\rho=0.83$ in the check, a memory of five symbols). This limit is the linear dynamical system for text of Belanger and Kakade 2015. It has a gap, and its
correlations fall exponentially: by Lin and Tegmark it is not yet language.

**The memory is the inverse of the gap.** The mean operator of a symbol is here $L=Dp^2-\frac12cs^2$, the harmonic oscillator, with gap $\sqrt{2Dc}$. The factor of the recursion
is $\rho=e^{-\sqrt{2Dc}}$ to leading order, and the frame remembers $1/\sqrt{2Dc}$ symbols: $5.28$, $16.67$, $52.71$ from the recursion for $D=0.02$, $0.002$, $0.0002$, against
$5.27$, $16.67$, $52.70$, and the gap of $L$ on a grid is $0.18973$, $0.06000$, $0.01897$. Two things set the memory of a frame coordinate: its step $D$, and how strongly the
words pin it, $c$, the variance of the word vectors along it. A coordinate that is held ($D\to0$) is never forgotten. *A thought, not checked:* with many coordinates the
correlation of a text is a sum of exponentials, one for each gap $\sqrt{2D_kc_k}$, and a power law asks for gaps down to zero with a scale-free density: the ladder of §30.5 may
be read from the spectrum of the covariance of the word vectors and of the steps. This can be set against a measured spectrum.

### 34.5 Kinds of words as degrees (a conjecture)

In the algebra of §34.4 there are three kinds of element, and the literature has met each. *Degree one*, $\mathbf u\cdot\mathbf s$: a force on the frame, a vector; names. *Degree
two on one frame*, $s_kB_{kl}p_l$: a linear map of the frame, the $M_\mu=(s-m)_kp_l$ of our packet; "adjectives are matrices" (Baroni and Zamparelli fit one matrix for each
adjective from pairs noun, adjective-noun, and the pair is recovered better than by adding or multiplying vectors: median rank 170 against 257 and above 1000; one matrix for all
adjectives fails). *Degree two across two frames*, $\mathbf s^{(1)}\!\cdot C\,\mathbf s^{(2)}$: a coupling of the frames of two things; verbs, the tensors of Coecke et al. All of
it stays solved. What we would add to Baroni and Zamparelli: an adjective as $e^{aM}$ with an amount. Their seven adjectives of size (big, great, huge, large, major, small,
little) should then be one generator with seven amounts, the logarithms of their matrices proportional, with small and little of the other sign. A test on their own data.

### 34.6 Where the theory of Section 3 is needed

(i) $A$ is not a single well: several wells are kinds of text, and choosing one is a selection that is not told (mixed states). (ii) The power law: the path of the frame of one
level as the record of the next, each level with a slower step (§30.5). (iii) Hundreds of frame coordinates: the packet of Eqs. 19–21, as many problems of one coordinate.
(iv) Words as records, Eq. 8: $\mathbf z_t=e^{s_kQ^k}\bar{\mathbf z}$ with $\bar{\mathbf z}$ the lemma and $s_k$ its inflection; agreement between two words is then the memory
of a frame coordinate along the stream, one with a small step.

### 34.7 To decide together

a. Which reading first: text as its own stream (this section), or text as the description of a video (§30.5, §32.3)? The first is solved at the harmonic level and meets known
   models, which is where to compare; the second is the claim that is ours alone.
b. Letters or words. With letters (27 symbols) and one or two frame coordinates the exact operator runs on a grid, and the evidence for each symbol is Shannon's entropy, to be
   set against his numbers: a first test with nothing approximated.
c. What is held, in a text: a topic, a kernel sentence of Harris, or nothing.
d. Whether the frame of a text is a space or a tree.

### 34.8 Papers wanted (links)

- Arora, Li, Liang, Ma, Risteski, "A latent variable model approach to PMI-based word embeddings", TACL 4, 385 (2016). https://arxiv.org/abs/1502.03520v8
- Belanger, Kakade, "A linear dynamical system model for text", ICML 2015. https://arxiv.org/abs/1502.04081
- Mnih, Hinton, "Three new graphical models for statistical language modelling", ICML 2007, 641–648 (the log-linear model that Arora et al. start from).
  https://www.cs.utoronto.ca/~hinton/absps/threenew.pdf
- Chapoton, Livernet, "Pre-Lie algebras and the rooted trees operad", Int. Math. Res. Not. 2001 (trees for maps as words for matrices; the bridge to Marcolli of §32).
  https://arxiv.org/pdf/math/0002069v2
- Gubinelli, "Ramification of rough paths", J. Differential Equations 248, 693–721 (2010) (Chen's series on trees). https://arxiv.org/abs/math/0610300

### 34.9 Against attention (a thought, after the user's point on transformers)

[*Refined in §35: the softmax of attention is the posterior of a selection; the pair term below is the linear attention.*]

The second term of the series of §34.2 is a sum over all ordered pairs of symbols, near and far with the same weight, of a matrix that depends on the two symbols: the commutator.
The third term is a sum over triples, with nested commutators, and so on. Attention is also a sum over all pairs of a matrix of the two symbols, and it reaches triples by
stacking layers. The difference is the one the user states: in a transformer the matrices of the pairs are free and learned, and the order comes in from a label. In the series
the matrices of the pairs are fixed by the generators (their constants of structure), and the order comes in from the sign of the commutator. With the log-linear potential the
pair term reduces to the moment of position of §34.3, point 2. For a general potential $[X_w,X_{w'}]=D^{kl}\big(2\,\partial_k(\ell_{w'}-\ell_w)\,p_l+\partial_k\partial_l(\ell_{w'}-\ell_w)\big)$:
a map of the frame of the form $M_\mu=v^\mu_k(\mathbf s)p_k$ of Section 3.4, with the field $2D\nabla(\ell_{w'}-\ell_w)$, the gradient of the log-odds of the two symbols. *To
check before any use:* whether the learned matrices of pairs of a small transformer trained on a stream from this model are close to these commutators.

## 35. Where self-attention is in our model (2026-12-07, night, second)

Not for the manuscript. Check: `theory_figures/check_attention_selection.py`. The papers named here are read only as abstracts, from searches; the list with links is in
`literature_text.md` §6. The user's line: take the best model of today, the transformer; what it has that the others do not is self-attention; find it in our model first.

### 35.1 Self-attention is a selection, and what is selected is an earlier record

Take Eq. 8 with one change: the held record is not one, it is chosen among the records of the context. For the record $i$,
$$\mathbf z_i=e^{s_kQ^k}\mathbf x_j+\mathbf e,\qquad\mathbf F_i=e^{s_kR^k}\mathbf x_j+\boldsymbol\eta,$$
with $j$ hidden among the earlier records, prior $p_j$, and noise of variance $\sigma^2$. The hidden variables of a record are which record it is read against, and by which
transformation. With $G=e^{s_kQ^k}$ and $R=e^{s_kR^k}$ at one value of the amounts, Bayes gives
$$a_{ij}=p(j\,|\,\mathbf z_i)=\operatorname{softmax}_j\Big(\frac{\mathbf z_i\cdot G\mathbf x_j}{\sigma^2}-\frac{|G\mathbf x_j|^2}{2\sigma^2}+\ln p_j\Big),\qquad\langle\mathbf F_i\rangle=\sum_ja_{ij}\,R\,\mathbf x_j .$$
This is one head of attention, and the second formula is our Eq. 11, the answer to a new record. [*12-08: the two matrices of a head are implementations, tables of numbers in a basis; a transformer learns implementations and not concepts. See §36.1.*] Checked against Bayes to $10^{-16}$; for $G$ a rotation and records of unit
norm the second term drops.

| transformer | our Section 3 |
|---|---|
| the tokens of the context | the held records, several |
| the weights of attention, a softmax over the positions | the posterior of a selection concept |
| the matrix of the pair, query–key | the implementation of the concept on the record, $e^{sQ}$, over the noise |
| the matrix of the output, output–value | the implementation of the same concept on the answer, $e^{sR}$ |
| the temperature | the variance of the noise |
| the bias of relative position | the prior of the selection |
| the heads | the values of the amount, or the generators (§35.3) |
| the causal mask; no mask | the selection among the earlier records ($\pi$); among all ($\pi\beta$) |

**What is known.** That attention is the posterior of a mixture: Movellan and Gabbur 2020 (transformers as maximum a posteriori estimators of mixtures of Gaussians), Ramsauer
et al. 2020 (the update of a Hopfield network with continuous states), Singh and Buckley 2023 (an expectation over the possible structures of connection), Agarwal, Dalal and
Misra 2025–26 (the weights as responsibilities, an E step; the values as an M step). **What is ours:** its place among the three kinds of concept; the two matrices of a head as
the two implementations $Q$ and $R$ of one concept, on the record and on the answer, as in Eq. 8; the amount and the generator behind the matrix.

### 35.2 The weight is the step of the walk between two records

$a_{ij}\propto p_j\,\langle\mathbf z_i|\,e^{D\,p^2}\,|G\mathbf x_j\rangle$ with $D=\sigma^2/2$ and $p$ the derivative in the space of the records. It is the operator of Eq. 12, taken
between every pair of records in place of between two consecutive times (on a grid: agreement to $7\times10^{-5}$, the error of the grid). The all-to-all matrix of attention is the
matrix of the elements of one step.

### 35.3 Heads as amounts

With the amount $s$ hidden too, prior of variance $v$, the posterior of $j$ is a sum over $s$. Heads placed at $H$ values of $s$ give it to $2\times10^{-2}$ with one head,
$7\times10^{-4}$ with five, $8\times10^{-5}$ with nine ($v=0.25$). Several heads are a sum over the amount of one concept; for small amounts, one head for each generator, with the
form $\mathbf z_i\cdot Q^k\mathbf x_j$.

### 35.4 What the selection does to the memory

A walk that starts from the previous symbol has a gap, and a memory $1/\sqrt{2Dc}$ (§34.4). Let it start from a selected earlier record instead, at a distance $d$ drawn from
$p(d)$: $s_t=\rho\,s_{t-d}+\xi_t$. Then $C(\tau)=\rho\sum_dp(d)\,C(|\tau-d|)$, and for large $\tau$ $C(\tau)\to\rho\,S\,p(\tau)/(1-\rho)$ with $S$ the sum of $C$ over all
separations: **the correlation falls as the law of the selection.** For $\rho=0.8$ and $p(d)\propto d^{-3/2}$: $C(100)=1.4\times10^{-2}$, against $2\times10^{-10}$ for the chain;
local slope of $\ln C$ against $\ln\tau$ $-1.19$, $-1.33$, $-1.41$ over the three decades up to 3000, moving to $-1.5$; $C/p$ = 38, 53, 65, 71 moving to 79.8; a simulation of
$1.5\times10^6$ steps agrees with the equation to $0.002$. In a transformer the selection is by content and has no scale of its own. This is the user's "near and long range
interactions as matrices", and it is how attention answers the gap problem of Lin and Tegmark: the line of the text becomes a tree, each word hanging from the word it selects.
Nichani, Damian and Lee 2024 prove that gradient descent on a two-layer transformer puts the hidden graph of the data in the first layer of attention. For us the linear
orthography of Section 3 is the case in which every record selects the one before.

### 35.5 Layers, and the pair term

One layer of attention on the tokens is Eq. 11 with the tokens as records: the "skip-trigram" of Elhage et al. 2021. In two layers the record that is matched is a description, a
token with the one before it, and the head that copies what followed the earlier match (the induction head of Olsson et al. 2022) is the answer to a new record taken on
descriptions: the ladder of §30.5. The pair term of the series of §34.9 is not this: it has no softmax, and it is the *linear* attention of von Oswald et al. 2023. The softmax
is the mark of a selection.

### 35.6 What differs

(i) The matrices of a head are free; ours are exponentials of generators with amounts. (ii) Learning: the weights of attention are an E step and the gradient an M step (Agarwal
et al., second paper); ours is the closure of Eq. 23. (iii) A transformer learns the two matrices of a head as two tables; in Eq. 8 they are one concept. (iv) What is selected
in the weights and not in the context (the feed-forward layers; Bietti et al. 2023 read the matrices as associative memories) is, for us, a selection among held records that
were learned.

### 35.7 The scaling law and Fig. 1

Kaplan et al. 2020: the loss of transformers on text falls as $N^{-0.076}$ in the parameters and $D^{-0.095}$ in the tokens. Read with the law of the samples, exponent $2\nu/N$:
$N/2\nu=13.2$ and $10.5$, that is 53 and 42 components for $\nu=2$, and factors of 9139 and 1475 to halve the loss. They are of the order of the factors of Fig. 1a for language (1600 for
characters, 36000 for words, from the exponents of Hestness et al.). *A reading, not a derivation:* by this measure the transformer selects as a learner by concepts does, and learns its matrices
as a predictor does, by fixed points in some tens of components. The loss of Kaplan is a cross-entropy and ours an error; the two must be put on one footing first.

### 35.8 Proposal for the next step

1. The smallest model with attention in it: a stream in which each record is a transformed copy of a selected earlier record. Its evidence is exact, a sum over the earlier
   records for each record, and the closure gives $Q$ and $R$.
2. Then the same with the selection acting on descriptions (two levels).
3. In the numerics, later: whether the two matrices of a head of a one-layer transformer trained on such a stream are $e^{sQ}/\sigma^2$ and $e^{sR}$.

### 35.9 To decide

a. Whether "a selection among the records of the context" is the place of attention for the user too.
b. Which papers of `literature_text.md` §6 to gather first (eight are marked).

## 36. The tree and its leaves; where the text sits (2026-12-08)

Manuscript edited on the user's points 2 and 3 (archive `games_of_concepts_before_fixed_points_2026-12-08.tex`, script `work/polish3.py`): a closing paragraph in Section 2 and five
sentences at the end of the paragraph on the implementation in Section 3.1. The rest of this section is not for the manuscript. Checks: `theory_figures/check_text_field.py`. Papers:
the user's nine PDFs (how much of each was read is in `literature_text.md` §7) and abstracts from searches (§8).

### 36.1 Taken from the user

(i) **The tree.** Each of the works read is a leaf, reached from our equations by fixing things. First go down to a leaf, to see that the root is sound; then see where the leaf stops;
then take another turn, to a leaf that is new. The connection to the leaves is not discussed in the paper. (ii) **Fixed points.** Every learner keeps something that does not move
(samples, weights, parameters) and interpolates around it; ours too, Eq. 11, around $Q$, $R$ and the held records. What is searched is the learning with the fewest. (iii) **Concept and
implementation.** The matrices of a transformer are implementations: numbers in a basis, valid for the data and the representation they were trained on. A transformer learns
implementations and not concepts. My table of §35.1 said "the implementation $Q$ of the concept" for the matrix of a pair; the right reading is that a head holds two tables of
numbers, and that nothing in it is the left side of Eq. 6. Chughtai, Chan and Nanda 2023 (read: abstract and introduction) give the evidence on groups: networks trained on the
composition of a finite group use matrices of its representations, and which representations, and in which order they appear, changes from one random start to another.

**Lines that the new paragraph of Section 2 leaves to adjust, not applied:** after Eq. 11, "No fixed point is consulted, and nothing of the samples is kept but the generators and the
density of the records in the reference frame" could read "No sample is consulted. What is kept is the generators and the density of the records in the reference frame, and the
answer is an interpolation around them with the weights of the posterior"; in the opening of Section 3, "A function that is not held at points" could read "A function that is held
at one of its values only".

### 36.2 Movellan and Gabbur 2020, read in full (6 pages, no experiments)

**The model.** $n$ units; unit $i$ receives a query $\mathbf q$ and returns a value $\mathbf v$; $p_i(\mathbf q,\mathbf v)=\sum_j\pi_{ij}\,p(\mathbf q|u_j)\,p(\mathbf v|u_j)$, a mixture
over which unit $u_j$ is active, with Gaussians around a key $\boldsymbol\xi_j$ and an expected value $\boldsymbol\mu_j$ (their Eqs. 2, 8, 9). The value is the most probable one given
the query, found by EM: their Eq. 4 is the auxiliary function $\sum_jw_{ij}\ln p_i(u_j,\mathbf q,\mathbf v)$ with $w_{ij}=p_i(u_j|\mathbf q,\mathbf v)$ (Eq. 5), and the step is
$\mathbf v=\sum_jw_{ij}\boldsymbol\mu_j$ (Eq. 14). With equal precisions, priors tied to the lengths of the keys, and the precision of the values to zero, $w_{ij}=\operatorname{softmax}_j(\alpha\,\boldsymbol\xi_j\!\cdot\mathbf q)$:
one step, the transformer (Eqs. 20, 21). Keys and expected values are "parameterized, embedded in a deep network and trained off-line using stochastic gradient descent".

**What they propose beyond the transformer.** More than one EM step with the values in the weights; keys adapted at inference to the queries received, with a Gaussian prior on the
keys (Eq. 29); values, precisions and priors adapted when some values are given at inference (Eqs. 35 to 38). No test of any of them in the paper.

**Where my reading differs from the user's, to be settled together.** (a) Their Eq. 4 is the bound of EM. The weights on $\ln p$ are the posterior of the hidden unit, their Eq. 5.
Our Eq. 10 has the same weight, the posterior of the frame, in front of the same logarithm: it is the same first principle, applied to a hidden variable that is discrete. (b) The
hidden variable is which unit is active, a selection. No posterior over a matrix is taken; keys and values are point estimates. (c) The $n\times n$ of $w$ is $n$ queries times $n$
units: one posterior of a selection for each query. Our $p(\bar{\mathbf z}_j|\mathbf z)$ of Eq. 11 is the same object, and for $n$ records it is $n\times n$ too. On this the user
and they agree: attention is the probability of which held record counts. **Where the difference is:** in what is selected and how it is made. Their keys and values are free
vectors handed over by a network; nothing in the model says how a record is made, and the units do not see one another (Eq. 1 is a product over the units).

**The turns from our tree to this leaf.** Eq. 8 with (1) the frame removed, $e^{s_kQ^k}\to1$; (2) the held record selected among $n$; (3) the record side and the answer side given by
two free tables, $\boldsymbol\xi_j$ and $\boldsymbol\mu_j$, in place of $Q$ and $R$ acting on one $\bar{\mathbf z}_j$; (4) the maximum of the posterior in place of its average; (5) one step.

### 36.3 Has the reading by Bayes given a better transformer?

| work | what it derives | what it proposes | how it does |
|---|---|---|---|
| Movellan, Gabbur 2020 | one head as one EM step in a Gaussian mixture | adaptation of keys and values at inference | not tested |
| Singh, Buckley 2023 (read: abstract, intro, §5, §6) | attention as the posterior over the edges of a graph | attention over two hops; a window that grows with the input | toy problems; "limited to a single head" by their own account |
| Agarwal, Dalal, Misra 2025–26 (read: abstracts, intro, limits) | small transformers reach exact posteriors on four tasks; gradients as an EM | a schedule of learning after EM | toy tasks, 2 to 3 million parameters |
| Wu, Tu 2023 (abstract) | a transformer-like graph from mean-field inference on a model of dependencies | that model | "competitively to transformers on small to medium sized datasets" |
| Yu et al. 2023, CRATE (abstract; not Bayes, compression) | the block as steps on one objective | a white-box transformer | "very close" to ViT |
| Lu, Yang 2026, Free Energy Mixer (abstract) | — | reading the values by a log-sum-exp in place of an average | reports gains at equal parameters |

None has replaced the standard transformer. The best transformer of today is not from Bayes, and the Bayesian works describe one head. By the user's plan the analysis from our
root is then ours to do.

**Other papers read today.** Nichani, Damian, Lee 2024 (abstract, intro, §2.2): each token drawn from the token at its parent position, $s_i\sim\pi(\cdot|s_{p(i)})$, the graph fixed
and $\pi$ new for each sequence; a two-layer transformer puts the graph in the first layer of attention. Elhage et al. 2021 (summary, passages on the two circuits): a head is a
matrix that says where to look and a matrix that says what to write; one layer is a table of pairs and of skip-trigrams. Kaplan et al. 2020 (§1.2): exponents $0.076$, $0.095$,
$0.050$ for parameters, tokens, compute; width against depth matters little. Arora et al. 2016: **correction to §34.3**, they do take the most probable discourse vector of a
window, and it is the average of the word vectors (their link to CBOW); this is the harmonic limit of §34.4.

### 36.4 Where the text sits (the user's point 5)

The user's view: a child sees for months before it speaks; what it has by then are the reversible concepts and, from them, selections that move; its first words are the labels of
those selections, told by somebody. A word is then part of the *description* of a record, and has no standing as a record of its own.

**In our equations.** The description of a record is the selection $a$ and the frame $\mathbf s$. The record reads it through the implementation, and the word through a potential:
$$p(\mathbf z,w\,|\,a,\mathbf s)=p(\mathbf z\,|\,a,\mathbf s)\;e^{\ell_w(a,\mathbf s,\dot{\mathbf s})},\qquad\sum_we^{\ell_w}=1 .$$
This is Eq. 8 with the answer $\mathbf F$ a word: a told label. Fig. 2 has it already, the selections with their descriptions in words. A noun reads $a$; a verb reads which generator
moves, $\dot s_k$; an adjective or an adverb reads an amount or a region of a coordinate (the dictionary of §32.3). A sentence, a selection and then steps along generators, is a word
of Chen in the letters of the generators, the linear orthography of Section 3.

**What changes with respect to §34.** There the frame was a "discourse vector", learned from the text alone. Here the frame is that of the concepts of the senses, known before any
word. To learn a word is then to learn one potential on a space of a few coordinates that is already there, where a learner of text alone has to build the space from the labels.

**The literature met so far.** Harnad 1990 (abstract): the symbol grounding problem; symbols have to be the names of categories picked out by *invariant features* of their sensory
projections, or else one is "trying to learn Chinese from a Chinese/Chinese dictionary alone". Barsalou 1999 (opening): knowledge as perceptual. Vong et al. 2024 (abstract): a
generic network trained on 61 hours of what one child saw and heard from 6 to 25 months learns many of the child's word-referent pairs. In our list already: Siskind 2001, Talmy
1988, Gärdenfors and Warglien 2012, Jackendoff.

### 36.5 Attention is what is left when the frame is integrated out

Each token couples to the frame at its own time only. With the frame integrated out, in the harmonic model of §34.4,
$$\ln Z(\mathbf u)-\ln Z(0)=\tfrac12\sum_{t,t'}\mathbf u_{w_t}\!\cdot G_{tt'}\,\mathbf u_{w_{t'}},\qquad G=(\Sigma^{-1}+c)^{-1},\quad\Sigma_{tt'}=S_0+2D\min(t,t') ,$$
an interaction between all pairs of tokens. Checked against the operator on a grid: $1.34034838$ both ways for a text of 120 symbols; in the middle of the text
$G_{t,t+k}/G_{tt}=\rho^k$ to four figures ($0.8274$, $0.6846$, $0.4687$, $0.2197$ for $k=1,2,4,8$). The range of the interaction is the memory of the frame.

So there are two ways to hold the same text. With the frame: one coupling for each word, and the propagator. Without it: one interaction for each pair of words and of places,
which is what a head of attention is trained to hold. This is the user's "theirs is $N\times N$, ours is $N$", in the sense that holds: tables of pairs against couplings to a frame.
Beyond the harmonic model the integration leaves interactions of three and four tokens as well (the cumulants of $A$), which is what a transformer gets from depth.

**Two all-to-all terms, of different origin.** The one above is symmetric in the two tokens and comes from the frame they share. The one of §34.2 is antisymmetric, comes from the
order, and is the commutator: the user's expansion of $e^{sK}e^{sQ}\cdots$ by Baker, Campbell and Hausdorff with the tokens in the amounts. Its coefficients are the constants of
structure of the generators, which belong to the concept and are not learned for each pair. **And §35:** a selection among the records of the context is what a learner of text
alone does; with the senses, what is selected is a held record of the senses, and the context is the path.

### 36.6 Next

1. The model of §36.4 on the video of Fig. 2: records, selections, and words as told labels of selections and of steps. Its evidence and its closure are those of Section 3 with one
   more reading.
2. The prediction to test later: the number of times a word must be heard, with the frame known and without.
3. Papers: `literature_text.md` §8.

## 37. Section 3.6 on text, first developed version; the tests (2026-12-08, afternoon)

**User, 11:34.** Agrees on the reading of Movellan and Gabbur: the attention is the same object, and they differ from us in how it is estimated; their equations are simple because the
physics of the concepts is not in them; the next turn is ours. Decisions: start Section 3.6 on text, develop first and shrink after; take from the transformer literature the tests;
frame the principles and credit Harnad and Vong; replace the two lines proposed in §36.1.

**Manuscript** (archives `games_of_concepts_before_text_section_2026-12-08.tex` and `_si_`; script `work/polish4.py`; 45 pages, SI 28). (i) The two replacements, PDF lines 184 and 325.
(ii) **Section 3.6, Text** (`sec:C-text`, lines 503–552): the principles (the concepts of the records first and with no word; a word is a told label of a part of the description;
words compose as descriptions do), with Harnad 1990 and Vong et al. 2024; Eq. 24 (`eq:C-text`), the description read by the record and by a word; the kinds of words; the game with
words, Eq. 25 (`eq:C-word`); text alone, Eq. 26 (`eq:C-pairs`). (iii) SI, paragraph "Text" at the end of S4: the operator with a word, the commutator of two words, Eq. 25 against a
finite difference ($1.5\times10^{-10}$), Eq. 26 on 120 words. Transformers are not named in the section, by the user's rule.

**Correction to §36.5.** I wrote that without the frame one keeps "one interaction for each pair of words". A learner of text alone that assumes a hidden vector also keeps one vector
for each word (Arora et al.: the inner product of two word vectors is their pointwise mutual information). What it has to find from the words, and we have from the records, is the
space of those vectors and the kernel between places; in a transformer these are the matrices of each head. Section 3.6 says it in this form. Also: the pair term of Eq. 26 is a term
of the probability of a whole text; the mutual information of two words with the others summed over has the covariance of the walk as kernel, a different object.

**Papers read.**
- *Harnad 1990, in full.* Beyond the abstract: the capacities to be explained are to discriminate, to identify, to describe, and to produce and respond to descriptions (his §3); to
  discriminate needs "iconic representations", analog transforms of the sensory projections, and to identify needs "categorical representations", the icons reduced to the invariant
  features of a category (§3.2); names alone are "an inert taxonomy", and composition gives the rest: "zebra" = "horse" and "stripes" is identified on first sight by who knows the two
  (§3.3); his open point (§4): "no mechanism has been suggested to explain how the all-important categorical representations could be formed". Footnote 16: the resemblance of an icon
  is "the degree of invertibility of the physical transformation from object to icon". *For us:* icons are records under unitary and invertible concepts, categories are selections,
  the open point is the game of Section 3; his composition is a test (F5).
- *Vong et al. 2024, in part.* 600,000 frames and 37,500 utterances from 61 hours; a contrastive network on frames and the utterances that co-occur; test by four-way choice of the
  referent of a word on 22 concepts, 61.6% (chance 25%; 66.7% for a network trained on 400 million pairs from the web; 81.6% with labels); new objects 34.7%. *For us:* the protocol
  of F1; their network learns two implementations and their alignment.
- *Wu and Tu 2023, in part.* A conditional random field over a label for each word and, in several channels, the head of each word; unary and ternary potentials; mean-field
  inference, whose graph resembles a transformer (heads as attention, the distributions of the labels as the embeddings). *For us:* the tree of §35.4 written as a model; a selection
  of the head of each word, no frame.
- *Lu and Yang 2026, in part.* The values are read, channel by channel, by $\frac1\beta\ln\sum_jp_je^{\beta v_{jc}}$ in place of $\sum_jp_jv_{jc}$, with $p_j$ the weights of attention
  taken as a prior. *For us:* the logarithm of the evidence of the selection in place of the average of its answer, and the answer inside the posterior, as in the EM of Movellan and
  Gabbur with the precision of the values kept.

**The tests, taken from this literature (proposed; numerics are paused).** In `numerical benchmark tests.md`, part F.

## 38. The line of Vong et al.: state, and what it asks of us (2026-12-08, 12:00)

**Manuscript** (archive `games_of_concepts_before_polish5_2026-12-08.tex`; script `work/polish5.py`): after Eq. 11 the sentence ends at "…in the reference frame."; Section 3.6 opens
"Following recently reported results on the development of children [Vong et al.], text is taken here in the order in which it is learned."

**The search** (ten searches; list with links in `literature_text.md` §10). What is reported since 2024: (i) the result holds on three children and with automatic transcripts (Vong
and Lake 2026); (ii) vision alone, with no word, gives categories (Orhan and Lake 2024); (iii) on the larger and more natural corpus, BabyView, the same recipes fall to near chance
on words and grammar (EgoBabyVLM 2026), and the moments in which word and referent are together are rare (Tan et al. 2025); (iv) to add vision to a learner of text helps with little
data only (Zhuang et al. 2024; BabyLM 2024); (v) the proposal nearest to ours puts objects before words, with objects from a segmenter (Silva et al. 2026).

**What it asks of us.** Their premise is the co-occurrence of a frame and an utterance, and it needs moments in which the two are together. Ours: a word reads the description, and
the description has a path and a memory, so that a word told when its referent is out of view is a label of where the path has been. This is to be shown: test F7, the alignment
varied. The motion sensors of BabyView give, for the first step of the game, a measured path of the frame to compare with.

**Shortlist (three):** EgoBabyVLM 2026; Orhan and Lake 2024; Silva et al. 2026. Not cited in the manuscript until read.

## 39. Numerics resumed: the first step of the game for pure states, readable code and first runs (2026-12-08, 15:00)

**User's decisions (14:55).** Proceed with caution, more steps and each one under control. (1) The exact grid is the reference; the packet is checked against it on three frame
parameters before it is trusted on six. (2) Order of the concepts: the two shifts and the turn, then the dilation, then the colour. (3) "The pipeline is right" is fixed on the
controlled stream by four measures: the path against the true one; the held record against the true one; the evidence gained by each added concept; the closure returning the true
densities.

**The code** (`game/`, Python with NumPy and SciPy; `game/README.md`). `config.py` (every parameter); `concepts.py` (Eq. 8: the shifts and the turn, how a record is carried);
`step1.py` (one function for each item of Section 3.5: `given`, `assumed`, `residual`/`potential`/`step_kernel`/`integrate` for Eq. 12, `what_comes_out`, `closure` for Eq. 23, and
`loop`); `make_stream.py` (a controlled stream in colour with its truth); `report.py` (results, the four measures, a figure); `run_game.py` (the command). Runs kept in `game/runs/`.

**Choices.** The frame is an exact grid (whole pixels; the turn in steps of 1.5°). A record is compared on the disc about its centre, which every turn keeps inside it, so that
every frame explains the same values of the record (the earlier scripts used a mask that changed with the angle). Background and step Gaussian, the step with a drift. The first
five turns divide the potential by 100, 30, 10, 3, 1.5.

**Controlled stream** (36 records of 40 × 56 in colour from a photograph, coarse by 4; a walk of the two shifts and the turn on the grid; background of standard deviation 0.02;
3372 values of each record explained; 10 s).

| measure | result |
|---|---|
| 1. path | every frame the true one, in the three parameters, for four seeds |
| 2. held record | rms error 0.046 to 0.057 of the contrast of the scene, where the records reach |
| 3. evidence | constant over the turns of the plain loop; the turn gains $1.53\times10^5$ over the two shifts alone |
| 3b. a concept that is not there | a stream with no turn, the turn offered: the evidence changes by $-2.83=-\ln17$, the 17 angles offered to the first record |
| 4. closure | $D$ and the drift equal to those of the true path to the digits printed; variance of the background $4.21\times10^{-4}$ against $4.00\times10^{-4}$ |

*Path between the points of the grid:* rms error 0.27 px, 0.31 px, 0.44°, which is the rounding to the grid ($1/\sqrt{12}=0.29$ px and $1.5/\sqrt{12}=0.43°$). The posteriors are
single points of the grid: the grid, and not the data, limits the path. This is what the packet has to lift.

**A finding: the implementation of a unitary concept.** With the turn read by a linear interpolation, five records of 36, all of them at the true angle zero, were put one step
of the grid away, and the held record was 2.6 times worse (0.138). A picture turned with a linear interpolation is blurred; the scene, an average of turned records, is blurred
too, and a record that was never turned fits it better once turned. The concept is unitary and this implementation of it is not. With a cubic spline the path is exact. With the true
scene held, every record is at its true frame with either interpolation: the potential is right, and the bias came in through the closure.

**Our own video** (hand-held, 36 records, now in colour). Coarse by 2 (records 80 × 112): from the first record to the last $(-8, 2)$ pixels and $19.5°$; the turn gains
$3.2\times10^5$ over the shifts alone; 45 s. The earlier pipeline at full resolution, in grey, gave $(-15, 4)$ pixels and $19.5°$: the same path. Coarse by 4: $(-4, 1)$ and $18°$.

**Next, in the user's order.** (a) The packet of Eqs. 19 to 21 on the same three parameters, against the grid. (b) The dilation. (c) The colour (the turn of the hue, the gain).
(d) The user runs the full resolution: commands in `game/README.md`.

## 40. Polynomials, the algebra as a grammar, and maps between languages (2026-12-09 and 12-10): pointer

The discussion is kept in its own note, `polynomial_concepts.md`, because the class `Concept` and the class `Algebra` of the code are built from it. Nothing of it is in the manuscript.

- **§1 to §8** (12-09): whether a polynomial in $x$ and $p$ is enough for a concept. Script `theory_figures/check_polynomial_concepts.py`.
- **§8a** (12-09, 19:23, user): the algebra of a set of concepts is its grammar; small languages G1 to G8.
- **§8b** (12-10, user's question): why the motions of the plane did not ask for a stated grammar. Script `theory_figures/check_grammar_maps.py`, part A:
  the constants of the plane read from two implementations by multiplication (same to rounding); the two orders of a turn and a shift differ by $2a\sin(\theta/2)$:
  0.026 pixel for $1.5°$ and one pixel, 1.672 for $12°$ and 8 pixels, 11.314 for $90°$ and 8 pixels; share of the order in a step of size $\varepsilon$: $0.577\,\varepsilon$;
  the additive step of the walk in the chart is the composition of the plane exactly when the two shifts have the same $D$; $17^3=4913$ frames against $3.1\times10^8$
  strings of five words out of fifty.
- **§8c** (12-10, user's question): what the algebra fixes of a map between two languages. Same script, part B: two orders of $x$ and $p$ (G9: $x^2p^2=p^2x^2-4px+2$,
  $(xp)^2=p^2x^2-3px+1$; there and back the same); two alphabets of the plane (G10: signs of Killing $(0,1,2)$, two commutators, freedom four in both; dictionaries exact to
  $10^{-14}$ and not unique; the third word from two told, $2\times10^{-16}$); two implementations (G11: one map, none, or one of rank one; invariant of degree two $2$ against
  $3/4$ and $0$); letters lost together (G12); two languages on one frame in the harmonic model of Eq. 26: $3.7469177876$ in both, $6.5629621414$ when the vectors alone change.
- **§8d** (12-10, 10:20, user's question): can the game leave the grid of the pixels. Script `theory_figures/check_record_as_table.py`. In the basis of the harmonic
  oscillator: band 1 for $x$ and $p$, 4 for $x^2p^2$; $[p,x]$ has diagonal $(1,\dots,1,-9)$ with 10 functions; $[p^2,x^2]=4xp+2$ to $10^{-14}$ away from the cut. The turn on a
  picture of degree up to 10: $2\times10^{-14}$ against the turned picture, there and back $1.6\times10^{-16}$; on $64\times64$ pixels, norm 0.9806 and 5.7% (order 1), 0.9999 and
  0.09% (order 3). Moments $M_{ab}=\langle z|x^ap^b|z'\rangle$: $\langle z|QQ'|z'\rangle=-0.5077114726$ from the tables and from the functions; series of a shift to the twelfth power,
  relative error $3\times10^{-8}$ at $s=1$ for detail 1 and 0.26 for detail 0.3; shift from three moments 0.0500, 0.2028, 1.51 for 0.05, 0.2, 1.0. First step on a ring from
  the 25 correlations of 5 records: $3\times10^{-14}$ against the pixels. *Stated and not checked:* the derivative of the evidence with respect to the table of a concept as
  the posterior average of $M_{ab}$.
- **Standing:** the user's assumption that one structure lies under all languages is an assumption, kept in its weak form: the concepts of the records with their algebra
  are common, and a language is one reading of them.
- **Applied to the manuscript (12-10, 10:09, user's decision; `work/polish6.py`; archives `*_before_algebra_2026-12-10`).** Two paragraphs at the end of Section 3.1, PDF lines
  225 to 254: the algebra of the concepts, inline $[R^k,R^l]=f^{kl}{}_mR^m$ (no numbered equation); what it fixes of the map between two languages; the working assumption
  for text and its test. SI S4, new paragraph "The algebra of the concepts", with the numbers above. Sources: Hall 2000 (arXiv:math-ph/0005032; read in part through the
  ar5iv copy: Section 3.8.1, Definition 3.29, Sections 4.1 to 4.3, Definitions 5.1 to 5.3, Theorem 5.28) for the structure constants, the product fixed by the algebra
  for transformations that are not large, and the map between two implementations; Chen 1957 for the same product along a path; Harnad 1990 for the records as what fixes
  the names. *Checked against the rules:* the generators are the $R^k$ of Eq. 7, the only ones defined in 3.1; no forward reference to Section 3.6; "(SI)" and no second
  pointer; statements on the order of words rest on the script (G9), not on a theorem quoted from memory. *Left for the user:* the sentence on mathematics; the word grammar in 3.1.

*Next sections: to be opened as the check proceeds.*

## 41. The code and the notes beside it (2026-12-10 to 12-12): pointer, and one line in the manuscript

From 12-10 the code ConceptsAI grows in the user's repository `fratax75/ConceptsAI` (C++20 on libtorch; `Concept` and `Algebra` written and tested), and the
theory written beside it is in `docs/theory/` of that repository, not in this package: `algebra.md` (the algebra of the concepts; records as representations of
it; the game in the record space; a background that is not Gaussian; the split between the record space and the pixels), `algebra_primer.md`,
`text_in_transformers.md` (where text sits in a transformer; test 1 run on GPT-2 small, §7a: implementations only, the word as a selection of memories; §9 text as a
1-D flow and the harmonic potential as a provisional assumption), `concepts_algebra_skills_memory_game.md` (12-12: the ladder of algebras as the stages of learning,
skills as implementations supplied by the body, memory as the representation of Heisenberg). Each note has its check script and results beside it.

**Manuscript, 2026-12-12 (user's decision of 10:18; archive `archive/games_of_concepts_before_fixed_points_line_2026-12-12.tex`).** One addition in Section 2, in the
passage that calls the matrices of a network fixed points (source lines 189 to 192): "In a transformer the fixed points can be named: its feed-forward layers hold
pairs of a key and a value, a pattern of the input and the step it asks for, stored one by one and read by a gate that interpolates between them [geva2021]; the
attention of a head reads the records of the context in the same way. Points that are one record moved by a transformation are stored as many." Reference added:
Geva, Schuster, Berant, Levy, EMNLP 2021 (read in part, see the bib). Equation numbers unchanged (118 labels, the same numbers; pages 9 to 46 shifted by one at
places); the `.aux` files committed to the code as `docs/manuscript/`. Main 46 pages, SI 29.

## 42. The core manuscript (2026-12-12, user's decision of 10:39): Section 4 and SI S5 cut to the mixed states, the figures dropped, Sections 1 to 3 read once

**Archives (before any edit):** `archive/games_of_concepts_before_core_2026-12-12.tex`, `archive/games_of_concepts_si_before_core_2026-12-12.tex`; the dropped
figures, their scripts and the data that only they read in `archive/figures_dropped_2026-12-12/` (41 files; nothing deleted).

**Main text.** Section 4, *The self-consistent game of concepts* (4.1 to 4.8, source lines 583 to 1393), is removed except 4.7 *Mixed states*, which is now
Section 3.7 (`sec:C-mixed`, after *Text*), with its equations kept and their labels unchanged (`eq:G-rho`, `G-gibbs`, `G-kinds`, `G-parts`, now Eqs. 27 to 30).
Its text is as it was, with its references to Section 4 mapped to Section 3: `eq:G-ground` → `C-operator` (the operator of the evidence), `G-closure` → `C-closure`,
`G-hf` → `C-hf`, `G-lax` → `C-lax`, `G-prediction` → `C-prediction`, `G-symmetric` → "the symmetric operator $\mathcal S$ of Section 3.4", `G-ell` → "the potential
$\ell$ of Eq. C-operator", `G-trace` and `G-reflectionless` → `C-solitons`, `G-ell-training` → "the joint probability of Eq. C-evidence", `sec:G-learning` and
`sec:G-first-way` → `sec:C-pure`, `sec:G-records` → `sec:C-game` (where $\tilde s_a\tilde Q^a$ is defined) or `sec:C-hidden` (the tree), `fig:tree` → "the tree
of Section 3.2"; the density $q$ of the background written $p_e$, as in Section 3; the pointers `\SIsec{si:game}` → "(SI)"; one sentence added at its head, that
the subsection is to be developed after the pure states and the text. Its paragraph heads (*Labels.*, ...) are left as they were: the user asked that the mixed
states be read later. Equation numbers of Sections 1 to 3 unchanged (1 to 26). Figures: `fig:C-tree` (the video) dropped; its five references rewritten ("for a
video from a camera held by hand", "on that video, with nothing given but its 36 records", "the name of a thing of the scene"); the figure of Section 2,
`fig:memory`, kept as the only figure. Sections 1 to 3 read once for repetition, with every equation, label, number and citation as it was: Section 2, the
three paragraphs on the law of the memory (source 146 to 151, 175 to 181, 183 to 192) shortened, the Moore's-law sentence to one doubling time, the paragraph
"What Eq. L-samples counts is common to every learner" merged with the next; "The next section develops it" removed (a forward reference); the double pointer to
S2 removed; Section 3.1, the two sentences "An implementation is a set of numbers ... The concept is general ..." merged. Nothing else of Sections 1 to 3 changed.
Main text 46 → 22 pages.

**SI.** S5 *The self-consistent game of concepts* (`si:game`, lines 571 to 1084) removed, except its two paragraphs that the mixed states quote, *The density
operator* and the *Two structures* check of the packets, now one paragraph *Mixed states* at the end of S4 (`si:concepts`), one SI section per main section.
The figure `fig:law` of S2 dropped (the law on simulations keeps its paragraph and its numbers); S3's pointer to "the statement that opens Section 4" → Section 3,
where that statement is. S4's three pointers to S5 rewritten: the starts and the annealing in one sentence; the cases run by the loop in one sentence; the
paragraph *What the known concepts leave* now carries the video's loop numbers that the main text quotes (shifts alone, annealed, $\ln p=1334558$,
$\sigma=0.086$; with the turn on the grid of $1.5°$ from $-21°$ to $21°$, $\ln p=2294972$, higher by $9.6\times10^5$, $\sigma=0.035$, $19.5°$ over the clip;
`check_loop_video_results.txt` line 5 and `check_loop_video_rot21_results.txt`), in the place of the correlations of records 1, 18, 36 with the held record,
which were the figure's. *Noted:* the old S5 paragraph *A video* quoted $9.4\times10^5$ from the earlier run on 17 angles (`check_loop_video_rot_results.txt`,
$\ln p=2278276$); the main text's $9.6\times10^5$ is the run on the wider grid, the one the figure used, and the SI now says so. SI 29 → 16 pages. Both
compile with no undefined reference and no overfull box (`tools/build_paper.sh`, which now compiles the SI once more after the main text, for a clean build);
`.aux` files and `docs/equations.dox` (56 labels, from 118) committed to the code.

**Left in `theory_figures/`:** the check scripts of the old Section 4 and S5 (about 120 scripts with their results), no longer cited by the SI. They are the
record of the tests of the game and may be needed when the game is rewritten in the new terms; to archive or not is the user's call.

**Not done, on purpose:** no equation, number or claim of Sections 1 to 3 changed; the mixed states not read; no conclusion written (the document ends on
Section 3.7 as it ended on 4.8).

## 43. Generator, law, implementation: the notation $Q_{\rm op}$, $Q_{\rm law}$, $Q_{\rm mat}$ (2026-12-12, user's analysis of 18:14 and decision of 18:41)

**The point (user).** The turn can be written as a matrix on points, $Q_{\rm mat}=\begin{pmatrix}0&-1\\1&0\end{pmatrix}$; as the vector field on
functions, $Q_{\rm op}=x\,\partial_y-y\,\partial_x$, with $e^{sQ_{\rm op}}f(\mathbf x)=f(e^{sQ_{\rm mat}}\mathbf x)$; and as the polynomial in the
generator that the orbit obeys, $Q_{\rm law}=Q^2+1$, Prony's minimal polynomial. The manuscript's 3.1 and `polynomial_concepts.md` mixed the
last two: "the concept is the operator $p^2+\omega^2$, defined in the form of Lie by $e^{s(p^2+\omega^2)}F=F$" exponentiates a law as if it
were a generator. **Decision:** the concept is the generator with its law, $Q_{\rm op}$ and $Q_{\rm law}$, the two objects one needs to operate;
$Q_{\rm mat}$ is an implementation, what symmetry discovery and a trained network keep. Checks in `docs/theory/check_generators_and_laws.py`
(pullback to order $s^{11}$; the sign reversal of commutators under $A\mapsto(A\mathbf x)\cdot\nabla$; the kernel of $Q^2+1$ on polynomials,
$2\lfloor(d+1)/2\rfloor$; the minimal polynomial of the matrix of Eq. 6 and $e^{sM}=c_0+c_1M$ with $m(d/ds)c_k=0$; $e^{s(Q^2+1)}$ a gain on the
sectors), note `docs/theory/generators_and_laws.md`.

**Manuscript (archives `archive/games_of_concepts_before_generator_law_2026-12-12.tex`, `_si_`).** Eq. 6 now has three parts: the law
$(p^2+\omega^2)F=0$, the orbit of the generator $F(y_0+s)=e^{sp}F(y_0)$, and the implementation $\frac{d}{ds}(F,F')^\top=
\begin{pmatrix}0&1\\-\omega^2&0\end{pmatrix}(F,F')^\top$ (the old second part, $e^{s(p^2+\omega^2)}F=F$, removed). 3.1: "Three things" became
four; the paragraph "The concept is the operator..." replaced by two: the generator $Q_{\rm op}=p$ (the form of Lie), the law
$Q_{\rm law}=p^2+\omega^2$ ("the law moves nothing"), the concept as the two together; the implementation $Q_{\rm mat}$ as the generator
written in a representation, whose minimal polynomial is the law. *Corrected on the way:* the matrix on two values a step $h$ apart, rows
$(2\cos\omega h,-1)$ and $(1,0)$, is the step $e^{hp}$, not the generator; the text now says so, and that the law of its logarithm is the
same (checked in `tests/test_Concept.cpp` §7: $(1/h)\log M=\omega K$, $K=(M-\cos\omega h)/\sin\omega h$, $K^2=-1$, law $p^2+\omega^2$ to
$2\times10^{-16}$). End of the paragraph: symmetry discovery and a trained network find $Q_{\rm mat}$; the concept is what all
implementations share, the generator and the spectrum that the law states. Section 2: "the generators, as matrices, that the methods of
symmetry discovery find". 3.2: the $Q^k$ of Eq. 8 are the generators "in their implementation on the record"; the unitary and invertible
kinds are "properties of the generator, read from its adjoint"; "A selection is not a generator and has no exponential to take: it is a
projector, $A^2=A$, on the functions that a law selects." SI, the form of the response: "the second of Eqs. (6)"; "$\omega$, the value that
the law states". Equation numbers unchanged; 22 and 16 pages; no undefined reference, no overfull box.

**Notes.** `polynomial_concepts.md` (both copies): a paragraph on the three roles at the head and a role line at the head of §2 to §8;
`algebra.md` §1, `algebra_primer.md`, `concepts_algebra_skills_memory_game.md` §2, `text_in_transformers.md` §7a: one line each on what
their $Q$ are (letters $Q_{\rm op}$, invariants $Q_{\rm law}$, matrices and Jacobians $Q_{\rm mat}$).

**Code.** `Concept`: the class comment states the four things and that the class holds generators, laws and the operators of the game as
tables, each named constructor with its role; `is_generator()`; `implementation(family)`, the matrix of a generator on a family of functions
it carries into itself (least squares on the tables, remainder reported, throws otherwise); `law(matrix)`, the minimal polynomial of an
implementation taken in the generator; `law(family)`. No libtorch in `Concept` still. Test §7 (21 checks, 81 in all): turn on $\{x,y\}$ gives
the matrix with rows $(0,1),(-1,0)$ and the law $J^2+1$, the same on $\{x,y,r^2x,r^2y\}$; on the quadratics $J(J^2+4)$; dilation on the
quadratics $D-2$; shift on $\{1,x,x^2\}$, $p^3$; shift with the matrix of Eq. 6, `sine(omega)` exactly; the law annihilates the family;
$\{x\}$ alone throws. `Algebra`: the class comment says the letters are generators and the invariants laws, with no assertion (user).
Doxygen clean; g++ and clang++ clean.

**19:05 (user): the narrative stays on what we do.** The clause on how others find the matrices ("as the methods of symmetry discovery
do, or to train the matrices of a network on them") removed from the end of the paragraph of 3.1; $Q_{\rm mat}$ itself stays: "To find the
matrices of the transformations of a set of records is to find an implementation, $Q_{\rm mat}$". Archive
`archive/games_of_concepts_before_lean_Qmat_2026-12-12.tex`. Section 2's sentence on the fixed points of a network and of symmetry discovery
(his earlier text) is left as it is; the connections are for the end. The notes and the Doxygen comments keep their one line on what
others keep, as working notes.

**20:03 (user): Section 2, the clause on symmetry discovery cut** ("and the generators, as matrices, that the methods of symmetry discovery
find in a set of records [benton2020, dehmamy2021, yang2023]"); archive `archive/games_of_concepts_before_symmetry_discovery_cut_2026-12-12.tex`.
His reason: those methods do not keep $Q_{\rm mat}$ as fixed points; they compute generators and use them, as features or augmentations, inside
a supervised predictor, which keeps samples as fixed points as any predictor does. The reading notes of 11-27 in `references.bib` agree:
Augerino learns its augmentations from the training loss with the network on labelled data; L-conv learns the $L_i$ from pairs or from
predicting the angle, a label; LieGAN needs a labelled set and puts its generators in an equivariant network or in the augmentation of a
predictor. The sentence now rests on the transformer alone (vaswani2017, geva2021, and our GPT-2 test), which is what we know. The three
entries stay in the bib, uncited, for the leaves at the end. Reference list 85 entries.

## 44. The turn of the Casimir (2026-12-14, the user's analysis of 16:16): the concept as a letter, the data as streams, no response

**The decision (user).** A concept is a generator $Q_{\rm op}$, a letter of an algebra; the law is a Casimir of the algebra with a value on a
family, shared by every letter, not a property of one concept (the correction of §43's attribution; the mathematics stands). Learning is
driven by the invariant being built: the next concept is one that keeps it, and the turn is the unique affine letter after the shifts that
keeps the Laplacian (`docs/theory/check_casimir_as_pheromone.py`; the working paper `concepts_algebra_skills_memory_game.md` §10 has the whole
picture, the precisions, and what is not for the paper). Teaching is a temporal sequence fixed by a teacher, from which the letters and the
frame are learned; practice is a sequence the learner orders alone; there are no labels and no response, a label being a selection shown by
a sequence.

**Olver read** (the user's PDF, §1.3, pp. 24–34; the reading in the bib comment of `olver1993`) and cited in 3.1 for: the generator of a
one-parameter group, (1.12); its exponential acting on functions, (1.17)–(1.18); the linear vector field with flow $e^{sA}x$ (p. 29); the
bracket, (1.27)–(1.28).

**Manuscript** (archives `archive/games_of_concepts_before_letters_2026-12-14.tex`, `_si_`). *Section 1:* training → teaching; the setting
is records in time, $z_i(t)$ with their background, in sequences fixed by a teacher or ordered by the learner; the response and Eq. (2)
removed from the setting ("There are no labels: a label is a part of a record that a teacher's sequence singles out, and it is a record as
the others are"); "the true value of the response changes with it" removed. *Section 2:* the predictor "fixes the sequence of the records by
the records themselves: a record is read as a pair, an input $\mathbf y$, the key, and a target $F_o$, the value", with Eq. (2),
`eq:response`, moved here and $F_o(t)=F_o(\mathbf y(t))$ stated; the rest as it was. *Section 3, opening:* "Its data are the streams of
Section 1: records in time with their background, in sequences fixed by a teacher or ordered by the learner, and nothing else." *3.1:* Eq. 6
with its first two parts; "Three things"; the concept as the generator in the sense of Lie, with the one-parameter group $\Psi$, the
generator $Q=v\cdot p$, $v=d\Psi/ds|_0$, and $e^{sQ}f=f\circ\Psi_s$ (Olver); the implementation as the generator written as a matrix on a
set of functions, the linear vector field and $e^{sA}$ (Olver), the three matrices of the shift, "made from the concept when it is needed,
and it is not what is kept"; the paragraph of the four things, the response Eq. (7) `eq:C-response` with its universality, and the
composition sentence removed; the algebra paragraph on $Q^k$ in place of $R^k$, with the commutator of two generators a generator (Olver);
**a new paragraph on the invariant**: the Casimir of an algebra (the Laplacian for the plane), the law as the invariant with a value on a
family (the first of Eqs. 6 for the sines under the shifts), "the law belongs to the algebra and holds for every concept in it", "a concept
is thus a letter of an alphabet, the generators of one algebra, known by the invariant that the alphabet keeps". The description and the
languages paragraphs unchanged. *3.2:* "the game is always the same: to undo the concepts of a record, letter by letter, until the same
held record is seen through every sample of a stream"; Eq. 8 without the response line (now one line of two parts); "The response is tied
to the record ..." removed; a selection "is shown, by the sequence of a teacher, and that is what a label is"; "a response" removed from the
leaf; "label of training" → "of teaching". *3.3:* the second step "chooses, among the letters of the alphabet to which the known concepts
belong, the ones that account for what is left, with their frames: a teacher's sequence shows them, one at a time, and in practice they
are found by the evidence below"; Eq. 9 with teaching as $\ln p(\mathbf z_t|\mathbf s_t)$, the frame shown; the joint probability without the
response; Eq. 10 without $\mathbf F_t$; Eq. 11 now the description of a new record, $(\hat{\mathbf s},\hat{\bar{\mathbf z}})$ as the posterior
mean, "read the other way, from a description that is asked for". *3.4 to 3.7 untouched* (user: kept until the library game is set).
Equation numbers: Eq. 7 of the old numbering (the response) gone, so Eqs. 8 to 30 of the core are now 7 to 29; the labels unchanged. *SI:*
the two references to the response equation replaced by the exponential form of Eq. 8. 22 and 16 pages, no undefined reference, no
overfull box; `.aux` and `equations.dox` regenerated.

**Left stale on purpose, to revise with the library game:** 3.5 ("the samples of training", "$R^k$ of Eq. 8", "with the response in
hand"), 3.6 ("a response whose channels are the words", "Eq. 11 with a word for the response"), 3.7 ("the record and the response of a
sample", "$A_o=(e^{s_kR^k})_o{}^j\bar z_j$", "training learns the observable"); in the SI, S4's paragraphs on the form of the response and
on the evidence with $\mathbf F$. Listed here so that none is forgotten.

**16:47 (user): teaching gives no frame.** Eq. 9 is one sum, $\sum_t\ln p(\mathbf z_t)$ over teaching and practice alike, with the sentence "what a
teacher gives is temporal continuity, a sequence ordered so that each frame is near the one before and the concept shown is easy to follow, and the
frame itself stays to be found." Archive `archive/games_of_concepts_before_teaching_term_2026-12-14.tex`.

## 45. One game (2026-12-15, user's analysis of 12:20): 3.1 to 3.3 merged, Eqs. 6 and 7 reconciled

Archive `archive/games_of_concepts_before_one_game_2026-12-15.tex`. **The point (user):** Eq. 6 has its data on $s$ (the input of the function is
the position on the orbit) and Eq. 7 on the record with the frame hidden; the game carries the first into the second, and it is the game, not
the concept, that is the constant of the theory. **Section 3, opening:** "The other way is to turn the problem into a game that is the same for
every task. A theory of learning needs something that does not change from one task to the next, as the predictor has its field equation; here
it is the game, and the game is played on orbits." **One subsection, *The game*** (`sec:C-game`, with `sec:C-triad` and `sec:C-hidden` as further
labels on it): the sine of Section 2 with the samples ordered in time, Eq. 6 (two parts), "the second says what the stream is: one value, held
at $y_0$, moved by the shift by the amount $s(t)=y(t)-y_0$, the frame"; the game stated ("find, from the outputs in time, the step of the frame
and the value that is held; the input is never formed"); the teacher; prediction as the flow by the frame; "it is the same for every task: what
changes is the concept that moves the held record, and what is learned is the frame". The concept in the sense of Lie (Olver, as in §44), "a
differential operator, the same for every function of its orbit and in every representation"; the two reversible kinds by the adjoint (the
selection kind removed). Eq. 7 with the frame hidden, the held record, Michelangelo, "the game is always the same", the parts of a record and
the mixed and pure states ("This is what a label is. In what follows a record has one part."). The algebra paragraph (as in §44, "in every
representation" for "implementation"), Chen's integrals shortened into it, the frame with the part as what a word reads (the word
"description" removed from the subsection; it stays in 3.6 until rewritten). **The invariant paragraph extended:** "The invariant is what makes
the game worth playing": the orbit a family of three parameters, the sector of the Laplacian at $-k^2$ every solution of Helmholtz, spanned by
the orbit with sums; the counts of invariants 6, 2, 1 along shifts, turn, dilation (SI, new lines in S4 *The algebra of the concepts*, script
`theory_figures/check_invariants_ladder.py`, a copy of `docs/theory/check_casimir_as_pheromone.py`), "a letter that keeps the invariant cuts the
numbers that a held record has to carry, from two to one for the turn", "the algebra that plays the game with the least to hold is the smallest
one that keeps its invariant". The languages paragraph unchanged. The two steps, the evidence (Eq. 9 as of 16:47 of 12-14), the bound, the
count of concepts and Eq. 11 unchanged but for "description" → "frame" in Eq. 11's sentence. The old subsections *Concepts, implementation, and
description* and *The hidden concepts of a record* no longer exist; the linear orthography and the tree of branches are reduced to the two
sentences on Chen and on the parts. **Code:** `Concept::implementation()` kept (the matrix of a generator on a basis, for `Implementation`);
the word "description" replaced by "frame" in the Doxygen comments; `\eq{C-response}` repointed in `test_setup.cpp` and the main page. 22 and
16 pages; no undefined reference, no overfull box.

**12:49 (user): the heading.** Section 3 renamed *Learning as a game of concepts* (the SI's S4 likewise); the paragraph that anticipated the game
("The other way is to turn the problem into a game ... We call it learning by concepts. Its data are the streams ...") dropped, with its one
needed sentence kept at the end of the first paragraph ("The other way is to turn the problem into a game that is the same for every task: a theory
of learning needs something that does not change from one task to the next, as the predictor has its field equation, and here it is the game") and
the SI pointer; the subsection *The game* unnumbered, its text now the body of Section 3 (the labels `sec:C-game`, `sec:C-triad`, `sec:C-hidden` on
the section); the game sentence made precise, "the step of the frame $s(t)$ from one sample to the next and the value $F(y_0)$ that is held; the
input $y$ is never formed", the clause on the small step removed (to be set quantitatively in the game), the teacher "ordering the samples in small
steps"; 3.1 is now *Solving the game for pure states* (`sec:C-pure`). Archive `archive/games_of_concepts_before_game_heading_2026-12-15.tex`. 21 pages.

## 46. The introduction, and the three sections (2026-12-15, user's instruction of 13:12)

Archives `archive/games_of_concepts_before_introduction_2026-12-15.tex`, `archive/references_before_introduction_2026-12-15.bib`. **Structure:** 1 *Introduction*;
2 *The complexity of learning* (was *First-principles learning from fixed points*); 3 *Learning as a game of concepts*. **Introduction** (four paragraphs, no
anticipation): the opening on *WarGames* (1983, Badham; facts verified on Wikipedia and recorded in the bib: the boy, the computer that takes the game for the real
thing, tic-tac-toe against itself, every war drawn, the machine declines to play), "a game taught a machine what no one had been able to tell it; this work takes the
lesson as it stands: learning is a game, and a theory of learning is the theory of that game"; AI at the frontier, with three reviews, Jordan and Mitchell 2015
(Science), LeCun, Bengio and Hinton 2015 (Nature), Wang et al. 2023 (Nature), each READ IN PART on 12-15 (abstract and opening) with the note in the bib and *to
be read in full before submission*; the question of Jordan and Mitchell taken as ours, "what are the laws that govern every learning system, a computer, a person
or an organisation"; the means (amodei2018, sevilla2022, moore1965, moore1975 as in Section 2), "the field knows from its own history what it costs when the means
fall behind the promise", "a question for all of us; and it is a question that can be answered from first principles"; the goal, as it was. **The setting** (teaching
and practice, the records, Eq. 1, the background) and the paragraph "the problem has been met before" moved into Section 3 after its first paragraph, "the answer
of this section is concepts"; Eq. 1 is used only there. **Section 2, positive pass:** "Practice has moved faster than that" for "The field has asked for more";
"The difference has been made up by building larger machines, and the law says that it had to be"; "Two ways are then open to all of us"; in Section 3's first
paragraph "it follows the law of Fig. 1" for "it cannot leave the law". Nothing else of Section 2 changed. 22 and 16 pages; no undefined reference or citation.

**13:29 (user): the Notation section removed** (archive `archive/games_of_concepts_before_notation_cut_2026-12-15.tex`); its one convention that the text uses, the
summation over a repeated index once up and once down, with bold for whole vectors and plain symbols with indices for components, stated after Eq. 3 at its first use;
the scalar product over the samples and the ensemble average were defined there and used nowhere. 22 pages (the table of contents still counts one).

**13:50 (user): the setting to the opening of Section 2, trimmed; Section 3 straight to the game.** Archive
`archive/games_of_concepts_before_setting_to_sec2_2026-12-15.tex`. Section 2 opens "The learning of practice today uses a predictor. It fixes the sequence of
the records that are given as a pair of data ...", Eq. (1) the response, then the records and the sample counter, "A record is its true value and a background",
Eq. (2) `eq:observation` (the two equations swap their numbers; labels unchanged), the $N$ ways, the two stages in one sentence, the label as a record a
teacher's sequence singles out, the target as such a label or a pretext; dropped: "the embedding space", "nothing is assumed of the true record ... the answer of
this section is concepts", the language of machine learning, and the paragraph "the problem has been met before" (filtering, Feynman–Kac, KPZ, Schrödinger, the
nonlinear Schrödinger equation), parked for the end with its citations (kpz1986 and krajenbrink2021 now leave the text; zakai1969, kac1949 and schrodinger1931 stay
cited in 3.1). Section 3's first paragraph goes straight to "Take the problem of Section 2". At Eq. 7: "A record $\mathbf z(t)$ is made by concepts ..." and the
background defined there, "what the records hold besides: a process independent of the first, with nothing in it to be learned". 21 pages.

## 47. Section 2 rewritten from scratch: the complexity of learning without noise (2026-12-15, user's instruction of 16:18)

Archives `archive/games_of_concepts_before_section2_rewrite_2026-12-15.tex`, `archive/games_of_concepts_si_before_section2_rewrite_2026-12-15.tex`.
**The logic (user):** learning defined by Turing's imitation game → every learner keeps fixed points → in the most favourable case (exact targets, no architecture)
learning from fixed points is a quantifiable complexity, which binds every learner → observed on networks and transformers → two ways open. No index $t$, no temporal
continuity, no noise, no simulations, no conclusion drawn.

**Section 2 now.** (1) Turing~\cite{turing1950} as the definition: a learner judged on a set of pairs $(\mathbf y_n,F_{o,n})$, $n=1,\dots,B$, exact; the pairs are its fixed
points; the imitation is not a repetition. (2) Fixed points bind every learner (samples, weights, parameters); supervised learning, the labelled samples; the transformer
(geva2021, vaswani2017). (3) First principles in the most favourable case: the field equation **without noise**, Eq. 1: $\mathcal A P_o=\sum_n\mu_{o,n}\delta(\mathbf y-\mathbf y_n)$ with
$P_o(\mathbf y_n)=F_{o,n}$, the sources' strengths set by the fixed points (Lagrange multipliers); the evidence, Eq. 2, profiled over the scale $\beta$ of the prior in
closed form, $-\frac B2\ln(\mathsf F^\top\mathcal K^{-1}\mathsf F)-\frac12\ln\det\mathcal K+$ const, $\mathcal K_{nn'}=G(\mathbf y_n,\mathbf y_{n'})$, over $\theta=(m,\lambda)$; the
predictor as the sum of the fields of its sources; the degree $m>N/2$ from the finite field of a point source (the ultraviolet catastrophe), the orders beyond supplied by
the smoothness term. (4) The law of the samples, Eq. 3, **unchanged**: its derivation (SI S2) rests on the resolution $k_c$ and the tail of the spectrum alone, with no noise
in it. (5) Binds every learner (yangbarron1999, kolmogorov1959, sharma2022, bahri2024). (6) Observed: hestness2017, the exponents, Fig. 1a; the summary of the memory's doubling,
Moore, amodei2018, sevilla2022, Fig. 1b; **no conclusion sentence**. (7) "Two ways are then open to all of us ... the learning that keeps the fewest fixed points, whose growth
is sustainable with the development of our technology." Dropped: the simulations paragraph; the pretext sentence (lee2021, haochen2021 leave the text); "Points that are
one record moved by a transformation are stored as many"; "Its fixed points are concepts". The field-theory citations kept.

**SI.** S1: the paragraph *The prior and the most probable predictor* (Eq. S6) removed with $s_o^2$ and $\beta$ as unknowns; *The field equation* rewritten with the constraints
and the multipliers, the sum of the sources as an equation; *The evidence* rewritten: the Boltzmann prior with its scale $\beta$, the targets as the field's values exactly,
the maximum over $\beta$ in closed form, $\hat\beta=B/\mathsf F^\top\mathcal K^{-1}\mathsf F$, the profiled evidence with its constant $\frac B2(\ln\frac B{2\pi}-1)$. Checked:
`theory_figures/check_noise_free_predictor.py` (a periodic one-dimensional case: the field takes the targets to $10^{-11}$, has the least energy among twenty interpolants,
the profiled evidence equals the numerical maximum over $\beta$, at $\beta=41.31$ against $41.33$). S2: the two simulation paragraphs (the table of exponents, the
collapse) removed; the derivation and the published exponents stay. S3: the statement without noise ("among the functions that take the targets at the fixed points");
the filter sentence rewritten as the weight of $E$ on a wavevector. The simulation scripts (`make_learning_curve_test.py`, `make_complexity_curves.py`,
`make_complexity_collapse.py`) and their results stay in `theory_figures/`, uncited.

**Section 3.** Title *The learner of the game of concepts*. "the game requires the temporal continuity of the output values $F(t)$ and nothing else"; teaching and practice
defined in the game paragraph (they had been in Section 2); "the value that is held" for "the held record" before Eq. 7, and the kinds without the word record; at Eq. 7:
"Temporal continuity is expressed in the game as a set of time-varying records, $\mathbf z(t)$, $M$ quantities on a grid ..., with $t$ the sample counter"; "The second says what
changes from one sample to the next once the known concepts are undone" (Eq. observation no longer exists). 21 and 15 pages; no undefined reference; no overfull box.

**17:16 (user): the SI pointed to at each use.** The 27 "(SI)" of Section 3 replaced by pointers to the SI paragraph each rests on, by name (`\SIpar{key}`, with
`\label{si:par:key}` on the nineteen paragraphs of S4; the `\nameref` of xr-hyper renders the name): the algebra of the concepts (3), the description of a path, the evidence and
its bound (2), the number of concepts, the answer to a new record, the operator of the evidence, a record that is held (2), small steps, one frame parameter (2), the packet: its
profiles, the packet: its frame (2), the bound of a stream (2), the closure, what the known concepts leave (2), text (2), mixed states (3). No pointer at the head of a section; the
rule in `writing rules.md` updated. **The introduction** (the user's revision of 17:00 with the three fixes agreed): the machine takes the game for the real thing; "A game saved
it. Made to play noughts and crosses against itself, the machine found that some games have no winner; it played every war it could devise, found no winner in any of them, and
declined to play"; "to us it leaves a lesson, taken as it stands"; paragraphs separated by blank lines in place of `\\`. Archive
`archive/games_of_concepts_before_SI_pointers_2026-12-15.tex`, `_si_`. Left as the user wrote them: "a game that is the same for every task while learning the concepts behind the
data"; the link to the law of Fig. 1 removed from Section 3's first paragraph.

**17:31 (user): no channel index, Eq. 2 lean, the explanation to the core.** Archive `archive/games_of_concepts_before_no_channel_2026-12-15.tex`, `_si_`. The channel index
$o$ dropped everywhere in Section 2 and in SI S1–S3: targets $F_n$, "one number each, $n=1,\dots,B$; a target of several channels is as many targets" (each with its own
field, SI); $\mathbf F=(F_1,\dots,F_B)$ bold for the vector of targets (was $\mathsf F_o$); the predictor $P(\mathbf y)$. The SI's S1–S3 converted from the old $(\mathbf y(t),F_o(t))$,
$\sum_t$, $\mathcal K_{tt'}$, $\mu_o(t)$, $r_o(t)$, $V_t$, $p_t$ to $(\mathbf y_n,F_n)$, $\sum_n$, $\mathcal K_{nn'}$, $\mu_n$, $r_n$, $V_n$, $p_B$. Eq. 1 of the main text written
with $\mathcal D$ for the diffusion, $[\mathcal D+\lambda(-\nabla^2)^m]P=\sum_n\mu_n\delta(\mathbf y-\mathbf y_n)$, $P(\mathbf y_n)=F_n$, so that $\Sigma_{ab}$ and $\bar p$ appear in the SI only
($\mathcal A=\mathcal D+\lambda(-\nabla^2)^m$ there); Eq. 2 reduced to $\hat\theta=\arg\max_\theta\ln p(\mathbf F|\theta)$, $\theta=(m,\lambda)$, the evidence's form in the SI. The
explanation after the equations keeps only what they show: $P$, $\mathcal D$ (a diffusion measured on the fixed points: the density of the set and the size of the neighbourhood
each stands for), $\lambda$ and $m$ with the reason for $m>N/2$, the $\mu_n$ set by the values, "the approach is self-consistent: ... the two constants are those that make the
evidence largest ... and the fixed points fix them; the steps are in the SI", what is kept, linear and elliptic, a single solution; the Green's function and the covariance
dropped from the text. The summation convention moved to Section 3 at Eq. 5, its first use. The stale $A_o$, $R^k$ of 3.7 stay for the library game. 21 and 15 pages; logs clean.

**17:41 (user): the channels kept, as bold vectors per sample.** Targets $\mathbf F_n$ of $L$ channels; the predictor $\mathbf P(\mathbf y)$ "a field with the channels of the
targets, each obeying the equation on its own"; Eq. 1 with $\mathbf P$, $\boldsymbol\mu_n$, $\mathbf F_n$; Eq. 2 the evidence of $\mathbf F_1,\dots,\mathbf F_B$. SI S1: the head says
each channel obeys the equations on its own with the same constants and the evidence sums over the channels, so the derivation is written for one channel, $P$, $F_n$, with
$\mathsf F=(F_1,\dots,F_B)^\top$ the vector over the fixed points (sans-serif, to keep bold for the channels). Archive `archive/games_of_concepts_before_bold_channels_2026-12-15.tex`, `_si_`.

## 48. The introduction's close: for us as well, and the path (2026-12-15, user's instruction of 18:41)

Archive `archive/games_of_concepts_before_intro_path_2026-12-15.tex`, `archive/references_before_intro_path_2026-12-15.bib`. Two additions. (1) After the goal: "Such a theory
serves the machines, and it serves us: a learning understood from first principles opens paths that we have not taken, and a scheme more efficient than our own would change
how we understand and address complex problems. What is sought here is not artificial intelligence alone, but how learning can be done better, for us as well." (2) A last
paragraph, the path: the theory of the brain as the minimisation of one quantity (friston2010, dayan1995, already cited in Section 3); the order in which children learn (vong2024,
harnad1990, from 3.3); the lesson of nature, simple local rules and coordinated patterns of the group "with no law of the group stated anywhere": a flock from one rule of
alignment (**vicsek1995**, read in part: abstract and opening), the shortest path of an ant colony from a trace each ant leaves and follows (**goss1989**, NOT read in the original,
known from secondary descriptions; to be read, two pages); Gibbs on accepting the Rumford Medal (**gibbs1881**, Proceedings of the American Academy of Arts and Sciences 16, 420):
"One of the principal objects of theoretical research in my department of knowledge is to find the point of view from which the subject appears in its greatest simplicity", the
wording of the source that cites the page; variants in Mackay's dictionary ("the greatest simplicity", no "department of knowledge") and in a 1975 editorial ("in any department
of knowledge"); the original page to be checked by the user (Google Books full view, not reachable from here). "This is what is attempted here." No anticipation of the sections.
The 1881 text is public domain. 21 pages, logs clean.

## 49. Section 2 to its core: the field equation and the evidence out (2026-12-15, user's question of 20:07)

Archive `archive/games_of_concepts_before_section2_core_2026-12-15.tex`, `archive/games_of_concepts_si_before_section2_core_2026-12-15.tex`. The user's
principle: Section 2 exists to reach the law of the samples and state its limits; keep of Eqs. 1–2 the minimum that the law needs and cut the rest, in the main text and in
the SI (Fermat: the shortest path to the point). **What the law needs.** Its derivation (SI, *The law of the samples*) is a count and a tail: $B$ fixed points resolve the
modes of the target up to $k_c$, in number proportional to $B$ ($B\propto V_N(Lk_c/2\pi)^N$), and the error is the variance of a target of smoothness $\nu$ beyond $k_c$
($\varepsilon/\sigma_F^2=A(k_c\ell)^{-2\nu}$, the Matérn tail); eliminating $k_c$ gives the law. Neither the field equation nor the evidence enters: they built one predictor
that attains the law, which the text never solves. The lower-bound reading (no function of $B$ fixed points does better, yangbarron1999; the memory, kolmogorov1959) does
not use them either, and the attainment is now cited to kernel regression with a kernel as smooth as the target (spigler2020, verified: ridgeless kernel regression on a
Matérn-like teacher has the exponent $2\nu/N$ when the student kernel is at least as smooth). **Cut.** Main text: the first-principles paragraph, Eqs. 1–2 (labels
`eq:L-field`, `eq:L-theta`) and their explanation, replaced by one paragraph (the most favourable case: exact targets, no form chosen in advance; "what is left is a count";
"$B$ values cannot tell apart more than $B$ modes"); the law is now **Eq. 1** and the equations of Section 3 shift by two (labels unchanged, `docs/equations.dox`
regenerated). SI: S1 *The predictor as a field* (the error and its force, the clouds, the second order, the energy, the field equation with multipliers, the evidence profiled
over $\beta$, the Voronoi measure of the clouds) and S3 *The predictor as the interpolation of least oscillation* removed; the SI is S1 *The law of the samples* (with "sample"
for a fixed point) and S2 *Learning as a game of concepts*. `theory_figures/check_noise_free_predictor.py` and its results stay in the package, uncited, as the simulation
scripts do. **What was adapted.** Section 3's opening: "A predictor that reaches the law of Section 2 can be read in another way ... the interpolation that oscillates the
least: a field with a prior on its derivatives, as in Bayesian and information field theory, the Gaussian fields of the Matérn family among the priors" with the base cited
there, where it is taken (mackay1992, bialek1996, periwal1997, lemm1999, nemenman2002, lemm2003, ensslin2009, ensslin2011, lindgren2011); "A predictor learns it by keeping
the points"; in 3.1, "the predictor of Section 2 is linear in the targets it keeps" (the kernel interpolant is linear in the values). **No longer cited** (they stay in the
bib): nadler2009, zhou2011, bishop1995, chapelle2001, the base of the clouds and of the degree $m>N/2$, which went with the field term; to return with the predictor if it
returns. **The user, same message:** the references are not to be read now; the reading in full is one item before submission, when the introduction is sharpened; the
reading status in the bib comments stays as the record. 20 + 12 pages, 0 undefined references, 0 overfull boxes.

## 50. The interpolation of least oscillation reaches the law: shown in the SI, the citations dropped (2026-12-15, user's question of 20:21)

Archive `archive/games_of_concepts_before_least_oscillation_2026-12-15.tex`, `archive/games_of_concepts_si_before_least_oscillation_2026-12-15.tex`. The user: Eq. 1 is
original, so no paper states that the interpolation of least oscillation reaches it; it must be shown, in the SI, and the citations at Section 3's opening dropped but for those
the derivation uses. The nuance stated to him: the exponent $2\nu/N$ is classical (yangbarron1999 for the bound, spigler2020 for kernels, both kept where they are used); the law
as bits per component with its constants, and the statement that the least-oscillation interpolation reaches *it*, are ours. **The derivation (SI, S1, paragraph *The
interpolation of least oscillation*, label `si:par:least`).** Samples on a grid of spacing $h$, $B=(L/h)^N$; a mode and its aliases $\mathbf k+2\pi\boldsymbol\ell/h$ take
the same values on the grid, so the samples fix the aliased sums (Eq. S5), one per mode of the Nyquist cell, $B$ numbers: the count of Eq. S1 with the cube for the ball
(constant, not power). The interpolant of least energy of its derivatives of order $m$, $\sum|\mathbf k|^{2m}|\hat P_{\mathbf k}|^2$, under the $B$ constraints (one multiplier
each) gives each alias the share $|\mathbf k+2\pi\boldsymbol\ell/h|^{-2m}/\sum_{\ell'}|\dots|^{-2m}$ of the sum (Eq. S6); its Euler–Lagrange equation is
$(-\nabla^2)^mP=\sum_n\mu_n\delta(\mathbf y-\mathbf y_n)$ with $P(\mathbf y_n)=F_n$, the lean remnant of old Eq. 1 (one operator for every task, sources at the samples). The
error in three parts: the tail left out beyond the cell (Eq. S3); the tail folded into the cell by the sums (same size in expectation, independent modes); the share of the
cell's modes given to the aliases, $\sum_{\mathbf k}S(\mathbf k)(h|\mathbf k|/2\pi)^{4m}\sim h^{4m}\int^{k_c}k^{4m}S(k)k^{N-1}dk$: of the order of the tail $k_c^{-2\nu}$ when
$4m\ge2\nu$, and $\propto h^{4m}\propto B^{-4m/N}$ (slower) when $4m<2\nu$. Hence: the least-oscillation interpolation of order $m$ reaches the law when $2m\ge\nu$, with a
constant in place of the $\propto$; $m\to\infty$ is the band-limited interpolation, error $=2\times$ tail. This is Spigler's condition on the kernel ($\beta=\min(\alpha_t-d,2\alpha_s)/d$
with $\alpha_t=2\nu+N$, $\alpha_s=2m$) in our terms. **Script** `theory_figures/check_least_oscillation.py` (1D, periodic box, Matérn target drawn at random, $\ell=0.02$, modes
$|j|\le8192$, 20 draws per $B$; the interpolant by the share formula exactly; error and tail by Parseval): $\nu=1.5,2.5$ with $m=2,4$: error/tail $1.6$–$1.8$, constant in $B$ from
16 to 512, exponent of the error = exponent of the tail over $B=64$–$512$ ($2.9$, $4.7$; the asymptote $2\nu$ needs $k_c\ell\gg1$, Eq. S3's own condition); $m\to\infty$:
error/tail $=2.00$ to three figures from $B=128$; $\nu=2.5$, $m=1<\nu/2$: ratio $2.6\to28.6$, exponent $3.6$ (toward $4m=4$). Results in
`check_least_oscillation_results.txt`. **Main text.** Section 2: "and the interpolation of least oscillation reaches it (SI, *The interpolation of least oscillation*)" in place
of the kernel-regression citation (spigler2020 stays cited for the exponents inversely proportional to the dimension, and in the SI). Section 3's opening: "The law of
Section 2 can be read in another way. Among all the functions that take the targets at the fixed points, it is reached by the one of least energy of its derivatives, the
interpolation that oscillates the least (SI, ...). Its differential operator is one rule, ..." — no citation. **Not cited any more** (all stay in the bib, parked as leaves for
the end, with the splines, kernels and Gaussian processes as the least-oscillation interpolants of practice): mackay1992, bialek1996, periwal1997, lemm1999, nemenman2002,
lemm2003, ensslin2009, ensslin2011, lindgren2011 (and from §49: nadler2009, zhou2011, bishop1995, chapelle2001). The sampling theorem is used as common knowledge, uncited.
20 + 12 pages, 0 undefined references, 0 overfull boxes.

## 51. The introduction revised by the user, with a draft of the results; his `<...>` resolved (2026-12-16)

Archive `archive/games_of_concepts_before_intro_results_2026-12-16.tex`, `archive/references_before_intro_results_2026-12-16.bib`. The user's commit `105acaa` streamlined
the introduction and added a last paragraph on what the theory gives (a draft of ideas, to sharpen later; the tests to be added when the code gives them). His comments in
`<...>`, and what was done: (1) *examples of problems that resisted every other attempt*: the structure of a protein from its sequence, open for more than fifty years (jumper2021),
and the game of Go, won a decade before expected (silver2016), both read in part. (2) *a big paper on the barrier*: the sentence "rapidly hitting a barrier that might block
further development" replaced by two facts from those who measure the trend, thompson2020 (progress along the present lines becoming economically, technically and
environmentally unsustainable) and villalobos2024 (the public human text used up around 2028); both friends. (3) *the complex problems the field is expected to tackle*: the
diagnosis and treatment of disease (topol2019), the mitigation of and adaptation to the change of the climate (rolnick2022), the control of a fusion plasma (degrave2022).
(4) *the theories and their citations*: his list is accurate for Section 3 as it stands, and each is cited to the base already cited there: solitons and inverse scattering
(ggkm1967, lax1968), statistical field theory and information (feynman1948, kullback1951), Lie (olver1993, hall2000), quantum mechanics (schrodinger1926, vonneumann1927),
spin glasses and directed polymers (mezardparisi1991, derridaspohn1988); added, as the one theory the text uses and the list had not: the theory of filtering (kalman1960,
zakai1969). (5) *the tests*: kept as a red note in the PDF, his words. **Precision edits to his sentences** (meaning kept): "with an ability often difficult to distinguish
against humans" (wang2023 does not say it) → "interprets data that no one could read before"; "often surpassed many of the existing predictions" given its source, grace2024
(the even-odds date for machines outperforming humans in every task moved thirteen years closer between the 2022 and 2023 surveys); "training resources" → "the compute of
the largest trainings" (amodei2018's quantity); "within a field model self-consistently formed by the data with no parameters to be chosen by the user or optimised over" →
"within a model that the data form self-consistently: nothing is chosen by hand, and the evidence of the stream selects the model itself, the number of its concepts
included" (Section 3, the comparison of models by their evidence); "provides the mathematical foundation to existing positions in neuroscience" → "meets the theory of the
brain ... the game makes the same quantity smallest, and its two parts, accuracy and complexity, come out in closed form" (Section 3.1, the bound in the form of
accuracy and complexity); "specific persistent objects that pervade our senses" → Harnad's invariant features picked out by the senses, and Vong's first year; "with the idea
of increasing these invariants over time" → "learning is the growth of the alphabet by letters that keep them, each cutting what a record has to carry" (Section 3: the
alphabet grows, the invariants are kept and cut what is held; their number falls, 6, 2, 1). 21 + 12 pages, 0 undefined, 0 overfull, BibTeX 0 warnings.

## 52. The introduction, the user's second pass; teaching ourselves (2026-12-16, 16:22)

Archive `archive/games_of_concepts_before_intro_teaching_2026-12-16.tex`. The user's commit `223d94c` streamlined further (the movie's title into the citation; "in ways
unexplored before"; the Grace numbers into the bib; "fundamental principles"; "field model formed self-consistently with nothing chosen by hand"; the closing "within an
overall idea of simplicity: using the minimum number of concepts possible", which is Section 3's least number of concepts by the evidence) and added "A learner of this kind
can also reshape our present practices of teaching to humans" with a request for data. **Done:** the sentence became "A learner of this kind also bears on how we teach
ourselves. The data of the classroom favour the practices in which the student plays over those in which the student is told: across 225 studies in science, engineering and
mathematics, active learning raised the scores by half a standard deviation, and lecturing doubled the odds of failing (freeman2014: 0.47 SD, odds ratio 1.95); and retrieving
what was learned retains it longer than studying it again, even though studying again raises the confidence of the student (roediger2006). A theory of what the practice does,
and of when a teacher's sequence helps, would say why, and how to do better." Both read in part (abstracts and results), bib notes. The link to the game: practice against
being told is the teaching/practice distinction of Section 3 (a teacher gives a sequence, the learner practises alone). **Grammar:** "resisted earlier attempt" → "attempts";
"booming the request of the means to pace with the results" → "and the demand for the means has grown to keep pace with them"; "and expressed its two parts" → "expresses".
21 + 12 pages, 0 undefined, 0 overfull, BibTeX 0 warnings.

## 53. The introduction, the user's third pass; the teaching point in three fields (2026-12-16, 18:29)

Archive `archive/games_of_concepts_before_intro_fields_2026-12-16.tex`. The user's commit `07fee2a` ("opens to paths", "to mention a few examples", "everything furnished by
the evidence of the stream", "these features have a name") merged the two classroom facts into one sentence and asked whether the results are only in science, engineering and
mathematics, and for one or two more fields if there are. **Answer:** "science, engineering and mathematics" is the title of the meta-analysis (STEM undergraduate courses:
biology, chemistry, computer science, engineering, geology, mathematics, physics, psychology); two more fields added, each with its number: the learning of a language
(karpicke2008, Science: Swahili--English pairs, about 80\% recalled a week later with repeated retrieval against about a third with repeated study; roediger2006 kept with
it as the first, on prose passages) and the training of physicians (larsen2009, Medical Education: residents, 39\% against 26\% more than six months later, "half as much
again"). The sentence now: "How we learn has a measured effect. Across 225 studies in science, engineering and mathematics, students who worked in class rather than listened
scored half a standard deviation higher, and lecturing doubled the odds of failing; in the learning of a language, retrieving the words rather than studying them again raised
the words recalled a week later from a third to four fifths; and in the training of physicians, residents tested repeatedly on what they had been taught retained half as much
again six months later as those who studied it again. A theory of what the practice does, and of when a teacher's sequence helps, would say how to improve on these findings
consistently." His "understanding the modality of learning has a dramatic impact" made factual (the studies measure the mode of practice, not its understanding); "Recent"
dropped (2006–2014); the comma splice before "A theory" closed; "opens to paths" → "opens paths". 21 + 12 pages, 0 undefined, 0 overfull, BibTeX 0 warnings.

## 54. The introduction closed for the day (2026-12-16, 20:35)

Archive `archive/games_of_concepts_before_intro_close_2026-12-16.tex`. The user's last pass (commit `42d3165`): "conveys a lesson", "a question whose implications reach
beyond", "with measurable effects", "progressively more abstract", "a precise name", "letters are concepts". One dangling "to" left from the earlier fix ("opens paths ..., and
to schemes") removed. The introduction stands at four paragraphs, with the red note for the tests at the end. 21 + 12 pages, 0 undefined, 0 overfull, BibTeX 0 warnings.
Next: the code (`Algebra`, then the library game and `centralizer()`).

## 55. The introduction, the user's final pass (2026-12-16, 20:40)

Archive `archive/games_of_concepts_before_intro_final_2026-12-16.tex`. The user's commit `72f51e5`: "In 1983, a movie"; "it never found a winner, thus declining to play";
"training runs"; the sentence on the larger machines split; "whether our society can sustain its price"; the physicians' sentence made its own; "practises on their own"; a
comma after "In the learner of concepts". Two spellings restored to the British forms the manuscript uses throughout (18 British forms, "organisation", "minimisation",
"noughts and crosses"): "defence", "practises". 21 + 12 pages, 0 undefined, 0 overfull.

## 56. Section 3.1 rewritten in one dimension; the earlier formulation parked at the end (2026-12-17, user's message of 14:37)

Archive `archive/games_of_concepts_before_1D_game_2026-12-17.tex`, `archive/games_of_concepts_si_before_1D_game_2026-12-17.tex`,
`archive/references_before_1D_game_2026-12-17.bib`. **The new 3.1**, in one frame coordinate from the first line: the flow-box theorem (olver1993, Prop. 1.29,
read) makes every reversible concept the shift in a coordinate of its own, so the pure-state game is one-dimensional whatever the concept (a length, an angle, a
logarithm); the stream's memory and Eqs. 7–9 (operator of the evidence, the held record, Hellmann–Feynman) as before, in 1D; **new:** $\mathcal S$ as the operator
of a kicked system, its classical limit the kicked map (the standard map for $\ell\propto\cos s$; chirikov1979, fermi1955, zabusky1965 added NOT READ, to be read);
Eq. 10 with the odd orders $\gamma^3\mathcal L_3+\gamma^5\mathcal L_5$ written; the Schrödinger limit; Lax, KdV and the solitons (Eqs. 11–12) as before, with the
circle of a turn (finite-gap, cnoidal) in one sentence; **new Eq. 13** ($\gamma^3\mathcal L_3=\frac{D^2}3p\ell''p+\frac{D^2}{12}\ell''''-\frac D{12}\ell'^2$) with
the Liouville reduction, integrable to the second order in $D\kappa^2$ and not at the third (scripts A, B); **new Eq. 14**, the record without reflection at finite
step to the first order, $\ell=\ell_0-\frac D{12}\ell_0'^2$, its evidence $D\kappa^2$ exactly, the soliton's $D\kappa^2(1+\frac{32}{315}(D\kappa^2)^2)$; the exact
records at $D\kappa^2=0.4$ and $0.8$ (script D); the bound, Eq. 15, in 1D (the accuracy–complexity form the introduction refers to). **Parked** in a last section
"The game with several frame parameters: the earlier formulation" (red note): the action, Born, Heisenberg, the packet (Hartree, KP, the frame of the packet),
and the ND bound (label `eq:C-bound-old`); its duplicated small-step passage removed, a bridge sentence put in its place. Sections 3.2–3.4 still refer to
`eq:C-hartree` etc., now at the end; to be rewritten in 1D after the algebra. **SI:** the paragraph *The orders of the small step* (`si:par:orders`) with
$\mathcal L_3$, the Liouville map, $W_4$, $R_4$, the obstruction's coefficient and Euler residue, the shapes $\zeta_2$, $\zeta_4$, and every number of scripts A, B, D,
which are copied to `theory_figures/`. Units: main text $D=\gamma b$, SI *Small steps* $Y=\gamma b^2p^2$ (pre-existing; $b=1$ in the new paragraph). 23 + 13 pages,
0 undefined, 0 overfull, no multiply-defined labels, BibTeX 0 warnings.

## 57. The record closed as a few numbers: lines at the closure of 3.2 (2026-12-17, 15:09)

Archive `archive/games_of_concepts_before_gibbs_lines_2026-12-17.tex`. The red note of §56's follow-up replaced by text, after the condition of Nishimori: a record
without reflection is $N$ invariants and $N$ places, its invariants the power sums of the $\kappa_n$ ($\int\ell=4D\sum\kappa_n$, $\int\ell^2=\frac{16}3D^2\sum\kappa_n^3$,
from $u=\ell/D$ and the check script), $N$ independent, the places carrying none; the density that assumes nothing but the expected invariants is uniform in the
places and Gibbs in the power sums with $N$ multipliers; the integral over the held record in Eq. 7 is then over $2N$ numbers with the record in closed form; the
multipliers closed by Eq. 9. A short red marker remains for the parameters and their closure, to be developed with the game. The SI pointer is to *The closure*,
where the nonparametric closure is derived; the Gibbs form is not yet in the SI. 23 pages, logs clean.

## 58. The two topologies of the 1D game (2026-12-18, user's question of 18:09)

Archive `archive/games_of_concepts_before_topology_2026-12-18.tex`, `archive/references_before_topology_2026-12-18.bib`. In 3.1, after the solitons, the one
sentence on the circle replaced by a paragraph: the three kinds of concept give two topologies for $s$; the shift the line; the dilation the line too, $s=\ln r$,
the fixed point $r=0$ (where the flow box fails) sent to $-\infty$, a step in $s$ a multiplicative step in $r$ absorbed by the law of the step; the turn the circle,
the posterior periodic, the spectrum of $\mathcal S$ in bands, the records that stand where the solitons stand being the finite-gap potentials (novikov1974, its1975,
mckean1975 added NOT READ, to be read), fixed by their band edges and places, the one-gap the cnoidal wave, the solitons recovered as the circle grows; the topology
of the orbits as what the game sees of the kind of a concept, with no metric told (a compact concept brings the record back; the roots of its law on the unit
circle, a shift's real or zero: `generators_and_laws.md` §4). From the user's thread of 12-18 in `algebra_primer.md` §2. The count of the parameters of an $N$-gap
potential at a fixed period, and the cnoidal record of $\mathcal S$ at finite step, are left for the code of the turn's game. 23 pages, logs clean.

## 59. The potential as a function of the modes of the concept (2027-01-02, user's decision of 15:45)

Archive `archive/games_of_concepts_before_modes_paragraph_2027-01-02.tex`. In 3.1, between the paragraph of Eq. 10 (the small-step limit) and the Lax
paragraph, one paragraph with inline mathematics only (the equation numbers 11 to 16 unchanged): the held record expanded in the modes of the concept,
$\bar{\mathbf z}=\sum_na_n\boldsymbol\varphi_n$, $Q\boldsymbol\varphi_n=ik_n\boldsymbol\varphi_n$, moved by phases alone; the potential depends on the frame through the phases,
whatever the background, with its spectrum in the sums and differences of the $k_n$; for a concept that keeps the norm and a Gaussian background it is
linear in them, $\ell=\frac1v\langle\mathbf z_t,e^{sQ}\bar{\mathbf z}\rangle$, and for a record seen at $s_t$ it is $\frac1vC(s-s_t)$ with
$C(\tau)=\langle\bar{\mathbf z},e^{\tau Q}\bar{\mathbf z}\rangle=\sum_n|a_n|^2e^{ik_n\tau}$ the autocorrelation along the concept: the spectrum of the record, the powers
for coefficients, no phase, even about the frame; closing sentence: this spectrum is linear in the record, the one the evidence reads below is not. From
`docs/theory/law_primer.md` 0.2 (viii) 1, checks 0i (a), (a') of `check_law_primer.py` (the example $\cos\sigma+3\cos2\sigma$: $C=\frac12\cos\tau+\frac92\cos2\tau$
annihilated by $(p^2+1)(p^2+4)$; with a background that is a function of the norm of the residual, $G(C)$, the harmonics $0$ to $4$). The modes written
$\boldsymbol\varphi_n$, distinct from the $\boldsymbol\phi$ of 3.3. 23 pages, logs clean, `.aux` and `docs/equations.dox` regenerated (page numbers only).
