"""2026-12-10 (user, 10:09): two paragraphs at the end of Section 3.1 on the algebra of the concepts and on the working assumption for text;
a paragraph in the SI (S4) with the checks; one reference (hall2000). Run from the build directory. Archives are made first."""
import shutil, os, re

date = "2026-12-10"
for src, dst in [("games_of_concepts.tex", "archive/games_of_concepts_before_algebra_%s.tex" % date),
                 ("games_of_concepts_si.tex", "archive/games_of_concepts_si_before_algebra_%s.tex" % date),
                 ("references.bib", "archive/references_before_algebra_%s.bib" % date)]:
    assert not os.path.exists(dst), dst
    shutil.copy2(src, dst)

# ------------------------------------------------------------------ main text, end of Section 3.1
p = "games_of_concepts.tex"; m = open(p).read()
anchor = ("turn, of a few numbers, with concepts of its own, and it is what words tell of a sample when they name a concept and say what it did.\n\n"
          "\\subsection{The hidden concepts of a record}\\label{sec:C-hidden}")
assert m.count(anchor) == 1
new = r"""turn, of a few numbers, with concepts of its own, and it is what words tell of a sample when they name a concept and say what it did.

With more than one concept there is one more thing to keep. In an implementation with generators $R^k$, a change of the order of two of them leaves
$[R^k,R^l]=R^kR^l-R^lR^k=f^{kl}{}_m\,R^m$, with a sum over $m$, and the numbers $f$ are the same in every implementation. They are the \textbf{algebra} of the
concepts~\cite{hall2000}: for the two shifts and the turn of a plane, that the shifts commute and that the turn carries each shift into the other. The table is short, and it holds the
products: for transformations that are not large, $e^{s_kR^k}e^{s'_kR^k}$ is a transformation of the same form, with amounts fixed by $s$, $s'$ and the $f$
alone~\cite{chen1957,hall2000}. An implementation carries its algebra inside its numbers. The products of its matrices return it, and nothing has to be stated. This is how the motions
of a picture are learned with no mention of their algebra: it is given with the geometry of the plane, and along a stream of small steps the order of two concepts counts at the second
order of the step. A concept kept as an operator is defined by these relations, as $p$ is by $[p,y]=1$, and its algebra is kept with it, as a part of what is learned. The relations can
be found from the records, from what two concepts leave when they are applied in the two orders. They can also be told, as a rule is told by a teacher, and a relation that is told gives
a concept that need not be learned: the second shift of the plane follows from the first, the turn, and one relation (SI).

The algebra also says what two descriptions of the same records share. Two languages of the same concepts can differ in the order in which they write them, in the concepts that they
take as basic, and in the numbers of their implementation. The algebra fixes the map from one to the other: all of it for the order, all but its own symmetries for the choice of the
basic concepts, and all but one number for an implementation that does not split into smaller ones~\cite{hall2000}. For the plane the symmetries are the direction of the axes, the unit
of length, the centre of the turn, and left and right. What the algebra leaves open is fixed by words that are told, or by the records, when the two languages describe the same
records~\cite{harnad1990}. We take the following as a working assumption for text. What is common to those who describe the same records is the concepts of the records, with their
algebra. A language is one reading of them, with its own words, its own order, and its own choice of what has a name, and its grammar is the algebra in that reading: the relations that
make a text compact, and the part of a language that is taught. A translation goes through the concepts, and it is exact where two languages name alike. Mathematics is the reading in
which every relation is stated, and it is one across languages. The assumption has a test with a number for an answer: the size of the algebra that the words of a text generate (SI).

\subsection{The hidden concepts of a record}\label{sec:C-hidden}"""
m = m.replace(anchor, new); open(p, "w").write(m)

# ------------------------------------------------------------------ SI, S4, after "The form of the response"
p = "games_of_concepts_si.tex"; s = open(p).read()
anchor = "\\paragraph{The description of a path.}"
i0 = s.index("\\section{Learning by concepts}\\label{si:concepts}"); assert s.count(anchor, i0) >= 1
i1 = s.index(anchor, i0)
par = r"""\paragraph{The algebra of the concepts.} {\sloppy Scripts \texttt{check\_polynomial\_concepts.py} and \texttt{check\_grammar\_maps.py}.\par} With $p=d/dx$ and $[p,x]=1$, an operator
built from $x$ and $p$ is kept as the table of the coefficients $c_{ab}$ of $\sum_{ab}c_{ab}\,x^ap^b$, and the product of two tables follows from the rule of Leibniz,
$p^bx^c=\sum_k\binom bk\frac{c!}{(c-k)!}\,x^{c-k}p^{b-k}$: $[p^2,x^2]=4xp+2$ and $[p^3,x^3]=9x^2p^2+18xp+6$, the second also on a function.
\emph{The constants.} For the plane, with $J=x\,p_y-y\,p_x$: $[J,p_x]=-p_y$, $[J,p_y]=p_x$, $[p_x,p_y]=0$, on a function, from the $3\times3$ matrices on the points $(x,y,1)$, and from
the matrices on the functions $1,x,y$; the constants of structure~\cite{hall2000} from the two sets of matrices are equal.
\emph{Small steps.} A turn by $\theta$ and a shift by $a$, in the two orders, end a shift $2a\sin(\theta/2)$ apart: $0.026$ pixel for $1.5^\circ$ and one pixel, $11.3$ pixels for
$90^\circ$ and 8 pixels; for two steps of size $\varepsilon$ the order changes a share $0.577\,\varepsilon$ of the step.
\emph{A relation that is told.} $p_y=-[J,p_x]$.
\emph{Two orders.} Written with every $p$ to the left, $x^ap^b=\sum_k(-1)^k\binom ak\binom bk\,k!\;p^{b-k}x^{a-k}$: $x^2p^2=p^2x^2-4px+2$ and $(xp)^2=x^2p^2+xp=p^2x^2-3px+1$; there and
back returns the table.
\emph{Two choices of the basic concepts.} Three operators that are a mixture $M$ of $J$, $p_x$, $p_y$, with $M$ unknown and the two tables of constants known. Computed in both and
equal: the signs of the eigenvalues of $K^{kl}=f^{km}{}_n\,f^{ln}{}_m$ (none positive, one negative, two zero), the number of independent commutators (two), and the number of independent
maps $D$ of the operators with $D[a,b]=[Da,b]+[a,Db]$ (four). The same three for $x$, $p$, $1$: $(0,0,3)$, one, six; for the turns of space: $(0,3,0)$, three, three; for $x^2/2$,
$xp+\frac12$, $p^2/2$: $(2,1,0)$, three, three. Maps found from the two tables alone carry one into the other to $10^{-14}$ and differ from each other. A change of the direction of the
axes, of the unit of length, of the centre of the turn, or of left and right leaves the table as it is, and a shear of the shifts changes it by $0.5$. With two of the three operators
told, the third follows from one relation, to $2\times10^{-16}$.
\emph{Two implementations.} The maps $S$ with $SA_k=B_kS$ for every generator~\cite{hall2000}: one, the change of basis, for the turns of space on vectors and the same in another basis;
none between the turns of space on vectors and on a spin one half with a scalar, where the constants are the same and $-\sum_kL_k^2$ is $2$ on the first and $3/4$, $0$ on the second;
one, of rank one, between the motions of the plane on the points and on the functions.
\emph{Two languages on one description,} in the harmonic model of Eq.~\eqref{M-eq:C-pairs} with two coordinates and six words: with $\mathbf s'=A\mathbf s$,
$\mathbf u'_w=A^{-\top}\mathbf u_w$, and the walk and the potential carried along, $\frac12\sum\mathbf u\cdot G\,\mathbf u$ is $3.7469177876$ in both; with the vectors changed alone,
$6.5629621414$.
\emph{The test.} The dimension of the algebra that the operators of the words generate under the commutator, after one to five rounds: $3,4,4,4,4$ for
$X_w=Dp^2-\frac12cs^2+u_ws$ and three words; $3,4,5,6,7$ with $-s^3/10$ added; for two random $6\times6$ matrices, $3,5,8,14,23,36,36$ after one to seven rounds.

"""
s = s[:i1] + par + s[i1:]; open(p, "w").write(s)

# ------------------------------------------------------------------ the reference
p = "references.bib"; b = open(p).read()
assert "hall2000" not in b
b = b.rstrip("\n") + r"""
@misc{hall2000,
  author = {Hall, Brian C.}, title = {An elementary introduction to groups and representations}, year = {2000}, note = {arXiv:math-ph/0005032},
  comment = {READ IN PART 2026-12-10 (the ar5iv copy, by sections through an extraction tool, not page by page): Section 3.8.1 (structure constants of a Lie algebra in a basis; "Clearly, the structure constants determine the bracket operation"), Definition 3.29 (homomorphism and isomorphism of Lie algebras), Sections 4.1 to 4.3 (the formula of Baker, Campbell and Hausdorff for X and Y sufficiently small; "the group product for a matrix Lie group G is completely expressible in terms of the Lie algebra"; Section 4.4: the series does not converge in general), Definitions 5.1 to 5.3 (representation, invariant subspace, irreducible, morphism or intertwining map, isomorphic or equivalent representations), Theorem 5.28 (lemma of Schur, three parts: a morphism of irreducible representations is zero or an isomorphism; a morphism of an irreducible complex representation to itself is a multiple of the identity; two nonzero morphisms differ by a number), Corollaries 5.29 and 5.30. Not read: the proofs, Chapters 1, 2, 6 and 7. Later a book: Lie Groups, Lie Algebras, and Representations, Springer GTM 222 (not read). Cited in Section 3.1 and in SI S4 (the algebra of the concepts)}
}
"""
open(p, "w").write(b)
print("edited")
