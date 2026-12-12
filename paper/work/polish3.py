import re
p = "games_of_concepts.tex"; m = open(p).read()
i0 = m.index(r"\section{First-principles learning from fixed points}"); i1 = m.index(r"\subsection{The hidden concepts of a record}")
head, sec, tail = m[:i0], m[i0:i1], m[i1:]
def rx(phrase): return r"\s+".join(re.escape(w) for w in phrase.split())
def rep(old, new):
    global sec
    pat = rx(old); assert len(re.findall(pat, sec)) == 1, (len(re.findall(pat, sec)), old[:50]); sec = re.sub(pat, lambda _: new, sec)
# E1: the ending of Section 2
rep("Two ways are open. One is to go on so. The other is a learning whose memory does not hold the fixed points, in which the same growth of the memory would buy more, and the next section develops it.",
r"""

What Eq.~\eqref{eq:L-samples} counts is common to every learner. A learner keeps something that does not move: its samples, the weights of a network, the parameters of a model. What it
keeps is a set of fixed points in a wider sense, and what it returns away from them is an interpolation around them. A learner that keeps nothing has learned nothing, and every learner
is of this kind. Learners differ in what they keep, and in how much of it a task asks for. The predictor keeps the samples, at the price of Eq.~\eqref{eq:L-samples}. The matrices that a
network learns, those of the attention of a transformer among them~\cite{vaswani2017}, and the generators that the methods of symmetry discovery find in a set of
records~\cite{benton2020,dehmamy2021,yang2023}, are fixed points as well: numbers that hold for the records and for the representation in which they were learned. Two ways are then
open. One is to go on with larger machines. The other is to search for the learning that keeps the fewest fixed points, in which the same growth of the memory buys more. The next
section develops it. Its fixed points are concepts: a few numbers each, which hold for every sample of a law.""")
# E2: concept and implementation in Section 3.1
rep("To find the generators of the transformations of a set of records is to find an implementation; the concept is what all its implementations have in common.",
r"""An implementation is a set of numbers. It holds for the records and for the representation in which it is written, and there it does all the work. The concept is general. It is the
same for every set of records and in every representation, and it is what is carried from one task to another: the first of Eqs.~\eqref{eq:C-sine} holds for every sine, whatever
measures it, and each of the three matrices above holds for one way of measuring it. To find the generators of the transformations of a set of records, or to train the matrices of a
network on them, is to find an implementation; the concept is what all its implementations have in common.""")
open(p, "w").write(head + sec + tail); print("edited")
