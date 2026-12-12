import re
p = "games_of_concepts.tex"; m = open(p).read()
i0 = m.index(r"\section{Learning by concepts}\label{sec:concepts}"); mark = "%==========================================================================\n\\section{The self-consistent game of concepts}"; assert m.count(mark) == 1; i1 = m.index(mark)
head, sec, tail = m[:i0], m[i0:i1], m[i1:]
def rx(phrase): return r"\s+".join(re.escape(w) for w in phrase.split())
def rep(old, new):
    global sec
    pat = rx(old); assert len(re.findall(pat, sec)) == 1, (len(re.findall(pat, sec)), old[:50]); sec = re.sub(pat, lambda _: new, sec)
rep("A function that is not held at points has to be produced from one of its values,", "A function that is held at one of its values only has to be produced from it,")
rep("No fixed point is consulted, and nothing of the samples is kept but the generators and the density of the records in the reference frame.",
    "No sample is consulted. What is kept is the generators and the density of the records in the reference frame, and the answer is an interpolation around them with the weights of the posterior.")
new = r"""\subsection{Text}\label{sec:C-text}

Following the human experience again, text is taken in the order in which it is learned. A child looks and listens for months before it speaks, and between six and nine months of age it
begins to link the words that it hears to what it sees~\cite{vong2024}. Harnad gave the principle~\cite{harnad1990}. A system of symbols learned from symbols alone has nowhere to stop, as a
language learned from its own dictionary. Its first symbols have to be names, each given to a category that is told apart by what is invariant in what the senses receive, and the strings
of symbols then inherit their meaning from the names of which they are made. That this order is enough has been shown on data: a generic network given 61 hours of what one child saw and
heard between 6 and 25 months of age learns many of the pairs of word and referent of that child, and carries them to referents that it has not seen~\cite{vong2024}. Three principles
follow, and this section keeps to them. The concepts of the records come first, and are learned from the stream with no word (Sections~\ref{sec:C-hidden} to~\ref{sec:C-steps}). A word
is a label that is told, and what it labels is a part of the description of a record. Words compose as descriptions do. In the terms of Section~\ref{sec:C-triad} the invariants of
Harnad are the concepts, each defined by what its transformation does not move, and his categories are the outcomes of the selections.

The description of a record is the branch $a$ on which the selections have put it and its frame $\mathbf s$ on that branch (Fig.~\ref{fig:C-tree}). The record reads it through the
implementation, Eq.~\eqref{eq:C-setting}. A word $w$ of a vocabulary reads it too, as a response whose channels are the words and of which one is told:
\begin{equation}\label{eq:C-text}
p(\mathbf z,w\,|\,a,\mathbf s)=p(\mathbf z\,|\,a,\mathbf s)\;e^{\ell_w},\qquad \ell_w=\mathbf u_w\!\cdot\boldsymbol\phi-\ln\sum_{w'}e^{\mathbf u_{w'}\cdot\boldsymbol\phi},
\end{equation}
with $\boldsymbol\phi(a,\mathbf s,\Delta\mathbf s)$ what a word can read of the description, the branch, the frame and its step $\Delta\mathbf s$ from the record before, and
$\mathbf u_w$ the \textbf{vector of the word}, one number for each of them. The form is that of the models of text with a hidden vector that walks~\cite{arora2016}; here the hidden
vector is the description of a record, and the records fix it.

A noun reads the branch: it is the label of a selection, as the tree, the vase and the plant of Fig.~\ref{fig:C-tree}. A verb reads the step, which concept moved the frame and how;
the classes of verbs by the shape in time of what they tell~\cite{vendler1957} are then classes of paths. An adjective or an adverb reads an amount, a region of a coordinate of the
frame~\cite{gardenfors2012}. A sentence names a selection and then what the concepts did to it, in their order. It is a word in the letters of the generators, and a text is the linear
orthography of Eq.~\eqref{eq:C-setting} told aloud.

In the game of Section~\ref{sec:C-game} a word that is told is one more factor of the evidence of its sample. The potential of the record in the operator of
Eq.~\eqref{eq:C-operator} takes that of the word beside it, $\ell\to\ell+\ell_{w_t}$, and Sections~\ref{sec:C-pure} and~\ref{sec:C-steps} hold as they stand (SI). A word that is told
sharpens the posterior of the description. A record whose word is not told is in a mixed state over the words, and the posterior of the word is the description of the record in text,
Eq.~\eqref{eq:C-prediction} with a word for the response. Read the other way, from a word that is asked for, the same relation returns the records of its branch. The vector of a word
is learned as every other parameter is, by Eq.~\eqref{eq:C-hf}:
\begin{equation}\label{eq:C-word}
\frac{\partial\ln p}{\partial\mathbf u_w}=\sum_{t:\,w_t=w}\langle\boldsymbol\phi\rangle_t-\sum_t\big\langle e^{\ell_w}\boldsymbol\phi\big\rangle_t ,
\end{equation}
with the averages over the posterior of the description at each sample. The vector moves to the descriptions at which the word was told, and away from those at which it was expected.
With the concepts known the description has a few coordinates, and a word is one point of that space: its fixed points are as many numbers.

A text with no records is the same stream with the first factor of Eq.~\eqref{eq:C-text} left out: labels that are told of a description that is not seen. Its evidence is that of
Eq.~\eqref{eq:C-evidence} with the description integrated out, and the words then act on each other. For a frame that stays near one maximum of its potential the integral is Gaussian
(SI), and
\begin{equation}\label{eq:C-pairs}
\ln p(w_1,\dots,w_T)=\frac12\sum_{t,t'}\mathbf u_{w_t}\!\cdot G_{tt'}\,\mathbf u_{w_{t'}}+\text{const},
\end{equation}
an interaction between all the pairs of words of the text, which falls with their separation over the memory of the frame; further from the maximum, interactions of three and more
words follow. In this limit the game is the filter of Kalman~\cite{kalman1960}, and the model is of the kind of the models of text with a hidden vector~\cite{arora2016}. A learner of
text alone has to find the space of the description from the words. A learner that has the records is given it, and learns a word from the samples at which it is told.


"""
open(p, "w").write(head + sec + new + tail)

q = "games_of_concepts_si.tex"; s = open(q).read(); mk = r"\section{The self-consistent game of concepts}\label{si:game}"; assert s.count(mk) == 1
si = r"""\paragraph{Text.} {\sloppy Scripts \texttt{check\_text\_operator.py} and \texttt{check\_text\_field.py}: one coordinate of the frame, three words with vectors $-1$, $0.2$ and $1.3$,
$\boldsymbol\phi=s$, a step $D=0.02$.\par} \emph{The operator.} With a word told at each sample, the factor of the sample in the evidence is the product of the two of
Eq.~\eqref{M-eq:C-text}, and the operator of Eq.~\eqref{M-eq:C-operator} is $\mathcal T_t=e^{\ell(\mathbf z_t,\mathbf s)+\ell_{w_t}}e^{D^{kl}p_kp_l}$; summed over the words, $e^{\ell_w}$
gives one. For small steps the operator of a word alone is $e^{X_w}$ with $X_w=D^{kl}p_kp_l+\ell_w$, and for $\boldsymbol\phi=\mathbf s$
$[X_w,X_{w'}]=2D^{kl}(\mathbf u_{w'}-\mathbf u_w)_kp_l$: two words told in the two orders leave the frame apart along the difference of their vectors (on a grid, to $10^{-14}$ of its
size). \emph{The vector of a word.} Eq.~\eqref{M-eq:C-word} is Eq.~\eqref{M-eq:C-hf} with $\partial\ell_{w_t}/\partial\mathbf u_w=(\delta_{w_tw}-e^{\ell_w})\boldsymbol\phi$. For a text of
24 words the three derivatives are $1.075982$, $-0.401054$ and $-0.674928$ from the posterior and from a finite difference of the evidence, equal to $1.5\times10^{-10}$. \emph{The
description integrated out.} With the vectors counted from their mean and $\ln\sum_we^{\mathbf u_w\cdot\mathbf s}\simeq\frac12\mathbf s\cdot C\mathbf s$, $C$ the covariance of the
vectors of the words, the integral over the path of the frame is Gaussian and gives Eq.~\eqref{M-eq:C-pairs} with $G=(\Sigma^{-1}+C)^{-1}$, where $\Sigma_{tt'}=S_0+2D\min(t,t')$ is the
covariance of the walk from a start of variance $S_0$, and $C$ acts at each sample. For a text of 120 words and $C=0.9$ the two sides are $1.34034838$. In the middle of the text
$G_{t,t+k}/G_{tt}=\rho^k$ ($0.8274$, $0.6846$, $0.4687$, $0.2197$ for $k=1,2,4,8$, both ways), with $\rho=e^{-\sqrt{2DC}}$ to the leading order: the frame remembers $1/\sqrt{2DC}$ words,
$5.3$ here. The mean and the variance of the frame along the text are those of the recursion of Kalman~\cite{kalman1960}, to $2\times10^{-16}$.

"""
open(q, "w").write(s.replace(mk, si + mk))
b = open("references.bib").read()
new = {
"harnad1990": r"""@article{harnad1990,
  author = {Harnad, Stevan}, title = {The symbol grounding problem}, journal = {Physica D}, volume = {42}, pages = {335--346}, year = {1990}, note = {arXiv:cs/9906002},
  comment = {READ IN FULL 2026-12-08 (user's file, the arXiv HTML): symbols learned from symbols alone are a Chinese/Chinese dictionary; grounding bottom-up in iconic representations (analogs of the sensory projections) and categorical representations (detectors of the invariant features of a category); elementary symbols are the names of the categories; composite symbols inherit the grounding (zebra = horse and stripes); capacities to discriminate, identify, describe, produce and respond to descriptions}
}""",
"vong2024": r"""@article{vong2024,
  author = {Vong, Wai Keen and Wang, Wentao and Orhan, A. Emin and Lake, Brenden M.}, title = {Grounded language acquisition through the eyes and ears of a single child}, journal = {Science}, volume = {383}, pages = {504--511}, year = {2024}, doi = {10.1126/science.adi1374},
  comment = {READ IN PART 2026-12-08 (user's PDF): abstract, the description of the data and of the model, the two evaluations. One child, 6 to 25 months, 61 hours of head-camera video, 600,000 frames with 37,500 transcribed utterances; a contrastive network (CVCL) trained on frames and co-occurring utterances; four-way choice of the referent of a word on 22 concepts: 61.6 percent against 25 by chance, 66.7 for CLIP, 81.6 for a linear probe with labels; zero-shot on new objects 34.7 percent}
}""",
"wu2023": r"""@inproceedings{wu2023,
  author = {Wu, Haoyi and Tu, Kewei}, title = {Probabilistic transformer: a probabilistic dependency model for contextual word representation}, booktitle = {Findings of the Association for Computational Linguistics: ACL 2023}, pages = {7613--7636}, year = {2023}, note = {arXiv:2311.15211},
  comment = {READ IN PART 2026-12-08 (user's PDF): abstract, introduction, the statements of Section 2 (a conditional random field over a latent label of each word and the dependency head of each word in several channels, unary and ternary potentials, mean-field inference whose graph resembles a transformer), the list of tasks. Competitive with transformers on small to medium data by the authors' account}
}""",
"lu2026": r"""@inproceedings{lu2026,
  author = {Lu, Jiecheng and Yang, Shihao}, title = {Free energy mixer}, booktitle = {International Conference on Learning Representations}, year = {2026}, note = {arXiv:2602.07160},
  comment = {READ IN PART 2026-12-08 (user's PDF): abstract, introduction, Fig. 1. The values are read through a log-sum-exp for each channel with a learned inverse temperature, the attention weights taken as a prior and tilted by the values; from the average to a selection for each channel; reported gains at equal parameters}
}""",
}
added = [k for k in new if ("{" + k + ",") not in b]
open("references.bib", "w").write(b + "\n" + "\n".join(new[k] for k in added) + "\n"); print("edited; bib added:", added)
