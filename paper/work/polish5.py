import re
p = "games_of_concepts.tex"; m = open(p).read()
i0 = m.index(r"\section{Learning by concepts}\label{sec:concepts}"); mark = "%==========================================================================\n\\section{The self-consistent game of concepts}"; i1 = m.index(mark)
head, sec, tail = m[:i0], m[i0:i1], m[i1:]
def rx(phrase): return r"\s+".join(re.escape(w) for w in phrase.split())
def rep(old, new):
    global sec
    pat = rx(old); assert len(re.findall(pat, sec)) == 1, (len(re.findall(pat, sec)), old[:50]); sec = re.sub(pat, lambda _: new, sec)
rep("What is kept is the generators and the density of the records in the reference frame, and the answer is an interpolation around them with the weights of the posterior.",
    "What is kept is the generators and the density of the records in the reference frame.")
rep(r"Following the human experience again, text is taken in the order in which it is learned. A child looks and listens for months before it speaks, and between six and nine months of age it begins to link the words that it hears to what it sees~\cite{vong2024}.",
    "Following recently reported results on the development of children~\\cite{vong2024}, text is taken here in the order in which it is learned. Children look and listen for months before\nthey speak, and between six and nine months of age they begin to link the words that they hear to what they see.")
open(p, "w").write(head + sec + tail); print("edited")
