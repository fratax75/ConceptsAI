"""Test 1 of docs/theory/text_in_transformers.md §7: the size of the algebra of the words on a trained model (GPT-2 small).

The operator of a token w, in a transformer, is taken as the implementation of "what this token does to the frame": the
Jacobian J_w of one block's output at the token's position with respect to the residual stream at that position,
J_w = d h^(l+1)_i / d h^(l)_i, for a fixed context before the position and the token w at it. Two measurements:

  A. the dimension of the span of {J_w - 1} over n tokens, against n: one shared operator with a vector per word gives a
     span that saturates (our model: 2 for any number of words); an operator per word gives n;
  B. the algebra that K tokens generate under the commutator, by rounds (as Algebra::close), against K random matrices
     of the same size: saturation means a grammar, growth like the random matrices means implementations only. For K
     letters with no relation at all the counts are those of the free Lie algebra (the formula of Witt): K, then
     K + K(K-1)/2, then + (K^3 - K)/3: for K = 6, 6, 21, 91.

Ranks of sets of 768 x 768 matrices are taken on a fixed random sample of their entries (a coordinate projection keeps
the rank of a set of dense matrices with probability one when it has many more coordinates than the rank).

    python3 check_word_algebra_gpt2.py [cache folder of the model]
"""
import os
import sys
import time

os.environ["HF_HUB_DISABLE_PROGRESS_BARS"] = "1"
import numpy as np
import torch
from torch.func import jacrev
from transformers import GPT2LMHeadModel, GPT2TokenizerFast

out = []


def P(s=""):
    print(s, flush=True)
    out.append(s)


torch.manual_seed(0)
rng = np.random.default_rng(0)
cache = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "models", "hf")
tok = GPT2TokenizerFast.from_pretrained("gpt2", cache_dir=cache)
model = GPT2LMHeadModel.from_pretrained("gpt2", cache_dir=cache).double().eval()
for p in model.parameters():
    p.requires_grad_(False)
d = model.config.n_embd
blocks = model.transformer.h
P(f"GPT-2 small: {model.config.n_layer} layers, d = {d}, {model.config.n_head} heads")

# ---------------------------------------------------------------- the context, and the tokens that vary at its last position
prefix = "The committee met on Tuesday to discuss the budget of the"
prefix_ids = tok(prefix, return_tensors="pt")["input_ids"][0]
pos = len(prefix_ids)  # the position of the token that varies
# frequent tokens with a leading space (whole words), taken from the vocabulary by their id (small ids are frequent in BPE)
candidates = [i for i in range(300, 6000) if tok.decode([i]).startswith(" ") and tok.decode([i])[1:].isalpha()]
tokens = candidates[: 200]
P(f"context: '{prefix}' ({pos} tokens); the token at position {pos} varies over {len(tokens)} whole words, e.g. {[tok.decode([i]) for i in tokens[:6]]}")


def hidden_before(layer, ids):
    """The residual stream entering block `layer`, for the ids (1, T): shape (T, d)."""
    with torch.no_grad():
        h = model.transformer(ids.unsqueeze(0), output_hidden_states=True).hidden_states
    return h[layer][0]


def block_map(layer, h_context):
    """The map h_pos -> block(h)[pos] with the context positions held: the function whose Jacobian is J_w."""
    block = blocks[layer]

    def f(h_last):
        h = torch.cat([h_context, h_last.unsqueeze(0)], 0).unsqueeze(0)
        o = block(h)
        o = o[0] if isinstance(o, tuple) else o  # (1, T, d) in either convention of the library
        return o[0, -1]

    return f


def jacobians(layer, token_ids):
    """J_w - 1 for each token, as rows of a (n, d*d) matrix in double."""
    rows = []
    for w in token_ids:
        ids = torch.cat([prefix_ids, torch.tensor([w])])
        h = hidden_before(layer, ids)
        f = block_map(layer, h[:-1])
        J = jacrev(f)(h[-1])  # (d, d): d output / d input
        rows.append((J - torch.eye(d, dtype=J.dtype)).reshape(-1))
    return torch.stack(rows)


sample = torch.tensor(rng.choice(d * d, size=32768, replace=False))  # the coordinates used for the ranks


def rank_of(rows, tol=1e-8):
    """The rank of a set of vectorised matrices, on the sampled coordinates, relative tolerance."""
    A = rows[:, sample]
    s = torch.linalg.svdvals(A)
    return int((s > tol * s[0]).sum()) if s.numel() else 0


# ---------------------------------------------------------------- A. the span of the operators of the words
P("")
P("A. The dimension of the span of {J_w - 1} over n tokens (one block, the token at the last position varies)")
for layer in (0, 5, 11):
    t0 = time.time()
    rows = jacobians(layer, tokens)
    line = f"  layer {layer:2d}: "
    for n in (5, 10, 20, 50, 100, 200):
        line += f"n={n}: {rank_of(rows[:n])}  "
    norms = rows.norm(dim=1)
    P(line + f"  (|J_w - 1| from {norms.min():.2f} to {norms.max():.2f}; {time.time() - t0:.0f} s)")
    # the singular values: how the span is spread, and how many directions count at the 10% and the 1% level
    s = torch.linalg.svdvals(rows[:, sample])
    P(f"             singular values of the 200, relative to the first: " + ", ".join(f"{v:.3f}" for v in (s[:8] / s[0]).tolist()) + f", ..., {s[49] / s[0]:.1e} (50th), {s[-1] / s[0]:.1e} (last)")
    P(f"             directions above 10% of the first: {int((s > 0.1 * s[0]).sum())}; above 1%: {int((s > 0.01 * s[0]).sum())}")
# the reference: 200 random matrices of the same size, whose span is spread evenly
rand = torch.randn(200, d * d, dtype=torch.float64)
s = torch.linalg.svdvals(rand[:, sample])
P(f"  200 random matrices: singular values relative to the first: " + ", ".join(f"{v:.3f}" for v in (s[:4] / s[0]).tolist()) + f", ..., {s[49] / s[0]:.3f} (50th), {s[-1] / s[0]:.3f} (last); above 10%: {int((s > 0.1 * s[0]).sum())}")

# ---------------------------------------------------------------- B. the algebra generated under the commutator, by rounds
P("")
P("B. The algebra that K tokens generate under the commutator, dimension after each round (as Algebra::close), against K random matrices")


def close_rounds(gens, rounds, max_dim):
    """gens: list of (d, d) matrices. Returns the dimensions after each round; the basis is kept as full matrices."""
    basis = []
    for g in gens:
        trial = torch.stack([b.reshape(-1) for b in basis + [g]])
        if rank_of(trial) > len(basis):
            basis.append(g)
    dims = []
    for _ in range(rounds):
        before = len(basis)
        for b in range(before):
            for g in gens:
                c = basis[b] @ g - g @ basis[b]
                trial = torch.stack([x.reshape(-1) for x in basis + [c]])
                if rank_of(trial) > len(basis):
                    basis.append(c)
                if len(basis) >= max_dim:
                    break
            if len(basis) >= max_dim:
                break
        dims.append(len(basis))
        if len(basis) == before or len(basis) >= max_dim:
            break
    return dims


K = 6
for layer in (0, 5):
    rows = jacobians(layer, tokens[:K])
    gens = [r.reshape(d, d) for r in rows]
    t0 = time.time()
    dims = close_rounds(gens, 2, 400)
    P(f"  layer {layer}: {K} tokens, J_w - 1 as letters: {dims}  ({time.time() - t0:.0f} s)")
scale = rows.norm(dim=1).mean() / d
random_gens = [scale * torch.randn(d, d, dtype=torch.float64) for _ in range(K)]
t0 = time.time()
P(f"  {K} random matrices of the same size and norm: {close_rounds(random_gens, 2, 400)}  ({time.time() - t0:.0f} s)")
P(f"  (the whole space of {d} x {d} matrices has {d * d}; {K} letters give at most {K}, {K + K * (K - 1) // 2}, ... when nothing is shared)")

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "check_word_algebra_gpt2_results.txt"), "w") as fh:
    fh.write("\n".join(out) + "\n")
