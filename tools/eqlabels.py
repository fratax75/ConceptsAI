#!/usr/bin/env python3
"""Map the labels of the manuscript to their present numbers, for the documentation.

Reads the .aux files that pdflatex writes for the manuscript and the SI, and writes one Doxygen page,
docs/equations.dox, with one entry per label: `eq:C-closure` becomes the section `eq_C-closure` titled "Eq. (23)".
A comment in the code writes \\eq{C-closure} (an alias of \\ref eq_C-closure, see docs/Doxyfile.in), and Doxygen
renders "Eq. (23)" linked to that entry. A label of the SI with a kind of its own, `si:eq:L-error`, is written
\\si{eq_L-error}: the colons become underscores. The number lives only in the generated page, so when the manuscript
changes one runs pdflatex, this script, and the documentation, and every link is right again.

Usage:  python3 tools/eqlabels.py games_of_concepts.aux [games_of_concepts_si.aux ...] -o docs/equations.dox

A line of the .aux has the form (with hyperref)
    \\newlabel{eq:C-closure}{{23}{14}{The game, step by step}{equation.3.23}{}}
or (without)
    \\newlabel{eq:C-closure}{{23}{14}}
The fields are the number, the page and, with hyperref, the title of the enclosing section.
"""
import argparse
import datetime
import os
import re
import sys

# What a label of each kind is called in the text; the prefix of the label gives the kind.
KIND = {"eq": "Eq. ({n})", "fig": "Fig. {n}", "tab": "Table {n}", "sec": "Section {n}", "si": "Section {n}",
        "app": "Appendix {n}"}


def read_labels(path):
    """The labels of one .aux file, in order: a list of (label, number, page, title)."""
    labels = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            m = re.match(r"\\newlabel\{([^}]*)\}\{(.*)\}\s*$", line)
            if not m:
                continue
            label, rest = m.group(1), m.group(2)
            if label.endswith("@cref"):  # the extra labels of cleveref
                continue
            fields = split_groups(rest)
            number = clean(fields[0]) if len(fields) > 0 else ""
            page = clean(fields[1]) if len(fields) > 1 else ""
            title = clean(fields[2]) if len(fields) > 2 else ""
            labels.append((label, number, page, title))
    return labels


def split_groups(s):
    """The top-level {...} groups of a string, as a list of their contents."""
    groups, depth, start = [], 0, None
    for i, c in enumerate(s):
        if c == "{":
            if depth == 0:
                start = i + 1
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                groups.append(s[start:i])
    return groups


def clean(s):
    """A field of the .aux as plain text: TeX commands removed, braces removed."""
    s = re.sub(r"\\[a-zA-Z@]+\s*", "", s)  # \relax, \protect, \textbf ...
    return s.replace("{", "").replace("}", "").strip()


def entry(label, number, page, title, source):
    """The lines of the Doxygen entry of one label."""
    parts = label.split(":")  # eq:C-closure ; si:eq:L-error (a label of the SI with a kind of its own)
    kind = parts[0] if len(parts) > 1 else ""
    text_kind = parts[1] if len(parts) > 2 and parts[1] in KIND else kind
    ref = "_".join(parts)  # the name of the Doxygen section: the colons of the label become underscores
    text = KIND.get(text_kind, "{n}").format(n=number) if number else label
    where = f"page {page}" if page else ""
    if title:
        if len(title) > 70:  # the "title" of a figure is its caption
            title = title[:70].rsplit(" ", 1)[0] + "..."
        where += f", in *{title}*" if where else f"in *{title}*"
    lines = [f"\\subsection {ref} {text}", f"Label `{label}` of {source}" + (f", {where}." if where else ".")]
    return lines


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("aux", nargs="+", help=".aux files, the manuscript first")
    ap.add_argument("-o", "--output", default="docs/equations.dox", help="the Doxygen page to write")
    args = ap.parse_args(argv)

    today = datetime.date.today().isoformat()
    out = ["/**", "\\page equations Equations of the manuscript", "",
           f"Built on {today} by `tools/eqlabels.py` from " + ", ".join(f"`{os.path.basename(p)}`" for p in args.aux) + ".",
           "A comment in the code refers to a label of the manuscript as `\\eq{C-closure}`, `\\sec{C-steps}`,",
           "`\\fig{memory}` or `\\si{concepts}`, and the number below is what the reader sees. When the manuscript",
           "changes: pdflatex, then `cmake --build build --target equations` (or this script), then the documentation.", ""]
    total = 0
    for path in args.aux:
        labels = read_labels(path)
        source = os.path.basename(path).replace(".aux", "")
        part = "main text" if "si" not in source.split("_") else "supplementary information"
        out += [f"\\section {source.replace('-', '_')} The {part} (`{source}.tex`): {len(labels)} labels", ""]
        for label, number, page, title in labels:
            out += entry(label, number, page, title, f"`{source}.tex`") + [""]
        total += len(labels)
    out += ["*/", ""]
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as f:
        f.write("\n".join(out))
    print(f"{args.output}: {total} labels from {len(args.aux)} file(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
