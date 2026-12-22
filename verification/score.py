#!/usr/bin/env python3
"""Score a fixed, preselected batch of site-ordered four-bit Ramsey images."""
from argparse import ArgumentParser
from collections import Counter
import secrets
import sys

CLASSES = (("1000 0001", "0100 0010"), ("0110", "1001"), ("1101 1011", "1110 0111"))
DESIGNS = {"independent": (323, (5, 9, 11)), "one-vacancy": (61, (1, 2, 2))}


def score(lines, design):
    n, weights = DESIGNS[design]
    points = {}
    for (positive, negative), w in zip(CLASSES, weights):
        points.update(dict.fromkeys(positive.split(), w))
        points.update(dict.fromkeys(negative.split(), -w))
    counts = Counter()
    for line_no, line in enumerate(lines, 1):
        word = line.strip()
        if len(word) != 4 or not set(word) <= {"0", "1"}:
            raise ValueError(f"line {line_no}: expected four bits in site order")
        counts[word] += 1
    if sum(counts.values()) != n:
        raise ValueError(f"expected a fixed batch of {n} images")
    return sum(points.get(y, 0)*m for y, m in counts.items())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("design", choices=DESIGNS)
    parser.add_argument("file", nargs="?", type=open, default=sys.stdin)
    args = parser.parse_args()
    try:
        total = score(args.file, args.design)
    except ValueError as exc:
        parser.error(str(exc))
    print("Score", total)
    if total == 0:
        print("Fair tie break")
        print(secrets.choice(("A", "B")))
    else:
        print("A" if total > 0 else "B")
