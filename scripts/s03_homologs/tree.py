"""Family membership from the exploratory tree (PDR, Step 3 rules). Standard library only.

The tree is treated as unrooted. Every edge splits the leaves into two sides; its support is the
label of the node below it (IQ-TREE's UFBoot or FastTree's SH-like support). A family is the
smallest side that contains every in-anchor and no out-anchor, which is the in-anchors' clade when
the tree is rooted on the out-anchors. If no side qualifies, an out-anchor sits among the
in-anchors: the tree contradicts biology there, and AnchorError names it. A member is *uncertain*
when no side with support of at least `min_support` lies within the family, contains an in-anchor
and contains the member, i.e. its membership rests only on weak nodes.
"""

from dataclasses import dataclass, field
from typing import NamedTuple


class AnchorError(ValueError):
    pass


@dataclass
class Node:
    name: str = ""
    support: float | None = None
    children: list["Node"] = field(default_factory=list)


class Family(NamedTuple):
    members: frozenset[str]  # leaf names, in-anchors included
    support: float | None  # support of the edge that defines the family


def _support(label: str) -> float | None:
    label = label.strip()
    if not label:
        return None
    return float(label.split("/")[-1])  # IQ-TREE writes "SH-aLRT/UFBoot"; the last value is used


def parse_newick(text: str) -> Node:
    """Parse a Newick tree; internal labels are supports, branch lengths are ignored.

    Iterative, so trees deeper than Python's recursion limit parse too.
    """
    if "'" in text or '"' in text:
        raise ValueError("quoted Newick labels are not supported")
    text = text.strip().rstrip(";")
    pos, stack, root = 0, [], None

    def label() -> str:
        nonlocal pos
        start = pos
        while pos < len(text) and text[pos] not in "(),:":
            pos += 1
        name = text[start:pos].strip()
        if pos < len(text) and text[pos] == ":":  # branch length
            pos += 1
            while pos < len(text) and text[pos] not in "(),":
                pos += 1
        return name

    while pos < len(text):
        char = text[pos]
        if char == "(":
            n = Node()
            if stack:
                stack[-1].children.append(n)
            root = root or n
            stack.append(n)
            pos += 1
        elif char == ",":
            if not stack:
                raise ValueError(f"malformed Newick at position {pos}")
            pos += 1
        elif char == ")":
            if not stack:
                raise ValueError(f"malformed Newick at position {pos}")
            n = stack.pop()
            pos += 1
            n.support = _support(label())
        else:
            leaf = Node(label())
            if stack:
                stack[-1].children.append(leaf)
            elif root is None:
                root = leaf
            else:
                raise ValueError(f"trailing characters in Newick at position {pos}")
    if stack or root is None:
        raise ValueError("unbalanced parentheses in Newick")
    return root


def leaf_names(root: Node) -> list[str]:
    """Leaf names, left to right."""
    names, stack = [], [root]
    while stack:
        n = stack.pop()
        if n.children:
            stack.extend(reversed(n.children))
        else:
            names.append(n.name)
    return names


def _sides(root: Node) -> tuple[list[str], list[tuple[int, float | None]]]:
    """Leaf names and both sides of every edge as bitmasks over them, with the edge's support."""
    names = leaf_names(root)
    index = {name: i for i, name in enumerate(names)}
    everything = (1 << len(names)) - 1
    masks: dict[int, int] = {}
    order, stack = [], [root]
    while stack:  # pre-order; reversed gives children before parents
        n = stack.pop()
        order.append(n)
        stack.extend(n.children)
    sides = []
    for n in reversed(order):
        if n.children:
            masks[id(n)] = 0
            for child in n.children:
                masks[id(n)] |= masks[id(child)]
        else:
            masks[id(n)] = 1 << index[n.name]
        if n is not root:
            sides.append((masks[id(n)], n.support))
            sides.append((everything ^ masks[id(n)], n.support))
    return names, sides


def _mask(names: list[str], chosen: set[str]) -> int:
    return sum(1 << i for i, name in enumerate(names) if name in chosen)


def _members(names: list[str], mask: int) -> frozenset[str]:
    return frozenset(name for i, name in enumerate(names) if mask >> i & 1)


def anchored_family(
    root: Node, known: set[str], in_anchors: set[str], out_anchors: set[str]
) -> Family:
    names, sides = _sides(root)
    repeated = (
        sorted({n for n in names if names.count(n) > 1}) if len(set(names)) < len(names) else []
    )
    if repeated:
        raise ValueError(f"tree leaves listed twice: {', '.join(repeated[:5])}")
    unknown = sorted(set(names) - known)
    if unknown:
        raise ValueError(f"tree leaves the step did not write: {', '.join(unknown[:5])}")
    absent = sorted(known - set(names))
    if absent:
        raise ValueError(
            f"sequences the step wrote are missing from the tree: {', '.join(absent[:5])}"
        )
    missing = sorted((in_anchors | out_anchors) - set(names))
    if missing:
        raise ValueError(f"anchors missing from the tree: {', '.join(missing)}")
    if not in_anchors or not out_anchors:
        raise ValueError("a family needs at least one in-anchor and one out-anchor")
    ins, outs = _mask(names, in_anchors), _mask(names, out_anchors)
    good = [(m, sup) for m, sup in sides if m & ins == ins and not m & outs]
    if not good:
        smallest = min((m for m, _ in sides if m & ins == ins), key=int.bit_count)
        inside = sorted(_members(names, smallest & outs))
        raise AnchorError(f"out-anchors inside the in-anchors' group: {', '.join(inside)}")
    mask, support = min(good, key=lambda item: item[0].bit_count())
    return Family(_members(names, mask), support)


def uncertain(root: Node, family: Family, in_anchors: set[str], min_support: float) -> set[str]:
    names, sides = _sides(root)
    members, ins = _mask(names, set(family.members)), _mask(names, in_anchors)
    certain = 0
    for mask, support in sides:
        if support is not None and support >= min_support and mask & ~members == 0 and mask & ins:
            certain |= mask
    return set(_members(names, members & ~certain)) - in_anchors
