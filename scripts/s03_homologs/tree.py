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
    length: float | None = None  # of the edge above this node
    label: str = ""  # raw internal label, e.g. IQ-TREE's "SH-aLRT/UFBoot"


class Family(NamedTuple):
    members: frozenset[str]  # leaf names, in-anchors included
    support: float | None  # support of the edge that defines the family


def _support(label: str) -> float | None:
    label = label.strip()
    if not label:
        return None
    try:  # IQ-TREE writes "SH-aLRT/UFBoot"; the last value is used
        return float(label.split("/")[-1])
    except ValueError:  # e.g. NA, which ape/phangorn write for a split with no bootstrap value
        return None


def parse_newick(text: str) -> Node:
    """Parse a Newick tree; internal labels are supports (and kept raw), with branch lengths.

    Iterative, so trees deeper than Python's recursion limit parse too.
    """
    if "'" in text or '"' in text:
        raise ValueError("quoted Newick labels are not supported")
    text = text.strip().rstrip(";")
    pos, stack, root = 0, [], None

    def label() -> tuple[str, float | None]:
        nonlocal pos
        start = pos
        while pos < len(text) and text[pos] not in "(),:":
            pos += 1
        name, length = text[start:pos].strip(), None
        if pos < len(text) and text[pos] == ":":  # branch length
            pos += 1
            start = pos
            while pos < len(text) and text[pos] not in "(),":
                pos += 1
            length = float(text[start:pos])
        return name, length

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
            n.label, n.length = label()
            n.support = _support(n.label)
        else:
            name, length = label()
            leaf = Node(name, length=length)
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


def write_newick(root: Node) -> str:
    """Newick text with names, internal labels and branch lengths."""

    def text(n: Node) -> str:
        own = f"({','.join(text(c) for c in n.children)}){n.label}" if n.children else n.name
        return own + (f":{n.length:.12g}" if n.length is not None else "")

    return text(root) + ";"


def splits(root: Node) -> dict[frozenset[str], str]:
    """Every non-trivial split, as the side without the alphabetically first leaf, with its label.

    The same for any rooting of the same unrooted tree.
    """
    names = leaf_names(root)
    first, total = min(names), len(names)
    result: dict[frozenset[str], str] = {}

    def walk(n: Node) -> frozenset[str]:
        below = frozenset({n.name}) if not n.children else frozenset().union(
            *(walk(c) for c in n.children))  # fmt: skip
        if n is not root and 2 <= len(below) <= total - 2:
            side = below if first not in below else frozenset(names) - below
            if not result.get(side):
                result[side] = n.label
        return below

    walk(root)
    return result


def _edges(root: Node) -> tuple[dict[int, list[tuple[int, float, str]]], dict[int, Node]]:
    """Undirected edges between node ids (length, label), with degree-2 nodes merged away, and
    the nodes by id."""
    nodes, adj = {}, {}

    def walk(n: Node) -> None:
        nodes[id(n)] = n
        adj.setdefault(id(n), [])
        for c in n.children:
            walk(c)
            edge = (c.length or 0.0, c.label)
            adj[id(n)].append((id(c), *edge))
            adj.setdefault(id(c), []).append((id(n), *edge))

    walk(root)
    for k in [k for k, v in adj.items() if len(v) == 2 and nodes[k].children]:
        (a, la, ta), (b, lb, tb) = adj.pop(k)
        adj[a] = [e for e in adj[a] if e[0] != k] + [(b, la + lb, ta or tb)]
        adj[b] = [e for e in adj[b] if e[0] != k] + [(a, la + lb, ta or tb)]
    return adj, nodes


def _subtree(adj, nodes, here: int, parent: int, length: float, label: str) -> Node:
    children = [_subtree(adj, nodes, k, here, ln, lb) for k, ln, lb in adj[here] if k != parent]
    return Node(nodes[here].name if not children else "", None, children, length,
                label if children else "")  # fmt: skip


def _leaves_beyond(adj, nodes, start: int, parent: int) -> frozenset[str]:
    found, stack = set(), [(start, parent)]
    while stack:
        here, came = stack.pop()
        nxt = [(k, here) for k, _, _ in adj[here] if k != came]
        if not nxt:
            found.add(nodes[here].name)
        stack.extend(nxt)
    return frozenset(found)


def reroot(root: Node, side: frozenset[str]) -> Node:
    """The tree rooted on the edge that separates `side` from the other leaves."""
    adj, nodes = _edges(root)
    for u, edges in adj.items():
        for v, length, label in edges:
            if _leaves_beyond(adj, nodes, v, u) == side:
                half = length / 2
                return Node(children=[_subtree(adj, nodes, v, u, half, label),
                                      _subtree(adj, nodes, u, v, half, label)])  # fmt: skip
    raise ValueError(f"no edge separates {sorted(side)[:3]}... from the rest")


def midpoint_side(root: Node) -> frozenset[str]:
    """The edge holding the midpoint of the longest leaf-to-leaf path, named as in `splits`: the
    side without the alphabetically first leaf."""
    adj, nodes = _edges(root)

    def farthest(start: int) -> tuple[int, dict[int, tuple[int, float]]]:
        back, dist, stack = {start: (start, 0.0)}, {start: 0.0}, [start]
        while stack:
            here = stack.pop()
            for k, length, _ in adj[here]:
                if k not in dist:
                    dist[k] = dist[here] + length
                    back[k] = (here, length)
                    stack.append(k)
        leaves = [k for k in dist if not nodes[k].children]
        return max(leaves, key=lambda k: dist[k]), back

    a, _ = farthest(next(k for k in adj if not nodes[k].children))
    b, back = farthest(a)
    path, here = [], b  # walk from b back to a
    while here != a:
        prev, length = back[here]
        path.append((here, prev, length))
        here = prev
    half, walked = sum(length for _, _, length in path) / 2, 0.0
    for here, prev, length in path:
        if walked + length >= half:
            side = _leaves_beyond(adj, nodes, here, prev)
            names = frozenset(n.name for n in nodes.values() if not n.children)
            return side if min(names) not in side else names - side
        walked += length
    raise ValueError("empty tree")
