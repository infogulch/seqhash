"""Balanced trees whose nodes cache the seqhash product of their subtree.

Rope:      implicit-key treap (a sequence): insert/delete at index, split,
           concat, range_hash(i, j) -- all O(log N) expected.
KeyedTreap: ordered by key (a sorted set): insert/delete key, rank/select,
           fingerprint(lo, hi) = product of leaves with lo <= key < hi.
Node product = prod(left) * leaf * prod(right); by associativity the root is
the flat left-to-right product whatever the shape.
"""
import random, sys
from seqhash import mul, ID_BYTES, leaf

sys.setrecursionlimit(10000)

class Node:
    __slots__ = ("key", "val", "prio", "left", "right", "size", "prod")
    def __init__(self, val, prio, key=None):
        self.key, self.val, self.prio = key, val, prio
        self.left = self.right = None
        self.size, self.prod = 1, val

def _upd(n):
    l, r = n.left, n.right
    p = n.val
    s = 1
    if l is not None:
        p = mul(l.prod, p); s += l.size
    if r is not None:
        p = mul(p, r.prod); s += r.size
    n.prod, n.size = p, s
    return n

def _sz(n):
    return n.size if n is not None else 0

def _merge(a, b):
    if a is None: return b
    if b is None: return a
    if a.prio > b.prio:
        a.right = _merge(a.right, b); return _upd(a)
    b.left = _merge(a, b.left); return _upd(b)

def _split_idx(n, k):
    """-> (first k elements, rest)"""
    if n is None: return None, None
    if _sz(n.left) >= k:
        l, r = _split_idx(n.left, k); n.left = r; return l, _upd(n)
    l, r = _split_idx(n.right, k - _sz(n.left) - 1); n.right = l; return _upd(n), r

def _height(n):
    return 0 if n is None else 1 + max(_height(n.left), _height(n.right))

def _inorder(n, out):
    while n is not None:          # iterative-ish: recurse left, loop right
        _inorder(n.left, out); out.append(n); n = n.right
    return out

class Rope:
    def __init__(self, seed=0, root=None):
        self.rng = random.Random(seed); self.root = root
    def __len__(self): return _sz(self.root)
    def root_hash(self): return self.root.prod if self.root else ID_BYTES
    def height(self): return _height(self.root)
    def insert(self, i, elem_hash):
        l, r = _split_idx(self.root, i)
        self.root = _merge(_merge(l, Node(elem_hash, self.rng.random())), r)
    def delete(self, i):
        l, r = _split_idx(self.root, i)
        _, r = _split_idx(r, 1)
        self.root = _merge(l, r)
    def split(self, i):
        """Destructive: returns (Rope of [0,i), Rope of [i,n))."""
        l, r = _split_idx(self.root, i)
        self.root = None
        return Rope(self.rng.random(), l), Rope(self.rng.random(), r)
    def concat(self, other):
        """Destructive: self := self ++ other (priorities stay valid treap-wise)."""
        self.root = _merge(self.root, other.root); other.root = None
        return self
    def prefix_hash(self, k):
        """Product of the first k elements, non-destructive, O(log N)."""
        acc, n = ID_BYTES, self.root
        while n is not None and k > 0:
            ls = _sz(n.left)
            if k <= ls:
                n = n.left
            else:
                if n.left is not None: acc = mul(acc, n.left.prod)
                acc = mul(acc, n.val); k -= ls + 1; n = n.right
        return acc
    def range_hash(self, i, j):
        """Product of elements [i, j), non-destructive, O(log N)."""
        return _range(self.root, i, j)
    def leaves(self): return [n.val for n in _inorder(self.root, [])]

def _range(n, i, j):
    # product of positions [i,j) within subtree n
    if n is None or i >= j: return ID_BYTES
    if i <= 0 and j >= n.size: return n.prod
    ls = _sz(n.left)
    if j <= ls: return _range(n.left, i, j)
    if i > ls: return _range(n.right, i - ls - 1, j - ls - 1)
    return mul(mul(_range(n.left, i, ls), n.val), _range(n.right, 0, j - ls - 1))

# ------------------------------------------------------------------ keyed
def _split_key(n, k):
    """-> (keys < k, keys >= k)"""
    if n is None: return None, None
    if n.key < k:
        l, r = _split_key(n.right, k); n.right = l; return _upd(n), r
    l, r = _split_key(n.left, k); n.left = r; return l, _upd(n)

def _ge(n, lo):          # product of keys >= lo
    acc = ID_BYTES; parts = []
    while n is not None:
        if n.key < lo: n = n.right
        else:
            parts.append(n); n = n.left
    # parts were visited top-down; nodes with key>=lo in decreasing-key order
    for p in reversed(parts):
        acc = mul(mul(acc, p.val), p.right.prod) if p.right is not None else mul(acc, p.val)
    return acc

def _lt(n, hi):          # product of keys < hi
    acc = ID_BYTES
    while n is not None:
        if n.key >= hi: n = n.left
        else:
            if n.left is not None: acc = mul(acc, n.left.prod)
            acc = mul(acc, n.val); n = n.right
    return acc

class KeyedTreap:
    def __init__(self, seed=0):
        self.rng = random.Random(seed); self.root = None
    def __len__(self): return _sz(self.root)
    def root_hash(self): return self.root.prod if self.root else ID_BYTES
    def height(self): return _height(self.root)
    def insert(self, key):
        l, r = _split_key(self.root, key)
        m, r = _split_key(r, key + b"\x00")   # remove existing equal key (set semantics)
        self.root = _merge(_merge(l, Node(leaf(key), self.rng.random(), key)), r)
    def delete(self, key):
        l, r = _split_key(self.root, key)
        _, r = _split_key(r, key + b"\x00")
        self.root = _merge(l, r)
    def rank(self, key):
        """number of keys < key"""
        n, r = self.root, 0
        while n is not None:
            if n.key < key: r += _sz(n.left) + 1; n = n.right
            else: n = n.left
        return r
    def select(self, k):
        n = self.root
        while True:
            ls = _sz(n.left)
            if k < ls: n = n.left
            elif k == ls: return n.key
            else: k -= ls + 1; n = n.right
    def count(self, lo, hi):
        return (self.rank(hi) if hi is not None else len(self)) - self.rank(lo)
    def items(self, lo, hi):
        a = self.rank(lo); b = self.rank(hi) if hi is not None else len(self)
        return [self.select(k) for k in range(a, b)]
    def fingerprint(self, lo, hi):
        """product of leaves with lo <= key < hi (hi=None: +inf), O(log N)."""
        n = self.root
        while n is not None:                    # descend to the split node
            if n.key < lo: n = n.right
            elif hi is not None and n.key >= hi: n = n.left
            else: break
        if n is None: return ID_BYTES
        left = _ge(n.left, lo)
        right = (n.right.prod if n.right is not None else ID_BYTES) if hi is None else _lt(n.right, hi)
        return mul(mul(left, n.val), right)
    def keys(self): return [n.key for n in _inorder(self.root, [])]
