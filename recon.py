"""Part 4: Meyer-style range-based set reconciliation over seqhash fingerprints.

Each replica holds a sorted set of 16-byte keys in its OWN KeyedTreap (different
seeds, different insertion orders -> different shapes). A range [lo, hi) is
summarized by fingerprint = product of h(frame(key)) for keys in range, O(log N).
Protocol (simulated; each side only touches its own tree):
  on ('fp', lo, hi, f):    equal -> done; else if I hold <= T keys in range, send
                           ('items', lo, hi, keys, reply=True); else split my range
                           into B sub-ranges at my own quantile keys and send a
                           fingerprint (or item list if <= T) for each.
  on ('items', ..., reply=True):  learn keys I lack; send back keys they lack.
  on ('items', ..., reply=False): learn keys I lack.
"""
import random, time, sys
from rope import KeyedTreap

BRANCH, THRESH = 16, 8
MIN = b""          # lower bound below all 16-byte keys; hi=None is +infinity

def split_range(tree, lo, hi):
    a = tree.rank(lo); b = tree.rank(hi) if hi is not None else len(tree)
    c = b - a
    bounds = [lo] + [tree.select(a + (c * k) // BRANCH) for k in range(1, BRANCH)] + [hi]
    out = []
    for x, y in zip(bounds, bounds[1:]):
        if x == y: continue
        out.append((x, y))
    return out

def describe(tree, lo, hi, stats):
    if tree.count(lo, hi) <= THRESH:
        its = tree.items(lo, hi); stats["items_sent"] += len(its)
        return ("items", lo, hi, its, True)
    stats["fingerprints_sent"] += 1
    return ("fp", lo, hi, tree.fingerprint(lo, hi))

def handle(tree, msg, learned, stats):
    out = []
    for e in msg:
        if e[0] == "fp":
            _, lo, hi, f = e
            if tree.fingerprint(lo, hi) == f: continue
            if tree.count(lo, hi) <= THRESH:
                out.append(describe(tree, lo, hi, stats))
            else:
                out.extend(describe(tree, x, y, stats) for x, y in split_range(tree, lo, hi))
        else:
            _, lo, hi, theirs, reply = e
            mine = set(tree.items(lo, hi)); theirs = set(theirs)
            learned.update(theirs - mine)
            if reply:
                back = sorted(mine - theirs); stats["items_sent"] += len(back)
                out.append(("items", lo, hi, back, False))
    return out

def reconcile(A, B):
    stats = {"rounds": 0, "fingerprints_sent": 0, "items_sent": 0, "messages": 0}
    learnedA, learnedB = set(), set()
    msg = [describe(A, MIN, None, stats)]; sender = "A"
    while msg:
        stats["rounds"] += 1; stats["messages"] += len(msg)
        if sender == "A": msg = handle(B, msg, learnedB, stats); sender = "B"
        else: msg = handle(A, msg, learnedA, stats); sender = "A"
    return learnedA, learnedB, stats

def main(N=100_000, n_del=5, n_ins=5, seed=7):
    rng = random.Random(seed)
    keys = sorted({rng.randbytes(16) for _ in range(N)})
    onlyA = set(rng.sample(keys, n_del))                 # B "deleted" these
    extra = set()
    while len(extra) < n_ins:
        k = rng.randbytes(16)
        if k not in onlyA and k not in set(keys): extra.add(k)
    onlyB = extra                                        # B "inserted" these
    t = time.time()
    A = KeyedTreap(seed=1); shuffled = list(keys); rng.shuffle(shuffled)
    for k in shuffled: A.insert(k)                       # random insertion order
    tA = time.time() - t; t = time.time()
    B = KeyedTreap(seed=2)
    for k in keys: B.insert(k)                           # sorted insertion order, other seed
    for k in onlyA: B.delete(k)                          # then real edits
    for k in onlyB: B.insert(k)
    tB = time.time() - t
    print("built A (%d keys, %.1fs, height %d, root key %s) and B (%d keys, %.1fs, height %d, root key %s)" % (
        len(A), tA, A.height(), A.root.key.hex()[:8], len(B), tB, B.height(), B.root.key.hex()[:8]))
    # sanity: same-set subranges have equal fingerprints despite different shapes
    t = time.time()
    lA, lB, st = reconcile(A, B)
    dt = time.time() - t
    ok = lA == onlyB and lB == onlyA
    print("true diff: |A\\B|=%d |B\\A|=%d ; found: A learned %d, B learned %d ; exact: %s" % (
        len(onlyA), len(onlyB), len(lA), len(lB), ok))
    print("rounds (one-way message passes): %d, range entries sent: %d, fingerprints sent: %d, keys sent: %d, time %.2fs" % (
        st["rounds"], st["messages"], st["fingerprints_sent"], st["items_sent"], dt))
    # apply the result and check both converge to the same root
    for k in lA: A.insert(k)
    for k in lB: B.insert(k)
    print("after applying: |A|=%d |B|=%d roots equal: %s ; shapes still differ (heights %d vs %d)" % (
        len(A), len(B), A.root_hash() == B.root_hash(), A.height(), B.height()))
    assert ok and A.root_hash() == B.root_hash()
    return st

if __name__ == "__main__":
    st = main()
    print("\n-- extra runs (N=100k) --")
    for nd, ni, s in [(0, 0, 11), (1, 0, 12), (50, 50, 13)]:
        print("diff %d deletes + %d inserts:" % (nd, ni)); main(n_del=nd, n_ins=ni, seed=s)
