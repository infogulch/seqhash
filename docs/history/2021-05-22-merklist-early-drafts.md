> **Superseded — see [../WRITEUP.md](../WRITEUP.md).** Historical copy kept for the record; see [../HISTORY.md](../HISTORY.md) for context. Not a current specification and makes no current security claim.

# Merklist early drafts (unpublished)

- Source: infogulch/notebooks commit 2dcbc90 'Add notebooks' (2021-05-22 01:21 UTC): files 00-Merklist.ipynb, 01-Merklist-Tree.ipynb, 02-Merklist-Field.ipynb. Recovered from git history.
- 00-Merklist.ipynb became 2021-07-07-Merklist.ipynb in ba78bd0 (2021-07-07); the Tree and Field drafts were renamed 2021-XX-XX-* and then removed in 7b02cb1 (2021-07-07 20:17 UTC, 'move drafts to other branch'). That other branch is not on GitHub; the content below is the last public version (ba78bd0).
- 00-Merklist (May 2021) is nearly identical in substance to the published post (same sha512 → 8×8 uint8 construction, same code and outputs); its title was 'Merklist Tree' and its lead sentence promised O(log N) mutations. Only its title/intro and its closing sections (which differ from the published post) are reproduced here; see 2021-07-07-merklist-blog-post.md for the shared body (definition, hash_m, mul_m, associativity/non-commutativity demos, repeat_m).

---

## 00-Merklist.ipynb (2021-05-22) — title and intro

# Merklist Tree
Using matrix multiplication's associativity and non-commutativity to construct a digest / summary of an ordered list of elements where mutations to the list can be computed, verified, and stored using $O(log(N))$ time and space. Due to the associativity property, arbitrarily divided adjacent sub-lists can be summarized independently and combined to find the summary of their concatenation.

## Construction



### Closing sections of the May 2021 draft (verbatim)

## "Merklist"?

Merklist ~ [Merklix](https://www.deadalnix.me/2016/09/24/introducing-merklix-tree-as-an-unordered-merkle-tree-on-steroid/) ~ [Merkle](https://en.wikipedia.org/wiki/Merkle_tree)

# "Tree"?
Ok great, so now we can construct a hash for a list that always produces the same hash for the same list, independent of which pairs in the list are reduced first. I think this enables verifyably adding or removing any number of elements at any point in the list with only $O(log(N))$ additional time and space, but what does that look like specifically? Or alternatively, where does the "Tree" part of "Merlist Tree" come in?

To be continued...

# Conclusion / Security
This appears to me to be a reasonable way to define the hash of a list. Definitionally, it needs to preserve the order of elements; this is provided by the non-commutativity property. For efficiency, it would be nice if any two sublists can have a known equality; this is provided by the associativity property. It's not clear to me under what circumstances any information about what is contained in the list could be derived from the hash.

Obviously, being "not clear to me how" is not a proof of impossibility. Matrixes are well-studied objects, perhaps such information is already known. If *you* know something about deriving the preimage of a [matrix ring](https://en.wikipedia.org/wiki/Matrix_ring), $R_{256}^{8×8}$, I would be very interested to know.

*If* this construction has the appropriate security properties, it seems to be a better merkle tree in all respects. Any use of a merkle tree could be replaced with this, and it would enable many more use-cases where merkle trees are not applicable. For example, this would allow you to track the hash of a btree-like structure over time with no additional cost (asymptotically). Of course, these ideas are putting the cart before the horse; we need to know more about its properties first.


---

## 2021-XX-XX-Merklist-Tree.ipynb (stub, as of ba78bd0)

# Merklist Tree

Part 2 of the Merklist idea. Constructing a tree structure of summarized sublists, so that mutations to the list can be computed, verified, and stored using $O(log(N))$ time and space.



---

## 2021-XX-XX-Merklist-Field.ipynb (as of ba78bd0; content same as 02-Merklist-Field.ipynb from 2021-05-22)

Note: this cell references f1, f2, f3, which are not defined in this notebook (it would not run standalone).

```python

```

## Inverse?


```python
# Q: If you compute the inverse of one of these matrixes and multiply it to the right of the position
#    where it was originally multiplied it should "delete" that element as if the element was never added.
#    I'm uncertain of the possibility and frequency of such inverse matrices over finite fields.
#    If this scenario is possible to construct, I think we should "define" this operation as deletion.

# See: https://en.wikipedia.org/wiki/Determinant#Properties_of_the_determinant

def det2(mat, m=256):
    ((a, b),
     (c, c)) = mat
    return (a*c - b*c) % m

def det3(mat, m=256):
    ((a, b, c),
     (d, e, f),
     (g, h, i)) = mat
    return (a*e*i + b*f*g + c*d*h - c*e*g - b*d*i - a*f*h) % m

def det(mat, m=256):
    # I dislike having to round here, but it returns a float
    # I wish it returned a native "B" type
    return int(round(np.linalg.det(mat),0)) % m

a = ((-2,2,-3),(-1,1,3),(2,0,-1))
assert_equal(det(a), 18)
assert_equal(det(a), det3(a))

# ?
# assert that they didn't change since the last time I ran it
assert_equal(det(f1), 128)
assert_equal(det(f2), 160)
assert_equal(det(f3), 128)
```

[This](https://math.stackexchange.com/questions/273054/how-to-find-matrix-inverse-over-finite-field) suggests to find the inverse matrix by first finding the adjugate then applying

> (1/det(A))adj(A)=inv(A)

Under mod p

---

The [adjugate](https://en.wikipedia.org/wiki/Adjugate_matrix) is the inverse of the cofactor matrix.

---

The cofactor matrix is made by multiplying the matrix minor of each (i,j) of the original matrix times a sign factor.

---

The (i,j)-minor of matrix A is the determinant of the matrix A with row i & column j removed.
