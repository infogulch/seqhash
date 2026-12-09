> **Superseded — see [../WRITEUP.md](../WRITEUP.md).** Historical copy kept for the record; see [../HISTORY.md](../HISTORY.md) for context. Not a current specification and makes no current security claim.

# List hash as matrices over finite fields (Merklist-GF)

- Published URL: https://blog.infogulch.com/2021/07/15/Merklist-GF.html (domain no longer resolves as of 2026-10-20; recovered from git)
- Source notebook: https://github.com/infogulch/notebooks/blob/master/Merklist-GF.jl (Pluto.jl v0.15.1, Julia)
- Dates: notebook added 2021-07-13 15:15 CDT (3a89b1f, then titled "Merklist over Galois Fields"); rendered HTML published to infogulch/index gh-pages 2021-07-15 20:55 CDT (a8902f8) and re-run "with 1M elements" 21:03 CDT (3a09bc9); .jl source updated 2021-07-16 18:31 CDT (b953d87). The published HTML's cell code matches the final .jl verbatim.
- Outputs below are taken from the Pluto state embedded in the published HTML (gh-pages commit 3a09bc9), so they are the author's own run. Runtimes are from that state.
- Announced in a comment on Crypto SE 91970 (2021-07-16 02:10 UTC) and asked about on Math SE 4200988 (2021-07-17).

---

# List hash as matrices over finite fields

In my [previous post](https://blog.infogulch.com/merklist/2021/07/07/Merklist.html), we explored a definition for the hash of a list: hash each element, interpret the hash digest as a matrix with 8-bit unsigned int elements, and define the hash of the whole list to be the result of multiplying the matrices together. We found that this has some neat properties and works for a small number of elements, but  we also found that this definition is deficient because after enough entries are multiplied the list hash degenerates into the zero matrix.

If there is a primary reason this construction of the idea doesn't work, it's because the element hashes interpreted as matrices aren't invertible. The chance that a random matrix with integer mod 256 elements is invertible is equivalent to the chance of every element being odd; with 64 elements and a 50% chance per element, that's an overall $\frac{1}{2^{64}}$ chance. Meaning it's *possible* but very unlikely, and definitely not computationally efficient to find.

However, if we choose a different element type this degeneracy problem can be solved. Here we experiment with using [finite field](https://en.wikipedia.org/wiki/Finite_field) elements instead -- specifically $GF(256)$ which provides a $\frac{255}{256}$ chance of being invertible (much better!). At the end we also observe what in my opinion is the biggest benefit of this kind of definition for the hash of a list.

## Galois Fields

Finite fields aka Galois Fields have existed for a long time and binary fields in particular (like $GF(256)$ we use here) are used extensively by [cryptographic routines like AES](https://www.cs.uaf.edu/2015/spring/cs463/lecture/03_23_AES.html), and some CPUs even have [dedicated instructions](https://en.wikipedia.org/wiki/CLMUL_instruction_set) to enable fast math operations in the field.

For a number-theory description of galois fields, this Cryptography StackOverflow [answer to 'Galois fields in cryptography'](https://crypto.stackexchange.com/a/2718/6556) gives a great overview.

For an on-the-metal description of how math operations $+-\div×$ work in $GF(256)$, this page seems to cover it nicely: [samiam.org/galois.html](https://samiam.org/galois.html)

## Code

The code in this post is written in [Julia](https://julialang.org/) using a computational notebook [Pluto.jl](https://plutojl.org/).

The main packages that we'll use are [GaloisFields.jl](https://github.com/tkluck/GaloisFields.jl) which supports defining a much wider range of fields than what we use here, and [LinearAlgebraX.jl](https://github.com/scheinerman/LinearAlgebraX.jl) which defines functions that operate on exact/finite matrices (as opposed to Real/float).

```julia
using GaloisFields,  LinearAlgebraX,  SHA
```

```julia
using Base.Iterators, Base.Threads, Printf
```

First lets define the field we'll be using today:

```julia
const G = @GaloisField! 2^8 β
```
Output:
```
𝔽₂₅₆
```

## Quick tour of the field 𝔽₂₅₆

Typical use of fields offered by this library includes exponentiating $β$ and performing operations on the results.

```julia
β^10
```
Output:
```
β^6 + β^5 + β^4 + β^2
```

```julia
β^10 * (β^10 + β^6)
```
Output:
```
β^7 + β^6 + β^5 + β^4 + β^3
```

The most notable feature of finite fields is that the results of all operations are also members of the field.

```julia
β^256
```
Output:
```
β
```

This is fun to play with but we need to convert bytes into field values and back. So we define some (ill-advised) conversion functions:

```julia
begin # conversions between G <-> UInt8 and Matrix{G} <-> Matrix{UInt8}

Base.convert(::Type{UInt8}, gf::G) = gf.n
Base.convert(::Type{G}, i::UInt8) = G(GaloisFields.Bits(), i)

display(x::G) = convert(UInt8, x)
display(x::Matrix{G}) = convert(Matrix{UInt8}, x)
	
end;
```

> Note, the author of the GaloisFields package [recommended against](https://github.com/tkluck/GaloisFields.jl/issues/17#issuecomment-879399545) implementing these conversion definitions as overrides on `Base.convert` because they can cause problems if you're not careful. We use them here in lieu of a better built-in solution.

Byte values successfully round-trip through these conversions:

```julia
display(convert(G, 0x11))
```
Output:
```
0x11
```

By the way, you can also call functions that take a single parameter like this, which I use throughout this post:

```julia
convert(G, 0x11) |> display
```
Output:
```
0x11
```

Addition is actually XOR:

```julia
convert(G, 0x18) + convert(G, 0x08) |> display
```
Output:
```
0x10
```

And multiplication is... lets say not what you learned in high school algebra. That's ok though, it still offers the properties of multiplication that we need.

```julia
convert(G, 0x20) * convert(G, 0x08) |> display
```
Output:
```
0x1d
```

Another notable property of finite fields is that every (nonzero) element has an inverse, which is not true of the ring of integers mod 256:

```julia
inv(convert(G, 0x08)) |> display
```
Output:
```
0xad
```

## Deriving matrix entries from bytes

We have a new requirement compared to the last version: the matrix returned by `mk_entry` must be [invertible](https://en.wikipedia.org/wiki/Invertible_matrix).

`mk_entry` uses the `sha2_512` hash of `data` to derive an invertible 8×8 Matrix{𝔽₂₅₆}. Every candidate matrix hash has a 1/256 chance of not being invertible, so if the invertibility check fails a new matrix hash based on `data` is calculated and attempted again. Each round is calculated by prefixing `data` with a byte indicating the attempt number, as in:

```julia
# note: * is concatenation in julia, because monoid
digest_round1 = sha2_512([UInt8(1)] * data)
digest_round2 = sha2_512([UInt8(2)] * data)
digest_round3 = sha2_512([UInt8(3)] * data)
...
```

The first invertible digest in this sequence is taken to be the matrix hash of `data`. It is very rare that more than a couple rounds are needed to find an invertible matrix.

`mk_entry` is defined below.

```julia
begin
	
# keep count of rejected candidates by round number because I'm curious
mk_entry_rejections = zeros(Int, 64)

function mk_entry(data::SHA.AbstractBytes)
	for i in 1:64
		ctx = SHA2_512_CTX()
		update!(ctx, [UInt8(i)])
		update!(ctx, data)
		digest = digest!(ctx)
		mat = convert(Matrix{G},reshape(digest, 8, 8))
		if detx(mat) != 0
			return mat
		end
		mk_entry_rejections[i] += 1 # note this rejection in the bucket for this round
	end
end

# Future: Use a different rejection design based on blake3 extended hash output?
# https://github.com/pixel27/Blake3Hash.jl

mk_entry(data::AbstractString) = mk_entry(String(data))
mk_entry(data::String) = mk_entry(codeunits(data))

end;
```

So what do entries look like?

```julia
mk_entry("Hello world!")
```
Output:
```
8×8 Matrix{𝔽₂₅₆}:
                           β^7 + β^5  …        β^7 + β^6 + β^5 + β^4 + β^2 + β + 1
                       β^4 + β^3 + β                           β^7 + β^6 + β^2 + β
                           β^6 + β^5                           β^7 + β^5 + β^4 + 1
           β^7 + β^6 + β^4 + β^2 + β                                 β^3 + β^2 + 1
                     β^7 + β^6 + β^2                         β^5 + β^4 + β^3 + β^2
       β^6 + β^5 + β^4 + β^2 + β + 1  …  β^7 + β^6 + β^5 + β^4 + β^3 + β^2 + β + 1
 β^7 + β^6 + β^5 + β^3 + β^2 + β + 1                         β^6 + β^4 + β^3 + β^2
                       β^4 + β^3 + 1                     β^6 + β^4 + β^3 + β^2 + 1
```

Hm, that's not very easy to read or compare, so we can convert entries back to UInt8 for display:

```julia
mk_entry("Hello world!") |> display
```
Output:
```
8×8 Matrix{UInt8}:
 0xa0  0x92  0xd1  0x69  0xda  0xea  0xdf  0xf7
 0x1a  0x2c  0x06  0x76  0x9f  0xa7  0xee  0xc6
 0x60  0x86  0x66  0x4e  0x54  0xf5  0xb8  0xb1
 0xd6  0x63  0x95  0x86  0x11  0x36  0xc9  0x0d
 0xc4  0xb7  0xa5  0x6b  0x32  0xa8  0x45  0x3c
 0x77  0x28  0x97  0xcf  0xa2  0x42  0x21  0xff
 0xef  0x55  0xb8  0xaf  0x81  0x38  0x16  0x5c
 0x19  0xe7  0x4a  0xbd  0xee  0x40  0x85  0x5d
```

## A tour of matrix multiplication properties

We are using the matrix multiplication operation because it exhibits two desirable properties in particular:

* Associativity
* Non-Commutativity

This is an unusual combination of properties for an operation:

|     | associative | commutative |
| --- | ---         | ---         |
| $a+b$   | ✅ | ✅ |
| $a×b$   | ✅ | ✅ |
| $a-b$   | ❌ | ❌ |
| $a\div b$   | ❌ | ❌ |
| $a^b$ | ❌ | ❌ |
| $M×N$ | ✅ | ❌ |

Lets explore this with some simple examples for Merklist matrices. Here are a couple entries we can use to demonstrate.

```julia
a = mk_entry("A"); b = mk_entry("B"); c = mk_entry("C");
```

### Associativity

If matrix multiplication is associative, then calculating the result of $a*b*c$ as $(a*b)*c$ vs $a*(b*c)$ should result in the same matrix, which you can see below:

```julia
[ (a*b)*c, a*(b*c) ] .|> display
```
Output:
```
[1] 8×8 Matrix{UInt8}:
 0x72  0x8e  0xdc  0x79  0x0a  0x36  0xfc  0xa5
 0x31  0xba  0xa7  0x84  0xae  0x66  0x8c  0xd6
 0x7d  0xf6  0x8b  0xcc  0x4d  0xe9  0x0e  0x45
 0xab  0xf0  0x11  0x47  0x2f  0x05  0x5b  0x2d
 0xdb  0x5e  0x68  0x1f  0x6a  0xb7  0x00  0x10
 0x7c  0x00  0x4a  0x24  0xe3  0x48  0x66  0xfb
 0x91  0x39  0xdb  0x9e  0x5b  0x86  0x94  0x00
 0x7d  0x4d  0x0a  0xff  0x2e  0x4c  0x64  0xf0
[2] 8×8 Matrix{UInt8}:
 0x72  0x8e  0xdc  0x79  0x0a  0x36  0xfc  0xa5
 0x31  0xba  0xa7  0x84  0xae  0x66  0x8c  0xd6
 0x7d  0xf6  0x8b  0xcc  0x4d  0xe9  0x0e  0x45
 0xab  0xf0  0x11  0x47  0x2f  0x05  0x5b  0x2d
 0xdb  0x5e  0x68  0x1f  0x6a  0xb7  0x00  0x10
 0x7c  0x00  0x4a  0x24  0xe3  0x48  0x66  0xfb
 0x91  0x39  0xdb  0x9e  0x5b  0x86  0x94  0x00
 0x7d  0x4d  0x0a  0xff  0x2e  0x4c  0x64  0xf0
```

**This is the key property that will unlock use-cases that have gone unaddressed due to the design of hash functions up to this point.**

### Non-Commutativity

If matrix multiplication is not commutative, then multiplying a matrix from the left ($a*b$) vs from the right ($b*a$) *should* cause the result to be different, which you can see is the case below:

```julia
[ a*b, b*a ] .|> display
```
Output:
```
[1] 8×8 Matrix{UInt8}:
 0x60  0x59  0x99  0xdb  0x7a  0xe9  0x3b  0x88
 0x8c  0x24  0x2c  0x6c  0xf2  0x58  0x85  0x06
 0xe3  0xdf  0xd2  0xb1  0xc1  0x63  0x6d  0xe4
 0x4e  0x1a  0x7a  0x53  0xd0  0xf8  0xfd  0x5e
 0xa3  0x86  0x17  0x68  0x49  0xbf  0x37  0x3b
 0x7b  0x11  0xab  0x4a  0xb4  0xda  0x39  0x0e
 0xdb  0x16  0xc2  0x36  0x3f  0x97  0x9b  0x8e
 0x07  0x3f  0xb1  0xf1  0xb9  0x6b  0x24  0xc7
[2] 8×8 Matrix{UInt8}:
 0xcd  0x76  0xe3  0x03  0xe4  0xa3  0x6f  0x48
 0x6d  0xb7  0xa3  0xec  0xb2  0xad  0x6a  0xdd
 0x12  0x4b  0x94  0x03  0x7f  0xf1  0x2a  0xa4
 0xb8  0x1c  0xd8  0x67  0x37  0x15  0x8d  0xfa
 0xec  0x06  0xd8  0xd8  0xc4  0x07  0x88  0x45
 0xce  0x73  0xad  0x50  0x40  0x0b  0x32  0xca
 0x28  0x29  0x00  0x20  0x3f  0x95  0xad  0x1b
 0xf7  0xc2  0x76  0x3c  0x42  0x76  0x39  0xe1
```

We *want* non-commutativity, because otherwise the result wouldn't describe a list.  Elements in a list have a defined order, that's what makes it a list and not something else like a set.

## Finding the hash of a large list

Now, invertible matrices over finite fields form a [group](https://en.wikipedia.org/wiki/Group_(mathematics)), meaning that we should never run into any degenerate cases like a zero matrix. But the minimum we might do to validate this emperically is test it with a list that has a lot of elements. Lets try $count.

```julia
count = 1000000;
```

#### Helper definitions

```julia
# format_int is shorthand for formatting the digits of an an int into a string
format_int(x::Int) = @sprintf("%d", x);
```

```julia
# chunk_range partitions a UnitRange into `n` ranges, with leftover elements spread 
# among the first chunks
function chunk_range(r::UnitRange{}, n::Int)
	# this is why I prefer 1-based indexing, c'est la vie
	chunk_size = (r.stop-r.start+1) ÷ n
	if chunk_size * n < (r.stop-r.start+1)
		chunk_size += 1
	end
	collect(partition(r, chunk_size))
end;
```

```julia
# zero is the zero-matrix over G, and is just used for initialization
zero = zeros(G, 8, 8);
```

### Single thread

```julia
# Normal left-to-right reduction
digest = reduce(*, 1:count .|> format_int .|> mk_entry); digest |> display
```
Output  (runtime 82.9 s):
```
8×8 Matrix{UInt8}:
 0x16  0xa7  0xf5  0xca  0x3f  0xb2  0x6d  0x13
 0x26  0x91  0x72  0x0b  0xab  0x39  0xef  0x09
 0x92  0x26  0xcb  0x8e  0x84  0xb4  0xa6  0x94
 0x63  0xf8  0x5e  0x2d  0xa5  0x72  0x89  0x59
 0x05  0x49  0x8e  0xd5  0xea  0xc7  0x26  0x19
 0x5b  0xea  0x67  0x33  0xfa  0xb3  0xe9  0x81
 0x7e  0xae  0x05  0x20  0xe5  0xee  0x65  0x72
 0xec  0x47  0xa6  0x6a  0xac  0xbc  0xda  0x89
```

You might read this as:

* `1:count` - take the range of numbers from `1` to `count` (1-$count)
* `.|> format_int` - for each number convert it into a string
* `.|> mk_entry` - for each string element generate its matrix hash
* `reduce(*, ...)` - reduce all the matrix elements by `*` / matrix multiplication from left to right
* `digest = ...;` - assign the result to the variable `digest`
* `digest |> display` - display `digest` in a readable format

### Parallel reduction

If the reduction is associative, then we should be able to break this calculation up into several chunks, calculate the hash of each chunk separately, then combine the hashes and get the same result as the single-threaded case.

```julia
# Chunk up the range and reduce in multiple threads, then join the results
begin
	pdigest_partial = repeat([zero], Threads.nthreads())
	
	@threads for chunk in chunk_range(1:count, Threads.nthreads())
		rd = reduce(*, chunk .|> format_int .|> mk_entry)
		pdigest_partial[threadid()] = rd
	end
	
	pdigest = reduce(*, pdigest_partial)
	pdigest |> display
end
```
Output  (runtime 36.1 s):
```
8×8 Matrix{UInt8}:
 0x16  0xa7  0xf5  0xca  0x3f  0xb2  0x6d  0x13
 0x26  0x91  0x72  0x0b  0xab  0x39  0xef  0x09
 0x92  0x26  0xcb  0x8e  0x84  0xb4  0xa6  0x94
 0x63  0xf8  0x5e  0x2d  0xa5  0x72  0x89  0x59
 0x05  0x49  0x8e  0xd5  0xea  0xc7  0x26  0x19
 0x5b  0xea  0x67  0x33  0xfa  0xb3  0xe9  0x81
 0x7e  0xae  0x05  0x20  0xe5  0xee  0x65  0x72
 0xec  0x47  0xa6  0x6a  0xac  0xbc  0xda  0x89
```

You can't see from rendering this notebook as HTML, but the second one completes 2-3x faster on my machine. Neat! And yes they are identical:

```julia
digest == pdigest
```
Output:
```
true
```

#### Analyzing rejected candidate matrices
By inspecting the rejections array we can see that we got a fair number of rejected candidate matrices in `mk_entry()`, and even some that were rejected more than once. This isn't exploitable, since the chance of finding a series of non-invertible matrices 64 times in a row is low enough as to be impossible to find. Note that the ratio of any pair of adjacent elements in this array should be approx. $1/256$. This rejection sampling approach may leak some pesky timing information, but that's well beyond the scope of this post.

```julia
mk_entry_rejections
```
Output:
```
[1] 7775
[2] 30
[3] 0
[4] 0
[5] 0
[6] 0
[7] 0
[8] 0
[9] 0
[10] 0
[11] 0
[12] 0
[13] 0
[14] 0
[15] 0
[16] 0
[17] 0
[18] 0
[19] 0
[20] 0
…
[55] 0
[56] 0
[57] 0
[58] 0
[59] 0
[60] 0
[61] 0
[62] 0
[63] 0
[64] 0
```

## What's next?

First, I'd like to validate that the list hashes aren't susceptible to preimage attacks, collisions, or other various vulnerabilities. The statement I'd like to prove cryptographically/probabalistically is something along the lines of 'it's impossible to find any two sequences of byte buffers that have the same list hash'.

There's a couple applications that I think would be a good use-case:

* Integrate list hashes into some ordered kv-store to demonstrate that it's possible to maintain the hash of the whole database without any additional IO and minimal impact on the data structures.
* Replace [merkle-DAG data structure used by IPFS](https://docs.ipfs.io/how-to/work-with-blocks/) to store large files in chunks.
* Use list hashes to develop a system to syncronize two data stores, like rsync. (Say, a bloom filter of the list hashes of all sub-sequences?)
* Go head-to-head with merkle trees as the defacto primitive for crypto data structures. (Ok maybe it's a little soon for this one 😅.)
