# costas

Code accompanying the paper *Note on the Equivalence of Costas Polynomials and
Orthomorphisms* by A. Muratović-Ribić and A. Balašev-Samarski
([arXiv:2606.07097](https://arxiv.org/abs/2606.07097)).

By the main theorem of the paper, Costas polynomials over $\mathbb{F}_q$ correspond to the
family $Ort$ of orthomorphisms $g$ with $g(0)=0$ whose powers $g^k$, $1\le k\le q-2$, are
all orthomorphisms. This program enumerates $Ort$ for every finite field $\mathbb{F}_q$,
$q=p^n\le 64$, by a backtracking search over $(q-1)$-cycles, using bit masks for the
injectivity checks. For all $q<30$ and, with `--linear`, for $q=32$, the counts agree with 
the number of maps of the form $L(\beta L^{-1}(x))$ with $\beta$ primitive, which confirms 
that every Costas polynomial over these fields is of the form $L(x^s)$.

## Build and run

The program is a single C++ file with no dependencies.

```sh
./compile.sh          # clang++ with -O3 and native optimizations, produces costas.out
./costas.out
```

With GCC:

```sh
g++ -O3 -march=native -o costas.out costas.cpp
```

Expected output (number of elements of $Ort$):

```
p=3, n=1: Total count: 1
p=2, n=2: Total count: 2
p=5, n=1: Total count: 2
p=7, n=1: Total count: 2
p=2, n=3: Total count: 48
p=3, n=2: Total count: 12
p=11, n=1: Total count: 4
p=13, n=1: Total count: 4
p=2, n=4: Total count: 2688
p=17, n=1: Total count: 8
p=19, n=1: Total count: 6
p=23, n=1: Total count: 10
p=5, n=2: Total count: 80
p=3, n=3: Total count: 1728
p=29, n=1: Total count: 12
```

Fields up to $q=19$ take a few seconds on a single core, $q=23$ about 5 minutes,
and $q=29$ about five days, so the full run takes several days; use `--q=num`
to run a single field and `--partial` to split the search for $q=29$.

With `--linear`, the field with 32 elements takes about 45 minutes on a single core:

```sh
./costas.out --q=32 --linear     # Total count: 1935360
```

The fields are listed as pairs `{p, n}` in `main()` in `costas.cpp`; `--q=32` runs only
the field with 32 elements. Every line reports the count, the number of visited nodes of
the search tree and the running time.

Options:

- `--no-reduction` turns off the $\varphi(q-1)$ reduction. By default, the cycles $g^j$,
  $\gcd(j,q-1)=1$, are counted once and the result is multiplied by $\varphi(q-1)$; with
  this option every cycle is enumerated.
- `--print-permutations` prints every representative found, or every cycle when used
  together with `--no-reduction`.
- `--q=num` runs only the field with `num` elements ($q=p^n\le 64$).
- `--linear` counts one representative of each class under conjugation by $\mathbb{F}_p$-linear
  bijections and multiplies the result by $|GL(n,p)|/(q-1)$; it replaces the
  $\varphi(q-1)$ reduction (see Section 3.1 of the paper).
- `--partial c0 c1 ... ct` searches only the subtree of cycles that start with the prefix
  $(c_0,c_1,\ldots,c_t)$. It requires `--q=num`. Field elements are written as integers
  $1,\ldots,q-1$ (the base-$p$ digits of an integer are the coordinates of the element),
  the prefix must start with $c_0=1$, its values must be distinct, and it may have at most
  $q-2$ elements. A prefix that is not injective or that violates the active reduction has
  an empty subtree and reports 0.

## Splitting the search

Subtrees with different prefixes are disjoint, so the search can be split into independent
jobs, for example over all pairs $(c_1,c_2)$, $2\le c_1,c_2\le q-1$, $c_1\ne c_2$. Each job
reports the count of its subtree multiplied by the same factor as the full search
($\varphi(q-1)$, $|GL(n,p)|/(q-1)$, or 1 with `--no-reduction`), so the sum over all jobs is
the total count. For example:

```sh
q=11
for a in $(seq 2 $((q-1))); do for b in $(seq 2 $((q-1))); do
  [ $a = $b ] || ./costas.out --q=$q --partial 1 $a $b
done; done | grep -o 'Total count: [0-9]*' | awk '{ s += $3 } END { print s }'   # prints 4
```

The jobs can run in parallel.

With `--linear` the prefix is heavily restricted (for $q=32$, $c_1=2$ and
$c_2\in\{3,4\}$), so the split over $(c_1,c_2)$ gives only two jobs; use longer
prefixes such as `1 2 a b c` to obtain enough jobs.
