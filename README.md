# costas

Code accompanying the paper *Note on the Equivalence of Costas Polynomials and
Orthomorphisms* by A. Muratović-Ribić and A. Balašev-Samarski
([arXiv:2606.07097](https://arxiv.org/abs/2606.07097)).

By the main theorem of the paper, Costas polynomials over $\mathbb{F}_q$ correspond to the
family $Ort$ of orthomorphisms $g$ with $g(0)=0$ whose powers $g^k$, $1\le k\le q-2$, are
all orthomorphisms. This program enumerates $Ort$ for every finite field $\mathbb{F}_q$,
$q=p^n\le 64$, by a backtracking search over $(q-1)$-cycles, using bit masks for the
injectivity checks. For all $q<30$ the counts agree with the number of maps of the form
$L(\beta L^{-1}(x))$ with $\beta$ primitive, which confirms that every Costas polynomial 
over these fields is of the form $L(x^s)$.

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

The fields are listed as pairs `{p, n}` in `main()` in `costas.cpp`; `--q=32` runs only
the field with 32 elements. Every line reports the count, the number of visited nodes of
the search tree and the running time.

Options:

- `--no-reduction` turns off the $\varphi(q-1)$ reduction (cycles $g^j$, $\gcd(j,q-1)=1$,
  are counted once and the result is multiplied by $\varphi(q-1)$). 
- `--print-permutations` prints every representative (or cycle if `--no-reduction` is turned off)
- `--q=num` runs only the field with `num` elements.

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

Fields up to $q=19$ take a few seconds on a single core; $q=23$ takes about 10 minutes and
$q\ge 25$ takes hours.