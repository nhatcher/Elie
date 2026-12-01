# Using LiE from Rhai

LiE's functions are available in [Rhai](https://rhai.rs), a small scripting
language with a syntax close to Rust and JavaScript. This is the language of
the **LiE Notebooks** web page and of the `elie-rhai` crate. This guide covers
what LiE users need to know. For Rhai itself (loops, closures, strings,
maps), see the [Rhai book](https://rhai.rs/book/).

## Quick start

```rust
dim([1,0,0,0,0,0,0,0], E8)            // 3875
tensor([1,0], [0,1], A2)              // 1X[0,0] +1X[1,1]
let g = F4;
let ch = dom_char([0,0,0,1], g);      // dominant character (Freudenthal)
decomp(ch, g)                         // 1X[0,0,0,1]
```

The value of the last expression is shown; `print(x)` shows intermediate
values. Variables (`let`) and functions (`fn`) stay defined for the rest of
the session.

## Values

| LiE type | In Rhai | Example |
|---|---|---|
| `int`, `bin` | integer; becomes a big `Integer` automatically when it outgrows 64 bits | `W_order(E8) ** 3` |
| `vec` | array of integers | `[1,0,2]` |
| `mat` | array of arrays of integers (all rows the same length) | `[[2,-1],[-1,2]]` |
| `pol` | `Poly` | `3*X([1,0]) + X([0,1])` |
| `grp` | `Group`, written as in LiE | `E8`, `A2B3T1`, `T1` |
| `tex` | string | `"text"` |

- **Groups.** A name such as `E8` or `A1A1T2` that is not a variable is read
  as a group. If you define a variable with such a name, the variable wins.
  `group("A2B3")` builds a group from a string.
- **Polynomials.** `X(v)` is the monomial `1X[v]`; `X(c, v)` is `cX[v]`;
  `X(m)` sums the monomials of the rows of a matrix. `p | v` is the
  coefficient of `X[v]`.
- **Big integers.** Integer arithmetic never wraps. Results that do not fit in
  64 bits are exact `Integer`s, which mix freely with ordinary integers.
  `big("123456789012345678901234567890")` writes a big literal, and
  `to_int(x)` converts back when the value fits.

## Operators

| Operation | LiE | Rhai |
|---|---|---|
| power (integers, matrices, polynomials) | `a^n` | `a ** n` |
| concatenate vectors / stack matrices | `v^w`, `m^n` | `v ^ w`, `m ^ n` |
| disjoint product of polynomials | `p^q` | `p ^ q` |
| vector and matrix arithmetic | `v+w`, `m*v`, `v*m`, `m*n`, `k*v` | the same |
| inner product of vectors | `v*w` | `v * w` |
| append a row to a matrix | `m+v` | `m + v` |
| coefficient / row search | `p|v`, `m|v` | `p | v`, `m | v` (row index, or −1) |
| transpose, reverse | `*m`, `!v` | `transpose(m)`, `reversed(v)` |
| modulo | `a%n` (result in `0..n`) | `a % n`, same meaning |

On arrays, `+`, `-`, `*` and `+=` have LiE's meaning (vector and matrix
arithmetic). They do not concatenate as in plain Rhai; use `^` or
`a.append(b)` for that.

`p * k` with a polynomial `p` and an integer `k` multiplies the
**exponents**, as in LiE. Use `k * p` to multiply the coefficients.

## Functions

Every mathematical LiE built-in exists with its LiE name and overloads:
`Cartan`, `dom_char`, `tensor`, `branch`, `KL_poly`, `plethysm`,
`LR_tensor`, and so on. `help()` lists them and `help("tensor")` shows the
overloads. The web page has a searchable reference.

Renamed, because the LiE name is reserved in Rhai or would clash with Rhai's
array methods:

| LiE | Rhai |
|---|---|
| `null(n)`, `null(r,c)` | `zero(n)`, `zero(r,c)` |
| `sort(v)`, `sort(m)` | `sorted(v)`, `sorted(m)` |
| `!v` | `reversed(v)` |
| `*m` | `transpose(m)` |

**The default group.** `setdefault(E8)` makes `E8` the group used when a
function's group argument is left out: `dim([1,0,0,0,0,0,0,0])`.
`default_group()` returns it.

**Indices start at 0.** Rhai arrays are 0-based (`v[0]` is the first
component), and so are the LiE functions that take an index: `coef(p,i)`,
`expon(p,i)`, `id(n,i)`, `component(g,i)`, `max_sub(g,i)`,
`res_mat(h,k,g)` (k = 0 is the first subgroup of type h), and the result of
`m | v`. **Weyl words are not indices.** They keep LiE's numbering of simple
reflections, 1 to r: `W_action([1,0], [1,2], A2)`.

**Lists of subgroups** are returned as text, as in LiE: `max_sub(E8)` gives
`"G2F4,C2,A1A2,..."`. Use `max_sub(E8, i)` to get the i-th subgroup as a
group.

## Matrices of representations

LiE works with weights and characters; Elie can also build the actual
matrices of an irreducible representation (this is not in LiE).

```rust
let V = rep_matrices([1,1], A2);      // the adjoint representation of sl(3)
dim(V)                                 // 8
V.e(1) * V.f(1) - V.f(1) * V.e(1) == V.h(1)    // true: [e1, f1] = h1
root_matrix(V, [1,1])                  // e for the root α1+α2
weights(V)                             // the weight of each basis vector
basis(V)                               // how each basis vector is obtained
checks(V)                              // the relations that were verified
```

| Function | Result |
|---|---|
| `rep_matrices(λ, g)` | the irreducible representation with highest weight `λ` (a `Rep`); dimension up to 50 000 |
| `e(V,i)`, `f(V,i)`, `h(V,i)` | the Chevalley generators as integer matrices; `i` = 1…rank, numbered like the nodes of the Dynkin diagram |
| `root_matrix(V, α)` | the root vector of a root `α` (root coordinates); negative roots give `f`'s |
| `entries(V, "e1")`, `entries(V, α)` | the same as rows `[row, column, value]` of non-zero entries (0-based); for large representations, whose matrices are not returned whole beyond dimension 2000 |
| `weights(V)`, `basis(V)`, `checks(V)`, `dim(V)`, `highest_weight(V)` | information about the basis and the construction |
| `show_matrices(V)` | all generators printed as LiE matrices |

- **Basis.** Basis vectors are weight vectors, ordered by depth below the
  highest weight. They span Kostant's integral form, so **every matrix has
  integer entries**. Each one is, when possible, a divided power
  `f_i^(k) = f_i^k/k!` applied to an earlier one (`basis(V)` shows which).
- **Matrices act on column vectors.** Column `c` of `e(V,i)` is `e_i v_c`.
- **Root vectors** form a Chevalley basis: `[e_α, f_α] = h_α` and
  `[x_α, x_β] = ±(p+1) x_{α+β}`. Signs follow fixed choices, described in
  `PORTING.md` §9.
- **Checks.** Every construction verifies the defining relations,
  the Serre relations, the traces, the dimension and the Casimir
  eigenvalue; `checks(V)` lists them.

In the web page a representation is shown as a card. You can pick a
generator with its chip or by clicking a node of the Dynkin diagram, and
switch between the Matrix, Action, Pattern and Basis views. All the matrices
can be exported as JSON, Python/NumPy, Mathematica or LiE text.

## Clebsch–Gordan coefficients

`tensor(λ, μ, g)` gives the irreducible summands of a tensor product.
These functions give the summands themselves:

| Function | Result |
|---|---|
| `clebsch_gordan(V, W, ν)` | the embedding of `V(ν)` into `V⊗W` (`V`, `W` from `rep_matrices`): a `dim V·dim W × dim V(ν)` integer matrix whose column `k` is basis vector `k` of `rep_matrices(ν, g)`, in the basis `v_a ⊗ w_b` (row `a·dim W + b`) |
| `clebsch_gordan(V, W, ν, k)` | the same for the `k`-th copy when `V(ν)` occurs more than once |
| `highest_weight_vectors(V, W, ν)` | one highest weight vector of weight `ν` per copy, as rows |
| `cg_su2(2j₁, 2m₁, 2j₂, 2m₂, 2J, 2M)` | `⟨j₁m₁ j₂m₂ | JM⟩` for SU(2) with the Condon–Shortley conventions, as text such as `-√(1/3)`; arguments are **twice** the spins |
| `cg_su2_value(…)` | the same as `[sign, p, q]`, meaning sign·√(p/q) |
| `cg_su2_table(2j₁, 2j₂)` | every `|J M⟩` written in terms of `|j₁ m₁⟩|j₂ m₂⟩` |
| `kron(a, b)`, `kernel(m)` | Kronecker product; exact null space `{x : m x = 0}` as rows |

```rust
cg_su2(1,1, 2,0, 3,1)              // ⟨½ ½; 1 0 | 3/2 ½⟩ = √(2/3)
let V = rep_matrices([1,0], A2);   // 3 of SU(3)
let W = rep_matrices([0,1], A2);   // 3̄
let P = clebsch_gordan(V, W, [1,1]);   // the octet in 3 ⊗ 3̄
let E = kron(e(V,1), id(3)) + kron(id(3), e(W,1));
E * P == P * e(rep_matrices([1,1], A2), 1)    // true
```

- **Normalisation.** `clebsch_gordan` works in the integral bases of
  `rep_matrices`, so its entries are integers, not the coefficients of
  physics tables; those need orthonormal bases and square roots. The SU(2)
  functions use orthonormal bases and give the standard values. They are
  checked against Racah's formula. For other groups, conventions for
  orthonormal coefficients vary and are not provided.
- **Several copies.** When `V(ν)` occurs more than once, the copies are not
  canonical: they come from a basis of highest weight vectors in echelon
  form, in the order of the basis `v_a ⊗ w_b`.
- Every embedding is checked to commute with all generators.

## Plots

A script can draw a picture: build a `Plot` and make it the last value.

```rust
let p = plot("Two points and an arrow");
p.points([[0,0], [2,1]], #{ color: 1, labels: ["a", "b"] });
p.arrow(0, 0, 2, 1, #{ color: 2, width: 2 });
p
```

| Method | Draws |
|---|---|
| `plot()`, `plot(title)` | a new, empty plot |
| `p.points(list)`, `p.point(x, y)` | points from `[x, y]` pairs; options `labels: [..]` / `label` (drawn) and `hovers: [..]` / `hover` (tooltips) |
| `p.segments(list)`, `p.segment(x1, y1, x2, y2)` | segments from `[x1, y1, x2, y2]`; thousands are fine |
| `p.arrows(list)`, `p.arrow(x1, y1, x2, y2)` | arrows |
| `p.circle(x, y, r)` | a circle (radius in plot units); `fill: true` fills it |
| `p.text(x, y, text)` | text centred at a point |
| `p.title(text)`, `p.axes(true)` | title; axes through the origin |

- **Options** are an optional last argument, a map:
  - `color`: a slot `1`…`8` of the page's palette, or any CSS colour;
  - `size`: point radius or text size, in pixels;
  - `width`: line width;
  - `dashed`, `opacity`, `fill`;
  - `name`: an entry in the legend.
- **Coordinates** are mathematical: y points up, and both axes use the same
  unit, so angles and lengths are true. Integers and decimals both work;
  `sqrt`, `sin`, `cos` and `to_float()` help with geometry.
- **In the page:** hovering a point shows its label and coordinates; `+`, `−`
  and Ctrl + wheel zoom; dragging pans; a double-click resets; the picture
  can be downloaded as SVG.
- A plot has at most 200 000 elements.

## From LiE programs to Rhai

| LiE | Rhai |
|---|---|
| `x = 3` | `let x = 3;` (then `x = 4;`) |
| `loc x = 3` | `let x = 3;` inside a function or block |
| `f(int n) = n*n` | `fn f(n) { n * n }` |
| `if c then a else b fi` | `if c { a } else { b }` |
| `for i = 1 to n do ... od` | `for i in 1..=n { ... }` |
| `for i = n downto 1 do ... od` | `for i in (1..=n).rev() { ... }` (or a `while` loop) |
| `for v row m do ... od` | `for v in m { ... }` |
| `for x in v do ... od` | `for x in v { ... }` |
| `while c do ... od` | `while c { ... }` |
| `v[1]` | `v[0]` |
| `m[i,j]` | `m[i-1][j-1]` |
| `size(v)`, `n_rows(m)`, `n_cols(m)` | `v.len()` or `size(v)`, `n_rows(m)`, `n_cols(m)` |
| `print(x)` | `print(x)` |

Rhai functions cannot see variables defined outside them. Pass what they need
as arguments. Group literals and all LiE functions are available inside
functions.

## Deviations from LiE's results

The functions give the same results as the C LiE: the test suite compares
594 calls with the C program. Exceptions, where LiE has a bug (details in
`PORTING.md`, §7):

- multiplicities for very large weights (LiE truncates an intermediate
  product to 16 bits);
- `v_decomp(v, g)` with a vector argument (it crashes LiE);
- `res_mat(B3, A6)` (a typo in LiE's database);
- polynomials are always normalised, so `p / n` drops terms whose
  coefficient becomes 0 (LiE keeps them).
