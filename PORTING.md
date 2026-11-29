# Porting LiE to Rust

This document explains how the LiE C sources are organised, how the Rust port
(`rust/`, crate `lie`) is structured, the design decisions taken, and the order
in which the port proceeds. The target is a **library** that runs natively and
in the browser via **WebAssembly**. The LiE language (lexer, parser, evaluator)
is explicitly out of scope for now and will be built on top of the library
later.

---

## 1. Anatomy of the C code

The C sources (~15k lines) split into three layers.

| Layer | Files | ~Lines | Role |
|---|---|---|---|
| Interpreter | `lexer.c`, `parser.y`, `parseaux.c`, `node.c`, `sym.c`, `mem.c`, `gettype.c`, `getvalue.c`, `creatop.c`, `init.c`, `onoff.c`, `print.c`, `gapprint.c`, `output.c`, `learn.c`, `getl.c`, `main.c`, `static/*.c` | ~7k | The LiE language: parsing, type resolution, overloading, evaluation, reference counting + garbage collection, printing, help system |
| Arithmetic core | `bigint.c`, `box/matrix.c`, `poly.c`, `box/sorting.c` (+ helpers in `static/static1.c`, `static5.c`) | ~1.5k | Big integers, integer vectors/matrices, Laurent polynomials, orderings |
| Lie theory | `box/*.c` | ~5k | Root systems, Weyl groups, representations, symmetric groups, Coxeter groups, subgroups |

`box/static3.c` is the binding table for 139 mathematical built-ins. It is not
ported as such, but it is the checklist of the functionality the library must
offer.

### 1.1 Data model (`memtype.h`)

| C type | Meaning | Rust |
|---|---|---|
| `intcel` | machine integer (`long`) | `Entry = i64` |
| `bigint` | sign-magnitude, base 2^15 digits | `Integer` (see §3.1) |
| `vector` | array of `long` | `Vec<Entry>` / `&[Entry]` |
| `matrix` | array of rows of `long` | `Matrix` (row-major `Vec<Entry>`) |
| `poly` | rows of exponents + `bigint` coefficient per row, "sorted" flag | `Poly` |
| `simpgrp` | simple group: type letter, rank, cached Cartan / inverse Cartan / positive roots / exponents / root levels / norms | `SimpleGroup` + cached `SimpleData` |
| `group` | list of simple components + toral dimension | `Group` |
| `tekst` | string | `String` (only used by the interpreter) |

The key design point of LiE that the port keeps: **weights, roots and matrices
use machine integers; only coefficients and multiplicities (polynomial
coefficients, dimensions, orders) are arbitrary precision.** This keeps the hot
loops fast.

A representation (or character) is a `Poly` whose exponent vectors are weights
in the basis of fundamental weights and whose coefficients are multiplicities.
`1X[1,0]+1X[0,1]` is the sum of the two fundamental representations of `A2`.

### 1.2 C idioms that are redesigned rather than translated

1. **Global state.**
   - `grp` / `defaultgrp` hold the "current group".
   - `cmpfn` is the global monomial ordering that decides how polynomials are sorted.
   - Most `box/` files keep working state in file-level `static` variables (`the_g`, `lamrho`, `cur_mult`, ...).

   In Rust every function receives the group explicitly. Per-algorithm state
   lives in local context structs, which makes the library re-entrant.
2. **Manual reference counting with in-place mutation.** `isshared`,
   `setshared`, `private_pol` and `freepair` mutate an argument in place when
   nobody else holds it. Rust ownership expresses this directly: functions that
   can reuse a buffer take their argument by value.
3. **Error handling.** `error()` does a `longjmp` back to the interpreter.
   In Rust every fallible function returns `Result<T, LieError>`.
4. **Integer overflow.** C silently wraps `long` arithmetic. The port uses
   **checked arithmetic** throughout (see §3.2).
5. **Caches on group objects.** LiE lazily computes and keeps ("LONGLIFE") the
   Cartan matrix, positive roots, etc. inside each `simpgrp`. The port keeps
   groups as small plain values and memoises the derived data in a
   process-wide cache keyed by `(type, rank)`.
6. **Persistent data file `INFO.a`.** The maximal-subgroup functions read
   restriction matrices from a binary file. LiE scripts generate it
   (`progs/maxsub`) by dumping raw C structs. The port extracts that data once
   with the C oracle and embeds it as Rust source (see Phase 4).
7. **1-based indices.** The LiE language is 1-based; the library is 0-based.
   The future interpreter will translate.

---

## 2. Crate layout

```
rust/
├── Cargo.toml
├── src/
│   ├── lib.rs            re-exports, crate docs
│   ├── error.rs          LieError, Result
│   ├── integer.rs        Integer: small-int fast path + num-bigint (bigint.c)
│   ├── entry.rs          checked i64 helpers (add, mul, inner products)
│   ├── matrix.rs         Matrix and vector operations (box/matrix.c, static1.c)
│   ├── poly.rs           Poly: Laurent polynomials with Integer coefficients (poly.c)
│   ├── ordering.rs       monomial orderings, sorting, unique (sorting.c)
│   ├── group/            LieType, SimpleGroup, Group, parsing "A2B3T1",
│   │                     Cartan, roots, exponents, centre (grpdata.c, diagram.c)
│   ├── weyl/             dominant, reflections, Weyl words, canonical forms,
│   │                     orbits (weyl.c, weylorbit.c, weylloop.c, orbit.c)
│   ├── rep/              dimensions, dominant characters, decomposition,
│   │                     tensor products, alternating sums, plethysm,
│   │                     branching, contragredient (domchar.c, decomp.c,
│   │                     tensor.c, altdom.c, plethysm.c, branch.c, contragr.c)
│   ├── symmetric.rs      partitions, tableaux, Robinson–Schensted,
│   │                     characters of S_n, Littlewood–Richardson (symg.c, lr.c)
│   ├── coxeter.rs        Bruhat order, R- and KL-polynomials (coxeter.c)
│   └── subgroups/        closed subsystems, centralisers, maximal subgroups
│                         (closure.c, centr.c, INFO.a data)
├── tests/                integration and golden tests
└── tools/                oracle scripts (run the C LiE to produce golden data)
```

Once the interpreter starts, this becomes a Cargo workspace: `lie` (the
library), `lie-interp`, and a WASM front-end crate built with `wasm-bindgen`.
The library itself has no wasm-specific code. It only has to stay free of
threads, file I/O and native dependencies, so it compiles unchanged for
`wasm32-unknown-unknown`.

---

## 3. Design decisions

### 3.1 Big integers

Requirements: runs in WASM (so no GMP / `rug`), mature, permissive licence,
fast for the sizes LiE actually meets.

Choice: **`num-bigint`**, wrapped in our own `Integer` type:

```rust
pub enum Integer { Small(i64), Big(BigInt) }   // representation is private
```

- Most LiE coefficients (multiplicities, Kazhdan–Lusztig coefficients) fit
  easily in 64 bits. The `Small` path does checked `i64` arithmetic and never
  allocates. On overflow it promotes to `BigInt`. Results that fit are demoted
  back, so `Small` is the canonical form of any value that fits.
- `num-bigint` is pure Rust and MIT/Apache licensed. It is the de-facto
  standard, builds for `wasm32-unknown-unknown` with no configuration, and has
  Karatsuba/Toom-3 multiplication, which is more than enough for dimensions of
  E8 representations.
- Alternatives considered:
  - `rug` (GMP): fastest, but not WASM-friendly and LGPL.
  - `malachite`: very fast, pure Rust, but LGPL-3 and heavy.
  - `dashu`: good, but far less used.

  Because the rest of the crate only sees `Integer`, the backend can be
  swapped without touching anything else.

Semantics follow LiE:
- `/` truncates towards zero.
- `%` (the `mod` of the language) gives a non-negative result for a positive
  modulus.
- Division by zero is an error, not a panic.

### 3.2 Overflow policy: checked arithmetic

`Entry = i64` (LiE's `long`; note that on wasm32 a C `long` would have been
32 bits). Every arithmetic operation on entries whose operands can grow goes
through helpers in `entry.rs` (`add`, `sub`, `mul`, `inner`, ...). These return
`Err(LieError::Overflow)` instead of wrapping or panicking. Most public
functions therefore return `Result`.

The cost is a branch on the overflow flag, which is negligible next to the
memory traffic of these algorithms.

Indices and sizes use `usize`.

### 3.3 Groups and cached data

```rust
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub struct SimpleGroup { pub lie_type: LieType, pub rank: usize }

#[derive(Clone, PartialEq, Eq, Hash)]
pub struct Group { components: Vec<SimpleGroup>, toral_dim: usize }
```

Derived data (Cartan matrix, inverse Cartan, positive roots, root levels and
norms, exponents) is computed on demand and memoised in a global
`Mutex<HashMap<SimpleGroup, Arc<SimpleData>>>`. This mirrors LiE's LONGLIFE
caches without putting mutable state inside values. It is thread-safe on native
targets and costs nothing in single-threaded WASM.

`"A2B3T1".parse::<Group>()` parses LiE group notation, since it is the natural
way to name groups in the API and in tests.

### 3.4 Polynomials

`Poly` stores `nvars`, a flat `Vec<Entry>` of exponents (one row of length
`nvars` per term) and a `Vec<Integer>` of coefficients.

Invariant: terms are kept **sorted (lexicographically decreasing), unique, and
with non-zero coefficients**. The zero polynomial has no terms. LiE stores it
as `0X[0,...,0]`; the printer will reproduce that.

Algorithms that need a different order (e.g. by height w.r.t. a group, as in
LiE's `cmpfn = height_decr`) sort a copy explicitly with a given `Ordering`.
For bulk construction there is a collector that accumulates terms and
normalises once.

### 3.5 Matrices and vectors

`Matrix { rows, cols, data: Vec<Entry> }`, row-major, with `row(i) -> &[Entry]`.
Vectors are plain `Vec<Entry>` / slices; vector operations are free functions.
LiE matrices are small (rank × rank, or orbit lists), so no external
linear-algebra crate is used.

### 3.6 Errors

```rust
pub enum LieError {
    Overflow,
    DivisionByZero,
    InvalidGroup(String),
    DimensionMismatch { expected: usize, found: usize },
    InvalidArgument(String),
    ...
}
```

Messages follow LiE's where sensible, so the interpreter can reuse them.

---

## 4. Testing strategy

1. **The C LiE is the oracle.** Building the C sources (`make noreadline`)
   produces `Lie.exe`.
2. `rust/tools/gen_golden.sh` reads case files (`rust/tests/golden/*.cases`).
   Each line is a LiE call such as `tensor([1,0],[0,1],A2)`. The script runs
   every case through `Lie.exe` and stores the printed result next to it
   (`*.golden`).

   The golden files are committed, so `cargo test` does not need the C build.
   Regenerate them whenever cases are added.
3. A small test-only reader parses LiE's *printed values* (integers, vectors,
   matrices, polynomials, groups). It is not the language parser. The golden
   test dispatches each case to the corresponding Rust function and compares
   values semantically; polynomial term order is ignored.
4. Unit tests check mathematical invariants:
   - `dim(V⊗W) = dim V · dim W`
   - Σ multiplicity × orbit size of `dom_char` = `dim`
   - `|W|` = product of (exponent + 1)
   - `decomp(dom_char)` recovers the irreducible
5. `cargo build --target wasm32-unknown-unknown` is part of the check, so no
   native-only dependency creeps in.

---

## 5. Phases

Each phase is one or more commits. Every commit builds and passes its tests.

### Phase 0: infrastructure
Crate skeleton, `PORTING.md`, error type, oracle scripts and golden-test
harness.

### Phase 1: arithmetic foundation
- `Integer` (`bigint.c`): `+ - * / %`, comparison, power, gcd, parse and print.
- Checked entry helpers.
- `Matrix` and vector ops (`box/matrix.c`, `static1.c`, `static5.c`): product,
  transpose, block matrix, power, vector-matrix products, gcd of a vector.
- `Poly` (`poly.c`): add, multiply, scalar ops, degree, monomials.
- Orderings and sorting (`sorting.c`): lex/degree/height orders, `sort`,
  `unique`.

### Phase 2: root systems and Weyl groups
- `grpdata.c`: Cartan, `det_Cartan`, inverse Cartan, exponents, positive roots,
  highest root, root norms, adjoint, dimension of the group, centre, `Lie_rank`,
  `n_pos_roots`, root tests.
- `diagram.c`, `Lie_code`.
- `weyl.c`: inner products, norm, reflections, `dominant`, `W_word`, `length`,
  `canonical`, `reduce` (`l_reduce`, `r_reduce`, `lr_reduce`), `W_action`,
  `W_rt_action`, `long_word`, `W_order`.
- `weylorbit.c`, `weylloop.c`, `orbit.c`: `W_orbit`, `W_orbit_size`,
  `W_rt_orbit`, `W_orbit_graph`.

### Phase 3: representations and combinatorics
- `domchar.c`: `dim`, `dom_weights`, `dom_char` (Freudenthal).
- `decomp.c`: `decomp`, `v_decomp`, `filter_dom`.
- `altdom.c`: `alt_dom`, `Demazure`, `alt_W_sum`.
- `tensor.c`: `tensor`, `p_tensor`, `LR_tensor`, tensor coefficients.
- `symg.c`, `lr.c`: partitions, tableaux, permutations, `RS`, `sign_part`,
  `trans_part`, `class_ord`, `MN_char`, `n_tabl`, Littlewood–Richardson.
- `plethysm.c`: `Adams`, `sym_tensor`, `alt_tensor`, `plethysm`, `sym_char`,
  `sym_orbit`.
- `contragr.c`, `branch.c`: `contragr`, `branch`, `res_mat`, `spectrum`,
  `collect`.

### Phase 4: Coxeter groups and subgroups
- `coxeter.c`: Bruhat order (`Bruhat_leq`, `Bruhat_desc`), `R_poly`, `KL_poly`.
- `closure.c`, `centr.c`: `closure`, `cent_roots`, `centr_type`,
  `fundam`.
- Maximal subgroups: extract the restriction matrices of `INFO.a` with the
  oracle and embed them as Rust data, then implement `res_mat`-based access to
  maximal subgroups.

### Phase 5 (later, not in this round): the LiE language
Lexer and parser for LiE syntax, an evaluator with overload resolution modelled
on `static*.c`, value printing identical to `print.c`, and the WASM front-end
(`wasm-bindgen`, REPL in the browser).

---

## 6. Mapping table (C → Rust)

Each Rust function's doc comment names the LiE built-in it implements. This
table is the index; it is completed as phases land.

| LiE built-in | C function | Rust |
|---|---|---|
| `Cartan` | `Cartan` (`grpdata.c`) | `Group::cartan` |
| `i_Cartan` | `Icartan` | `Group::inverse_cartan` |
| `det_Cartan` | `Detcartan` | `Group::det_cartan` |
| `exponents` | `Exponents` | `Group::exponents` |
| `pos_roots` | `Posroots` | `Group::positive_roots` |
| `n_pos_roots` | `Numproots` | `Group::num_positive_roots` |
| `high_root` | `Highroot` | `SimpleGroup::highest_root` |
| `dim` (group) | `Dimgrp` | `Group::dimension` |
| `center` | `Center` | `Group::center` |
| `adjoint` | `Adjoint` | `Group::adjoint` |
| `dim` (rep) | `DimIrr`, `Dim` | `rep::dim`, `rep::dim_poly` |
| `dom_char` | `Domchar_irr` | `rep::dom_char` |
| `tensor` | `Tensor` | `rep::tensor` |
| `decomp` | `Decomp` | `rep::decomp` |
| ... | ... | see module docs |
