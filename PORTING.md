# Porting LiE to Rust (Elie)

This document explains how the LiE C sources were organised, how the Rust port
is structured, the design decisions taken, and the order in which the port
proceeded.

The C sources are no longer in the tree: the repository now contains only the
Rust port. They are kept in the git history, at the tag **`c-original`**. File
names such as `box/tensor.c` below refer to that tag. To build the C LiE (the
oracle of the golden tests):

```sh
git worktree add ../lie-c c-original && (cd ../lie-c && make noreadline)
```

The port has two parts:
- the **library** (crate `elie`), which runs natively and in the browser via
  **WebAssembly**;
- a **front end** that lets people use it. For now that is the
  [Rhai](https://rhai.rs) scripting language and the browser page **LiE
  Notebooks** (§8). Rhai replaces LiE's own language for the time being.

The built-ins sit in a language-neutral layer, so that LiE's own language can
be added later as a second front end (§8.3). User documentation of the Rhai
flavour is in `LANGUAGE.md`.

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

## 2. Workspace layout

```
./                        Cargo workspace (repository root)
├── elie/                  the library (no front-end code, no wasm-specific code)
│   └── src/
│       ├── integer.rs    Integer: small-int fast path + num-bigint (bigint.c)
│       ├── entry.rs      checked i64 helpers and vector operations
│       ├── matrix.rs     Matrix (box/matrix.c, static1.c)
│       ├── poly.rs       Poly, PolyAccumulator (poly.c)
│       ├── ordering.rs   monomial orderings, sort, unique (sorting.c)
│       ├── group/        LieType, SimpleGroup, Group, Cartan, roots, centre,
│       │                 Dynkin classification and diagrams (grpdata.c, diagram.c)
│       ├── weyl/         reflections, Weyl words, orbits, WeylLoop
│       │                 (weyl.c, coxeter.c, orbit.c, weylloop.c)
│       ├── rep/          characters, decomposition, tensor products, plethysm,
│       │                 branching (domchar.c, decomp.c, altdom.c, tensor.c, ...)
│       ├── symmetric.rs  partitions, tableaux, S_n characters, LR (symg.c, lr.c)
│       ├── coxeter.rs    Bruhat order, R- and KL-polynomials (coxeter.c)
│       └── subgroups/    root subsystems, centralisers, maximal subgroups
│                         (closure.c, centr.c, INFO.a data)
├── elie-builtins/         language-neutral layer: Value, Registry of all LiE
│                         built-ins with overloads, Session (default group),
│                         LiE-exact printing, literal reader (§8.1)
├── elie-rhai/             LiE for Rhai: LieEngine (§8.2)
├── elie-wasm/             wasm-bindgen API for the browser
├── web/                  the LiE Notebooks page (page.html, worker.js)
├── tests/                golden test data from the C LiE (§4)
├── LANGUAGE.md           user guide for the Rhai flavour
└── tools/                check.sh, gen_golden.sh, gen_maxsub.py,
                          build_web.sh, serve_web.sh
```

The library has no wasm-specific code. It only has to stay free of threads,
file I/O and native dependencies, so it compiles unchanged for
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
LiE's `cmpfn = height_decr`) sort a copy explicitly with a given `Order`
(`Group::height_order()`). For bulk construction, `PolyAccumulator` collects
terms in a hash map and normalises once.

`Display` prints LiE notation (`1X[1,0] +2X[0,1]`) in lexicographically
decreasing order. LiE's default display order is `lex_incr`; reproducing the
exact layout of LiE's output (column alignment, line wrapping) is a job for the
future interpreter's printer.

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
2. **Golden tests.** `tools/gen_golden.sh` reads the case files
   `tests/*.cases` and writes `*.golden`. It needs the C build: set
   `LIE_DIR` to the directory containing `Lie.exe` (see the top of this
   document).
   - Each line is a Rust-side call such as `tensor([1,0],[0,1],A2)`. When the
     LiE expression differs (operators, other names), write
     `rust_call ;; lie_expression`, e.g. `mmul(a,b) ;; a*b`.
   - Every case runs in a **fresh** `Lie.exe` process, because some C
     built-ins corrupt memory on bad input and would poison later cases.
   - The golden files are committed, so `cargo test` does not need the C
     build. Regenerate them after adding cases.
3. **Value reader.** `elie_builtins::literal` parses LiE's *printed values*:
   integers, vectors, matrices, polynomials, groups. It is not the language
   parser. The golden cases run twice:
   - `elie-builtins/tests/golden.rs` calls the registry and compares values
     semantically: polynomial term order is ignored, matrix row order is
     compared exactly, and when LiE printed an error the call must fail. It
     also compares the **printed text** with LiE's output, character for
     character (560 of the 594 cases; the rest are errors or equivalent
     forms);
   - `elie-rhai/tests/golden.rs` renders every case as Rhai source and
     evaluates it with `LieEngine`.
4. **Unit tests** check mathematical invariants:
   - `dim(V⊗W) = dim V · dim W`;
   - Σ multiplicity × orbit size of `dom_char` = `dim`;
   - `decomp(dom_char(λ)) = X[λ]`;
   - inverse Cartan × Cartan = det · I;
   - root counts and Weyl group orders;
   - character orthogonality for `S_n`;
   - Robinson–Schensted round trips;
   - `WeylLoop` enumerates exactly the stored orbit, for every simple type up
     to E8.
5. **`tools/check.sh`** runs the unit and golden tests, `clippy -D
   warnings`, and `cargo build --target wasm32-unknown-unknown`, so no
   native-only dependency creeps in.

6. **Browser test.** `web/tests/e2e.mjs` drives the built page in
   headless Chrome (Puppeteer). It runs 37 checks: evaluation, In/Out labels, Clebsch–Gordan, persistent
   variables, the default group, errors, drawn Dynkin diagrams, history,
   examples (opening a card, editing, running), plots (drawing, labels,
   legend, hover, E8 in its Coxeter plane, the Eightfold Way), function search, LiE text, the Help links, the representation
   card (generators, Dynkin node clicks, views, JSON export, relations in a
   script), hiding the reference panel, the GitHub link, Stop and restart, and
   no horizontal scrolling on phones.

Current state: the library unit tests, 594 golden cases (through the registry
and through Rhai), the front-end tests and the browser checks all pass. They
cover every mathematical built-in of LiE.

Other tools:
- `tools/gen_maxsub.py LIE_DIR` regenerates `elie/src/subgroups/maxsub_data.rs`
  from LiE's `INFO.a` in a C build (see §7).
- `cargo run --release --example bench` times a few heavy computations. The
  Rust code is as fast as or faster than the C LiE: Freudenthal for F4
  `[6,6,6,6]` takes 0.26 s against 0.74 s; an E8 tensor product takes 0.15 s
  in both.

---

## 5. Phases and status

Each phase is one commit; every commit builds and passes its tests.

| Phase | Content | Status |
|---|---|---|
| 0 | Plan, crate skeleton, oracle script | done |
| 1 | `Integer`, checked entries, `Matrix`, `Poly`, orderings | done |
| 2 | Groups and root data, Weyl group, orbits, `WeylLoop` | done |
| 3 | Characters, decomposition, tensor products, plethysm, branching, symmetric groups | done |
| 4 | Bruhat order, R/KL polynomials, root subsystems, centralisers, maximal subgroups | done |
| 5 | Front ends: workspace, `elie-builtins`, `elie-rhai`, `elie-wasm`, LiE Notebooks page, documentation | done |
| 6 | Matrices of representations (not in LiE, §9): exact linear algebra, Chevalley bases, highest-weight modules, `rep` values, the representation card | done |
| later | LiE's own language as a second front end (§8.3) | planned |

---

## 6. Mapping table (LiE built-in → Rust)

This table maps LiE built-ins to library functions. The registry in
`elie-builtins` (and so Rhai) exposes them under their LiE names; the Rhai
names that differ are listed in §8.2.

Conventions: `g: &Group`; vectors are `&[Entry]`; Weyl words use letters
`1..=s`. Wherever LiE accepts a vector `v` in place of a polynomial, pass
`Poly::x(v)`.

### Arithmetic (`bigint.c`, `poly.c`, `box/matrix.c`, `static/*.c`)

| LiE | Rust |
|---|---|
| `+ - * / % ^ abs` on integers | `Integer` operators, `div_trunc`, `modulo`, `pow`, `abs` |
| `factor` | `Integer::factor` |
| vector `+ - * / %`, `v*w` | `entry::{add_vec, sub_vec, scale_vec, div_vec, mod_vec, inner}` |
| `gcd(v)` | `entry::gcd_vec` |
| `sort(v)` | `ordering::sort_vec` |
| `sort(m)`, `unique(m)` | `ordering::{sort_rows, unique_rows}` with `Order::LexIncr` (LiE's default) |
| matrix `+ - * / % ^`, `*m` (transpose) | `Matrix::{add, sub, mul, div_entry, mod_entry, pow, transpose}` |
| `m*v`, `v*m` | `Matrix::{mul_vec, vec_mul}` |
| `a^b` (stack), `block_mat`, `diag`, `id`, `null`, `all_one`, `mat_vec` | `Matrix::{append_rows, block_diag, diag, identity, zero, all_one, from_vec_rows}` |
| `X v`, `polynom`, `support`, `p|v`, `length`, `degree`, `n_vars` | `Poly::{x, from_matrix, support, coef_of, len, degree, nvars}` |
| polynomial `+ - *`, `^n`, `c*p`, `p/n`, `p%n` | `Poly::{add, sub, mul, pow, scale, div_integer, mod_integer}` |
| `p*k`, `p/v`, `p%v`, `p*m`, `p^q` | `Poly::{scale_exponents, div_exponents, mod_exponents, mul_matrix, disjoint_mul}` |

### Groups (`grpdata.c`, `diagram.c`, `box/static3.c`)

| LiE | Rust |
|---|---|
| group literals, `Lie_group` | `"A2B3T1".parse::<Group>()`, `Group::from_code` |
| `g*h`, `g[i]`, `n_comp`, `Lie_rank`, `Lie_code` | `Group::{product, select, num_components, rank, lie_code}` |
| `Cartan`, `i_Cartan`, `det_Cartan`, `exponents` | `Group::{cartan, inverse_cartan, det_cartan, exponents}` |
| `pos_roots`, `n_pos_roots`, `high_root` | `Group::{positive_roots, num_positive_roots, highest_root}` |
| `dim(g)`, `adjoint`, `center`, `diagram` | `Group::{dimension, adjoint, center, diagram}` |
| `inprod`, `norm`, `Cartan(v,w)`, `reflection` | `Group::{inner_product, cartan_product, reflection}`; `norm(v)` = `inner_product(v,v)` |

### Weyl groups (`weyl.c`, `coxeter.c`, `orbit.c`, `weylloop.c`)

| LiE | Rust |
|---|---|
| `W_order(g)`, `W_order(I)` | `Group::{weyl_order, sub_weyl_order}` |
| `dominant` (vec/mat/poly) | `Group::{dominant, dominant_matrix, dominant_poly}` |
| `W_action` (vec/mat/poly/word) | `Group::{w_action, w_action_matrix, w_action_poly, weyl_matrix}` |
| `W_rt_action` (vec/mat/word) | `Group::{w_rt_action, w_rt_action_matrix, weyl_root_matrix}` |
| `W_word(v)`, `W_word(m)`, `length`, `long_word` | `Group::{weyl_word, weyl_word_of_matrix, length, long_word}` |
| `canonical`, `reduce`, `l_reduce`, `r_reduce`, `lr_reduce` | `Group::{canonical, canonical_matrix, reduce, l_reduce, r_reduce, lr_reduce}` |
| `filter_dom` | `Group::{filter_dominant_matrix, filter_dominant_poly}` |
| `W_orbit`, `W_orbit_graph`, `W_orbit_size`, `W_rt_orbit` | `Group::{weyl_orbit, weyl_orbit_poly, weyl_orbit_graph, orbit_size, weyl_root_orbit}` |
| `orbit` | `weyl::orbit` |
| (internal) `Weylloop` | `weyl::WeylLoop` |
| `Bruhat_leq`, `Bruhat_desc` | `coxeter::{bruhat_leq, bruhat_desc, bruhat_desc_rel}` |
| `R_poly`, `KL_poly` | `coxeter::{r_poly, kl_poly}` |

### Representations (`domchar.c`, `decomp.c`, `altdom.c`, `tensor.c`, `plethysm.c`, `contragr.c`, `branch.c`)

| LiE | Rust (`rep::`) |
|---|---|
| `dim(v)`, `dim(p)` | `dim`, `dim_poly` |
| `dom_weights` | `dom_weights` |
| `dom_char(v)`, `dom_char(p)`, `dom_char(v,mu)`, `dom_char(p,mu)` | `dom_char`, `dom_char_poly`, `dom_char_mult`, `dom_char_poly_mult` |
| `decomp`, `v_decomp` | `decomp`, `v_decomp` |
| `alt_dom(p)`, `alt_dom(p,w)`, `alt_W_sum`, `Demazure` | `alt_dom`, `alt_dom_word`, `alt_w_sum`, `demazure` |
| `tensor(p,q)`, `tensor(p,q,nu)`, `p_tensor` | `tensor`, `tensor_coef`, `p_tensor` |
| `contragr` | `contragr`, `contragr_poly` |
| `Adams`, `sym_tensor`, `alt_tensor`, `plethysm` | `adams`, `sym_alt_tensor`, `plethysm` |
| `branch`, `collect`, `spectrum` | `branch`, `branch_poly`, `collect`, `spectrum` |

### Symmetric groups (`symg.c`, `lr.c`; module `symmetric::`)

| LiE | Rust |
|---|---|
| `partitions`, `next_part`, `trans_part`, `sign_part`, `class_ord` | `partitions`, `next_part`, `transpose_partition`, `sign_part`, `class_order` |
| `tableaux`, `next_tabl`, `n_tabl`, `shape`, `print_tab` | `tableaux`, `next_tableau`, `n_tableaux`, `shape`, `print_tableau` |
| `next_perm`, `sym_orbit`, `RS(w)`, `RS(P,Q)` | `next_perm`, `permutations`, `rs_tableaux`, `rs_permutation` |
| `sym_char(λ)`, `sym_char(λ,μ)` | `mn_char`, `mn_char_value` |
| `LR_tensor` | `lr_tensor`, `lr_tensor_poly` |
| `from_part`, `to_part` (vec/mat/poly) | `from_part`, `to_part` and their `_matrix`/`_poly` variants |

### Subgroups (`closure.c`, `centr.c`, `static2.c`; module `subgroups::`)

| LiE | Rust |
|---|---|
| `fundam`, `closure`, `Cartan_type` | `fundamental_roots`, `closure`, `cartan_type` |
| `res_mat(roots)` | `res_mat` |
| `cent_roots`, `centr_type` | `cent_roots`, `centr_type` (toral elements as matrix rows) |
| `max_sub(g)` | `max_subgroups` |
| `res_mat(h,g)`, `res_mat(h,k,g)` | `max_sub_res_mat(g, h, k)` |

---

## 7. Deviations from the C LiE (bugs found while porting)

The golden tests revealed several defects in the C code. The Rust port
behaves correctly in each case; the test cases avoid the broken inputs and
document them.

1. **Freudenthal multiplicities are wrong for large weights.** In
   `simp_domchar`, `mul1` casts its multiplier to a 16-bit `digit`. For
   example, `dom_char([70000],[0],A1)` returns 0 instead of 1. Rust uses
   exact arithmetic (`cargo run --example bigweights`).
2. **`Cartan(v,w,g)` crashes** (segmentation fault) when `w` is a non-root
   higher than the highest root: `find_root` indexes past its level table.
3. **`v_decomp(vector,g)` always fails and corrupts memory:** the vector is
   freed by `Pol_from_vec` before its size is checked. The polynomial form
   works.
4. **`spectrum` on groups with a torus** uses a stale pointer (`h`, the
   last component's toral element) for the toral part. Rust uses the toral
   coordinates of the element. Found by reading the code, not exercised by
   the golden tests.
5. **`collect` with a subgroup of smaller rank** multiplies only an r×r block
   of the inverse restriction matrix. Rust uses the full matrix. Also found
   by reading the code.
6. **Maximal subgroup database (`INFO.a`):**
   - `A6 > B3` is stored under the key `B6.1`, so `res_mat(B3,A6)` fails in
     C. Rust fixes it.
   - A stray `A3A3.1` matrix is stored for `A6`; it is unreachable and was
     dropped.
   - `C2`'s `A1A1.1` is stored twice; the first copy is kept, as LiE does.
   - `A7 > A3A3` and `C3 > A1A1` are listed but have no matrix; both
     versions return an error.

Intentional differences:
- Overflow of machine integers is an error in Rust; C silently wraps.
- Weyl orbit traversal (`WeylLoop`) refuses weights with entries above
  2^40, which guarantees its internal coordinate changes cannot overflow.
- Polynomials are always normalised: LiE's `p/n` keeps terms whose
  coefficient became 0, the port drops them.

---

## 8. Front ends

### 8.1 `elie-builtins`: the language-neutral layer

Everything a front end needs to know about LiE's built-ins lives here, so
that no front end re-implements it:

- **`Value` / `Type`**: LiE's values (`int`, `vec`, `mat`, `pol`, `grp`,
  `tex`, `void`).
- **`Registry`**: every mathematical built-in with LiE's name, all its
  overloads (operators under their symbols `+ - * / % ^ | == < ...`), a
  one-line description and a category. `Registry::call(session, name, args)`
  resolves the overload by argument types, also accepting `[]` as an empty
  matrix. It fills an omitted group argument from the session's default
  group, and reports errors with LiE's messages.
- **`print`**: values printed exactly as the C LiE prints them.
- **`literal`**: a reader for values in LiE notation.

Conventions of the registry, which a front end may translate:
- indices are 0-based (`coef`, `expon`, `id(n,i)`, `component`,
  `max_sub(g,i)`, `res_mat(h,k,g)`, `m|v`); Weyl words keep letters 1..r;
- LiE's unary `*m` and `!v` are `transpose` and `reverse`.

### 8.2 `elie-rhai`: LiE for Rhai

`LieEngine` wraps a Rhai engine with the registry, as Rhai built-in functions:
- custom types `Integer`, `Poly` and `Group`; vectors and matrices are plain
  Rhai arrays, converted at the boundary;
- LiE's operators on arrays and polynomials, `**` for powers, `^` for
  concatenation, `|` for coefficients;
- group literals through Rhai's variable resolver;
- `INT` arithmetic that promotes to big integers instead of overflowing;
- a persistent session (variables, functions, default group) for REPL use.

Implementation notes:
- Rhai's *fast operators* are switched off: they evaluate built-in operators
  such as array `+` (concatenation) before looking at registered overloads.
- Rhai's optimizer is switched off: it folds constant expressions with
  Rhai's built-in semantics.
- Functions registered on the engine take precedence over Rhai's packages;
  exact-typed overloads take precedence over `Dynamic` ones. Named LiE
  built-ins are registered with `Dynamic` parameters (overloads are resolved
  by the registry). Operators are registered with exact types where they
  must override Rhai.
- Renamed: `null` → `zero` and `default` → `default_group` (reserved words in
  Rhai); `sort` → `sorted` and `reverse` → `reversed` (Rhai has in-place
  array methods with those names).

### 8.3 Adding LiE's own language later

A LiE-syntax front end (`lie-lang`) would add:
- a lexer and parser for `parser.y`'s grammar (hand-written recursive descent;
  see the discussion in the project history);
- an evaluator with LiE's statements (`if/fi`, `for/od`, `while/od`, `loc`,
  function definitions with typed parameters).

It would reuse `elie-builtins` unchanged for:
- function calls and operators (`Registry::call`);
- the default group (`Session`);
- printing (`print`), which already matches the C LiE exactly.

It would translate the registry's conventions back to LiE's: 1-based indices,
`*m`, `!v`, `^` for powers. The golden tests already state the expected
behaviour of every built-in in LiE syntax (the `;;` part of each case), so
they can be run directly through such an interpreter.

### 8.4 LiE Notebooks (the browser page)

- `elie-wasm` exposes a `Session` with `eval(source) -> JSON`, where
  structured values let the page render matrices, polynomials and groups.
  Text that is exactly `diagram(g)` of some group is returned as a
  `diagram` value with the group's components, so the page draws it.
  It also exposes the function documentation and the examples.
- Plots (`elie-rhai/src/plot.rs`) are a Rhai type built by scripts:
  points, segments, arrows, circles and text, in mathematical coordinates.
  They are not LiE values: floats exist only in Rhai. `elie-wasm` sends
  them as JSON with flat coordinate arrays, and the page draws them as SVG.
  All the points, or all the segments, of one call become a single path,
  so E8's thousands of edges stay fast. The page adds hover, zoom, pan, a
  legend and SVG download. Colours come from the validated categorical
  palette of the data-visualisation guidelines, with separate steps for
  light and dark themes.
- `web/worker.js` runs the engine in a Web Worker. The page stays responsive,
  and *Stop* terminates the worker and starts a fresh session.
- `web/page.html` is the page: a REPL console (compact transcript with the
  prompt docked at the bottom), the reference rail (searchable functions,
  examples, Help with shortcuts, links and the LiE-to-Rhai table), SVG
  Dynkin diagrams, input history, and light and dark themes.

Build and run locally:

```sh
tools/build_web.sh        # wasm-pack build + assemble web/dist
tools/serve_web.sh        # http://localhost:8000/
```

The WebAssembly module is 3.7 MB (about 1 MB compressed).

---

## 9. Matrices of representations (beyond LiE)

LiE never builds representation matrices. Elie does:
`Representation::new(g, λ)` (in `elie/src/representation.rs`) returns the
irreducible module `V(λ)` of a reductive group as integer matrices of the
Chevalley generators `e_i`, `f_i`, `h_i`.

### 9.1 Algorithm

1. **Weights.** `dom_char` (Freudenthal) and `W_orbit` give every weight
   and its multiplicity. Weights are ordered by depth below `λ` (found by
   subtracting simple roots from `λ`); within a depth by decreasing weight.
2. **One weight space at a time.** For `μ ≠ λ`, a vector `w ∈ V_μ` is zero
   exactly when every `e_j w` is (an irreducible module has no other
   highest weight vector). So `w` is represented by its images `e_j w`,
   which lie in weight spaces already built, and these are computed for the
   spanning vectors `f_i^(k) b` (`b` in the basis of `V_{μ+kα_i}`) using
   `e_j f_i^(k) = f_i^(k) e_j` for `j ≠ i` and
   `e_i f_i^(k) = f_i^(k) e_i + f_i^(k-1) (h_i - k + 1)`.
3. **Integral basis.** The spanning vectors generate Kostant's lattice
   `V_ℤ = U_ℤ⁻ v_λ` in `V_μ`. Independent ones are chosen (searching modulo
   the prime 2³¹−1 first, over ℚ as a fallback; vectors with larger `k`
   first). If every spanning vector has integer coordinates in them, they
   are the basis (each one then has a provenance `f_i^(k) v_j`); otherwise a
   Hermite normal form basis of the lattice is used. All divided powers and
   root vectors preserve `V_ℤ`, so every matrix is integral. In all the
   cases tested, the first option always worked.
4. **Matrices.** `e_j` on `V_μ` is read off the images; `f_i` into `V_μ`
   from the coordinates of `f_i b` in the chosen basis.

The rank found in every weight space must equal Freudenthal's
multiplicity; a mismatch is an internal error, never a silent result.

### 9.2 Chevalley basis and signs

`elie/src/chevalley.rs`. For a non-simple positive root `α`, take the
smallest `i` with `β = α − α_i` a root, and set `e_α = [e_i, e_β]/(p+1)`,
`f_α = −[f_i, f_β]/(p+1)`, where `p` is the largest integer with
`β − pα_i` a root. This is a Chevalley basis (`f_α = −ω(e_α)` for the
Chevalley involution): `[e_α, f_α] = h_α` and `[x_α, x_β] = ±(p+1)x_{α+β}`.
The signs are fixed by the choice of `i`.

### 9.3 Checks

Run on every construction and listed by `checks(V)`:
- the dimension equals Weyl's formula; multiplicities equal Freudenthal's;
- `[e_i, f_j] = δ_ij h_i`, `[h_i, e_j] = a_ji e_j`, `[h_i, f_j] = −a_ji f_j`;
- the Serre relations `(ad e_i)^{1−a_ij} e_j = 0` and likewise for `f`;
- every `h_i` has trace 0;
- the Casimir operator `Σ h_k h^k + Σ_{α>0} n_α (e_α f_α + f_α e_α)`
  acts as `(λ, λ+2ρ)`. It is computed as a full matrix up to dimension
  5000, and on two fixed pseudo-random vectors beyond that.

Matrices satisfying the Chevalley–Serre relations, with the weights and
multiplicities of `V(λ)`, are `V(λ)` up to a change of basis. There is no
external oracle here (GAP and Magma were not available), so these checks
carry the correctness. The tests also check:
- the Chevalley basis properties on all pairs of roots, including E8's
  adjoint representation;
- sl₂ against its explicit formulas, and sl₃ against elementary matrices;
- small modules of every simple type, semisimple and reductive groups,
  E6's 27 and E7's 56.

### 9.4 Performance

| Module | Native (release) | Browser |
|---|---|---|
| E8, 248 | 28 ms | 42 ms |
| E8, 3875 | 0.23 s | 0.27 s |
| E8, 27000 | 2.5 s | |
| E8, 30380 | 3.3 s | 6.3 s |
| G2 `[3,3]`, 4096 | 2.0 s | 5.7 s |
| A4 `[2,1,1,2]`, 6125 | 0.56 s | |

Rank-2 groups with large weights are the slowest per dimension: their
weight spaces are reached by long chains of divided powers. In the
browser, `rep_matrices` accepts dimensions up to 50 000. Results reach the
page without their matrices: the worker keeps the last 12 representations
and sends one generator at a time (sparse) when the card asks for it.

### 9.5 Clebsch–Gordan coefficients

`elie/src/clebsch.rs`.
- **Highest weight vectors.** The highest weight vectors of weight `ν` in
  `V⊗W` are the null space of all the `e_i` on that weight space. They are
  computed exactly (`linalg::kernel`); their number is the multiplicity
  given by `tensor`.
- **Embeddings.** From each one the embedding `Φ: V(ν) → V⊗W` is built by
  applying to it the divided powers that build each basis vector of
  `V(ν)`, through `Δ(f^(k)) = Σ f^(a) ⊗ f^(k−a)`. A basis vector without a
  provenance is found by solving for its images under the `e_i` instead.
  Every `Φ` is checked to commute with all `e_i` and `f_i`.
- **Sparse throughout.** The tensor product is never written as a matrix:
  generators act on sparse vectors.
- **SU(2).** The coefficients use the invariant form of each `A1` module:
  `⟨v_k, v_k⟩` comes from `e v_k = α v_{k−1}`, `f v_{k−1} = β v_k`. With
  it, `e`, `f`, `h` become `J₊`, `J₋`, `2J_z` with Condon–Shortley signs.
  `Φ(v_k)/‖Φ(v_k)‖` is then `|J M⟩`, once `Φ` has the sign that makes
  `⟨j₁ j₁ j₂ (J−j₁)|J J⟩` positive. The results are compared with Racah's
  closed formula for every `2j₁ ≤ 6`, `2j₂ ≤ 5` (more than 500
  coefficients).

### 9.6 Front ends

The `rep` type (`Value::Rep`, Rhai type `Rep`) comes with these functions:
`rep_matrices`, `e`, `f`, `h`, `root_matrix`, `entries`, `weights`,
`basis`, `checks`, `dim`, `highest_weight`, `show_matrices`, `==` and `!=`.
They are documented in `LANGUAGE.md`. Generators are numbered 1…rank, like
the Dynkin nodes. Dense matrices are returned up to dimension 2000; beyond
that, use `entries`. The web page shows a representation as a card with:
- generator chips and a clickable Dynkin diagram;
- Matrix, Action, Pattern and Basis views;
- export as JSON, Python, Mathematica or LiE text.
