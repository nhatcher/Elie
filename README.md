# Elie

Elie is a Rust port of [LiE](http://wwwmathlabo.univ-poitiers.fr/~maavl/LiE/),
the computer algebra package for Lie groups and their representations
written by Marc van Leeuwen, Arjeh Cohen and Bert Lisser. It uses
[Rhai](https://rhai.rs) as its scripting language, and its browser version,
**LiE Notebooks**, runs entirely in the browser through WebAssembly:
**<https://nhatcher.github.io/Elie/>**.

Beyond LiE, Elie builds the **explicit integer matrices** of any
irreducible representation, for example `rep_matrices([1,0,0,0,0,0,0,0], E8)`,
the 3875-dimensional representation of E8, in a fraction of a second. See
[`LANGUAGE.md`](LANGUAGE.md#matrices-of-representations) and
[`PORTING.md`](PORTING.md) §9.

It also covers the basic **Lie superalgebras** `sl(m|n)`, `osp(m|2n)`,
`D(2,1;α)`, `F(4)` and `G(3)`: roots and odd reflections, characters and
dimensions of irreducible representations (typical and atypical),
composition factors of tensor products, and explicit matrices. For the queer
superalgebra `q(n)` and the Cartan type `W(n)`, `S(n)`, `H(n)` it computes
characters and tensor products. See
[`LANGUAGE.md`](LANGUAGE.md#lie-superalgebras) and
[`SUPERALGEBRAS.md`](SUPERALGEBRAS.md).

Scripts can also draw. The example *E8 in its Coxeter plane* computes the
famous picture of E8 from scratch: its 240 roots, projected onto the plane
where the Coxeter element is a rotation by 2π/30, with the 6720 edges of
the Gosset polytope. It runs in about a quarter of a second in the
browser. *The Eightfold Way* draws the baryon octet and decuplet as
representations of SU(3), with the isospin and U/V-spin ladder arrows read
off the actual matrices of `rep_matrices`.

## The name

**Elie** is named after **Élie Cartan**, whose classification of the simple
Lie algebras and their representations is what LiE computes with. It also
reads as **E**xtended **Lie**: LiE's mathematics, extended with a modern
library, a general-purpose scripting language and a browser front end.

## This project is vibe coded

As of now, Elie is **completely vibe coded**. The code, the tests and the
documentation were written by an AI coding assistant (Claude, through
Claude Code), following directions from a human who has not reviewed the
code line by line.

What keeps it honest is testing against the original program:

- 594 calls covering every mathematical built-in of LiE were run through
  the original C LiE, and Elie's results are compared with those outputs
  (`tests/`, see [`PORTING.md`](PORTING.md) §4). Where Elie differs, it is
  because LiE has a bug, and each case is documented in `PORTING.md` §7;
- unit tests check mathematical invariants (dimensions of tensor
  products, Weyl group orders, character orthogonality, ...);
- superalgebras, which LiE does not have, are checked against published
  formulas and tables, and every constructed representation against its
  defining relations (see [`SUPERALGEBRAS.md`](SUPERALGEBRAS.md) §5);
- a browser test drives the web page in headless Chrome.

Even so, treat the results as you would those of any unaudited software:
check anything important against LiE itself or by other means, and please
report discrepancies.

The original C sources are kept in the git history at the tag
`c-original`.

## Contents

| Crate / directory | What it is |
|---|---|
| `elie/` | the mathematical library |
| `elie-builtins/` | LiE's built-ins as a language-neutral layer (overloads, default group, LiE-exact printing) |
| `elie-rhai/` | LiE for the Rhai scripting language (`LieEngine`) |
| `elie-wasm/`, `web/` | LiE Notebooks, the browser version |
| `tests/` | golden test data: calls and what the C LiE printed for them |
| `tools/` | build, test and data-generation scripts |

- [`LANGUAGE.md`](LANGUAGE.md): how to use LiE from Rhai (for LiE users)
- [`PORTING.md`](PORTING.md): design, mapping of LiE built-ins,
  differences from the C LiE
- [`SUPERALGEBRAS.md`](SUPERALGEBRAS.md): design of the superalgebra part,
  references, and misprints found in them

## Run LiE Notebooks locally

Needs Rust with the `wasm32-unknown-unknown` target, `wasm-pack` and Python 3.

```sh
tools/build_web.sh
tools/serve_web.sh          # then open the printed address
```

## Continuous integration

`.github/workflows/pages.yml` runs `tools/check.sh` on every push and pull
request. On `main` it also builds LiE Notebooks and publishes it to GitHub
Pages.

## Develop

```sh
tools/check.sh              # all tests, clippy, WebAssembly build
LIE_DIR=../lie-c tools/gen_golden.sh   # regenerate golden data (needs the C build)
```

## Credits

LiE is by Marc van Leeuwen, Arjeh Cohen and Bert Lisser. Elie reimplements
its algorithms and reuses its maximal-subgroup data; all mathematical
credit belongs to them.
