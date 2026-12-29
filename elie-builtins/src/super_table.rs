//! Built-ins for Lie superalgebras (not in LiE).

use crate::registry::{Builtin, Registry, Session};
use crate::table::{add, boolean, check_entries, entries, generator, int, MAX_DENSE_DIM};
use crate::value::{Type, Value};
use elie::superalgebra::{clebsch, CartanKind, Embedding, Family, SuperModule};
use elie::{CartanAlgebra, Entry, Integer, LieError, Matrix, Poly, QueerAlgebra, Rational, Result, SparseMatrix, SuperAlgebra};

use Type::{Cartan as C, Grp as G, Int as I, Mat as M, Pol as P, Queer as Q, SRep as R, Sup as S, Tex as T, Vec as V};

/// Largest dimension for which `rep_matrices` builds a module of a
/// superalgebra.
pub const MAX_SUPER_REP_DIM: usize = 10_000;

fn invalid<X>(msg: impl Into<String>) -> Result<X> {
    Err(LieError::InvalidArgument(msg.into()))
}

fn labels_text(l: &[Rational]) -> String {
    format!("[{}]", l.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","))
}

/// Labels written like `[3/2,1,0]`.
fn parse_labels(s: &str) -> Result<Vec<Rational>> {
    let bad = || LieError::InvalidArgument(format!("Cannot read the labels {s:?}; write for example \"[3/2,1,0]\"."));
    let t = s.trim();
    let t = t.strip_prefix('[').and_then(|t| t.strip_suffix(']')).unwrap_or(t);
    t.split(',')
        .map(|x| {
            let (n, d) = x.split_once('/').unwrap_or((x, "1"));
            let int = |y: &str| y.trim().parse::<Integer>().map_err(|_| bad());
            Rational::new(int(n)?, int(d)?).map_err(|_| bad())
        })
        .collect()
}

fn matrix(cols: usize, rows: &[Vec<Entry>]) -> Result<Matrix> {
    Matrix::from_rows_with_cols(cols, rows)
}

fn cartan(s: &SuperAlgebra) -> Result<Matrix> {
    let c = s.cartan();
    let odd = s.odd_node();
    let mut m = Matrix::zero(s.rank(), s.rank());
    let d = c.iter().fold(Integer::ONE, |d, row| (&d * row[odd].denom()).div_trunc(&d.gcd(row[odd].denom())).expect("non-zero"));
    for (i, row) in c.iter().enumerate() {
        for (j, x) in row.iter().enumerate() {
            let x = if j == odd { x.mul(&Rational::from(d.clone())) } else { x.clone() };
            m.set(i, j, x.to_integer().expect("an integral Cartan matrix").to_entry()?);
        }
    }
    Ok(m)
}

/// One line per class of simple root systems: each root with its node.
fn simple_systems(s: &SuperAlgebra) -> Result<String> {
    let mut out = Vec::new();
    for x in s.dynkin_classes()? {
        let d = x.dynkin(s);
        let names = x.describe();
        out.push(names.split(", ").zip(&d.nodes).map(|(r, k)| format!("{} {r}", k.symbol())).collect::<Vec<_>>().join(", "));
    }
    Ok(out.join("\n"))
}

/// The embedding with the given images of the simple roots, one per row.
fn regular(t: &SuperAlgebra, roots: &Matrix, s: &SuperAlgebra) -> Result<Embedding> {
    Embedding::regular(t, s, &roots.to_rows())
}

/// One line per kind of regular embedding.
fn embeddings(t: &SuperAlgebra, s: &SuperAlgebra) -> Result<String> {
    let line = |(roots, e): &(Vec<Vec<Entry>>, Embedding)| {
        let rows = roots.iter().map(|r| elie::matrix::vec_to_string(r)).collect::<Vec<_>>().join(",");
        let adjoint = e.restrict(&s.adjoint()).map_or_else(|x| x.to_string(), |p| format!("adjoint -> {}", crate::print::format_pol(&p)));
        format!("[{rows}]  {adjoint}")
    };
    let found = Embedding::search(t, s)?;
    if found.is_empty() {
        return Ok(format!("{t} is not a regular subalgebra of {s}."));
    }
    Ok(found.iter().map(line).collect::<Vec<_>>().join("\n"))
}

/// The `k`-th embedding of `L(nu)` in `V ⊗ W`.
fn cg_copy(v: &SuperModule, w: &SuperModule, nu: &[Entry], copy: Option<Entry>) -> Result<Matrix> {
    let t = SuperModule::new(v.algebra(), nu, MAX_SUPER_REP_DIM)?;
    check_entries(v.dim() * w.dim(), t.dim(), "The embedding")?;
    let name = elie::matrix::vec_to_string(nu);
    let mut maps = clebsch::clebsch_gordan(v, w, &t)?;
    let m = maps.len();
    let k = match (copy, m) {
        (_, 0) => return invalid(format!("L{name} is not a subrepresentation of the tensor product. It may still be a composition factor; see tensor.")),
        (None, 1) => 0,
        (None, _) => return invalid(format!("L{name} can be embedded in {m} independent ways; choose one with clebsch_gordan(V, W, nu, k), k = 1..{m}.")),
        (Some(k), _) => generator(k, m).map_err(|_| LieError::InvalidArgument(format!("Copy {k} out of range 1..{m}.")))?,
    };
    Ok(maps.swap_remove(k).to_dense())
}

/// `Σ c·f(λ)` over the terms of a polynomial.
fn sum(p: &Poly, f: impl Fn(&[Entry]) -> Result<Integer>) -> Result<Integer> {
    p.terms().try_fold(Integer::ZERO, |t, (e, c)| Ok(t + f(e)? * c))
}

fn dense(m: &SuperModule, x: &SparseMatrix) -> Result<Matrix> {
    if m.dim() > MAX_DENSE_DIM {
        return invalid(format!("The representation has dimension {}; matrices larger than {MAX_DENSE_DIM}x{MAX_DENSE_DIM} are only available as entries(V, \"e1\").", m.dim()));
    }
    Ok(x.to_dense())
}

/// The generator of a module named like "e1", "f2", "h3" (1-based).
pub fn named_super_generator(m: &SuperModule, name: &str) -> Result<SparseMatrix> {
    let bad = || LieError::InvalidArgument(format!("Unknown generator {name:?}: use e1, f1, h1, ...."));
    let (kind, num) = name.trim().split_at_checked(1).ok_or_else(bad)?;
    let i = generator(num.parse().map_err(|_| bad())?, m.algebra().rank())?;
    match kind {
        "e" => Ok(m.e(i)?.clone()),
        "f" => Ok(m.f(i)?.clone()),
        "h" => m.h(i),
        _ => Err(bad()),
    }
}

fn basis_text(m: &SuperModule) -> String {
    let line = |v: usize| {
        let how = match m.provenance(v) {
            _ if v == 0 => "highest weight vector".to_string(),
            Some(p) if p.power == 1 => format!("f{} v{}", p.generator + 1, p.from),
            Some(p) => format!("f{}^({}) v{}", p.generator + 1, p.power, p.from),
            None => "lattice basis vector".to_string(),
        };
        format!("v{v}  {}  {}  {how}", if m.is_odd(v) { "odd " } else { "even" }, elie::matrix::vec_to_string(m.weight(v)))
    };
    (0..m.dim()).map(line).collect::<Vec<_>>().join("\n")
}

pub(crate) fn register(r: &mut Registry) {
    basic(r);
    queer(r);
    cartan_type(r);
}

fn basic(r: &mut Registry) {
    r.set_category("Superalgebras");
    add!(r, "superalgebra", [T] -> S, false, "Basic Lie superalgebra from its name: \"sl(2|1)\", \"osp(3|2)\", \"D(2,1;1/2)\", \"F(4)\", \"G(3)\".", |_s, a| a[0].as_tex().parse::<SuperAlgebra>()?);
    add!(r, "superalgebra", [T, I] -> S, false, "The same, with charges (the last coordinate of weights, for sl(m|n) and osp(2|2n)) counted in units of 1/d.", |_s, a| {
        let s: SuperAlgebra = a[0].as_tex().parse()?;
        SuperAlgebra::with_charge_unit(s.family().clone(), a[1].as_entry()?)?
    });
    add!(r, "sl", [I, I] -> S, false, "The superalgebra sl(m|n).", |_s, a| SuperAlgebra::new(Family::Sl { m: a[0].as_usize()?, n: a[1].as_usize()? })?);
    add!(r, "osp", [I, I] -> S, false, "The superalgebra osp(M|N); N is even.", |_s, a| SuperAlgebra::osp(a[0].as_usize()?, a[1].as_usize()?)?);
    add!(r, "==", [S, S] -> I, false, "Equality.", |_s, a| boolean(a[0] == a[1]));
    add!(r, "!=", [S, S] -> I, false, "Inequality.", |_s, a| boolean(a[0] != a[1]));
    add!(r, "even_part", [S] -> G, false, "The even part. Weights of the superalgebra are written as weights of this group.", |_s, a| a[0].as_sup().even_part().clone());
    add!(r, "Lie_rank", [S] -> I, false, "Rank: the number of simple roots.", |_s, a| int(a[0].as_sup().rank() as Entry));
    add!(r, "dim", [S] -> I, false, "Dimension of the superalgebra (even plus odd).", |_s, a| {
        let (even, odd) = a[0].as_sup().dimensions();
        int((even + odd) as Entry)
    });
    add!(r, "sdim", [S] -> I, false, "Superdimension of the superalgebra (even minus odd).", |_s, a| {
        let (even, odd) = a[0].as_sup().dimensions();
        int(even as Entry - odd as Entry)
    });
    add!(r, "Cartan", [S] -> M, false, "Cartan matrix of the distinguished simple roots; row i holds the labels of root i. For D(2,1;p/q) the column of the odd root is multiplied by q.", |_s, a| cartan(a[0].as_sup())?);
    add!(r, "diagram", [S] -> T, false, "Distinguished Dynkin diagram: O even, X odd of length 0, @ odd of non-zero length.", |_s, a| a[0].as_sup().diagram());
    add!(r, "simple_systems", [S] -> T, false, "Simple root systems with different Dynkin diagrams, one per line; the first is the distinguished one.", |_s, a| simple_systems(a[0].as_sup())?);
    add!(r, "even_roots", [S] -> M, false, "Positive even roots, in simple roots.", |_s, a| matrix(a[0].as_sup().rank(), a[0].as_sup().positive_even_roots())?);
    add!(r, "odd_roots", [S] -> M, false, "Positive odd roots, in simple roots.", |_s, a| matrix(a[0].as_sup().rank(), a[0].as_sup().positive_odd_roots())?);
    add!(r, "root_weights", [S] -> M, false, "The simple roots as weights, one per row: v * root_weights(s) is the weight of a root v.", |_s, a| a[0].as_sup().simple_root_weights().clone());
    add!(r, "adjoint", [S] -> P, false, "The adjoint representation (for sl(n|n), of the quotient by the centre).", |_s, a| Poly::x(&a[0].as_sup().adjoint()));
    // Weights.
    add!(r, "kac_labels", [V, S] -> T, false, "Kac–Dynkin labels of a weight, as text such as \"[3/2,1]\".", |_s, a| labels_text(&a[1].as_sup().kac_labels(a[0].as_vec())?));
    add!(r, "from_kac_labels", [V, S] -> V, false, "The weight with the given (integral) Kac–Dynkin labels.", |_s, a| {
        let l: Vec<Rational> = a[0].as_vec().iter().map(|&x| Rational::from(x)).collect();
        a[1].as_sup().from_kac_labels(&l)?
    });
    add!(r, "from_kac_labels", [T, S] -> V, false, "The weight with the given Kac–Dynkin labels, written like \"[3/2,1]\".", |_s, a| a[1].as_sup().from_kac_labels(&parse_labels(a[0].as_tex())?)?);
    add!(r, "is_finite_dim", [V, S] -> I, false, "Whether the irreducible representation with this highest weight is finite-dimensional.", |_s, a| boolean(a[1].as_sup().is_finite_dimensional(a[0].as_vec())?));
    add!(r, "is_typical", [V, S] -> I, false, "Whether the irreducible representation is typical.", |_s, a| boolean(a[1].as_sup().is_typical(a[0].as_vec())?));
    add!(r, "atypicality", [V, S] -> I, false, "Degree of atypicality (0 for typical).", |_s, a| int(a[1].as_sup().atypicality(a[0].as_vec())? as Entry));
    add!(r, "atypical_roots", [V, S] -> M, false, "The positive odd roots b of length 0 with (weight + rho, b) = 0.", |_s, a| matrix(a[1].as_sup().rank(), &a[1].as_sup().atypical_roots(a[0].as_vec())?)?);
    add!(r, "casimir", [V, S] -> T, false, "Eigenvalue of the quadratic Casimir element, as text.", |_s, a| a[1].as_sup().casimir(a[0].as_vec())?.to_string());
    // Representations.
    add!(r, "dim", [V, S] -> I, false, "Dimension of the irreducible representation, typical or not.", |_s, a| a[1].as_sup().dim(a[0].as_vec())?);
    add!(r, "dim", [P, S] -> I, false, "Dimension of a sum of irreducible representations.", |_s, a| sum(a[0].as_pol(), |v| a[1].as_sup().dim(v))?);
    add!(r, "sdim", [V, S] -> I, false, "Superdimension (even minus odd; the highest weight vector is even).", |_s, a| a[1].as_sup().sdim(a[0].as_vec())?);
    add!(r, "branch", [V, S] -> P, false, "Restriction of the irreducible representation to the even part.", |_s, a| a[1].as_sup().branch(a[0].as_vec())?);
    add!(r, "branch", [V, S, I] -> P, false, "The even (0) or odd (1) vectors only; the highest weight vector is even.", |_s, a| {
        let odd = match a[2].as_entry()? {
            0 => false,
            1 => true,
            _ => return invalid("The parity must be 0 (even) or 1 (odd)."),
        };
        a[1].as_sup().branch_parity(a[0].as_vec(), odd)?
    });
    add!(r, "branch", [V, S, S] -> P, false, "Composition factors of the restriction to a sub-superalgebra: branch(v, t, s) for the standard embedding of t in s.", |_s, a| Embedding::standard(a[1].as_sup(), a[2].as_sup())?.restrict(a[0].as_vec())?);
    add!(r, "branch", [P, S, S] -> P, false, "The same for a representation given by its composition factors.", |_s, a| Embedding::standard(a[1].as_sup(), a[2].as_sup())?.restrict_poly(a[0].as_pol())?);
    add!(r, "branch", [V, S, M, S] -> P, false, "The same for the embedding with a given restriction matrix. More columns than the rank of t are weights of a torus that commutes with t.", |_s, a| a[3].as_sup().restrict_by_matrix(a[0].as_vec(), a[1].as_sup(), a[2].as_mat())?);
    add!(r, "branch_roots", [V, S, M, S] -> P, false, "The same for the embedding that sends the simple roots of t to the roots of s in the rows of a matrix (in simple roots).", |_s, a| regular(a[1].as_sup(), a[2].as_mat(), a[3].as_sup())?.restrict(a[0].as_vec())?);
    add!(r, "res_mat", [S, S] -> M, false, "Restriction matrix of the standard embedding of t in s: res_mat(t, s).", |_s, a| Embedding::standard(a[0].as_sup(), a[1].as_sup())?.matrix()?);
    add!(r, "res_mat", [S, M, S] -> M, false, "Restriction matrix of the embedding of t in s with the given images of the simple roots, one per row.", |_s, a| regular(a[0].as_sup(), a[1].as_mat(), a[2].as_sup())?.matrix()?);
    add!(r, "embeddings", [S, S] -> T, false, "Regular embeddings of t in s: the images of the simple roots of t, and the restriction of the adjoint representation. One line for each that restricts the roots differently.", |_s, a| embeddings(a[0].as_sup(), a[1].as_sup())?);
    add!(r, "tensor", [V, V, S] -> P, false, "Composition factors of the tensor product. It need not be their direct sum; see splits.", |_s, a| a[2].as_sup().tensor(&Poly::x(a[0].as_vec()), &Poly::x(a[1].as_vec()))?);
    add!(r, "tensor", [P, P, S] -> P, false, "Composition factors of the tensor product of two representations given by theirs.", |_s, a| a[2].as_sup().tensor(a[0].as_pol(), a[1].as_pol())?);
    add!(r, "sym_tensor", [I, V, S] -> P, false, "Composition factors of the n-th symmetric power; the highest weight vector is even.", |_s, a| a[2].as_sup().sym_alt_tensor(false, a[0].as_entry()?, &Poly::x(a[1].as_vec()))?);
    add!(r, "sym_tensor", [I, P, S] -> P, false, "The same for a representation given by its composition factors.", |_s, a| a[2].as_sup().sym_alt_tensor(false, a[0].as_entry()?, a[1].as_pol())?);
    add!(r, "alt_tensor", [I, V, S] -> P, false, "Composition factors of the n-th exterior power; the highest weight vector is even.", |_s, a| a[2].as_sup().sym_alt_tensor(true, a[0].as_entry()?, &Poly::x(a[1].as_vec()))?);
    add!(r, "alt_tensor", [I, P, S] -> P, false, "The same for a representation given by its composition factors.", |_s, a| a[2].as_sup().sym_alt_tensor(true, a[0].as_entry()?, a[1].as_pol())?);
    add!(r, "plethysm", [V, V, S] -> P, false, "Composition factors of the Schur functor S^lambda of an irreducible representation; the highest weight vector is even.", |_s, a| a[2].as_sup().plethysm(a[0].as_vec(), &Poly::x(a[1].as_vec()))?);
    add!(r, "plethysm", [V, P, S] -> P, false, "The same for a representation given by its composition factors.", |_s, a| a[2].as_sup().plethysm(a[0].as_vec(), a[1].as_pol())?);
    add!(r, "splits", [P, S] -> I, false, "1 if a representation with these composition factors is certainly their direct sum (at most one is atypical), 0 if that is not certain.", |_s, a| boolean(a[1].as_sup().splits(a[0].as_pol())?));
    // Matrices.
    add!(r, "rep_matrices", [V, S] -> R, false, "The irreducible representation with this highest weight, as integer matrices.", |_s, a| {
        SuperModule::verified(a[1].as_sup(), a[0].as_vec(), MAX_SUPER_REP_DIM)?
    });
    add!(r, "e", [R, I] -> M, false, "Matrix of the generator e_i of a superalgebra (i = 1..rank, as the Dynkin nodes).", |_s, a| {
        let m = a[0].as_srep();
        dense(m, m.e(generator(a[1].as_entry()?, m.algebra().rank())?)?)?
    });
    add!(r, "f", [R, I] -> M, false, "Matrix of the generator f_i of a superalgebra.", |_s, a| {
        let m = a[0].as_srep();
        dense(m, m.f(generator(a[1].as_entry()?, m.algebra().rank())?)?)?
    });
    add!(r, "h", [R, I] -> M, false, "Matrix of h_i of a superalgebra: e_i f_i - f_i e_i, or e_i f_i + f_i e_i for the odd node.", |_s, a| {
        let m = a[0].as_srep();
        dense(m, &m.h(generator(a[1].as_entry()?, m.algebra().rank())?)?)?
    });
    add!(r, "root_matrix", [R, V] -> M, false, "Matrix of a root vector, an iterated bracket of generators (root in simple roots, positive or negative).", |_s, a| {
        let m = a[0].as_srep();
        dense(m, &m.root_vector(a[1].as_vec())?)?
    });
    add!(r, "entries", [R, T] -> M, false, "Non-zero entries [row, column, value] of a generator named \"e1\", \"f2\", \"h1\", ...", |_s, a| entries(&named_super_generator(a[0].as_srep(), a[1].as_tex())?)?);
    add!(r, "entries", [R, V] -> M, false, "Non-zero entries [row, column, value] of a root vector.", |_s, a| entries(&a[0].as_srep().root_vector(a[1].as_vec())?)?);
    add!(r, "weights", [R] -> M, false, "The weight of each basis vector, one per row.", |_s, a| {
        let m = a[0].as_srep();
        matrix(m.algebra().rank(), &(0..m.dim()).map(|v| m.weight(v).to_vec()).collect::<Vec<_>>())?
    });
    add!(r, "parities", [R] -> V, false, "The parity of each basis vector: 0 even, 1 odd.", |_s, a| (0..a[0].as_srep().dim()).map(|v| a[0].as_srep().is_odd(v) as Entry).collect::<Vec<_>>());
    add!(r, "basis", [R] -> T, false, "How each basis vector is obtained from the highest weight vector.", |_s, a| basis_text(a[0].as_srep()));
    add!(r, "checks", [R] -> T, false, "The relations verified after the construction.", |_s, a| {
        a[0].as_srep().checks().iter().map(|c| format!("{} {}", if c.passed { "ok  " } else { "FAIL" }, c.name)).collect::<Vec<_>>().join("\n")
    });
    add!(r, "dim", [R] -> I, false, "Dimension of the representation.", |_s, a| int(a[0].as_srep().dim() as Entry));
    add!(r, "sdim", [R] -> I, false, "Superdimension of the representation.", |_s, a| int(a[0].as_srep().sdim()));
    add!(r, "highest_weight", [R] -> V, false, "The highest weight.", |_s, a| a[0].as_srep().highest_weight().to_vec());
    add!(r, "show_matrices", [R] -> T, false, "All generators e_i, f_i, h_i, printed as LiE matrices.", |_s, a| {
        let m = a[0].as_srep();
        let mut out = Vec::new();
        for kind in ["e", "f", "h"] {
            for i in 1..=m.algebra().rank() {
                let x = named_super_generator(m, &format!("{kind}{i}"))?;
                out.push(format!("{kind}{i} =\n{}", crate::print::format_mat(&dense(m, &x)?)));
            }
        }
        out.join("\n")
    });
    // Clebsch–Gordan.
    add!(r, "highest_weight_vectors", [R, R, V] -> M, false, "Vectors of weight nu in V⊗W killed by all e_i, for a superalgebra, one per row (basis v_a⊗w_b at a*dim(W)+b). They need not generate irreducible representations.", |_s, a| {
        let (v, w) = (a[0].as_srep(), a[1].as_srep());
        let found = clebsch::highest_weight_vectors(v, w, a[2].as_vec())?;
        let n = v.dim() * w.dim();
        check_entries(found.len(), n, "The result")?;
        let mut m = Matrix::zero(found.len(), n);
        for (i, u) in found.iter().enumerate() {
            u.iter().for_each(|&(j, x)| m.set(i, j, x));
        }
        m
    });
    add!(r, "clebsch_gordan", [R, R, V] -> M, false, "Embedding of the irreducible representation L(nu) of a superalgebra into V⊗W: column k is the image of basis vector k of rep_matrices(nu, s).", |_s, a| cg_copy(a[0].as_srep(), a[1].as_srep(), a[2].as_vec(), None)?);
    add!(r, "clebsch_gordan", [R, R, V, I] -> M, false, "The k-th of several independent embeddings.", |_s, a| cg_copy(a[0].as_srep(), a[1].as_srep(), a[2].as_vec(), Some(a[3].as_entry()?))?);
    add!(r, "==", [R, R] -> I, false, "Equality (same superalgebra and highest weight).", |_s, a| boolean(a[0] == a[1]));
    add!(r, "!=", [R, R] -> I, false, "Inequality.", |_s, a| boolean(a[0] != a[1]));
}

/// The superalgebra `q(n)`.
fn queer(r: &mut Registry) {
    r.set_category("The superalgebra q(n)");
    add!(r, "q", [I] -> Q, false, "The queer superalgebra q(n): matrices (A B; B A) of gl(n|n).", |_s, a| QueerAlgebra::new(a[0].as_usize()?)?);
    add!(r, "==", [Q, Q] -> I, false, "Equality.", |_s, a| boolean(a[0] == a[1]));
    add!(r, "!=", [Q, Q] -> I, false, "Inequality.", |_s, a| boolean(a[0] != a[1]));
    add!(r, "even_part", [Q] -> G, false, "The even part gl(n), as A(n-1)T1. Weights of q(n) are written as weights of this group; the last component is the trace.", |_s, a| a[0].as_queer().even_part().clone());
    add!(r, "Lie_rank", [Q] -> I, false, "The number n.", |_s, a| int(a[0].as_queer().n() as Entry));
    add!(r, "dim", [Q] -> I, false, "Dimension of the superalgebra (even plus odd): 2n^2.", |_s, a| {
        let (even, odd) = a[0].as_queer().dimensions();
        int((even + odd) as Entry)
    });
    add!(r, "sdim", [Q] -> I, false, "Superdimension of the superalgebra: 0.", |_s, a| {
        let (even, odd) = a[0].as_queer().dimensions();
        int(even as Entry - odd as Entry)
    });
    add!(r, "from_part", [V, Q] -> V, false, "The weight of q(n) with components l_1, .., l_n; missing ones are 0.", |_s, a| a[1].as_queer().from_partition(a[0].as_vec())?);
    add!(r, "from_part", [P, Q] -> P, false, "The same for each exponent.", |_s, a| {
        let q = a[1].as_queer();
        a[0].as_pol().map_terms(q.n(), |e| q.from_partition(e))?
    });
    add!(r, "to_part", [V, Q] -> V, false, "The components l_1, .., l_n of a weight of q(n).", |_s, a| a[1].as_queer().to_partition(a[0].as_vec())?);
    add!(r, "to_part", [P, Q] -> P, false, "The same for each exponent.", |_s, a| {
        let q = a[1].as_queer();
        a[0].as_pol().map_terms(q.n(), |e| q.to_partition(e))?
    });
    add!(r, "is_finite_dim", [V, Q] -> I, false, "Whether the irreducible representation is finite-dimensional: l_1 >= .. >= l_n and only 0 is repeated.", |_s, a| boolean(a[1].as_queer().is_finite_dimensional(a[0].as_vec())?));
    add!(r, "is_typical", [V, Q] -> I, false, "Whether l_i + l_j is non-zero for all i < j.", |_s, a| boolean(a[1].as_queer().is_typical(a[0].as_vec())?));
    add!(r, "is_type_q", [V, Q] -> I, false, "Whether the irreducible representation has an odd automorphism: an odd number of l_i are non-zero.", |_s, a| boolean(a[1].as_queer().is_type_q(a[0].as_vec())?));
    add!(r, "dim", [V, Q] -> I, false, "Dimension of the irreducible representation.", |_s, a| a[1].as_queer().dim(a[0].as_vec())?);
    add!(r, "dim", [P, Q] -> I, false, "Dimension of a sum of irreducible representations.", |_s, a| sum(a[0].as_pol(), |v| a[1].as_queer().dim(v))?);
    add!(r, "sdim", [V, Q] -> I, false, "Superdimension of the irreducible representation: 0 unless it is trivial.", |_s, a| a[1].as_queer().sdim(a[0].as_vec())?);
    add!(r, "branch", [V, Q] -> P, false, "Restriction of the irreducible representation to the even part: for a partition, a power of 2 times the Schur P-function in Schur functions.", |_s, a| a[1].as_queer().branch(a[0].as_vec())?);
    add!(r, "branch", [V, Q, Q] -> P, false, "Composition factors of the restriction to q(m) on the first m coordinates: branch(v, q(m), q(n)).", |_s, a| a[2].as_queer().restrict(&Poly::x(a[0].as_vec()), a[1].as_queer())?);
    add!(r, "branch", [P, Q, Q] -> P, false, "The same for a representation given by its composition factors.", |_s, a| a[2].as_queer().restrict(a[0].as_pol(), a[1].as_queer())?);
    add!(r, "branch", [V, Q, S] -> P, false, "Composition factors of the restriction from sl(n|n) to q(n).", |_s, a| a[1].as_queer().restrict_from_sl(a[2].as_sup(), a[0].as_vec())?);
    add!(r, "adjoint", [Q] -> P, false, "Composition factors of the adjoint representation.", |_s, a| a[0].as_queer().adjoint());
    add!(r, "tensor", [V, V, Q] -> P, false, "Composition factors of the tensor product, up to exchange of even and odd. For partitions the product is their direct sum.", |_s, a| a[2].as_queer().tensor(&Poly::x(a[0].as_vec()), &Poly::x(a[1].as_vec()))?);
    add!(r, "tensor", [P, P, Q] -> P, false, "The same for two representations given by their composition factors.", |_s, a| a[2].as_queer().tensor(a[0].as_pol(), a[1].as_pol())?);
    add!(r, "sym_tensor", [I, V, Q] -> P, false, "Composition factors of the n-th symmetric power, up to exchange of even and odd.", |_s, a| a[2].as_queer().sym_alt_tensor(false, a[0].as_entry()?, &Poly::x(a[1].as_vec()))?);
    add!(r, "sym_tensor", [I, P, Q] -> P, false, "The same for a representation given by its composition factors.", |_s, a| a[2].as_queer().sym_alt_tensor(false, a[0].as_entry()?, a[1].as_pol())?);
    add!(r, "alt_tensor", [I, V, Q] -> P, false, "Composition factors of the n-th exterior power, up to exchange of even and odd.", |_s, a| a[2].as_queer().sym_alt_tensor(true, a[0].as_entry()?, &Poly::x(a[1].as_vec()))?);
    add!(r, "alt_tensor", [I, P, Q] -> P, false, "The same for a representation given by its composition factors.", |_s, a| a[2].as_queer().sym_alt_tensor(true, a[0].as_entry()?, a[1].as_pol())?);
    add!(r, "plethysm", [V, V, Q] -> P, false, "Composition factors of the Schur functor S^lambda of an irreducible representation, up to exchange of even and odd.", |_s, a| a[2].as_queer().plethysm(a[0].as_vec(), &Poly::x(a[1].as_vec()))?);
    add!(r, "plethysm", [V, P, Q] -> P, false, "The same for a representation given by its composition factors.", |_s, a| a[2].as_queer().plethysm(a[0].as_vec(), a[1].as_pol())?);
}

fn cartan_type(r: &mut Registry) {
    fn new(kind: CartanKind, n: &Value) -> Result<CartanAlgebra> {
        CartanAlgebra::new(kind, n.as_usize()?)
    }
    r.set_category("Superalgebras of Cartan type");
    add!(r, "W", [I] -> C, false, "The superalgebra W(n) of all derivations of the Grassmann algebra in n variables.", |_s, a| new(CartanKind::W, &a[0])?);
    add!(r, "S", [I] -> C, false, "The subalgebra S(n) of W(n) of derivations with divergence 0.", |_s, a| new(CartanKind::S, &a[0])?);
    add!(r, "S_tilde", [I] -> C, false, "The deformation S~(n) of S(n), for even n: the derivations preserving the volume form with density 1 + xi_1 .. xi_n.", |_s, a| new(CartanKind::SDeformed, &a[0])?);
    add!(r, "H", [I] -> C, false, "The simple superalgebra H(n) of Hamiltonian derivations of the Grassmann algebra, n >= 5.", |_s, a| new(CartanKind::H, &a[0])?);
    add!(r, "==", [C, C] -> I, false, "Equality.", |_s, a| boolean(a[0] == a[1]));
    add!(r, "!=", [C, C] -> I, false, "Inequality.", |_s, a| boolean(a[0] != a[1]));
    add!(r, "degree_zero", [C] -> G, false, "The subalgebra of degree 0: gl(n) as A(n-1)T1, sl(n) or so(n). Weights are weights of this group; for W(n) the last component is the trace.", |_s, a| a[0].as_cartan().degree_zero().clone());
    add!(r, "dim", [C] -> I, false, "Dimension of the superalgebra.", |_s, a| {
        let (even, odd) = a[0].as_cartan().dimensions();
        int((even + odd) as Entry)
    });
    add!(r, "sdim", [C] -> I, false, "Superdimension: even minus odd dimension.", |_s, a| {
        let (even, odd) = a[0].as_cartan().dimensions();
        int(even as Entry - odd as Entry)
    });
    add!(r, "from_part", [V, C] -> V, false, "The weight of W(n) with components l_1, .., l_n; missing ones are 0.", |_s, a| a[1].as_cartan().from_partition(a[0].as_vec())?);
    add!(r, "from_part", [P, C] -> P, false, "The same for all exponents of a polynomial.", |_s, a| {
        let c = a[1].as_cartan();
        a[0].as_pol().map_terms(c.n(), |e| c.from_partition(e))?
    });
    add!(r, "to_part", [V, C] -> V, false, "The components l_1, .., l_n of a weight of W(n).", |_s, a| a[1].as_cartan().to_partition(a[0].as_vec())?);
    add!(r, "to_part", [P, C] -> P, false, "The same for all exponents of a polynomial.", |_s, a| {
        let c = a[1].as_cartan();
        a[0].as_pol().map_terms(c.n(), |e| c.to_partition(e))?
    });
    add!(r, "is_typical", [V, C] -> I, false, "Whether the Kac module with this highest weight is irreducible.", |_s, a| boolean(a[1].as_cartan().is_typical(a[0].as_vec())?));
    add!(r, "dim", [V, C] -> I, false, "Dimension of the irreducible representation.", |_s, a| a[1].as_cartan().dim(a[0].as_vec())?);
    add!(r, "dim", [P, C] -> I, false, "Dimension of a sum of irreducible representations.", |_s, a| sum(a[0].as_pol(), |v| a[1].as_cartan().dim(v))?);
    add!(r, "sdim", [V, C] -> I, false, "Superdimension of the irreducible representation; the highest weight vector is even.", |_s, a| a[1].as_cartan().sdim(a[0].as_vec())?);
    add!(r, "branch", [V, C] -> P, false, "Restriction of the irreducible representation to the subalgebra of degree 0.", |_s, a| a[1].as_cartan().branch(a[0].as_vec())?);
    add!(r, "branch", [V, C, I] -> P, false, "The same for the vectors d steps below the top.", |_s, a| a[1].as_cartan().branch_degree(a[0].as_vec(), a[2].as_entry()?)?);
    add!(r, "kac_factors", [V, C] -> P, false, "Composition factors of the Kac module with this highest weight.", |_s, a| a[1].as_cartan().kac_factors(a[0].as_vec())?);
    add!(r, "adjoint", [C] -> P, false, "The adjoint representation.", |_s, a| Poly::x(&a[0].as_cartan().adjoint()));
    add!(r, "contragr", [V, C] -> V, false, "The highest weight of the dual representation.", |_s, a| {
        let dual = a[1].as_cartan().contragredient(&Poly::x(a[0].as_vec()))?;
        dual.terms().next().expect("irreducible").0.to_vec()
    });
    add!(r, "tensor", [V, V, C] -> P, false, "Composition factors of the tensor product.", |_s, a| a[2].as_cartan().tensor(&Poly::x(a[0].as_vec()), &Poly::x(a[1].as_vec()))?);
    add!(r, "tensor", [P, P, C] -> P, false, "The same for two representations given by their composition factors.", |_s, a| a[2].as_cartan().tensor(a[0].as_pol(), a[1].as_pol())?);
    add!(r, "sym_tensor", [I, V, C] -> P, false, "Composition factors of the n-th symmetric power; the highest weight vector is even.", |_s, a| a[2].as_cartan().sym_alt_tensor(false, a[0].as_entry()?, &Poly::x(a[1].as_vec()))?);
    add!(r, "sym_tensor", [I, P, C] -> P, false, "The same for a representation given by its composition factors.", |_s, a| a[2].as_cartan().sym_alt_tensor(false, a[0].as_entry()?, a[1].as_pol())?);
    add!(r, "alt_tensor", [I, V, C] -> P, false, "Composition factors of the n-th exterior power; the highest weight vector is even.", |_s, a| a[2].as_cartan().sym_alt_tensor(true, a[0].as_entry()?, &Poly::x(a[1].as_vec()))?);
    add!(r, "alt_tensor", [I, P, C] -> P, false, "The same for a representation given by its composition factors.", |_s, a| a[2].as_cartan().sym_alt_tensor(true, a[0].as_entry()?, a[1].as_pol())?);
    add!(r, "plethysm", [V, V, C] -> P, false, "Composition factors of the Schur functor S^lambda of an irreducible representation.", |_s, a| a[2].as_cartan().plethysm(a[0].as_vec(), &Poly::x(a[1].as_vec()))?);
    add!(r, "plethysm", [V, P, C] -> P, false, "The same for a representation given by its composition factors.", |_s, a| a[2].as_cartan().plethysm(a[0].as_vec(), a[1].as_pol())?);
}
