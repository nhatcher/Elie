//! The built-in functions of LiE, mapped onto the `elie` library.
//!
//! Names and overloads follow LiE (`static/*.c`, `box/static3.c`), with
//! operators under their symbols. Differences:
//! * indices are 0-based (`coef`, `expon`, `id(n,i)`, `component`,
//!   `max_sub(g,i)`, `res_mat(h,k,g)`, and the result of `m|v`, which is
//!   -1 when absent);
//! * LiE's unary `*m` (transpose) and `!v` (reverse) are named `transpose`
//!   and `reverse`;
//! * a group-valued list (`max_sub(g)`) is returned as text, as in LiE.

use crate::registry::{Builtin, Registry, Session};
use crate::value::{Type, Value};
use elie::representation::Representation;
use elie::{clebsch, coxeter, entry, ordering, rep, subgroups, symmetric, weyl, Entry, Group, Integer, LieError, Matrix, Order, Poly, Result, SparseMatrix};

use Type::{Grp as G, Int as I, Mat as M, Pol as P, Rep as R, Tex as T, Vec as V, Void as N};

macro_rules! add {
    ($r:expr, $name:literal, [$($t:expr),*] -> $res:expr, $dft:expr, $doc:literal, |$s:ident, $a:ident| $body:expr) => {
        $r.add(Builtin {
            name: $name,
            params: &[$($t),*],
            result: $res,
            default_group: $dft,
            doc: $doc,
            category: "",
            f: |$s: &mut Session, $a: &[Value]| -> Result<Value> {
                let _ = &$s;
                Ok(Value::from($body))
            },
        })
    };
}

pub(crate) use add;

/// Group-taking built-in: the group is the last argument and may be
/// omitted when a default group is set.
macro_rules! gadd {
    ($r:expr, $name:literal, [$($t:expr),*] -> $res:expr, $doc:literal, |$g:ident, $a:ident| $body:expr) => {
        add!($r, $name, [$($t),*] -> $res, true, $doc, |_s, $a| {
            let $g = $a[$a.len() - 1].as_grp();
            $body
        })
    };
}

pub(crate) fn int(e: Entry) -> Integer {
    Integer::from(e)
}

pub(crate) fn boolean(b: bool) -> Integer {
    Integer::from(b as Entry)
}

fn unit() -> Result<Value> {
    Ok(Value::Void)
}

fn check_index(i: Entry, len: usize, what: &str) -> Result<usize> {
    if i < 0 || i as usize >= len {
        return Err(LieError::InvalidArgument(format!("Index {i} into {what} out of range.")));
    }
    Ok(i as usize)
}

/// Row matrix from a single vector.
fn row(v: &[Entry]) -> Result<Matrix> {
    Matrix::from_rows(&[v.to_vec()])
}

/// Sum of the rows of `m`, each with coefficient `c`.
fn poly_of_rows(m: &Matrix, c: &Integer) -> Poly {
    Poly::from_matrix(m, c)
}

pub(crate) fn register_all(r: &mut Registry) {
    arithmetic(r);
    vectors_and_matrices(r);
    polynomials(r);
    groups(r);
    weyl_groups(r);
    representations(r);
    representation_matrices(r);
    clebsch_gordan_functions(r);
    symmetric_groups(r);
    subgroup_functions(r);
    crate::super_table::register(r);
    session(r);
}

fn arithmetic(r: &mut Registry) {
    r.set_category("Integers");
    add!(r, "+", [I, I] -> I, false, "Sum of integers.", |_s, a| a[0].as_int() + a[1].as_int());
    add!(r, "-", [I, I] -> I, false, "Difference of integers.", |_s, a| a[0].as_int() - a[1].as_int());
    add!(r, "*", [I, I] -> I, false, "Product of integers.", |_s, a| a[0].as_int() * a[1].as_int());
    add!(r, "/", [I, I] -> I, false, "Quotient, truncated towards zero.", |_s, a| a[0].as_int().div_trunc(a[1].as_int())?);
    add!(r, "%", [I, I] -> I, false, "Remainder modulo a positive number, in 0..n.", |_s, a| a[0].as_int().modulo(a[1].as_int())?);
    add!(r, "^", [I, I] -> I, false, "Power with a non-negative exponent.", |_s, a| a[0].as_int().pow(a[1].as_int())?);
    add!(r, "-", [I] -> I, false, "Negation.", |_s, a| -a[0].as_int());
    add!(r, "abs", [I] -> I, false, "Absolute value.", |_s, a| a[0].as_int().abs());
    add!(r, "==", [I, I] -> I, false, "Equality.", |_s, a| boolean(a[0].as_int() == a[1].as_int()));
    add!(r, "!=", [I, I] -> I, false, "Inequality.", |_s, a| boolean(a[0].as_int() != a[1].as_int()));
    add!(r, "<", [I, I] -> I, false, "Less than.", |_s, a| boolean(a[0].as_int() < a[1].as_int()));
    add!(r, ">", [I, I] -> I, false, "Greater than.", |_s, a| boolean(a[0].as_int() > a[1].as_int()));
    add!(r, "<=", [I, I] -> I, false, "Less than or equal.", |_s, a| boolean(a[0].as_int() <= a[1].as_int()));
    add!(r, ">=", [I, I] -> I, false, "Greater than or equal.", |_s, a| boolean(a[0].as_int() >= a[1].as_int()));
    add!(r, "factor", [I] -> T, false, "Prime factorisation, as text.", |_s, a| {
        let f = a[0].as_int().factor();
        let parts: Vec<String> = f.iter().map(|(p, k)| if *k == 1 { p.to_string() } else { format!("{p}^{k}") }).collect();
        let sign = if a[0].as_int().is_negative() { "-" } else { "" };
        format!("{sign}{}", if parts.is_empty() { a[0].as_int().abs().to_string() } else { parts.join("*") })
    });
}

fn vectors_and_matrices(r: &mut Registry) {
    r.set_category("Vectors and matrices");
    // vectors
    add!(r, "+", [V, V] -> V, false, "Sum of vectors.", |_s, a| entry::add_vec(a[0].as_vec(), a[1].as_vec())?);
    add!(r, "-", [V, V] -> V, false, "Difference of vectors.", |_s, a| entry::sub_vec(a[0].as_vec(), a[1].as_vec())?);
    add!(r, "-", [V] -> V, false, "Negated vector.", |_s, a| entry::neg_vec(a[0].as_vec())?);
    add!(r, "*", [I, V] -> V, false, "Scalar multiple of a vector.", |_s, a| entry::scale_vec(a[0].as_entry()?, a[1].as_vec())?);
    add!(r, "*", [V, V] -> I, false, "Inner product of vectors.", |_s, a| int(entry::inner(a[0].as_vec(), a[1].as_vec())?));
    add!(r, "/", [V, I] -> V, false, "Component-wise quotient.", |_s, a| entry::div_vec(a[0].as_vec(), a[1].as_entry()?)?);
    add!(r, "%", [V, I] -> V, false, "Component-wise remainder.", |_s, a| entry::mod_vec(a[0].as_vec(), a[1].as_entry()?)?);
    add!(r, "^", [V, V] -> V, false, "Concatenation of vectors.", |_s, a| [a[0].as_vec(), a[1].as_vec()].concat());
    add!(r, "==", [V, V] -> I, false, "Equality.", |_s, a| boolean(a[0] == a[1]));
    add!(r, "!=", [V, V] -> I, false, "Inequality.", |_s, a| boolean(a[0] != a[1]));
    add!(r, "reverse", [V] -> V, false, "The vector in reverse order (LiE's !v).", |_s, a| entry::reverse_vec(a[0].as_vec()));
    add!(r, "size", [V] -> I, false, "Number of components.", |_s, a| int(a[0].as_vec().len() as Entry));
    add!(r, "gcd", [V] -> I, false, "Greatest common divisor of the components.", |_s, a| int(entry::gcd_vec(a[0].as_vec())?));
    add!(r, "null", [I] -> V, false, "Zero vector of size n.", |_s, a| vec![0; a[0].as_usize()?]);
    add!(r, "all_one", [I] -> V, false, "Vector of n ones.", |_s, a| vec![1; a[0].as_usize()?]);
    add!(r, "id", [I, I] -> V, false, "The i-th unit vector of size n (0-based).", |_s, a| {
        let n = a[0].as_usize()?;
        entry::unit_vec(n, check_index(a[1].as_entry()?, n, "vector")?)
    });
    add!(r, "sort", [V] -> V, false, "Components sorted in decreasing order.", |_s, a| ordering::sort_vec(a[0].as_vec()));
    // matrices
    add!(r, "+", [M, M] -> M, false, "Sum of matrices.", |_s, a| a[0].as_mat().add(a[1].as_mat())?);
    add!(r, "-", [M, M] -> M, false, "Difference of matrices.", |_s, a| a[0].as_mat().sub(a[1].as_mat())?);
    add!(r, "-", [M] -> M, false, "Negated matrix.", |_s, a| a[0].as_mat().neg()?);
    add!(r, "+", [M, V] -> M, false, "Matrix with the vector appended as last row.", |_s, a| {
        let mut m = a[0].as_mat().clone();
        if m.rows() == 0 && m.cols() == 0 {
            m = Matrix::zero(0, a[1].as_vec().len());
        }
        m.push_row(a[1].as_vec())?;
        m
    });
    add!(r, "*", [I, M] -> M, false, "Scalar multiple of a matrix.", |_s, a| a[1].as_mat().scale(a[0].as_entry()?)?);
    add!(r, "*", [M, M] -> M, false, "Matrix product.", |_s, a| a[0].as_mat().mul(a[1].as_mat())?);
    add!(r, "*", [M, V] -> V, false, "Matrix times column vector.", |_s, a| a[0].as_mat().mul_vec(a[1].as_vec())?);
    add!(r, "*", [V, M] -> V, false, "Row vector times matrix.", |_s, a| a[1].as_mat().vec_mul(a[0].as_vec())?);
    add!(r, "/", [M, I] -> M, false, "Entry-wise quotient.", |_s, a| a[0].as_mat().div_entry(a[1].as_entry()?)?);
    add!(r, "%", [M, I] -> M, false, "Entry-wise remainder.", |_s, a| a[0].as_mat().mod_entry(a[1].as_entry()?)?);
    add!(r, "^", [M, I] -> M, false, "Power of a square matrix.", |_s, a| a[0].as_mat().pow(a[1].as_int())?);
    add!(r, "^", [M, M] -> M, false, "Rows of the second matrix appended to the first.", |_s, a| {
        let (x, y) = (a[0].as_mat(), a[1].as_mat());
        if x.rows() == 0 { y.clone() } else if y.rows() == 0 { x.clone() } else { x.append_rows(y)? }
    });
    add!(r, "==", [M, M] -> I, false, "Equality.", |_s, a| boolean(a[0] == a[1]));
    add!(r, "!=", [M, M] -> I, false, "Inequality.", |_s, a| boolean(a[0] != a[1]));
    add!(r, "|", [M, V] -> I, false, "Index (0-based) of the first row equal to v, or -1.", |_s, a| {
        int(a[0].as_mat().find_row(a[1].as_vec()).map_or(-1, |i| i as Entry))
    });
    add!(r, "transpose", [M] -> M, false, "Transposed matrix (LiE's *m).", |_s, a| a[0].as_mat().transpose());
    add!(r, "n_rows", [M] -> I, false, "Number of rows.", |_s, a| int(a[0].as_mat().rows() as Entry));
    add!(r, "n_cols", [M] -> I, false, "Number of columns.", |_s, a| int(a[0].as_mat().cols() as Entry));
    add!(r, "null", [I, I] -> M, false, "Zero matrix with r rows and c columns.", |_s, a| Matrix::zero(a[0].as_usize()?, a[1].as_usize()?));
    add!(r, "all_one", [I, I] -> M, false, "Matrix of ones.", |_s, a| Matrix::all_one(a[0].as_usize()?, a[1].as_usize()?));
    add!(r, "id", [I] -> M, false, "Identity matrix of size n.", |_s, a| Matrix::identity(a[0].as_usize()?));
    add!(r, "diag", [M] -> V, false, "The diagonal.", |_s, a| a[0].as_mat().diag());
    add!(r, "mat_vec", [V, I] -> M, false, "Cut a vector into rows of length n.", |_s, a| Matrix::from_vec_rows(a[0].as_vec(), a[1].as_usize()?)?);
    add!(r, "vec_mat", [M] -> V, false, "The entries of a matrix, row by row.", |_s, a| a[0].as_mat().as_flat().to_vec());
    add!(r, "block_mat", [M, M] -> M, false, "Block diagonal matrix.", |_s, a| Matrix::block_diag(a[0].as_mat(), a[1].as_mat()));
    add!(r, "sort", [M] -> M, false, "Rows sorted (lexicographically increasing, LiE's default).", |_s, a| ordering::sort_rows(a[0].as_mat(), &Order::LexIncr));
    add!(r, "unique", [M] -> M, false, "Rows sorted with duplicates removed.", |_s, a| ordering::unique_rows(a[0].as_mat(), &Order::LexIncr));
    add!(r, "det", [M] -> I, false, "Determinant of a square matrix.", |_s, a| a[0].as_mat().det()?);
}

fn polynomials(r: &mut Registry) {
    r.set_category("Polynomials");
    add!(r, "X", [V] -> P, false, "The monomial 1X[v].", |_s, a| Poly::x(a[0].as_vec()));
    add!(r, "X", [I, V] -> P, false, "The term cX[v].", |_s, a| Poly::monomial(a[0].as_int().clone(), a[1].as_vec()));
    add!(r, "X", [M] -> P, false, "Sum of the monomials of the rows.", |_s, a| poly_of_rows(a[0].as_mat(), &Integer::ONE));
    add!(r, "X", [I, M] -> P, false, "Sum of the rows, each with coefficient c.", |_s, a| poly_of_rows(a[1].as_mat(), a[0].as_int()));
    add!(r, "polynom", [M] -> P, false, "Sum of the monomials of the rows.", |_s, a| poly_of_rows(a[0].as_mat(), &Integer::ONE));
    add!(r, "poly_null", [I] -> P, false, "Zero polynomial in n variables.", |_s, a| Poly::zero(a[0].as_usize()?));
    add!(r, "poly_one", [I] -> P, false, "Constant 1 in n variables.", |_s, a| Poly::one(a[0].as_usize()?));
    add!(r, "support", [P] -> M, false, "Matrix of the exponents.", |_s, a| a[0].as_pol().support());
    add!(r, "n_vars", [P] -> I, false, "Number of variables.", |_s, a| int(a[0].as_pol().nvars() as Entry));
    add!(r, "length", [P] -> I, false, "Number of terms.", |_s, a| int(a[0].as_pol().len() as Entry));
    add!(r, "degree", [P] -> I, false, "Maximal total degree of a term.", |_s, a| int(a[0].as_pol().degree()?));
    add!(r, "coef", [P, I] -> I, false, "Coefficient of term i (0-based).", |_s, a| {
        let p = a[0].as_pol();
        p.coef(check_index(a[1].as_entry()?, p.len(), "polynomial")?).clone()
    });
    add!(r, "expon", [P, I] -> V, false, "Exponent of term i (0-based).", |_s, a| {
        let p = a[0].as_pol();
        p.exponent(check_index(a[1].as_entry()?, p.len(), "polynomial")?).to_vec()
    });
    add!(r, "|", [P, V] -> I, false, "Coefficient of X[v].", |_s, a| a[0].as_pol().coef_of(a[1].as_vec())?);
    add!(r, "+", [P, P] -> P, false, "Sum of polynomials.", |_s, a| a[0].as_pol().add(a[1].as_pol())?);
    add!(r, "-", [P, P] -> P, false, "Difference of polynomials.", |_s, a| a[0].as_pol().sub(a[1].as_pol())?);
    add!(r, "-", [P] -> P, false, "Negated polynomial.", |_s, a| a[0].as_pol().neg());
    add!(r, "*", [I, P] -> P, false, "Polynomial with coefficients multiplied by c.", |_s, a| a[1].as_pol().scale(a[0].as_int()));
    add!(r, "*", [P, I] -> P, false, "Polynomial with exponents multiplied by k (as in LiE).", |_s, a| a[0].as_pol().scale_exponents(a[1].as_entry()?)?);
    add!(r, "*", [P, P] -> P, false, "Product of polynomials.", |_s, a| a[0].as_pol().mul(a[1].as_pol())?);
    add!(r, "*", [P, M] -> P, false, "Exponents multiplied by a matrix (change of variables).", |_s, a| a[0].as_pol().mul_matrix(a[1].as_mat())?);
    add!(r, "/", [P, I] -> P, false, "Coefficients divided by n.", |_s, a| a[0].as_pol().div_integer(a[1].as_int())?);
    add!(r, "/", [P, V] -> P, false, "Exponents divided component-wise.", |_s, a| a[0].as_pol().div_exponents(a[1].as_vec())?);
    add!(r, "%", [P, I] -> P, false, "Coefficients modulo n.", |_s, a| a[0].as_pol().mod_integer(a[1].as_int())?);
    add!(r, "%", [P, V] -> P, false, "Exponents modulo v component-wise.", |_s, a| a[0].as_pol().mod_exponents(a[1].as_vec())?);
    add!(r, "^", [P, I] -> P, false, "Power of a polynomial.", |_s, a| a[0].as_pol().pow(a[1].as_int())?);
    add!(r, "^", [P, P] -> P, false, "Product in disjoint sets of variables.", |_s, a| a[0].as_pol().disjoint_mul(a[1].as_pol()));
    add!(r, "==", [P, P] -> I, false, "Equality.", |_s, a| boolean(a[0] == a[1]));
    add!(r, "!=", [P, P] -> I, false, "Inequality.", |_s, a| boolean(a[0] != a[1]));
}

fn groups(r: &mut Registry) {
    r.set_category("Groups and root systems");
    add!(r, "*", [G, G] -> G, false, "Product of groups.", |_s, a| a[0].as_grp().product(a[1].as_grp()));
    add!(r, "==", [G, G] -> I, false, "Equality.", |_s, a| boolean(a[0] == a[1]));
    add!(r, "!=", [G, G] -> I, false, "Inequality.", |_s, a| boolean(a[0] != a[1]));
    add!(r, "group", [T] -> G, false, "Group from its name, e.g. group(\"A2B3T1\").", |_s, a| a[0].as_tex().parse::<Group>()?);
    add!(r, "Lie_group", [I, I] -> G, false, "Group from type code (0=T, 1=A, ..., 7=G) and rank.", |_s, a| Group::from_code(a[0].as_entry()?, a[1].as_entry()?)?);
    add!(r, "component", [G, I] -> G, false, "Simple component i (0-based).", |_s, a| {
        let g = a[0].as_grp();
        let i = check_index(a[1].as_entry()?, g.num_components(), "group")?;
        g.select(i + 1)?
    });
    gadd!(r, "n_comp", [G] -> I, "Number of simple components.", |g, _a| int(g.num_components() as Entry));
    gadd!(r, "Lie_rank", [G] -> I, "Rank (semisimple rank plus toral dimension).", |g, _a| int(g.rank() as Entry));
    gadd!(r, "Lie_code", [G] -> V, "[type code, rank] of a simple group or torus.", |g, _a| g.lie_code()?);
    gadd!(r, "Cartan", [G] -> M, "Cartan matrix.", |g, _a| g.cartan());
    gadd!(r, "Cartan", [V, V, G] -> I, "Cartan product <v, alpha^vee> for a root alpha.", |g, a| int(g.cartan_product(a[0].as_vec(), a[1].as_vec())?));
    gadd!(r, "i_Cartan", [G] -> M, "Inverse Cartan matrix times det_Cartan.", |g, _a| g.inverse_cartan()?);
    gadd!(r, "det_Cartan", [G] -> I, "Determinant of the Cartan matrix.", |g, _a| int(g.det_cartan()?));
    gadd!(r, "exponents", [G] -> V, "Exponents of the Weyl group.", |g, _a| g.exponents());
    gadd!(r, "pos_roots", [G] -> M, "Positive roots, in root coordinates.", |g, _a| g.positive_roots());
    gadd!(r, "n_pos_roots", [G] -> I, "Number of positive roots.", |g, _a| int(g.num_positive_roots() as Entry));
    gadd!(r, "high_root", [G] -> V, "Highest root of a group with one simple component.", |g, _a| g.highest_root()?);
    gadd!(r, "dim", [G] -> I, "Dimension of the group.", |g, _a| int(g.dimension()?));
    gadd!(r, "adjoint", [G] -> P, "The adjoint representation.", |g, _a| g.adjoint()?);
    gadd!(r, "center", [G] -> M, "Generators of the centre, as toral elements [x_1..x_r, n].", |g, _a| g.center());
    gadd!(r, "diagram", [G] -> T, "The Dynkin diagram, as text.", |g, _a| g.diagram());
    gadd!(r, "inprod", [V, V, G] -> I, "Inner product of vectors in root coordinates.", |g, a| int(g.inner_product(a[0].as_vec(), a[1].as_vec())?));
    gadd!(r, "norm", [V, G] -> I, "Square norm of a vector in root coordinates.", |g, a| int(g.inner_product(a[0].as_vec(), a[0].as_vec())?));
    gadd!(r, "reflection", [V, G] -> M, "Matrix of the reflection in a root, acting on weights.", |g, a| g.reflection(a[0].as_vec())?);
}

fn weyl_groups(r: &mut Registry) {
    r.set_category("Weyl groups");
    gadd!(r, "W_order", [G] -> I, "Order of the Weyl group.", |g, _a| g.weyl_order());
    gadd!(r, "W_order", [V, G] -> I, "Order of the subgroup generated by the given simple reflections.", |g, a| g.sub_weyl_order(a[0].as_vec())?);
    gadd!(r, "dominant", [V, G] -> V, "Dominant weight in the Weyl orbit.", |g, a| g.dominant(a[0].as_vec())?);
    gadd!(r, "dominant", [M, G] -> M, "Each row made dominant.", |g, a| g.dominant_matrix(a[0].as_mat())?);
    gadd!(r, "dominant", [P, G] -> P, "Each exponent made dominant.", |g, a| g.dominant_poly(a[0].as_pol())?);
    gadd!(r, "W_action", [V, V, G] -> V, "Image of a weight under a Weyl word.", |g, a| g.w_action(a[0].as_vec(), a[1].as_vec())?);
    gadd!(r, "W_action", [M, V, G] -> M, "Images of the rows under a Weyl word.", |g, a| g.w_action_matrix(a[0].as_mat(), a[1].as_vec())?);
    gadd!(r, "W_action", [P, V, G] -> P, "Images of the exponents under a Weyl word.", |g, a| g.w_action_poly(a[0].as_pol(), a[1].as_vec())?);
    gadd!(r, "W_action", [V, G] -> M, "Matrix of a Weyl word acting on weights.", |g, a| g.weyl_matrix(a[0].as_vec())?);
    gadd!(r, "W_rt_action", [V, V, G] -> V, "Image of a root under a Weyl word.", |g, a| g.w_rt_action(a[0].as_vec(), a[1].as_vec())?);
    gadd!(r, "W_rt_action", [M, V, G] -> M, "Images of roots under a Weyl word.", |g, a| g.w_rt_action_matrix(a[0].as_mat(), a[1].as_vec())?);
    gadd!(r, "W_rt_action", [V, G] -> M, "Matrix of a Weyl word acting on roots.", |g, a| g.weyl_root_matrix(a[0].as_vec())?);
    gadd!(r, "W_word", [V, G] -> V, "Reduced word w with lambda*w dominant.", |g, a| g.weyl_word(a[0].as_vec())?);
    gadd!(r, "W_word", [M, G] -> V, "Word of the Weyl group element with this matrix.", |g, a| g.weyl_word_of_matrix(a[0].as_mat())?);
    gadd!(r, "length", [V, G] -> I, "Length of a Weyl group element.", |g, a| int(g.length(a[0].as_vec())? as Entry));
    gadd!(r, "long_word", [G] -> V, "Reduced word of the longest element.", |g, _a| g.long_word()?);
    gadd!(r, "canonical", [V, G] -> V, "Lexicographically first reduced word.", |g, a| g.canonical(a[0].as_vec())?);
    gadd!(r, "canonical", [M, G] -> M, "Canonical words of the rows, padded with zeros.", |g, a| g.canonical_matrix(a[0].as_mat())?);
    gadd!(r, "reduce", [V, G] -> V, "A reduced word for the same element.", |g, a| g.reduce(a[0].as_vec())?);
    gadd!(r, "l_reduce", [V, V, G] -> V, "Minimal representative of W_L w.", |g, a| g.l_reduce(a[0].as_vec(), a[1].as_vec())?);
    gadd!(r, "r_reduce", [V, V, G] -> V, "Minimal representative of w W_R.", |g, a| g.r_reduce(a[0].as_vec(), a[1].as_vec())?);
    gadd!(r, "lr_reduce", [V, V, V, G] -> V, "Minimal representative of W_L w W_R.", |g, a| g.lr_reduce(a[0].as_vec(), a[1].as_vec(), a[2].as_vec())?);
    gadd!(r, "filter_dom", [M, G] -> M, "Rows that are dominant.", |g, a| g.filter_dominant_matrix(a[0].as_mat())?);
    gadd!(r, "filter_dom", [P, G] -> P, "Terms with dominant exponents.", |g, a| g.filter_dominant_poly(a[0].as_pol())?);
    gadd!(r, "W_orbit", [V, G] -> M, "Weyl orbit of a weight.", |g, a| g.weyl_orbit(a[0].as_vec())?);
    gadd!(r, "W_orbit", [P, G] -> P, "Sum of the Weyl orbits of the terms.", |g, a| g.weyl_orbit_poly(a[0].as_pol())?);
    gadd!(r, "W_orbit_graph", [V, G] -> M, "Orbit graph: images (0-based) under each simple reflection.", |g, a| g.weyl_orbit_graph(a[0].as_vec())?);
    gadd!(r, "W_orbit_size", [V, G] -> I, "Size of the Weyl orbit.", |g, a| g.orbit_size(a[0].as_vec())?);
    gadd!(r, "W_rt_orbit", [V, G] -> M, "Weyl orbit of a root.", |g, a| g.weyl_root_orbit(a[0].as_vec())?);
    add!(r, "orbit", [V, M] -> M, false, "Orbit under the matrices stacked in m (at most 1000 elements).", |_s, a| weyl::orbit(1000, a[0].as_vec(), a[1].as_mat())?);
    add!(r, "orbit", [I, V, M] -> M, false, "Orbit with a given size limit.", |_s, a| weyl::orbit(a[0].as_usize()?, a[1].as_vec(), a[2].as_mat())?);
    gadd!(r, "Bruhat_leq", [V, V, G] -> I, "Whether v <= w in the Bruhat order.", |g, a| boolean(coxeter::bruhat_leq(g, a[0].as_vec(), a[1].as_vec())?));
    gadd!(r, "Bruhat_desc", [V, G] -> M, "Elements covered by w in the Bruhat order.", |g, a| coxeter::bruhat_desc(g, a[0].as_vec())?);
    gadd!(r, "Bruhat_desc", [V, V, G] -> M, "Elements covered by w and above v.", |g, a| coxeter::bruhat_desc_rel(g, a[0].as_vec(), a[1].as_vec())?);
    gadd!(r, "R_poly", [V, V, G] -> P, "R-polynomial R_{x,y}(q).", |g, a| coxeter::r_poly(g, a[0].as_vec(), a[1].as_vec())?);
    gadd!(r, "KL_poly", [V, V, G] -> P, "Kazhdan-Lusztig polynomial P_{x,y}(q).", |g, a| coxeter::kl_poly(g, a[0].as_vec(), a[1].as_vec())?);
}

fn representations(r: &mut Registry) {
    r.set_category("Representations");
    gadd!(r, "dim", [V, G] -> I, "Dimension of the irreducible module.", |g, a| rep::dim(g, a[0].as_vec())?);
    gadd!(r, "dim", [P, G] -> I, "Dimension of a virtual module.", |g, a| rep::dim_poly(g, a[0].as_pol())?);
    gadd!(r, "dom_weights", [V, G] -> M, "Dominant weights of the irreducible module.", |g, a| rep::dom_weights(g, a[0].as_vec())?);
    gadd!(r, "dom_char", [V, G] -> P, "Dominant character (Freudenthal).", |g, a| rep::dom_char(g, a[0].as_vec())?);
    gadd!(r, "dom_char", [P, G] -> P, "Dominant character of a virtual module.", |g, a| rep::dom_char_poly(g, a[0].as_pol())?);
    gadd!(r, "dom_char", [V, V, G] -> I, "Multiplicity of a weight in an irreducible module.", |g, a| rep::dom_char_mult(g, a[0].as_vec(), a[1].as_vec())?);
    gadd!(r, "dom_char", [P, V, G] -> I, "Multiplicity of a weight in a virtual module.", |g, a| rep::dom_char_poly_mult(g, a[0].as_pol(), a[1].as_vec())?);
    gadd!(r, "decomp", [P, G] -> P, "Decomposition of a dominant character into irreducibles.", |g, a| rep::decomp(g, a[0].as_pol())?);
    gadd!(r, "v_decomp", [P, G] -> P, "Virtual module whose character is the sum of the Weyl orbits.", |g, a| rep::v_decomp(g, a[0].as_pol())?);
    gadd!(r, "v_decomp", [V, G] -> P, "Virtual module for the Weyl orbit of a weight.", |g, a| rep::v_decomp(g, &Poly::x(a[0].as_vec()))?);
    gadd!(r, "alt_dom", [P, G] -> P, "Alternating dominant representatives (dot action).", |g, a| rep::alt_dom(g, a[0].as_pol())?);
    gadd!(r, "alt_dom", [V, G] -> P, "alt_dom of a single weight.", |g, a| rep::alt_dom(g, &Poly::x(a[0].as_vec()))?);
    gadd!(r, "alt_dom", [P, V, G] -> P, "Dot reflections along a Weyl word.", |g, a| rep::alt_dom_word(g, a[0].as_pol(), a[1].as_vec())?);
    gadd!(r, "alt_dom", [V, V, G] -> P, "Dot reflections of a weight along a Weyl word.", |g, a| rep::alt_dom_word(g, &Poly::x(a[0].as_vec()), a[1].as_vec())?);
    gadd!(r, "alt_W_sum", [P, G] -> P, "Alternating sum over the Weyl group.", |g, a| rep::alt_w_sum(g, a[0].as_pol())?);
    gadd!(r, "alt_W_sum", [V, G] -> P, "Alternating sum over the Weyl group.", |g, a| rep::alt_w_sum(g, &Poly::x(a[0].as_vec()))?);
    gadd!(r, "Demazure", [P, V, G] -> P, "Demazure character along a Weyl word.", |g, a| rep::demazure(g, a[0].as_pol(), Some(a[1].as_vec()))?);
    gadd!(r, "Demazure", [V, V, G] -> P, "Demazure character along a Weyl word.", |g, a| rep::demazure(g, &Poly::x(a[0].as_vec()), Some(a[1].as_vec()))?);
    gadd!(r, "Demazure", [P, G] -> P, "Demazure character along the longest word.", |g, a| rep::demazure(g, a[0].as_pol(), None)?);
    gadd!(r, "Demazure", [V, G] -> P, "Demazure character along the longest word.", |g, a| rep::demazure(g, &Poly::x(a[0].as_vec()), None)?);
    gadd!(r, "tensor", [V, V, G] -> P, "Tensor product of irreducibles.", |g, a| rep::tensor(g, &Poly::x(a[0].as_vec()), &Poly::x(a[1].as_vec()))?);
    gadd!(r, "tensor", [P, P, G] -> P, "Tensor product of modules.", |g, a| rep::tensor(g, a[0].as_pol(), a[1].as_pol())?);
    gadd!(r, "tensor", [V, V, V, G] -> I, "Multiplicity of nu in the tensor product.", |g, a| rep::tensor_coef(g, &Poly::x(a[0].as_vec()), &Poly::x(a[1].as_vec()), a[2].as_vec())?);
    gadd!(r, "tensor", [P, P, V, G] -> I, "Multiplicity of nu in the tensor product.", |g, a| rep::tensor_coef(g, a[0].as_pol(), a[1].as_pol(), a[2].as_vec())?);
    gadd!(r, "p_tensor", [I, V, G] -> P, "n-th tensor power.", |g, a| rep::p_tensor(g, a[0].as_entry()?, &Poly::x(a[1].as_vec()))?);
    gadd!(r, "p_tensor", [I, P, G] -> P, "n-th tensor power.", |g, a| rep::p_tensor(g, a[0].as_entry()?, a[1].as_pol())?);
    gadd!(r, "contragr", [V, G] -> V, "Highest weight of the dual module.", |g, a| rep::contragr(g, a[0].as_vec())?);
    gadd!(r, "contragr", [P, G] -> P, "Dual module.", |g, a| rep::contragr_poly(g, a[0].as_pol())?);
    gadd!(r, "Adams", [I, V, G] -> P, "Adams operation psi^n.", |g, a| rep::adams(g, a[0].as_entry()?, &Poly::x(a[1].as_vec()))?);
    gadd!(r, "Adams", [I, P, G] -> P, "Adams operation psi^n.", |g, a| rep::adams(g, a[0].as_entry()?, a[1].as_pol())?);
    gadd!(r, "sym_tensor", [I, V, G] -> P, "n-th symmetric power.", |g, a| rep::sym_alt_tensor(g, false, a[0].as_entry()?, &Poly::x(a[1].as_vec()))?);
    gadd!(r, "sym_tensor", [I, P, G] -> P, "n-th symmetric power.", |g, a| rep::sym_alt_tensor(g, false, a[0].as_entry()?, a[1].as_pol())?);
    gadd!(r, "alt_tensor", [I, V, G] -> P, "n-th exterior power.", |g, a| rep::sym_alt_tensor(g, true, a[0].as_entry()?, &Poly::x(a[1].as_vec()))?);
    gadd!(r, "alt_tensor", [I, P, G] -> P, "n-th exterior power.", |g, a| rep::sym_alt_tensor(g, true, a[0].as_entry()?, a[1].as_pol())?);
    gadd!(r, "plethysm", [V, V, G] -> P, "Plethysm S^lambda of an irreducible.", |g, a| rep::plethysm(g, a[0].as_vec(), &Poly::x(a[1].as_vec()))?);
    gadd!(r, "plethysm", [V, P, G] -> P, "Plethysm S^lambda of a module.", |g, a| rep::plethysm(g, a[0].as_vec(), a[1].as_pol())?);
    gadd!(r, "branch", [V, G, M, G] -> P, "Restriction of an irreducible to a subgroup h via a restriction matrix.", |g, a| rep::branch(g, a[0].as_vec(), a[1].as_grp(), a[2].as_mat())?);
    gadd!(r, "branch", [P, G, M, G] -> P, "Restriction of a module to a subgroup.", |g, a| rep::branch_poly(g, a[0].as_pol(), a[1].as_grp(), a[2].as_mat())?);
    gadd!(r, "collect", [P, G, M, G] -> P, "Inverse of branching, with an inverse restriction matrix.", |g, a| rep::collect(g, a[0].as_pol(), a[1].as_grp(), a[2].as_mat(), 1)?);
    gadd!(r, "collect", [P, G, M, I, G] -> P, "Inverse of branching, with a denominator.", |g, a| rep::collect(g, a[0].as_pol(), a[1].as_grp(), a[2].as_mat(), a[3].as_entry()?)?);
    gadd!(r, "spectrum", [V, V, G] -> P, "Eigenvalue multiplicities of a toral element of finite order.", |g, a| rep::spectrum(g, &Poly::x(a[0].as_vec()), a[1].as_vec())?);
    gadd!(r, "spectrum", [P, V, G] -> P, "Eigenvalue multiplicities of a toral element of finite order.", |g, a| rep::spectrum(g, a[0].as_pol(), a[1].as_vec())?);
}

fn symmetric_groups(r: &mut Registry) {
    r.set_category("Symmetric groups");
    add!(r, "partitions", [I] -> M, false, "All partitions of n.", |_s, a| symmetric::partitions(a[0].as_entry()?)?);
    add!(r, "next_part", [V] -> V, false, "Next partition (decreasing lexicographic order).", |_s, a| symmetric::next_part(a[0].as_vec())?);
    add!(r, "trans_part", [V] -> V, false, "Transposed partition.", |_s, a| {
        symmetric::check_part(a[0].as_vec())?;
        symmetric::transpose_partition(a[0].as_vec())
    });
    add!(r, "sign_part", [V] -> I, false, "Sign of permutations of this cycle type.", |_s, a| int(symmetric::sign_part(a[0].as_vec())?));
    add!(r, "class_ord", [V] -> I, false, "Size of the conjugacy class of this cycle type.", |_s, a| symmetric::class_order(a[0].as_vec())?);
    add!(r, "tableaux", [V] -> M, false, "All standard tableaux of shape lambda.", |_s, a| symmetric::tableaux(a[0].as_vec())?);
    add!(r, "next_tabl", [V] -> V, false, "Next standard tableau of the same shape.", |_s, a| symmetric::next_tableau(a[0].as_vec())?);
    add!(r, "n_tabl", [V] -> I, false, "Number of standard tableaux of shape lambda.", |_s, a| symmetric::n_tableaux(a[0].as_vec())?);
    add!(r, "shape", [V] -> V, false, "Shape of a tableau.", |_s, a| symmetric::shape(a[0].as_vec())?);
    add!(r, "print_tab", [V] -> T, false, "A tableau drawn as text.", |_s, a| symmetric::print_tableau(a[0].as_vec())?);
    add!(r, "next_perm", [V] -> V, false, "Next permutation in lexicographic order.", |_s, a| symmetric::next_perm(a[0].as_vec()));
    add!(r, "sym_orbit", [V] -> M, false, "All distinct permutations of the entries.", |_s, a| symmetric::permutations(a[0].as_vec()));
    add!(r, "RS", [V] -> M, false, "Robinson-Schensted: permutation to tableaux [P;Q].", |_s, a| symmetric::rs_tableaux(a[0].as_vec())?);
    add!(r, "RS", [V, V] -> V, false, "Robinson-Schensted: tableaux P, Q to permutation.", |_s, a| symmetric::rs_permutation(a[0].as_vec(), a[1].as_vec())?);
    add!(r, "sym_char", [V] -> P, false, "Irreducible character of S_n over cycle types.", |_s, a| symmetric::mn_char(a[0].as_vec())?);
    add!(r, "sym_char", [V, V] -> I, false, "Character value chi^lambda(mu).", |_s, a| symmetric::mn_char_value(a[0].as_vec(), a[1].as_vec())?);
    add!(r, "LR_tensor", [V, V] -> P, false, "Littlewood-Richardson product of partitions.", |_s, a| symmetric::lr_tensor(a[0].as_vec(), a[1].as_vec())?);
    add!(r, "LR_tensor", [P, P] -> P, false, "Littlewood-Richardson product.", |_s, a| symmetric::lr_tensor_poly(a[0].as_pol(), a[1].as_pol())?);
    add!(r, "from_part", [V] -> V, false, "Partition to A_{n-1} weight.", |_s, a| symmetric::from_part(a[0].as_vec())?);
    add!(r, "from_part", [M] -> M, false, "Partitions to weights.", |_s, a| symmetric::from_part_matrix(a[0].as_mat())?);
    add!(r, "from_part", [P] -> P, false, "Partitions to weights.", |_s, a| symmetric::from_part_poly(a[0].as_pol())?);
    add!(r, "to_part", [V] -> V, false, "A_{n-1} weight to partition.", |_s, a| symmetric::to_part(a[0].as_vec())?);
    add!(r, "to_part", [M] -> M, false, "Weights to partitions.", |_s, a| symmetric::to_part_matrix(a[0].as_mat())?);
    add!(r, "to_part", [P] -> P, false, "Weights to partitions.", |_s, a| symmetric::to_part_poly(a[0].as_pol())?);
}

fn subgroup_functions(r: &mut Registry) {
    r.set_category("Subgroups");
    gadd!(r, "fundam", [M, G] -> M, "Fundamental roots of the generated root subsystem.", |g, a| subgroups::fundamental_roots(g, a[0].as_mat())?);
    gadd!(r, "closure", [M, G] -> M, "Fundamental roots of the generated closed subsystem.", |g, a| subgroups::closure(g, a[0].as_mat())?);
    gadd!(r, "Cartan_type", [M, G] -> G, "Type of the subgroup generated by roots and the torus.", |g, a| subgroups::cartan_type(g, a[0].as_mat())?);
    gadd!(r, "res_mat", [M, G] -> M, "Restriction matrix to the subgroup generated by independent roots.", |g, a| subgroups::res_mat(g, a[0].as_mat())?);
    gadd!(r, "cent_roots", [V, G] -> M, "Positive roots centralising a toral element.", |g, a| subgroups::cent_roots(g, &row(a[0].as_vec())?)?);
    gadd!(r, "cent_roots", [M, G] -> M, "Positive roots centralising toral elements.", |g, a| subgroups::cent_roots(g, a[0].as_mat())?);
    gadd!(r, "centr_type", [V, G] -> G, "Type of the centraliser of a toral element.", |g, a| subgroups::centr_type(g, &row(a[0].as_vec())?)?);
    gadd!(r, "centr_type", [M, G] -> G, "Type of the centraliser of toral elements.", |g, a| subgroups::centr_type(g, a[0].as_mat())?);
    add!(r, "max_sub", [G] -> T, false, "Maximal subgroups (comma separated).", |_s, a| {
        subgroups::max_subgroups(a[0].as_grp())?.iter().map(|h| h.to_string()).collect::<Vec<_>>().join(",")
    });
    add!(r, "max_sub", [G, I] -> G, false, "Maximal subgroup number i (0-based).", |_s, a| {
        let list = subgroups::max_subgroups(a[0].as_grp())?;
        list[check_index(a[1].as_entry()?, list.len(), "subgroup list")?].clone()
    });
    add!(r, "res_mat", [G, G] -> M, false, "Restriction matrix from g to its maximal subgroup h: res_mat(h,g).", |_s, a| subgroups::max_sub_res_mat(a[1].as_grp(), a[0].as_grp(), 1)?);
    add!(r, "res_mat", [G, I, G] -> M, false, "Restriction matrix to the k-th (0-based) maximal subgroup of type h.", |_s, a| {
        subgroups::max_sub_res_mat(a[2].as_grp(), a[0].as_grp(), a[1].as_usize()? + 1)?
    });
}

/// Largest dimension for which `rep_matrices` builds a representation.
pub const MAX_REP_DIM: usize = 50_000;
/// Largest dimension for which single matrices are returned densely.
pub const MAX_DENSE_DIM: usize = 2_000;

fn dense(rep: &Representation, m: &SparseMatrix) -> Result<Matrix> {
    if rep.dim() > MAX_DENSE_DIM {
        return Err(LieError::InvalidArgument(format!(
            "The representation has dimension {}; matrices larger than {MAX_DENSE_DIM}x{MAX_DENSE_DIM} are only available as entries(V, \"e1\").",
            rep.dim()
        )));
    }
    Ok(m.to_dense())
}

/// A generator index, 1-based like the nodes of the Dynkin diagram.
pub(crate) fn generator(i: Entry, n: usize) -> Result<usize> {
    if i < 1 || i as usize > n {
        return Err(LieError::InvalidArgument(format!("Generator {i} out of range 1..{n}.")));
    }
    Ok(i as usize - 1)
}

/// The generator of a representation named like "e1", "f2", "h3"
/// (1-based, like the Dynkin nodes).
pub fn named_generator(rep: &Representation, name: &str) -> Result<SparseMatrix> {
    let bad = || LieError::InvalidArgument(format!("Unknown generator {name:?}: use e1, f1, h1, ...."));
    let (kind, num) = name.trim().split_at_checked(1).ok_or_else(bad)?;
    let i: Entry = num.parse().map_err(|_| bad())?;
    let (s, r) = (rep.group().ss_rank(), rep.group().rank());
    match kind {
        "e" => Ok(rep.e(generator(i, s)?)?.clone()),
        "f" => Ok(rep.f(generator(i, s)?)?.clone()),
        "h" => rep.h(generator(i, r)?),
        _ => Err(bad()),
    }
}

/// Non-zero entries as rows `[row, column, value]` (0-based positions).
pub(crate) fn entries(m: &SparseMatrix) -> Result<Matrix> {
    let rows: Vec<Vec<Entry>> = m.triples().map(|(i, j, x)| vec![i as Entry, j as Entry, x]).collect();
    Matrix::from_rows_with_cols(3, &rows)
}

/// How each basis vector was built, one line per vector.
pub fn basis_text(rep: &Representation) -> String {
    let mut out = String::new();
    for (v, w) in rep.weights().iter().enumerate() {
        let how = match rep.provenance(v) {
            _ if v == 0 => "highest weight vector".to_string(),
            Some(p) if p.power == 1 => format!("f{} v{}", p.generator + 1, p.from),
            Some(p) => format!("f{}^({}) v{}", p.generator + 1, p.power, p.from),
            None => "lattice basis vector".to_string(),
        };
        out.push_str(&format!("v{v}  {}  {how}\n", elie::matrix::vec_to_string(w)));
    }
    out.pop();
    out
}

fn representation_matrices(r: &mut Registry) {
    r.set_category("Representation matrices");
    gadd!(r, "rep_matrices", [V, G] -> R, "The irreducible representation with this highest weight, as integer matrices.", |g, a| {
        let lambda = a[0].as_vec();
        g.check_weight(lambda)?;
        g.check_dominant(lambda)?;
        let d = rep::dim(g, lambda)?;
        if d > Integer::from(MAX_REP_DIM) {
            return Err(LieError::InvalidArgument(format!("The representation has dimension {d}; the limit is {MAX_REP_DIM}.")));
        }
        Representation::new(g, lambda)?
    });
    add!(r, "e", [R, I] -> M, false, "Matrix of the generator e_i (i = 1..rank, as the Dynkin nodes).", |_s, a| {
        let v = a[0].as_rep();
        dense(v, v.e(generator(a[1].as_entry()?, v.group().ss_rank())?)?)?
    });
    add!(r, "f", [R, I] -> M, false, "Matrix of the generator f_i (i = 1..rank).", |_s, a| {
        let v = a[0].as_rep();
        dense(v, v.f(generator(a[1].as_entry()?, v.group().ss_rank())?)?)?
    });
    add!(r, "h", [R, I] -> M, false, "Matrix of h_i (diagonal; i = 1..rank, toral coordinates included).", |_s, a| {
        let v = a[0].as_rep();
        dense(v, &v.h(generator(a[1].as_entry()?, v.group().rank())?)?)?
    });
    add!(r, "root_matrix", [R, V] -> M, false, "Matrix of the root vector of a root (root coordinates; negative roots give f's).", |_s, a| {
        let v = a[0].as_rep();
        dense(v, &v.root_vector(a[1].as_vec())?)?
    });
    add!(r, "entries", [R, T] -> M, false, "Non-zero entries [row, column, value] of a generator named \"e1\", \"f2\", \"h1\", ...", |_s, a| {
        entries(&named_generator(a[0].as_rep(), a[1].as_tex())?)?
    });
    add!(r, "entries", [R, V] -> M, false, "Non-zero entries [row, column, value] of the root vector of a root.", |_s, a| {
        entries(&a[0].as_rep().root_vector(a[1].as_vec())?)?
    });
    add!(r, "weights", [R] -> M, false, "The weight of each basis vector, one per row.", |_s, a| {
        let w = a[0].as_rep().weights();
        Matrix::from_rows_with_cols(a[0].as_rep().group().rank(), w)?
    });
    add!(r, "basis", [R] -> T, false, "How each basis vector is obtained from the highest weight vector.", |_s, a| basis_text(a[0].as_rep()));
    add!(r, "checks", [R] -> T, false, "The relations verified after the construction.", |_s, a| {
        a[0].as_rep().checks().iter().map(|c| format!("{} {}", if c.passed { "ok  " } else { "FAIL" }, c.name)).collect::<Vec<_>>().join("\n")
    });
    add!(r, "dim", [R] -> I, false, "Dimension of the representation.", |_s, a| int(a[0].as_rep().dim() as Entry));
    add!(r, "highest_weight", [R] -> V, false, "The highest weight.", |_s, a| a[0].as_rep().highest_weight().to_vec());
    add!(r, "show_matrices", [R] -> T, false, "All generators e_i, f_i, h_i, printed as LiE matrices.", |_s, a| {
        let v = a[0].as_rep();
        let mut out = String::new();
        for (name, n) in [("e", v.group().ss_rank()), ("f", v.group().ss_rank()), ("h", v.group().rank())] {
            for i in 1..=n {
                let m = named_generator(v, &format!("{name}{i}"))?;
                out.push_str(&format!("{name}{i} =\n{}\n", crate::print::format_mat(&dense(v, &m)?)));
            }
        }
        out.pop();
        out
    });
    add!(r, "==", [R, R] -> I, false, "Equality (same group and highest weight).", |_s, a| boolean(a[0] == a[1]));
    add!(r, "!=", [R, R] -> I, false, "Inequality.", |_s, a| boolean(a[0] != a[1]));
}

/// Largest number of entries of a dense matrix built by `kron` and the
/// Clebsch–Gordan functions.
pub const MAX_DENSE_ENTRIES: usize = 4_000_000;

pub(crate) fn check_entries(rows: usize, cols: usize, what: &str) -> Result<()> {
    if rows.saturating_mul(cols) > MAX_DENSE_ENTRIES {
        return Err(LieError::InvalidArgument(format!("{what} would be a {rows}x{cols} matrix; the limit is {MAX_DENSE_ENTRIES} entries.")));
    }
    Ok(())
}

/// The irreducible representation with highest weight `nu` of the group of
/// `v`, within the size limit.
fn target(v: &Representation, nu: &[Entry]) -> Result<Representation> {
    let g = v.group();
    g.check_weight(nu)?;
    g.check_dominant(nu)?;
    if rep::dim(g, nu)? > Integer::from(MAX_REP_DIM) {
        return Err(LieError::InvalidArgument(format!("V{} has dimension above {MAX_REP_DIM}.", elie::matrix::vec_to_string(nu))));
    }
    Representation::new(g, nu)
}

fn cg_copy(v: &Representation, w: &Representation, nu: &[Entry], copy: Option<Entry>) -> Result<Matrix> {
    let t = target(v, nu)?;
    check_entries(v.dim() * w.dim(), t.dim(), "The embedding")?;
    let mut phis = clebsch::clebsch_gordan(v, w, &t)?;
    let m = phis.len();
    let k = match (copy, m) {
        (_, 0) => return Err(LieError::InvalidArgument(format!("V{} does not occur in the tensor product.", elie::matrix::vec_to_string(nu)))),
        (None, 1) => 0,
        (None, _) => return Err(LieError::InvalidArgument(format!("V{} occurs {m} times; choose a copy with clebsch_gordan(V, W, nu, k), k = 1..{m}.", elie::matrix::vec_to_string(nu)))),
        (Some(k), _) => generator(k, m).map_err(|_| LieError::InvalidArgument(format!("Copy {k} out of range 1..{m}.")))?,
    };
    Ok(phis.swap_remove(k).to_dense())
}

fn su2_args(a: &[Value]) -> Result<Vec<Entry>> {
    a.iter().map(Value::as_entry).collect()
}

fn clebsch_gordan_functions(r: &mut Registry) {
    r.set_category("Clebsch–Gordan");
    add!(r, "kron", [M, M] -> M, false, "Kronecker (tensor) product of matrices.", |_s, a| {
        let (x, y) = (a[0].as_mat(), a[1].as_mat());
        check_entries(x.rows() * y.rows(), x.cols() * y.cols(), "The Kronecker product")?;
        SparseMatrix::from_dense(x).kron(&SparseMatrix::from_dense(y))?.to_dense()
    });
    add!(r, "kernel", [M] -> M, false, "Basis of the null space {x : m x = 0}, as rows (primitive integer vectors).", |_s, a| {
        let m = a[0].as_mat();
        let rows: Vec<Vec<Integer>> = m.iter_rows().map(|r| r.iter().map(|&x| Integer::from(x)).collect()).collect();
        let k = elie::linalg::kernel(&rows, m.cols());
        let rows = k.iter().map(|v| v.iter().map(Integer::to_entry).collect::<Result<Vec<_>>>()).collect::<Result<Vec<_>>>()?;
        Matrix::from_rows_with_cols(m.cols(), &rows)?
    });
    add!(r, "highest_weight_vectors", [R, R, V] -> M, false, "Highest weight vectors of weight nu in V⊗W, one row per copy of V(nu) (basis v_a⊗w_b at a*dim(W)+b).", |_s, a| {
        let (v, w) = (a[0].as_rep(), a[1].as_rep());
        let hws = clebsch::highest_weight_vectors(v, w, a[2].as_vec())?;
        let n = v.dim() * w.dim();
        check_entries(hws.len(), n, "The result")?;
        let rows: Vec<Vec<Entry>> = hws
            .iter()
            .map(|h| {
                let mut row = vec![0; n];
                for &(i, x) in h {
                    row[i] = x;
                }
                row
            })
            .collect();
        Matrix::from_rows_with_cols(n, &rows)?
    });
    add!(r, "clebsch_gordan", [R, R, V] -> M, false, "Embedding of V(nu) into V⊗W: column k is the image of basis vector k of rep_matrices(nu).", |_s, a| {
        cg_copy(a[0].as_rep(), a[1].as_rep(), a[2].as_vec(), None)?
    });
    add!(r, "clebsch_gordan", [R, R, V, I] -> M, false, "Embedding of the k-th copy (k = 1..multiplicity) of V(nu) into V⊗W.", |_s, a| {
        cg_copy(a[0].as_rep(), a[1].as_rep(), a[2].as_vec(), Some(a[3].as_entry()?))?
    });
    add!(r, "cg_su2", [I, I, I, I, I, I] -> T, false, "<j1 m1 j2 m2|J M> for SU(2), Condon–Shortley; arguments are 2j1, 2m1, 2j2, 2m2, 2J, 2M.", |_s, a| {
        let x = su2_args(a)?;
        clebsch::su2::format(&clebsch::su2::coefficient(x[0], x[1], x[2], x[3], x[4], x[5])?)
    });
    add!(r, "cg_su2_value", [I, I, I, I, I, I] -> V, false, "The same coefficient as [sign, p, q], meaning sign·√(p/q).", |_s, a| {
        let x = su2_args(a)?;
        let c = clebsch::su2::coefficient(x[0], x[1], x[2], x[3], x[4], x[5])?;
        vec![c.sign as Entry, c.square.numer().to_entry()?, c.square.denom().to_entry()?]
    });
    add!(r, "cg_su2_table", [I, I] -> T, false, "All |J M> in terms of |j1 m1>|j2 m2> for SU(2); arguments are 2j1, 2j2.", |_s, a| {
        let (j1, j2) = (a[0].as_entry()?, a[1].as_entry()?);
        if !(0..=40).contains(&j1) || !(0..=40).contains(&j2) {
            return Err(LieError::InvalidArgument("Use 0 <= 2j <= 40.".into()));
        }
        clebsch::su2::table(j1, j2)?
    });
}

fn session(r: &mut Registry) {
    r.set_category("Session");
    r.add(Builtin {
        name: "setdefault",
        params: &[G],
        result: N,
        default_group: false,
        doc: "Set the default group, used when a group argument is omitted.",
        category: "",
        f: |s, a| {
            s.default_group = Some(a[0].as_grp().clone());
            unit()
        },
    });
    r.add(Builtin {
        name: "default",
        params: &[],
        result: G,
        default_group: false,
        doc: "The current default group.",
        category: "",
        f: |s, _a| match &s.default_group {
            Some(g) => Ok(Value::Grp(g.clone())),
            None => Err(LieError::InvalidArgument("No default group defined yet.".into())),
        },
    });
}
