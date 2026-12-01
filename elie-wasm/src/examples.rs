//! Example programs shown in the web page (tested in `lib.rs`).

/// An example program.
pub struct Example {
    pub title: &'static str,
    pub description: &'static str,
    pub code: &'static str,
}

pub const EXAMPLES: &[Example] = &[
    Example {
        title: "Dimensions",
        description: "Weyl's dimension formula for E8 representations.",
        code: "// The adjoint representation of E8 and the smallest non-trivial ones
print(`dim of adjoint: ${dim(adjoint(E8), E8)}`);
dim([1,0,0,0,0,0,0,0], E8)",
    },
    Example {
        title: "Tensor products",
        description: "Decompose a tensor product into irreducibles.",
        code: "// V(1,1) ⊗ V(1,1) for A2 (the adjoint representation squared)
tensor([1,1], [1,1], A2)",
    },
    Example {
        title: "Characters",
        description: "Dominant weights with multiplicities, and back.",
        code: "setdefault(G2);
let ch = dom_char([1,1]);   // Freudenthal's formula
print(ch);
decomp(ch)                  // recovers 1X[1,1]",
    },
    Example {
        title: "Weyl groups",
        description: "Orders, longest elements, orbits.",
        code: "setdefault(F4);
print(`|W(F4)| = ${W_order()}`);
let w = long_word();
print(`the longest element has length ${length(w)}`);
W_orbit([0,0,0,1])",
    },
    Example {
        title: "Big numbers",
        description: "Integers grow without overflowing.",
        code: "let n = W_order(E8);
print(`|W(E8)|^5 = ${n ** 5}`);
dim([5,5,5,5,5,5,5,5], E8)",
    },
    Example {
        title: "Root systems",
        description: "Cartan matrices, roots and the centre.",
        code: "let c = Cartan(E6);
print(c * i_Cartan(E6));     // 3 times the identity
print(`E6 has ${n_pos_roots(E6)} positive roots; highest root ${high_root(E6)}`);
center(E6)",
    },
    Example {
        title: "Maximal subgroups",
        description: "Branching E8 to its maximal subgroup A8.",
        code: "print(max_sub(E8));
let m = res_mat(A8, E8);     // restriction matrix from LiE's tables
branch([0,0,0,0,0,0,0,1], A8, m, E8)",
    },
    Example {
        title: "Plethysm",
        description: "Symmetric and exterior powers, plethysms.",
        code: "setdefault(A3);
print(sym_tensor(2, [1,0,0]));
print(alt_tensor(2, [1,0,0]));
plethysm([2,1], [1,0,0])",
    },
    Example {
        title: "Kazhdan–Lusztig",
        description: "KL polynomials and the Bruhat order.",
        code: "setdefault(D4);
let y = [1,2,1,3,2,1,4,2,1,3,2];
print(Bruhat_leq([1], y));
KL_poly([], y)",
    },
    Example {
        title: "Symmetric groups",
        description: "The character table of S4.",
        code: "let parts = partitions(4);
for lambda in parts {
    let row = [];
    for mu in parts { row.push(sym_char(lambda, mu)); }
    print(`${lambda}: ${row}`);
}",
    },
    Example {
        title: "Matrices of a representation",
        description: "Spin 1 of so(3) = sl(2), as integer matrices.",
        code: "// The 3-dimensional representation of A1 (highest weight [2]).
// Click the generators or the Dynkin node; try the other views.
let V = rep_matrices([2], A1);
print(V.e(1) * V.f(1) - V.f(1) * V.e(1) == V.h(1));   // [e,f] = h
V",
    },
    Example {
        title: "A weight of multiplicity two",
        description: "The adjoint representation of A2.",
        code: "// Weight [0,0] has two basis vectors; see the Basis view.
rep_matrices([1,1], A2)",
    },
    Example {
        title: "G2 in seven dimensions",
        description: "The smallest representation of G2, and a root vector.",
        code: "let V = rep_matrices([1,0], G2);
// e for the highest root 3α1+2α2, built as commutators of the e_i
print(root_matrix(V, [3,2]));
V",
    },
    Example {
        title: "E8 matrices",
        description: "The adjoint representation of E8: 248×248 integer matrices.",
        code: "let V = rep_matrices([0,0,0,0,0,0,0,1], E8);
print(checks(V));
V",
    },
    Example {
        title: "Clebsch–Gordan for SU(2)",
        description: "Spin ½ ⊗ spin 1, Condon–Shortley conventions.",
        code: "// Arguments are twice the spins: 2j1 = 1, 2j2 = 2.
print(cg_su2(1,1, 2,0, 3,1));     // <1/2 1/2; 1 0 | 3/2 1/2>
cg_su2_table(1, 2)",
    },
    Example {
        title: "Clebsch–Gordan for SU(3)",
        description: "The octet inside 3 ⊗ 3̄, as an integer matrix.",
        code: "let V = rep_matrices([1,0], A2);   // 3
let W = rep_matrices([0,1], A2);   // 3̄
print(tensor([1,0], [0,1], A2));   // 8 + 1
// Column k: the k-th basis vector of rep_matrices([1,1], A2) in the basis
// v_a ⊗ w_b (row a*3 + b). It commutes with the generators:
let P = clebsch_gordan(V, W, [1,1]);
let E = kron(e(V,1), id(3)) + kron(id(3), e(W,1));
print(E * P == P * e(rep_matrices([1,1], A2), 1));
P",
    },
    Example {
        title: "Your own functions",
        description: "Rhai functions using LiE built-ins.",
        code: "// Dimensions of the fundamental representations of a group
fn fundamental_dims(g) {
    let r = Lie_rank(g);
    let dims = [];
    for i in 0..r { dims.push(dim(id(r, i), g)); }
    dims
}
fundamental_dims(E6)",
    },
];
