//! Example programs shown in the web page (tested in `lib.rs`).

/// An example program.
pub struct Example {
    pub title: &'static str,
    /// Heading under which it is listed.
    pub category: &'static str,
    pub description: &'static str,
    pub code: &'static str,
}

pub const EXAMPLES: &[Example] = &[
    Example {
        title: "Dimensions",
        category: "Basics",
        description: "Weyl's dimension formula for E8 representations.",
        code: "// The adjoint representation of E8 and the smallest non-trivial ones
print(`dim of adjoint: ${dim(adjoint(E8), E8)}`);
dim([1,0,0,0,0,0,0,0], E8)",
    },
    Example {
        title: "Tensor products",
        category: "Basics",
        description: "Decompose a tensor product into irreducibles.",
        code: "// V(1,1) ⊗ V(1,1) for A2 (the adjoint representation squared)
tensor([1,1], [1,1], A2)",
    },
    Example {
        title: "Characters",
        category: "Basics",
        description: "Dominant weights with multiplicities, and back.",
        code: "setdefault(G2);
let ch = dom_char([1,1]);   // Freudenthal's formula
print(ch);
decomp(ch)                  // recovers 1X[1,1]",
    },
    Example {
        title: "Big numbers",
        category: "Basics",
        description: "Integers grow without overflowing.",
        code: "let n = W_order(E8);
print(`|W(E8)|^5 = ${n ** 5}`);
dim([5,5,5,5,5,5,5,5], E8)",
    },
    Example {
        title: "Dynkin diagrams",
        category: "Basics",
        description: "Every simple type, drawn with LiE's numbering.",
        code: "// Products of groups are drawn component by component;
// filled nodes are short roots.
diagram(A3B3C3D4)",
    },
    Example {
        title: "Root systems",
        category: "Groups and Weyl groups",
        description: "Cartan matrices, roots and the centre.",
        code: "let c = Cartan(E6);
print(c * i_Cartan(E6));     // 3 times the identity
print(`E6 has ${n_pos_roots(E6)} positive roots; highest root ${high_root(E6)}`);
center(E6)",
    },
    Example {
        title: "Weyl groups",
        category: "Groups and Weyl groups",
        description: "Orders, longest elements, orbits.",
        code: "setdefault(F4);
print(`|W(F4)| = ${W_order()}`);
let w = long_word();
print(`the longest element has length ${length(w)}`);
W_orbit([0,0,0,1])",
    },
    Example {
        title: "Centres",
        category: "Groups and Weyl groups",
        description: "The centre of the simply connected group.",
        code: "// Rows [x_1..x_r, n]: the element exp(2πi x/n) of the torus.
print(center(E6));      // Z/3
print(center(E8));      // trivial
center(D4)              // Z/2 × Z/2",
    },
    Example {
        title: "Kazhdan–Lusztig",
        category: "Groups and Weyl groups",
        description: "KL polynomials and the Bruhat order.",
        code: "setdefault(D4);
let y = [1,2,1,3,2,1,4,2,1,3,2];
print(Bruhat_leq([1], y));
KL_poly([], y)",
    },
    Example {
        title: "All irreducibles up to a dimension",
        category: "Representations",
        description: "Every irreducible of a group by size, with its Dynkin labels; SO(n) or spinor for types B and D.",
        code: "// Every irreducible representation of g up to dimension D, smallest
// first. An irreducible is given by its highest weight in Dynkin labels
// [a1, ..., ar], one non-negative integer per node of the Dynkin diagram
// (drawn below with its numbering). Try G2, where two different
// irreducibles have dimension 77, or D4, A3, F4, ...
//
// For Spin(n) (types B and D) the notes say which irreducibles are also
// representations of SO(n); only_SO = true hides the spinors. D4 shows
// triality: three 8s, of which only the vector [1,0,0,0] is one of SO(8).
let g = E6;
let D = 3000;
let only_SO = false;

// The dimension grows with every label, so search outward from the
// trivial representation and stop past D.
fn irreps_up_to(g, D) {
    let r = Lie_rank(g);
    let found = [];
    let seen = #{};
    let queue = [zero(r)];
    while queue.len() > 0 {
        let w = queue.shift();
        let key = `${w}`;
        if key in seen { continue; }
        seen[key] = true;
        let d = dim(w, g);
        if d > D { continue; }
        found.push([d, w]);
        for i in 0..r { let v = w; v[i] += 1; queue.push(v); }
    }
    found.sort(|a, b| a[0] - b[0]);
    found
}

fn pad(s, n) { let t = `${s}`; while t.len() < n { t += \" \"; } t }

// For Spin(n) = B_r (n = 2r+1) or D_r (n = 2r): the irreducible is a
// representation of SO(n) when the central element -1 acts trivially,
// i.e. the spinor labels have an even sum. () for other groups.
fn so_note(w, g) {
    let t = `${g}`;
    if n_comp(g) != 1 || (t[0] != 'B' && t[0] != 'D') { return (); }
    let r = w.len();
    if t[0] == 'B' {
        return if w[r - 1] % 2 == 0 { `SO(${2 * r + 1})` } else { `spinor (Spin(${2 * r + 1}) only)` };
    }
    if (w[r - 2] + w[r - 1]) % 2 == 0 { `SO(${2 * r})` } else { `spinor (Spin(${2 * r}) only)` }
}

let adj = expon(adjoint(g), 0);
let list = [];
for x in irreps_up_to(g, D) {
    let so = so_note(x[1], g);
    if !only_SO || so == () || !so.starts_with(\"spinor\") { list.push(x); }
}
print(`${list.len()} irreducible representations of ${g} of dimension at most ${D}:`);
print(\"\");
print(`${pad(\"dim\", 8)}${pad(\"Dynkin labels\", 20)}notes`);
for x in list {
    let w = x[1];
    let notes = [];
    if x[0] == 1 { notes.push(\"trivial\"); }
    if w == adj { notes.push(\"adjoint\"); }
    let dual = contragr(w, g);
    if x[0] > 1 { notes.push(if dual == w { \"self-dual\" } else { `dual of ${dual}` }); }
    let so = so_note(w, g);
    if so != () { notes.push(so); }
    let text = \"\";
    for n in notes { text += if text == \"\" { n } else { `, ${n}` }; }
    print(`${pad(x[0], 8)}${pad(w, 20)}${text}`);
}
diagram(g)",
    },
    Example {
        title: "Weight multiplicities",
        category: "Representations",
        description: "Freudenthal's formula on E8's 3875.",
        code: "// Dominant weights of the 3875 of E8 with their multiplicities;
// each one stands for its whole Weyl group orbit.
let lambda = [1,0,0,0,0,0,0,0];
let ch = dom_char(lambda, E8);
for w in dom_weights(lambda, E8) {
    print(`${w}: multiplicity ${ch | w}, orbit of ${W_orbit_size(w, E8)}`);
}
ch",
    },
    Example {
        title: "Symmetric and exterior squares",
        category: "Representations",
        description: "The 7 of G2 squared: 1 + 7 + 14 + 27.",
        code: "setdefault(G2);
print(tensor([1,0], [1,0]));     // 7 ⊗ 7
print(sym_tensor(2, [1,0]));     // Sym²: 1 + 27
alt_tensor(2, [1,0])             // Λ²: 7 + 14 (the adjoint)",
    },
    Example {
        title: "Plethysm",
        category: "Representations",
        description: "Symmetric and exterior powers, plethysms.",
        code: "setdefault(A3);
print(sym_tensor(2, [1,0,0]));
print(alt_tensor(2, [1,0,0]));
plethysm([2,1], [1,0,0])",
    },
    Example {
        title: "Spinors",
        category: "Representations",
        description: "Dimensions of the spin representations of Spin(n).",
        code: "// The last fundamental weight of B_n, and the last two of D_n.
for n in 2..=8 {
    let b = group(`B${n}`);
    print(`Spin(${2*n+1}): ${dim(id(n, n-1), b)}`);
}
for n in 4..=8 {
    let d = group(`D${n}`);
    print(`Spin(${2*n}): ${dim(id(n, n-2), d)} + ${dim(id(n, n-1), d)}`);
}",
    },
    Example {
        title: "Maximal subgroups",
        category: "Representations",
        description: "Branching E8 to its maximal subgroup A8.",
        code: "print(max_sub(E8));
let m = res_mat(A8, E8);     // restriction matrix from LiE's tables
branch([0,0,0,0,0,0,0,1], A8, m, E8)",
    },
    Example {
        title: "Symmetric groups",
        category: "Symmetric groups",
        description: "The character table of S4.",
        code: "let parts = partitions(4);
for lambda in parts {
    let row = [];
    for mu in parts { row.push(sym_char(lambda, mu)); }
    print(`${lambda}: ${row}`);
}",
    },
    Example {
        title: "Littlewood–Richardson",
        category: "Symmetric groups",
        description: "Products of Schur functions.",
        code: "// s_(2,1) · s_(2,1) as a sum of Schur functions
LR_tensor([2,1], [2,1])",
    },
    Example {
        title: "Matrices of a representation",
        category: "Matrices",
        description: "Spin 1 of so(3) = sl(2), as integer matrices.",
        code: "// The 3-dimensional representation of A1 (highest weight [2]).
// Click the generators or the Dynkin node; try the other views.
let V = rep_matrices([2], A1);
print(V.e(1) * V.f(1) - V.f(1) * V.e(1) == V.h(1));   // [e,f] = h
V",
    },
    Example {
        title: "A weight of multiplicity two",
        category: "Matrices",
        description: "The adjoint representation of A2.",
        code: "// Weight [0,0] has two basis vectors; see the Basis view.
rep_matrices([1,1], A2)",
    },
    Example {
        title: "G2 in seven dimensions",
        category: "Matrices",
        description: "The smallest representation of G2, and a root vector.",
        code: "let V = rep_matrices([1,0], G2);
// e for the highest root 3α1+2α2, built as commutators of the e_i
print(root_matrix(V, [3,2]));
V",
    },
    Example {
        title: "Root vectors",
        category: "Matrices",
        description: "Every positive root of SU(4) as a matrix.",
        code: "// In the 4 of SU(4) each root vector is ±1 in one place.
let V = rep_matrices([1,0,0], A3);
for a in pos_roots(A3) {
    print(`${a}: ${entries(V, a)}`);   // [row, column, value]
}
V",
    },
    Example {
        title: "Serre relations by hand",
        category: "Matrices",
        description: "Commutators of G2 matrices in a script.",
        code: "let V = rep_matrices([1,0], G2);
fn ad(x, y) { x * y - y * x }
let e1 = e(V, 1);
let e2 = e(V, 2);
// <α2, α1∨> = -3, so (ad e1)^4 e2 = 0 but (ad e1)^3 e2 ≠ 0:
print(ad(e1, ad(e1, ad(e1, ad(e1, e2)))) == zero(7, 7));
// it is the root vector of 3α1 + α2, up to sign
let x = ad(e1, ad(e1, ad(e1, e2)));
x == 6 * root_matrix(V, [3,1]) || x == -6 * root_matrix(V, [3,1])",
    },
    Example {
        title: "E8 matrices",
        category: "Matrices",
        description: "The adjoint representation of E8: 248×248 integer matrices.",
        code: "let V = rep_matrices([0,0,0,0,0,0,0,1], E8);
print(checks(V));
V",
    },
    Example {
        title: "Clebsch–Gordan for SU(2)",
        category: "Clebsch–Gordan",
        description: "Spin ½ ⊗ spin 1, Condon–Shortley conventions.",
        code: "// Arguments are twice the spins: 2j1 = 1, 2j2 = 2.
print(cg_su2(1,1, 2,0, 3,1));     // <1/2 1/2; 1 0 | 3/2 1/2>
cg_su2_table(1, 2)",
    },
    Example {
        title: "Coupling two spins 1",
        category: "Clebsch–Gordan",
        description: "1 ⊗ 1 = 2 ⊕ 1 ⊕ 0.",
        code: "// Arguments are twice the spins.
print(tensor([2], [2], A1));
cg_su2_table(2, 2)",
    },
    Example {
        title: "Clebsch–Gordan for SU(3)",
        category: "Clebsch–Gordan",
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
        title: "E8 in its Coxeter plane",
        category: "Plots",
        description: "240 roots on 8 rings of 30, and the 6720 edges of the Gosset polytope.",
        code: "// E8 in its Coxeter plane. The Coxeter element (the product of the simple
// reflections) acts on this plane as a rotation by 2π/30, so the 240
// roots fall into 8 rings of 30. Edges join roots at 60°: the 6720 edges
// of the Gosset polytope 4_21. Try other groups: F4, E6, E7, D6, A7, ...
let g = E8;
let n = n_cols(Cartan(g));

// Inner products of the simple roots, and their lengths.
let G = [];
for i in 0..n {
    let row = [];
    for j in 0..n { row.push(inprod(id(n, i), id(n, j), g)); }
    G.push(row);
}
let len = [];
for i in 0..n { len.push(sqrt(G[i][i].to_float())); }

// Split the Dynkin diagram into two sets of pairwise unconnected nodes.
let side = [];
for i in 0..n { side.push(-1); }
side[0] = 0;
for step in 0..n {
    for i in 0..n {
        for j in 0..n {
            if i != j && G[i][j] != 0 && side[i] >= 0 && side[j] < 0 { side[j] = 1 - side[i]; }
        }
    }
}

// The Perron–Frobenius eigenvector z of the diagram, by power iteration.
let z = [];
for i in 0..n { z.push(1.0); }
for it in 0..400 {
    let w = [];
    for i in 0..n {
        let s = 2.0 * z[i];
        for j in 0..n { if i != j { s -= 2.0 * G[i][j] / (len[i] * len[j]) * z[j]; } }
        w.push(s);
    }
    let top = 0.0;
    for x in w { if x > top { top = x; } }
    z = [];
    for x in w { z.push(x / top); }
}

// Steinberg: the plane is spanned by P0 = Σ z_i α_i/|α_i| over one side
// and P1 over the other. Their Gram matrix gives orthonormal coordinates.
let p00 = 0.0; let p11 = 0.0; let p01 = 0.0;
for i in 0..n {
    for j in 0..n {
        let b = G[i][j] / (len[i] * len[j]) * z[i] * z[j];
        if side[i] == 0 && side[j] == 0 { p00 += b; }
        if side[i] == 1 && side[j] == 1 { p11 += b; }
        if side[i] == 0 && side[j] == 1 { p01 += b; }
    }
}

// Project every root.
let roots = [];
for r in pos_roots(g) { roots.push(r); roots.push(-r); }
let RG = roots * G;
let pts = [];
let radius = [];
for k in 0..roots.len() {
    let a = 0.0; let b = 0.0;
    for i in 0..n {
        let t = RG[k][i] / len[i] * z[i];
        if side[i] == 0 { a += t; } else { b += t; }
    }
    let x = a / sqrt(p00);
    let y = (b - p01 / p00 * a) / sqrt(p11 - p01 * p01 / p00);
    pts.push([x, y]);
    radius.push(sqrt(x * x + y * y));
}

// Rings by radius: the Coxeter element rotates each one.
let rings = [];
for r in radius {
    let found = false;
    for q in rings { if abs(q - r) < 1e-6 { found = true; } }
    if !found { rings.push(r); }
}
rings.sort();
let ring = [];
for r in radius {
    let i = 0;
    while abs(rings[i] - r) >= 1e-6 { i += 1; }
    ring.push(i);
}

// Edges: roots at 60°, i.e. 2(α,β) = (α,α) = (β,β), coloured by the
// outer ring they reach.
let IP = RG * transpose(roots);
let edges = [];
for i in 0..rings.len() { edges.push([]); }
let count = 0;
for k in 0..roots.len() {
    for l in k + 1..roots.len() {
        if 2 * IP[k][l] == IP[k][k] && IP[k][k] == IP[l][l] {
            let outer = if ring[k] > ring[l] { ring[k] } else { ring[l] };
            edges[outer].push([pts[k][0], pts[k][1], pts[l][0], pts[l][1]]);
            count += 1;
        }
    }
}

let p = plot(`${g} in its Coxeter plane: ${roots.len()} roots, ${count} edges`);
for i in 0..rings.len() {
    p.segments(edges[i], #{ color: i % 8 + 1, width: 0.5, opacity: 0.22 });
}
for i in 0..rings.len() {
    let here = [];
    let hovers = [];
    for k in 0..roots.len() {
        if ring[k] == i { here.push(pts[k]); hovers.push(`root ${roots[k]}`); }
    }
    p.points(here, #{ color: i % 8 + 1, size: 2.6, hovers: hovers });
}
p",
    },
    Example {
        title: "The Eightfold Way",
        category: "Plots",
        description: "Baryon octet and decuplet, with ladder arrows from the actual matrices.",
        code: "// The Eightfold Way: the baryon octet and decuplet as representations of
// SU(3) (A2), with highest weights [1,1] and [3,0]. A weight [a,b] has
// isospin I3 = a/2 and hypercharge Y = (a+2b)/3. The arrows are the
// non-zero entries of the actual ladder matrices of rep_matrices:
// I+ = e1, U+ = e2 and V+ = the root vector of α1+α2.

// Position of a weight in the (I3, Y) plane, scaled so that the
// multiplets are regular hexagons and triangles.
fn place(w, dx) { [w[0] / 2.0 + dx, (w[0] + 2 * w[1]) / 3.0 * sqrt(3.0) / 2.0] }

// Draw one multiplet: its weights, particle names, multiplicity rings and
// ladder arrows. Called as p.multiplet(...), so it can add to the plot.
fn multiplet(lambda, names, dx, caption) {
    let V = rep_matrices(lambda, A2);
    let W = weights(V);
    // particles: one point per weight, named by (2 I3, 3 Y)
    let seen = #{};
    let pts = [];
    let labels = [];
    let hovers = [];
    for w in W {
        let key = `${w[0]},${w[0] + 2 * w[1]}`;
        if key in seen { seen[key] += 1; continue; }
        seen[key] = 1;
        pts.push(place(w, dx));
        labels.push(names[key]);
        hovers.push(`${names[key]}: weight ${w}, I3 = ${w[0]}/2, Y = ${w[0] + 2 * w[1]}/3`);
    }
    // a ring around weights of multiplicity 2 (Σ0 and Λ share one)
    for w in W {
        let key = `${w[0]},${w[0] + 2 * w[1]}`;
        if seen[key] > 1 { let q = place(w, dx); this.circle(q[0], q[1], 0.16, #{ color: 5, width: 1.5 }); seen[key] = 0; }
    }
    // ladder arrows from the matrices: entry [r, c, x] means e v_c has a v_r part
    let ladders = [[entries(V, \"e1\"), 1, \"I₊ = e₁\"], [entries(V, \"e2\"), 2, \"U₊ = e₂\"], [entries(V, [1,1]), 3, \"V₊ = e(α₁+α₂)\"]];
    for l in ladders {
        let arrows = [];
        let done = #{};
        for t in l[0] {
            let a = place(W[t[1]], dx);
            let b = place(W[t[0]], dx);
            let key = `${a},${b}`;
            if key in done { continue; }
            done[key] = true;
            let ux = b[0] - a[0];
            let uy = b[1] - a[1];
            arrows.push([a[0] + 0.2 * ux, a[1] + 0.2 * uy, b[0] - 0.2 * ux, b[1] - 0.2 * uy]);
        }
        this.arrows(arrows, if dx == 0.0 { #{ color: l[1], width: 1.6, name: l[2] } } else { #{ color: l[1], width: 1.6 } });
    }
    this.points(pts, #{ color: 8, size: 5, labels: labels, hovers: hovers });
    this.text(dx, -2.15, caption, #{ size: 13 });
}

let octet = #{ \"-1,3\": \"n\", \"1,3\": \"p\", \"-2,0\": \"Σ⁻\", \"0,0\": \"Σ⁰ Λ\", \"2,0\": \"Σ⁺\", \"-1,-3\": \"Ξ⁻\", \"1,-3\": \"Ξ⁰\" };
let decuplet = #{ \"-3,3\": \"Δ⁻\", \"-1,3\": \"Δ⁰\", \"1,3\": \"Δ⁺\", \"3,3\": \"Δ⁺⁺\", \"-2,0\": \"Σ*⁻\", \"0,0\": \"Σ*⁰\", \"2,0\": \"Σ*⁺\",
                  \"-1,-3\": \"Ξ*⁻\", \"1,-3\": \"Ξ*⁰\", \"0,-6\": \"Ω⁻\" };
let p = plot(\"The Eightfold Way: baryons as SU(3) representations\");
p.multiplet([1,1], octet, 0.0, \"octet [1,1], spin ½\");
p.multiplet([3,0], decuplet, 4.2, \"decuplet [3,0], spin 3/2\");
p",
    },
    Example {
        title: "The roots of G2",
        category: "Plots",
        description: "A root system drawn from LiE's inner products.",
        code: "// Place the simple roots in the plane using inprod (short roots have
// square length 2), then draw every root as an arrow from the origin.
let g = G2;
let a = inprod([1,0], [1,0], g).to_float();
let b = inprod([1,0], [0,1], g).to_float();
let c = inprod([0,1], [0,1], g).to_float();
let e1 = [sqrt(a), 0.0];
let e2 = [b / sqrt(a), sqrt(c - b * b / a)];
fn place(r, e1, e2) { [r[0] * e1[0] + r[1] * e2[0], r[0] * e1[1] + r[1] * e2[1]] }
let short = [];
let long = [];
for r in pos_roots(g) {
    for s in [1, -1] {
        let v = place([s * r[0], s * r[1]], e1, e2);
        let arrow = [0, 0, v[0], v[1]];
        if norm([s * r[0], s * r[1]], g) == 2 { short.push(arrow) } else { long.push(arrow) }
    }
}
let p = plot(\"The 12 roots of G2\");
p.arrows(short, #{ color: 1, width: 2, name: \"short roots\" });
p.arrows(long, #{ color: 2, width: 2, name: \"long roots\" });
let s1 = place([1,0], e1, e2);
let s2 = place([0,1], e1, e2);
p.points([[s1[0], s1[1]], [s2[0], s2[1]]], #{ size: 0, labels: [\"α1\", \"α2\"] });
p",
    },
    Example {
        title: "Weight diagram of SU(3)",
        category: "Plots",
        description: "The 15 of SU(3): weights with their multiplicities.",
        code: "// Weights [a,b] are a·ω1 + b·ω2; a weight of multiplicity m gets m - 1 rings.
let lambda = [2,1];
let w1 = [0.5, sqrt(3.0) / 6];
let w2 = [0.0, sqrt(3.0) / 3];
let ch = dom_char(lambda, A2);
let pts = [];
let hovers = [];
let p = plot(`Weights of V${lambda} of SU(3), dimension ${dim(lambda, A2)}`);
for d in dom_weights(lambda, A2) {
    let m = ch | d;
    for w in W_orbit(d, A2) {
        let x = w[0] * w1[0] + w[1] * w2[0];
        let y = w[0] * w1[1] + w[1] * w2[1];
        pts.push([x, y]);
        hovers.push(`weight ${w}, multiplicity ${m}`);
        for k in 1..m { p.circle(x, y, 0.09 * k, #{ color: 2 }); }
    }
}
p.points(pts, #{ color: 1, hovers: hovers });
p",
    },
    Example {
        title: "Lie superalgebras",
        category: "Superalgebras",
        description: "Roots, Dynkin diagrams and odd reflections of osp(5|4).",
        code: "// osp(5|4) = B(2,2): the even part is so(5) + sp(4)
let s = osp(5, 4);
print(`${s}: dimension ${dim(s)}, even part ${even_part(s)}`);
print(`${n_rows(even_roots(s))} even and ${n_rows(odd_roots(s))} odd positive roots`);
// The Weyl group does not connect all simple root systems. Their diagrams:
// O even root, X odd root of length 0, @ odd root of non-zero length
print(simple_systems(s));
diagram(s)",
    },
    Example {
        title: "Typical and atypical",
        category: "Superalgebras",
        description: "Dimensions of small representations of sl(2|1).",
        code: "// Kac-Dynkin labels [a,b]. Typical ones have dimension 4(a+1) and
// superdimension 0; the others are smaller.
let s = sl(2, 1);
for a in 0..4 {
    for b in -3..3 {
        let v = from_kac_labels([a,b], s);
        let kind = if is_typical(v, s) == 1 { \"typical\" } else { \"ATYPICAL\" };
        print(`[${a},${b}]  dim ${dim(v,s)}  sdim ${sdim(v,s)}  ${kind}`);
    }
}",
    },
    Example {
        title: "Not a direct sum",
        category: "Superalgebras",
        description: "Composition factors of V ⊗ V* for sl(2|2).",
        code: "let s = sl(2, 2);
let v = from_kac_labels([1,0,0], s);     // the defining representation, 2|2
let w = from_kac_labels([0,0,1], s);     // its dual
let t = tensor(v, w, s);
print(`dimensions: ${dim(v,s)} x ${dim(w,s)} = ${dim(t,s)}`);
print(`certainly a direct sum? ${splits(t, s) == 1}`);
// The adjoint of psl(2|2), of dimension 14, and the trivial one twice:
// gl(2|2) contains the identity inside sl(2|2), and has the supertrace on top.
t",
    },
    Example {
        title: "Clebsch–Gordan for a superalgebra",
        category: "Superalgebras",
        description: "L(2,2) inside V ⊗ V for sl(2|1), and the sign of odd generators.",
        code: "let s = sl(2, 1);
let V = rep_matrices([1,1], s);          // the defining representation, 2|1
print(tensor([1,1], [1,1], s));
let C = clebsch_gordan(V, V, [2,2]);     // 9 x 5
let U = rep_matrices([2,2], s);
// The odd generator e2 acts by e2 x 1 + (sign) x e2
let sign = [[1,0,0],[0,1,0],[0,0,-1]];  // from parities(V)
print((kron(V.e(2), id(3)) + kron(sign, V.e(2))) * C == C * U.e(2));
C",
    },
    Example {
        title: "Restriction to a subalgebra",
        category: "Superalgebras",
        description: "Branching between superalgebras, standard and exceptional.",
        code: "// osp(5|2) to osp(3|2)
let s = osp(5, 2);
print(branch(adjoint(s), osp(3,2), s));
// Inside G(3): the roots to which the simple roots of D(2,1;3) go
let g = superalgebra(\"G(3)\");
print(embeddings(superalgebra(\"D(2,1;3)\"), g));
print(branch(adjoint(g), superalgebra(\"D(2,1;3)\"), g));
// q(3) to q(2), in partitions
to_part(branch(from_part([3,1], q(3)), q(2), q(3)), q(2))",
    },
    Example {
        title: "Symmetric and exterior powers",
        category: "Superalgebras",
        description: "Exterior powers of a superspace do not stop.",
        code: "let s = sl(2, 1);
let v = from_kac_labels([1,0], s);       // the defining representation, 2|1
for n in 1..6 {
    let a = alt_tensor(n, v, s);
    let b = sym_tensor(n, v, s);
    print(`n = ${n}:  exterior ${a}, dim ${dim(a, s)};  symmetric ${b}, dim ${dim(b, s)}`);
}
// The adjoint representation of osp(3|2) is the symmetric square of the
// defining one, whose highest weight vector is taken to be even
sym_tensor(2, [0,1], osp(3,2)) == adjoint(osp(3,2))",
    },
    Example {
        title: "Matrices of a superalgebra",
        category: "Superalgebras",
        description: "The 17-dimensional adjoint representation of D(2,1;1/2).",
        code: "let s = superalgebra(\"D(2,1;1/2)\");
let V = rep_matrices(expon(adjoint(s), 0), s);
// The odd generator squares to zero, and {e1, f1} = h1
print(e(V,1) * e(V,1) == zero(17, 17));
print(e(V,1) * f(V,1) + f(V,1) * e(V,1) == h(V,1));
print(checks(V));
V",
    },
    Example {
        title: "A supermultiplet",
        category: "Superalgebras",
        description: "Weights of a typical representation of sl(2|1), by parity.",
        code: "// Horizontal: isospin; vertical: charge. Rings mark multiplicities.
let s = sl(2, 1);
let v = from_kac_labels([3,1], s);
let p = plot(`sl(2|1), labels ${kac_labels(v,s)}: dimension ${dim(v,s)}, superdimension ${sdim(v,s)}`);
let seen = #{};
let names = [\"even\", \"odd\"];
for parity in 0..2 {
    let part = branch(v, s, parity);
    let pts = [];
    let hovers = [];
    for i in 0..length(part) {
        let top = expon(part, i);
        for k in 0..=top[0] {
            let m = top[0] - 2 * k;
            let x = m / 2.0;
            let y = (top[1] - v[1]) * 1.0;
            let key = `${m},${top[1]}`;
            let n = if key in seen { seen[key] } else { 0 };
            seen[key] = n + 1;
            if n > 0 { p.circle(x, y, 0.12 * n, #{ color: parity + 1 }); }
            pts.push([x, y]);
            hovers.push(`weight [${m},${top[1]}]`);
        }
    }
    p.points(pts, #{ color: parity + 1, name: names[parity], hovers: hovers });
}
p",
    },
    Example {
        title: "Schur P-functions and q(n)",
        category: "Superalgebras",
        description: "Tensor powers of the defining representation of q(4).",
        code: "// Representations of the queer superalgebra q(n) belong to partitions
// with distinct parts. Their characters are Schur P-functions, up to a
// power of 2.
let s = q(4);
let v = from_part([1], s);
print(`${s} acts on V of dimension ${dim(v, s)}`);
let t = X(v);
for k in 2..=4 {
    t = tensor(t, X(v), s);
    print(`V^${k} = ${to_part(t, s)}   (${dim(t, s)} = 8^${k})`);
}
// 2 P_[3,1] in Schur functions
to_part(branch(from_part([3,1], s), s), s)",
    },
    Example {
        title: "Vector fields on a Grassmann algebra",
        category: "Superalgebras",
        description: "Representations of W(n), S(n) and H(n).",
        code: "// W(n) consists of the derivations of the Grassmann algebra in n variables.
let s = W(4);
print(`${s}: dimension ${dim(s)}, degree 0: ${degree_zero(s)}`);
// The Grassmann algebra is not irreducible. Its dual, K(0), has a
// quotient of dimension 1 and a submodule.
let zero = from_part([0], s);
print(`K(0) = ${to_part(kac_factors(zero, s), s)}`);
// The next ones are differential forms, which make up the de Rham complex.
for k in 1..=4 {
    let v = from_part([0, 0, 0, -k], s);
    print(`k = ${k}: dimension ${dim(v, s)}, Kac module ${to_part(kac_factors(v, s), s)}`);
}
// The smallest non-trivial representation of each algebra of Cartan type
for t in [S(6), S_tilde(6)] { print(`${t}: ${dim([0,0,0,0,1], t)}`); }
print(`${H(6)}: ${dim([1,0,0], H(6))}`);
tensor([1,0,0], [1,0,0], H(6))",
    },
    Example {
        title: "Your own functions",
        category: "Programming",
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
