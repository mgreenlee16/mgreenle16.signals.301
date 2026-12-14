/*
 * gen-final2.js — problem generators for the Final, part 2:
 *   Chapter 6  mass–spring–damper systems Mq̈ + Φq̇ + Kq = bu, positive matrices, Sylvester's
 *              criterion, stability (Theorems 8 and 10), q(∞) = K⁻¹bu₀, the block state-space form;
 *   Chapter 5  rotation matrices e^{At} for A = [0 −ω; ω 0];
 *   extras     discrete-time systems and the Z transform (beyond the exam scope; exam 4).
 */
(function (root) {
  "use strict";
  const CX = root.CX || require("./cx.js");
  const QZ = root.QZ || require("./quiz.js");
  if (!root.GH || !root.GH.sp) { require("./gen-exam1.js"); require("./gen-exam2.js"); }
  const { C, abs, arg, tex, num } = CX;
  const { lin, ptex, fld, mc, fr } = root.GH;
  const R = QZ.R, PI = Math.PI;
  const GROUP = { msd: "Mass–spring–damper", "z-transform": "Discrete time & Z transform", "state-space": "State space", bode: "Sinusoid response & Bode", filters: "Filters" };
  const reg = (id, title, lesson, gen) => QZ.register(id, { title, exam: ["z-transform", "filters"].includes(lesson) ? 4 : 3, group: GROUP[lesson], lesson }, gen); // exam 4 = extras beyond the official scope
  const nearR = (a, b, tol = 1e-7) => Math.abs(a - b) <= tol * Math.max(1, Math.abs(b));
  const mat = M => `\\begin{bmatrix}${M.map(r => r.map(x => tex(x)).join("&")).join("\\\\")}\\end{bmatrix}`;
  const vec = v => mat(v.map(x => [x]));
  const convR = (a, b) => CX.conv(a, b).map(c => c.re);
  const addP = (a, b) => { const n = Math.max(a.length, b.length), A = Array(n - a.length).fill(0).concat(a), B = Array(n - b.length).fill(0).concat(b); return A.map((x, i) => x + B[i]); };
  const det2 = A => A[0][0] * A[1][1] - A[0][1] * A[1][0];
  const inv2 = A => { const d = det2(A); return [[A[1][1] / d, -A[0][1] / d], [-A[1][0] / d, A[0][0] / d]]; };
  const mv = (A, x) => A.map(r => r.reduce((s, a, j) => s + a * x[j], 0));
  // determinant of a complex square matrix by Gaussian elimination
  function cdet(M) {
    const A = M.map(r => r.map(CX.toC)), n = A.length; let d = C(1);
    for (let k = 0; k < n; k++) {
      let p = k; for (let i = k + 1; i < n; i++) if (abs(A[i][k]) > abs(A[p][k])) p = i;
      if (abs(A[p][k]) < 1e-14) return C(0);
      if (p !== k) { [A[p], A[k]] = [A[k], A[p]]; d = CX.neg(d); }
      d = CX.mul(d, A[k][k]);
      for (let i = k + 1; i < n; i++) { const f = CX.div(A[i][k], A[k][k]); for (let j = k; j < n; j++) A[i][j] = CX.sub(A[i][j], CX.mul(f, A[k][j])); }
    }
    return d;
  }
  // a symmetric 2×2 or 3×3: eigenvalues are the (real) roots of the characteristic polynomial
  function charPoly(A) {
    if (A.length === 2) return [1, -(A[0][0] + A[1][1]), det2(A)];
    const tr = A[0][0] + A[1][1] + A[2][2];
    const m2 = det2([[A[0][0], A[0][1]], [A[1][0], A[1][1]]]) + det2([[A[0][0], A[0][2]], [A[2][0], A[2][2]]]) + det2([[A[1][1], A[1][2]], [A[2][1], A[2][2]]]);
    return [1, -tr, m2, -cdet(A).re];
  }
  const eigs = A => CX.roots(charPoly(A)).map(z => z.re).sort((a, b) => a - b);
  const sym = A => A.every((r, i) => r.every((x, j) => x === A[j][i]));
  const minors = A => A.map((_, k) => cdet(A.slice(0, k + 1).map(r => r.slice(0, k + 1))).re);
  const sub = i => "₁₂₃₄"[i];

  // ======================= POSITIVE MATRICES =======================
  reg("msd-pos", "Positive matrices and Sylvester's criterion", "msd", () => {
    const n = R.pick([2, 2, 3]), kind = R.int(0, 3);
    let A;
    if (kind === 0) { // strictly positive: L Lᵀ with integer L, positive diagonal
      const L = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => (j < i ? R.int(-2, 2) : j === i ? R.int(1, 2) : 0)));
      A = L.map((r, i) => L.map((s) => r.reduce((t, x, k) => t + x * s[k], 0)));
    } else if (kind === 1) { // positive, singular: c v vᵀ (+ a strictly positive block in 3×3)
      const v = Array.from({ length: n }, () => R.nz(-2, 2)), c = R.int(1, 2);
      A = v.map(x => v.map(y => c * x * y));
      if (n === 3) { const w = [R.nz(-1, 1), R.int(-1, 1), R.nz(-1, 1)]; if (w[0] * v[1] === w[1] * v[0] && w[1] * v[2] === w[2] * v[1]) return null; A = A.map((r, i) => r.map((x, j) => x + w[i] * w[j])); }
    } else if (kind === 2) { // symmetric but indefinite, often with all entries positive
      const a = R.int(1, 3), d = R.int(1, 3), b = R.pick([-1, 1]) * R.int(Math.ceil(Math.sqrt(a * d + 0.5)), 5);
      A = n === 2 ? [[a, b], [b, d]] : [[a, b, 0], [b, d, 0], [0, 0, R.int(1, 3)]];
      if (Math.random() < 0.5 && n === 2) A = [[a, Math.abs(b)], [Math.abs(b), d]];
    } else { // not self-adjoint, positive eigenvalues
      const a = R.int(1, 4), d = R.int(1, 4), b = R.nz(-4, 4);
      A = n === 2 ? [[a, b], [0, d]] : [[a, b, 0], [0, d, R.nz(-3, 3)], [0, 0, R.int(1, 3)]];
    }
    const sa = sym(A), ev = sa ? eigs(A) : null, mn = minors(A);
    const truth = !sa ? "not positive" : ev[0] > 1e-9 ? "strictly positive (positive definite)" : ev[0] > -1e-9 ? "positive, but not strictly positive" : "not positive";
    const opts = ["strictly positive (positive definite)", "positive, but not strictly positive", "not positive"];
    const why = !sa ? `\\(R \\ne R^*\\) (it is not self-adjoint), so it is <b>not positive</b>, even though its eigenvalues ${CX.roots(charPoly(A)).map(z => tex(z.re)).join(", ")} are positive: \\(\\xi^*R\\xi\\) is not even real for every complex \\(\\xi\\).`
      : `\\(R = R^*\\). Its eigenvalues are ${ev.map(x => tex(Math.abs(x) < 1e-9 ? 0 : x)).join(", ")}. ` +
        (truth.startsWith("strictly") ? `All are \\(&gt; 0\\), so \\(R &gt; 0\\). Sylvester agrees: the leading minors are ${mn.map(x => tex(x)).join(", ")}, all positive.`
          : truth.startsWith("positive") ? `All are \\(\\ge 0\\) and one is \\(0\\), so \\(R \\ge 0\\) but \\(R\\) is not invertible, hence not strictly positive.`
            : `One is negative, so \\(R\\) is <b>not positive</b>${A.flat().every(x => x > 0) ? ", even though every entry is positive" : ""}. Sylvester: the leading minors are ${mn.map(x => tex(x)).join(", ")}.`);
    return mc(`<p>Classify \\(R = ${mat(A)}\\).</p>`, truth, opts.filter(o => o !== truth),
      `<p>A matrix is <b>positive</b> (\\(R \\ge 0\\)) when \\(\\xi^*R\\xi \\ge 0\\) for all \\(\\xi\\), equivalently \\(R = R^*\\) with all eigenvalues \\(\\ge 0\\); <b>strictly positive</b> (\\(R &gt; 0\\)) when the eigenvalues are all \\(&gt; 0\\). Sylvester's criterion: \\(R &gt; 0\\) iff \\(R = R^*\\) and every upper-left determinant is \\(&gt; 0\\).</p><p>${why}</p>`);
  });

  // ======================= BUILDING M, Φ, K =======================
  reg("msd-build", "Writing Mq̈ + Φq̇ + Kq = bu", "msd", () => {
    const n = R.pick([2, 3, 3]), m = Array.from({ length: n }, () => R.int(1, 7));
    const kg = m.map(() => R.int(0, 9)), cg = m.map(() => R.int(0, 3)), kc = {}, cc = {};
    const pairs = n === 2 ? [[0, 1]] : [[0, 1], [0, 2], [1, 2]];
    pairs.forEach(([i, j]) => { kc[i + "" + j] = R.int(n === 2 ? 1 : 0, 21); cc[i + "" + j] = R.int(0, 8); });
    const f = R.int(0, n - 1);
    const K = m.map(() => Array(n).fill(0)), P = m.map(() => Array(n).fill(0));
    m.forEach((_, i) => { K[i][i] += kg[i]; P[i][i] += cg[i]; });
    pairs.forEach(([i, j]) => { const k = kc[i + "" + j], c = cc[i + "" + j]; K[i][i] += k; K[j][j] += k; K[i][j] -= k; K[j][i] -= k; P[i][i] += c; P[j][j] += c; P[i][j] -= c; P[j][i] -= c; });
    if (K.flat().every(x => x === 0)) return null;
    const q = i => `q_${i + 1}`, dq = i => `\\dot q_${i + 1}`;
    const eqs = m.map((mi, i) => {
      const t = [`${mi === 1 ? "" : mi}\\ddot q_${i + 1}`];
      if (cg[i]) t.push(`${cg[i] === 1 ? "" : cg[i]}${dq(i)}`);
      pairs.forEach(([a, b]) => { if (a !== i && b !== i) return; const o = a === i ? b : a, c = cc[a + "" + b]; if (c) t.push(`${c}(${dq(i)} - ${dq(o)})`); });
      if (kg[i]) t.push(`${kg[i] === 1 ? "" : kg[i]}${q(i)}`);
      pairs.forEach(([a, b]) => { if (a !== i && b !== i) return; const o = a === i ? b : a, k = kc[a + "" + b]; if (k) t.push(`${k}(${q(i)} - ${q(o)})`); });
      return `${t.join(" + ")} &= ${i === f ? "u" : "0"}`;
    });
    const ask = n === 2 ? [[0, 0, "K"], [0, 1, "K"], [1, 1, "K"], [0, 1, "Φ"], [1, 1, "Φ"]] : [[0, 0, "K"], [1, 2, "K"], [0, 2, "Φ"], [1, 1, "Φ"], [2, 2, "K"]];
    return {
      q: `<p>Newton's laws for ${n} masses give</p>$$\\begin{aligned}${eqs.join("\\\\")}\\end{aligned}$$<p>Write this as \\(M\\ddot q + \\Phi\\dot q + Kq = bu\\). Enter the requested entries and the index \\(j\\) with \\(b_j = 1\\).</p>`,
      fields: ask.map(([i, j, w]) => fld(`${w}${sub(i)}${sub(j)}`, (w === "K" ? K : P)[i][j])).concat([fld("j (b = e_j)", f + 1)]),
      sol: `<p>Collect the coefficient of each \\(q_j\\) (into \\(K\\)) and \\(\\dot q_j\\) (into \\(\\Phi\\)) row by row. A term \\(k(q_i - q_j)\\) puts \\(+k\\) on the diagonal and \\(-k\\) off it, so \\(K\\) and \\(\\Phi\\) come out symmetric:</p>$$M = ${mat(m.map((x, i) => m.map((_, j) => (i === j ? x : 0))))},\\quad \\Phi = ${mat(P)},\\quad K = ${mat(K)},\\quad b = ${vec(m.map((_, i) => (i === f ? 1 : 0)))}.$$<p>Each diagonal entry is the sum of everything attached to that mass; each off-diagonal entry is minus the element joining the two masses. The force acts only on mass ${f + 1}.</p>`,
      verify: () => { // K q reproduces the spring terms for a random q
        const x = m.map(() => Math.random()); const Kx = mv(K, x);
        return m.every((_, i) => { let s = kg[i] * x[i]; pairs.forEach(([a, b]) => { if (a === i) s += kc[a + "" + b] * (x[i] - x[b]); if (b === i) s += kc[a + "" + b] * (x[i] - x[a]); }); return nearR(s, Kx[i], 1e-9); }) && sym(K) && sym(P);
      },
    };
  });

  // random 2-DOF chain wall–k1–m1–k12–m2–k2–wall with dampers
  function chain2(opts = {}) {
    const m = [R.int(1, 4), R.int(1, 4)], kg = [R.int(1, 6), R.int(0, 6)], k12 = R.int(1, 6);
    const cg = [R.int(opts.damped ? 1 : 0, 3), R.int(0, 3)], c12 = R.int(opts.damped ? 1 : 0, 3);
    const K = [[kg[0] + k12, -k12], [-k12, kg[1] + k12]], P = [[cg[0] + c12, -c12], [-c12, cg[1] + c12]], M = [[m[0], 0], [0, m[1]]];
    return { m, M, K, P };
  }
  const detPoly2 = (M, P, K) => { // det[s²M + sΦ + K]
    const e = (i, j) => [M[i][j], P[i][j], K[i][j]];
    return addP(convR(e(0, 0), e(1, 1)), convR(e(0, 1), e(1, 0)).map(x => -x));
  };

  reg("msd-final", "Static deflection q(∞) = K⁻¹bu₀ and x(∞) = −A⁻¹Bu₀", "msd", () => {
    if (Math.random() < 0.6) {
      const { M, K, P } = chain2({ damped: true }), j = R.int(0, 1), u0 = R.nz(-6, 6), b = [0, 0]; b[j] = 1;
      if (det2(P) <= 0) return null;
      const qinf = mv(inv2(K), b.map(x => x * u0));
      return { q: `<p>\\(M\\ddot q + \\Phi\\dot q + Kq = bu\\) with \\(M = ${mat(M)}\\), \\(\\Phi = ${mat(P)}\\), \\(K = ${mat(K)}\\), \\(b = ${vec(b)}\\), and the constant input \\(u(t) = ${u0}\\). Find \\(q(\\infty) = \\lim_{t\\to\\infty}q(t)\\) and \\(\\dot q(\\infty)\\) (first entry).</p>`,
        fields: [fld("q₁(∞)", qinf[0]), fld("q₂(∞)", qinf[1]), fld("q̇₁(∞)", 0)],
        sol: `<p>\\(M\\), \\(\\Phi\\) and \\(K\\) are all strictly positive (self-adjoint, \\(m_{11}, \\phi_{11}, k_{11} &gt; 0\\), \\(\\det\\Phi = ${det2(P)} &gt; 0\\), \\(\\det K = ${det2(K)} &gt; 0\\)), so the system is stable (Theorem 8). For a constant input the velocity and acceleration die out, leaving \\(Kq(\\infty) = bu_0\\):</p>$$q(\\infty) = K^{-1}bu_0 = \\frac{1}{${det2(K)}}${mat([[K[1][1], -K[0][1]], [-K[1][0], K[0][0]]])}${vec(b)}(${u0}) = ${vec(qinf)},\\qquad \\dot q(\\infty) = \\ddot q(\\infty) = 0.$$<p>The same answer comes from the final value theorem: \\(q(\\infty) = G(0)u_0\\) with \\(G(0) = (0\\cdot M + 0\\cdot\\Phi + K)^{-1}b\\). The masses \\(M\\) and dampers \\(\\Phi\\) only shape how \\(q\\) gets there.</p>`,
        verify: () => { const d = detPoly2(M, P, K); return CX.roots(d).every(r => r.re < 0) && nearR(mv(K, qinf)[j], u0, 1e-9); } };
    }
    // Corollary 13: stable A, constant input
    let A, tries = 0;
    do { A = [[R.int(-5, 1), R.int(-3, 3)], [R.int(-3, 3), R.int(-5, 1)]]; tries++; } while ((!(A[0][0] + A[1][1] < 0 && det2(A) > 0) || ![1, 2, 4, 5, 8, 10].includes(det2(A))) && tries < 400);
    if (!(A[0][0] + A[1][1] < 0 && det2(A) > 0)) return null;
    const B = [R.int(0, 2), R.nz(-2, 2)], Cm = [R.nz(-2, 3), R.int(-2, 2)], D = R.int(-1, 2), u0 = R.nz(-3, 4);
    const Ai = inv2(A), xinf = mv(Ai, B).map(x => -x * u0), yinf = D * u0 + Cm[0] * xinf[0] + Cm[1] * xinf[1];
    return { q: `<p>\\(\\dot x = Ax + Bu\\), \\(y = Cx + Du\\) with \\(A = ${mat(A)}\\), \\(B = ${vec(B)}\\), \\(C = ${mat([Cm])}\\), \\(D = ${D}\\), and \\(u(t) = ${u0}\\) for all \\(t\\). Find \\(x(\\infty)\\) and \\(y(\\infty)\\).</p>`,
      fields: [fld("x₁(∞)", xinf[0]), fld("x₂(∞)", xinf[1]), fld("y(∞)", yinf)],
      sol: `<p>\\(\\operatorname{tr}A = ${A[0][0] + A[1][1]} &lt; 0\\) and \\(\\det A = ${det2(A)} &gt; 0\\), so both eigenvalues are in the open left half-plane and \\(A\\) is stable. At steady state \\(\\dot x = 0\\), so \\(0 = Ax(\\infty) + Bu_0\\):</p>$$x(\\infty) = -A^{-1}Bu_0 = ${vec(xinf)},\\qquad y(\\infty) = Du_0 - CA^{-1}Bu_0 = G(0)u_0 = ${tex(yinf)}.$$<p>Here \\(G(0) = D - CA^{-1}B = ${tex(yinf / u0)}\\), the DC gain (Corollary 13; MATLAB <code>-C*inv(A)*B + D</code>).</p>`,
      verify: () => { const r = mv(A, xinf); return nearR(r[0] + B[0] * u0, 0, 1e-9) && nearR(r[1] + B[1] * u0, 0, 1e-9); } };
  });

  reg("msd-det", "Poles: det[s²M + sΦ + K]", "msd", () => {
    if (Math.random() < 0.35) { // the slide example family: M = I, Φ = diag(c, 0), K = [[a+1, −1], [−1, 1]]
      const c = R.pick([1, 2, 2.5, 3]), a = R.int(1, 2), M = [[1, 0], [0, 1]], P = [[c, 0], [0, 0]], K = [[a + 1, -1], [-1, 1]];
      const d = detPoly2(M, P, K), rs = CX.roots(d), mx = Math.max(...rs.map(r => r.re));
      return { q: `<p>\\(\\ddot q + \\Phi\\dot q + Kq = 0\\) with \\(\\Phi = ${mat(P)}\\) and \\(K = ${mat(K)}\\). Find the coefficients of \\(\\det[s^2I + s\\Phi + K] = s^4 + c_3s^3 + c_2s^2 + c_1s + c_0\\) and the largest real part of its roots.</p>`,
        fields: [fld("c₃", d[1]), fld("c₂", d[2]), fld("c₁", d[3]), fld("c₀", d[4]), fld("max Re(root)", mx, "num", 2e-3)],
        sol: `<p>$$\\det\\begin{bmatrix}s^2 + ${tex(c)}s + ${a + 1} & -1\\\\ -1 & s^2 + 1\\end{bmatrix} = (s^2 + ${tex(c)}s + ${a + 1})(s^2 + 1) - 1 = ${ptex(d)}.$$</p><p>\\(\\Phi\\) is only positive (eigenvalues \\(${tex(c)}, 0\\)), so Theorem 8 does not apply, but Theorem 10 does: \\(\\begin{bmatrix}K - \\sigma I\\\\ \\Phi\\end{bmatrix}\\) is one to one for every \\(\\sigma &gt; 0\\), since \\(\\Phi x = 0\\) forces \\(x = (0, x_2)\\), and then \\((K - \\sigma I)x = (-x_2, (1-\\sigma)x_2) = 0\\) forces \\(x_2 = 0\\). So the system is stable. The roots are ${rs.map(r => CX.str(r, 3)).join(", ")}, largest real part \\(${num(mx)}\\).</p>`,
        verify: () => mx < 0 };
    }
    const { m, M, K, P } = chain2({ damped: Math.random() < 0.7 });
    const d = detPoly2(M, P, K);
    return { q: `<p>\\(M = ${mat(M)}\\), \\(\\Phi = ${mat(P)}\\), \\(K = ${mat(K)}\\). Find \\(\\det[s^2M + s\\Phi + K] = ${m[0] * m[1]}s^4 + c_3s^3 + c_2s^2 + c_1s + c_0\\), and the constant term of \\(\\det[sI - A]\\) for the state-space form \\(x = (q, \\dot q)\\).</p>`,
      fields: [fld("c₃", d[1]), fld("c₂", d[2]), fld("c₁", d[3]), fld("c₀", d[4]), fld("det[sI − A] at s = 0", d[4] / (m[0] * m[1]))],
      sol: `<p>$$\\det\\begin{bmatrix}${m[0]}s^2 + ${P[0][0]}s + ${K[0][0]} & ${-P[0][1]}s + ${K[0][1]}\\\\ ${-P[1][0]}s + ${K[1][0]} & ${m[1]}s^2 + ${P[1][1]}s + ${K[1][1]}\\end{bmatrix} = ${ptex(d)}.$$</p><p>Its roots are the poles of \\((s^2M + s\\Phi + K)^{-1}\\) and the eigenvalues of \\(A = \\begin{bmatrix}0 & I\\\\ -M^{-1}K & -M^{-1}\\Phi\\end{bmatrix}\\), because \\(\\det[sI - A] = \\det[s^2M + s\\Phi + K]/\\det M\\) (Remark 14). The constant term is \\(\\det K/\\det M = ${tex(d[4])}/${m[0] * m[1]} = ${tex(d[4] / (m[0] * m[1]))}\\). ${det2(P) > 0 ? "Here \\(\\Phi &gt; 0\\) as well, so all roots are in the open left half-plane." : ""}</p>`,
      verify: () => { // compare with det(sI − A) built from the block form
        const Mi = inv2(M), MK = [[Mi[0][0] * K[0][0], Mi[0][0] * K[0][1]], [Mi[1][1] * K[1][0], Mi[1][1] * K[1][1]]], MP = [[Mi[0][0] * P[0][0], Mi[0][0] * P[0][1]], [Mi[1][1] * P[1][0], Mi[1][1] * P[1][1]]];
        const A = [[0, 0, 1, 0], [0, 0, 0, 1], [-MK[0][0], -MK[0][1], -MP[0][0], -MP[0][1]], [-MK[1][0], -MK[1][1], -MP[1][0], -MP[1][1]]];
        const s = C(0.3, 0.7), sIA = A.map((r, i) => r.map((a, j) => CX.sub(i === j ? s : C(0), a)));
        return CX.near(CX.scale(cdet(sIA), m[0] * m[1]), CX.polyval(d, s), 1e-9);
      } };
  });

  reg("msd-tf", "Transfer functions of a mass–spring–damper", "msd", () => {
    const { m, M, K, P } = chain2({ damped: true }), j = R.int(0, 1), i = R.int(0, 1);
    const e = (a, b) => [M[a][b], P[a][b], K[a][b]];
    const d = detPoly2(M, P, K);
    // Q = adj(Z) b / det Z,  adj = [[z22, −z12], [−z21, z11]]
    const adj = [[e(1, 1), e(0, 1).map(x => -x)], [e(1, 0).map(x => -x), e(0, 0)]], N = adj[i][j];
    const g0 = N[2] / d[4];
    return { q: `<p>\\(M = ${mat(M)}\\), \\(\\Phi = ${mat(P)}\\), \\(K = ${mat(K)}\\), and the force \\(u\\) acts on mass ${j + 1}. Write \\(\\frac{Q_${i + 1}(s)}{U(s)} = \\frac{n_2s^2 + n_1s + n_0}{\\det[s^2M + s\\Phi + K]}\\). Enter \\(n_2, n_1, n_0\\) and the DC gain \\(G(0)\\).</p>`,
      fields: [fld("n₂", N[0]), fld("n₁", N[1]), fld("n₀", N[2]), fld("G(0)", g0)],
      sol: `<p>With zero initial conditions \\(Q(s) = (s^2M + s\\Phi + K)^{-1}bU(s)\\) and \\(Z^{-1} = \\frac{\\operatorname{adj}Z}{\\det Z}\\). For a \\(2\\times2\\) matrix \\(\\operatorname{adj}\\begin{bmatrix}z_{11}&z_{12}\\\\z_{21}&z_{22}\\end{bmatrix} = \\begin{bmatrix}z_{22}&-z_{12}\\\\-z_{21}&z_{11}\\end{bmatrix}\\). With \\(b = e_${j + 1}\\), \\(Q_${i + 1}/U\\) is entry \\((${i + 1}, ${j + 1})\\) of the adjugate over the determinant:</p>$$\\frac{Q_${i + 1}}{U} = \\frac{${ptex(N)}}{${ptex(d)}}.$$<p>${i === j ? "The force acts on this mass, so the numerator is the other diagonal entry and has degree 2." : "The force reaches this mass only through the coupling spring and damper, so the numerator has degree 1."} \\(G(0) = ${tex(N[2])}/${tex(d[4])} = ${tex(g0)}\\) = entry \\((${i + 1}, ${j + 1})\\) of \\(K^{-1}\\), the static deflection per unit force. The state-space form (Section 9.6) gives the same \\(G\\) as \\([I\\ 0](sI - A)^{-1}B\\).</p>`,
      verify: () => { const s0 = C(0.4, 0.9), Z = [[0, 1].map(b => CX.polyval(e(0, b), s0)), [0, 1].map(b => CX.polyval(e(1, b), s0))];
        const dz = CX.sub(CX.mul(Z[0][0], Z[1][1]), CX.mul(Z[0][1], Z[1][0])), inv = [[Z[1][1], CX.neg(Z[0][1])], [CX.neg(Z[1][0]), Z[0][0]]].map(r => r.map(z => CX.div(z, dz)));
        return CX.near(inv[i][j], CX.div(CX.polyval(N, s0), CX.polyval(d, s0)), 1e-9) && nearR(g0, inv2(K)[i][j], 1e-9); } };
  });

  reg("msd-thm10", "Stability with a semidefinite damper (Theorem 10)", "msd", () => {
    const Ks = [[[2, -1], [-1, 2]], [[2, -1], [-1, 1]], [[3, 0], [0, 1]], [[5, -2], [-2, 2]], [[4, 0], [0, 9]]];
    const vs = [[1, 0], [0, 1], [1, 1], [1, -1], [1, 2], [2, -1]];
    const K = R.pick(Ks), v = R.pick(vs), c = R.pick([1, 2, 3]);
    const P = v.map(a => v.map(b => c * a * b)), M = [[1, 0], [0, 1]];
    const d = detPoly2(M, P, K), mx = Math.max(...CX.roots(d).map(r => r.re)), stable = mx < -1e-6;
    // eigenvectors of K (symmetric 2×2)
    const ev = eigs(K), evec = ev.map(l => (Math.abs(K[0][1]) > 1e-12 ? [K[0][1], l - K[0][0]] : Math.abs(K[0][0] - l) < 1e-9 ? [1, 0] : [0, 1]));
    const killed = evec.map((x, i) => ({ x, l: ev[i] })).filter(o => Math.abs(v[0] * o.x[0] + v[1] * o.x[1]) < 1e-9);
    const right = stable ? "stable: q(t) → 0 for every initial condition" : "not stable: one mode oscillates forever";
    return Object.assign(mc(`<p>\\(\\ddot q + \\Phi\\dot q + Kq = 0\\) with \\(K = ${mat(K)}\\) and the rank-one damper \\(\\Phi = ${mat(P)}\\). Is it stable?</p>`, right,
      [stable ? "not stable: one mode oscillates forever" : "stable: q(t) → 0 for every initial condition", "not stable: q(t) grows without bound", "cannot tell, since Φ is not strictly positive"],
      `<p>\\(M = I &gt; 0\\) and \\(K &gt; 0\\) (eigenvalues ${ev.map(x => tex(x)).join(", ")}), but \\(\\Phi\\) is only positive (eigenvalues \\(0\\) and \\(${tex(c * (v[0] ** 2 + v[1] ** 2))}\\)). Theorem 10: stable iff \\(\\begin{bmatrix}K - \\sigma M\\\\ \\Phi\\end{bmatrix}\\) is one to one for all \\(\\sigma &gt; 0\\). A nonzero \\(x\\) in its null space is an eigenvector of \\(K\\) (eigenvalue \\(\\sigma\\)) with \\(\\Phi x = 0\\), i.e. a normal mode the damper does not touch. ` +
        (stable ? `The eigenvectors of \\(K\\) are ${evec.map(x => `\\(${vec(x)}\\)`).join(" and ")}; neither is orthogonal to \\(${vec(v)}\\), so the damper drags on every mode and the system is <b>stable</b>.`
          : `The eigenvector \\(x = ${vec(killed[0].x)}\\) of \\(K\\) (eigenvalue \\(${tex(killed[0].l)}\\)) satisfies \\(\\Phi x = 0\\), so \\(q(t) = \\cos(${tex(Math.sqrt(killed[0].l))}t)x\\) solves the equation with no damping: <b>not stable</b> (a pair of roots of the determinant sits at \\(\\pm${tex(Math.sqrt(killed[0].l))}i\\)).`) +
        ` Check: \\(\\det[s^2I + s\\Phi + K] = ${ptex(d)}\\), whose roots have largest real part \\(${num(Math.abs(mx) < 1e-6 ? 0 : mx)}\\).</p>`),
      { verify: () => stable === (killed.length === 0) });
  });

  reg("msd-ss", "Mass–spring–damper in state-space form", "msd", () => {
    const { m, M, K, P } = chain2({ damped: true }), j = R.int(0, 1), b = [0, 0]; b[j] = R.nz(1, 3);
    const A31 = -K[0][0] / m[0], A34 = -P[0][1] / m[0], A42 = -K[1][1] / m[1], B4 = b[1] / m[1], Dqdd = b[0] / m[0];
    return { q: `<p>Write \\(M\\ddot q + \\Phi\\dot q + Kq = bu\\), with \\(M = ${mat(M)}\\), \\(\\Phi = ${mat(P)}\\), \\(K = ${mat(K)}\\), \\(b = ${vec(b)}\\), as \\(\\dot x = Ax + Bu\\) with \\(x = (q_1, q_2, \\dot q_1, \\dot q_2)\\). Enter \\(A_{31}\\), \\(A_{34}\\), \\(A_{42}\\), \\(B_4\\), and the feedthrough \\(D\\) when the output is \\(y = \\ddot q_1\\).</p>`,
      fields: [fld("A₃₁", A31), fld("A₃₄", A34), fld("A₄₂", A42), fld("B₄", B4), fld("D for y = q̈₁", Dqdd)],
      sol: `<p>Multiply by \\(M^{-1}\\): \\(\\ddot q = -M^{-1}Kq - M^{-1}\\Phi\\dot q + M^{-1}bu\\). With \\(x_1 = q\\), \\(x_2 = \\dot q\\):</p>$$A = \\begin{bmatrix}0 & I\\\\ -M^{-1}K & -M^{-1}\\Phi\\end{bmatrix},\\quad B = \\begin{bmatrix}0\\\\ M^{-1}b\\end{bmatrix},\\quad M^{-1}K = ${mat([[K[0][0] / m[0], K[0][1] / m[0]], [K[1][0] / m[1], K[1][1] / m[1]]])},\\ M^{-1}\\Phi = ${mat([[P[0][0] / m[0], P[0][1] / m[0]], [P[1][0] / m[1], P[1][1] / m[1]]])}.$$<p>So \\(A_{31} = ${tex(A31)}\\), \\(A_{34} = ${tex(A34)}\\), \\(A_{42} = ${tex(A42)}\\), \\(B_4 = ${tex(B4)}\\). Outputs: \\(y = q\\) uses \\(C = [I\\ 0]\\), \\(y = \\dot q\\) uses \\([0\\ I]\\), both with \\(D = 0\\); \\(y = \\ddot q\\) uses \\(C = -[M^{-1}K\\ \\ M^{-1}\\Phi]\\) and \\(D = M^{-1}b\\), so for \\(\\ddot q_1\\), \\(D = ${tex(Dqdd)}\\): a hammer blow \\(u = \\delta\\) on a mass gives that mass an impulsive acceleration, and only that mass.</p>`,
      verify: () => nearR(A31 * m[0], -K[0][0]) && nearR(B4 * m[1], b[1]) };
  });

  // ======================= ROTATIONS (Ch. 5) =======================
  reg("ss-rot", "Rotation matrices and e^{At}", "state-space", () => {
    const w = R.pick([1, 2, 3, 0.5]), t = R.pick([PI / 6, PI / 4, PI / 3, PI / 2, PI, 1]), x0 = [R.nz(-3, 3), R.int(-3, 3)];
    const th = w * t, c = Math.cos(th), s = Math.sin(th), x = [c * x0[0] - s * x0[1], s * x0[0] + c * x0[1]];
    const tt = t === 1 ? "1" : CX.angTex(t);
    return { q: `<p>\\(\\dot x = Ax\\) with \\(A = ${mat([[0, -w], [w, 0]])}\\) and \\(x(0) = ${vec(x0)}\\). Find \\(x(t)\\) at \\(t = ${tt}\\), and \\(\\|x(t)\\|\\).</p>`,
      fields: [fld("x₁", x[0]), fld("x₂", x[1]), fld("‖x‖", Math.hypot(...x0))],
      sol: `<p>The eigenvalues of \\(A\\) are \\(\\pm${tex(w)}i\\), and \\(e^{At} = \\begin{bmatrix}\\cos ${tex(w)}t & -\\sin ${tex(w)}t\\\\ \\sin ${tex(w)}t & \\cos ${tex(w)}t\\end{bmatrix}\\), the <b>rotation matrix</b> through the angle \\(\\theta = ${tex(w)}t\\). Rotations satisfy \\(R(\\theta)^{-1} = R(\\theta)^T = R(-\\theta)\\), \\(\\det R = 1\\) and \\(R(\\theta)R(\\varphi) = R(\\theta + \\varphi)\\), and they preserve length. With \\(\\theta = ${num(th)}\\): \\(x = (${num(x[0])}, ${num(x[1])})\\), and \\(\\|x\\| = \\|x(0)\\| = ${num(Math.hypot(...x0))}\\).</p>`,
      verify: () => { let y = x0.slice(); const N = 4000, h = t / N; for (let i = 0; i < N; i++) { const f = z => [-w * z[1], w * z[0]]; const k1 = f(y), k2 = f([y[0] + h / 2 * k1[0], y[1] + h / 2 * k1[1]]), k3 = f([y[0] + h / 2 * k2[0], y[1] + h / 2 * k2[1]]), k4 = f([y[0] + h * k3[0], y[1] + h * k3[1]]); y = [0, 1].map(k => y[k] + h / 6 * (k1[k] + 2 * k2[k] + 2 * k3[k] + k4[k])); } return nearR(y[0], x[0], 1e-6) && nearR(y[1], x[1], 1e-6); } };
  });

  // ======================= Z TRANSFORM =======================
  const zsum = (x, z0, N = 400) => { let s = 0; for (let n = 0; n < N; n++) s += x(n) / z0 ** n; return C(s); };
  const AS = [0.5, -0.5, 0.25, -0.25, 0.75, 2, -2, 1.5];
  reg("z-pairs", "Z-transform pairs and properties", "z-transform", () => {
    const v = R.int(0, 3);
    if (v === 0 || v === 1) {
      const a = R.pick(AS), c = R.nz(-4, 4), z0 = R.pick([3, 4, 5, -3, 2.5].filter(z => Math.abs(z) > Math.abs(a) + 0.4));
      const val = v === 0 ? c * z0 / (z0 - a) : c * a * z0 / (z0 - a) ** 2;
      const body = v === 0 ? `${c === 1 ? "" : c === -1 ? "-" : c}(${tex(a)})^n` : `${c === 1 ? "" : c === -1 ? "-" : c}\\,n(${tex(a)})^n`;
      return { q: `<p>Find the Z transform \\(X(z) = \\sum_{n\\ge0}x[n]z^{-n}\\) of \\(x[n] = ${body}\\) (\\(n \\ge 0\\)), and evaluate \\(X(${tex(z0)})\\).</p>`,
        fields: [fld(`X(${tex(z0)})`, val)],
        sol: v === 0 ? `<p>A geometric series: \\(\\sum_n (${tex(a)}/z)^n = \\frac{1}{1 - ${tex(a)}z^{-1}} = \\frac{z}{z - ${tex(a)}}\\), converging for \\(|z| &gt; ${tex(Math.abs(a))}\\). So \\(X(z) = \\frac{${c}z}{z - ${tex(a)}}\\) and \\(X(${tex(z0)}) = ${num(val)}\\). This is the discrete twin of \\(e^{pt} \\leftrightarrow \\frac{1}{s-p}\\): a pole at \\(z = ${tex(a)}\\).</p>`
          : `<p>Differentiate \\(\\sum a^nz^{-n} = \\frac{z}{z-a}\\) with respect to \\(a\\) and multiply by \\(a\\): \\(\\sum na^nz^{-n} = \\frac{az}{(z-a)^2}\\) (a double pole, like \\(te^{pt} \\leftrightarrow \\frac{1}{(s-p)^2}\\)). So \\(X(${tex(z0)}) = \\frac{${c}\\cdot${tex(a)}\\cdot${tex(z0)}}{(${tex(z0)} - ${tex(a)})^2} = ${num(val)}\\).</p>`,
        verify: () => nearR(zsum(n => (v === 0 ? c : c * n) * a ** n, z0).re, val, 1e-8) };
    }
    if (v === 2) {
      const a = R.pick([0.5, -0.5, 0.25, 2]), k = R.int(1, 3), z0 = R.pick([3, 4, -4]);
      const val = z0 ** (-k) * z0 / (z0 - a);
      return { q: `<p>\\(x[n] = (${tex(a)})^{n-${k}}\\) for \\(n \\ge ${k}\\) and \\(0\\) for \\(n &lt; ${k}\\). Find \\(X(z)\\) and evaluate \\(X(${z0})\\).</p>`, fields: [fld(`X(${z0})`, val)],
        sol: `<p>This is \\(a^n\\) delayed by ${k} steps. A delay of \\(k\\) multiplies by \\(z^{-k}\\) (the discrete version of \\(e^{-sT}\\)): \\(X(z) = z^{-${k}}\\frac{z}{z - ${tex(a)}} = \\frac{1}{z^{${k - 1}}(z - ${tex(a)})}\\). At \\(z = ${z0}\\): \\(${num(val)}\\).</p>`,
        verify: () => nearR(zsum(n => (n >= k ? a ** (n - k) : 0), z0).re, val, 1e-8) };
    }
    const p = R.pick([-1, -2, -0.5, -4, 1, 0.5]), T = R.pick([0.1, 0.25, 0.5, 1]), a = Math.exp(p * T);
    return { q: `<p>\\(g(t) = e^{${tex(p)}t}\\) is sampled every \\(T = ${T}\\) s: \\(x[n] = g(nT)\\). Find the pole \\(a\\) of \\(X(z) = \\frac{z}{z - a}\\), and \\(|a|\\).</p>`, fields: [fld("a", a), fld("|a|", Math.abs(a))],
      sol: `<p>\\(x[n] = e^{${tex(p)}nT} = (e^{${tex(p)}T})^n\\), so \\(a = e^{pT} = e^{${tex(p * T)}} = ${num(a)}\\). Sampling maps an \\(s\\)-plane pole \\(p\\) to \\(z = e^{pT}\\): the left half-plane \\(\\Re p &lt; 0\\) goes inside the unit circle, the imaginary axis onto it, the right half-plane outside. ${p < 0 ? "Here \\(|a| &lt; 1\\): stable, as \\(g\\) is." : "Here \\(|a| &gt; 1\\): unstable, as \\(g\\) is."}</p>`,
      verify: () => nearR(Math.abs(a) < 1 ? -1 : 1, p < 0 ? -1 : 1) };
  });

  reg("z-inverse", "Inverse Z transform by partial fractions", "z-transform", () => {
    const [a, b] = R.shuffle(AS.filter(x => Math.abs(x) <= 2)).slice(0, 2);
    if (a === b) return null;
    const al = R.int(0, 2), be = R.nz(-3, 3);
    const A = (al * a + be) / (a - b), B = (al * b + be) / (b - a);
    const x = n => A * a ** n + B * b ** n;
    const numer = al ? `${al === 1 ? "" : al}z^2 ${be < 0 ? "-" : "+"} ${Math.abs(be) === 1 ? "" : Math.abs(be)}z` : `${be === 1 ? "" : be === -1 ? "-" : be}z`;
    const den = `(z ${a < 0 ? "+" : "-"} ${tex(Math.abs(a))})(z ${b < 0 ? "+" : "-"} ${tex(Math.abs(b))})`;
    return { q: `<p>Find \\(x[n]\\) for \\(X(z) = ${fr(numer, den)}\\), written as \\(x[n] = A(${tex(a)})^n + B(${tex(b)})^n\\). Enter \\(A\\), \\(B\\) and \\(x[3]\\).</p>`,
      fields: [fld("A", A), fld("B", B), fld("x[3]", x(3))],
      sol: `<p>Expand \\(X(z)/z\\), not \\(X(z)\\), so that each term keeps a factor \\(z\\) and matches \\(\\frac{z}{z-a} \\leftrightarrow a^n\\):</p>$$\\frac{X(z)}{z} = \\frac{${al ? (al === 1 ? "" : al) + "z" : ""}${al ? (be < 0 ? " - " : " + ") + Math.abs(be) : be}}{${den}} = \\frac{A}{z - ${tex(a)}} + \\frac{B}{z - ${tex(b)}},$$<p>by cover-up \\(A = \\frac{${al ? tex(al * a) + (be < 0 ? " - " : " + ") + Math.abs(be) : be}}{${tex(a)} - (${tex(b)})} = ${tex(A)}\\), \\(B = ${tex(B)}\\). So \\(x[n] = ${tex(A)}(${tex(a)})^n + ${tex(B)}(${tex(b)})^n\\) and \\(x[3] = ${num(x(3))}\\). Check with long division: \\(x[0] = ${tex(x(0))}\\), \\(x[1] = ${tex(x(1))}\\).</p>`,
      verify: () => { // power series of (α + β z^{-1}) / (1 − (a+b) z^{-1} + ab z^{-2})
        const s = []; for (let n = 0; n < 6; n++) s[n] = (n === 0 ? al : n === 1 ? be : 0) + (a + b) * (s[n - 1] || 0) - a * b * (s[n - 2] || 0);
        return s.every((v, n) => nearR(v, x(n), 1e-9)); } };
  });

  // y[n] = c1 y[n−1] − c2 y[n−2] + b0 u[n] + b1 u[n−1]
  function diffSys() {
    const [p1, p2] = R.shuffle([0.5, -0.5, 0.25, -0.25, 0.75, 1.5, 2, 0.2]).slice(0, 2);
    const c1 = p1 + p2, c2 = p1 * p2, b0 = R.nz(-3, 3), b1 = R.int(-3, 3);
    const n = [b0, b1, 0], d = [1, -c1, c2];
    const eqTex = `y[n] ${c1 === 0 ? "" : (c1 > 0 ? "- " : "+ ") + tex(Math.abs(c1)) + "\\,y[n-1]"} ${c2 === 0 ? "" : (c2 > 0 ? "+ " : "- ") + tex(Math.abs(c2)) + "\\,y[n-2]"} = ${lin([[b0, "u[n]"], [b1, "u[n-1]"]])}`;
    const h = N => { const y = []; for (let k = 0; k <= N; k++) y[k] = c1 * (y[k - 1] || 0) - c2 * (y[k - 2] || 0) + (k === 0 ? b0 : 0) + (k === 1 ? b1 : 0); return y; };
    return { p1, p2, c1, c2, b0, b1, n, d, eqTex, h, G: z => CX.div(CX.polyval(n, z), CX.polyval(d, z)) };
  }
  reg("z-diff", "Difference equations: G(z), poles and stability", "z-transform", () => {
    const S = diffSys(), pm = Math.max(Math.abs(S.p1), Math.abs(S.p2)), stable = pm < 1, G1 = S.G(C(1)).re, h = S.h(3);
    return { q: `<p>A discrete-time system obeys \\(${S.eqTex}\\) with zero initial conditions. Find the largest pole magnitude of \\(G(z) = Y(z)/U(z)\\), the impulse response \\(h[2]\\), and the final value of the unit-step response (enter 0 if it has none).</p>`,
      fields: [fld("max |pole|", pm), fld("h[2]", h[2]), fld("y(∞) for u = 1", stable ? G1 : 0)],
      sol: `<p>Transform with \\(y[n-k] \\leftrightarrow z^{-k}Y(z)\\): \\(G(z) = \\frac{${lin([[S.b0, ""], [S.b1, "z^{-1}"]])}}{${lin([[1, ""], [-S.c1, "z^{-1}"], [S.c2, "z^{-2}"]])}} = \\frac{${ptex(S.n, "z")}}{${ptex(S.d, "z")}}\\). The poles are the roots of \\(${ptex(S.d, "z")}\\): \\(${tex(S.p1)}\\) and \\(${tex(S.p2)}\\), so the largest magnitude is \\(${tex(pm)}\\). A discrete system is stable iff every pole lies strictly inside the unit circle, so this one is <b>${stable ? "stable" : "unstable"}</b>.</p><p>Impulse response by running the recursion with \\(u = \\delta\\): \\(h[0] = ${tex(h[0])}\\), \\(h[1] = ${tex(h[1])}\\), \\(h[2] = ${tex(h[2])}\\). ${stable ? `For a unit step the output settles at the DC gain \\(G(1) = \\frac{${S.b0 + S.b1}}{${tex(1 - S.c1 + S.c2)}} = ${tex(G1)}\\) (the discrete final value theorem: \\(\\lim y[n] = \\lim_{z\\to1}(z-1)Y(z)\\)).` : "The step response grows without bound, so there is no final value."}</p>`,
      verify: () => { const pr = CX.roots(S.d).map(abs); if (!nearR(Math.max(...pr), pm, 1e-7)) return false; if (!stable) return true; let y1 = 0, y2 = 0, u1 = 0, y = 0; for (let k = 0; k < 3000; k++) { y = S.c1 * y1 - S.c2 * y2 + S.b0 + S.b1 * u1; y2 = y1; y1 = y; u1 = 1; } return nearR(y, G1, 1e-6); } };
  });
  reg("z-freq", "Discrete-time frequency response", "z-transform", () => {
    let S; do S = diffSys(); while (Math.max(Math.abs(S.p1), Math.abs(S.p2)) >= 1);
    const th = R.pick([PI / 4, PI / 3, PI / 2, 2 * PI / 3, PI]), Gw = S.G(CX.polar(1, th)), A = R.nz(1, 4);
    const thT = CX.angTex(th);
    return { q: `<p>The stable system \\(${S.eqTex}\\) is driven by \\(u[n] = ${A === 1 ? "" : A}\\cos(${thT}\\,n)\\). Its steady-state output is \\(M\\cos(${thT}\\,n + \\phi)\\). Find \\(M\\) and \\(\\phi\\).</p>`,
      fields: [fld("M", A * abs(Gw)), fld("φ (rad)", arg(Gw), "ang")],
      sol: `<p>For \\(u[n] = e^{i\\theta n}\\), a stable system settles to \\(G(e^{i\\theta})e^{i\\theta n}\\): the frequency response is \\(G\\) on the unit circle, just as \\(G(i\\omega)\\) is \\(G\\) on the imaginary axis. With \\(G(z) = \\frac{${ptex(S.n, "z")}}{${ptex(S.d, "z")}}\\) and \\(z = e^{i${thT}} = ${CX.str(CX.polar(1, th), 4)}\\): \\(G = ${CX.str(Gw, 4)}\\). So \\(M = ${A}\\cdot${num(abs(Gw))} = ${num(A * abs(Gw))}\\) and \\(\\phi = ${num(arg(Gw))}\\) rad. Discrete frequencies repeat every \\(2\\pi\\), and \\(\\theta = \\pi\\) (alternating \\(\\pm1\\)) is the highest.</p>`,
      verify: () => { let y1 = 0, y2 = 0, u1 = 0, y = 0, N = 2000; for (let k = 0; k <= N; k++) { const u = A * Math.cos(th * k); y = S.c1 * y1 - S.c2 * y2 + S.b0 * u + S.b1 * u1; y2 = y1; y1 = y; u1 = u; } return nearR(y, A * abs(Gw) * Math.cos(th * N + arg(Gw)), 1e-6); } };
  });

  // ======================= FINAL REVIEW-SESSION TYPES =======================
  // All-pass design: pick a so that (a − s)/(a + s) shifts a sinusoid by a given phase and keeps DC.
  reg("rv-allpass", "Designing an all-pass filter for a phase shift", "filters", () => {
    const w = R.pick([1, 2, 3, 4, 5]), A0 = R.int(1, 6), B = R.nz(-5, 5), lag = R.pick([PI / 2, PI / 2, PI / 3, 2 * PI / 3]), isSin = Math.random() < 0.6;
    const a = w / Math.tan(lag / 2), wt = w === 1 ? "t" : `${w}t`, lagT = { [PI / 2]: "\\pi/2", [PI / 3]: "\\pi/3", [2 * PI / 3]: "2\\pi/3" }[lag];
    const uT = `${A0} ${B < 0 ? "-" : "+"} ${Math.abs(B) === 1 ? "" : Math.abs(B)}\\${isSin ? "sin" : "cos"}(${wt})`;
    let yT;
    if (lag === PI / 2) { // sin(x − π/2) = −cos x, cos(x − π/2) = sin x
      const c = isSin ? -B : B; yT = `${A0} ${c < 0 ? "-" : "+"} ${Math.abs(c) === 1 ? "" : Math.abs(c)}\\${isSin ? "cos" : "sin"}(${wt})`;
    } else yT = `${A0} ${B < 0 ? "-" : "+"} ${Math.abs(B) === 1 ? "" : Math.abs(B)}\\${isSin ? "sin" : "cos"}(${wt} - ${lagT})`;
    return { q: `<p>The input is \\(u(t) = ${uT}\\). Find an all-pass filter \\(B(s) = \\dfrac{a - s}{a + s}\\) (\\(a &gt; 0\\)) whose steady-state response is \\(y_{ss}(t) = ${yT}\\). Enter \\(a\\).</p>`,
      fields: [fld("a", a)],
      sol: `<p>An all-pass filter has \\(|B(i\\omega)| = 1\\) at every frequency, so it only shifts phase. The DC term must pass unchanged, so we need \\(B(0) = 1\\). That rules out \\(\\frac{s - a}{s + a}\\), which has \\(B(0) = -1\\) and would flip the sign of the constant ${A0}.</p><p>${lag === PI / 2 ? `Rewrite the target: ${isSin ? "\\(\\sin(x - \\pi/2) = -\\cos x\\)" : "\\(\\cos(x - \\pi/2) = \\sin x\\)"}, so \\(y_{ss}\\) is the input sinusoid delayed by \\(\\pi/2\\). ` : ""}By \\(y_{ss} = |B(i\\omega)|\\,(\\cdot)(\\omega t + \\angle B(i\\omega))\\) we need \\(\\angle B(i${w}) = -${lagT}\\).</p><p>For \\(B = \\frac{a - s}{a + s}\\), the numerator angle is \\(-\\arctan(\\omega/a)\\) and the denominator angle is \\(+\\arctan(\\omega/a)\\), so \\(\\angle B(i\\omega) = -2\\arctan(\\omega/a)\\). Set \\(2\\arctan(${w}/a) = ${lagT}\\): \\(${w}/a = \\tan(${lag === PI / 2 ? "\\pi/4" : lag === PI / 3 ? "\\pi/6" : "\\pi/3"})\\), so</p>$$a = ${lag === PI / 2 ? w : lag === PI / 3 ? `${w}\\sqrt3` : `${w}/\\sqrt3`} \\approx ${num(a)},\\qquad B(s) = \\frac{${num(a)} - s}{${num(a)} + s}.$$`,
      verify: () => { const Bw = CX.div(C(a, -w), C(a, w)); return nearR(abs(Bw), 1) && nearR(CX.wrap(arg(Bw) + lag), 0, 1e-9); } };
  });

  // Reading a second-order Bode plot: ωn from the corner, ζ from the resonant peak, and the asymptotic response.
  reg("rv-bode-read", "Reading a second-order Bode plot", "bode", () => {
    const wn = R.pick([2, 5, 10, 20, 50]), zeta = R.pick([0.01, 0.02, 0.025, 0.05, 0.1]);
    const peak = 1 / (2 * zeta * Math.sqrt(1 - zeta * zeta)), P = Math.round(200 * Math.log10(peak)) / 10;
    const r = R.pick([0.05, 0.2, 0.5, 2, 5, 11, 20]), w = wn * r, U = R.int(1, 6);
    const mag = r <= 1 ? 1 : 1 / (r * r);
    const phDeg = r <= 0.1 ? 0 : r >= 10 ? -180 : -90 * (1 + Math.log10(r));
    return { q: `<p>The Bode magnitude of \\(G(s) = \\dfrac{\\omega_n^2}{s^2 + 2\\zeta\\omega_ns + \\omega_n^2}\\) is flat at 0 dB at low frequency. Its straight-line asymptotes meet at \\(\\omega = ${wn}\\) rad/s, after which they fall at \\(-40\\) dB/decade, and the true curve has a sharp resonant peak of \\(${P}\\) dB. (i) Find \\(\\omega_n\\) and \\(\\zeta\\). (ii) Using the <b>asymptotic</b> plot (magnitude and the straight-line phase from \\(0^\\circ\\) at \\(\\omega_n/10\\) to \\(-180^\\circ\\) at \\(10\\omega_n\\)), find the steady-state output for \\(u = ${U}\\cos(${num(w)}t)\\) in the form \\(M\\cos(${num(w)}t + \\phi)\\).</p>`,
      fields: [fld("ωn", wn), fld("ζ", zeta, "num", 2e-3), fld("M", U * mag, "num", 0.01 * Math.min(1, U * mag)), fld("φ (degrees)", phDeg, "num", 0.01)],
      sol: `<p>(i) The asymptotes of a second-order factor break at \\(\\omega_n\\), so \\(\\omega_n = ${wn}\\) rad/s. For small \\(\\zeta\\) the peak is \\(|G(i\\omega_r)| = \\frac{1}{2\\zeta\\sqrt{1 - \\zeta^2}} \\approx \\frac{1}{2\\zeta}\\). \\(${P}\\) dB is a gain of \\(10^{${P}/20} \\approx ${num(10 ** (P / 20))}\\), so \\(\\zeta \\approx \\frac{1}{2\\cdot${num(10 ** (P / 20))}} \\approx ${num(1 / (2 * 10 ** (P / 20)))}\\), i.e. \\(\\zeta = ${zeta}\\) and \\(G(s) = \\frac{${wn * wn}}{s^2 + ${num(2 * zeta * wn)}s + ${wn * wn}}\\).</p><p>(ii) \\(\\omega/\\omega_n = ${num(r)}\\). ${r <= 1 ? "Below the corner the magnitude asymptote is 0 dB, gain 1." : `Above the corner the asymptote is \\(-40\\log_{10}(${num(r)}) = ${num(-40 * Math.log10(r))}\\) dB, gain \\((\\omega_n/\\omega)^2 = ${num(mag)}\\).`} ${r <= 0.1 ? "Below \\(\\omega_n/10\\) the phase asymptote is \\(0^\\circ\\)." : r >= 10 ? "Above \\(10\\omega_n\\) the phase asymptote is \\(-180^\\circ\\)." : `The phase line falls \\(90^\\circ\\) per decade through \\(-90^\\circ\\) at \\(\\omega_n\\): \\(\\phi = -90^\\circ(1 + \\log_{10}${num(r)}) = ${num(phDeg)}^\\circ\\).`} So</p>$$y_{ss}(t) \\approx ${num(U * mag)}\\cos\\big(${num(w)}t ${phDeg === 0 ? "" : `- ${num(-phDeg)}^\\circ`}\\big).$$<p>The exact values (from \\(G(i\\omega)\\)) are \\(M = ${num(U * abs(CX.div(C(wn * wn), C(wn * wn - w * w, 2 * zeta * wn * w))))}\\) and \\(\\phi = ${num(arg(CX.div(C(wn * wn), C(wn * wn - w * w, 2 * zeta * wn * w))) * 180 / PI)}^\\circ\\); the asymptotes are least accurate near \\(\\omega_n\\), where the resonance lives.</p>`,
      verify: () => nearR(1 / (2 * zeta * Math.sqrt(1 - zeta * zeta)), abs(CX.div(C(wn * wn), C(wn * wn * (1 - 2 * zeta * zeta) - wn * wn, 2 * zeta * wn * wn * Math.sqrt(1 - 2 * zeta * zeta))))) && nearR(1 / (2 * 10 ** (P / 20)), zeta, 0.02) };
  });

  // Realizing a proper G(s) with equal degrees and a non-monic denominator.
  reg("rv-realize", "Realizing a proper G(s): divide, then the canonical form", "state-space", () => {
    const k = R.pick([2, 2, 3, 4]), d = [1, R.int(-3, 4), R.int(-3, 4), R.nz(-4, 5)], D = R.nz(-3, 3), rr = [R.int(-8, 8), R.int(-8, 8), R.nz(-8, 8)];
    const num3 = addP(d.map(x => D * x), rr).map(x => k * x), den3 = d.map(x => k * x);
    const asc = p => { const c = p.slice().reverse(), t = []; c.forEach((x, i) => { if (x) t.push([x, i === 0 ? "" : i === 1 ? "s" : `s^${i}`]); }); return lin(t); };
    const Cr = rr.slice().reverse(), Ar = d.slice(1).reverse().map(x => -x); // C = [r0 r1 r2], last row of A = [−d0 −d1 −d2]
    const A = [[0, 1, 0], [0, 0, 1], Ar];
    return { q: `<p>Find a state-space realization of</p>$$G(s) = \\frac{${asc(num3)}}{${asc(den3)}}$$<p>in controllable canonical form: \\(A = \\begin{bmatrix}0&amp;1&amp;0\\\\0&amp;0&amp;1\\\\a_1&amp;a_2&amp;a_3\\end{bmatrix}\\), \\(B = \\begin{bmatrix}0\\\\0\\\\1\\end{bmatrix}\\), \\(C = [c_1\\ c_2\\ c_3]\\), and \\(D\\). Enter \\(D, c_1, c_2, c_3, a_1, a_2, a_3\\).</p>`,
      fields: [fld("D", D), fld("c₁", Cr[0]), fld("c₂", Cr[1]), fld("c₃", Cr[2]), fld("a₁", Ar[0]), fld("a₂", Ar[1]), fld("a₃", Ar[2])],
      sol: `<p><b>1. Sort and make the denominator monic.</b> Write both in descending powers and divide top and bottom by ${k}:</p>$$G = \\frac{${ptex(num3)}}{${ptex(den3)}} = \\frac{${ptex(num3.map(x => x / k))}}{${ptex(d)}}.$$<p><b>2. Split off the direct term.</b> The degrees are equal, so \\(D = G(\\infty) = ${D}\\) (ratio of the leading coefficients). Subtract \\(${D}\\times\\)denominator from the numerator:</p>$$G = ${D} + \\frac{${ptex(rr)}}{${ptex(d)}}.$$<p><b>3. Read off the canonical form.</b> The last row of \\(A\\) is minus the denominator coefficients in ascending order, \\([${Ar.join(",\\ ")}]\\), and \\(C\\) is the strictly proper numerator in ascending order:</p>$$A = ${mat(A)},\\quad B = \\begin{bmatrix}0\\\\0\\\\1\\end{bmatrix},\\quad C = ${mat([Cr])},\\quad D = ${D}.$$<p>Check: \\((sI - A)^{-1}B = \\frac{1}{d(s)}[1,\\ s,\\ s^2]^T\\), so \\(C(sI-A)^{-1}B + D\\) rebuilds \\(G\\). Forgetting to divide by ${k} first, or forgetting \\(D\\), are the two classic mistakes.</p>`,
      verify: () => { const s0 = C(0.3, 1.1), Z = A.map((r, i) => r.map((x, j) => CX.sub(i === j ? s0 : C(0), C(x)))), dz = cdet(Z);
        const x3 = CX.div(cdet(Z.map((r, i) => r.map((z, j) => (j === 2 ? C(i === 2 ? 1 : 0) : z)))), dz), x2 = CX.div(cdet(Z.map((r, i) => r.map((z, j) => (j === 1 ? C(i === 2 ? 1 : 0) : z)))), dz), x1 = CX.div(cdet(Z.map((r, i) => r.map((z, j) => (j === 0 ? C(i === 2 ? 1 : 0) : z)))), dz);
        const Gs = CX.add(CX.add(CX.add(CX.mul(Cr[0], x1), CX.mul(Cr[1], x2)), CX.mul(Cr[2], x3)), C(D));
        return CX.near(Gs, CX.div(CX.polyval(num3, s0), CX.polyval(den3, s0)), 1e-9); } };
  });

  // Two-mass system driven by u = U0 + U1 cos ωt: steady state of one coordinate.
  reg("rv-msd-sin", "Steady state of Mq̈ + Φq̇ + Kq = bu to a constant plus a sinusoid", "msd", () => {
    const { M, K, P } = chain2({ damped: true }), b = [R.int(0, 3), R.int(0, 3)], i = R.int(0, 1), w = R.pick([1, 1, 2]), U0 = R.nz(-3, 3), U1 = R.nz(-3, 3);
    if (!b[0] && !b[1]) return null;
    const e = (a, c) => [M[a][c], P[a][c], K[a][c]], d = detPoly2(M, P, K);
    if (Math.max(...CX.roots(d).map(z => z.re)) > -0.1) return null; // a very slow transient would not be a fair "steady state" problem
    const adj = [[e(1, 1), e(0, 1).map(x => -x)], [e(1, 0).map(x => -x), e(0, 0)]];
    const N = addP(adj[i][0].map(x => x * b[0]), adj[i][1].map(x => x * b[1]));
    const g0 = N[N.length - 1] / d[d.length - 1], Gw = CX.div(CX.polyval(N, C(0, w)), CX.polyval(d, C(0, w)));
    const dc = U0 * g0, cc = U1 * Gw.re, ss = -U1 * Gw.im, wt = w === 1 ? "t" : `${w}t`;
    return { q: `<p>\\(M\\ddot q + \\Phi\\dot q + Kq = bu\\) with \\(M = ${mat(M)}\\), \\(\\Phi = ${mat(P)}\\), \\(K = ${mat(K)}\\), \\(b = ${vec(b)}\\), and \\(u(t) = ${lin([[U0, ""], [U1, `\\cos ${wt}`]])}\\). Write the steady state of \\(q_${i + 1}\\) as \\(q_{${i + 1},ss}(t) = c_0 + c_1\\cos ${wt} + c_2\\sin ${wt}\\). Enter \\(c_0, c_1, c_2\\).</p>`,
      fields: [fld("c₀", dc), fld("c₁", cc), fld("c₂", ss)],
      sol: `<p>\\(M, \\Phi, K\\) are positive definite, so the system is stable and a steady state exists. With \\(Z(s) = s^2M + s\\Phi + K\\), \\(Q = Z^{-1}bU\\) and \\(Z^{-1} = \\operatorname{adj}Z/\\det Z\\):</p>$$G_${i + 1}(s) = \\frac{Q_${i + 1}}{U} = \\frac{${ptex(N)}}{${ptex(d)}}.$$<p><b>Constant part:</b> \\(G_${i + 1}(0) = ${tex(g0)}\\) (equivalently \\((K^{-1}b)_${i + 1}\\)), so \\(c_0 = ${tex(U0)}\\cdot${tex(g0)} = ${num(dc)}\\).</p><p><b>Sinusoid:</b> \\(G_${i + 1}(i${w}) = ${CX.str(Gw, 4)}\\). The response to \\(${U1}\\cos ${wt}\\) is \\(${U1}\\,\\Re\\{G_${i + 1}(i${w})e^{i${wt}}\\} = ${U1}\\big(\\Re G\\cos ${wt} - \\Im G\\sin ${wt}\\big)\\), so \\(c_1 = ${num(cc)}\\), \\(c_2 = ${num(ss)}\\). (Amplitude \\(${num(Math.hypot(cc, ss))}\\), phase \\(\\angle G = ${num(arg(Gw))}\\) rad.) The velocity \\(\\dot q_{${i + 1}}\\) uses \\(sG_${i + 1}\\), or just differentiate.</p>`,
      verify: () => { // simulate the 4-state system with RK4 until the transient dies out
        const Mi = inv2(M), f = (t, x) => { const q = [x[0], x[1]], v = [x[2], x[3]], u = U0 + U1 * Math.cos(w * t), r = [0, 1].map(k => b[k] * u - K[k][0] * q[0] - K[k][1] * q[1] - P[k][0] * v[0] - P[k][1] * v[1]), a = mv(Mi, r); return [v[0], v[1], a[0], a[1]]; };
        let x = [0, 0, 0, 0], t = 0; const h = 0.004, T = 160;
        while (t < T - 1e-9) { const k1 = f(t, x), k2 = f(t + h / 2, x.map((y, j) => y + h / 2 * k1[j])), k3 = f(t + h / 2, x.map((y, j) => y + h / 2 * k2[j])), k4 = f(t + h, x.map((y, j) => y + h * k3[j])); x = x.map((y, j) => y + h / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j])); t += h; }
        return nearR(x[i], dc + cc * Math.cos(w * t) + ss * Math.sin(w * t), 1e-4); } };
  });

  // ======================= SCOPE GAPS: objectives that had a lesson section but no generator =======================
  const regX = (id, title, lesson, exam, group, gen) => QZ.register(id, { title, exam, group, lesson }, gen);
  const angD = th => num(th) + "\\text{ rad}";

  // Ch 2.1: harmonic form f = a0 + Σ γk cos(kω0t − ψk)
  regX("fs-harmonic", "Harmonic form: γₖ and ψₖ", "fourier-series", 1, "Fourier series", () => {
    const w0 = R.pick([1, 2, PI]), k = R.int(1, 4), w0T = w0 === PI ? "\\pi " : w0 === 1 ? "" : String(w0);
    const v = R.int(0, 1);
    if (v === 0) {
      const al = R.nz(-5, 5), be = R.nz(-5, 5), a0 = R.int(-3, 3), g = Math.hypot(al, be), ps = Math.atan2(be, al);
      const kt = `${k === 1 ? "" : k}${w0T}t`;
      return { q: `<p>\\(f(t) = ${lin([[a0, ""], [al, `\\cos ${kt}`], [be, `\\sin ${kt}`]])}\\). Write it in harmonic form \\(f = a_0 + \\sum\\gamma_k\\cos(k\\omega_0t - \\psi_k)\\) (with \\(\\omega_0 = ${w0T || "1"}\\)). Enter \\(\\gamma_{${k}}\\), \\(\\psi_{${k}}\\) (rad, in \\((-\\pi, \\pi]\\)) and \\(a_{${k}}\\) of the exponential form \\(\\sum a_ke^{-ik\\omega_0t}\\).</p>`,
        fields: [fld(`γ_${k}`, g), fld(`ψ_${k}`, ps, "ang"), fld(`a_${k}`, C(al / 2, be / 2), "cx")],
        sol: `<p>\\(\\alpha_{${k}} = ${al}\\), \\(\\beta_{${k}} = ${be}\\). Since \\(\\gamma\\cos(x - \\psi) = \\gamma\\cos\\psi\\cos x + \\gamma\\sin\\psi\\sin x\\), we need \\(\\gamma\\cos\\psi = \\alpha\\), \\(\\gamma\\sin\\psi = \\beta\\):</p>$$\\gamma_{${k}} = \\sqrt{\\alpha^2 + \\beta^2} = \\sqrt{${al * al + be * be}} \\approx ${num(g)},\\qquad \\psi_{${k}} = \\angle(\\alpha + i\\beta) = \\angle(${al} ${be < 0 ? "-" : "+"} ${Math.abs(be)}i) \\approx ${angD(ps)}.$$<p>Watch the quadrant: \\(\\arctan(\\beta/\\alpha)\\) alone is wrong when \\(\\alpha &lt; 0\\). The exponential form: \\(a_k = \\frac{\\alpha_k + i\\beta_k}{2} = ${CX.str(C(al / 2, be / 2))}\\), \\(a_{-k} = \\overline{a_k}\\), and \\(\\gamma_k = 2|a_k|\\), \\(\\psi_k = \\angle a_k\\).</p>`,
        verify: () => [0.3, 1.1, 2.7].every(t => nearR(g * Math.cos(k * w0 * t - ps), al * Math.cos(k * w0 * t) + be * Math.sin(k * w0 * t), 1e-9)) };
    }
    const ak = C(R.nz(-4, 4) / 2, R.int(-4, 4) / 2), g = 2 * abs(ak), ps = arg(ak);
    return { q: `<p>A real periodic signal with \\(\\omega_0 = ${w0T || "1"}\\) has the exponential Fourier coefficient \\(a_{${k}} = ${CX.str(ak)}\\) (convention \\(f = \\sum a_ke^{-ik\\omega_0t}\\)). Find \\(a_{-${k}}\\), the cosine–sine coefficients \\(\\alpha_{${k}}, \\beta_{${k}}\\), and the harmonic amplitude \\(\\gamma_{${k}}\\) and phase \\(\\psi_{${k}}\\).</p>`,
      fields: [fld(`a_-${k}`, CX.conj(ak), "cx"), fld(`α_${k}`, 2 * ak.re), fld(`β_${k}`, 2 * ak.im), fld(`γ_${k}`, g), fld(`ψ_${k}`, ps, "ang")],
      sol: `<p>For a <b>real</b> signal, \\(a_{-k} = \\overline{a_k} = ${CX.str(CX.conj(ak))}\\). Then \\(\\alpha_k = a_k + a_{-k} = 2\\Re a_k = ${num(2 * ak.re)}\\) and \\(\\beta_k = i(a_{-k} - a_k) = 2\\Im a_k = ${num(2 * ak.im)}\\). Harmonic form: \\(\\gamma_k = 2|a_k| = ${num(g)}\\), \\(\\psi_k = \\angle a_k = ${angD(ps)}\\). Check: \\(a_ke^{-ik\\omega_0t} + \\overline{a_k}e^{ik\\omega_0t} = 2\\Re\\{a_ke^{-ik\\omega_0t}\\} = 2|a_k|\\cos(k\\omega_0t - \\angle a_k)\\).</p>`,
      verify: () => [0.4, 1.3].every(t => nearR(2 * CX.mul(ak, CX.polar(1, -k * w0 * t)).re, g * Math.cos(k * w0 * t - ps), 1e-9)) };
  });

  // Ch 2.4 / Ch 1.3: truncation error ‖f − p_n‖² = ‖f‖² − Σ_{|k|≤n}|a_k|²
  regX("fs-trunc", "Truncation error of a Fourier series", "fourier-series", 1, "Fourier series", () => {
    const W = R.pick(root.GH.WAVES.filter(w => ["square", "triangle", "saw", "saw1", "pulse", "halfsin"].includes(w.name)));
    const A = W.A ? R.pick([1, 2, 3]) : 1, n = R.int(1, 3), a = k => W.a(k, A);
    const name = W.A ? W.desc.replace("A", tex(A)).replace("−A", "−" + tex(A)) : W.desc;
    let kept = 0; const terms = [];
    for (let k = -n; k <= n; k++) { const m = abs(a(k)) ** 2; kept += m; if (m > 1e-14) terms.push(k); }
    const tot = W.n2(A), err = tot - kept;
    return { q: `<p>Let ${name}, \\(f = \\sum a_ke^{-ik\\omega_0t}\\) with \\(${W.ak}\\). Approximate \\(f\\) by the truncated series \\(p_{${n}} = \\sum_{|k|\\le${n}}a_ke^{-ik\\omega_0t}\\). Find \\(\\|f\\|^2 = \\frac1\\tau\\int_0^\\tau|f|^2dt\\), the power captured \\(\\|p_{${n}}\\|^2\\), and the mean-square error \\(\\|f - p_{${n}}\\|^2\\).</p>`,
      fields: [fld("‖f‖²", tot), fld(`‖p_${n}‖²`, kept), fld("error ‖f − p‖²", err, "num", 0.01 * Math.min(1, err))],
      sol: `<p>\\(\\|f\\|^2\\) comes from the time domain: \\(\\frac1\\tau\\int_0^\\tau|f|^2dt = ${num(tot)}\\). The truncated sum keeps the coefficients with \\(|k| \\le ${n}\\); the nonzero ones are \\(k = ${terms.join(", ")}\\), so</p>$$\\|p_{${n}}\\|^2 = \\sum_{|k|\\le${n}}|a_k|^2 = ${terms.map(k => num(abs(a(k)) ** 2)).join(" + ")} = ${num(kept)}.$$<p>Because the \\(e^{-ik\\omega_0t}\\) are orthogonal, \\(p_{${n}}\\) is the best approximation of this degree and the error is what is left over (Parseval):</p>$$\\|f - p_{${n}}\\|^2 = \\|f\\|^2 - \\sum_{|k|\\le${n}}|a_k|^2 = \\sum_{|k|&gt;${n}}|a_k|^2 \\approx ${num(err)}\\quad(${num(100 * err / tot)}\\%\\text{ of the power}).$$<p>${W.name === "triangle" ? "The triangle is continuous, so \\(|a_k| \\sim 1/k^2\\) and the error falls fast." : W.name === "halfsin" ? "The half-wave sine is continuous, so the error is already small." : "The signal jumps, so \\(|a_k| \\sim 1/k\\): the error falls slowly, and near the jump the partial sums overshoot by about 9% (Gibbs) no matter how many terms are kept, even though the mean-square error goes to 0."}</p>`,
      verify: () => { const N = 40000, h = W.tau / N, w0 = 2 * PI / W.tau; let e = 0, f2 = 0;
        for (let i = 0; i < N; i++) { const t = (i + 0.5) * h, fv = W.f(t, A); let p = C(0); for (let k = -n; k <= n; k++) p = CX.add(p, CX.mul(a(k), CX.polar(1, -k * w0 * t))); e += (fv - p.re) ** 2 + p.im ** 2; f2 += fv * fv; }
        return nearR(e * h / W.tau, err, 2e-3) && nearR(f2 * h / W.tau, tot, 1e-3); } };
  });

  // Ch 5.1: e^{At} from its series definition (nilpotent A), and L{e^{At}} = (sI − A)⁻¹
  regX("ss-series", "e^{At} from the series definition", "state-space", 3, "State space", () => {
    if (Math.random() < 0.5) {
      const a = R.nz(-3, 3), b = R.int(-3, 3), c = R.nz(-3, 3), t = R.pick([1, 2, 0.5]), A = [[0, a, b], [0, 0, c], [0, 0, 0]];
      const e13 = b * t + a * c * t * t / 2;
      return { q: `<p>\\(A = ${mat(A)}\\). Use the definition \\(e^{At} = \\sum_{k\\ge0}\\frac{(At)^k}{k!}\\) to find \\(e^{At}\\). Enter the entries \\((e^{At})_{12}\\) and \\((e^{At})_{13}\\) at \\(t = ${tex(t)}\\), and the eigenvalue(s) of \\(A\\).</p>`,
        fields: [fld("(1,2) entry", a * t), fld("(1,3) entry", e13), fld("eigenvalue", 0)],
        sol: `<p>\\(A\\) is strictly upper triangular, so it is <b>nilpotent</b>: \\(A^2 = ${mat([[0, 0, a * c], [0, 0, 0], [0, 0, 0]])}\\) and \\(A^3 = 0\\). The series stops after three terms:</p>$$e^{At} = I + At + \\frac{A^2t^2}{2} = \\begin{bmatrix}1 &amp; ${a}t &amp; ${b}t + ${tex(a * c / 2)}t^2\\\\ 0 &amp; 1 &amp; ${c}t\\\\ 0 &amp; 0 &amp; 1\\end{bmatrix}.$$<p>At \\(t = ${tex(t)}\\): \\((1,2) = ${num(a * t)}\\), \\((1,3) = ${num(e13)}\\). All eigenvalues are 0 (triangular, zero diagonal). That matches the Laplace view: \\(\\mathcal L\\{e^{At}\\} = (sI - A)^{-1}\\) has all its poles at \\(s = 0\\), the eigenvalues of \\(A\\), so the entries are polynomials in \\(t\\) (\\(1/s \\to 1\\), \\(1/s^2 \\to t\\), \\(1/s^3 \\to t^2/2\\)).</p>`,
        verify: () => { let E = [[1, 0, 0], [0, 1, 0], [0, 0, 1]], T = E.map(r => r.slice()); for (let k = 1; k < 25; k++) { T = T.map(r => [0, 1, 2].map(j => r.reduce((s2, x, m) => s2 + x * A[m][j] * t / k, 0))); E = E.map((r, i) => r.map((x, j) => x + T[i][j])); } return nearR(E[0][1], a * t, 1e-9) && nearR(E[0][2], e13, 1e-9); } };
    }
    const p = R.nz(-3, 3), q = R.pick([1, -1, 2, -2, 3, 4].filter(x => (p * p) % x === 0)), r = -p * p / q, t = R.pick([1, 2, 0.5]), A = [[p, q], [r, -p]];
    return { q: `<p>\\(A = ${mat(A)}\\). Compute \\(A^2\\), then use the series \\(e^{At} = I + At + \\frac{(At)^2}{2!} + \\cdots\\) to find \\(e^{At}\\). Enter the four entries of \\(e^{At}\\) at \\(t = ${tex(t)}\\).</p>`,
      fields: [fld("(1,1)", 1 + p * t), fld("(1,2)", q * t), fld("(2,1)", r * t), fld("(2,2)", 1 - p * t)],
      sol: `<p>\\(A^2 = \\begin{bmatrix}${p}^2 + (${q})(${tex(r)}) &amp; 0\\\\ 0 &amp; (${tex(r)})(${q}) + ${p}^2\\end{bmatrix} = 0\\) (in general \\(A^2 = (p^2 + qr)I\\) for this pattern, and \\(p^2 + qr = 0\\) here). So every higher power vanishes and</p>$$e^{At} = I + At = \\begin{bmatrix}1 + ${p}t &amp; ${q}t\\\\ ${tex(r)}t &amp; 1 - ${p}t\\end{bmatrix}.$$<p>At \\(t = ${tex(t)}\\) this gives the entries above. Check with Laplace: \\(\\det(sI - A) = s^2\\), so \\((sI - A)^{-1} = \\frac{1}{s^2}\\begin{bmatrix}s - ${p} &amp; ${q}\\\\ ${tex(r)} &amp; s + ${p}\\end{bmatrix}\\), a double pole at 0 (the repeated eigenvalue), and \\(\\frac{1}{s} \\to 1\\), \\(\\frac{1}{s^2} \\to t\\) gives the same matrix.</p>`,
      verify: () => Number.isInteger(r) && nearR(p * p + q * r, 0) };
  });

  // Ch 5.2–5.3: x = e^{At}x0 + (e^{At} − I)A⁻¹BU for a step input; y = Cx
  regX("ss-forced", "Solving ẋ = Ax + Bu with a step input", "state-space", 3, "State space", () => {
    const [l1, l2] = R.distinct(2, -4, -1).sort((x, y) => y - x), a = R.int(-2, 2), B = [R.int(-2, 2), R.nz(-2, 2)], Cm = [R.nz(-2, 2), R.int(-2, 2)], x0 = [R.int(-2, 2), R.int(-2, 2)], U = R.nz(-3, 3);
    const A = [[l1, a], [0, l2]], Ai = inv2(A), AiBU = mv(Ai, B).map(x => x * U), w = [x0[0] + AiBU[0], x0[1] + AiBU[1]];
    const c0 = -(Cm[0] * AiBU[0] + Cm[1] * AiBU[1]), d = a / (l1 - l2), k1 = Cm[0] * (w[0] + d * w[1]), k2 = -Cm[0] * d * w[1] + Cm[1] * w[1];
    const y = t => c0 + k1 * Math.exp(l1 * t) + k2 * Math.exp(l2 * t);
    return { q: `<p>\\(\\dot x = Ax + Bu\\), \\(y = Cx\\), with \\(A = ${mat(A)}\\), \\(B = ${vec(B)}\\), \\(C = ${mat([Cm])}\\), \\(x(0) = ${vec(x0)}\\) and \\(u(t) = ${U === 1 ? "" : U === -1 ? "-" : U}1(t)\\). Use the Laplace transform to write \\(y(t) = c_0 + c_1e^{${l1}t} + c_2e^{${l2}t}\\). Enter \\(c_0, c_1, c_2\\).</p>`,
      fields: [fld("c₀", c0), fld("c₁", k1), fld("c₂", k2)],
      sol: `<p>Transform the state equation: \\(sX - x(0) = AX + BU(s)\\), so</p>$$X(s) = (sI - A)^{-1}x(0) + (sI - A)^{-1}B\\,\\frac{${U}}{s},\\qquad Y(s) = CX(s).$$<p>The first term is the <b>free response</b> \\(e^{At}x(0)\\); the second is the <b>forced response</b> \\(\\int_0^te^{A(t-\\sigma)}Bu\\,d\\sigma\\). For a constant input this integral is \\((e^{At} - I)A^{-1}BU\\), so \\(x(t) = e^{At}\\big(x(0) + A^{-1}BU\\big) - A^{-1}BU\\). Here \\(e^{At} = \\begin{bmatrix}e^{${l1}t} &amp; ${tex(d)}\\,(e^{${l1}t} - e^{${l2}t})\\\\ 0 &amp; e^{${l2}t}\\end{bmatrix}\\) (the eigenvalues \\(${l1}, ${l2}\\) are the poles), \\(A^{-1}BU = ${vec(AiBU.map(x => +x.toFixed(10)))}\\) and \\(x(0) + A^{-1}BU = ${vec(w.map(x => +x.toFixed(10)))}\\). Multiplying by \\(C\\):</p>$$y(t) = ${num(c0)} ${k1 < 0 ? "-" : "+"} ${num(Math.abs(k1))}e^{${l1}t} ${k2 < 0 ? "-" : "+"} ${num(Math.abs(k2))}e^{${l2}t}.$$<p>Checks: \\(y(0) = Cx(0) = ${Cm[0] * x0[0] + Cm[1] * x0[1]}\\), and \\(y(\\infty) = c_0 = -CA^{-1}B\\cdot U = G(0)U\\) because \\(A\\) is stable.</p>`,
      verify: () => { const f = (xx) => [l1 * xx[0] + a * xx[1] + B[0] * U, l2 * xx[1] + B[1] * U]; let x = x0.slice(); const h = 1e-3;
        for (let i = 0; i < 1500; i++) { const k_1 = f(x), k_2 = f(x.map((v, j) => v + h / 2 * k_1[j])), k_3 = f(x.map((v, j) => v + h / 2 * k_2[j])), k_4 = f(x.map((v, j) => v + h * k_3[j])); x = x.map((v, j) => v + h / 6 * (k_1[j] + 2 * k_2[j] + 2 * k_3[j] + k_4[j])); }
        return nearR(Cm[0] * x[0] + Cm[1] * x[1], y(1.5), 1e-7) && nearR(y(0), Cm[0] * x0[0] + Cm[1] * x0[1], 1e-9); } };
  });

  // Ch 5.3–5.4: the meaning of state, non-uniqueness (similarity), poles = eigenvalues, minimal order
  regX("ss-similar", "State, similar realizations and non-uniqueness", "state-space", 3, "State space", () => {
    const v = R.int(0, 2);
    if (v === 0) {
      const A = [[0, 1], [-R.int(1, 6), -R.int(1, 5)]], B = [0, 1], Cm = [R.nz(-3, 3), R.int(-2, 2)], T = R.pick([[[1, 1], [0, 1]], [[2, 0], [0, 1]], [[1, 0], [1, 1]], [[0, 1], [1, 0]], [[1, -1], [0, 1]]]);
      const Ti = inv2(T), TA = [[0, 1].map(j => T[0][0] * A[0][j] + T[0][1] * A[1][j]), [0, 1].map(j => T[1][0] * A[0][j] + T[1][1] * A[1][j])];
      const Ab = [[0, 1].map(j => TA[0][0] * Ti[0][j] + TA[0][1] * Ti[1][j]), [0, 1].map(j => TA[1][0] * Ti[0][j] + TA[1][1] * Ti[1][j])], Bb = mv(T, B), Cb = [0, 1].map(j => Cm[0] * Ti[0][j] + Cm[1] * Ti[1][j]);
      const g0 = -(Cm[0] * mv(inv2(A), B)[0] + Cm[1] * mv(inv2(A), B)[1]);
      return { q: `<p>\\(A = ${mat(A)}\\), \\(B = ${vec(B)}\\), \\(C = ${mat([Cm])}\\), \\(D = 0\\). Change state variables to \\(\\xi = Tx\\) with \\(T = ${mat(T)}\\). Find the new realization \\(\\bar A = TAT^{-1}\\), \\(\\bar B = TB\\), \\(\\bar C = CT^{-1}\\). Enter \\(\\bar A_{11}, \\bar A_{21}, \\bar B_1, \\bar B_2, \\bar C_1, \\bar C_2\\), and the DC gain \\(G(0)\\) of the new realization.</p>`,
        fields: [fld("Ā₁₁", Ab[0][0]), fld("Ā₂₁", Ab[1][0]), fld("B̄₁", Bb[0]), fld("B̄₂", Bb[1]), fld("C̄₁", Cb[0]), fld("C̄₂", Cb[1]), fld("G(0)", g0)],
        sol: `<p>\\(T^{-1} = ${mat(Ti)}\\). Then \\(\\bar A = TAT^{-1} = ${mat(Ab)}\\), \\(\\bar B = TB = ${vec(Bb)}\\), \\(\\bar C = CT^{-1} = ${mat([Cb])}\\).</p><p><b>Same transfer function:</b> \\(\\bar C(sI - \\bar A)^{-1}\\bar B = CT^{-1}\\,T(sI - A)^{-1}T^{-1}\\,TB = C(sI - A)^{-1}B\\). So \\(G(0) = -CA^{-1}B = ${tex(g0)}\\) for both, and \\(\\bar A\\) has the same eigenvalues (trace \\(${A[0][0] + A[1][1]}\\), determinant \\(${det2(A)}\\)). This is why a <b>realization is not unique</b>: any invertible \\(T\\) gives another one, and so does adding states that are uncontrollable or unobservable (those are not minimal).</p>`,
        verify: () => { const s0 = C(0.7, 0.4), G = (AA, BB, CC) => { const Z = [[CX.sub(s0, C(AA[0][0])), C(-AA[0][1])], [C(-AA[1][0]), CX.sub(s0, C(AA[1][1]))]], dz = CX.sub(CX.mul(Z[0][0], Z[1][1]), CX.mul(Z[0][1], Z[1][0])); const x1 = CX.div(CX.sub(CX.mul(Z[1][1], C(BB[0])), CX.mul(Z[0][1], C(BB[1]))), dz), x2 = CX.div(CX.sub(CX.mul(Z[0][0], C(BB[1])), CX.mul(Z[1][0], C(BB[0]))), dz); return CX.add(CX.mul(CC[0], x1), CX.mul(CC[1], x2)); };
          return CX.near(G(A, B, Cm), G(Ab, Bb, Cb), 1e-9); } };
    }
    if (v === 1) return mc(`<p>What does the <b>state</b> \\(x(t_0)\\) of an LTI system \\(\\dot x = Ax + Bu\\), \\(y = Cx + Du\\) represent?</p>`,
      "All the information about the past needed to find every future output, given the input from t₀ on",
      ["The output y(t₀) at time t₀", "The input history u(t) for t < t₀", "The eigenvalues of A, which do not depend on time"],
      `<p>The state summarizes the past: \\(x(t) = e^{A(t-t_0)}x(t_0) + \\int_{t_0}^te^{A(t-\\sigma)}Bu(\\sigma)d\\sigma\\), so \\(x(t_0)\\) and \\(u\\) on \\([t_0, t]\\) determine everything after \\(t_0\\). For \\(\\ddot y + a_1\\dot y + a_0y = u\\), the state \\((y, \\dot y)\\) is exactly the two initial conditions you need. The output \\(y(t_0)\\) alone is not enough, and the number of states (the order) equals the number of initial conditions.</p>`);
    const n = R.int(2, 3), ex = R.pick(["eig", "nonunique", "order"]);
    if (ex === "eig") return mc(`<p>For \\(\\dot x = Ax\\), how are the poles of \\(\\mathcal L\\{e^{At}\\} = (sI - A)^{-1}\\) related to \\(A\\)?</p>`, "They are exactly the eigenvalues of A (the roots of det(sI − A))",
      ["They are the diagonal entries of A, whatever A is", "They are the reciprocals of the eigenvalues", "They are the zeros of C(sI − A)⁻¹B"],
      `<p>\\((sI - A)^{-1} = \\frac{\\operatorname{adj}(sI - A)}{\\det(sI - A)}\\), and \\(\\det(sI - A) = 0\\) exactly at the eigenvalues. So each entry of \\(e^{At}\\) is a combination of \\(e^{\\lambda t}\\) (times powers of \\(t\\) for repeated eigenvalues). Stable \\(\\iff\\) every eigenvalue has \\(\\Re\\lambda &lt; 0\\). The poles of \\(G = C(sI - A)^{-1}B + D\\) are a subset of the eigenvalues, because cancellations can hide some of them.</p>`);
    if (ex === "nonunique") return mc(`<p>Which statement about state-space realizations of a transfer function \\(G(s)\\) is true?</p>`, "They are not unique: (TAT⁻¹, TB, CT⁻¹, D) realizes the same G for any invertible T",
      ["Each G(s) has exactly one realization (A, B, C, D)", "Two realizations of G must have the same A matrix", "A realization exists only if G is stable"],
      `<p>Changing variables \\(\\xi = Tx\\) gives \\(\\bar C(sI - \\bar A)^{-1}\\bar B = C(sI - A)^{-1}B\\), so infinitely many realizations exist, with different \\(A\\) but the same eigenvalues. Realizations can also have different orders: adding a state that cancels gives a larger, non-minimal one. A realization exists iff \\(G\\) is proper; stability has nothing to do with it.</p>`);
    return mc(`<p>\\(G(s) = \\frac{s + 2}{(s + 2)(s + ${n + 1})}\\) is realized in controllable canonical form with a ${n === 2 ? "2" : "3"}-state model${n === 3 ? " (after multiplying top and bottom by \\((s+1)\\))" : ""}. What is the order of a <b>minimal</b> realization?</p>`, "1",
      ["2", "3", "It depends on the choice of T"],
      `<p>Cancel common factors first: \\(G = \\frac{1}{s + ${n + 1}}\\), which has McMillan degree 1. A minimal realization is \\(A = -${n + 1}\\), \\(B = 1\\), \\(C = 1\\), \\(D = 0\\). The ${n}-state model works but is not minimal: it has ${n - 1} state(s) that cannot be seen at the output or cannot be reached from the input. Minimal order = degree of the denominator after all pole–zero cancellations.</p>`);
  });

  // Ch 1.1: complex numbers geometrically (rotation, reflection, distance, roots of unity on the circle)
  regX("cx-geom", "Complex numbers in the plane", "complex", 1, "Complex numbers", () => {
    const v = R.int(0, 3);
    if (v === 0) {
      const z = C(R.nz(-4, 4), R.nz(-4, 4)), r = R.pick([1, 2, 0.5]), th = R.pick([PI / 2, -PI / 2, PI, PI / 4, PI / 3]), w = CX.mul(z, CX.polar(r, th));
      return { q: `<p>The point \\(z = ${CX.str(z)}\\) is multiplied by \\(${tex(r) === "1" ? "" : tex(r)}e^{i${CX.angTex(th)}}\\). Describe the motion geometrically, and enter the new point.</p>`,
        fields: [fld("Re", w.re), fld("Im", w.im), fld("|new point|", r * abs(z))],
        sol: `<p>Multiplying by \\(re^{i\\theta}\\) <b>scales</b> the distance from the origin by \\(r = ${tex(r)}\\) and <b>rotates</b> by \\(\\theta = ${CX.angTex(th)}\\) (counter-clockwise if positive), because magnitudes multiply and angles add. \\(|z| = ${num(abs(z))}\\), \\(\\angle z = ${num(arg(z))}\\) rad, so the new point has magnitude \\(${num(r * abs(z))}\\) and angle \\(${num(arg(z) + th)}\\) rad: \\(${CX.str(w)}\\). (Multiplying by \\(i\\) is a quarter turn: \\((a + bi)i = -b + ai\\).)</p>`,
        verify: () => nearR(abs(w), r * abs(z)) };
    }
    if (v === 1) {
      const z1 = C(R.int(-4, 4), R.int(-4, 4)), z2 = C(R.int(-4, 4), R.int(-4, 4)), d = abs(CX.sub(z1, z2)), m = CX.mul(CX.add(z1, z2), 0.5);
      if (d === 0) return null;
      return { q: `<p>For \\(z_1 = ${CX.str(z1)}\\) and \\(z_2 = ${CX.str(z2)}\\), find the distance between them in the complex plane and their midpoint.</p>`,
        fields: [fld("distance", d), fld("midpoint", m, "cx")],
        sol: `<p>Complex numbers add like vectors, so \\(z_1 - z_2 = ${CX.str(CX.sub(z1, z2))}\\) is the arrow from \\(z_2\\) to \\(z_1\\), and the distance is its modulus \\(|z_1 - z_2| = ${num(d)}\\). The midpoint is \\(\\frac{z_1 + z_2}{2} = ${CX.str(m)}\\). (This is the \\(\\mathbb C^1\\) case of the distance \\(\\|f - g\\|\\) of Lesson 2.)</p>`,
        verify: () => nearR(d, Math.hypot(z1.re - z2.re, z1.im - z2.im)) };
    }
    if (v === 2) {
      const n = R.int(3, 8), k = R.int(1, n - 1), rk = CX.polar(1, 2 * PI * k / n);
      return { q: `<p>The \\(n = ${n}\\) roots of unity \\(\\lambda^{${n}} = 1\\) are \\(\\lambda_k = e^{2\\pi ik/${n}}\\). (i) What shape do they form in the complex plane? Enter the number of vertices. (ii) Enter \\(\\lambda_{${k}}\\). (iii) Enter the sum of all ${n} roots.</p>`,
        fields: [fld("vertices", n), fld(`λ_${k}`, rk, "cx"), fld("sum", 0, "cx")],
        sol: `<p>(i) They sit on the <b>unit circle</b>, equally spaced by \\(2\\pi/${n}\\), at the vertices of a regular ${n}-gon with one vertex at \\(1\\). (ii) \\(\\lambda_{${k}} = e^{2\\pi i\\cdot${k}/${n}} = ${CX.str(rk, 4)}\\). (iii) They sum to 0: \\(1 + \\lambda + \\cdots + \\lambda^{${n - 1}} = \\frac{\\lambda^{${n}} - 1}{\\lambda - 1} = 0\\) for \\(\\lambda = \\lambda_1 \\ne 1\\). Geometrically, the polygon is balanced about the origin.</p>`,
        verify: () => { let s2 = C(0); for (let j = 0; j < n; j++) s2 = CX.add(s2, CX.polar(1, 2 * PI * j / n)); return abs(s2) < 1e-9; } };
    }
    const ops = [["\\(\\bar z\\)", "Reflection across the real axis"], ["\\(-z\\)", "Rotation by π (point reflection through the origin)"], ["\\(iz\\)", "Rotation by π/2 counter-clockwise"], ["\\(1/\\bar z\\)", "Same angle, magnitude inverted to 1/|z|"], ["\\(-\\bar z\\)", "Reflection across the imaginary axis"]];
    const [op, right] = R.pick(ops);
    return mc(`<p>Geometrically, how is ${op} obtained from the point \\(z\\) in the complex plane?</p>`, right, ops.filter(o => o[1] !== right).map(o => o[1]).sort(() => Math.random() - 0.5).slice(0, 3),
      `<p>With \\(z = re^{i\\theta}\\): \\(\\bar z = re^{-i\\theta}\\) (reflect across the real axis), \\(-z = re^{i(\\theta + \\pi)}\\), \\(iz = re^{i(\\theta + \\pi/2)}\\), \\(1/\\bar z = \\frac1re^{i\\theta}\\), \\(-\\bar z = re^{i(\\pi - \\theta)}\\) (reflect across the imaginary axis). So ${op}: ${right.toLowerCase()}.</p>`);
  });

  // Ch 1.2: orthogonal / orthonormal sets of vectors and functions, with (f, g) = (1/τ)∫ f ḡ
  regX("ip-ortho", "Orthogonal or orthonormal?", "inner-products", 1, "Inner products", () => {
    const OPTS = ["Orthonormal", "Orthogonal but not orthonormal", "Not orthogonal"];
    const FUN = [
      { set: "\\{1,\\ \\cos t,\\ \\sin t\\}", I: "L^2(0, 2\\pi)", ans: 1, why: "\\((1, \\cos t) = (1, \\sin t) = (\\cos t, \\sin t) = 0\\), but \\(\\|\\cos t\\|^2 = \\frac{1}{2\\pi}\\int_0^{2\\pi}\\cos^2t\\,dt = \\frac12 \\ne 1\\)." },
      { set: "\\{1,\\ \\sqrt2\\cos t,\\ \\sqrt2\\sin t\\}", I: "L^2(0, 2\\pi)", ans: 0, why: "the pairs are orthogonal, and \\(\\|\\sqrt2\\cos t\\|^2 = 2\\cdot\\frac12 = 1\\), \\(\\|1\\|^2 = 1\\)." },
      { set: "\\{e^{-ikt}\\}_{k\\in\\mathbb Z}", I: "L^2(0, 2\\pi)", ans: 0, why: "\\((e^{-ijt}, e^{-ikt}) = \\frac{1}{2\\pi}\\int_0^{2\\pi}e^{i(k-j)t}dt = 0\\) for \\(j \\ne k\\) and \\(1\\) for \\(j = k\\). This is the Fourier basis." },
      { set: "\\{1,\\ t\\}", I: "L^2(0, 1)", ans: 2, why: "\\((1, t) = \\int_0^1t\\,dt = \\frac12 \\ne 0\\)." },
      { set: "\\{1,\\ t - \\tfrac12\\}", I: "L^2(0, 1)", ans: 1, why: "\\((1, t - \\frac12) = \\int_0^1(t - \\frac12)dt = 0\\), but \\(\\|t - \\frac12\\|^2 = \\int_0^1(t - \\frac12)^2dt = \\frac1{12}\\)." },
      { set: "\\{\\sin t,\\ \\sin 2t\\}", I: "L^2(0, \\pi)", ans: 1, why: "\\(\\frac1\\pi\\int_0^\\pi\\sin t\\sin2t\\,dt = 0\\), but \\(\\|\\sin t\\|^2 = \\frac1\\pi\\int_0^\\pi\\sin^2t\\,dt = \\frac12\\)." },
      { set: "\\{\\cos t,\\ \\cos t + \\sin t\\}", I: "L^2(0, 2\\pi)", ans: 2, why: "\\((\\cos t, \\cos t + \\sin t) = \\|\\cos t\\|^2 + 0 = \\frac12 \\ne 0\\)." },
      { set: "\\{1,\\ e^{t}\\}", I: "L^2(0, 1)", ans: 2, why: "\\((1, e^t) = \\int_0^1e^t\\,dt = e - 1 \\ne 0\\). Real, positive functions can never be orthogonal." },
    ];
    if (Math.random() < 0.5) {
      const F = R.pick(FUN);
      return mc(`<p>With the inner product \\((f, g) = \\frac1\\tau\\int_0^\\tau f\\bar g\\,dt\\) on \\(${F.I}\\), the set \\(${F.set}\\) is…</p>`, OPTS[F.ans], OPTS.filter((_, i) => i !== F.ans),
        `<p><b>Orthogonal</b> means every pair has inner product 0; <b>orthonormal</b> also needs every norm to be 1. Here ${F.why}</p>`);
    }
    const kind = R.int(0, 2), n = 3;
    let V;
    if (kind === 0) V = R.pick([[[1, 0, 0], [0, 1, 0], [0, 0, 1]], [[0.6, 0.8, 0], [-0.8, 0.6, 0], [0, 0, 1]], [[1 / Math.SQRT2, 1 / Math.SQRT2, 0], [1 / Math.SQRT2, -1 / Math.SQRT2, 0], [0, 0, 1]]]);
    else if (kind === 1) V = R.pick([[[1, 1, 0], [1, -1, 0], [0, 0, 2]], [[1, 2, 2], [2, 1, -2], [2, -2, 1]], [[1, 1, 1], [1, -1, 0], [1, 1, -2]]]);
    else V = R.pick([[[1, 1, 0], [1, 0, 1], [0, 1, 1]], [[1, 2, 0], [2, -1, 1], [1, 0, 1]], [[1, 0, 1], [0, 1, 0], [1, 1, 0]]]);
    const dot = (a, b) => a.reduce((s2, x, i) => s2 + x * b[i], 0);
    const vt = x => Math.abs(x - 1 / Math.SQRT2) < 1e-12 ? "\\tfrac{1}{\\sqrt2}" : Math.abs(x + 1 / Math.SQRT2) < 1e-12 ? "-\\tfrac{1}{\\sqrt2}" : tex(x);
    const pairs = [[0, 1], [0, 2], [1, 2]].map(([i, j]) => `(v_${i + 1}, v_${j + 1}) = ${num(dot(V[i], V[j]))}`).join(",\\ ");
    const norms = V.map((v, i) => `\\|v_${i + 1}\\|^2 = ${num(dot(v, v))}`).join(",\\ ");
    const rowT = v => `\\begin{bmatrix}${v.map(vt).join("&")}\\end{bmatrix}`;
    const cls = V.every((x, i) => V.every((y, j) => i === j || Math.abs(dot(x, y)) < 1e-12)) ? (V.every(x => Math.abs(dot(x, x) - 1) < 1e-12) ? 0 : 1) : 2;
    return Object.assign(mc(`<p>In \\(\\mathbb R^3\\) with the dot product, the set \\(v_1 = ${rowT(V[0])}^T\\), \\(v_2 = ${rowT(V[1])}^T\\), \\(v_3 = ${rowT(V[2])}^T\\) is…</p>`, OPTS[kind], OPTS.filter((_, i) => i !== kind),
      `<p>Check every pair: \\(${pairs}\\). Then the norms: \\(${norms}\\). ${kind === 2 ? "Some pair is not orthogonal, so the set is not orthogonal (it may still be linearly independent)." : kind === 1 ? "All pairs vanish but not every norm is 1, so the set is orthogonal; dividing each vector by its norm makes it orthonormal." : "All pairs vanish and every norm is 1: orthonormal."}</p>`), { verify: () => cls === kind });
  });
  // ======================= SAMPLE FINAL: problem types from a past AAE 301 final =======================
  // Q1 type: f given as a short exponential sum on L²(0,2π) → a0, αk, βk (complex!), power, truncation error
  regX("fs-expsum", "Exponential sums: αₖ, βₖ, power and truncation error", "fourier-series", 1, "Fourier series", () => {
    const [k1, k2] = R.distinct(2, 1, 4).sort((a, b) => a - b), s1 = R.sign(), s2 = R.sign();
    const c0 = R.nz(-3, 3), c1 = R.nz(-4, 4), c2 = R.nz(-4, 4), drop = R.int(1, 2);
    const ex = (k, s) => `e^{${s < 0 ? "-" : ""}${k === 1 ? "" : k}it}`;
    // c e^{-ikt} = c cos kt − i c sin kt;  c e^{+ikt} = c cos kt + i c sin kt
    const ab = (c, s) => [c, C(0, s < 0 ? -c : c)];
    const [al1, be1] = ab(c1, s1), [al2, be2] = ab(c2, s2), P = c0 * c0 + c1 * c1 + c2 * c2, err = drop === 1 ? c1 * c1 : c2 * c2;
    const f = `${c0} ${c1 < 0 ? "-" : "+"} ${Math.abs(c1) === 1 ? "" : Math.abs(c1)}${ex(k1, s1)} ${c2 < 0 ? "-" : "+"} ${Math.abs(c2) === 1 ? "" : Math.abs(c2)}${ex(k2, s2)}`;
    const p = drop === 1 ? `${c0} ${c2 < 0 ? "-" : "+"} ${Math.abs(c2) === 1 ? "" : Math.abs(c2)}${ex(k2, s2)}` : `${c0} ${c1 < 0 ? "-" : "+"} ${Math.abs(c1) === 1 ? "" : Math.abs(c1)}${ex(k1, s1)}`;
    return { q: `<p>Consider \\(f(t) = ${f}\\) on \\(L^2(0, 2\\pi)\\). (a) Find \\(a_0\\), \\(\\alpha_k\\), \\(\\beta_k\\) in \\(f = a_0 + \\sum_{k\\ge1}[\\alpha_k\\cos kt + \\beta_k\\sin kt]\\). (b) Find the power \\(\\frac{1}{2\\pi}\\int_0^{2\\pi}|f|^2dt\\). (c) With the approximation \\(p(t) = ${p}\\), find \\(\\|f - p\\|^2\\).</p>`,
      fields: [fld("a_0", c0), fld(`α_${k1}`, al1), fld(`β_${k1}`, be1, "cx"), fld(`α_${k2}`, al2), fld(`β_${k2}`, be2, "cx"), fld("power", P), fld("‖f − p‖²", err)],
      sol: `<p>Use Euler: \\(e^{\\mp ikt} = \\cos kt \\mp i\\sin kt\\). So \\(c\\,e^{-ikt}\\) contributes \\(\\alpha_k = c,\\ \\beta_k = -ic\\), and \\(c\\,e^{+ikt}\\) contributes \\(\\alpha_k = c,\\ \\beta_k = +ic\\).</p>$$a_0 = ${c0},\\quad \\alpha_{${k1}} = ${c1},\\ \\beta_{${k1}} = ${CX.ctex(be1)},\\quad \\alpha_{${k2}} = ${c2},\\ \\beta_{${k2}} = ${CX.ctex(be2)},$$<p>and every other \\(\\alpha_k, \\beta_k\\) is 0. The \\(\\beta\\)'s are <b>imaginary</b> because \\(f\\) is complex-valued, which is allowed; don't force them real. (b) The three exponentials are orthonormal in \\((f, g) = \\frac{1}{2\\pi}\\int_0^{2\\pi}f\\bar g\\,dt\\), so by Parseval the power is the sum of squared magnitudes: \\(${c0 * c0} + ${c1 * c1} + ${c2 * c2} = ${P}\\). (In \\(\\alpha, \\beta\\) form the same number is \\(|a_0|^2 + \\tfrac12\\sum(|\\alpha_k|^2 + |\\beta_k|^2)\\).) (c) \\(f - p = ${drop === 1 ? `${c1}${ex(k1, s1)}` : `${c2}${ex(k2, s2)}`}\\), a single unit-norm exponential, so \\(\\|f - p\\|^2 = ${err}\\). If the integral were taken without the \\(\\frac{1}{2\\pi}\\), multiply by \\(2\\pi\\): \\(${err}\\cdot 2\\pi\\).</p>`,
      verify: () => { const fv = t => CX.add(c0, CX.add(CX.scale(CX.polar(1, s1 * k1 * t), c1), CX.scale(CX.polar(1, s2 * k2 * t), c2)));
        const pw = CX.scale(CX.integrate(t => abs(fv(t)) ** 2, 0, 2 * PI, 400), 1 / (2 * PI));
        const t0 = 0.7, lhs = fv(t0), rhs = CX.add(c0, CX.add(CX.add(C(al1 * Math.cos(k1 * t0)), CX.scale(be1, Math.sin(k1 * t0))), CX.add(C(al2 * Math.cos(k2 * t0)), CX.scale(be2, Math.sin(k2 * t0)))));
        return nearR(pw.re, P, 1e-6) && CX.near(lhs, rhs, 1e-9); } };
  });

  // Q2 type: piecewise-linear f on [0,2π) written with Heaviside steps → a_k by integration (watch the sign convention)
  regX("fs-piecewise", "Fourier coefficients of a piecewise signal (Heaviside form)", "fourier-series", 1, "Fourier series", () => {
    let p1, q1, p2, q2;
    do { p1 = R.int(-2, 2); q1 = R.int(-1, 1); p2 = R.int(-2, 2); q2 = R.int(-1, 1); } while ((q1 === 0 && q2 === 0) || (p1 === 0 && q1 === 0) || (p2 === 0 && q2 === 0));
    const sg = R.pick([1, -1]); // series f = Σ a_k e^{sg·ikt}  ⇒  a_k = (1/2π)∫ f e^{-sg·ikt}
    const piece = (p, q) => lin([[p, ""], [q, "t"]]);
    const term = (p, q, win) => { // → [negative?, "body[window]"]
      if (p !== 0 && q !== 0) return [false, `(${piece(p, q)})${win}`];
      const c = p !== 0 ? p : q, v = p !== 0 ? "" : "t", m = Math.abs(c);
      return [c < 0, `${m === 1 && v ? "" : m === 1 ? "" : m}${v}${win}`];
    };
    const [n1, b1] = term(p1, q1, "[1_+(t) - 1_+(t - \\pi)]"), [n2, b2] = term(p2, q2, "[1_+(t - \\pi) - 1_+(t - 2\\pi)]");
    const fH = `${n1 ? "-" : ""}${b1} ${n2 ? "-" : "+"} ${b2}`;
    // ∫_a^b (p + q t) e^{λt} dt with λ = −sg·ik  (antiderivative (p+qt)e^{λt}/λ − q e^{λt}/λ²)
    const seg = (p, q, a, b, k) => {
      if (k === 0) return p * (b - a) + q * (b * b - a * a) / 2;
      const lam = C(0, -sg * k), F = t => CX.sub(CX.div(CX.scale(CX.exp(CX.scale(lam, t)), p + q * t), lam), CX.div(CX.scale(CX.exp(CX.scale(lam, t)), q), CX.mul(lam, lam)));
      return CX.sub(F(b), F(a));
    };
    const a = k => CX.scale(CX.add(seg(p1, q1, 0, PI, k), seg(p2, q2, PI, 2 * PI, k)), 1 / (2 * PI));
    const a0 = CX.toC(a(0)).re, A1 = a(1), A2 = a(2);
    const conv = sg > 0 ? "e^{ikt}" : "e^{-ikt}", kern = sg > 0 ? "e^{-ikt}" : "e^{ikt}";
    return { q: `<p>Consider \\(f(t) = ${fH}\\) on \\(L^2(0, 2\\pi)\\), where \\(1_+\\) is the Heaviside step. Find the Fourier coefficients for the series \\(f(t) = \\sum_{k=-\\infty}^{\\infty}a_k${conv}\\). Enter \\(a_0\\), \\(a_1\\) and \\(a_2\\).</p>`,
      fields: [fld("a_0", a0), fld("a_1", A1, "cx"), fld("a_2", A2, "cx")],
      sol: `<p><b>Read the steps first.</b> \\(1_+(t - a) - 1_+(t - b)\\) is a window that is 1 on \\([a, b)\\). So \\(f = ${piece(p1, q1)}\\) on \\([0, \\pi)\\) and \\(f = ${piece(p2, q2)}\\) on \\([\\pi, 2\\pi)\\).</p><p><b>Mind the convention.</b> For \\(f = \\sum a_k${conv}\\), orthogonality gives \\(a_k = \\frac{1}{2\\pi}\\int_0^{2\\pi}f(t)\\,${kern}\\,dt\\). (The course notes use \\(\\sum a_ke^{-ik\\omega_0t}\\); flipping the sign conjugates \\(a_k\\) for a real \\(f\\), so always use the convention the exam states.)</p><p>\\(a_0\\) is the average: \\(a_0 = \\frac{1}{2\\pi}\\Big[\\int_0^\\pi(${piece(p1, q1)})dt + \\int_\\pi^{2\\pi}(${piece(p2, q2)})dt\\Big] = ${num(a0)}\\).</p><p>For \\(k \\ne 0\\) use \\(\\int(p + qt)e^{\\lambda t}dt = \\frac{(p + qt)e^{\\lambda t}}{\\lambda} - \\frac{q\\,e^{\\lambda t}}{\\lambda^2}\\) with \\(\\lambda = ${sg > 0 ? "-" : ""}ik\\), and \\(e^{\\lambda\\pi} = (-1)^k\\), \\(e^{2\\pi\\lambda} = 1\\). Odd and even \\(k\\) give different forms because of the \\((-1)^k\\):</p>$$a_1 = ${CX.ctex(A1)},\\qquad a_2 = ${CX.ctex(A2)}.$$<p>Sanity checks: \\(f\\) is real, so \\(a_{-k} = \\overline{a_k}\\); ${q1 !== q2 || p1 + q1 * PI !== p2 + q2 * PI ? "f jumps (at \\(t = \\pi\\) or at the wrap-around \\(2\\pi \\to 0\\)), so \\(|a_k|\\) decays like \\(1/k\\)" : "the pieces join continuously"}.</p>`,
      verify: () => [0, 1, 2].every(k => CX.near(CX.toC(a(k)), CX.scale(CX.integrate(t => { const fv = t < PI ? p1 + q1 * t : p2 + q2 * t; return CX.scale(CX.polar(1, -sg * k * t), fv); }, 0, 2 * PI, 600), 1 / (2 * PI)), 1e-6)) };
  });

  // Q3 type: finite-window pieces whose argument is NOT shifted to the window start → angle-sum identity
  regX("lp-window", "Laplace transform of windowed pieces (te^{at}, cos(t − c))", "laplace", 2, "Laplace transform", () => {
    const n = R.int(0, 1), a = R.pick([-2, -1, 1, 2]), T1 = R.pick([1, 2]), T2 = T1 + R.pick([1, 2]), trig = R.pick(["cos", "sin"]), c = R.pick([0, T2, T1 + T2]);
    const s0 = R.pick([2, 3].filter(x => x !== a));
    const e = x => (x === 1 ? "e" : `e^{${x}}`);
    const ph1 = T1 - c, ph2 = T2 - c;
    const L1 = s => { const sa = s - a; return n === 0 ? (1 - Math.exp((a - s) * T1)) / sa : 1 / (sa * sa) - Math.exp((a - s) * T1) * (1 / (sa * sa) + T1 / sa); };
    const trigL = (ph, s) => trig === "cos" ? (Math.cos(ph) * s - Math.sin(ph)) / (s * s + 1) : (Math.sin(ph) * s + Math.cos(ph)) / (s * s + 1);
    const G = s => L1(s) + Math.exp(-T1 * s) * trigL(ph1, s) - Math.exp(-T2 * s) * trigL(ph2, s);
    const g = t => t < T1 ? (n ? t : 1) * Math.exp(a * t) : t < T2 ? Math[trig](t - c) : 0;
    const G0 = CX.integrate(g, 0, T1, 200).re + CX.integrate(g, T1, T2, 200).re;
    const arg = c === 0 ? "t" : `t - ${c}`, piece1 = `${n ? "t" : ""}e^{${a === 1 ? "" : a === -1 ? "-" : a}t}`;
    const phT = ph => ph === 0 ? "" : ph > 0 ? ` + ${ph}` : ` - ${-ph}`;
    const trigT = (ph) => trig === "cos" ? (ph === 0 ? "\\frac{s}{s^2 + 1}" : `\\frac{s\\cos(${ph}) - \\sin(${ph})}{s^2 + 1}`) : (ph === 0 ? "\\frac{1}{s^2 + 1}" : `\\frac{s\\sin(${ph}) + \\cos(${ph})}{s^2 + 1}`);
    const sa = `(s ${a > 0 ? "-" : "+"} ${Math.abs(a)})`;
    const L1T = n === 0 ? `\\frac{1 - e^{-${T1}(s ${a > 0 ? "-" : "+"} ${Math.abs(a)})}}{${sa.slice(1, -1)}}` : `\\frac{1}{${sa}^2} - e^{-${T1}s}${e(a * T1)}\\Big[\\frac{1}{${sa}^2} + \\frac{${T1}}{${sa.slice(1, -1)}}\\Big]`;
    return { q: `<p>Find the Laplace transform of</p>$$g(t) = \\begin{cases}${piece1} &amp; t\\in[0, ${T1})\\\\ \\${trig}(${arg}) &amp; t\\in[${T1}, ${T2})\\\\ 0 &amp; \\text{otherwise.}\\end{cases}$$<p>Enter \\(G(${s0})\\) and \\(G(0) = \\int_0^\\infty g\\,dt\\). (What is the region of convergence?)</p>`,
      fields: [fld(`G(${s0})`, G(s0)), fld("G(0)", G0)],
      sol: `<p>Write \\(g\\) with windows: \\(g = ${piece1}[1_+(t) - 1_+(t - ${T1})] + \\${trig}(${arg})[1_+(t - ${T1}) - 1_+(t - ${T2})]\\). The time-shift rule \\(\\mathcal L\\{h(t - T)1_+(t - T)\\} = e^{-Ts}H(s)\\) needs each piece written in terms of \\(t - T\\) for <b>its own</b> step:</p><p><b>Piece 1.</b> ${n ? `\\(te^{${a}t} = [(t - ${T1}) + ${T1}]e^{${a * T1}}e^{${a}(t - ${T1})}\\), so \\(\\mathcal L\\{te^{${a}t}1_+(t - ${T1})\\} = e^{-${T1}s}${e(a * T1)}\\big[\\frac{1}{${sa}^2} + \\frac{${T1}}{${sa.slice(1, -1)}}\\big]\\).` : `\\(e^{${a}t} = e^{${a * T1}}e^{${a}(t - ${T1})}\\), so \\(\\mathcal L\\{e^{${a}t}1_+(t - ${T1})\\} = \\frac{e^{-${T1}s}${e(a * T1)}}{${sa.slice(1, -1)}}\\).`} Hence</p>$$\\mathcal L\\{\\text{piece 1}\\} = ${L1T}.$$<p><b>Piece 2.</b> At the step \\(t = ${T1}\\): \\(${arg} = (t - ${T1})${phT(ph1)}\\); at the step \\(t = ${T2}\\): \\(${arg} = (t - ${T2})${phT(ph2)}\\). Expand with \\(\\cos(x + \\phi) = \\cos\\phi\\cos x - \\sin\\phi\\sin x\\), \\(\\sin(x + \\phi) = \\sin\\phi\\cos x + \\cos\\phi\\sin x\\):</p>$$\\mathcal L\\{\\text{piece 2}\\} = e^{-${T1}s}${trigT(ph1)} - e^{-${T2}s}${trigT(ph2)}.$$<p>Sum the two. At \\(s = ${s0}\\): \\(G(${s0}) \\approx ${num(G(s0))}\\). \\(G(0)\\) is the area under \\(g\\), \\(\\approx ${num(G0)}\\) (the formula gives it as a limit where a denominator vanishes). <b>Region of convergence: all \\(s\\)</b>, since \\(g\\) is bounded and zero after \\(t = ${T2}\\); the apparent poles at \\(s = ${a}\\) and \\(s = \\pm i\\) cancel.</p>`,
      verify: () => nearR(G(s0), CX.integrate(t => g(t) * Math.exp(-s0 * t), 0, T1, 300).re + CX.integrate(t => g(t) * Math.exp(-s0 * t), T1, T2, 300).re, 1e-6) };
  });

  // Q4 type: numerator mixes delayed and undelayed parts; factor, split, cancel, shift
  regX("pf-delaysplit", "Inverse Laplace with a mixed delayed numerator", "inverse-laplace", 2, "Partial fractions & ODEs", () => {
    const [p, q] = R.distinct(2, 1, 4).sort((x, y) => x - y), T = R.pick([1, 2, 3]);
    const A = R.nz(-3, 3), B = R.nz(-3, 3), r1 = R.pick([p, q, R.int(0, 5)]), r2 = R.pick([p, q, R.int(0, 5)]);
    const C0 = A * r1, D0 = B * r2, N1 = s => A * s + C0, N2 = s => B * s + D0;
    const K1 = N1(-p) / (q - p), K2 = N1(-q) / (p - q), L1 = N2(-p) / (q - p), L2 = N2(-q) / (p - q);
    const den = [1, p + q, p * q], ep = (a, x) => `e^{-${a === 1 ? "" : a}${x}}`, eT = T === 1 ? "e^{-s}" : `e^{-${T}s}`;
    const grp = (u, v, coef) => v === 0 ? (coef ? (u === 1 ? "" : u === -1 ? "-" : String(u)) : String(u)) : u === 0 ? `${Math.abs(v) === 1 ? (v < 0 ? "-" : "") : v}${eT}` : `(${u} ${v < 0 ? "-" : "+"} ${Math.abs(v) === 1 ? "" : Math.abs(v)}${eT})`;
    const numT = (`${grp(A, B, true)}s` + (C0 === 0 && D0 === 0 ? "" : ` + ${grp(C0, D0, false)}`)).replace("+ -", "- ");
    return { q: `<p>Find the inverse Laplace transform of</p>$$G(s) = \\frac{${numT}}{${ptex(den)}}.$$<p>Factor the denominator by hand. Write \\(g(t) = K_1${ep(p, "t")} + K_2${ep(q, "t")} + \\big[L_1${ep(p, `(t - ${T})`)} + L_2${ep(q, `(t - ${T})`)}\\big]1_+(t - ${T})\\) and enter \\(K_1, K_2, L_1, L_2\\).</p>`,
      fields: [fld("K_1", K1), fld("K_2", K2), fld("L_1", L1), fld("L_2", L2)],
      sol: `<p><b>Factor:</b> \\(${ptex(den)} = (s + ${p})(s + ${q})\\) (two numbers with product ${p * q} and sum ${p + q}). <b>Split the numerator</b> by powers of \\(${eT}\\): \\(G = \\frac{${ptex([A, C0])}}{(s + ${p})(s + ${q})} + ${eT}\\frac{${ptex([B, D0])}}{(s + ${p})(s + ${q})}\\).${r1 === p || r1 === q || r2 === p || r2 === q ? " A factor cancels: look for it before expanding, it saves work." : ""}</p><p>Cover-up: for the undelayed part \\(K_1 = \\frac{N(-${p})}{${q - p}} = ${num(K1)}\\), \\(K_2 = \\frac{N(-${q})}{${p - q}} = ${num(K2)}\\); for the delayed part \\(L_1 = ${num(L1)}\\), \\(L_2 = ${num(L2)}\\). Then \\(${eT}H(s) \\leftrightarrow h(t - ${T})1_+(t - ${T})\\):</p>$$g(t) = ${lin([[K1, ep(p, "t")], [K2, ep(q, "t")]])}${L1 || L2 ? ` + \\big[${lin([[L1, ep(p, `(t-${T})`)], [L2, ep(q, `(t-${T})`)]])}\\big]1_+(t - ${T})` : ""}.$$<p>Don't leave it in hyperbolic functions, and don't forget the step on the delayed part: without it the answer is wrong for \\(t &lt; ${T}\\).</p>`,
      verify: () => [0.5, 1.7, 3].every(s => nearR(K1 / (s + p) + K2 / (s + q) + Math.exp(-T * s) * (L1 / (s + p) + L2 / (s + q)), ((A + B * Math.exp(-T * s)) * s + C0 + D0 * Math.exp(-T * s)) / ((s + p) * (s + q)), 1e-9)) };
  });

  // Q7 type: input enters through an integral → pole at 0, marginal stability, 3-state minimal realization
  regX("tf-intinput", "ODE with an integrated input: G(s), stability, minimal realization", "state-space", 3, "State space", () => {
    const a1 = R.int(1, 5), a0 = R.int(1, 6), b = R.nz(-3, 3), v = R.int(0, 2);
    const ode = `\\ddot y + ${a1 === 1 ? "" : a1}\\dot y + ${a0 === 1 ? "" : a0}y = ${b === 1 ? "" : b === -1 ? "-" : b}\\int_0^t u\\,d\\tau`;
    const G = s => b / (s * (s * s + a1 * s + a0)), Gt = `\\frac{${b}}{s(${ptex([1, a1, a0])})} = \\frac{${b}}{${ptex([1, a1, a0, 0])}}`;
    const baseSol = `<p>Laplace with zero initial conditions, using \\(\\mathcal L\\{\\int_0^tu\\,d\\tau\\} = U(s)/s\\): \\((s^2 + ${a1}s + ${a0})Y = ${b}U/s\\), so</p>$$G(s) = ${Gt}.$$`;
    if (v === 0) {
      return { q: `<p>A system obeys \\(${ode}\\) with input \\(u\\) and output \\(y\\). Find \\(G(s) = Y/U\\) and enter \\(G(1)\\). Then find \\(\\lim_{t\\to\\infty}y(t)\\) when \\(u = \\delta(t)\\).</p>`,
        fields: [fld("G(1)", G(1)), fld("y(∞), u = δ", b / a0)],
        sol: baseSol + `<p>\\(G(1) = ${num(G(1))}\\). For an impulse, \\(\\int_0^tu = 1_+(t)\\), a step, so \\(Y = G(s)\\) and \\(sY = \\frac{${b}}{${ptex([1, a1, a0])}}\\) has only left-half-plane poles: the final value theorem applies and \\(y(\\infty) = ${b}/${a0} = ${num(b / a0)}\\). For a step \\(u = 1\\), however, \\(\\int u = t\\) grows and \\(y \\to \\infty\\) (FVT does not apply: \\(sY\\) has a pole at 0).</p>`,
        verify: () => true };
    }
    if (v === 1) {
      return mc(`<p>A system obeys \\(${ode}\\). Is it (BIBO) stable?</p>`,
        `No. G(s) has a pole at s = 0, so a bounded input such as a step makes ∫u grow and y → ∞; it is only marginally stable. Only inputs whose running integral stays bounded (e.g. u = 0) give a bounded output.`,
        [`Yes. The roots of s² + ${a1}s + ${a0} are in the left half-plane, so the system is stable.`, `Yes. The integral of a bounded input is bounded, so the output is bounded.`, `No. The pole at 0 makes y diverge even when u = 0 and the initial conditions are zero.`],
        baseSol + `<p>The poles are \\(s = 0\\) and the roots of \\(s^2 + ${a1}s + ${a0}\\) (left half-plane). A pole <b>on</b> the imaginary axis means not BIBO stable: \\(u = 1_+(t)\\) is bounded but \\(Y = \\frac{${b}}{s^2(s^2 + ${a1}s + ${a0})}\\) has a double pole at 0, so \\(y \\approx ${num(b / a0)}\\,t\\) grows without bound. With \\(u = 0\\) and zero initial conditions the output stays 0, which is why the answer key says the system is "only stable for \\(u = 0\\)".</p>`);
    }
    return { q: `<p>A system obeys \\(${ode}\\). Find a <b>minimal</b> state-space realization \\((A, B, C, D)\\) of its transfer function in controllable canonical form, with \\(B = [0\\ 0\\ 1]^T\\). Enter the number of states, the last row of \\(A\\), and \\(C\\).</p>`,
      fields: [fld("number of states", 3), fld("A_31", 0), fld("A_32", -a0), fld("A_33", -a1), fld("C_1", b), fld("C_2", 0), fld("C_3", 0)],
      sol: baseSol + `<p>The denominator \\(s^3 + ${a1}s^2 + ${a0}s + 0\\) has degree 3, and the numerator \\(${b}\\) shares no root with it, so the minimal order is <b>3</b>. (Starting from the ODE with \\(x = [y, \\dot y]\\) fails: the right side is not a multiple of \\(u\\). Start from \\(G\\).) Controllable canonical form for \\(\\frac{b_0}{s^3 + a_2s^2 + a_1s + a_0}\\):</p>$$A = \\begin{bmatrix}0 &amp; 1 &amp; 0\\\\ 0 &amp; 0 &amp; 1\\\\ 0 &amp; ${-a0} &amp; ${-a1}\\end{bmatrix},\\quad B = \\begin{bmatrix}0\\\\0\\\\1\\end{bmatrix},\\quad C = \\begin{bmatrix}${b} &amp; 0 &amp; 0\\end{bmatrix},\\quad D = 0.$$<p>The last row of \\(A\\) is minus the denominator coefficients in reverse order; the 0 in the corner is the pole at \\(s = 0\\). Realizations are not unique; any similar \\((TAT^{-1}, TB, CT^{-1}, D)\\) is also minimal.</p>`,
      verify: () => { const s = 1.3, d = s * s * s + a1 * s * s + a0 * s; /* C(sI−A)^{-1}B for companion form = b/den */ return nearR(b / d, G(s), 1e-12); } };
  });

  // Q8 type: single mass, choose the output (position, velocity or acceleration) → C, D and G(s)
  regX("msd-single", "One mass: realization and G(s) for position, velocity or acceleration output", "msd", 3, "Mass–spring–damper", () => {
    if (Math.random() < 0.25) {
      return mc(`<p>A single mass obeys \\(m\\ddot q + c\\dot q + kq = u\\) with \\(m, c, k &gt; 0\\). Is it stable for all such values?</p>`,
        "Yes, for every m, c, k > 0: the eigenvalues of A are the roots of ms² + cs + k, and a quadratic with all coefficients positive has both roots in the open left half-plane.",
        ["Only when c² < 4mk (underdamped); overdamped systems are unstable.", "Only when c² ≥ 4mk; complex poles make it oscillate, so it is unstable.", "Only when k > c; otherwise a pole sits at s = 0."],
        `<p>Poles: \\(ms^2 + cs + k = 0\\Rightarrow s = \\frac{-c \\pm\\sqrt{c^2 - 4mk}}{2m}\\). If \\(c^2 \\ge 4mk\\) the roots are real and, since \\(\\sqrt{c^2 - 4mk} &lt; c\\), both negative. If \\(c^2 &lt; 4mk\\) they are complex with real part \\(-c/2m &lt; 0\\). Either way \\(\\Re s &lt; 0\\): stable. (Matrix view: \\(M = m\\), \\(\\Phi = c\\), \\(K = k\\) are all positive definite, so the theorem from Chapter 6 applies.) Oscillation (complex poles) is not instability; it decays.</p>`);
    }
    const m = R.int(1, 4), c = R.int(1, 6), k = R.int(1, 9), out = R.int(0, 2);
    const names = ["q", "\\dot q", "\\ddot q"], Cm = [[1, 0], [0, 1], [-k / m, -c / m]][out], D = out === 2 ? 1 / m : 0;
    const G = s => [1, s, s * s][out] / (m * s * s + c * s + k);
    return { q: `<p>A single mass obeys \\(${m === 1 ? "" : m}\\ddot q + ${c === 1 ? "" : c}\\dot q + ${k === 1 ? "" : k}q = u\\). With state \\(x = [q,\\ \\dot q]^T\\) and output \\(y = ${names[out]}\\), find \\(A, B, C, D\\) and \\(G(s)\\). Enter \\(A_{21}, A_{22}, B_2, C_1, C_2, D\\) and \\(G(1)\\).</p>`,
      fields: [fld("A_21", -k / m), fld("A_22", -c / m), fld("B_2", 1 / m), fld("C_1", Cm[0]), fld("C_2", Cm[1]), fld("D", D), fld("G(1)", G(1))],
      sol: `<p>\\(\\dot x_1 = x_2\\), \\(\\dot x_2 = \\ddot q = \\frac{1}{${m}}(u - ${c}x_2 - ${k}x_1)\\):</p>$$A = \\begin{bmatrix}0 &amp; 1\\\\ ${tex(-k / m)} &amp; ${tex(-c / m)}\\end{bmatrix},\\quad B = \\begin{bmatrix}0\\\\ ${tex(1 / m)}\\end{bmatrix},\\quad C = \\begin{bmatrix}${tex(Cm[0])} &amp; ${tex(Cm[1])}\\end{bmatrix},\\quad D = ${tex(D)}.$$<p>${out === 0 ? "Position is the first state." : out === 1 ? "Velocity is the <b>second</b> state, so \\(C = [0\\ 1]\\)." : "Acceleration is not a state: use the equation of motion, \\(\\ddot q = \\frac{1}{m}(u - c\\dot q - kq)\\). That puts the input straight into the output, so \\(D = 1/m \\ne 0\\)."} Transfer function: \\(G(s) = C(sI - A)^{-1}B + D = \\frac{${["1", "s", "s^2"][out]}}{${ptex([m, c, k])}}\\) (each derivative of the output multiplies \\(Q(s) = \\frac{U}{ms^2 + cs + k}\\) by \\(s\\)). \\(G(1) = ${num(G(1))}\\).</p>`,
      verify: () => { const s = 0.9, A = [[0, 1], [-k / m, -c / m]], M = [[s - A[0][0], -A[0][1]], [-A[1][0], s - A[1][1]]], x = mv(inv2(M), [0, 1 / m]); return nearR(Cm[0] * x[0] + Cm[1] * x[1] + D, G(s), 1e-9); } };
  });
  // ======================= BLOCK DIAGRAMS (series, parallel, feedback, loops, integrator diagrams) =======================
  const BD = (() => {
    const ah = (x1, y1, x2, y2) => { const L = Math.hypot(x2 - x1, y2 - y1) || 1, ux = (x2 - x1) / L, uy = (y2 - y1) / L, bx = x2 - 8 * ux, by = y2 - 8 * uy;
      return `<polygon points="${x2},${y2} ${bx - 4 * uy},${by + 4 * ux} ${bx + 4 * uy},${by - 4 * ux}" style="fill:var(--text)"/>`; };
    const ln = (pts, arrow = true) => { const p = pts.map(q => q.join(",")).join(" "), n = pts.length;
      return `<polyline points="${p}" style="fill:none;stroke:var(--text);stroke-width:1.4"/>${arrow ? ah(...pts[n - 2], ...pts[n - 1]) : ""}`; };
    const box = (x, y, label, w) => { w = w || Math.max(46, 8 * label.length + 16);
      return `<rect x="${x - w / 2}" y="${y - 16}" width="${w}" height="32" rx="4" style="fill:var(--surface-2);stroke:var(--text);stroke-width:1.4"/><text x="${x}" y="${y + 5}" text-anchor="middle" style="font-size:13px">${label}</text>`; };
    const sum = (x, y, signs) => `<circle cx="${x}" cy="${y}" r="10" style="fill:var(--surface);stroke:var(--text);stroke-width:1.4"/>` +
      Object.entries(signs).map(([side, s]) => { const [dx, dy] = { w: [-16, -6], s: [8, 22], n: [8, -12], e: [14, -6] }[side]; return `<text x="${x + dx}" y="${y + dy}" style="font-size:13px;font-weight:700">${s}</text>`; }).join("");
    const dot = (x, y) => `<circle cx="${x}" cy="${y}" r="3" style="fill:var(--text)"/>`;
    const txt = (x, y, s, a = "middle") => `<text x="${x}" y="${y}" text-anchor="${a}" style="font-size:13px;font-style:italic">${s}</text>`;
    const svg = (W, H, parts, label) => `<svg class="diagram bd" viewBox="0 0 ${W} ${H}" style="max-width:${W}px;margin:.6rem auto" role="img" aria-label="${label}">${parts.join("")}</svg>`;
    return {
      // R → Σ → [G] → Y, feedback [H] (or unity if H is null)
      feedback(G, H, sign = "−") {
        const P = [txt(14, 74, "R"), ln([[24, 70], [80, 70]]), sum(90, 70, { w: "+", s: sign }), ln([[100, 70], [160, 70]]), box(205, 70, G, 90), ln([[250, 70], [350, 70]]), dot(310, 70), txt(362, 74, "Y", "start")];
        if (H) P.push(ln([[310, 70], [310, 130], [250, 130]]), box(205, 130, H, 90), ln([[160, 130], [90, 130], [90, 80]]));
        else P.push(ln([[310, 70], [310, 130], [90, 130], [90, 80]]));
        return svg(380, 150, P, `feedback loop with forward block ${G}`);
      },
      series(G1, G2) { return svg(380, 80, [txt(14, 44, "U"), ln([[24, 40], [70, 40]]), box(120, 40, G1, 96), ln([[168, 40], [212, 40]]), box(262, 40, G2, 96), ln([[310, 40], [352, 40]]), txt(362, 44, "Y", "start")], "two blocks in series"); },
      parallel(G1, G2, sign = "+") { return svg(380, 140, [txt(14, 74, "U"), ln([[24, 70], [80, 70]], false), dot(80, 70), ln([[80, 70], [80, 35], [140, 35]]), ln([[80, 70], [80, 105], [140, 105]]), box(190, 35, G1, 96), box(190, 105, G2, 96),
        ln([[238, 35], [300, 35], [300, 60]]), ln([[238, 105], [300, 105], [300, 80]]), sum(300, 70, { n: "+", s: sign }), ln([[310, 70], [352, 70]]), txt(362, 74, "Y", "start")], "two blocks in parallel"); },
      // R → Σ1 → [G1] → Σ2 → [G2] → Y, inner feedback H2 from Y to Σ2, outer feedback H1 (or unity) from Y to Σ1
      twoloop(G1, G2, H2, H1) {
        const P = [txt(12, 74, "R"), ln([[22, 70], [52, 70]]), sum(62, 70, { w: "+", s: "−" }), ln([[72, 70], [100, 70]]), box(140, 70, G1, 76), ln([[178, 70], [208, 70]]), sum(218, 70, { w: "+", n: "−" }), ln([[228, 70], [256, 70]]), box(296, 70, G2, 76), ln([[334, 70], [410, 70]]), dot(380, 70), txt(420, 74, "Y", "start"),
          ln([[380, 70], [380, 25], [330, 25]]), box(290, 25, H2, 76), ln([[252, 25], [218, 25], [218, 60]])];
        if (H1) P.push(ln([[380, 70], [380, 140], [260, 140]]), box(220, 140, H1, 76), ln([[182, 140], [62, 140], [62, 80]]));
        else P.push(ln([[380, 70], [380, 140], [62, 140], [62, 80]]));
        return svg(440, 160, P, "two-loop block diagram");
      },
      // unity feedback with a disturbance D added before the plant
      disturb(Cc, P) { return svg(440, 150, [txt(12, 74, "R"), ln([[22, 70], [52, 70]]), sum(62, 70, { w: "+", s: "−" }), ln([[72, 70], [104, 70]]), box(146, 70, Cc, 80), ln([[186, 70], [226, 70]]), sum(236, 70, { w: "+", n: "+" }), txt(236, 22, "D"), ln([[236, 28], [236, 60]]), ln([[246, 70], [276, 70]]), box(318, 70, P, 80), ln([[358, 70], [410, 70]]), dot(384, 70), txt(420, 74, "Y", "start"), ln([[384, 70], [384, 130], [62, 130], [62, 80]])], "unity feedback loop with a disturbance"); },
      // u → Σ → ∫ → x2 → ∫ → x1 ; y = b1·x2 + b0·x1 (+ d·u) ; feedback −a1·x2, −a0·x1 into Σ
      integ(a1, a0, b1, b0, d) {
        const g = v => (v < 0 ? "−" : "") + Math.abs(v);
        const P = [txt(12, 104, "u"), ln([[22, 100], [62, 100]]), sum(72, 100, { w: "+", n: "+", s: "+" }), ln([[82, 100], [112, 100]]), box(140, 100, "1/s", 52), ln([[166, 100], [226, 100]]), dot(196, 100), txt(210, 92, "x₂"), box(254, 100, "1/s", 52), ln([[280, 100], [330, 100]], false), dot(330, 100), txt(342, 92, "x₁"),
          ln([[196, 100], [196, 40], [158, 40]]), box(130, 40, g(a1), 52), ln([[104, 40], [72, 40], [72, 90]]),
          ln([[330, 100], [330, 168], [158, 168]]), box(130, 168, g(a0), 52), ln([[104, 168], [72, 168], [72, 110]]),
          ln([[330, 100], [370, 100]]), box(394, 100, g(b0), 46), ln([[417, 100], [446, 100]]), sum(456, 100, { s: "+", n: "+", ...(d ? { w: "+" } : {}) }), ln([[466, 100], [492, 100]]), txt(500, 104, "y", "start"),
          ln([[196, 40], [196, 14], [456, 14], [456, 26]], false), box(456, 40, g(b1), 46), ln([[456, 56], [456, 90]])];
        if (d) P.push(ln([[40, 100], [40, 200], [420, 200]], false), dot(40, 100), box(436, 200, g(d), 32), ln([[452, 200], [470, 200], [470, 130], [462, 108]]));
        return svg(520, d ? 220 : 190, P, "integrator block diagram");
      },
    };
  })();
  root.GH.BD = BD;
  // rational-function helpers [num, den] (real coefficients, highest power first)
  const rSeries = (a, b) => [convR(a[0], b[0]), convR(a[1], b[1])];
  const rPar = (a, b, sg = 1) => [addP(convR(a[0], b[1]), convR(b[0], a[1]).map(x => sg * x)), convR(a[1], b[1])];
  const rFb = (g, h, sg = -1) => [convR(g[0], h[1]), addP(convR(g[1], h[1]), convR(g[0], h[0]).map(x => -sg * x))]; // sg = −1: negative feedback
  const rAt = (r, s) => CX.div(CX.polyval(r[0], C(s)), CX.polyval(r[1], C(s))).re;
  const rTex = r => { const n = r[1][0]; return `\\dfrac{${ptex(r[0].map(x => x / n))}}{${ptex(r[1].map(x => x / n))}}`; };
  const stableP = d => CX.roots(d).every(z => z.re < -1e-9);
  const randTF = () => { const v = R.int(0, 2), K = R.int(1, 6), a = R.int(1, 5);
    if (v === 0) return { r: [[K], [1, a]], t: `${K}/(s+${a})`, k: `\\frac{${K}}{s + ${a}}` };
    if (v === 1) return { r: [[K], [1, 0]], t: `${K}/s`, k: `\\frac{${K}}{s}` };
    return { r: [[K], [1, a, 0]], t: `${K}/(s(s+${a}))`, k: `\\frac{${K}}{s(s + ${a})}` }; };
  const sinField = (T, w) => { const Tw = CX.div(CX.polyval(T[0], C(0, w)), CX.polyval(T[1], C(0, w))); return { amp: abs(Tw), ph: arg(Tw), Tw }; };

  regX("bd-basic", "Block diagrams: series, parallel and feedback", "transfer-functions", 2, "Transfer functions", () => {
    const kind = R.pick(["fb", "fb", "fbH", "pos", "series", "parallel"]);
    const G = randTF(), H = R.pick([1, 2, 3]), G2 = { r: [[R.int(1, 4)], [1, R.int(1, 5)]] }; G2.t = `${G2.r[0][0]}/(s+${G2.r[1][1]})`; G2.k = `\\frac{${G2.r[0][0]}}{s + ${G2.r[1][1]}}`;
    let T, fig, rule;
    if (kind === "fb") { T = rFb(G.r, [[1], [1]]); fig = BD.feedback(G.t, null); rule = `Unity negative feedback: \\(T = \\frac{G}{1 + G}\\) with \\(G = ${G.k}\\).`; }
    else if (kind === "fbH") { T = rFb(G.r, [[H], [1]]); fig = BD.feedback(G.t, String(H)); rule = `Negative feedback: \\(T = \\frac{G}{1 + GH}\\) with \\(G = ${G.k}\\), \\(H = ${H}\\).`; }
    else if (kind === "pos") { T = rFb(G2.r, [[H], [1]], 1); fig = BD.feedback(G2.t, String(H), "+"); rule = `<b>Positive</b> feedback (the sign at the summing junction is +): \\(T = \\frac{G}{1 - GH}\\) with \\(G = ${G2.k}\\), \\(H = ${H}\\).`; }
    else if (kind === "series") { T = rSeries(G.r, G2.r); fig = BD.series(G.t, G2.t); rule = `Series blocks multiply: \\(T = G_1G_2\\) with \\(G_1 = ${G.k}\\), \\(G_2 = ${G2.k}\\).`; }
    else { T = rPar(G.r, G2.r); fig = BD.parallel(G.t, G2.t); rule = `Parallel blocks feeding a summing junction add: \\(T = G_1 + G_2\\) with \\(G_1 = ${G.k}\\), \\(G_2 = ${G2.k}\\).`; }
    if (Math.abs(CX.polyval(T[1], C(1)).re) < 1e-9) return null;
    const st = stableP(T[1]), w = R.pick([1, 2]), sf = sinField(T, w);
    const s1 = rAt(T, 1);
    const fields = [fld("T(1)", s1)];
    if (st) { fields.unshift(fld("T(0)", rAt(T, 0))); fields.push(fld(`amplitude of y_ss for r = cos ${w}t`, sf.amp), fld("phase (rad)", sf.ph, "ang")); }
    const roots = CX.roots(T[1]).map(z => CX.str(z)).join(", ");
    return { q: `<p>Find the overall transfer function \\(T(s) = Y/${kind === "series" || kind === "parallel" ? "U" : "R"}\\) of the block diagram.</p>${fig}<p>Enter ${st ? "\\(T(0)\\), " : ""}\\(T(1)\\)${st ? `, and the steady-state amplitude and phase of \\(y\\) when the input is \\(\\cos ${w}t\\)` : " (the closed loop is unstable, so there is no steady state)"}.</p>`,
      fields,
      sol: `<p>${rule}</p><p>Clear the fractions (multiply top and bottom by the denominators) to get one rational function:</p>$$T(s) = ${rTex(T)}.$$<p>Poles: \\(${roots}\\) ⇒ ${st ? "stable" : "<b>unstable</b>"}. \\(T(1) = ${num(s1)}\\).${st ? ` DC gain \\(T(0) = ${num(rAt(T, 0))}\\)${kind === "fb" && G.r[1][G.r[1].length - 1] === 0 ? " (= 1 because \\(G\\) has a pole at 0: unity feedback around an integrator tracks a constant exactly)" : ""}. Frequency response: \\(T(${w}i) = ${CX.str(sf.Tw)}\\), so \\(y_{ss} = ${num(sf.amp)}\\cos(${w}t ${sf.ph < 0 ? "-" : "+"} ${num(Math.abs(sf.ph))})\\).` : ""}</p><p>Derivation of the feedback rule: \\(E = R \\mp HY\\), \\(Y = GE\\) ⇒ \\(Y(1 \\pm GH) = GR\\). Minus at the junction gives \\(1 + GH\\) in the denominator; plus gives \\(1 - GH\\).</p>`,
      verify: () => { const s = 0.7, g = rAt(G.r, s), g2 = rAt(G2.r, s), want = { fb: g / (1 + g), fbH: g / (1 + g * H), pos: g2 / (1 - g2 * H), series: g * g2, parallel: g + g2 }[kind]; return nearR(rAt(T, s), want, 1e-9); } };
  });

  regX("bd-loops", "Block diagrams: nested loops and disturbances", "transfer-functions", 2, "Transfer functions", () => {
    if (Math.random() < 0.5) {
      const K1 = R.int(1, 5), a = R.int(1, 4), K2 = R.int(1, 4), h2 = R.int(1, 3), h1 = R.pick([null, 2]);
      const G1 = [[K1], [1]], G2 = [[K2], [1, a]], H2 = [[h2], [1]], H1 = [[h1 || 1], [1]];
      const inner = rFb(G2, H2), T = rFb(rSeries(G1, inner), H1);
      if (!stableP(T[1])) return null;
      const fig = BD.twoloop(String(K1), `${K2}/(s+${a})`, String(h2), h1 ? String(h1) : null);
      return { q: `<p>Reduce the block diagram to a single transfer function \\(T = Y/R\\).</p>${fig}<p>Enter \\(T(0)\\) and \\(T(1)\\), and the closed-loop pole.</p>`,
        fields: [fld("T(0)", rAt(T, 0)), fld("T(1)", rAt(T, 1)), fld("pole", CX.roots(T[1])[0].re)],
        sol: `<p><b>Inside out.</b> The inner loop (forward \\(G_2 = \\frac{${K2}}{s + ${a}}\\), feedback ${h2}) collapses to \\(\\frac{G_2}{1 + ${h2}G_2} = \\frac{${K2}}{s + ${a + K2 * h2}}\\). It is in series with \\(G_1 = ${K1}\\). The outer loop has feedback ${h1 || "1 (unity)"}:</p>$$T = \\frac{G_1G_2}{1 + G_2H_2 + G_1G_2H_1} = ${rTex(T)}.$$<p>\\(T(0) = ${num(rAt(T, 0))}\\), \\(T(1) = ${num(rAt(T, 1))}\\), pole \\(${num(CX.roots(T[1])[0].re)}\\). The general two-loop formula: denominator = 1 + (sum of loop gains), numerator = forward-path gain.</p>`,
        verify: () => { const s = 0.6, g1 = K1, g2 = K2 / (s + a); return nearR(rAt(T, s), g1 * g2 / (1 + g2 * h2 + g1 * g2 * (h1 || 1)), 1e-9); } };
    }
    const integ = Math.random() < 0.5, K = R.int(1, 5), a = R.int(1, 4), b = R.int(1, 4);
    const Cc = integ ? [[K], [1, 0]] : [[K], [1]], P = [[b], [1, a]];
    const L = rSeries(Cc, P), Tr = rFb(L, [[1], [1]]), Td = rFb(P, Cc);
    if (!stableP(Tr[1])) return null;
    const dc = rAt(Td, 0);
    return { q: `<p>Unity feedback with controller \\(C = ${integ ? `\\frac{${K}}{s}` : K}\\), plant \\(P = \\frac{${b}}{s + ${a}}\\) and a disturbance \\(D\\) entering at the plant input.</p>${BD.disturb(integ ? `${K}/s` : String(K), `${b}/(s+${a})`)}<p>Find \\(Y/R\\) and \\(Y/D\\). For a unit step reference with \\(D = 0\\), and for a unit step disturbance with \\(R = 0\\), enter \\(y(\\infty)\\).</p>`,
      fields: [fld("y(∞) from R", rAt(Tr, 0)), fld("y(∞) from D", dc)],
      sol: `<p>Superposition: one input at a time. \\(Y = P(D + C(R - Y))\\) ⇒</p>$$\\frac{Y}{R} = \\frac{CP}{1 + CP} = ${rTex(Tr)},\\qquad \\frac{Y}{D} = \\frac{P}{1 + CP} = ${rTex(Td)}.$$<p>Both share the denominator \\(1 + CP\\) (stable here), so the final value theorem gives \\(y(\\infty) = T(0)\\): ${num(rAt(Tr, 0))} from the reference and ${num(dc)} from the disturbance. ${integ ? "The integrator in the controller (a pole at 0) makes \\(Y/R\\) equal 1 at \\(s = 0\\) and \\(Y/D\\) equal 0: perfect tracking and complete rejection of a constant disturbance." : "With a pure gain the tracking error \\(1 - T(0)\\) and the disturbance effect are both nonzero; a larger gain shrinks them."}</p>`,
      verify: () => { const s = 0.8, c = rAt(Cc, s), p = rAt(P, s); return nearR(rAt(Tr, s), c * p / (1 + c * p), 1e-9) && nearR(rAt(Td, s), p / (1 + c * p), 1e-9); } };
  });

  regX("bd-integrator", "Integrator block diagrams ↔ state space and G(s)", "state-space", 3, "State space", () => {
    const a1 = R.int(1, 6), a0 = R.int(1, 8), b1 = R.int(-3, 3), b0 = R.nz(-4, 4), d = Math.random() < 0.3 ? R.nz(-2, 2) : 0;
    const N = addP([b1, b0], [d, d * a1, d * a0]), Dn = [1, a1, a0], G = s => CX.polyval(N, C(s)).re / CX.polyval(Dn, C(s)).re;
    return { q: `<p>Each \\(1/s\\) block is an integrator; its output is a state. Write the state equations for \\(x = [x_1, x_2]^T\\), find \\(A, B, C, D\\) and \\(G(s) = Y/U\\).</p>${BD.integ(-a1, -a0, b1, b0, d)}<p>Each gain includes its sign, and every junction input is added. Enter \\(A_{21}, A_{22}, C_1, C_2, D\\) and \\(G(1)\\).</p>`,
      fields: [fld("A_21", -a0), fld("A_22", -a1), fld("C_1", b0), fld("C_2", b1), fld("D", d), fld("G(1)", G(1))],
      sol: `<p>The input of an integrator is the derivative of its output. The second integrator maps \\(x_2 \\to x_1\\), so \\(\\dot x_1 = x_2\\). The first integrator's input is the summing junction: \\(\\dot x_2 = u - ${a1}x_2 - ${a0}x_1\\). The output adds the taps: \\(y = ${lin([[b0, "x_1"], [b1, "x_2"], [d, "u"]])}\\).</p>$$A = \\begin{bmatrix}0 &amp; 1\\\\ ${-a0} &amp; ${-a1}\\end{bmatrix},\\ B = \\begin{bmatrix}0\\\\1\\end{bmatrix},\\ C = \\begin{bmatrix}${b0} &amp; ${b1}\\end{bmatrix},\\ D = ${d},\\qquad G(s) = \\frac{${ptex([b1, b0])}}{${ptex(Dn)}}${d ? ` + ${d} = \\frac{${ptex(N)}}{${ptex(Dn)}}` : ""}.$$<p>This is the controllable canonical form: the feedback gains are minus the denominator coefficients and the output taps are the numerator. A direct path from \\(u\\) to \\(y\\) is the \\(D\\) term. \\(G(1) = ${num(G(1))}\\).</p>`,
      verify: () => { const s = 1.4, M = [[s, -1], [a0, s + a1]], x = mv(inv2(M), [0, 1]); return nearR(b0 * x[0] + b1 * x[1] + d, G(s), 1e-9); } };
  });
})(typeof window !== "undefined" ? window : globalThis);
