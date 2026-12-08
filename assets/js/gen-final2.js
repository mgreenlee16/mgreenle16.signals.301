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
  const reg = (id, title, lesson, gen) => QZ.register(id, { title, exam: ["z-transform", "bode", "filters"].includes(lesson) ? 4 : 3, group: GROUP[lesson], lesson }, gen); // exam 4 = extras beyond the official scope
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
})(typeof window !== "undefined" ? window : globalThis);
