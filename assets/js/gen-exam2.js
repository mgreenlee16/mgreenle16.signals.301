/*
 * gen-exam2.js — problem generators for Exam 2: Laplace transforms, partial fractions and ODEs,
 * transfer functions (circuits, stability, final value, mass–spring–damper) and state space.
 * Conventions follow the course notes: G(s) = ∫_0^∞ e^{-st} g(t) dt, MATLAB polynomial order
 * (highest power first), and residues r_k at poles p_k so that g(t) = Σ r_k e^{p_k t}.
 */
(function (root) {
  "use strict";
  const CX = root.CX || require("./cx.js");
  const QZ = root.QZ || require("./quiz.js");
  if (!root.GH) require("./gen-exam1.js");
  const { C, add, sub, mul, div, abs, tex, ctex, num } = CX;
  const { lin, ptex, fld, mc } = root.GH;
  const R = QZ.R;
  const GROUP = { laplace: "Laplace transform", "inverse-laplace": "Partial fractions & ODEs", "transfer-functions": "Transfer functions", "state-space": "State space" };
  const reg = (id, title, lesson, gen) => QZ.register(id, { title, exam: lesson === "state-space" ? 3 : 2, group: GROUP[lesson], lesson }, gen);

  // ---------- helpers ----------
  const spn = p => (p === 0 ? "s" : `s ${p < 0 ? "+" : "-"} ${tex(Math.abs(p))}`); // s - p, no parentheses
  const sp = p => (p === 0 ? "s" : `(${spn(p)})`);
  const quad = (a, w) => `(${ptex([1, -2 * a, a * a + w * w])})`;
  const fr = (n, d) => `\\dfrac{${n}}{${d}}`;
  const ex = p => (p === 0 ? "" : `e^{${p === 1 ? "" : p === -1 ? "-" : tex(p)}t}`);
  const polyR = rs => CX.polyFromRoots(rs.map(r => CX.toC(r))).map(c => c.re);
  const convR = (a, b) => CX.conv(a, b).map(c => c.re);
  const pv = (p, s) => CX.polyval(p, CX.toC(s));
  const term = (pf, p, j = 1) => { const t = pf.terms.find(t => abs(sub(t.p, CX.toC(p))) < 1e-6 && t.j === j); return t ? t.c : C(0); };
  const G = (n, d, s) => div(pv(n, s), pv(d, s));
  const nearR = (a, b, tol = 1e-7) => Math.abs(a - b) <= tol * Math.max(1, Math.abs(b));
  const mat = M => `\\begin{bmatrix}${M.map(r => r.map(x => tex(x)).join("&")).join("\\\\")}\\end{bmatrix}`;
  const fact = n => (n <= 1 ? 1 : n * fact(n - 1));
  const Hn = Object.assign(root.GH, { spn, sp, quad, fr, polyR, convR });

  // ======================= LAPLACE TRANSFORM =======================
  // time-domain building blocks: body (LaTeX), f(t), F(s), and the transform as LaTeX given the coefficient
  function block() {
    const type = R.pick(["const", "exp", "tn", "cos", "sin", "ecos", "esin", "texp"]);
    const c = R.nz(-5, 6), a = R.nz(-4, 2), w = R.int(1, 5), n = R.int(1, 3);
    const cs = c === 1 ? "" : c === -1 ? "-" : tex(c);
    switch (type) {
      case "const": return { c, body: "", f: () => 1, F: s => div(1, s), Ft: fr(tex(c), "s"), amax: 0, name: "the constant (unit step)" };
      case "exp": return { c, body: ex(a), f: t => Math.exp(a * t), F: s => div(1, sub(s, a)), Ft: fr(tex(c), spn(a)), amax: a, name: `\\(e^{at}\\) with \\(a = ${a}\\)` };
      case "tn": return { c, body: n === 1 ? "t" : `t^{${n}}`, f: t => t ** n, F: s => div(fact(n), CX.pow(CX.toC(s), n + 1)), Ft: fr(tex(c * fact(n)), n === 0 ? "s" : `s^{${n + 1}}`), amax: 0, name: `\\(t^n\\): \\(n!/s^{n+1}\\)` };
      case "cos": return { c, body: `\\cos ${w === 1 ? "" : w}t`, f: t => Math.cos(w * t), F: s => div(s, add(mul(s, s), w * w)), Ft: fr(`${cs}s`, `s^2 + ${w * w}`), amax: 0, name: "\\(\\cos\\omega t\\): \\(s/(s^2+\\omega^2)\\)" };
      case "sin": return { c, body: `\\sin ${w === 1 ? "" : w}t`, f: t => Math.sin(w * t), F: s => div(w, add(mul(s, s), w * w)), Ft: fr(tex(c * w), `s^2 + ${w * w}`), amax: 0, name: "\\(\\sin\\omega t\\): \\(\\omega/(s^2+\\omega^2)\\)" };
      case "ecos": return { c, body: `${ex(a)}\\cos ${w === 1 ? "" : w}t`, f: t => Math.exp(a * t) * Math.cos(w * t), F: s => div(sub(s, a), add(mul(sub(s, a), sub(s, a)), w * w)), Ft: fr(`${cs}(${spn(a)})`, `${sp(a)}^2 + ${w * w}`), amax: a, name: "\\(e^{at}\\cos\\omega t\\): \\((s-a)/((s-a)^2+\\omega^2)\\)" };
      case "esin": return { c, body: `${ex(a)}\\sin ${w === 1 ? "" : w}t`, f: t => Math.exp(a * t) * Math.sin(w * t), F: s => div(w, add(mul(sub(s, a), sub(s, a)), w * w)), Ft: fr(tex(c * w), `${sp(a)}^2 + ${w * w}`), amax: a, name: "\\(e^{at}\\sin\\omega t\\): \\(\\omega/((s-a)^2+\\omega^2)\\)" };
      default: return { c, body: `t${ex(a)}`, f: t => t * Math.exp(a * t), F: s => div(1, mul(sub(s, a), sub(s, a))), Ft: fr(tex(c), `${sp(a)}^2`), amax: a, name: "\\(te^{at}\\): \\(1/(s-a)^2\\)" };
    }
  }
  reg("lp-pairs", "Laplace transform pairs", "laplace", () => {
    const k = R.int(2, 3), bs = [];
    while (bs.length < k) { const b = block(); if (!bs.some(x => x.body === b.body)) bs.push(b); }
    const gt = lin(bs.map(b => [b.c, b.body]));
    const amax = Math.max(...bs.map(b => b.amax)), s0 = Math.max(1, Math.floor(amax) + R.int(1, 2));
    const Gs = s => bs.reduce((acc, b) => add(acc, scaleC(b.F(s), b.c)), C(0));
    const val = Gs(C(s0)).re;
    const Gt = bs.map(b => b.Ft).join(" + ").replace(/\+ \\dfrac\{-/g, "- \\dfrac{");
    if (Math.random() < 0.35) {
      const b = bs[0];
      const wrong = [fr(tex(b.c), `${b.amax ? sp(-b.amax) : "s"}`), fr(`${tex(b.c)}s`, "s^2 - 4"), fr(tex(b.c), "s^2")].filter(x => x !== b.Ft);
      const opts = Array.from(new Set(wrong)).slice(0, 3);
      return mc(`<p>Which is the Laplace transform of \\(${lin([[b.c, b.body]])}\\)?</p>`, `\\(${b.Ft}\\)`, opts.map(o => `\\(${o}\\)`),
        `<p>Use the pair for ${b.name}, with linearity: \\(\\mathcal L\\{${lin([[b.c, b.body]])}\\} = ${b.Ft}\\).</p>`);
    }
    return {
      q: `<p>Find the Laplace transform \\(G(s)\\) of \\(g(t) = ${gt}\\) for \\(t \\ge 0\\) and its region of convergence \\(\\Re s &gt; \\gamma\\). To check, enter \\(G(${s0})\\) and \\(\\gamma\\).</p>`,
      fields: [fld(`G(${s0})`, val), fld("γ (ROC is ℜs > γ)", amax)],
      sol: `<p>The transform is linear, so transform term by term with the table:</p>$$G(s) = ${Gt}.$$<p>${bs.map(b => b.name).join("; ")}.</p><p>At \\(s = ${s0}\\): \\(G(${s0}) \\approx ${num(val)}\\). Each term converges for \\(\\Re s\\) greater than the real part of its pole (\\(e^{at}\\), \\(te^{at}\\), \\(e^{at}\\cos\\omega t\\): \\(\\Re s &gt; a\\); constants, \\(t^n\\), \\(\\cos\\omega t\\): \\(\\Re s &gt; 0\\)), so the region of convergence of the sum is the intersection, \\(\\Re s &gt; ${amax}\\).</p>`,
      verify: () => nearR(CX.integrate(t => Math.exp(-s0 * t) * bs.reduce((a, b) => a + b.c * b.f(t), 0), 0, 60, 6000).re, val, 1e-6),
    };
  });
  const scaleC = (z, k) => CX.scale(CX.toC(z), k);

  reg("lp-props", "Laplace properties", "laplace", () => {
    const v = R.int(0, 7);
    if (v === 7) { // integral inside a delay, like HW7 P1
      const t0 = R.int(1, 3), a = R.int(1, 4), n = R.int(1, 3), s0 = R.pick([0, 1]);
      const val = Math.exp(-t0 * s0) / (n + 1) * fact(n + 1) / (s0 + a) ** (n + 2);
      return { q: `<p>Find \\(F(s)\\) for \\(f(t) = e^{-${a}(t-${t0})}\\displaystyle\\int_0^{t-${t0}}u(t-${t0})\\,\\tau^{${n}}\\,d\\tau\\) (\\(u\\) the unit step), and enter \\(F(${s0})\\).</p>`, fields: [fld(`F(${s0})`, val)],
        sol: `<p>For \\(t &lt; ${t0}\\) the step kills it; for \\(t \\ge ${t0}\\) the integral is \\(\\frac{(t-${t0})^{${n + 1}}}{${n + 1}}\\). So \\(f = \\frac1{${n + 1}}(t-${t0})^{${n + 1}}e^{-${a}(t-${t0})}u(t-${t0})\\): a delayed copy of \\(\\frac1{${n + 1}}t^{${n + 1}}e^{-${a}t}\\), whose transform is \\(\\frac1{${n + 1}}\\cdot\\frac{${n + 1}!}{(s+${a})^{${n + 2}}}\\). With the delay rule,</p>$$F(s) = \\frac{${tex(fact(n + 1) / (n + 1))}e^{-${t0}s}}{(s + ${a})^{${n + 2}}},\\qquad F(${s0}) \\approx ${num(val)}.$$`,
        verify: () => nearR(CX.integrate(t => Math.exp(-s0 * t) * Math.exp(-a * (t - t0)) * (t - t0) ** (n + 1) / (n + 1), t0, 80, 20000).re, val, 1e-6) };
    }
    if (v === 6) { // delta function
      const k = R.int(0, 2);
      if (k === 0) { const t0 = R.int(1, 4), c = R.nz(-5, 5);
        return { q: `<p>Evaluate \\(\\displaystyle\\int_{-\\infty}^{\\infty}(t^2 ${c < 0 ? "-" : "+"} ${Math.abs(c)})\\,\\delta(t - ${t0})\\,dt\\).</p>`, fields: [fld("value", t0 * t0 + c)],
          sol: `<p>Sifting property: \\(\\int h(t)\\delta(t - t_0)\\,dt = h(t_0)\\). So the integral is \\(${t0}^2 ${c < 0 ? "-" : "+"} ${Math.abs(c)} = ${t0 * t0 + c}\\).</p>` }; }
      if (k === 1) { const t0 = R.int(1, 3), A = R.nz(-4, 5), B = R.nz(-4, 5), s0 = R.int(1, 2), ans = A + B * Math.exp(-s0 * t0);
        return { q: `<p>Find the Laplace transform of \\(g(t) = ${lin([[A, "\\delta(t)"], [B, `\\delta(t - ${t0})`]])}\\) and enter \\(G(${s0})\\).</p>`, fields: [fld(`G(${s0})`, ans)],
          sol: `<p>\\(\\mathcal L\\{\\delta\\} = 1\\) and \\(\\mathcal L\\{\\delta(t-t_0)\\} = e^{-st_0}\\), so \\(G(s) = ${A} ${B < 0 ? "-" : "+"} ${Math.abs(B)}e^{-${t0}s}\\) and \\(G(${s0}) = ${num(ans)}\\).</p>`, verify: () => nearR(ans, A + B * Math.exp(-s0 * t0)) }; }
      const a = R.int(1, 4), t1 = R.pick([0.5, 1, 2]), ans = Math.exp(-a * t1);
      return { q: `<p>A system has impulse response \\(g(t) = e^{-${a}t}\\). It is driven by \\(u(t) = \\delta(t)\\) (a sharp hammer blow). What is \\(y(t) = (g\\otimes\\delta)(t)\\) at \\(t = ${t1}\\)?</p>`, fields: [fld(`y(${t1})`, ans)],
        sol: `<p>\\(g\\otimes\\delta = g\\) (because \\(\\mathcal L\\{\\delta\\} = 1\\), so \\(Y = G\\)). That is why \\(g\\) is called the impulse response: \\(y(${t1}) = e^{-${a * t1}} \\approx ${num(ans)}\\).</p>` };
    }
    if (v === 0) { // derivative rule
      const a = R.nz(-4, 3), c = R.nz(-4, 5), s0 = Math.max(1, a + R.int(1, 3));
      const G0 = c / (s0 - a), ans = s0 * G0 - c;
      return { q: `<p>Let \\(g(t) = ${lin([[c, ex(a)]])}\\). Use the derivative rule \\(\\mathcal L\\{\\dot g\\} = sG(s) - g(0)\\) to find \\(\\mathcal L\\{\\dot g\\}\\), and enter its value at \\(s = ${s0}\\).</p>`,
        fields: [fld(`L{ġ}(${s0})`, ans)],
        sol: `<p>\\(G(s) = ${fr(tex(c), spn(a))}\\) and \\(g(0) = ${c}\\), so \\(sG(s) - g(0) = ${fr(`${tex(c)}s`, spn(a))} - ${tex(c)} = ${fr(tex(c * a), spn(a))}\\). This matches \\(\\dot g = ${lin([[c * a, ex(a)]])}\\). At \\(s=${s0}\\): \\(${num(ans)}\\).</p>`,
        verify: () => nearR(ans, c * a / (s0 - a)) };
    }
    if (v === 1) { // integral rule
      const w = R.int(1, 4), c = R.nz(-3, 4), s0 = R.int(1, 3), ans = c * w / (s0 * s0 + w * w) / s0;
      return { q: `<p>Find \\(\\mathcal L\\left\\{\\int_0^t ${lin([[c, `\\sin ${w}x`]])}\\,dx\\right\\}\\) and enter its value at \\(s = ${s0}\\).</p>`, fields: [fld(`value at s = ${s0}`, ans)],
        sol: `<p>Integration divides by \\(s\\): \\(\\mathcal L\\{\\int_0^t g\\} = G(s)/s = ${fr(tex(c * w), `s(s^2 + ${w * w})`)}\\), which is \\(${num(ans)}\\) at \\(s = ${s0}\\).</p>`,
        verify: () => nearR(CX.integrate(t => Math.exp(-s0 * t) * c * (1 - Math.cos(w * t)) / w, 0, 60, 6000).re, ans, 1e-6) };
    }
    if (v === 2) { // delay
      const a = R.int(1, 4), t0 = R.int(1, 3), s0 = R.int(1, 2), ans = Math.exp(-s0 * t0) / (s0 + a);
      return { q: `<p>Find the Laplace transform of \\(g(t) = e^{-${a}(t-${t0})}\\,1_+(t-${t0})\\) (zero before \\(t = ${t0}\\)), and enter its value at \\(s = ${s0}\\).</p>`, fields: [fld(`G(${s0})`, ans)],
        sol: `<p>Shifting rule: \\(\\mathcal L\\{f(t-t_0)1_+(t-t_0)\\} = e^{-st_0}F(s)\\) with \\(f = ${ex(-a)}\\). So \\(G(s) = ${fr(`e^{-${t0}s}`, `s + ${a}`)}\\), and \\(G(${s0}) = e^{-${s0 * t0}}/${s0 + a} \\approx ${num(ans)}\\).</p>`,
        verify: () => nearR(CX.integrate(t => Math.exp(-s0 * t) * Math.exp(-a * (t - t0)), t0, 80, 6000).re, ans, 1e-6) };
    }
    if (v === 3) { // convolution
      const [a, b] = R.distinct(2, -4, -1), t1 = R.pick([1, 2]), ans = (Math.exp(a * t1) - Math.exp(b * t1)) / (a - b);
      return { q: `<p>Compute the convolution \\((g\\otimes u)(t) = \\int_0^t g(t-\\sigma)u(\\sigma)\\,d\\sigma\\) for \\(g = ${ex(a)}\\) and \\(u = ${ex(b)}\\), using Laplace transforms. Enter its value at \\(t = ${t1}\\).</p>`,
        fields: [fld(`(g⊗u)(${t1})`, ans)],
        sol: `<p>\\(\\mathcal L\\{g\\otimes u\\} = G(s)U(s) = ${fr("1", `${sp(a)}${sp(b)}`)} = ${fr(tex(1 / (a - b)), spn(a))} + ${fr(tex(1 / (b - a)), spn(b))}\\). So \\((g\\otimes u)(t) = ${fr(`${ex(a)} - ${ex(b)}`, tex(a - b))}\\), which is \\(${num(ans)}\\) at \\(t = ${t1}\\).</p>`,
        verify: () => nearR(CX.integrate(sg => Math.exp(a * (t1 - sg)) * Math.exp(b * sg), 0, t1, 400).re, ans, 1e-8) };
    }
    if (v === 4) { // multiplication by e^{at}
      const a = R.nz(-4, 3), w = R.int(1, 5);
      const right = `${fr(`${w}`, `${sp(a)}^2 + ${w * w}`)}`;
      return mc(`<p>Given \\(\\mathcal L\\{\\sin ${w}t\\} = ${fr(w, `s^2+${w * w}`)}\\), what is \\(\\mathcal L\\{${ex(a)}\\sin ${w}t\\}\\)?</p>`, `\\(${right}\\)`,
        [`\\(${fr(w, `${sp(-a)}^2 + ${w * w}`)}\\)`, `\\(${fr(`${w}`, `s^2 + ${w * w}`)}\\cdot${fr(1, spn(a))}\\)`, `\\(${fr(`${sp(a)}`, `${sp(a)}^2 + ${w * w}`)}\\)`],
        `<p>Multiplying by \\(e^{at}\\) replaces \\(s\\) by \\(s - a\\): \\(\\mathcal L\\{e^{at}g\\} = G(s-a)\\). With \\(a = ${a}\\), \\(s \\to ${spn(a)}\\).</p>`);
    }
    const t0 = R.int(1, 3);
    return mc(`<p>What is the Laplace transform of \\(g(t) = e^{-(t-${t0})}\\) for \\(t \\ge 0\\) (no step function)?</p>`, `\\(${fr(`e^{${t0}}`, "s+1")}\\)`,
      [`\\(${fr(`e^{-${t0}s}`, "s+1")}\\)`, `\\(${fr(1, `s+1`)}\\)`, `\\(${fr(`e^{-${t0}}`, "s+1")}\\)`],
      `<p>\\(e^{-(t-${t0})} = e^{${t0}}e^{-t}\\) for all \\(t\\ge0\\), so the transform is \\(e^{${t0}}/(s+1)\\). The shift rule \\(e^{-st_0}G(s)\\) applies only to \\(g(t-t_0)1_+(t-t_0)\\), which is zero on \\([0,t_0)\\). This is the warning example in the notes.</p>`);
  });

  // ======================= PARTIAL FRACTIONS & ODEs =======================
  function numFor(poles, deg) { // random integer numerator of given degree, nonzero at every pole
    for (let tries = 0; tries < 50; tries++) {
      const p = Array.from({ length: deg + 1 }, (_, i) => (i === 0 ? R.nz(-4, 6) : R.int(-6, 9)));
      if (poles.every(q => abs(pv(p, q)) > 1e-9)) return p;
    }
    return [1];
  }
  reg("pf-real", "Partial fractions: distinct real poles", "inverse-laplace", () => {
    const n = R.pick([2, 3, 3]), poles = R.distinct(n, -6, 1).sort((a, b) => b - a);
    const nm = numFor(poles, R.int(0, n - 1)), den = polyR(poles), pf = CX.residues(nm, den);
    const res = poles.map(p => term(pf, p).re);
    const den2 = poles.map(sp).join("");
    return {
      q: `<p>Find the partial fraction expansion and the inverse Laplace transform of</p>$$G(s) = ${fr(ptex(nm), den2)}.$$<p>Enter the coefficient of each term.</p>`,
      fields: poles.map((p, i) => fld(`coefficient of \\(\\frac{1}{${spn(p)}}\\)`, res[i])),
      sol: `<p>Cover-up: \\(a_j = [G(s)(s - \\lambda_j)]_{s=\\lambda_j}\\).</p>${poles.map((p, i) => `$$a_{${i + 1}} = \\left[${fr(ptex(nm), poles.filter(q => q !== p).map(sp).join("") || "1")}\\right]_{s=${p}} = ${fr(num(pv(nm, p).re), num(poles.filter(q => q !== p).reduce((a, q) => a * (p - q), 1)))} = ${tex(res[i])}$$`).join("")}<p>So</p>$$G(s) = ${poles.map((p, i) => fr(tex(res[i]), spn(p))).join(" + ").replace(/\+ \\dfrac\{-/g, "- \\dfrac{")},\\qquad g(t) = ${lin(poles.map((p, i) => [res[i], ex(p)]))}.$$<p>In MATLAB: <code>[r,p] = residue([${nm.join(" ")}], [${den.map(x => num(x)).join(" ")}])</code>.</p>`,
      verify: () => [0.37, 2.1].every(s => CX.near(G(nm, den, C(s)), poles.reduce((a, p, i) => add(a, div(res[i], s - p)), C(0)), 1e-9)),
    };
  });
  reg("pf-complex", "Partial fractions: complex poles", "inverse-laplace", () => {
    const a = R.int(-3, 0), w = R.int(1, 3), hasReal = Math.random() < 0.65, p = R.int(-4, 0);
    const lam = C(a, w);
    const den = hasReal ? convR([1, -p], [1, -2 * a, a * a + w * w]) : [1, -2 * a, a * a + w * w];
    const poleList = hasReal ? [C(p), lam, CX.conj(lam)] : [lam, CX.conj(lam)];
    const nm = numFor(poleList, R.int(0, hasReal ? 1 : 1));
    const pf = CX.residues(nm, den), g = term(pf, lam), A = hasReal ? term(pf, p).re : 0;
    const B = 2 * g.re, Cc = -2 * g.im;
    const fields = [fld(`residue γ at \\(${ctex(lam)}\\)`, g, "cx")];
    if (hasReal) fields.push(fld(`A (coefficient of \\(${ex(p) || "1"}\\))`, A));
    fields.push(fld(`B (of \\(${ex(a)}\\cos ${w === 1 ? "" : w}t\\))`, B), fld(`C (of \\(${ex(a)}\\sin ${w === 1 ? "" : w}t\\))`, Cc));
    return {
      q: `<p>Let</p>$$G(s) = ${fr(ptex(nm), `${hasReal ? sp(p) : ""}${quad(a, w)}`)}.$$<p>Find the residue \\(\\gamma\\) at the pole \\(${ctex(lam)}\\), and write \\(g(t) = ${hasReal ? `A${ex(p)} + ` : ""}${ex(a)}\\big(B\\cos ${w === 1 ? "" : w}t + C\\sin ${w === 1 ? "" : w}t\\big)\\).</p>`,
      fields,
      sol: `<p>The quadratic has roots \\(${a} \\pm ${w === 1 ? "" : w}i\\). ${hasReal ? `The real pole gives \\(A = [G(s)${sp(p)}]_{s=${p}} = ${tex(A)}\\). ` : ""}For the complex pole, cover up its own factor:</p>$$\\gamma = \\left[${fr(ptex(nm), `${hasReal ? sp(p) : ""}(s - (${ctex(CX.conj(lam))}))`)}\\right]_{s = ${ctex(lam)}} = ${ctex(g)}.$$<p>The conjugate pole has residue \\(\\bar\\gamma\\). By Lemma 1 of the notes, \\(\\frac{\\gamma}{s-a-i\\omega} + \\frac{\\bar\\gamma}{s-a+i\\omega} \\to 2\\Re(\\gamma)e^{at}\\cos\\omega t - 2\\Im(\\gamma)e^{at}\\sin\\omega t\\). So \\(B = 2\\Re\\gamma = ${tex(B)}\\) and \\(C = -2\\Im\\gamma = ${tex(Cc)}\\).</p>`,
      verify: () => [0.5, 1.7].every(t => nearR(A * Math.exp(p * t) * (hasReal ? 1 : 0) + Math.exp(a * t) * (B * Math.cos(w * t) + Cc * Math.sin(w * t)), CX.invLaplaceAt(pf, t), 1e-8)),
    };
  });
  reg("pf-repeated", "Partial fractions: repeated poles", "inverse-laplace", () => {
    const [p, q] = R.distinct(2, -4, 0);
    const den = convR(polyR([p, p]), [1, -q]), nm = numFor([p, q], R.int(0, 2));
    const pf = CX.residues(nm, den);
    const c2 = term(pf, p, 2).re, c1 = term(pf, p, 1).re, d = term(pf, q, 1).re;
    const np = pv(nm, p).re, ndp = pv(CX.polyDeriv(nm.map(x => C(x))), p).re;
    return {
      q: `<p>Find the partial fraction expansion of</p>$$G(s) = ${fr(ptex(nm), `${sp(p)}^2${sp(q)}`)} = ${fr("c_2", `${sp(p)}^2`)} + ${fr("c_1", spn(p))} + ${fr("d", spn(q))},$$<p>and hence \\(g(t) = c_2t${ex(p)} + c_1${ex(p)} + d${ex(q)}\\).</p>`,
      fields: [fld("c₂", c2), fld("c₁", c1), fld("d", d)],
      sol: `<p>\\(d = [G(s)${sp(q)}]_{s=${q}} = ${fr(num(pv(nm, q).re), num((q - p) ** 2))} = ${tex(d)}\\). Multiply by \\(${sp(p)}^2\\): \\(h(s) = ${fr(ptex(nm), spn(q))}\\). Then \\(c_2 = h(${p}) = ${tex(c2)}\\) and \\(c_1 = h'(${p}) = \\frac{n'(${p})(${p} - (${q})) - n(${p})}{(${p} - (${q}))^2} = \\frac{${num(ndp)}\\cdot${p - q} - (${num(np)})}{${(p - q) ** 2}} = ${tex(c1)}\\).</p><p>(Equivalently, subtract the \\(c_2\\) term and use cover-up again, as in the notes.) So \\(g(t) = ${lin([[c2, `t${ex(p)}`], [c1, ex(p)], [d, ex(q)]])}\\).</p>`,
      verify: () => [0.3, 2.2].every(s => CX.near(G(nm, den, C(s)), C(c2 / (s - p) ** 2 + c1 / (s - p) + d / (s - q)), 1e-9)),
    };
  });
  reg("pf-proper", "Proper G(s): direct term and δ(t)", "inverse-laplace", () => {
    const [p1, p2] = R.distinct(2, -5, 0).sort((a, b) => b - a), b2 = R.nz(-3, 4);
    const nm = [b2, R.int(-6, 8), R.int(-6, 8)], den = polyR([p1, p2]);
    if ([p1, p2].some(p => Math.abs(pv(nm, p).re) < 1e-9)) return null;
    const pf = CX.residues(nm, den), r1 = term(pf, p1).re, r2 = term(pf, p2).re;
    return {
      q: `<p>\\(G(s) = ${fr(ptex(nm), `${sp(p1)}${sp(p2)}`)}\\) has numerator and denominator of the same degree. Write \\(G(s) = k + ${fr("r_1", spn(p1))} + ${fr("r_2", spn(p2))}\\) and \\(g(t) = k\\,\\delta(t) + r_1${ex(p1) || "\\cdot1"} + r_2${ex(p2) || "\\cdot1"}\\).</p>`,
      fields: [fld("k", b2), fld("r₁", r1), fld("r₂", r2)],
      sol: `<p>The direct term is \\(k = G(\\infty) = ${b2}\\) (ratio of leading coefficients). Cover-up gives \\(r_1 = [G(s)${sp(p1)}]_{s=${p1}} = ${tex(r1)}\\) and \\(r_2 = [G(s)${sp(p2)}]_{s=${p2}} = ${tex(r2)}\\). The constant \\(k\\) transforms back to \\(k\\delta(t)\\): \\(g(t) = ${tex(b2)}\\delta(t) + ${lin([[r1, ex(p1)], [r2, ex(p2)]])}\\). MATLAB's <code>[r,p,k] = residue(num,den)</code> returns the same \\(k\\).</p>`,
      verify: () => CX.near(pf.k, C(b2)) && CX.near(G(nm, den, C(0.7)), C(b2 + r1 / (0.7 - p1) + r2 / (0.7 - p2)), 1e-9),
    };
  });
  reg("pf-ode", "Solving ODEs with Laplace", "inverse-laplace", () => {
    if (Math.random() < 0.35) { // y'' + a1 y' + a0 y = c e^{-b t}, like the instructor practice set (Problems 2 and 5)
      const [p, q] = R.distinct(2, 2, 7).sort((x, y) => x - y), b = R.int(1, 7), c = R.nz(-4, 8), y0 = R.int(-2, 3), y1 = R.int(-3, 4);
      if (b === p || b === q) return null;
      const a1 = p + q, a0 = p * q;
      // Y = [y0 s + y1 + a1 y0](s + b) + c over (s+b)(s+p)(s+q)
      const nm = convR([y0, y1 + a1 * y0], [1, b]).map((x, i, arr) => x + (i === arr.length - 1 ? c : 0));
      const den = polyR([-b, -p, -q]), pf = CX.residues(nm, den);
      const Kb = term(pf, -b).re, Kp = term(pf, -p).re, Kq = term(pf, -q).re;
      return { q: `<p>Solve \\(\\ddot y + ${a1}\\dot y + ${a0}y = ${lin([[c, ex(-b)]])}\\), \\(y(0) = ${y0}\\), \\(\\dot y(0) = ${y1}\\), writing \\(y(t) = A${ex(-b)} + B${ex(-p)} + C${ex(-q)}\\).</p>`,
        fields: [fld("A", Kb), fld("B", Kp), fld("C", Kq)],
        sol: `<p>Transform: \\(s^2Y - ${y0}s - ${y1} + ${a1}(sY - ${y0}) + ${a0}Y = \\frac{${c}}{s + ${b}}\\), so</p>$$Y = \\frac{${ptex([y0, y1 + a1 * y0])}}{(s + ${p})(s + ${q})} + \\frac{${c}}{(s + ${b})(s + ${p})(s + ${q})} = \\frac{${ptex(nm)}}{(s + ${b})(s + ${p})(s + ${q})}.$$<p>Cover-up: \\(A = ${tex(Kb)}\\), \\(B = ${tex(Kp)}\\), \\(C = ${tex(Kq)}\\). Check: \\(A + B + C = ${tex(Kb + Kp + Kq)} = y(0)\\) ✓ and \\(-${b}A - ${p}B - ${q}C = ${tex(-b * Kb - p * Kp - q * Kq)} = \\dot y(0)\\) ✓. ${Math.abs(Kb) < 1e-9 || Math.abs(Kp) < 1e-9 || Math.abs(Kq) < 1e-9 ? "(A coefficient is zero: a factor cancelled, as in the practice set's Problem 2.)" : ""}</p>`,
        verify: () => nearR(Kb + Kp + Kq, y0) && nearR(-b * Kb - p * Kp - q * Kq, y1) };
    }
    if (Math.random() < 0.3) { // first order with exponential forcing
      const a = R.int(1, 5), b = R.nz(-4, 2), c = R.nz(-6, 6), y0 = R.int(-4, 4);
      if (b === -a) return null;
      const B = c / (b + a), A = y0 - B;
      return { q: `<p>Solve \\(\\dot y + ${a}y = ${lin([[c, ex(b)]])}\\), \\(y(0) = ${y0}\\), in the form \\(y(t) = A${ex(-a)} + B${ex(b)}\\).</p>`, fields: [fld("A", A), fld("B", B)],
        sol: `<p>Transform: \\(sY - ${y0} + ${a}Y = ${fr(tex(c), spn(b))}\\), so \\(Y = ${fr(y0, `s+${a}`)} + ${fr(tex(c), `(s+${a})${sp(b)}`)}\\). Cover-up on the second term: \\(B = ${fr(c, `${b}+${a}`)} = ${tex(B)}\\), and its \\(1/(s+${a})\\) part is \\(-B\\). So \\(A = ${y0} - B = ${tex(A)}\\).</p>`,
        verify: () => nearR(A + B, y0) && nearR(-a * A + b * B + a * (A + B), c) };
    }
    const [p1, p2] = R.distinct(2, -5, -1).sort((x, y) => y - x), a1 = -(p1 + p2), a0 = p1 * p2;
    const yf = R.int(-3, 4), c = a0 * yf, y0 = R.int(-3, 4), y1 = R.int(-8, 8);
    if (!c && !y0 && !y1) return null;
    // Y = (y0 s^2 + (y1 + a1 y0) s + c) / (s (s-p1)(s-p2))
    const nm = [y0, y1 + a1 * y0, c], den = convR([1, 0], polyR([p1, p2]));
    const pf = CX.residues(nm, den), A = term(pf, 0).re, B = term(pf, p1).re, Cc = term(pf, p2).re;
    return {
      q: `<p>Solve \\(\\ddot y + ${a1}\\dot y + ${a0}y = ${c}\\) with \\(y(0) = ${y0}\\), \\(\\dot y(0) = ${y1}\\). Write \\(y(t) = A + B${ex(p1)} + C${ex(p2)}\\).</p>`,
      fields: [fld("A", A), fld("B", B), fld("C", Cc)],
      sol: `<p>Transform with \\(\\mathcal L\\{\\ddot y\\} = s^2Y - sy(0) - \\dot y(0)\\) and \\(\\mathcal L\\{\\dot y\\} = sY - y(0)\\):</p>$$(s^2 + ${a1}s + ${a0})Y = ${lin([[y0, "s"], [y1 + a1 * y0, ""]])} + ${fr(c, "s")} \\;\\Rightarrow\\; Y(s) = ${fr(ptex(nm), `s${sp(p1)}${sp(p2)}`)}.$$<p>Cover-up: \\(A = [sY]_{s=0} = ${tex(A)}\\) (the final value \\(${c}/${a0}\\)), \\(B = [Y${sp(p1)}]_{s=${p1}} = ${tex(B)}\\), \\(C = [Y${sp(p2)}]_{s=${p2}} = ${tex(Cc)}\\). Check: \\(A + B + C = ${tex(A + B + Cc)} = y(0)\\). ✓</p>`,
      verify: () => nearR(A + B + Cc, y0) && nearR(p1 * B + p2 * Cc, y1) && nearR(a0 * A, c),
    };
  });

  // ======================= TRANSFER FUNCTIONS =======================
  reg("tf-ode", "Transfer function of an ODE", "transfer-functions", () => {
    const n = R.pick([2, 3]), a = Array.from({ length: n }, () => R.int(-3, 9)); a[n - 1] = R.nz(1, 9);
    const b1 = R.int(0, 3), b0 = R.nz(-5, 8);
    const lhs = lin([[1, `y^{(${n})}`.replace("y^{(2)}", "\\ddot y").replace("y^{(3)}", "y^{(3)}")], ...a.map((c, i) => { const k = n - 1 - i; return [c, k === 2 ? "\\ddot y" : k === 1 ? "\\dot y" : "y"]; })]);
    const rhs = lin([[b1, "\\dot u"], [b0, "u"]]);
    const den = [1, ...a], nmr = b1 ? [b1, b0] : [b0];
    const Gt = fr(ptex(nmr), ptex(den));
    if (Math.random() < 0.5) {
      const wrong = [fr(ptex(den), ptex(nmr)), fr(tex(b0), ptex(den)), fr(ptex(nmr), ptex([1, ...a.map((c, i) => (i === a.length - 1 ? c : -c))]))].filter(x => x !== Gt);
      return mc(`<p>What is the transfer function \\(G = Y/U\\) of \\(${lhs} = ${rhs}\\)?</p>`, `\\(${Gt}\\)`, Array.from(new Set(wrong)).slice(0, 3).map(x => `\\(${x}\\)`),
        `<p>Set all initial conditions to zero and transform: each derivative becomes a power of \\(s\\). Then \\((${ptex(den)})Y = (${ptex(nmr)})U\\), so \\(G(s) = ${Gt}\\).</p>`);
    }
    const g0 = b0 / a[n - 1], s1 = C(1), g1 = G(nmr, den, s1).re;
    if (!isFinite(g1)) return null;
    return { q: `<p>For \\(${lhs} = ${rhs}\\), find the transfer function \\(G(s) = Y(s)/U(s)\\). Enter its DC gain \\(G(0)\\) and the value \\(G(1)\\).</p>`,
      fields: [fld("G(0)", g0), fld("G(1)", g1)],
      sol: `<p>Zero initial conditions: \\((${ptex(den)})Y = (${ptex(nmr)})U\\), so \\(G(s) = ${Gt}\\). Then \\(G(0) = ${fr(b0, a[n - 1])} = ${tex(g0)}\\) and \\(G(1) = ${fr(b1 + b0, den.reduce((x, y) => x + y, 0))} = ${tex(g1)}\\).</p>`,
      verify: () => nearR(g1, (b1 + b0) / den.reduce((x, y) => x + y, 0)) };
  });
  reg("tf-stability", "Stability and the final value theorem", "transfer-functions", () => {
    const parts = [], poles = [];
    const nReal = R.int(1, 2);
    for (let i = 0; i < nReal; i++) { const p = R.pick([-5, -4, -3, -2, -1, -1, 0, 1, 2]); parts.push(sp(p)); poles.push(C(p)); }
    if (Math.random() < 0.7) { const a = R.pick([-3, -2, -1, -1, 0, 1]), w = R.int(1, 3); parts.push(quad(a, w)); poles.push(C(a, w), C(a, -w)); }
    const z = R.int(-5, 5), K = R.nz(1, 12), u0 = R.nz(-4, 6);
    const stable = poles.every(p => p.re < -1e-12);
    const den = poles.reduce((acc, p) => CX.conv(acc, [C(1), CX.neg(p)]), [C(1)]).map(c => c.re);
    const nmr = [K, -K * z];
    const g0 = G(nmr, den, C(0)).re, yinf = g0 * u0;
    if (poles.some(p => abs(sub(p, C(z))) < 1e-9)) return null;
    const Gtex = fr(z === 0 ? `${K === 1 ? "" : K}s` : `${K === 1 ? "" : K}(${spn(z)})`, parts.join(""));
    const correct = stable ? `Stable; \\(y(\\infty) = ${tex(yinf)}\\)` : "Unstable; \\(y(\\infty)\\) is not defined";
    const wrong = stable ? [`Stable; \\(y(\\infty) = ${tex(u0)}\\)`, "Unstable; \\(y(\\infty)\\) is not defined", `Stable; \\(y(\\infty) = ${tex(-yinf)}\\)`, "Stable; \\(y(\\infty) = 0\\)"]
      : [isFinite(yinf) ? `Stable; \\(y(\\infty) = ${tex(yinf)}\\)` : `Stable; \\(y(\\infty) = \\infty\\)`, `Stable; \\(y(\\infty) = ${tex(u0)}\\)`, "Stable; \\(y(\\infty) = 0\\)"];
    const opts = Array.from(new Set(wrong.filter(w => w !== correct))).slice(0, 3);
    return mc(`<p>\\(G(s) = ${Gtex}\\) is driven by the constant input \\(u(t) = ${u0}\\) with zero initial conditions. Is \\(G\\) stable, and what is \\(y(\\infty)\\)?</p>`, correct, opts,
      `<p>The poles are \\(${poles.map(p => ctex(p)).join(",\\ ")}\\). ${stable ? `All lie in the open left half-plane, so \\(G\\) is stable and the final value theorem gives \\(y(\\infty) = G(0)u_0 = ${tex(g0)}\\cdot${u0} = ${tex(yinf)}\\).` : `At least one pole has \\(\\Re\\lambda \\ge 0\\), so \\(G\\) is not stable. The final value theorem does not apply: the output grows, or (for poles on the imaginary axis) oscillates without settling, or (for a pole at 0 together with the step's own pole) ramps.`}</p>`);
  });
  reg("tf-circuit", "Circuits and impedance", "transfer-functions", () => {
    const v = R.int(0, 3);
    if (v === 0) { // series RLC, output across C/R/L
      const Lv = R.pick([1, 1, 2]), Cv = R.pick([0.5, 0.25, 0.2, 0.1, 1]), Rv = R.pick([1, 2, 3, 4, 6]), V0 = R.pick([5, 10, 12]);
      const out = R.pick(["C", "R", "L"]);
      const den = [Lv * Cv, Rv * Cv, 1], rs = CX.roots(den), lam = rs.reduce((a, b) => (b.im > a.im ? b : a));
      const yinf = out === "C" ? V0 : 0;
      const nmr = { C: "1", R: `${tex(Rv * Cv)}s`, L: `${tex(Lv * Cv)}s^2` }[out];
      return { q: `<p>A series loop has a voltage source \\(u\\), a resistor \\(R = ${Rv}\\,\\Omega\\), an inductor \\(L = ${Lv}\\) H and a capacitor \\(C = ${Cv}\\) F. The output \\(y\\) is the voltage across the ${{ C: "capacitor", R: "resistor", L: "inductor" }[out]}. Find the pole with the larger imaginary part (enter real and imaginary parts), and \\(y(\\infty)\\) when \\(u(t) = ${V0}\\) V.</p>`,
        fields: [fld("Re λ", lam.re), fld("Im λ", lam.im), fld("y(∞) (V)", yinf)],
        sol: `<p>Impedances add in series: \\(R + Ls + \\frac1{Cs}\\), so \\(I = \\frac{Cs\\,U}{LCs^2 + RCs + 1}\\) and the output is \\(Z_{\\text{out}}I\\):</p>$$G(s) = ${fr(nmr, ptex(den))}.$$<p>Poles: roots of \\(${ptex(den)}\\), i.e. \\(${ctex(lam)}\\)${Math.abs(lam.im) > 1e-9 ? ` and its conjugate (underdamped: oscillates at ${num(lam.im)} rad/s, decays like \\(e^{${num(lam.re)}t}\\))` : " (both real: no oscillation)"}. Stable, so \\(y(\\infty) = G(0)\\cdot${V0} = ${yinf}\\) V. ${out === "C" ? "At steady state no current flows, so the whole source voltage sits on the capacitor." : "At steady state the current is zero, so there is no voltage across R or L."}</p>`,
        verify: () => abs(pv(den, lam)) < 1e-9 };
    }
    if (v === 1) { // impedance combination at s0
      const Rv = R.int(1, 5), Lv = R.int(1, 3), Cv = R.pick([0.5, 0.25, 1]), s0 = R.int(1, 3), k = R.int(0, 2);
      const ZR = Rv, ZL = Lv * s0, ZC = 1 / (Cv * s0), par = (a, b) => a * b / (a + b);
      const [desc, val, formula] = [
        [`a resistor \\(R = ${Rv}\\) in series with an inductor \\(L = ${Lv}\\) and capacitor \\(C = ${Cv}\\) in parallel`, ZR + par(ZL, ZC), `R + \\frac{Ls\\cdot\\frac1{Cs}}{Ls + \\frac1{Cs}} = R + \\frac{Ls}{LCs^2 + 1}`],
        [`a resistor \\(R = ${Rv}\\) and a capacitor \\(C = ${Cv}\\) in parallel, in series with an inductor \\(L = ${Lv}\\)`, ZL + par(ZR, ZC), `Ls + \\frac{R}{RCs + 1}`],
        [`a resistor \\(R = ${Rv}\\), inductor \\(L = ${Lv}\\) and capacitor \\(C = ${Cv}\\) all in parallel`, 1 / (1 / ZR + 1 / ZL + 1 / ZC), `\\left(\\frac1R + \\frac1{Ls} + Cs\\right)^{-1} = \\frac{RLs}{RLCs^2 + Ls + R}`],
      ][k];
      return { q: `<p>Find the impedance \\(Z(s)\\) of ${desc}, and enter \\(Z(${s0})\\).</p>`, fields: [fld(`Z(${s0})`, val)],
        sol: `<p>Impedances: \\(Z_R = R\\), \\(Z_L = Ls\\), \\(Z_C = 1/(Cs)\\). Series impedances add; parallel ones combine as \\((1/Z_1 + 1/Z_2)^{-1}\\).</p>$$Z(s) = ${formula},\\qquad Z(${s0}) \\approx ${num(val)}.$$`,
        verify: () => isFinite(val) };
    }
    if (v === 2) { // divider R1 with (R2 || C)
      const R1 = R.int(1, 4), R2 = R.int(1, 4), Cv = R.pick([0.5, 0.25, 1, 2]);
      const pole = -(R1 + R2) / (R1 * R2 * Cv), g0 = R2 / (R1 + R2);
      return { q: `<p>A source \\(u\\) drives a resistor \\(R_1 = ${R1}\\) in series with the parallel pair \\(R_2 = ${R2}\\), \\(C = ${Cv}\\). The output \\(y\\) is the voltage across the parallel pair. Find \\(G(0)\\) and the pole of \\(G(s)\\).</p>`,
        fields: [fld("G(0)", g0), fld("pole", pole)],
        sol: `<p>Voltage divider: \\(G = \\frac{Z_2}{Z_1 + Z_2}\\) with \\(Z_1 = R_1\\), \\(Z_2 = \\frac{R_2}{R_2Cs + 1}\\). So</p>$$G(s) = \\frac{R_2}{R_1R_2Cs + R_1 + R_2} = ${fr(R2, ptex([R1 * R2 * Cv, R1 + R2]))}.$$<p>\\(G(0) = \\frac{R_2}{R_1+R_2} = ${tex(g0)}\\) (the capacitor is an open circuit at DC). The pole is \\(-\\frac{R_1+R_2}{R_1R_2C} = ${tex(pole)}\\).</p>`,
        verify: () => nearR(R1 * R2 * Cv * pole + R1 + R2, 0) && nearR(R2 / (R1 + R2), g0) };
    }
    return mc("<p>Which list gives the impedances of a resistor, an inductor and a capacitor?</p>", "\\(R,\\quad Ls,\\quad \\dfrac{1}{Cs}\\)",
      ["\\(R,\\quad \\dfrac1{Ls},\\quad Cs\\)", "\\(\\dfrac1R,\\quad Ls,\\quad Cs\\)", "\\(R,\\quad L,\\quad C\\)"],
      "<p>\\(v = Ri\\), \\(v = L\\,di/dt\\) and \\(i = C\\,dv/dt\\). In the \\(s\\)-domain with zero initial conditions these give \\(V = RI\\), \\(V = LsI\\) and \\(V = I/(Cs)\\).</p>");
  });
  reg("tf-msd", "Mass–spring–damper", "transfer-functions", () => {
    const m = R.pick([1, 1, 2]), k = R.pick([2, 4, 5, 8, 10, 13]) * m, c = R.pick([1, 2, 3, 4, 6]) * m, u0 = R.nz(1, 10);
    const den = [m, c, k], rs = CX.roots(den), lam = rs.reduce((a, b) => (b.im > a.im ? b : a));
    const wn = Math.sqrt(k / m), zeta = c / (2 * Math.sqrt(m * k));
    const v = R.int(0, 1);
    if (v === 0) return { q: `<p>A mass \\(m = ${m}\\) kg on a spring \\(k = ${k}\\) N/m with damper \\(c = ${c}\\) N·s/m obeys \\(m\\ddot y + c\\dot y + ky = u\\). A constant force \\(u = ${u0}\\) N is applied from rest. Find \\(y(\\infty)\\), the natural frequency \\(\\omega_n = \\sqrt{k/m}\\), and the damping ratio \\(\\zeta = c/(2\\sqrt{mk})\\).</p>`,
      fields: [fld("y(∞) (m)", u0 / k), fld("ωn (rad/s)", wn), fld("ζ", zeta)],
      sol: `<p>\\(G(s) = \\frac{1}{ms^2 + cs + k} = ${fr(1, ptex(den))}\\). It is stable (all coefficients positive), so \\(y(\\infty) = G(0)u_0 = u_0/k = ${tex(u0 / k)}\\) m. \\(\\omega_n = \\sqrt{${k}/${m}} = ${num(wn)}\\), \\(\\zeta = ${c}/(2\\sqrt{${m * k}}) = ${num(zeta)}\\) (${zeta < 1 ? "underdamped: it oscillates" : zeta === 1 ? "critically damped" : "overdamped: no oscillation"}).</p>`,
      verify: () => nearR(lam.re * lam.re + lam.im * lam.im, zeta < 1 ? wn * wn : lam.re * lam.re) };
    return { q: `<p>For \\(${m === 1 ? "" : m}\\ddot y + ${c}\\dot y + ${k}y = u\\), find the poles of \\(G(s)\\). Enter the one with the larger imaginary part (or the larger real part, if both are real).</p>`,
      fields: [fld("Re λ", lam.re), fld("Im λ", Math.max(0, lam.im))],
      sol: `<p>\\(G(s) = ${fr(1, ptex(den))}\\). The quadratic formula gives \\(\\lambda = \\frac{-${c} \\pm\\sqrt{${c * c} - ${4 * m * k}}}{${2 * m}}\\), so \\(\\lambda = ${rs.map(r => ctex(r)).join(",\\ ")}\\). ${Math.abs(lam.im) > 1e-9 ? `The response oscillates at \\(|\\Im\\lambda| = ${num(lam.im)}\\) rad/s and decays like \\(e^{${num(lam.re)}t}\\).` : "Both poles are real, so there is no oscillation."}</p>`,
      verify: () => abs(pv(den, lam)) < 1e-8 };
  });
  reg("tf-response", "Impulse and step responses", "transfer-functions", () => {
    if (Math.random() < 0.45) { // impulse of underdamped 2nd order
      const a = R.int(-3, -1), w = R.int(1, 4), K = R.nz(1, 10);
      return { q: `<p>Find the impulse response of \\(G(s) = ${fr(K, quad(a, w))}\\) in the form \\(g(t) = Me^{-\\sigma t}\\sin(\\omega t)\\).</p>`,
        fields: [fld("M", K / w), fld("σ", -a), fld("ω", w)],
        sol: `<p>Complete the square: \\(${ptex([1, -2 * a, a * a + w * w])} = ${sp(a)}^2 + ${w * w}\\). Then \\(G(s) = ${fr(tex(K / w) + `\\cdot ${w}`, `${sp(a)}^2 + ${w}^2`)}\\), and \\(\\mathcal L\\{e^{at}\\sin\\omega t\\} = \\frac{\\omega}{(s-a)^2+\\omega^2}\\) gives \\(g(t) = ${tex(K / w)}${ex(a)}\\sin ${w}t\\).</p>`,
        verify: () => nearR(CX.invLaplaceAt(CX.residues([K], [1, -2 * a, a * a + w * w]), 0.8), K / w * Math.exp(a * 0.8) * Math.sin(w * 0.8), 1e-8) };
    }
    const [p1, p2] = R.distinct(2, -5, -1).sort((x, y) => y - x), K = R.nz(1, 12), u0 = R.nz(1, 6);
    const den = convR([1, 0], polyR([p1, p2])), pf = CX.residues([K * u0], den);
    const A = term(pf, 0).re, B = term(pf, p1).re, Cc = term(pf, p2).re;
    return { q: `<p>\\(G(s) = ${fr(K, `${sp(p1)}${sp(p2)}`)}\\) is driven by the step \\(u(t) = ${u0}\\) from rest. Write the output as \\(y(t) = A + B${ex(p1)} + C${ex(p2)}\\).</p>`,
      fields: [fld("A", A), fld("B", B), fld("C", Cc)],
      sol: `<p>\\(Y(s) = G(s)\\frac{${u0}}{s} = ${fr(K * u0, `s${sp(p1)}${sp(p2)}`)}\\). Cover-up: \\(A = G(0)\\cdot${u0} = ${tex(A)}\\) (the final value), \\(B = \\left[${fr(K * u0, `s${sp(p2)}`)}\\right]_{s=${p1}} = ${tex(B)}\\), \\(C = \\left[${fr(K * u0, `s${sp(p1)}`)}\\right]_{s=${p2}} = ${tex(Cc)}\\). Check: \\(y(0) = A + B + C = 0\\). ✓</p>`,
      verify: () => nearR(A + B + Cc, 0, 1e-9) && nearR(A, K * u0 / (p1 * p2)) };
  });


  // ---------- exam-style: piecewise signals via step functions ----------
  reg("lp-piecewise", "Piecewise signals and step functions", "laplace", () => {
    const v = R.int(0, 3), s0 = R.pick([2, 3]);
    if (v === 3) { // t^n on [0,1), e^{a(t-1)}[cos(t-1)] on [1,2), 0 after (instructor practice set, Problem 3)
      const n = R.pick([1, 2]), a = R.pick([1, -1, 2]), wc = Math.random() < 0.5;
      if (s0 === a) return null; // F(s0) would sit on the pole s = a
      const seg2 = t => Math.exp(a * (t - 1)) * (wc ? Math.cos(t - 1) : 1);
      const val = CX.integrate(t => Math.exp(-s0 * t) * t ** n, 0, 1, 400).re + CX.integrate(t => Math.exp(-s0 * t) * seg2(t), 1, 2, 400).re;
      const ea = `e^{${a === 1 ? "" : a === -1 ? "-" : a}(t-1)}`;
      const poly = n === 1 ? "\\frac{1}{s^2} - e^{-s}\\left(\\frac1{s^2} + \\frac1s\\right)" : "\\frac{2}{s^3} - e^{-s}\\left(\\frac2{s^3} + \\frac2{s^2} + \\frac1s\\right)";
      const sa = a === 1 ? "s - 1" : a === -1 ? "s + 1" : `s - ${a}`;
      const second = wc ? `e^{-s}\\frac{${sa}}{(${sa})^2 + 1} - e^{${a === 1 ? "" : a}-2s}\\frac{(${sa})\\cos1 - \\sin1}{(${sa})^2 + 1}` : `\\frac{e^{-s} - e^{${a === 1 ? "" : a}-2s}}{${sa}}`;
      return { q: `<p>Find \\(F(s)\\) for \\(f(t) = ${n === 1 ? "t" : "t^2"}\\) on \\(0 \\le t &lt; 1\\), \\(f(t) = ${ea}${wc ? "\\cos(t-1)" : ""}\\) on \\(1 \\le t &lt; 2\\), and \\(0\\) otherwise. Enter \\(F(${s0})\\).</p>`,
        fields: [fld(`F(${s0})`, val)],
        sol: `<p><b>First piece.</b> \\(${n === 1 ? "t" : "t^2"}[1(t) - 1(t-1)]\\). To delay it, rewrite around \\(t = 1\\): ${n === 1 ? "\\(t = (t-1) + 1\\)" : "\\(t^2 = (t-1)^2 + 2(t-1) + 1\\)"}, so \\(\\mathcal L\\{${n === 1 ? "t" : "t^2"}1(t-1)\\} = e^{-s}\\left(${n === 1 ? "\\frac1{s^2} + \\frac1s" : "\\frac2{s^3} + \\frac2{s^2} + \\frac1s"}\\right)\\).</p><p><b>Second piece.</b> \\(${ea}${wc ? "\\cos(t-1)" : ""}[1(t-1) - 1(t-2)]\\). Switching on at 1 is the delay rule directly: \\(e^{-s}\\cdot${wc ? `\\frac{${sa}}{(${sa})^2 + 1}` : `\\frac{1}{${sa}}`}\\). Switching off at 2 needs everything written in \\(t - 2\\): \\(${ea} = e^{${a}}e^{${a === 1 ? "" : a}(t-2)}\\)${wc ? " and \\(\\cos(t-1) = \\cos(t-2)\\cos1 - \\sin(t-2)\\sin1\\)" : ""}.</p>$$F(s) = ${poly} + ${second}$$<p>Numerically, \\(F(${s0}) \\approx ${num(val)}\\).</p>`,
        verify: () => { const S = s0, sa2 = S - a; const polyV = n === 1 ? 1 / S ** 2 - Math.exp(-S) * (1 / S ** 2 + 1 / S) : 2 / S ** 3 - Math.exp(-S) * (2 / S ** 3 + 2 / S ** 2 + 1 / S); const secV = wc ? Math.exp(-S) * sa2 / (sa2 ** 2 + 1) - Math.exp(a - 2 * S) * (sa2 * Math.cos(1) - Math.sin(1)) / (sa2 ** 2 + 1) : (Math.exp(-S) - Math.exp(a - 2 * S)) / sa2; return nearR(polyV + secV, val, 1e-7); } };
    }
    const E = (t0) => (t0 === 0 ? "" : `e^{-${t0 === 1 ? "" : t0}s}`);
    if (v === 0) { // staircase
      const t1 = R.int(1, 2), t2 = t1 + R.int(1, 2), h1 = R.nz(-3, 4), h2 = R.nz(-3, 4);
      if (h1 === h2) return null;
      const val = (h1 + (h2 - h1) * Math.exp(-t1 * s0) - h2 * Math.exp(-t2 * s0)) / s0;
      return { q: `<p>Find \\(G(s)\\) for \\(g(t) = ${h1}\\) on \\(0 \\le t &lt; ${t1}\\), \\(g(t) = ${h2}\\) on \\(${t1} \\le t &lt; ${t2}\\), and \\(g(t) = 0\\) otherwise. Enter \\(G(${s0})\\).</p>`,
        fields: [fld(`G(${s0})`, val)],
        sol: `<p>Write \\(g\\) with unit steps: each jump of size \\(J\\) at time \\(t_0\\) is \\(J\\,1(t - t_0)\\). Here \\(g = ${h1}\\cdot1(t) ${h2 - h1 < 0 ? "-" : "+"} ${Math.abs(h2 - h1)}\\cdot1(t - ${t1}) ${-h2 < 0 ? "-" : "+"} ${Math.abs(h2)}\\cdot1(t - ${t2})\\). Each delayed step transforms to \\(e^{-st_0}/s\\):</p>$$G(s) = \\frac{${h1} ${h2 - h1 < 0 ? "-" : "+"} ${Math.abs(h2 - h1)}${E(t1)} ${-h2 < 0 ? "-" : "+"} ${Math.abs(h2)}${E(t2)}}{s},\\qquad G(${s0}) \\approx ${num(val)}.$$`,
        verify: () => nearR(CX.integrate(t => Math.exp(-s0 * t) * (t < t1 ? h1 : h2), 0, t1, 400).re + CX.integrate(t => Math.exp(-s0 * t) * h2, t1, t2, 400).re, val, 1e-8) };
    }
    if (v === 1) { // ramp segment, like F25 Exam 2 problem 2.1
      const t1 = R.int(0, 2), t2 = t1 + R.int(1, 3), c = R.nz(-3, 3), L = t2 - t1;
      const val = c * (Math.exp(-t1 * s0) / s0 ** 2 - Math.exp(-t2 * s0) / s0 ** 2 - L * Math.exp(-t2 * s0) / s0);
      const seg = t1 === 0 ? "t" : `t - ${t1}`;
      return { q: `<p>Find \\(F(s)\\) for \\(f(t) = ${c === 1 ? "" : c === -1 ? "-" : c}(${seg})\\) on \\(${t1} \\le t &lt; ${t2}\\) and \\(f(t) = 0\\) otherwise. Enter \\(F(${s0})\\).</p>`,
        fields: [fld(`F(${s0})`, val)],
        sol: `<p>Switch the ramp on at \\(${t1}\\) and off at \\(${t2}\\). To switch it off, write the ramp in terms of \\(t - ${t2}\\): \\(${seg} = (t - ${t2}) + ${L}\\). So</p>$$f = ${c}\\big[(${seg})1(t - ${t1}) - (t - ${t2})1(t - ${t2}) - ${L}\\cdot1(t - ${t2})\\big],$$<p>and with \\(\\mathcal L\\{t\\} = 1/s^2\\) and the delay rule,</p>$$F(s) = ${c}\\left[\\frac{${E(t1) || "1"} - ${E(t2)}}{s^2} - \\frac{${L}${E(t2)}}{s}\\right],\\qquad F(${s0}) \\approx ${num(val)}.$$<p>The common mistake is to use \\(e^{-${t2}s}/s^2\\) alone: that removes the slope but leaves a step of height \\(${c * L}\\).</p>`,
        verify: () => nearR(CX.integrate(t => Math.exp(-s0 * t) * c * (t - t1), t1, t2, 400).re, val, 1e-8) };
    }
    const T = R.int(1, 3), a = R.int(1, 3), val = (1 - Math.exp(-T * s0)) / (s0 + a) * 1;
    return { q: `<p>Find \\(G(s)\\) for the switched exponential \\(g(t) = e^{-${a}t}\\) on \\(0 \\le t &lt; ${T}\\), and \\(g = 0\\) afterwards. Enter \\(G(${s0})\\).</p>`,
      fields: [fld(`G(${s0})`, (1 - Math.exp(-(s0 + a) * T)) / (s0 + a))],
      sol: `<p>\\(g = e^{-${a}t}1(t) - e^{-${a}t}1(t - ${T})\\). For the second term, write \\(e^{-${a}t} = e^{-${a * T}}e^{-${a}(t - ${T})}\\) so the delay rule applies: \\(\\mathcal L\\{e^{-${a}t}1(t - ${T})\\} = e^{-${a * T}}\\frac{e^{-${T}s}}{s + ${a}}\\). So</p>$$G(s) = \\frac{1 - e^{-${T}(s + ${a})}}{s + ${a}},\\qquad G(${s0}) \\approx ${num((1 - Math.exp(-(s0 + a) * T)) / (s0 + a))}.$$`,
      verify: () => nearR(CX.integrate(t => Math.exp(-(s0 + a) * t), 0, T, 400).re, (1 - Math.exp(-(s0 + a) * T)) / (s0 + a), 1e-9) };
  });

  // ---------- exam-style: trig products, convolution integrals, sifting ----------
  reg("lp-trigconv", "Trig products, convolution integrals, sifting", "laplace", () => {
    const v = R.int(0, 2), s0 = R.pick([1, 2]);
    if (v === 0) {
      const [a, b] = R.distinct(2, 1, 5).sort((x, y) => y - x), kind = R.pick(["sc", "cc", "ss"]);
      const w1 = a + b, w2 = a - b;
      const F = { sc: x => 0.5 * (w1 / (x * x + w1 * w1) + w2 / (x * x + w2 * w2)), cc: x => 0.5 * (x / (x * x + w1 * w1) + x / (x * x + w2 * w2)), ss: x => 0.5 * (x / (x * x + w2 * w2) - x / (x * x + w1 * w1)) }[kind];
      const f = { sc: t => Math.sin(a * t) * Math.cos(b * t), cc: t => Math.cos(a * t) * Math.cos(b * t), ss: t => Math.sin(a * t) * Math.sin(b * t) }[kind];
      const gt = { sc: `\\sin ${a}t\\cos ${b === 1 ? "" : b}t`, cc: `\\cos ${a}t\\cos ${b === 1 ? "" : b}t`, ss: `\\sin ${a}t\\sin ${b === 1 ? "" : b}t` }[kind];
      const id = { sc: `\\tfrac12[\\sin ${w1}t + \\sin ${w2}t]`, cc: `\\tfrac12[\\cos ${w2}t + \\cos ${w1}t]`, ss: `\\tfrac12[\\cos ${w2}t - \\cos ${w1}t]` }[kind];
      const Gt = { sc: `\\frac12\\left[\\frac{${w1}}{s^2 + ${w1 * w1}} + \\frac{${w2}}{s^2 + ${w2 * w2}}\\right]`, cc: `\\frac12\\left[\\frac{s}{s^2 + ${w2 * w2}} + \\frac{s}{s^2 + ${w1 * w1}}\\right]`, ss: `\\frac12\\left[\\frac{s}{s^2 + ${w2 * w2}} - \\frac{s}{s^2 + ${w1 * w1}}\\right]` }[kind];
      return { q: `<p>Find \\(G(s)\\) for \\(g(t) = ${gt}\\), \\(t \\ge 0\\). (The table has no product rule.) Enter \\(G(${s0})\\).</p>`, fields: [fld(`G(${s0})`, F(s0))],
        sol: `<p>Turn the product into a sum first: \\(${gt} = ${id}\\). (From \\(\\sin A\\cos B = \\tfrac12[\\sin(A+B) + \\sin(A-B)]\\), \\(\\cos A\\cos B = \\tfrac12[\\cos(A-B) + \\cos(A+B)]\\), \\(\\sin A\\sin B = \\tfrac12[\\cos(A-B) - \\cos(A+B)]\\).) Then</p>$$G(s) = ${Gt},\\qquad G(${s0}) \\approx ${num(F(s0))}.$$`,
        verify: () => nearR(CX.integrate(t => Math.exp(-s0 * t) * f(t), 0, 60, 8000).re, F(s0), 1e-6) };
    }
    if (v === 1) { // like F25 2.2
      const a = R.int(1, 4), b = R.int(1, 3), cosIn = Math.random() < 0.4;
      const Y = x => (cosIn ? x : b) / ((x + a) * (x * x + b * b));
      return { q: `<p>Find \\(Y(s)\\) for \\(y(t) = \\displaystyle\\int_0^t e^{-${a === 1 ? "" : a}(t-\\tau)}\\,${cosIn ? "\\cos" : "\\sin"}(${b === 1 ? "" : b}\\tau)\\,d\\tau\\). Enter \\(Y(${s0})\\).</p>`, fields: [fld(`Y(${s0})`, Y(s0))],
        sol: `<p>Recognize the convolution \\((g\\otimes u)(t) = \\int_0^tg(t-\\tau)u(\\tau)d\\tau\\) with \\(g = e^{-${a}t}\\) and \\(u = ${cosIn ? "\\cos" : "\\sin"} ${b === 1 ? "" : b}t\\). Its transform is the product, so no integral needs to be done:</p>$$Y(s) = \\frac{1}{s + ${a}}\\cdot\\frac{${cosIn ? "s" : b}}{s^2 + ${b * b}} = \\frac{${cosIn ? "s" : b}}{(s + ${a})(s^2 + ${b * b})},\\qquad Y(${s0}) \\approx ${num(Y(s0))}.$$`,
        verify: () => nearR(CX.integrate(t => Math.exp(-s0 * t) * CX.integrate(x => Math.exp(-a * (t - x)) * (cosIn ? Math.cos(b * x) : Math.sin(b * x)), 0, t, 40).re, 0, 40, 1500).re, Y(s0), 1e-5) };
    }
    const b = R.int(1, 4), a = R.int(0, 2), t1 = R.pick([0.5, 1, 2]), fun = R.pick(["sin", "cos"]);
    const val = Math.exp(-a * t1) * (fun === "sin" ? Math.sin(b * t1) : Math.cos(b * t1));
    return { q: `<p>Evaluate \\(y(t) = \\displaystyle\\int_0^t\\delta(t - \\tau)\\,${a ? `e^{-${a === 1 ? "" : a}\\tau}` : ""}\\${fun}(${b === 1 ? "" : b}\\tau)\\,d\\tau\\) for \\(t &gt; 0\\), and enter \\(y(${t1})\\).</p>`, fields: [fld(`y(${t1})`, val)],
      sol: `<p>The delta \\(\\delta(t - \\tau)\\) fires at \\(\\tau = t\\), which lies inside \\([0, t]\\). By sifting, \\(y(t) = ${a ? `e^{-${a === 1 ? "" : a}t}` : ""}\\${fun}(${b === 1 ? "" : b}t)\\), and \\(y(${t1}) \\approx ${num(val)}\\). (Equivalently \\(y = \\delta\\otimes f = f\\).)</p>` };
  });

  // ---------- exam-style inverses: delays and sums of quadratics ----------
  reg("pf-delay", "Inverses with delays and quadratic factors", "inverse-laplace", () => {
    if (Math.random() < 0.3) { // e^{-t0 s}(αs + β)/(s((s+a)^2 + w^2))
      const t0 = R.int(1, 2), a = R.int(1, 2), w = R.int(1, 3), al = R.nz(-4, 3), d0 = a * a + w * w, be = d0 * R.nz(-2, 2);
      const nm = [al, be], den = [1, 2 * a, d0, 0], pf = CX.residues(nm, den);
      const A = be / d0, gam = term(pf, C(-a, w)), B = 2 * gam.re, Cc = -2 * gam.im, sh = t0 === 1 ? "t-1" : `t-${t0}`;
      return { q: `<p>Find \\(g(t)\\) for \\(G(s) = \\dfrac{(${ptex(nm)})e^{-${t0 === 1 ? "" : t0}s}}{s[(s + ${a})^2 + ${w * w}]}\\). Write \\(g(t) = \\big[A + e^{-${a === 1 ? "" : a}(${sh})}\\big(B\\cos ${w === 1 ? "" : w}(${sh}) + C\\sin ${w === 1 ? "" : w}(${sh})\\big)\\big]1(${sh})\\).</p>`,
        fields: [fld("A", A), fld("B", B), fld("C", Cc)],
        sol: `<p>Set the delay aside: \\(H = \\frac{${ptex(nm)}}{s[(s+${a})^2 + ${w * w}]}\\). Cover-up at \\(s = 0\\): \\(A = \\frac{${be}}{${d0}} = ${tex(A)}\\). Subtract it and simplify (the \\(s\\) cancels): \\(H - \\frac{${tex(A)}}{s} = \\frac{${lin([[-A, "s"], [al - 2 * a * A, ""]])}}{(s + ${a})^2 + ${w * w}}\\). Write the numerator as \\(B(s + ${a}) + C\\cdot${w}\\): \\(B = ${tex(B)}\\), \\(C = ${tex(Cc)}\\), which match the table's damped cosine and sine rows. Finally the factor \\(e^{-${t0}s}\\) replaces \\(t\\) by \\(${sh}\\) everywhere and multiplies by \\(1(${sh})\\).</p>`,
        verify: () => [0.4, 1.3].every(t => nearR(A + Math.exp(-a * t) * (B * Math.cos(w * t) + Cc * Math.sin(w * t)), CX.invLaplaceAt(pf, t), 1e-8)) && nearR(-A, B) && nearR((al - a * A) / w, Cc) };
    }
    if (Math.random() < 0.55) { // like F25 3.1
      const t0 = R.int(1, 3), [p, q] = R.distinct(2, 1, 4).sort((x, y) => x - y), nm = [R.int(0, 3), R.nz(1, 8)];
      if (!nm[0]) nm.shift();
      const den = convR([1, 0], polyR([-p, -q])), pf = CX.residues(nm, den);
      if (pf.terms.some(T => abs(T.c) < 1e-9)) return null;
      const A = term(pf, 0).re, B = term(pf, -p).re, Cc = term(pf, -q).re;
      const sh = `(t - ${t0})`;
      return { q: `<p>Find \\(f(t)\\) for \\(F(s) = \\dfrac{e^{-${t0 === 1 ? "" : t0}s}(${ptex(nm)})}{s(s + ${p})(s + ${q})}\\). Write \\(f(t) = \\big[A + Be^{-${p === 1 ? "" : p}${sh}} + Ce^{-${q}${sh}}\\big]1(t - ${t0})\\).</p>`,
        fields: [fld("A", A), fld("B", B), fld("C", Cc)],
        sol: `<p>Set the delay aside: \\(F = e^{-${t0}s}H(s)\\) with \\(H = \\frac{${ptex(nm)}}{s(s+${p})(s+${q})}\\). Cover-up gives \\(A = [sH]_{0} = ${tex(A)}\\), \\(B = [(s+${p})H]_{-${p}} = ${tex(B)}\\), \\(C = [(s+${q})H]_{-${q}} = ${tex(Cc)}\\), so \\(h(t) = ${lin([[A, ""], [B, `e^{-${p === 1 ? "" : p}t}`], [Cc, `e^{-${q}t}`]])}\\). The factor \\(e^{-${t0}s}\\) delays it: \\(f(t) = h(t - ${t0})1(t - ${t0})\\). Replace every \\(t\\) by \\(t - ${t0}\\), including inside the exponentials, and multiply by the step.</p>`,
        verify: () => [0.4, 1.7].every(t => nearR(A + B * Math.exp(-p * t) + Cc * Math.exp(-q * t), CX.invLaplaceAt(pf, t), 1e-8)) };
    }
    // like F25 3.2: sum of quadratic terms, completing the square
    const a = R.int(-2, 2), w1 = R.int(1, 3), w2 = R.int(1, 4), K1 = R.nz(1, 4) * w1, K2 = R.nz(1, 3) * w2;
    const M1 = K1 / w1, M2 = K2 / w2;
    return { q: `<p>Find \\(f(t)\\) for \\(F(s) = \\dfrac{${K1}}{${ptex([1, -2 * a, a * a + w1 * w1])}} + \\dfrac{${K2}}{s^2 + ${w2 * w2}}\\). Write \\(f(t) = M_1${ex(a)}\\sin(${w1 === 1 ? "" : w1}t) + M_2\\sin(${w2 === 1 ? "" : w2}t)\\).</p>`,
      fields: [fld("M₁", M1), fld("M₂", M2)],
      sol: `<p>Complete the square: \\(${ptex([1, -2 * a, a * a + w1 * w1])} = ${a === 0 ? "s^2" : `${sp(a)}^2`} + ${w1 * w1}\\). Match the table entry \\(\\frac{\\omega}{(s-a)^2 + \\omega^2} \\to e^{at}\\sin\\omega t\\), adjusting the numerator to \\(\\omega\\): \\(\\frac{${K1}}{${a === 0 ? "s^2" : `${sp(a)}^2`} + ${w1 * w1}} = ${tex(M1)}\\cdot\\frac{${w1}}{${a === 0 ? "s^2" : `${sp(a)}^2`} + ${w1}^2}\\). Likewise \\(\\frac{${K2}}{s^2 + ${w2 * w2}} = ${tex(M2)}\\cdot\\frac{${w2}}{s^2 + ${w2}^2}\\). So \\(f(t) = ${lin([[M1, `${ex(a)}\\sin ${w1 === 1 ? "" : w1}t`], [M2, `\\sin ${w2 === 1 ? "" : w2}t`]])}\\).${a > 0 ? " (The first term grows, because the pole has a positive real part.)" : ""}</p>`,
      verify: () => { const d1 = [1, -2 * a, a * a + w1 * w1], d2 = [1, 0, w2 * w2]; const n = convR([K1], d2).map((x, i, arr) => x), num2 = CX.conv([K1], d2).map(c => c.re); const numTot = num2.map((x, i) => x + (CX.conv([K2], d1).map(c => c.re)[i] || 0)); const pf = CX.residues(numTot, convR(d1, d2)); return [0.3, 1.1].every(t => nearR(M1 * Math.exp(a * t) * Math.sin(w1 * t) + M2 * Math.sin(w2 * t), CX.invLaplaceAt(pf, t), 1e-7)); } };
  });

  // ---------- exam-style: final value, or why it does not exist ----------
  reg("tf-fvt", "Final value: compute it or explain why not", "transfer-functions", () => {
    const U0 = R.nz(1, 6), v = R.int(0, 5);
    if (v >= 4) {
      const p = R.int(2, 9), c = R.int(1, 9);
      if (v === 4) { // G = (s + p)/(c s^2 + c p s) = 1/(c s): looks harmless, hides an integrator
        const right = "Cannot: after cancelling \\((s + " + p + ")\\), \\(G = \\frac{1}{" + c + "s}\\) has a pole at 0, so \\(y\\) ramps to \\(\\infty\\).";
        return mc(`<p>\\(G(s) = \\dfrac{s + ${p}}{${c}s^2 + ${c * p}s}\\), \\(u(t) = ${U0}\\cdot1(t)\\). Find \\(\\lim y(t)\\) if possible, or state why you cannot.</p>`, right,
          [`\\(\\lim y = ${tex(U0 / (c * p))}\\)`, `\\(\\lim y = ${tex(U0 / c)}\\)`, "\\(\\lim y = 0\\)"],
          `<p>Factor: \\(${c}s^2 + ${c * p}s = ${c}s(s + ${p})\\), so \\(G = \\frac{1}{${c}s}\\), an integrator. \\(Y = \\frac{${U0}}{${c}s^2}\\), so \\(y = ${tex(U0 / c)}t \\to \\infty\\). (HW8 1a.)</p>`);
      }
      const q = R.pick([2, 3, 4].filter(x => x !== p)), z = R.int(1, 8), r = R.int(1, 4); // G = s(s+z)/((s+p)(s+q)), u = r t
      const val = r * z / (p * q);
      return mc(`<p>\\(G(s) = \\dfrac{s(s + ${z})}{(s + ${p})(s + ${q})}\\) is driven by the ramp \\(u(t) = ${r === 1 ? "" : r}t\\). Find \\(\\lim y(t)\\) if possible, or state why you cannot.</p>`, `\\(\\lim y = ${tex(val)}\\)`,
        ["Cannot: the ramp input has a double pole at 0, so \\(y\\to\\infty\\).", `\\(\\lim y = ${tex(z / (p * q))}\\)`, "\\(\\lim y = 0\\)"].filter(x => x !== `\\(\\lim y = ${tex(val)}\\)`),
        `<p>\\(U = \\frac{${r}}{s^2}\\), so \\(Y = \\frac{${r}(s + ${z})}{s(s+${p})(s+${q})}\\): the zero of \\(G\\) at 0 cancels one pole of the ramp. Now \\(sY = \\frac{${r}(s+${z})}{(s+${p})(s+${q})}\\) has only stable poles, so \\(\\lim y = \\lim_{s\\to0}sY = \\frac{${r}\\cdot${z}}{${p}\\cdot${q}} = ${tex(val)}\\). (HW8 1d.)</p>`);
    }
    const OK = val => `\\(\\lim y = ${tex(val)}\\)`;
    const P0 = "Cannot: \\(G\\) has a pole at \\(s = 0\\), so \\(y\\) grows without bound (a ramp).";
    const RHP = "Cannot: \\(G\\) has a pole in the right half-plane, so \\(y \\to \\infty\\).";
    const IMG = "Cannot: \\(G\\) has poles on the imaginary axis, so \\(y\\) oscillates forever.";
    let Gt, right, g0, why;
    if (v === 0) { const [p, q] = R.distinct(2, 1, 6), b = R.int(0, 6), c = R.int(1, 9); g0 = c / (p * q);
      Gt = fr(ptex([1, b, c]), `(s + ${p})(s + ${q})`); right = OK(g0 * U0);
      why = `All poles (\\(-${p}, -${q}\\)) are in the left half-plane, so \\(G\\) is stable and \\(y(\\infty) = G(0)\\cdot${U0} = \\frac{${c}}{${p * q}}\\cdot${U0} = ${tex(g0 * U0)}\\). Zeros do not matter for stability.`; }
    else if (v === 1) { const p = R.int(1, 9), n1 = R.int(1, 4), n0 = R.nz(1, 6);
      Gt = fr(ptex([n1, n0]), `s(s + ${p})`); right = P0; g0 = n0 / p;
      why = `The pole at \\(s = 0\\) combines with the step's \\(1/s\\) to give \\(1/s^2\\) in \\(Y\\), which is a ramp: \\(y \\approx ${tex(U0 * n0 / p)}\\,t\\) for large \\(t\\). The final value theorem needs every pole of \\(G\\) in the open left half-plane.`; }
    else if (v === 2) { const p = R.int(1, 5), q = R.int(1, 5);
      Gt = fr(1, `(s + ${p})(s - ${q})`); right = RHP; g0 = -1 / (p * q);
      why = `The pole \\(s = ${q}\\) contributes a term \\(Ce^{${q}t}\\) that grows without bound. Plugging in \\(G(0)\\cdot${U0} = ${tex(-U0 / (p * q))}\\) gives a meaningless number.`; }
    else { const w = R.int(1, 4), K = R.nz(1, 6);
      Gt = fr(K, `s^2 + ${w * w}`); right = IMG; g0 = K / (w * w);
      why = `The poles \\(\\pm ${w}i\\) give \\(\\cos${w}t\\) terms that never decay: \\(y = ${tex(K * U0 / (w * w))}(1 - \\cos ${w}t)\\) oscillates, so it has no limit.`; }
    const wrong = [P0, RHP, IMG, OK(g0 * U0), OK(U0)].filter(x => x !== right);
    return mc(`<p>\\(G(s) = \\dfrac{Y(s)}{U(s)} = ${Gt}\\). Find \\(\\lim_{t\\to\\infty}y(t)\\) for \\(u(t) = ${U0}\\cdot1(t)\\), if possible, or state why you cannot.</p>`, right,
      Array.from(new Set(wrong)).slice(0, 3), `<p>${why}</p>`);
  });

  // ---------- exam-style: coupled equations and a design limit (the rocket problem) ----------
  reg("tf-coupled", "Coupled equations, design and overshoot", "transfer-functions", () => {
    const [r1, r2] = R.pick([[1, 2], [1, 3], [2, 3], [1, 4], [2, 5]]), P = r1 + r2, Q = r1 * r2, L = R.pick([0.5, 1, 2]);
    // h(t) = L^{-1}{(P s + Q) / (s (s + r1)(s + r2))} = 1 + A e^{-r1 t} + B e^{-r2 t}
    const A = (Q - P * r1) / (-r1 * (r2 - r1)), B = (Q - P * r2) / (-r2 * (r1 - r2));
    const tm = Math.log((B * r2) / (-A * r1)) / (r2 - r1), hmax = 1 + A * Math.exp(-r1 * tm) + B * Math.exp(-r2 * tm);
    return { q: `<p>A hovering thrust-vectoring rocket has lateral offset \\(x\\) and tilt \\(\\theta\\), with small-angle dynamics \\(\\ddot x = g\\theta + d(t)\\) and the controller \\(g\\theta = -(${P}\\dot x + ${Q}x)\\). The wind is \\(d(t) = d_0\\,1(t)\\) with \\(d_0 = cV^2\\), \\(c = 1\\ \\frac{\\text{m/s}^2}{(\\text{m/s})^2}\\). Everything starts at rest; keep \\(g\\) symbolic.</p><p>(a) Find \\(G_x = X/D\\) and enter \\(G_x(0)\\). (b) Find the wind speed \\(V\\) giving \\(x(\\infty) = ${L}\\) m. (c) \\(\\theta(t) = -\\frac{d_0}{g}h(t)\\); find \\(\\max_t h(t)\\). (d) The largest \\(V\\) with \\(|\\theta| &lt; 1\\) rad for all \\(t\\) is \\(V = k\\sqrt g\\); enter \\(k\\).</p>`,
      fields: [fld("Gx(0)", 1 / Q), fld("V (m/s)", Math.sqrt(Q * L)), fld("max h", hmax), fld("k", 1 / Math.sqrt(hmax))],
      sol: `<p>(a) Substitute the controller: \\(\\ddot x + ${P}\\dot x + ${Q}x = d\\), so \\(G_x = \\frac{1}{s^2 + ${P}s + ${Q}} = \\frac{1}{(s + ${r1})(s + ${r2})}\\) and \\(G_x(0) = \\frac1{${Q}}\\).</p><p>(b) \\(G_x\\) is stable, so by the final value theorem \\(x(\\infty) = G_x(0)d_0 = d_0/${Q} = ${L}\\). That gives \\(d_0 = ${Q * L}\\), so \\(V = \\sqrt{${Q * L}} \\approx ${num(Math.sqrt(Q * L))}\\) m/s.</p><p>(c) \\(\\Theta = -\\frac{${P}s + ${Q}}{g}X\\), so \\(G_\\theta = -\\frac{${P}s + ${Q}}{g(s + ${r1})(s + ${r2})}\\) and \\(\\Theta = -\\frac{d_0}{g}\\cdot\\frac{${P}s + ${Q}}{s(s + ${r1})(s + ${r2})}\\). Partial fractions: \\(h(t) = 1 ${A < 0 ? "-" : "+"} ${tex(Math.abs(A))}e^{-${r1 === 1 ? "" : r1}t} ${B < 0 ? "-" : "+"} ${tex(Math.abs(B))}e^{-${r2}t}\\). Setting \\(h'(t) = 0\\) gives \\(e^{${r2 - r1 === 1 ? "" : r2 - r1}t} = ${tex((B * r2) / (-A * r1))}\\), so \\(t = ${num(tm)}\\) and \\(h_{\\max} = ${num(hmax)}\\). <b>The tilt overshoots its final value 1</b>, so the final value theorem alone is not enough.</p><p>(d) \\(|\\theta|_{\\max} = \\frac{d_0}{g}h_{\\max} &lt; 1 \\Rightarrow V^2 &lt; \\frac{g}{h_{\\max}}\\), so \\(V &lt; ${num(1 / Math.sqrt(hmax))}\\sqrt g\\) m/s.</p>`,
      verify: () => { const pf = CX.residues([P, Q], convR([1, 0], polyR([-r1, -r2]))); let m = 0; for (let t = 0; t < 15; t += 0.001) m = Math.max(m, CX.invLaplaceAt(pf, t)); return nearR(m, hmax, 1e-5); } };
  });

  // ---------- the multi-part "everything" problem ----------
  reg("tf-everything", "ODE → G, step response and limit", "transfer-functions", () => {
    const [p, q] = R.distinct(2, 1, 6).sort((x, y) => x - y), b1 = R.int(0, 2), b0 = R.nz(1, 9), U = R.int(1, 6);
    if (b1 && b0 / b1 === p) return null;
    if (b1 && b0 / b1 === q) return null;
    const a1 = p + q, a0 = p * q, nm = b1 ? [b1, b0] : [b0], pf = CX.residues(nm.map(x => x * U), polyR([0, -p, -q]));
    const A = term(pf, 0).re, B = term(pf, -p).re, Cc = term(pf, -q).re;
    return { q: `<p>A system obeys \\(\\ddot y + ${a1}\\dot y + ${a0}y = ${lin([[b1, "\\dot u"], [b0, "u"]])}\\). (1) Find \\(G(s)\\). (2) Find \\(y(t) = A + B${ex(-p)} + C${ex(-q)}\\) for \\(u = ${U}\\cdot1_+(t)\\) from rest. (3) Find \\(\\lim y\\) and verify it with the final value theorem.</p>`,
      fields: [fld("A", A), fld("B", B), fld("C", Cc), fld("lim y(t)", A)],
      sol: `<p>(1) Zero initial conditions: \\(G(s) = \\frac{${ptex(nm)}}{s^2 + ${a1}s + ${a0}} = \\frac{${ptex(nm)}}{(s + ${p})(s + ${q})}\\).</p><p>(2) \\(Y = G\\cdot\\frac{${U}}{s} = \\frac{${ptex(nm.map(x => x * U))}}{s(s+${p})(s+${q})}\\). Cover-up: \\(A = ${tex(A)}\\), \\(B = ${tex(B)}\\), \\(C = ${tex(Cc)}\\).${b1 ? ` Note \\(y(0^+) = 0\\) but \\(\\dot y(0^+) = ${b1 * U}\\): the \\(\\dot u\\) term gives a \\(\\delta\\) kick.` : ""}</p><p>(3) The exponentials die out, so \\(y \\to ${tex(A)}\\). The final value theorem applies because the poles \\(-${p}, -${q}\\) are in the left half-plane: \\(G(0)\\cdot${U} = \\frac{${b0}}{${a0}}\\cdot${U} = ${tex(A)}\\). ✓</p><p style=\"color:var(--muted)\"><i>For the final (not on Exam 2):</i> a state-space realization is \\(A = ${mat([[0, 1], [-a0, -a1]])}\\), \\(B = ${mat([[0], [1]])}\\), \\(C = [\\,${b0}\\ \\ ${b1}\\,]\\), \\(D = 0\\).</p>`,
      verify: () => nearR(A, b0 * U / a0) && nearR(A + B + Cc, 0) };
  });

  // ---------- identify m, c, k from a measured step response ----------
  reg("tf-msd-id", "Find m, c, k from a step response", "transfer-functions", () => {
    const [p, q] = R.distinct(2, 1, 5).sort((x, y) => x - y), Yf = R.pick([1, 2, 0.5]), U = R.pick([2, 4, 6, 10]);
    const k = U / Yf, m = k / (p * q), c = m * (p + q);
    const B = Yf * q / (p - q), Cc = -Yf * p / (p - q);
    return { q: `<p>A mass–spring–damper \\(m\\ddot y + c\\dot y + ky = u\\) starts at rest. The input \\(u = ${U}\\cdot1_+(t)\\) produces \\(y(t) = ${lin([[Yf, ""], [B, ex(-p)], [Cc, ex(-q)]])}\\). Find \\(m\\), \\(c\\), \\(k\\).</p>`,
      fields: [fld("m", m), fld("c", c), fld("k", k)],
      sol: `<p>Transform the response: \\(Y = \\frac{${tex(Yf)}}{s} ${B < 0 ? "-" : "+"} \\frac{${tex(Math.abs(B))}}{s + ${p}} ${Cc < 0 ? "-" : "+"} \\frac{${tex(Math.abs(Cc))}}{s + ${q}}\\). Over a common denominator the \\(s^2\\) and \\(s\\) terms cancel (that is what zero initial conditions force), leaving \\(Y = \\frac{${tex(Yf * p * q)}}{s(s + ${p})(s + ${q})}\\).</p><p>Then \\(G = \\frac{Y}{U} = \\frac{${tex(Yf * p * q)}}{s(s+${p})(s+${q})}\\cdot\\frac{s}{${U}} = \\frac{${tex(Yf * p * q / U)}}{s^2 + ${p + q}s + ${p * q}}\\). Match \\(\\frac{1}{ms^2 + cs + k}\\) by dividing top and bottom by \\(${tex(Yf * p * q / U)}\\): \\(m = ${tex(m)}\\), \\(c = ${tex(c)}\\), \\(k = ${tex(k)}\\). Check: \\(y(\\infty) = ${U}/k = ${tex(Yf)}\\). ✓</p>`,
      verify: () => { const pf = CX.residues([U], [m, c, k, 0]); return [0.3, 1.5].every(t => nearR(CX.invLaplaceAt(pf, t), Yf + B * Math.exp(-p * t) + Cc * Math.exp(-q * t), 1e-8)); } };
  });


  // ---------- HW8-style: output modes after pole-zero cancellation ----------
  reg("tf-polezero", "Output modes after pole–zero cancellation", "transfer-functions", () => {
    const p = R.int(1, 4), w = R.int(1, 3), q = R.pick([1, 2, 3].filter(x => x !== p)), a = R.int(1, 2), v = R.int(1, 3);
    // X has poles -p, ±wi and a zero at -q; H has poles -q, -a ± vi
    const DEC = `\\(e^{-${p === 1 ? "" : p}t}\\) decaying, \\(\\cos ${w === 1 ? "" : w}t, \\sin ${w === 1 ? "" : w}t\\) undamped, \\(e^{-${a === 1 ? "" : a}t}\\cos ${v === 1 ? "" : v}t, e^{-${a === 1 ? "" : a}t}\\sin ${v === 1 ? "" : v}t\\) decaying oscillation`;
    const W1 = DEC + `, plus \\(e^{-${q === 1 ? "" : q}t}\\) decaying`;
    const W2 = `\\(e^{-${p === 1 ? "" : p}t}\\), \\(e^{-${q === 1 ? "" : q}t}\\) decaying and \\(e^{-${a === 1 ? "" : a}t}\\cos ${v === 1 ? "" : v}t\\) decaying oscillation only (the input's oscillation dies out)`;
    const W3 = `\\(e^{-${p === 1 ? "" : p}t}\\) decaying and \\(\\cos ${w === 1 ? "" : w}t\\) growing`;
    return mc(`<p>An LTI system at rest has \\(H(s)\\) with poles \\(-${q}\\) and \\(-${a}\\pm ${v === 1 ? "" : v}i\\) (no zeros). The input has \\(X(s)\\) with poles \\(-${p}\\), \\(\\pm ${w === 1 ? "" : w}i\\) and a zero at \\(-${q}\\). Which modes appear in \\(y(t)\\)?</p>`, DEC, [W1, W2, W3],
      `<p>\\(Y = HX\\). The zero of \\(X\\) at \\(-${q}\\) cancels the pole of \\(H\\) at \\(-${q}\\), so <b>no \\(e^{-${q}t}\\) mode</b>. What remains: \\(-${p}\\) (decaying exponential), \\(\\pm ${w === 1 ? "" : w}i\\) (undamped oscillation, from the input; it never dies out), and \\(-${a}\\pm ${v === 1 ? "" : v}i\\) (decaying oscillation). This is HW8 Problem 2.</p>`);
  });

  // ---------- HW8-style: transfer function from a pole-zero plot and a DC condition ----------
  reg("tf-pzgain", "Transfer function from a pole–zero plot", "transfer-functions", () => {
    const a = R.int(1, 3), w = R.int(1, 3), z = R.nz(-3, 3), Yinf = R.nz(-6, 6), d0 = a * a + w * w;
    if (z === 0) return null;
    const K = Yinf * d0 / (-z); // G(0) = K(-z)/d0 = Yinf
    const Kc = K, num = [K, -K * z];
    // impulse response g = e^{-at}(B cos wt + C sin wt): K(s - z) = K(s + a) + K(-z - a)
    const B = K, Cc = K * (-z - a) / w;
    return { q: `<p>An LTI system has poles at \\(-${a}\\pm ${w === 1 ? "" : w}i\\) and a single zero at \\(${z}\\). A unit step input from rest gives \\(y(\\infty) = ${Yinf}\\). Find the gain \\(K\\) in \\(G(s) = \\frac{K(s - (${z}))}{(s + ${a})^2 + ${w * w}}\\), and write the impulse response as \\(e^{-${a === 1 ? "" : a}t}(B\\cos ${w === 1 ? "" : w}t + C\\sin ${w === 1 ? "" : w}t)\\).</p>`,
      fields: [fld("K", Kc), fld("B", B), fld("C", Cc)],
      sol: `<p>\\(G\\) is stable, so \\(y(\\infty) = G(0) = \\frac{K(${-z})}{${d0}} = ${Yinf}\\), giving \\(K = ${tex(Kc)}\\). For the impulse response, rewrite the numerator around \\(s + ${a}\\): \\(K(s - (${z})) = K(s + ${a}) + K(${-z - a})\\). So \\(G = ${tex(B)}\\frac{s + ${a}}{(s+${a})^2 + ${w}^2} + ${tex(Cc)}\\frac{${w}}{(s+${a})^2 + ${w}^2}\\), i.e. \\(B = ${tex(B)}\\), \\(C = ${tex(Cc)}\\). (HW8 Problem 3 has \\(a = w = 1\\), \\(z = 1\\), \\(y(\\infty) = 5\\): \\(K = -10\\).)</p>`,
      verify: () => { const pf = CX.residues(num, [1, 2 * a, d0]); return nearR(K * -z / d0, Yinf) && [0.4, 1.3].every(t => nearR(CX.invLaplaceAt(pf, t), Math.exp(-a * t) * (B * Math.cos(w * t) + Cc * Math.sin(w * t)), 1e-8)); } };
  });

  // ---------- HW7-style: Laplace transform of a periodic signal ----------
  reg("lp-periodic", "Laplace transform of a periodic signal", "laplace", () => {
    if (Math.random() < 0.4) { // inverse: A / (s (1 + e^{-hs})) = square wave of half-period h
      const h = R.pick([1, 2, Math.PI]), A = R.nz(1, 4), ht = h === Math.PI ? "\\pi " : String(h);
      const t1 = h * R.pick([0.5, 1.5, 2.5, 3.5]) * (Math.random() < 0.5 ? 1 : 1), on = Math.floor(t1 / h) % 2 === 0;
      return { q: `<p>Find \\(g(t) = \\mathcal L^{-1}\\left\\{\\dfrac{${A}}{s(1 + e^{-${ht}s})}\\right\\}\\) using \\(\\frac{1}{1-z} = \\sum z^n\\), and enter \\(g\\) at \\(t = ${num(t1)}\\) (and its average value, i.e. the Fourier coefficient \\(a_0\\)).</p>`,
        fields: [fld(`g(${num(t1)})`, on ? A : 0), fld("average a₀", A / 2)],
        sol: `<p>With \\(z = -e^{-${ht}s}\\): \\(\\frac{${A}}{s(1 + e^{-${ht}s})} = \\frac{${A}}{s}\\sum_{n\\ge0}(-1)^ne^{-n${ht}s}\\), so \\(g(t) = ${A}\\sum_{n\\ge0}(-1)^nu(t - n${ht})\\): up at 0, down at \\(${ht}\\), up at \\(2${ht}\\), and so on. It is a square wave equal to \\(${A}\\) on \\([0, ${ht})\\), \\(0\\) on \\([${ht}, 2${ht})\\), repeating, with average \\(${tex(A / 2)}\\). At \\(t = ${num(t1)}\\) it is in ${on ? "an \"on\"" : "an \"off\""} half-period: \\(g = ${on ? A : 0}\\). (The infinite partial-fraction expansion has poles at \\(s = 0\\) and at \\(1 + e^{-${ht}s} = 0\\), the odd harmonics \\(s = \\pm i(2m+1)\\pi/${ht}\\). That is the square wave's Fourier series, HW7 P4b.)</p>` };
    }
    const T = R.pick([1, 2, 4]), duty = R.pick([0.25, 0.5]), A = R.nz(1, 4), s0 = R.pick([0.5, 1]);
    const on = T * duty, val = A * (1 - Math.exp(-s0 * on)) / (s0 * (1 - Math.exp(-s0 * T)));
    return { q: `<p>\\(g(t)\\) is periodic with period \\(T = ${T}\\): \\(g = ${A}\\) for \\(0 \\le t &lt; ${tex(on)}\\) and \\(g = 0\\) for \\(${tex(on)} \\le t &lt; ${T}\\). Find \\(G(s)\\) and enter \\(G(${s0})\\).</p>`,
      fields: [fld(`G(${s0})`, val)],
      sol: `<p>For a \\(T\\)-periodic signal, sum the transform of one period over all periods, a geometric series in \\(e^{-sT}\\): \\(G(s) = \\frac{1}{1 - e^{-sT}}\\int_0^Tg(t)e^{-st}dt\\). One period gives \\(\\int_0^{${tex(on)}}${A}e^{-st}dt = \\frac{${A}(1 - e^{-${tex(on)}s})}{s}\\), so</p>$$G(s) = \\frac{${A}\\big(1 - e^{-${tex(on)}s}\\big)}{s\\big(1 - e^{-${T}s}\\big)},\\qquad G(${s0}) \\approx ${num(val)}.$$${duty === 0.5 ? `<p>With a 50% duty cycle this simplifies to \\(\\frac{${A}}{s(1 + e^{-${tex(on)}s})}\\), the form in HW7 Problems 2 and 4.</p>` : ""}`,
      verify: () => nearR(CX.integrate(t => Math.exp(-s0 * t) * ((t % T) < on ? A : 0), 0, 80, 40000).re, val, 2e-3) };
  });


  // ---------- HW8 P4: base-excited suspension ----------
  reg("tf-suspension", "Suspension: road input to body motion", "transfer-functions", () => {
    const m = R.pick([100, 200, 250, 500]), a = R.int(1, 3), w = R.int(4, 8), d0 = a * a + w * w;
    const b = 2 * a * m, k = d0 * m, B = b / m, Cc = (k / m - a * b / m) / w;
    return { q: `<p>A quarter-car body (mass \\(m = ${m}\\) kg) sits on a spring \\(k = ${k}\\) N/m and damper \\(b = ${b}\\) N·s/m whose lower ends follow the road \\(r(t)\\): \\(m\\ddot x = -k(x - r) - b(\\dot x - \\dot r)\\). Find \\(X/R\\) and write its impulse response as \\(e^{-\\sigma t}(B\\cos\\omega t + C\\sin\\omega t)\\).</p>`,
      fields: [fld("σ", a), fld("ω", w), fld("B", B), fld("C", Cc)],
      sol: `<p>\\(m\\ddot x + b\\dot x + kx = b\\dot r + kr\\), so \\(G = \\frac{bs + k}{ms^2 + bs + k} = \\frac{${B}s + ${k / m}}{s^2 + ${B}s + ${k / m}}\\). Note the <b>zero</b>: the road pushes through both the spring and the damper. Poles: \\(s^2 + ${B}s + ${d0} = (s + ${a})^2 + ${w * w}\\), so \\(\\sigma = ${a}\\), \\(\\omega = ${w}\\). Numerator: \\(${B}s + ${d0} = ${B}(s + ${a}) + ${tex(d0 - B * a)}\\), so \\(B = ${B}\\) and \\(C = ${tex(d0 - B * a)}/${w} = ${tex(Cc)}\\). (HW8 P4 has \\(m = 250\\), \\(b = 1000\\), \\(k = 16000\\): \\(g = e^{-2t}(4\\cos\\sqrt{60}t + \\frac{56}{\\sqrt{60}}\\sin\\sqrt{60}t)\\).)</p>`,
      verify: () => { const pf = CX.residues([B, k / m], [1, B, k / m]); return [0.2, 0.7].every(t => nearR(CX.invLaplaceAt(pf, t), Math.exp(-a * t) * (B * Math.cos(w * t) + Cc * Math.sin(w * t)), 1e-8)); } };
  });

  // ---------- pole locations → time functions ----------
  reg("pf-poletype", "Pole locations and time functions", "inverse-laplace", () => {
    const C1 = "a decaying exponential \\(Ce^{-at}\\)", C2 = "a growing exponential \\(Ce^{at}\\)", C3 = "a constant (a step)",
      C4 = "a ramp \\(C_1 + C_2t\\)", C5 = "\\(C_1e^{-at} + C_2te^{-at}\\) (repeated real pole)", C6 = "a decaying oscillation \\(e^{-at}(B\\cos\\omega t + C\\sin\\omega t)\\)",
      C7 = "a sustained oscillation \\(B\\cos\\omega t + C\\sin\\omega t\\)", C8 = "a growing oscillation \\(e^{at}(B\\cos\\omega t + C\\sin\\omega t)\\)";
    const a = R.int(1, 5), w = R.int(1, 6);
    const cases = [
      [`\\(${-a}\\)`, C1, "A single real pole \\(\\lambda\\) gives \\(e^{\\lambda t}\\); \\(\\lambda &lt; 0\\) decays."],
      [`\\(${a}\\)`, C2, "A real pole in the right half-plane gives a growing exponential: unstable."],
      ["\\(0\\)", C3, "A pole at \\(s = 0\\) is \\(1/s\\), the step."],
      ["\\(0, 0\\) (double)", C4, "\\(1/s^2\\) is \\(t\\), so a double pole at 0 gives \\(C_1 + C_2t\\)."],
      [`\\(${-a}, ${-a}\\) (double)`, C5, "A repeated pole \\(\\lambda\\) of multiplicity 2 gives \\(e^{\\lambda t}\\) and \\(te^{\\lambda t}\\)."],
      [`\\(${-a} \\pm ${w}i\\)`, C6, "A complex pair \\(\\sigma\\pm i\\omega\\) gives \\(e^{\\sigma t}\\cos\\omega t\\) and \\(e^{\\sigma t}\\sin\\omega t\\); \\(\\sigma &lt; 0\\) decays."],
      [`\\(\\pm ${w}i\\)`, C7, "Poles on the imaginary axis \\(\\pm i\\omega\\) give \\(\\cos\\omega t\\), \\(\\sin\\omega t\\): they neither grow nor decay."],
      [`\\(${a} \\pm ${w}i\\)`, C8, "A complex pair with positive real part gives an oscillation with a growing envelope: unstable."],
    ];
    const [poles, right, why] = R.pick(cases);
    const wrong = R.shuffle([C1, C2, C3, C4, C5, C6, C7, C8].filter(x => x !== right)).slice(0, 3);
    return mc(`<p>A strictly proper \\(G(s)\\) has poles at ${poles} and no others. What kind of function is its impulse response \\(g(t)\\)?</p>`, right, wrong,
      `<p>${why} In general the real part of a pole sets the growth or decay rate and the imaginary part sets the oscillation frequency.</p>`);
  });

  // ---------- LTI systems ----------
  reg("tf-lti", "Linear time-invariant systems", "transfer-functions", () => {
    const LTI = "linear and time invariant", LTV = "linear but time varying", NTI = "nonlinear but time invariant", NTV = "nonlinear and time varying";
    const k = R.int(2, 5), d = R.int(1, 3);
    const sys = [
      [`y(t) = ${k}u(t - ${d})`, LTI, "Scaling and delaying the input: superposition holds, and shifting \\(u\\) shifts \\(y\\)."],
      [`\\dot y + ${k}y = u\\ \\ (y(0) = 0)`, LTI, "A constant-coefficient linear ODE at rest is LTI; its transfer function is \\(1/(s + " + k + ")\\)."],
      [`y(t) = \\int_0^t e^{-${k}(t-\\sigma)}u(\\sigma)\\,d\\sigma`, LTI, "A convolution with a fixed kernel is linear and time invariant."],
      [`y(t) = t\\,u(t)`, LTV, "Linear (superposition holds) but the gain \\(t\\) depends on time, so a delayed input does not give a delayed output."],
      [`y(t) = e^{-${k}t}u(t)`, LTV, "Linear, but the time-dependent gain makes it time varying."],
      [`\\dot y + t\\,y = u`, LTV, "A linear ODE whose coefficient depends on \\(t\\) is time varying."],
      [`y(t) = u(${k}t)`, LTV, `Linear, but time compression is not time invariant: \\(u(t - \\tau)\\) gives \\(u(${k}t - \\tau)\\), not \\(y(t - \\tau) = u(${k}t - ${k}\\tau)\\).`],
      [`y(t) = u(t)^2`, NTI, "Squaring breaks superposition (\\((u_1 + u_2)^2 \\ne u_1^2 + u_2^2\\)) but involves no explicit time."],
      [`y(t) = ${k}u(t) + ${d}`, NTI, "The added constant breaks linearity: a zero input does not give a zero output."],
      [`y(t) = \\sin(u(t))`, NTI, "Nonlinear in \\(u\\), with no explicit time dependence."],
      [`\\dot x = x + 1,\\ \\ y = x + u`, NTI, "The constant 1 drives the state even when \\(u = 0\\), so zero input does not give zero output and superposition fails. Also \\(Y = \\frac{1}{s(s-1)} + U\\) is not a fixed multiple of \\(U\\), so there is no transfer function \\(Y/U\\) (the practice exam's \"state why you cannot\")."],
      [`y(t) = t\\,u(t)^2`, NTV, "Squared input (nonlinear) and a time-dependent gain (time varying)."],
    ];
    const [eq, right, why] = R.pick(sys);
    return mc(`<p>Classify the system with input \\(u\\) and output \\(y\\): \\(${eq}\\).</p>`, right, [LTI, LTV, NTI, NTV].filter(x => x !== right),
      `<p><b>Linear</b> means superposition: \\(\\alpha u_1 + \\beta u_2 \\mapsto \\alpha y_1 + \\beta y_2\\). <b>Time invariant</b> means delaying the input by \\(\\tau\\) just delays the output by \\(\\tau\\). ${why} Only LTI systems have a transfer function \\(G(s) = Y(s)/U(s)\\) and satisfy \\(y = g\\otimes u\\).</p>`);
  });

  // ---------- transfer function from impulse response, input from output ----------
  reg("tf-io", "Transfer function, input and output", "transfer-functions", () => {
    const v = R.int(0, 2);
    if (v === 0) {
      const [a, b] = R.distinct(2, 1, 6), A = R.nz(-5, 6), B = R.nz(-5, 6), s0 = R.int(1, 3);
      const G0 = A / a + B / b, Gs = A / (s0 + a) + B / (s0 + b);
      return { q: `<p>An LTI system has impulse response \\(g(t) = ${lin([[A, `e^{-${a}t}`], [B, `e^{-${b}t}`]])}\\). Find its transfer function; enter the DC gain \\(G(0)\\) and \\(G(${s0})\\).</p>`,
        fields: [fld("G(0)", G0), fld(`G(${s0})`, Gs)],
        sol: `<p>The transfer function is the Laplace transform of the impulse response: \\(G(s) = ${fr(A, `s + ${a}`)} ${B < 0 ? "-" : "+"} ${fr(Math.abs(B), `s + ${b}`)}\\). So \\(G(0) = ${tex(G0)}\\) and \\(G(${s0}) = ${tex(Gs)}\\).</p>`,
        verify: () => nearR(CX.integrate(t => (A * Math.exp(-a * t) + B * Math.exp(-b * t)) * Math.exp(-s0 * t), 0, 40, 4000).re, Gs, 1e-6) };
    }
    if (v === 1) {
      const a = R.int(1, 6), c = R.nz(-6, 8), K = c * a;
      return { q: `<p>Starting from rest, a unit step input \\(u = 1\\) produces \\(y(t) = ${c}(1 - e^{-${a}t})\\). Assuming the system is LTI, find \\(G(s) = \\frac{K}{s + p}\\): enter \\(K\\) and \\(p\\).</p>`,
        fields: [fld("K", K), fld("p", a)],
        sol: `<p>\\(Y(s) = ${c}\\left(\\frac1s - \\frac1{s+${a}}\\right) = ${fr(c * a, `s(s+${a})`)}\\) and \\(U = 1/s\\), so \\(G = Y/U = ${fr(K, `s + ${a}`)}\\). (Equivalently, the impulse response is the derivative of the step response: \\(g = ${c * a}e^{-${a}t}\\).)</p>` };
    }
    const a = R.int(1, 5), K = R.nz(1, 6), c = R.nz(-4, 6), u0 = c * a / K;
    return { q: `<p>\\(G(s) = ${fr(K, `s + ${a}`)}\\). Which constant input \\(u(t) = u_0\\), applied from rest, produces the output \\(y(t) = ${c}(1 - e^{-${a}t})\\)?</p>`, fields: [fld("u₀", u0)],
      sol: `<p>\\(U = Y/G = ${fr(c * a, `s(s + ${a})`)}\\cdot${fr(`s + ${a}`, K)} = ${fr(tex(u0), "s")}\\), so \\(u_0 = ${tex(u0)}\\). Check with the final value theorem: \\(y(\\infty) = G(0)u_0 = ${tex(K / a)}\\cdot${tex(u0)} = ${c}\\). ✓</p>`,
      verify: () => nearR(K / a * u0, c) };
  });

  // ======================= STATE SPACE =======================
  function intA() { // integer 2x2 matrix with integer eigenvalues l1 > l2, plus P with A = P diag P^{-1}
    const [l1, l2] = R.distinct(2, -5, 1).sort((a, b) => b - a), k = R.nz(-2, 2);
    const P = R.sign() > 0 ? [[1, k], [0, 1]] : [[1, 0], [k, 1]];
    const Pi = P[0][1] ? [[1, -P[0][1]], [0, 1]] : [[1, 0], [-P[1][0], 1]];
    const Dg = [[l1, 0], [0, l2]];
    const mm = (X, Y) => [[X[0][0] * Y[0][0] + X[0][1] * Y[1][0], X[0][0] * Y[0][1] + X[0][1] * Y[1][1]], [X[1][0] * Y[0][0] + X[1][1] * Y[1][0], X[1][0] * Y[0][1] + X[1][1] * Y[1][1]]];
    return { A: mm(mm(P, Dg), Pi), P, Pi, l1, l2 };
  }
  reg("ss-tf", "State space → transfer function", "state-space", () => {
    const useInt = Math.random() < 0.5;
    const A = useInt ? intA().A : [[R.int(-4, 3), R.int(-3, 3)], [R.int(-4, 3), R.int(-4, 3)]];
    const det = A[0][0] * A[1][1] - A[0][1] * A[1][0], tr = A[0][0] + A[1][1];
    if (det === 0) return null;
    const B = [R.int(-2, 3), R.int(-2, 3)], Cm = [R.int(-2, 3), R.int(-2, 3)], D = R.pick([0, 0, 1]);
    if (!B[0] && !B[1]) return null;
    const n1 = Cm[0] * B[0] + Cm[1] * B[1];
    const n0 = Cm[0] * (-A[1][1] * B[0] + A[0][1] * B[1]) + Cm[1] * (A[1][0] * B[0] - A[0][0] * B[1]);
    const g0 = n0 / det + D;
    return {
      q: `<p>\\(\\dot x = Ax + Bu,\\ y = Cx + Du\\) with</p>$$A = ${mat(A)},\\quad B = ${mat(B.map(b => [b]))},\\quad C = ${mat([Cm])},\\quad D = ${D}.$$<p>Write \\(G(s) = C(sI-A)^{-1}B + D = \\dfrac{n_1s + n_0}{s^2 + \\alpha_1s + \\alpha_0} + D\\). Find \\(\\alpha_1, \\alpha_0, n_1, n_0\\) and the DC gain \\(G(0)\\).</p>`,
      fields: [fld("α₁", -tr), fld("α₀", det), fld("n₁", n1), fld("n₀", n0), fld("G(0)", g0)],
      sol: `<p>\\(\\det(sI - A) = s^2 - (\\operatorname{tr}A)s + \\det A = ${ptex([1, -tr, det])}\\); its roots are the poles (the eigenvalues of \\(A\\)). For a \\(2\\times2\\) matrix, \\((sI-A)^{-1} = \\frac{1}{\\det(sI-A)}\\begin{bmatrix}s - ${A[1][1]} & ${A[0][1]}\\\\ ${A[1][0]} & s - ${A[0][0]}\\end{bmatrix}\\).</p><p>Multiplying \\(C\\,\\mathrm{adj}(sI-A)\\,B\\) gives \\(n_1 = CB = ${n1}\\) and \\(n_0 = ${n0}\\). So \\(G(s) = ${fr(ptex([n1, n0]), ptex([1, -tr, det]))}${D ? " + 1" : ""}\\), and \\(G(0) = D - CA^{-1}B = ${tex(g0)}\\).</p>`,
      verify: () => { const s = C(0.7, 0.3); const M = [[sub(s, A[0][0]), C(-A[0][1])], [C(-A[1][0]), sub(s, A[1][1])]]; const dt = sub(mul(M[0][0], M[1][1]), mul(M[0][1], M[1][0]));
        const x1 = div(sub(mul(M[1][1], B[0]), mul(M[0][1], B[1])), dt), x2 = div(sub(mul(M[0][0], B[1]), mul(M[1][0], B[0])), dt);
        return CX.near(add(add(mul(Cm[0], x1), mul(Cm[1], x2)), D), add(div(add(mul(n1, s), n0), add(add(mul(s, s), mul(-tr, s)), det)), D), 1e-9); },
    };
  });
  reg("ss-exp", "Eigenvalues and the free response", "state-space", () => {
    const { A, P, Pi, l1, l2 } = intA(), x0 = [R.int(-3, 3), R.int(-3, 3)];
    if (!x0[0] && !x0[1]) return null;
    // x(t) = P diag(e^{l t}) Pi x0 → x1(t) = P[0][0] z1 e^{l1 t} + P[0][1] z2 e^{l2 t}, z = Pi x0
    const z1 = Pi[0][0] * x0[0] + Pi[0][1] * x0[1], z2 = Pi[1][0] * x0[0] + Pi[1][1] * x0[1];
    const c1 = P[0][0] * z1, c2 = P[0][1] * z2;
    const stable = l1 < 0;
    return {
      q: `<p>For \\(\\dot x = Ax\\) with \\(A = ${mat(A)}\\) and \\(x(0) = ${mat(x0.map(v => [v]))}\\), find the eigenvalues \\(\\lambda_1 &gt; \\lambda_2\\) of \\(A\\), and write the first state as \\(x_1(t) = c_1e^{\\lambda_1t} + c_2e^{\\lambda_2t}\\).</p>`,
      fields: [fld("λ₁", l1), fld("λ₂", l2), fld("c₁", c1), fld("c₂", c2)],
      sol: `<p>\\(\\det(\\lambda I - A) = ${ptex([1, -(A[0][0] + A[1][1]), A[0][0] * A[1][1] - A[0][1] * A[1][0]], "\\lambda")} = (\\lambda - (${l1}))(\\lambda - (${l2}))\\). The solution is \\(x(t) = e^{At}x(0)\\), with \\(e^{At} = \\mathcal L^{-1}\\{(sI - A)^{-1}\\}\\), and every entry of \\(e^{At}\\) is a combination of \\(e^{${l1}t}\\) and \\(e^{${l2}t}\\).</p><p>Fit \\(x_1(t) = c_1e^{${l1}t} + c_2e^{${l2}t}\\) to \\(x_1(0) = c_1 + c_2 = ${x0[0]}\\) and \\(\\dot x_1(0) = ${l1}c_1 + ${l2}c_2 = (Ax(0))_1 = ${A[0][0] * x0[0] + A[0][1] * x0[1]}\\). This gives \\(c_1 = ${tex(c1)}\\), \\(c_2 = ${tex(c2)}\\). The system is ${stable ? "stable: both eigenvalues are negative" : "not stable: an eigenvalue is ≥ 0"}.</p>`,
      verify: () => nearR(c1 + c2, x0[0]) && nearR(l1 * c1 + l2 * c2, A[0][0] * x0[0] + A[0][1] * x0[1]),
    };
  });
  reg("ss-realize", "ODE ↔ state space", "state-space", () => {
    const a1 = R.int(1, 7), a0 = R.nz(-4, 9), b = R.nz(1, 6);
    const right = `\\(A = ${mat([[0, 1], [-a0, -a1]])},\\ B = ${mat([[0], [b]])},\\ C = ${mat([[1, 0]])}\\)`;
    return mc(`<p>Write \\(\\ddot y + ${a1}\\dot y + ${lin([[a0, "y"]])} = ${b}u\\) in state-space form with state \\(x = [\\,y,\\ \\dot y\\,]^T\\).</p>`, right,
      [`\\(A = ${mat([[0, 1], [a0, a1]])},\\ B = ${mat([[0], [b]])},\\ C = ${mat([[1, 0]])}\\)`, `\\(A = ${mat([[0, -a0], [1, -a1]])},\\ B = ${mat([[b], [0]])},\\ C = ${mat([[0, 1]])}\\)`, `\\(A = ${mat([[-a1, -a0], [1, 0]])},\\ B = ${mat([[0], [b]])},\\ C = ${mat([[1, 0]])}\\)`],
      `<p>With \\(x_1 = y\\), \\(x_2 = \\dot y\\): \\(\\dot x_1 = x_2\\) and \\(\\dot x_2 = \\ddot y = -${a0}x_1 - ${a1}x_2 + ${b}u\\). The output is \\(y = x_1\\). Check: \\(\\det(sI - A) = s^2 + ${a1}s + ${a0}\\), the characteristic polynomial of the ODE, and \\(G(s) = ${fr(b, ptex([1, a1, a0]))}\\).</p>`);
  });


  // ---------- exam-style: e^{At} by diagonalization and by Laplace ----------
  reg("ss-expm", "e^{At} by diagonalization or Laplace", "state-space", () => {
    if (Math.random() < 0.5) { // upper triangular, diagonalization method
      const [l1, l2] = R.distinct(2, -3, 2), b = R.nz(-3, 3), c = b / (l1 - l2);
      return { q: `<p>\\(A = ${mat([[l1, b], [0, l2]])}\\). Use diagonalization \\(A = T\\Lambda T^{-1}\\), \\(e^{At} = Te^{\\Lambda t}T^{-1}\\). The result has the form \\(e^{At} = \\begin{bmatrix}${ex(l1) || "1"} &amp; c\\big(${ex(l1) || "1"} - ${ex(l2) || "1"}\\big)\\\\ 0 &amp; ${ex(l2) || "1"}\\end{bmatrix}\\); find \\(c\\).</p>`,
        fields: [fld("c", c)],
        sol: `<p>Triangular, so the eigenvalues are the diagonal entries: \\(\\lambda_1 = ${l1}\\), \\(\\lambda_2 = ${l2}\\). Eigenvectors: \\(v_1 = [1, 0]^T\\); for \\(\\lambda_2\\), \\((A - ${l2}I)v = 0\\) gives \\(${l1 - l2}v_1 + ${b}v_2 = 0\\), so \\(v_2 = [${b}, ${l2 - l1}]^T\\). Then \\(T = ${mat([[1, b], [0, l2 - l1]])}\\), \\(\\Lambda = \\mathrm{diag}(${l1}, ${l2})\\) and \\(T^{-1} = ${mat([[1, -b / (l2 - l1)], [0, 1 / (l2 - l1)]])}\\). Multiplying out:</p>$$e^{At} = Te^{\\Lambda t}T^{-1} = \\begin{bmatrix}${ex(l1) || "1"} &amp; ${tex(c)}\\big(${ex(l1) || "1"} - ${ex(l2) || "1"}\\big)\\\\ 0 &amp; ${ex(l2) || "1"}\\end{bmatrix}.$$<p>Check: at \\(t = 0\\) this is \\(I\\), and \\(\\frac{d}{dt}e^{At}\\big|_0 = A\\) because \\(c(${l1} - (${l2})) = ${b}\\).</p>`,
        verify: () => nearR(c * (l1 - l2), b) };
    }
    const a = R.pick([0, 0, -1, 1]), w = R.int(1, 4), t0 = Math.PI / (4 * w), e = Math.exp(a * t0);
    return { q: `<p>\\(A = ${mat([[a, -w], [w, a]])}\\). Use \\(e^{At} = \\mathcal L^{-1}\\{(sI - A)^{-1}\\}\\). Enter the entries \\((e^{At})_{11}\\) and \\((e^{At})_{21}\\) at \\(t = \\pi/${4 * w}\\).</p>`,
      fields: [fld("(1,1) entry", e * Math.cos(w * t0)), fld("(2,1) entry", e * Math.sin(w * t0))],
      sol: `<p>\\(sI - A = ${a ? `\\begin{bmatrix}${spn(a)} &amp; ${w}\\\\ -${w} &amp; ${spn(a)}\\end{bmatrix}` : `\\begin{bmatrix}s &amp; ${w}\\\\ -${w} &amp; s\\end{bmatrix}`}\\), with determinant \\(${a ? `${sp(a)}^2` : "s^2"} + ${w * w}\\), so</p>$$(sI - A)^{-1} = \\frac{1}{${a ? `${sp(a)}^2` : "s^2"} + ${w * w}}\\begin{bmatrix}${spn(a)} &amp; -${w}\\\\ ${w} &amp; ${spn(a)}\\end{bmatrix}\\;\\Rightarrow\\; e^{At} = ${a ? ex(a) : ""}\\begin{bmatrix}\\cos ${w === 1 ? "" : w}t &amp; -\\sin ${w === 1 ? "" : w}t\\\\ \\sin ${w === 1 ? "" : w}t &amp; \\cos ${w === 1 ? "" : w}t\\end{bmatrix}.$$<p>At \\(t = \\pi/${4 * w}\\), \\(${w === 1 ? "" : w}t = \\pi/4\\): the entries are \\(${a ? `e^{${tex(a)}\\pi/${4 * w}}` : ""}\\tfrac{\\sqrt2}{2} \\approx ${num(e * Math.SQRT1_2)}\\). This is a rotation by angle \\(${w === 1 ? "" : w}t\\)${a ? `, scaled by \\(e^{${a}t}\\)` : ""}.</p>`,
      verify: () => { let M = [[1, 0], [0, 1]], T = [[1, 0], [0, 1]]; const At = [[a * t0, -w * t0], [w * t0, a * t0]]; for (let k = 1; k < 30; k++) { T = [[(T[0][0] * At[0][0] + T[0][1] * At[1][0]) / k, (T[0][0] * At[0][1] + T[0][1] * At[1][1]) / k], [(T[1][0] * At[0][0] + T[1][1] * At[1][0]) / k, (T[1][0] * At[0][1] + T[1][1] * At[1][1]) / k]]; M = [[M[0][0] + T[0][0], M[0][1] + T[0][1]], [M[1][0] + T[1][0], M[1][1] + T[1][1]]]; } return nearR(M[0][0], e * Math.cos(w * t0), 1e-9) && nearR(M[1][0], e * Math.sin(w * t0), 1e-9); } };
  });


  // ---------- HW10-style: stability range and a parameter from the final value ----------
  reg("ss-param", "Stability range and parameters from the final value", "state-space", () => {
    const a11 = -R.int(1, 4), a12 = R.nz(-2, 2), a22 = R.int(1, 3), b = [1, R.pick([1, 0, 2])], c = [1, R.int(1, 3)], U = R.int(1, 4);
    if (a11 + a22 >= 0) return null; // trace must be negative for a stable range to exist
    // A = [[a11, a12], [k, a22]], det = a11 a22 - a12 k > 0
    const kcrit = a11 * a22 / a12, dir = a12 > 0 ? "&lt;" : "&gt;";
    // G(0) = -C A^{-1} B as a function of k; pick a stable k then compute y(∞)
    const k = Math.round(kcrit + (a12 > 0 ? -R.int(2, 8) : R.int(2, 8)));
    const det = a11 * a22 - a12 * k;
    if (det <= 0) return null;
    const Ainv = [[a22 / det, -a12 / det], [-k / det, a11 / det]];
    const x = [Ainv[0][0] * b[0] + Ainv[0][1] * b[1], Ainv[1][0] * b[0] + Ainv[1][1] * b[1]];
    const G0 = -(c[0] * x[0] + c[1] * x[1]), yinf = G0 * U;
    if (Math.abs(yinf) < 1e-9) return null;
    return { q: `<p>\\(\\dot x = Ax + Bu\\), \\(y = Cx\\), with \\(A = \\begin{bmatrix}${a11}&amp;${a12}\\\\k&amp;${a22}\\end{bmatrix}\\), \\(B = ${mat(b.map(v => [v]))}\\), \\(C = ${mat([c])}\\). (i) For which \\(k\\) is \\(A\\) stable? Enter the critical value \\(k^*\\) (stable for \\(k ${dir} k^*\\)). (ii) With \\(u = ${U}\\cdot1(t)\\), \\(y(\\infty) = ${tex(yinf)}\\). Find \\(k\\).</p>`,
      fields: [fld("k*", kcrit), fld("k", k)],
      sol: `<p>(i) \\(\\mathrm{tr}A = ${a11 + a22} &lt; 0\\) always, so stability needs \\(\\det A = ${a11 * a22} - (${a12})k &gt; 0\\), i.e. \\(k ${dir} ${tex(kcrit)}\\).</p><p>(ii) \\(y(\\infty) = G(0)\\cdot${U}\\) with \\(G(0) = -CA^{-1}B\\) and \\(A^{-1} = \\frac{1}{\\det A}\\begin{bmatrix}${a22}&amp;${-a12}\\\\-k&amp;${a11}\\end{bmatrix}\\). Setting \\(${U}G(0) = ${tex(yinf)}\\) gives a linear equation in \\(k\\), whose solution is \\(k = ${k}\\). It satisfies the stability condition, so the final value theorem applies. (HW10 Problem 6 is this with \\(A = \\begin{bmatrix}-3&amp;-1\\\\k&amp;2\\end{bmatrix}\\), giving \\(k = 78\\).)</p>`,
      verify: () => { const d2 = a11 * a22 - a12 * k; return d2 > 0 && nearR(U * -(c[0] * (a22 * b[0] - a12 * b[1]) + c[1] * (-k * b[0] + a11 * b[1])) / d2, yinf, 1e-9); } };
  });

  // ---------- HW10-style: does a realization exist? proper vs strictly proper ----------
  reg("ss-proper", "Does a state-space realization exist?", "state-space", () => {
    const n = R.int(2, 3), m = R.int(0, 4), d = R.int(1, 5);
    const kind = m > n ? "improper" : m === n ? "proper" : "strict";
    const right = { improper: "No realization exists: \\(G\\) is improper", proper: "Realizable, proper but not strictly proper (\\(D \\ne 0\\))", strict: "Realizable and strictly proper (\\(D = 0\\))" }[kind];
    const others = ["No realization exists: \\(G\\) is improper", "Realizable, proper but not strictly proper (\\(D \\ne 0\\))", "Realizable and strictly proper (\\(D = 0\\))", "Realizable only if \\(G\\) is stable"].filter(x => x !== right);
    const numT = m === 0 ? `${d}` : `s^{${m}} + ${d}`.replace("s^{1}", "s"), denT = `s^{${n}} + ${R.int(1, 6)}s + ${R.int(1, 9)}`.replace("s^{1}", "s");
    return mc(`<p>Consider \\(G(s) = \\dfrac{${numT}}{${denT}}\\). Can it be realized as \\(C(sI - A)^{-1}B + D\\)?</p>`, right, others,
      `<p>Every state-space system gives \\(G = \\frac{c(s)}{\\det(sI - A)} + D\\) with \\(\\deg c &lt; n\\): always proper. So a realization exists iff \\(\\deg(\\text{num}) \\le \\deg(\\text{den})\\). Here the degrees are ${m} and ${n}. ${kind === "improper" ? "The numerator wins, so this would need differentiators (HW10 P5); dividing by enough powers of \\(s\\) (\\(v = u^{(k)}\\)) restores properness." : kind === "proper" ? "They are equal, so \\(D = G(\\infty) = 1\\) is nonzero." : "The numerator is lower, so \\(D = G(\\infty) = 0\\)."} Stability has nothing to do with realizability.</p>`);
  });


  // ---------- HW9 P3: equilibria and Jacobian linearization ----------
  reg("ss-linearize", "Trim and Jacobian linearization", "state-space", () => {
    const ph = R.pick([0, Math.PI, Math.PI / 4, Math.PI / 6, Math.PI / 3]), c = R.pick([0, 0.5, 1, 2]);
    const phT = { 0: "0", [Math.PI]: "\\pi", [Math.PI / 4]: "\\pi/4", [Math.PI / 6]: "\\pi/6", [Math.PI / 3]: "\\pi/3" }[ph];
    const sn = Math.sin(ph), cs = Math.cos(ph), D = 1 + c * sn * sn, ueq = Math.abs(sn) < 1e-12 ? 0 : sn / cs;
    const a21 = (cs + ueq * sn) / D, b2 = -cs / D;
    const stable = "no";
    return { q: `<p>A pendulum-on-a-cart model is \\(\\ddot\\phi = f(\\phi, \\dot\\phi, \\bar u) = \\dfrac{-c\\dot\\phi^2\\sin\\phi\\cos\\phi + \\sin\\phi - \\bar u\\cos\\phi}{1 + c\\sin^2\\phi}\\), with \\(c = ${c}\\). Trim at \\(\\phi^{eq} = ${phT}\\), \\(\\dot\\phi = 0\\): find \\(\\bar u^{eq}\\). Linearize with \\(x = (\\delta\\phi, \\delta\\dot\\phi)\\) to get \\(A = \\begin{bmatrix}0&amp;1\\\\a_{21}&amp;0\\end{bmatrix}\\), \\(B = \\begin{bmatrix}0\\\\b_2\\end{bmatrix}\\). Enter \\(\\bar u^{eq}\\), \\(a_{21}\\), \\(b_2\\).</p>`,
      fields: [fld("ū_eq", ueq), fld("a₂₁", a21), fld("b₂", b2)],
      sol: `<p><b>Trim:</b> at \\(\\dot\\phi = 0\\), \\(f = 0\\iff\\sin\\phi = \\bar u\\cos\\phi\\), so \\(\\bar u^{eq} = \\tan\\phi^{eq} = ${tex(ueq)}\\).</p><p><b>Jacobian:</b> \\(f = N/D\\) with \\(N = 0\\) at equilibrium, so each partial derivative is \\(\\partial N/D\\). Here \\(\\partial N/\\partial\\phi = \\cos\\phi + \\bar u\\sin\\phi\\) (the \\(\\dot\\phi^2\\) term vanishes), \\(\\partial N/\\partial\\dot\\phi = 0\\), \\(\\partial N/\\partial\\bar u = -\\cos\\phi\\), and \\(D = 1 + c\\sin^2\\phi = ${num(D)}\\). So \\(a_{21} = ${num(a21)}\\) and \\(b_2 = ${num(b2)}\\).</p><p>Eigenvalues: \\(\\lambda^2 = a_{21}\\). ${a21 > 0 ? `\\(a_{21} &gt; 0\\): \\(\\lambda = \\pm ${num(Math.sqrt(a21))}\\), <b>unstable</b>. The pendulum is above the pivot, as when balancing a broom.` : `\\(a_{21} &lt; 0\\): \\(\\lambda = \\pm ${num(Math.sqrt(-a21))}i\\), an undamped swing (hanging down).`} Feedback \\(\\bar u = -Kx\\) gives \\(A - BK\\), whose characteristic polynomial is \\(s^2 - b_2k_2s - (a_{21} + b_2k_1)\\). It is stable if both coefficients are positive. (HW9 P3.)</p>`,
      verify: () => { const f = (p, u) => (Math.sin(p) - u * Math.cos(p)) / (1 + c * Math.sin(p) ** 2), h = 1e-6; return Math.abs(f(ph, ueq)) < 1e-9 && nearR((f(ph + h, ueq) - f(ph - h, ueq)) / (2 * h), a21, 1e-5) && nearR((f(ph, ueq + h) - f(ph, ueq - h)) / (2 * h), b2, 1e-5); } };
  });

  // ---------- HW9 P1-2: e^{At} with complex eigenvalues (companion-type A) ----------
  reg("ss-expc", "e^{At} with complex eigenvalues", "state-space", () => {
    const sg = R.int(1, 2), w = R.int(1, 3), p = 2 * sg, q = sg * sg + w * w, b = R.pick([1, q]), cc = q / b;
    // A = [[0, -b], [cc, -p]] has char poly s^2 + p s + b*cc = s^2 + p s + q
    const A = [[0, -b], [cc, -p]], t0 = R.pick([0.5, 1]);
    const E = (i, j) => { const e = Math.exp(-sg * t0), co = Math.cos(w * t0), si = Math.sin(w * t0); const I2 = i === j ? 1 : 0; return e * (co * I2 + si / w * (A[i][j] + sg * I2)); };
    return { q: `<p>For \\(A = ${mat(A)}\\), find \\(e^{At}\\) (by \\(\\mathcal L^{-1}\\{(sI - A)^{-1}\\}\\) or by eigenvalues), and enter the entries \\((e^{At})_{11}\\) and \\((e^{At})_{12}\\) at \\(t = ${t0}\\).</p>`,
      fields: [fld("(1,1)", E(0, 0)), fld("(1,2)", E(0, 1))],
      sol: `<p>\\(\\det(sI - A) = s^2 + ${p}s + ${q} = (s + ${sg})^2 + ${w * w}\\), so \\(\\lambda = -${sg}\\pm ${w === 1 ? "" : w}i\\). For a pair \\(\\sigma\\pm i\\omega\\): \\(e^{At} = e^{\\sigma t}\\left[\\cos\\omega t\\,I + \\frac{\\sin\\omega t}{\\omega}(A - \\sigma I)\\right]\\), with \\(A + ${sg}I = ${mat([[sg, -b], [cc, sg - p]])}\\). So \\((e^{At})_{11} = e^{-${sg}t}\\left(\\cos${w}t + \\tfrac{${sg}}{${w}}\\sin${w}t\\right)\\) and \\((e^{At})_{12} = -\\tfrac{${b}}{${w}}e^{-${sg}t}\\sin${w}t\\). Same result from \\((sI - A)^{-1} = \\frac{1}{\\Delta}\\begin{bmatrix}s + ${p}&amp;${-b}\\\\${cc}&amp;s\\end{bmatrix}\\) with \\(s + ${p} = (s + ${sg}) + ${sg}\\). At \\(t = ${t0}\\): \\(${num(E(0, 0))}\\), \\(${num(E(0, 1))}\\). (HW9 P1–2 is \\(A = \\begin{bmatrix}0&amp;-5\\\\1&amp;-2\\end{bmatrix}\\).)</p>`,
      verify: () => { let M = [[1, 0], [0, 1]], T = [[1, 0], [0, 1]]; for (let k = 1; k < 60; k++) { T = [[(T[0][0] * A[0][0] + T[0][1] * A[1][0]) * t0 / k, (T[0][0] * A[0][1] + T[0][1] * A[1][1]) * t0 / k], [(T[1][0] * A[0][0] + T[1][1] * A[1][0]) * t0 / k, (T[1][0] * A[0][1] + T[1][1] * A[1][1]) * t0 / k]]; M = [[M[0][0] + T[0][0], M[0][1] + T[0][1]], [M[1][0] + T[1][0], M[1][1] + T[1][1]]]; } return nearR(M[0][0], E(0, 0), 1e-8) && nearR(M[0][1], E(0, 1), 1e-8); } };
  });

  // ---------- HW10 P1: matrix exponentials of Pauli matrices ----------
  reg("ss-pauli", "Pauli matrices and e^{-iθσ}", "state-space", () => {
    const k = R.pick(["x", "y", "z"]), th = R.pick([Math.PI / 6, Math.PI / 4, Math.PI / 3, Math.PI / 2]), thT = { [Math.PI / 6]: "\\pi/6", [Math.PI / 4]: "\\pi/4", [Math.PI / 3]: "\\pi/3", [Math.PI / 2]: "\\pi/2" }[th];
    const S = { x: [[C(0), C(1)], [C(1), C(0)]], y: [[C(0), C(0, -1)], [C(0, 1), C(0)]], z: [[C(1), C(0)], [C(0), C(-1)]] }[k];
    const E = (i, j) => CX.sub(C(i === j ? Math.cos(th) : 0), CX.mul(C(0, Math.sin(th)), S[i][j]));
    return { q: `<p>With \\(\\sigma_x = ${mat([[0, 1], [1, 0]])}\\), \\(\\sigma_y = \\begin{bmatrix}0&amp;-i\\\\i&amp;0\\end{bmatrix}\\), \\(\\sigma_z = ${mat([[1, 0], [0, -1]])}\\), compute \\(e^{-i\\theta\\sigma_${k}}\\) for \\(\\theta = ${thT}\\). Enter the \\((1,1)\\) and \\((1,2)\\) entries (complex allowed).</p>`,
      fields: [fld("(1,1)", E(0, 0), "cx"), fld("(1,2)", E(0, 1), "cx")],
      sol: `<p>\\(\\sigma_${k}^2 = I\\), so in \\(\\sum\\frac{(-i\\theta\\sigma_${k})^n}{n!}\\) the even terms give \\(\\cos\\theta\\,I\\) and the odd terms give \\(-i\\sin\\theta\\,\\sigma_${k}\\): \\(e^{-i\\theta\\sigma_${k}} = \\cos\\theta\\,I - i\\sin\\theta\\,\\sigma_${k}\\). The entries are \\(${CX.str(E(0, 0), 4)}\\) and \\(${CX.str(E(0, 1), 4)}\\). Caution: \\(e^{A}e^{B} = e^{A+B}\\) only if \\(AB = BA\\), and different Pauli matrices anticommute (\\(\\sigma_x\\sigma_z = -\\sigma_z\\sigma_x\\)). (HW10 P1.)</p>`,
      verify: () => { const M = S.map(r => r.map(z => CX.scale(CX.mul(C(0, -1), z), th))); let R2 = [[C(1), C(0)], [C(0), C(1)]], T = [[C(1), C(0)], [C(0), C(1)]]; for (let n = 1; n < 40; n++) { T = [[CX.scale(CX.add(CX.mul(T[0][0], M[0][0]), CX.mul(T[0][1], M[1][0])), 1 / n), CX.scale(CX.add(CX.mul(T[0][0], M[0][1]), CX.mul(T[0][1], M[1][1])), 1 / n)], [CX.scale(CX.add(CX.mul(T[1][0], M[0][0]), CX.mul(T[1][1], M[1][0])), 1 / n), CX.scale(CX.add(CX.mul(T[1][0], M[0][1]), CX.mul(T[1][1], M[1][1])), 1 / n)]]; R2 = R2.map((r, i) => r.map((z, j) => CX.add(z, T[i][j]))); } return CX.near(R2[0][0], E(0, 0), 1e-9) && CX.near(R2[0][1], E(0, 1), 1e-9); } };
  });

  // ---------- HW11 P3-4, HW10 P2: coupled mass systems ----------
  reg("ss-twomass", "Two-mass systems and coupled ODEs", "state-space", () => {
    if (Math.random() < 0.5) { // two carts: F on m1, k1 between, k2 to wall, damper d on m1 to wall, output x2
      const m1 = R.pick([1, 2]), m2 = R.pick([1, 2]), k1 = R.int(1, 3), k2 = R.int(1, 3), dmp = R.int(0, 2), F = R.int(1, 4);
      const den = CX.conv([m1, dmp, k1], [m2, 0, k1 + k2]).map(c => c.re); den[4] -= k1 * k1;
      const g0 = k1 / den[4], stable = dmp > 0;
      return { q: `<p>A force \\(F\\) pushes cart \\(m_1 = ${m1}\\). A spring \\(k_1 = ${k1}\\) joins \\(m_1\\) to \\(m_2 = ${m2}\\), a spring \\(k_2 = ${k2}\\) joins \\(m_2\\) to the wall, and a damper \\(c = ${dmp}\\) joins \\(m_1\\) to the wall. The output is \\(x_2\\). Find \\(G = X_2/F = \\frac{k_1}{d(s)}\\) and enter \\(d(0)\\), and the final value of \\(x_2\\) for \\(F = ${F}\\cdot1(t)\\) (enter 0 if no final value exists).</p>`,
        fields: [fld("denominator at s = 0", den[4]), fld("x₂(∞)", stable ? g0 * F : 0)],
        sol: `<p>\\(m_1\\ddot x_1 = F - k_1(x_1 - x_2) - c\\dot x_1\\) and \\(m_2\\ddot x_2 = k_1(x_1 - x_2) - k_2x_2\\). Transform and eliminate \\(X_1\\): \\(G = \\frac{k_1}{(m_1s^2 + cs + k_1)(m_2s^2 + k_1 + k_2) - k_1^2} = \\frac{${k1}}{${ptex(den)}}\\). At \\(s = 0\\) the denominator is \\(k_1(k_1 + k_2) - k_1^2 = k_1k_2 = ${den[4]}\\), so \\(G(0) = \\frac{1}{k_2}\\). ${stable ? `With damping all poles are in the left half-plane, so \\(x_2(\\infty) = ${F}/${k2} = ${tex(g0 * F)}\\): a static force is carried to the wall by \\(k_2\\).` : `With \\(c = 0\\) the poles are on the imaginary axis (undamped normal modes), so <b>no final value</b>: \\(x_2\\) oscillates forever about \\(${tex(g0 * F)}\\).`} The eigenvalues of the 4×4 \\(A\\) (state \\(x_1, v_1, x_2, v_2\\)) are these poles. (HW11 P3.)</p>`,
        verify: () => nearR(den[4], k1 * k2) && (!stable || CX.roots(den).every(r => r.re < 0)) };
    }
    const m = R.int(1, 3), M = R.int(1, 4), k = R.pick([4, 6, 9, 12]);
    const wf = Math.sqrt(k / m), wr = Math.sqrt(k * (m + M) / (m * M));
    return { q: `<p>A mass \\(m = ${m}\\) hangs by a spring \\(k = ${k}\\) from a box \\(M = ${M}\\). Find the oscillation frequency (rad/s) (a) with the box held fixed, and (b) with the box released, falling freely together with the spring and mass.</p>`,
      fields: [fld("ω fixed", wf), fld("ω free fall", wr)],
      sol: `<p>(a) Measured from equilibrium (gravity balances the static stretch), \\(m\\ddot y = -ky + F\\), so \\(\\omega = \\sqrt{k/m} = ${num(wf)}\\).</p><p>(b) In free fall, gravity accelerates both bodies equally and drops out of the stretch equation: \\(\\ddot e = -k\\left(\\frac1m + \\frac1M\\right)e + \\frac Fm\\). So \\(\\omega = \\sqrt{k\\frac{m+M}{mM}} = ${num(wr)}\\). This is higher, because the reduced mass \\(\\frac{mM}{m+M}\\) is smaller than \\(m\\). \\(G = V_m/F = \\frac{Ms^2 + k}{s[mMs^2 + k(m+M)]}\\) also has a pole at 0: the whole system translates. (HW11 P4.)</p>`,
      verify: () => nearR(wr * wr, k / m + k / M) };
  });

  reg("ss-minimal", "Minimal realizations and McMillan degree", "state-space", () => {
    const [p1, p2, z] = R.distinct(3, -6, -1), cancel = Math.random() < 0.6, K = R.nz(1, 6), m = R.int(-5, 5);
    if (m === p1 || m === p2 || m === z) return null;
    // G = K (s - m)(s - z) / ((s - p1)(s - p2)(s - z)) written out unfactored (cancels when "cancel")
    const nm = convR([K, -K * m], cancel ? [1, -z] : [1]), den = convR(polyR([p1, p2]), [1, -z]);
    const deg = cancel ? 2 : 3, g0 = CX.polyval(nm, C(0)).re / CX.polyval(den, C(0)).re;
    return { q: `<p>\\(G(s) = ${fr(ptex(nm), ptex(den))}\\). Find its McMillan degree (the number of poles after cancelling common factors), the dimension \\(n\\) of a minimal state-space realization, and \\(G(0)\\).</p>`,
      fields: [fld("McMillan degree", deg), fld("minimal n", deg), fld("G(0)", g0)],
      sol: `<p>Factor: \\(${ptex(den)} = ${sp(p1)}${sp(p2)}${sp(z)}\\) and \\(${ptex(nm)} = ${K === 1 ? "" : K}${sp(m)}${cancel ? sp(z) : ""}\\). ${cancel ? `The common factor \\(${sp(z)}\\) cancels, leaving \\(G = ${fr(`${K === 1 ? "" : K}${sp(m)}`, `${sp(p1)}${sp(p2)}`)}\\)` : "There is no common factor"}, so the McMillan degree is ${deg}. A realization is minimal exactly when its state dimension equals the McMillan degree, so \\(n = ${deg}\\). A third-order realization ${cancel ? "exists (for example the companion form of the unreduced fraction) but is not minimal; its \\(A\\) has an eigenvalue at " + z + " that is not a pole of \\(G\\)" : "is already minimal, and the eigenvalues of \\(A\\) equal the poles"}. \\(G(0) = ${tex(g0)}\\).</p>`,
      verify: () => CX.near(CX.div(CX.polyval(nm, C(0.3)), CX.polyval(den, C(0.3))), C(K * (0.3 - m) / ((0.3 - p1) * (0.3 - p2)) * (cancel ? 1 : 1 / (0.3 - z))), 1e-9) };
  });

  if (typeof module !== "undefined" && module.exports) module.exports = Hn;
})(typeof window !== "undefined" ? window : globalThis);
