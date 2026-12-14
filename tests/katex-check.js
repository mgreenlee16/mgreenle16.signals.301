#!/usr/bin/env node
/*
 * katex-check.js — render every math segment that the generators produce with KaTeX, to catch
 * LaTeX that would show as a red error on the page.
 *   node tests/katex-check.js [runs-per-topic]
 */
"use strict";
const path = require("path");
const js = f => path.join(__dirname, "..", "assets", "js", f);
const katex = require(path.join(__dirname, "..", "assets", "vendor", "katex", "katex.min.js"));
const QZ = require(js("quiz.js"));
require(js("gen-exam1.js")); require(js("gen-exam2.js")); require(js("gen-final.js")); require(js("gen-final2.js"));

const RUNS = +process.argv[2] || 200;
const decode = s => s.replace(/&lt;/g, "<").replace(/&gt;/g, ">").replace(/&amp;/g, "&");
function segments(html) {
  const out = [], re = /\$\$([\s\S]*?)\$\$|\\\(([\s\S]*?)\\\)/g;
  let m;
  while ((m = re.exec(html))) out.push({ tex: decode(m[1] !== undefined ? m[1] : m[2]), display: m[1] !== undefined });
  return out;
}
let bad = 0;
for (const id of QZ.ORDER) {
  const seen = new Set();
  for (let r = 0; r < RUNS; r++) {
    let p; for (let t = 0; t < 20 && !p; t++) p = QZ.TOPICS[id].gen(QZ.R);
    if (!p) continue;
    const html = [p.q, p.sol || "", ...(p.choices || []), ...((p.fields || []).map(f => f.label))].join(" ");
    for (const sg of segments(html)) {
      try { katex.renderToString(sg.tex, { displayMode: sg.display, throwOnError: true, strict: (code, msg) => { const key = id + code; if (!seen.has(key)) { seen.add(key); bad++; console.log(`✗ ${id}: strict ${code}: ${msg.slice(0, 100)}\n   ${sg.tex.slice(0, 160)}`); } return "ignore"; } }); }
      catch (e) {
        const key = e.message.slice(0, 80);
        if (!seen.has(key)) { seen.add(key); bad++; console.log(`✗ ${id}: ${e.message.slice(0, 140)}\n   ${sg.tex.slice(0, 160)}`); }
      }
    }
  }
}
console.log(bad ? `\n${bad} distinct LaTeX problem(s)` : "all generated LaTeX renders");
process.exit(bad ? 1 : 0);
