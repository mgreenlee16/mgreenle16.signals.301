/*
 * scope.js — the official "AAE 301 Learning Objectives and Exam Scope" (Chapters 1–6), word for word,
 * with the lesson section and the problem generators that practise each objective.
 * Used by exams/final.html (objective map + chapter-balanced practice final), exams/final-practice.html
 * and practice.html. tests/validate.js checks that every objective has at least one existing generator.
 */
(function (root) {
  "use strict";
  const L = (slug, anchor) => `lessons/${slug}.html${anchor ? "#" + anchor : ""}`;
  const SCOPE = [
    { ch: 1, title: "Mathematical Preparation", sections: [
      { name: "Complex Numbers", items: [
        ["Perform arithmetic with complex numbers, including addition, subtraction, multiplication, division, powers, and roots.", L("complex", "arith"), ["cx-arith", "cx-power", "cx-roots"]],
        ["Represent and interpret complex numbers geometrically in the complex plane.", L("complex", "polar"), ["cx-geom", "cx-polar", "cx-sinusoid"]],
        ["Determine the complex conjugate, magnitude (modulus), and argument (angle) of a complex number.", L("complex", "arith"), ["cx-arith", "cx-polar", "cx-geom"]],
        ["Use Euler’s formula to convert between complex exponentials and trigonometric functions.", L("complex", "polar"), ["cx-euler", "cx-sinusoid"]],
        ["Convert between rectangular and polar forms and use polar form to perform operations with complex numbers.", L("complex", "powers"), ["cx-polar", "cx-power"]],
        ["Determine the roots of unity and represent them on the unit circle.", L("complex", "roots"), ["cx-roots", "cx-geom"]],
      ] },
      { name: "Linear Spaces and Inner Products", items: [
        ["State the defining properties of a linear space and determine whether a given set with specified operations forms a linear space.", L("inner-products", "spaces"), ["ip-space"]],
        ["Determine whether a set of vectors or functions is linearly independent.", L("inner-products", "spaces"), ["ip-space"]],
        ["Compute inner products for finite-dimensional vectors and for functions.", L("inner-products", "ip"), ["ip-vec", "ip-func"]],
        ["Use an inner product to compute norms and distances.", L("inner-products", "ip"), ["ip-vec", "ip-func"]],
        ["Determine whether a set of vectors or functions is orthogonal or orthonormal.", L("inner-products", "cs"), ["ip-ortho", "ip-vec", "ip-func"]],
      ] },
      { name: "Orthogonal Expansions and Approximation", items: [
        ["Determine the coefficients of a function’s expansion in an orthogonal or orthonormal basis.", L("inner-products", "expand"), ["ip-expand"]],
        ["Apply Parseval’s equality to relate the norm of a function to the coefficients of its expansion.", L("inner-products", "expand"), ["ip-expand", "fs-identity"]],
        ["Approximate a function using a finite subset of basis functions and quantify the resulting approximation error.", L("inner-products", "best"), ["ip-expand", "fs-trunc"]],
      ] },
    ] },
    { ch: 2, title: "Fourier Series", sections: [
      { name: "Fourier-Series Representation", items: [
        ["Define the space \\(L^2\\) and determine whether a given function belongs to \\(L^2\\) on a specified interval.", L("inner-products", "func"), ["ip-space", "fs-concepts"]],
        ["Determine the period, frequency, and fundamental frequency of a periodic function or Fourier series.", L("fourier-series", "periodic"), ["fs-period"]],
        ["Calculate the Fourier-series coefficients \\(a_k\\) using integrals and construct the corresponding Fourier-series expansion.", L("fourier-series", "series"), ["fs-wave", "fs-piecewise"]],
        ["Express a Fourier series in cosine-and-sine form and determine the relationship between the coefficients \\((\\alpha_k, \\beta_k)\\) and \\(a_k\\).", L("fourier-series", "forms"), ["fs-wave", "fs-trig", "fs-harmonic", "fs-expsum"]],
        ["Express a Fourier series in harmonic form in terms of \\(\\gamma_k\\) and relate this representation to other forms of the Fourier series.", L("fourier-series", "forms"), ["fs-harmonic"]],
      ] },
      { name: "Properties and Efficient Computation", items: [
        ["Use properties of real-valued functions to determine relationships among their Fourier-series coefficients.", L("fourier-series", "forms"), ["fs-harmonic", "fs-props", "fs-concepts"]],
        ["Use even or odd symmetry to simplify the calculation of Fourier-series coefficients.", L("fourier-series", "series"), ["fs-concepts", "fs-wave"]],
        ["Derive the Fourier series of a new function from the Fourier series of a known function.", L("fourier-series", "props"), ["fs-props"]],
        ["Determine the Fourier series of a derivative from a known Fourier series, when the appropriate conditions are satisfied.", L("fourier-series", "props"), ["fs-props"]],
      ] },
      { name: "Spectral Interpretation and Parseval’s Equality", items: [
        ["Determine and interpret the spectrum of a periodic function from its Fourier-series coefficients.", L("fourier-series", "parseval"), ["fs-trig", "fs-identity"]],
        ["Determine and interpret the power spectrum of a periodic function.", L("fourier-series", "parseval"), ["fs-identity"]],
        ["Apply Parseval’s equality to relate the mean-square value or norm of a periodic function to its Fourier-series coefficients.", L("fourier-series", "parseval"), ["fs-identity", "fs-trunc", "fs-expsum"]],
        ["Explain the relationship between a periodic function and a function defined over a limited interval, including periodic extension.", L("fourier-series", "window"), ["fs-concepts"]],
      ] },
      { name: "Approximation, Truncation, and Convergence", items: [
        ["Approximate a function using a finite number of terms from its Fourier series.", L("fourier-series", "trunc"), ["fs-trunc"]],
        ["Calculate or characterize the error introduced by truncating a Fourier series.", L("fourier-series", "trunc"), ["fs-trunc", "fs-expsum"]],
        ["Describe the Gibbs phenomenon qualitatively, including where it occurs and what happens as additional Fourier-series terms are included.", L("fourier-series", "trunc"), ["fs-concepts"]],
      ] },
    ] },
    { ch: 3, title: "Discrete Fourier Transform", sections: [
      { name: "Sampling and Discrete Representation", items: [
        ["Construct and evaluate a trigonometric polynomial.", L("dft", "sampling"), ["dft-ifft", "fs-trig"]],
        ["Explain uniform sampling of a periodic function and relate sampled values to Fourier-series coefficients.", L("dft", "sampling"), ["dft-ifft", "dft-data"]],
      ] },
      { name: "Discrete Fourier Transform and Inverse DFT", items: [
        ["Apply the Discrete Fourier Transform (DFT) to convert a sequence of sampled values into frequency-domain coefficients.", L("dft", "matrix"), ["dft-matrix", "dft-data"]],
        ["Apply the inverse DFT to reconstruct sampled values from their frequency-domain coefficients.", L("dft", "matrix"), ["dft-ifft", "dft-matrix"]],
      ] },
      { name: "Fast Fourier Transform and Computational Efficiency", items: [
        ["Explain the purpose of the Fast Fourier Transform (FFT) and its relationship to the DFT.", L("dft", "fft"), ["dft-freq"]],
        ["Compare the computational complexity of direct DFT calculation with FFT calculation.", L("dft", "fft"), ["dft-freq"]],
      ] },
      { name: "Spectral Analysis of Sampled Signals", items: [
        ["Use sampled data and the DFT or FFT to calculate a discrete frequency spectrum.", L("dft", "spectral"), ["dft-data", "dft-freq"]],
        ["Interpret FFT output by identifying the frequencies and relative strengths of signal components.", L("dft", "spectral"), ["dft-freq", "dft-data"]],
      ] },
    ] },
    { ch: 4, title: "Laplace Transform", sections: [
      { name: "Definition and Properties of Laplace Transform", items: [
        ["Calculate the Laplace Transform for a given function and specify the corresponding domain.", L("laplace", "def"), ["lp-pairs", "lp-piecewise", "lp-window"]],
        ["Use the following properties for understanding and simplifying Laplace transforms: linearity, scaling by exponential function, convolution, differentiation, integral, time shifting.", L("laplace", "table"), ["lp-props", "lp-piecewise", "lp-trigconv", "lp-window"]],
        ["Understand and use the definition of convolution and its physical meanings.", L("laplace", "conv"), ["lp-trigconv", "tf-lti"]],
        ["Use the various properties of delta Dirac function.", L("laplace", "delay"), ["lp-trigconv", "lp-props", "pf-proper"]],
      ] },
      { name: "Inverse Laplace Transform", items: [
        ["Carry out partial fraction expansion for proper rational functions.", L("inverse-laplace", "coverup"), ["pf-real", "pf-complex", "pf-repeated", "pf-proper"]],
        ["Do Inverse Laplace Transform using the partial fraction expansion.", L("inverse-laplace", "complex"), ["pf-delay", "pf-complex", "pf-repeated", "pf-delaysplit"]],
        ["Identify zeros and poles for a given rational function.", L("inverse-laplace", "rational"), ["tf-polezero", "pf-poletype"]],
        ["Specify the type of time-domain functions for poles or pairs of poles.", L("inverse-laplace", "rational"), ["pf-poletype"]],
      ] },
      { name: "Transfer Functions", items: [
        ["Understand the definition of linear and time invariant (LTI) systems.", L("transfer-functions", "tf"), ["tf-lti"]],
        ["Calculate the transfer function from the impulse response.", L("transfer-functions", "tf"), ["tf-io", "tf-response"]],
        ["Calculate the transfer function from given differential equation characterizing the LTI system.", L("transfer-functions", "ode"), ["tf-ode", "tf-intinput"]],
        ["Calculate the input or output or the transfer functions for LTI systems.", L("transfer-functions", "tf"), ["tf-io", "tf-coupled"]],
      ] },
      { name: "Solving Differential Equations", items: [
        ["Carry out Laplace Transform for differential equations.", L("inverse-laplace", "ode"), ["pf-ode", "tf-everything"]],
        ["Solving differential equations in the Laplace domain (s-domain) and transform the solution back to the time domain.", L("inverse-laplace", "ode"), ["pf-ode", "tf-everything"]],
        ["Identify and incorporate initial conditions of differential equations.", L("inverse-laplace", "ode"), ["pf-ode"]],
      ] },
      { name: "Applications of Laplace Transform", items: [
        ["Analyze RLC electric circuits and identify the transfer functions.", L("transfer-functions", "rlc"), ["tf-circuit"]],
        ["Analyze mass-spring-damper mechanical systems and identify the transfer functions.", L("transfer-functions", "msd"), ["tf-msd", "tf-msd-id", "tf-suspension"]],
        ["Employ the Final Value Theorem to find the asymptotic value of function when time tends to infinity.", L("transfer-functions", "fvt"), ["tf-fvt", "tf-stability", "tf-intinput"]],
      ] },
      { name: "Block Diagrams (confirmed by the course; not worded in the PDF)", extra: true, items: [
        ["Reduce series, parallel and feedback connections to one transfer function, \\(G/(1 \\pm GH)\\).", L("transfer-functions", "block"), ["bd-basic"]],
        ["Reduce nested loops and diagrams with a second (disturbance) input.", L("transfer-functions", "block"), ["bd-loops"]],
        ["Read an integrator block diagram as a state-space model \\((A, B, C, D)\\) and transfer function.", L("transfer-functions", "block"), ["bd-integrator"]],
      ] },
    ] },
    { ch: 5, title: "State Space", sections: [
      { name: "Exponential Function of Matrices", items: [
        ["Know the definition of exponential matrix \\(e^{At}\\).", L("state-space", "exp"), ["ss-series"]],
        ["Know the Laplace transform of \\(e^{At}\\).", L("state-space", "exp"), ["ss-series", "ss-expm"]],
        ["Use the Laplace transform to evaluate \\(e^{At}\\).", L("state-space", "exp"), ["ss-expm", "ss-expc", "ss-rot"]],
        ["Understand the relationship between the poles of the Laplace transform of \\(e^{At}\\) and the eigenvalues of \\(A\\).", L("state-space", "eig"), ["ss-exp", "ss-similar"]],
      ] },
      { name: "Matrix Differential Equation", items: [
        ["Know the definition of matrix differential equation.", L("state-space", "model"), ["ss-exp", "ss-forced"]],
        ["Use Laplace transform to solve matrix differential equations.", L("state-space", "exp"), ["ss-forced", "ss-exp"]],
        ["Convert linear differential equations to the matrix form.", L("state-space", "real"), ["ss-realize", "ss-twomass"]],
      ] },
      { name: "State Space", items: [
        ["Understand the meaning of state.", L("state-space", "model"), ["ss-similar"]],
        ["Represent a LTI system using the state space and parameters \\(A, B, C, D\\).", L("state-space", "model"), ["ss-tf", "ss-realize"]],
        ["Describe the LTI system using the state equation and output equation.", L("state-space", "model"), ["ss-forced", "ss-tf"]],
        ["Derive the solutions of the state equation and output equation, using Laplace transform.", L("state-space", "exp"), ["ss-forced"]],
        ["Represent differential equations in the state space form.", L("state-space", "real"), ["ss-realize", "ss-twomass"]],
      ] },
      { name: "Transfer Function", items: [
        ["Derive the transfer function from given state space representation.", L("state-space", "tf"), ["ss-tf"]],
        ["Realize state space for a given transfer function.", L("state-space", "real"), ["ss-realize", "rv-realize", "ss-proper"]],
        ["Realize the minimum state space for a given transfer function.", L("state-space", "minimal"), ["ss-minimal", "tf-intinput"]],
        ["Know that state space realization is not unique.", L("state-space", "minimal"), ["ss-similar"]],
      ] },
    ] },
    { ch: 6, title: "Mass-Spring-Damper System", sections: [
      { name: "2nd Order Matrix Differential Equation", items: [
        ["Establish the differential equation for mechanical systems", L("msd", "build"), ["msd-build"]],
        ["Write down the transfer function and state space representation", L("msd", "ss"), ["msd-tf", "msd-ss", "msd-single"]],
      ] },
      { name: "System Stability", items: [
        ["Know the definitions of (strictly) positive definite matrices", L("msd", "pos"), ["msd-pos"]],
        ["Determine the matrix definiteness using the Sylvester’s criterion.", L("msd", "pos"), ["msd-pos"]],
        ["Link the matrix definiteness and system stability.", L("msd", "thm"), ["msd-thm10", "msd-det", "msd-single"]],
      ] },
      { name: "Steady State Response", items: [
        ["Calculate frequency response from transfer function.", L("msd", "steady"), ["fr-ssg", "fr-steady", "fr-bode", "fr-asym", "fr-second", "rv-bode-read"]],
        ["Calculate steady state response of output given sinusoidal inputs (including constants).", L("msd", "steady"), ["fr-steady", "rv-msd-sin", "msd-final"]],
      ] },
      { name: "Frequency Response and Bode Plots (confirmed by the course; not worded in the PDF)", extra: true, items: [
        ["Sketch and read magnitude (dB) and phase Bode plots from corner frequencies and slopes.", L("bode", "bode"), ["fr-bode", "fr-asym", "rv-bode-read"]],
        ["Find the natural frequency, damping ratio, resonance frequency and peak gain of a second-order system.", L("bode", "res"), ["fr-second", "rv-bode-read"]],
        ["Decide BIBO stability and compute G(iω) from a state-space model or from measured steady-state data.", L("bode", "bibo"), ["fr-bibo", "fr-ssg", "fr-estimate"]],
        ["From the filtering chapter: the RC low-pass frequency response (cutoff, gain, phase), |G(iω)| and phase of a given filter, and the steady state of a signal passed through it.", L("filters", "rc"), ["flt-rc", "flt-allpass", "fr-steady"]],
      ] },
    ] },
  ];
  // topics per chapter (for the chapter-balanced practice final), and the full Final pool
  const byChapter = {};
  SCOPE.forEach(c => { const s = new Set(); c.sections.forEach(sec => sec.items.forEach(it => it[2].forEach(t => s.add(t)))); byChapter[c.ch] = [...s]; });
  // a 2-hour final: every chapter appears; the weights follow the two posted practice finals
  const BLUEPRINT = [
    { label: "Chapter 1 · Mathematical preparation", topics: byChapter[1], n: 1 },
    { label: "Chapter 2 · Fourier series", topics: byChapter[2], n: 2 },
    { label: "Chapter 3 · DFT", topics: byChapter[3], n: 1 },
    { label: "Chapter 4 · Laplace transform", topics: byChapter[4], n: 3 },
    { label: "Chapter 5 · State space", topics: byChapter[5], n: 2 },
    { label: "Chapter 6 · Mass–spring–damper", topics: byChapter[6], n: 2 },
  ];
  const all = [...new Set(Object.values(byChapter).flat())];
  root.SCOPE = { chapters: SCOPE, byChapter, all, BLUEPRINT };
  if (typeof module !== "undefined") module.exports = root.SCOPE;
})(typeof window !== "undefined" ? window : globalThis);
