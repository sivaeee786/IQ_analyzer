// ── 2-FSK deviation measurement (no bit decoding) ────────────────────────────
// Kept byte-identical between index.html (between the FSK-CORE markers) and
// fsk_measure_core.js (used by the Node test, test_fsk_measure.js).
//
// Method, on the instantaneous frequency f[n] = d(phase)/dt of each burst,
// taken after an IQ low-pass at the signal's own bandwidth (automatic:
// 1.1 x the signal's -30 dB edge, or `filterHz`, 0 = off) - like an
// analyser's measurement filter, it keeps the out-of-band noise of a wide
// capture out of the frequency reading:
//  1. Bursts = where the smoothed power is `gateDb` above the noise floor
//     (10th percentile of the smoothed power - works with AGC'd receiver
//     captures whose bursts differ in level; a capture with no gaps is taken
//     whole); the
//     first/last `edgeSym` symbols of each burst (power ramp, synthesiser
//     settling) are left out.
//  2. Symbol rate (or the user's value): the symbol-clock line in the
//     spectrum of |f - centre|, refined on the spacings of the crossings
//     through the centre (each a whole number of symbols).
//  3. Settled samples: the frequency stays within `flatPct` % of the tone
//     spacing for a whole symbol around the sample. Only runs of 2+ equal
//     symbols get there, so isolated symbols of a shaped (Gaussian) signal,
//     which never reach the full tone, do not pull the tones in.
//  4. Upper tone (mark) / lower tone (space) = median of the settled samples
//     above / below the centre (centre iterated as the midpoint of the two
//     tones). Carrier = midpoint, deviation = half the tone spacing.
function fskMeasure(I, Q, fs, opts) {
  opts = opts || {};
  const gateDb  = opts.gateDb  != null ? opts.gateDb  : 12;
  const flatPct = opts.flatPct != null ? opts.flatPct : 12;
  const edgeSym = opts.edgeSym != null ? opts.edgeSym : 4;
  const maxRunSym = opts.maxRunSym != null ? opts.maxRunSym : 10;   // flat longer than this = unmodulated carrier
  const n = I.length;
  if (n < 16) throw new Error('Too few samples for an FSK measurement.');

  // 2. burst gate on the smoothed power (0.5 ms window, at least 8 samples)
  const w = Math.max(8, Math.round(fs * 5e-4));
  const pw = new Float64Array(n);
  let acc = 0, peak = 0;
  for (let k = 0; k < n; k++) {
    acc += I[k] * I[k] + Q[k] * Q[k];
    if (k >= w) acc -= I[k - w] * I[k - w] + Q[k - w] * Q[k - w];
    const v = acc / Math.min(k + 1, w);
    pw[k] = v;                     // window ends at k: shift by w/2 below
    if (v > peak) peak = v;
  }
  const srt = Float64Array.from(pw).sort();
  const floor = srt[Math.floor(n * 0.1)];
  const continuous = peak < floor * Math.pow(10, (gateDb + 3) / 10);
  const thr = continuous ? -1 : floor * Math.pow(10, gateDb / 10);
  const bursts = [];
  let inB = false, s0 = 0;
  const half = Math.floor(w / 2);
  for (let k = 0; k <= n; k++) {
    const idx = Math.min(n - 1, k + half);
    const on = k < n && pw[idx] > thr;
    if (on && !inB) { inB = true; s0 = k; }
    // the smoothing spreads each edge by up to half a window: trim it back
    else if (!on && inB) { inB = false; if (k - s0 >= 2 * w) bursts.push([s0 + half, k - half]); }
  }
  // each burst trimmed to where it is within 10 dB of its own median level
  // (drops power ramps and low-level tails; per burst, so AGC'd captures with
  // bursts at different levels all work); pieces under 1 ms are dropped
  for (let i = bursts.length - 1; i >= 0; i--) {
    const [a, b] = bursts[i];
    const al = k => pw[Math.min(n - 1, k + half)];
    const v = []; for (let k = a; k < b; k++) v.push(al(k));
    v.sort((x, y) => x - y);
    const lvl = v[v.length >> 1] / 10;
    let a2 = a, b2 = b;
    while (a2 < b2 && al(a2) < lvl) a2++;
    while (b2 > a2 && al(b2 - 1) < lvl) b2--;
    if ((b2 - a2) / fs < 1e-3) bursts.splice(i, 1); else bursts[i] = [a2, b2];
  }
  if (!bursts.length) throw new Error('No signal found ' + gateDb + ' dB above the noise floor.');

  // IQ low-pass, then the instantaneous frequency (Hz) between samples k-1
  // and k, stored at k (only inside the bursts; NaN elsewhere)
  let filterHz = opts.filterHz;
  let obwHz = NaN;
  {
    // 99.5 % power bandwidth of the burst samples (one FFT, up to 2^18 points)
    const tot = bursts.reduce((s, [a, b]) => s + (b - a), 0);
    let N = 1; while (N < tot && N < (1 << 18)) N <<= 1;
    const re = new Float64Array(N), im = new Float64Array(N);
    let j = 0;
    for (const [a, b] of bursts) for (let k = a; k < b && j < N; k++, j++) { re[j] = I[k]; im[j] = Q[k]; }
    fft2(re, im);
    const P = new Float64Array(N); let pt = 0;
    for (let k = 0; k < N; k++) { P[k] = re[k] * re[k] + im[k] * im[k]; pt += P[k]; }
    // signal edge: the furthest point from 0 Hz where the smoothed spectrum
    // is above both (its peak - 30 dB) and (the noise floor + 6 dB); the
    // floor is the 20th percentile (out-of-band bins dominate a wide capture)
    const sm = Math.max(1, Math.round(N * 500 / fs));            // 500 Hz smoothing
    const S = new Float64Array(N);
    for (let k = 0; k < N; k++) { let v = 0; for (let t = -sm; t <= sm; t++) v += P[(k + t + N) % N]; S[k] = v; }
    const so = Float64Array.from(S).sort();
    let pk = 0; for (let k = 0; k < N; k++) pk = Math.max(pk, S[k]);
    const lim = Math.max(pk * 1e-3, so[Math.floor(N * 0.2)] * 4);
    let h = 0;
    for (let k = 1; k < N / 2; k++) if (S[k] > lim || S[N - k] > lim) h = k;
    obwHz = 2 * h * fs / N;
  }
  if (filterHz == null || filterHz < 0) filterHz = Math.min(0.45 * fs, 1.1 * obwHz / 2);    // one-sided cut-off
  let If = I, Qf = Q;
  if (filterHz > 0 && filterHz < 0.4 * fs) {
    // windowed-sinc low-pass, about 4 cut-off periods long, burst samples only
    const fc = filterHz / fs;
    const L = Math.min(801, 2 * Math.round(2 / fc) + 1), M = (L - 1) / 2;
    const h = new Float64Array(L); let hs = 0;
    for (let k = 0; k < L; k++) {
      const x = k - M;
      h[k] = (x === 0 ? 2 * fc : Math.sin(2 * Math.PI * fc * x) / (Math.PI * x)) *
             (0.42 - 0.5 * Math.cos(2 * Math.PI * k / (L - 1)) + 0.08 * Math.cos(4 * Math.PI * k / (L - 1)));
      hs += h[k];
    }
    If = new Float32Array(n); Qf = new Float32Array(n);
    for (const [a, b] of bursts) for (let k = a; k < b; k++) {
      let si = 0, sq = 0;
      for (let t = 0; t < L; t++) { const i = k - M + t; if (i >= a && i < b) { si += h[t] * I[i]; sq += h[t] * Q[i]; } }
      If[k] = si / hs; Qf[k] = sq / hs;
    }
    // the filter's own edge transient: keep M samples clear of each end
    for (let i = bursts.length - 1; i >= 0; i--) {
      const [a, b] = bursts[i];
      if (b - a > 2 * M + 64) bursts[i] = [a + M, b - M]; else bursts.splice(i, 1);
    }
    if (!bursts.length) throw new Error('Bursts too short for the IQ filter - set the filter wider or off.');
  } else filterHz = 0;
  const f = new Float32Array(n).fill(NaN);
  const k2pi = fs / (2 * Math.PI);
  for (const [a, b] of bursts) for (let k = a + 1; k < b; k++) {
    const re = If[k] * If[k - 1] + Qf[k] * Qf[k - 1];
    const im = Qf[k] * If[k - 1] - If[k] * Qf[k - 1];
    f[k] = Math.atan2(im, re) * k2pi;
  }

  // first guess of the centre and symbol rate from all burst samples
  const onIdx = [];
  for (const [a, b] of bursts) for (let k = a + 1; k < b; k++) onIdx.push(k);
  const fOn = Float32Array.from(onIdx, k => f[k]);
  let centre = median(fOn);
  for (let it = 0; it < 8; it++) {
    let sh = 0, nh = 0, sl = 0, nl = 0;
    for (const v of fOn) { if (v > centre) { sh += v; nh++; } else { sl += v; nl++; } }
    if (!nh || !nl) break;
    centre = (sh / nh + sl / nl) / 2;
  }

  // symbol rate: crossing spacings, all whole multiples of one symbol
  let rate = opts.symbolRate > 0 ? opts.symbolRate : 0, rateSource = 'entered';
  if (!rate) {
    const gaps = [];
    // Schmitt trigger at +-10 % of the 10..90 % frequency spread: a crossing
    // counts only once the frequency has gone well over to the other side, so
    // noise chatter at a transition is one crossing; its time is where it
    // passed the centre.
    const s9 = Float32Array.from(fOn).sort();
    const hyst = 0.1 * (s9[Math.floor(s9.length * 0.9)] - s9[Math.floor(s9.length * 0.1)]);
    for (const [a, b] of bursts) {
      let state = 0, lastCross = -1, prev = -1;
      for (let k = a + 1; k < b; k++) {
        const v = f[k] - centre, u = f[k - 1] - centre;
        if ((u <= 0) !== (v <= 0)) lastCross = k - 1 + u / (u - v);   // centre crossing, interpolated
        const ns = v > hyst ? 1 : (v < -hyst ? -1 : state);
        if (state && ns !== state && lastCross >= 0) {
          if (prev >= 0) gaps.push(lastCross - prev);
          prev = lastCross;
        }
        state = ns;
      }
    }
    gaps.sort((x, y) => x - y);
    // one symbol, first guess: the symbol-clock line. |f - centre| dips at
    // every symbol boundary where the tone changes, so its spectrum has a
    // line at the symbol rate - robust against noise and pulse shaping,
    // where counting short crossing gaps is not.
    const clk = symbolClock();          // [samples per symbol, line clear of its floor?]
    let T = clk[0];
    if (!clk[1]) {
      // no clear clock line (tones switching in one sample, no transition
      // shape): the shortest crossing spacing that repeats (at least 5 % of
      // the spacings within +-20 % of it)
      for (let i = 0, j = 0; i < gaps.length; i++) {
        while (j < gaps.length && gaps[j] <= gaps[i] * 1.4) j++;
        if (gaps[i] >= 2 && j - i >= 0.05 * gaps.length) { T = gaps[i] * 1.2; break; }
      }
    }
    // refine on the crossing spacings that clearly are whole symbols (the
    // clock line's resolution is coarse on short captures); kept only if it
    // stays within 3 % of the clock line
    const T0 = T;
    for (let it = 0; it < 6; it++) {
      let sg = 0, sn = 0;
      for (const g of gaps) { const m = Math.round(g / T); if (m >= 1 && m <= 40 && Math.abs(g / T - m) < 0.2) { sg += g; sn += m; } }
      if (sn > 20) T = sg / sn;
    }
    if (clk[1] && Math.abs(T / T0 - 1) > 0.03) T = T0;
    rate = fs / T; rateSource = 'estimated';
  }
  const sps = fs / rate;

  // 3. settled samples: max - min of f over one symbol around the sample is
  //    small (monotonic-deque sliding window)
  const hw = Math.max(1, Math.round(sps / 2));
  const edge = Math.round(edgeSym * sps);
  const settled = new Uint8Array(n);
  let spread = 0;
  { // tone spacing first guess: 10..90 % of the burst frequencies
    const s = Float32Array.from(fOn).sort();
    spread = s[Math.floor(s.length * 0.9)] - s[Math.floor(s.length * 0.1)];
  }
  const tol = Math.max(1, spread * flatPct / 100);
  for (const [a, b] of bursts) {
    const lo = a + edge + hw, hi = b - edge - hw;
    if (hi <= lo) continue;
    const mx = [], mn = [];            // deques of indices
    let mxh = 0, mnh = 0;
    for (let k = lo - hw; k < hi + hw; k++) {
      while (mx.length > mxh && f[mx[mx.length - 1]] <= f[k]) mx.pop();
      mx.push(k);
      while (mn.length > mnh && f[mn[mn.length - 1]] >= f[k]) mn.pop();
      mn.push(k);
      const c = k - hw;                // window [c-hw, c+hw] is complete
      if (c < lo) continue;
      while (mx[mxh] < c - hw) mxh++;
      while (mn[mnh] < c - hw) mnh++;
      if (f[mx[mxh]] - f[mn[mnh]] <= tol) settled[c] = 1;
    }
  }

  // unmodulated carrier: settled for longer than maxRunSym symbols - not an
  // FSK tone (data runs are short), measured separately as a carrier reading
  const unmod = [];
  {
    const lim = Math.round(maxRunSym * sps);
    let k = 0;
    while (k < n) {
      if (!settled[k]) { k++; continue; }
      let j = k; while (j < n && settled[j]) j++;
      if (j - k > lim) {
        let sm = 0; for (let i = k; i < j; i++) sm += f[i];
        unmod.push({ start: k, end: j, t0: k / fs, dur: (j - k) / fs, freq: sm / (j - k) });
        for (let i = k; i < j; i++) settled[i] = 0;
      }
      k = j;
    }
  }

  // 4. tones = medians of the settled samples on each side; iterate the centre
  function tonesFrom(sel) {
    let c = centre, up = null, dn = null;
    for (let it = 0; it < 8; it++) {
      const a = [], b = [];
      for (const k of sel) { if (f[k] > c) a.push(f[k]); else b.push(f[k]); }
      if (!a.length || !b.length) return null;
      up = median(Float32Array.from(a)); dn = median(Float32Array.from(b));
      const nc = (up + dn) / 2;
      if (Math.abs(nc - c) < 0.01) { c = nc; break; }
      c = nc;
    }
    const a = [], b = [];
    for (const k of sel) { if (f[k] > c) a.push(f[k] - up); else b.push(f[k] - dn); }
    return { up, dn, centre: c, nUp: a.length, nDn: b.length, sdUp: rms(a), sdDn: rms(b) };
  }
  const selAll = [];
  for (let k = 0; k < n; k++) if (settled[k]) selAll.push(k);
  const tot = tonesFrom(selAll);
  if (!tot) throw new Error('No settled tone found on one side - is this a 2-FSK signal? Try a larger flatness tolerance.');

  // peak frequency excursion, 99.5 % of the burst samples away from the edges
  // (frequency averaged over a quarter symbol, so single noisy samples do not count)
  const q = Math.max(1, Math.round(sps / 4));
  const exc = [];
  for (const [a, b] of bursts) for (let k = a + edge + q; k < b - edge; k++) {
    let v = 0; for (let j = 0; j < q; j++) v += f[k - j];
    exc.push(Math.abs(v / q - tot.centre));
  }
  exc.sort((x, y) => x - y);
  const peakDev = exc.length ? exc[Math.floor(exc.length * 0.995)] : NaN;
  let msum = 0; for (const v of exc) msum += v * v;
  const rmsDev = exc.length ? Math.sqrt(msum / exc.length) : NaN;

  const perBurst = bursts.map(([a, b]) => {
    const sel = [];
    for (let k = a; k < b; k++) if (settled[k]) sel.push(k);
    const r = sel.length > 20 ? tonesFrom(sel) : null;
    return { start: a, end: b, t0: a / fs, dur: (b - a) / fs,
             centre: r ? r.centre : NaN, up: r ? r.up : NaN, dn: r ? r.dn : NaN,
             dev: r ? (r.up - r.dn) / 2 : NaN, nSettled: sel.length };
  });

  return {
    fs, symbolRate: rate, rateSource, sps, bursts: perBurst, f, settled,
    centre: tot.centre, up: tot.up, dn: tot.dn, dev: (tot.up - tot.dn) / 2,
    sdUp: tot.sdUp, sdDn: tot.sdDn, nUp: tot.nUp, nDn: tot.nDn,
    peakDev, rmsDev, modIndex: (tot.up - tot.dn) / rate, tolHz: tol,
    nOn: onIdx.length, gateDb, flatPct, edgeSym, continuous, unmod, maxRunSym, filterHz, obwHz,
  };

  function symbolClock() {
    const seg = [];
    for (const [a, b] of bursts) {
      const g = Math.round(fs * 5e-4), lo = a + g, hi = b - g;
      if (hi - lo < 64) continue;
      let m = 0; for (let k = lo; k < hi; k++) m += Math.abs(f[k] - centre); m /= (hi - lo);
      for (let k = lo; k < hi; k++) seg.push(Math.abs(f[k] - centre) - m);
    }
    let N = 1; while (N < seg.length && N < (1 << 19)) N <<= 1;
    const re = new Float64Array(N), im = new Float64Array(N);
    for (let k = 0; k < Math.min(N, seg.length); k++) re[k] = seg[k];
    fft2(re, im);
    const kLo = Math.max(2, Math.floor(N / 400)), kHi = Math.floor(N / 2.5);   // 2.5 .. 400 samples per symbol
    const m = k => Math.sqrt(re[k] * re[k] + im[k] * im[k]);
    // the line and its harmonics can be equally strong (sharp transitions):
    // take the lowest local peak at least half as strong as the strongest
    // that also stands well clear of its neighbourhood
    let bv = 0;
    for (let k = kLo; k <= kHi; k++) bv = Math.max(bv, m(k));
    const nb = Math.max(4, Math.round(N / 4000));
    let best = -1;
    for (let k = kLo + 1; k < kHi && best < 0; k++) {
      const v = m(k);
      if (v < 0.5 * bv || v < m(k - 1) || v < m(k + 1)) continue;
      let floor = 0, cnt = 0;
      for (let j = k - 10 * nb; j <= k + 10 * nb; j++) if (j >= kLo && Math.abs(j - k) > nb) { floor += m(j); cnt++; }
      if (cnt && v > 4 * floor / cnt) best = k;
    }
    let clear = best >= 0;
    if (best < 0) for (let k = kLo; k <= kHi; k++) if (m(k) === bv) { best = k; break; }
    const y0 = m(best - 1), y1 = m(best), y2 = m(best + 1);
    const d = (y0 - y2) / (2 * (y0 - 2 * y1 + y2) || 1);
    return [N / (best + (Math.abs(d) < 1 ? d : 0)), clear];   // samples per symbol
  }
  function fft2(re, im) {             // in-place radix-2
    const N = re.length;
    for (let i = 1, j = 0; i < N; i++) {
      let bit = N >> 1; for (; j & bit; bit >>= 1) j ^= bit; j ^= bit;
      if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
    }
    for (let len = 2; len <= N; len <<= 1) {
      const ang = -2 * Math.PI / len, wr = Math.cos(ang), wi = Math.sin(ang);
      for (let i = 0; i < N; i += len) {
        let cr = 1, ci = 0;
        for (let j = 0; j < len / 2; j++) {
          const a = i + j, b = a + len / 2;
          const tr = re[b] * cr - im[b] * ci, ti = re[b] * ci + im[b] * cr;
          re[b] = re[a] - tr; im[b] = im[a] - ti; re[a] += tr; im[a] += ti;
          const nr = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = nr;
        }
      }
    }
  }
  function median(a) {
    const s = Float32Array.from(a).sort();
    const m = s.length >> 1;
    return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
  }
  function rms(a) { let s = 0; for (const v of a) s += v * v; return a.length ? Math.sqrt(s / a.length) : NaN; }
}
if (typeof module !== 'undefined') module.exports = { fskMeasure };
