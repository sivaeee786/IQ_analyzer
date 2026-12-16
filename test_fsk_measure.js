// Node test of the FSK deviation measurement: node test_fsk_measure.js [capture.f32 fs ...]
// Synthetic signals with known answers, then any real captures given
// (interleaved float32 I/Q files, each followed by its sample rate).
const fs_ = require('fs');
const { fskMeasure } = require('./fsk_measure_core.js');

let fails = 0;
function check(ok, msg) { console.log((ok ? '  ok   ' : '  FAIL ') + msg); if (!ok) fails++; }

// deterministic PRNG + Gaussian noise
let seed = 12345;
function rnd() { seed = (seed * 1103515245 + 12345) & 0x7fffffff; return seed / 0x7fffffff; }
function gauss() { return Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(2 * Math.PI * rnd()); }

// Bursts of random bits, continuous phase. bt > 0 = Gaussian pulse shaping with that BT.
function synth({ fs = 192000, rate = 19200, dev = 4300, cfo = 0, bt = 0, snrDb = 60, bursts = 4, bits = 300 }) {
  const sps = fs / rate, gapN = Math.round(fs * 0.01);
  // Gaussian filter taps over +-2 symbols
  let taps = [1];
  if (bt > 0) {
    const sig = Math.sqrt(Math.log(2)) / (2 * Math.PI * bt) * sps;
    const L = Math.round(2 * sps); taps = [];
    for (let k = -L; k <= L; k++) taps.push(Math.exp(-k * k / (2 * sig * sig)));
    const s = taps.reduce((a, b) => a + b, 0); taps = taps.map(v => v / s);
  }
  const I = [], Q = [];
  const nAmp = Math.pow(10, -snrDb / 20) / Math.SQRT2;
  for (let b = 0; b < bursts; b++) {
    for (let k = 0; k < gapN; k++) { I.push(nAmp * gauss()); Q.push(nAmp * gauss()); }
    const nrz = [];
    for (let k = 0; k < bits; k++) { const v = rnd() > 0.5 ? 1 : -1; for (let j = 0; j < Math.round(sps); j++) nrz.push(v); }
    const sh = nrz.map((_, k) => { let s = 0; for (let j = 0; j < taps.length; j++) { const i = k - j + (taps.length >> 1); s += taps[j] * (nrz[Math.min(Math.max(i, 0), nrz.length - 1)]); } return s; });
    let ph = 0;
    for (let k = 0; k < sh.length; k++) {
      ph += 2 * Math.PI * (cfo + dev * sh[k]) / fs;
      I.push(Math.cos(ph) + nAmp * gauss()); Q.push(Math.sin(ph) + nAmp * gauss());
    }
  }
  return { I: Float32Array.from(I), Q: Float32Array.from(Q), fs };
}

function report(name, r) {
  console.log(`${name}: carrier ${r.centre.toFixed(0)} Hz, upper ${r.up.toFixed(0)}, lower ${r.dn.toFixed(0)}, ` +
    `deviation ${r.dev.toFixed(0)} Hz, peak ${r.peakDev.toFixed(0)}, symbol rate ${r.symbolRate.toFixed(1)} (${r.rateSource}), ` +
    `h ${r.modIndex.toFixed(3)}, filter +-${(r.filterHz/1e3).toFixed(1)} kHz (edge ${(r.obwHz/2e3).toFixed(1)}), ${r.bursts.length} bursts, settled ${r.nUp}/${r.nDn}`);
}

console.log('[synthetic]');
{
  const r = fskMeasure(...Object.values(synth({ dev: 4300 })).slice(0, 3));
  report('rect 4300', r);
  check(Math.abs(r.dev - 4300) < 40, 'plain 2-FSK: deviation 4300 within 40 Hz (' + r.dev.toFixed(0) + ')');
  check(Math.abs(r.symbolRate - 19200) < 100, 'symbol rate estimated 19200 within 100 (' + r.symbolRate.toFixed(1) + ')');
  check(Math.abs(r.centre) < 30, 'carrier 0 within 30 Hz');
  check(r.bursts.length === 4, '4 bursts found');
}
{
  const r = fskMeasure(...Object.values(synth({ dev: 3900, cfo: -250, bt: 0.3 })).slice(0, 3));
  report('gauss BT0.3 3900 cfo -250', r);
  check(Math.abs(r.dev - 3900) < 120, 'Gaussian BT 0.3: deviation 3900 within 120 Hz (' + r.dev.toFixed(0) + ') - isolated bits do not pull it in');
  check(Math.abs(r.centre + 250) < 40, 'carrier -250 within 40 Hz (' + r.centre.toFixed(0) + ')');
}
{
  const r = fskMeasure(...Object.values(synth({ dev: 3500, snrDb: 20 })).slice(0, 3));
  report('rect 3500 SNR 20 dB', r);
  check(Math.abs(r.dev - 3500) < 80, 'noisy (20 dB): deviation 3500 within 80 Hz (' + r.dev.toFixed(0) + ')');
}
{
  const s = synth({ dev: 4300, rate: 9600, fs: 96000 });
  const r = fskMeasure(s.I, s.Q, s.fs, { symbolRate: 9600 });
  report('rect 4300 at 9600 entered', r);
  check(Math.abs(r.dev - 4300) < 40 && r.rateSource === 'entered', 'entered symbol rate is used');
}

const args = process.argv.slice(2);
for (let i = 0; i + 1 < args.length; i += 2) {
  const buf = fs_.readFileSync(args[i]);
  const v = new Float32Array(buf.buffer, buf.byteOffset, buf.length / 4);
  const n = v.length / 2, I = new Float32Array(n), Q = new Float32Array(n);
  for (let k = 0; k < n; k++) { I[k] = v[2 * k]; Q[k] = v[2 * k + 1]; }
  const t0 = Date.now();
  const r = fskMeasure(I, Q, parseFloat(args[i + 1]));
  console.log(`[${args[i]}] ${n} samples, ${Date.now() - t0} ms`);
  report('  all bursts', r);
  for (const u of r.unmod) console.log(`    unmodulated carrier at ${(u.t0*1e3).toFixed(1)} ms for ${(u.dur*1e3).toFixed(2)} ms: ${u.freq.toFixed(0)} Hz`);
  for (const b of r.bursts) console.log(`    burst at ${(b.t0 * 1e3).toFixed(1)} ms, ${(b.dur * 1e3).toFixed(1)} ms: carrier ${b.centre.toFixed(0)}, deviation ${b.dev.toFixed(0)} Hz (${b.nSettled} settled)`);
}
console.log(fails ? `FAILED (${fails})` : 'ALL PASSED');
process.exit(fails ? 1 : 0);
