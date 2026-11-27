/* 음질 분석 엔진 — 지속 모음과 문장 녹음에서 임상 음향 지표를 계산합니다.
   CPPS, HNR, jitter, shimmer, LTAS slope/tilt를 구합니다.
   AVQI는 이 구현의 CPPS 척도가 Praat과 달라 공식에 넣으면 잘못된 값이 나오므로 계산하지 않습니다.
   Praat과 같은 원리로 구현했지만 세부 알고리즘이 달라 절대값은 Praat 결과와 차이가 날 수 있습니다.
   그래서 앱에서는 "내 기준선 대비 변화"를 주된 판단 기준으로 씁니다. */
(function (root) {
  'use strict';

  function fft(re, im) {
    const n = re.length;
    for (let i = 1, j = 0; i < n; i++) {
      let bit = n >> 1;
      for (; j & bit; bit >>= 1) j ^= bit;
      j ^= bit;
      if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
    }
    for (let len = 2; len <= n; len <<= 1) {
      const ang = -2 * Math.PI / len, wr = Math.cos(ang), wi = Math.sin(ang), h = len >> 1;
      for (let i = 0; i < n; i += len) {
        let cr = 1, ci = 0;
        for (let k = 0; k < h; k++) {
          const a = i + k, b = a + h;
          const tr = re[b] * cr - im[b] * ci, ti = re[b] * ci + im[b] * cr;
          re[b] = re[a] - tr; im[b] = im[a] - ti; re[a] += tr; im[a] += ti;
          const t = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = t;
        }
      }
    }
  }
  const hann = n => { const w = new Float64Array(n); for (let i = 0; i < n; i++) w[i] = 0.5 - 0.5 * Math.cos(2 * Math.PI * (i + 0.5) / n); return w; };
  const pow2 = n => { let p = 1; while (p < n) p <<= 1; return p; };
  const mean = a => a.reduce((s, v) => s + v, 0) / (a.length || 1);
  const median = a => { if (!a.length) return 0; const s = [...a].sort((x, y) => x - y); return s[s.length >> 1]; };
  const db = p => 10 * Math.log10(p + 1e-30);

  function decimate(x, sr, target) {
    const k = Math.max(1, Math.round(sr / target));
    if (k === 1) return { y: Float64Array.from(x), sr };
    const fc = 0.45 / k, M = 48, h = new Float64Array(2 * M + 1);
    let s = 0;
    for (let n = -M; n <= M; n++) {
      const w = 0.54 + 0.46 * Math.cos(Math.PI * n / M);
      h[n + M] = (n === 0 ? 2 * fc : Math.sin(2 * Math.PI * fc * n) / (Math.PI * n)) * w; s += h[n + M];
    }
    for (let i = 0; i < h.length; i++) h[i] /= s;
    const out = new Float64Array(Math.floor(x.length / k));
    for (let i = 0; i < out.length; i++) {
      let acc = 0; const c = i * k;
      for (let j = -M; j <= M; j++) { const idx = c + j; if (idx >= 0 && idx < x.length) acc += x[idx] * h[j + M]; }
      out[i] = acc;
    }
    return { y: out, sr: sr / k };
  }

  /* YIN 음높이 추정 (한 프레임) */
  function yin(x, off, sr, fmin, fmax) {
    const maxT = Math.min(Math.ceil(sr / fmin), 2047), minT = Math.floor(sr / fmax), W = maxT + 1;
    if (off + W + maxT >= x.length) return 0;
    const d = new Float64Array(maxT + 2);
    for (let t = 1; t <= maxT; t++) { let s = 0; for (let i = 0; i < W; i++) { const v = x[off + i] - x[off + i + t]; s += v * v; } d[t] = s; }
    let run = 0; d[0] = 1;
    for (let t = 1; t <= maxT; t++) { run += d[t]; d[t] = run ? d[t] * t / run : 1; }
    let tau = -1;
    for (let t = minT; t <= maxT; t++) if (d[t] < 0.2) { while (t + 1 <= maxT && d[t + 1] < d[t]) t++; tau = t; break; }
    if (tau < 0) { let m = minT; for (let t = minT; t <= maxT; t++) if (d[t] < d[m]) m = t; if (d[m] < 0.45) tau = m; }
    if (tau < 2) return 0;
    let b = tau;
    if (tau < maxT) { const a = d[tau - 1], c = d[tau + 1], m = d[tau], den = a + c - 2 * m; if (den > 0) b = tau + (a - c) / (2 * den); }
    return sr / b;
  }

  /* 프레임별 음높이와 에너지 → 유성음 구간 */
  function track(x, sr, fmin, fmax) {
    const dd = decimate(x, sr, 16000), y = dd.y, s = dd.sr, hop = Math.round(s * 0.01), L = Math.round(s * 0.04);
    const out = [];
    let peak = 0;
    for (let i = 0; i < y.length; i++) peak = Math.max(peak, Math.abs(y[i]));
    for (let off = 0; off + L * 2 < y.length; off += hop) {
      let e = 0; for (let i = 0; i < L; i++) e += y[off + i] * y[off + i];
      const rms = Math.sqrt(e / L), f = rms > peak * 0.03 ? yin(y, off, s, fmin, fmax) : 0;
      out.push({ t: off / s, f, rms });
    }
    return out;
  }

  /* 평활 켑스트럼 피크 돌출도 (CPPS), dB */
  function cpps(x, sr) {
    const d = decimate(x, sr, 10000), fs = d.sr, y = d.y;
    const a = Math.exp(-2 * Math.PI * 50 / fs);
    for (let i = y.length - 1; i > 0; i--) y[i] -= a * y[i - 1];
    const L = Math.round(fs * 0.04), N = pow2(L * 2), w = hann(L), hop = Math.max(1, Math.round(fs * 0.002));
    const qlo = Math.floor(fs / 330), qhi = Math.ceil(fs / 60), qt = Math.round(fs * 0.001), half = N >> 1;
    const frames = [];
    const re = new Float64Array(N), im = new Float64Array(N);
    for (let off = 0; off + L <= y.length; off += hop) {
      re.fill(0); im.fill(0);
      for (let i = 0; i < L; i++) re[i] = y[off + i] * w[i];
      fft(re, im);
      let top = -Infinity;
      for (let k = 0; k < N; k++) { re[k] = db(re[k] * re[k] + im[k] * im[k]); im[k] = 0; if (re[k] > top) top = re[k]; }
      for (let k = 0; k < N; k++) if (re[k] < top - 80) re[k] = top - 80;
      fft(re, im);
      const c = new Float64Array(half);
      for (let q = 0; q < half; q++) c[q] = db(re[q] * re[q] + im[q] * im[q]);
      frames.push(c);
    }
    if (frames.length < 5) return NaN;
    const tw = Math.max(1, Math.round(0.01 / 0.002)) >> 1, qw = Math.max(1, Math.round(fs * 0.00015));
    const vals = [];
    for (let f = tw; f < frames.length - tw; f++) {
      const sm = new Float64Array(half);
      for (let q = 0; q < half; q++) { let s = 0; for (let g = f - tw; g <= f + tw; g++) s += frames[g][q]; sm[q] = s / (2 * tw + 1); }
      const sq = new Float64Array(half);
      for (let q = 0; q < half; q++) { let s = 0, n = 0; for (let r = q - qw; r <= q + qw; r++) if (r >= 0 && r < half) { s += sm[r]; n++; } sq[q] = s / n; }
      let sx = 0, sy = 0, sxx = 0, sxy = 0, n = 0;
      for (let q = qt; q < half; q++) { sx += q; sy += sq[q]; sxx += q * q; sxy += q * sq[q]; n++; }
      const b = (n * sxy - sx * sy) / (n * sxx - sx * sx), a0 = (sy - b * sx) / n;
      let pk = qlo;
      for (let q = qlo; q <= Math.min(qhi, half - 1); q++) if (sq[q] > sq[pk]) pk = q;
      vals.push(sq[pk] - (a0 + b * pk));
    }
    return mean(vals);
  }

  /* 배음 대 잡음비 (자기상관법), dB */
  function hnr(x, sr, fmin, fmax) {
    const L = Math.round(sr * 4.5 / fmin), N = pow2(L * 2), w = hann(L), hop = Math.round(sr * 0.01);
    const wr = new Float64Array(N), wi = new Float64Array(N);
    for (let i = 0; i < L; i++) wr[i] = w[i];
    fft(wr, wi);
    for (let k = 0; k < N; k++) { wr[k] = wr[k] * wr[k] + wi[k] * wi[k]; wi[k] = 0; }
    fft(wr, wi);
    const rw = Float64Array.from(wr.subarray(0, L), v => v / wr[0]);
    const lo = Math.floor(sr / fmax), hi = Math.min(Math.ceil(sr / fmin), L - 1);
    const re = new Float64Array(N), im = new Float64Array(N), out = [];
    for (let off = 0; off + L <= x.length; off += hop) {
      re.fill(0); im.fill(0);
      let m = 0; for (let i = 0; i < L; i++) m += x[off + i]; m /= L;
      for (let i = 0; i < L; i++) re[i] = (x[off + i] - m) * w[i];
      fft(re, im);
      for (let k = 0; k < N; k++) { re[k] = re[k] * re[k] + im[k] * im[k]; im[k] = 0; }
      fft(re, im);
      const r0 = re[0]; if (r0 <= 0) continue;
      let best = 0;
      for (let t = lo; t <= hi; t++) { const r = re[t] / r0 / rw[t]; if (r > best && re[t] > re[t - 1] && re[t] >= re[t + 1]) best = r; }
      if (best > 0.1) { const r = Math.min(best, 0.99999); out.push(10 * Math.log10(r / (1 - r))); }
    }
    return out.length ? mean(out) : NaN;
  }

  /* 주기별 흔들림: jitter(주기), shimmer(진폭) */
  function perturbation(x, sr, f0) {
    let mx = 0, mn = 0; for (let i = 0; i < x.length; i++) { if (x[i] > mx) mx = x[i]; if (x[i] < mn) mn = x[i]; }
    const sgn = mx >= -mn ? 1 : -1, s = i => sgn * x[i];
    let T = sr / f0, p = 0;
    for (let i = 1; i < Math.min(x.length, Math.round(1.5 * T)); i++) if (s(i) > s(p)) p = i;
    const marks = [];
    const refine = i => { if (i <= 0 || i >= x.length - 1) return i; const a = s(i - 1), b = s(i), c = s(i + 1), den = a - 2 * b + c; return den < 0 ? i + 0.5 * (a - c) / den : i; };
    marks.push(refine(p));
    for (;;) {
      const lo = p + Math.round(0.75 * T), hi = p + Math.round(1.3 * T);
      if (hi >= x.length - 1) break;
      let q = lo; for (let i = lo; i <= hi; i++) if (s(i) > s(q)) q = i;
      const rq = refine(q);
      T = 0.8 * T + 0.2 * (rq - marks[marks.length - 1]);
      marks.push(rq); p = q;
    }
    const per = [], amp = [];
    for (let i = 1; i < marks.length; i++) {
      per.push((marks[i] - marks[i - 1]) / sr);
      let a = -Infinity, b = Infinity;
      for (let j = Math.floor(marks[i - 1]); j < Math.floor(marks[i]); j++) { if (x[j] > a) a = x[j]; if (x[j] < b) b = x[j]; }
      amp.push(a - b);
    }
    const mp = median(per);
    let jd = [], sd = [], sdb = [], ps = [], as = [];
    for (let i = 1; i < per.length; i++) {
      const r = per[i] / per[i - 1];
      if (r > 1.3 || r < 1 / 1.3 || per[i] > mp * 1.3 || per[i] < mp / 1.3) continue;
      jd.push(Math.abs(per[i] - per[i - 1])); ps.push(per[i]);
      sd.push(Math.abs(amp[i] - amp[i - 1])); as.push(amp[i]);
      if (amp[i] > 0 && amp[i - 1] > 0) sdb.push(Math.abs(20 * Math.log10(amp[i] / amp[i - 1])));
    }
    if (jd.length < 10) return { jitter: NaN, shimmer: NaN, shimmerDb: NaN, periods: jd.length };
    return { jitter: 100 * mean(jd) / mean(ps), shimmer: 100 * mean(sd) / mean(as), shimmerDb: mean(sdb), periods: jd.length };
  }

  /* 장시간 평균 스펙트럼 기울기 (slope, tilt), dB */
  function ltas(x, sr) {
    const N = 4096, w = hann(N), P = new Float64Array(N >> 1), re = new Float64Array(N), im = new Float64Array(N);
    let n = 0;
    for (let off = 0; off + N <= x.length; off += N >> 1) {
      re.fill(0); im.fill(0);
      for (let i = 0; i < N; i++) re[i] = x[off + i] * w[i];
      fft(re, im);
      for (let k = 0; k < N >> 1; k++) P[k] += re[k] * re[k] + im[k] * im[k];
      n++;
    }
    if (!n) return { slope: NaN, tilt: NaN };
    const df = sr / N, top = Math.min(10000, sr / 2 - df);
    const band = (arr, f1, f2) => { let s = 0, c = 0; for (let k = Math.ceil(f1 / df); k * df <= f2; k++) { s += arr[k]; c++; } return s / Math.max(c, 1); };
    const slope = db(band(P, 0, 1000)) > -300 ? db(band(P, 1000, top)) - db(band(P, 0, 1000)) : NaN;
    let sx = 0, sy = 0, sxx = 0, sxy = 0, c = 0;
    for (let k = Math.ceil(1 / df); k * df <= top; k++) { const f = k * df, v = db(P[k] / n); sx += f; sy += v; sxx += f * f; sxy += f * v; c++; }
    const b = (c * sxy - sx * sy) / (c * sxx - sx * sx), a = (sy - b * sx) / c;
    const T = new Float64Array(P.length); for (let k = 0; k < T.length; k++) T[k] = Math.pow(10, (a + b * k * df) / 10);
    const tilt = db(band(T, 0, 1000)) - db(band(T, 1000, top));
    return { slope, tilt: -tilt };
  }

  /* 녹음 품질: 잡음 대비 신호(SNR), 클리핑, 길이 */
  function quality(voice, noise, sr) {
    const rms = a => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * a[i]; return Math.sqrt(s / Math.max(a.length, 1)); };
    let clip = 0; for (let i = 0; i < voice.length; i++) if (Math.abs(voice[i]) > 0.98) clip++;
    const sv = rms(voice), sn = noise && noise.length ? rms(noise) : NaN;
    return { snr: noise && noise.length ? 20 * Math.log10(sv / (sn + 1e-12)) : NaN, levelDb: 20 * Math.log10(sv + 1e-12), clipPct: 100 * clip / Math.max(voice.length, 1), sec: voice.length / sr, sr };
  }

  /* 녹음에서 유성음 구간을 잘라 이어 붙임 */
  function voicedSegments(x, sr, fmin, fmax, mid) {
    const tr = track(x, sr, fmin, fmax), v = tr.filter(t => t.f > 0);
    if (!v.length) return { x: new Float64Array(0), f0: 0, sdSt: NaN, tr };
    let seg;
    if (mid) {
      let best = [0, -1], s = -1;
      for (let i = 0; i <= tr.length; i++) {
        const on = i < tr.length && tr[i].f > 0;
        if (on && s < 0) s = i;
        if (!on && s >= 0) { if (i - s > best[1] - best[0]) best = [s, i]; s = -1; }
      }
      let [a, b] = best; const len = b - a, want = Math.round(mid / 0.01);
      if (len > want) { const c = Math.floor((a + b) / 2); a = c - (want >> 1); b = a + want; }
      seg = [[tr[a].t, tr[b - 1].t + 0.01]];
    } else {
      seg = []; let s = -1;
      for (let i = 0; i <= tr.length; i++) { const on = i < tr.length && tr[i].f > 0; if (on && s < 0) s = i; if (!on && s >= 0) { if (i - s >= 5) seg.push([tr[s].t, tr[i - 1].t + 0.01]); s = -1; } }
    }
    const parts = seg.map(([a, b]) => x.subarray(Math.floor(a * sr), Math.min(x.length, Math.floor(b * sr))));
    const tot = parts.reduce((n, p) => n + p.length, 0), out = new Float64Array(tot);
    let o = 0; for (const p of parts) { out.set(p, o); o += p.length; }
    const fs = v.map(t => t.f), lg = fs.map(f => Math.log2(f)), mu = mean(lg);
    return { x: out, f0: Math.pow(2, mu), sdSt: 12 * Math.sqrt(mean(lg.map(l => (l - mu) ** 2))), tr };
  }

  /* 전체 분석: vowel(지속 모음), speech(문장, 선택) */
  function analyze(vowel, speech, noise, sr, opt) {
    opt = opt || {};
    const fmin = opt.fmin || 60, fmax = opt.fmax || 600;
    const V = voicedSegments(vowel, sr, fmin, fmax, 3);
    const res = { ok: false, quality: quality(V.x.length ? V.x : vowel, noise, sr) };
    if (V.x.length < sr * 1) { res.error = 'short'; return res; }
    res.f0 = V.f0; res.f0sdSt = V.sdSt; res.vowelSec = V.x.length / sr;
    res.cppsVowel = cpps(V.x, sr);
    res.hnr = hnr(V.x, sr, Math.max(fmin, V.f0 / 2), Math.min(fmax, V.f0 * 2));
    Object.assign(res, perturbation(V.x, sr, V.f0));
    let conc = V.x;
    if (speech && speech.length > sr) {
      const S = voicedSegments(speech, sr, fmin, fmax, 0);
      if (S.x.length > sr * 0.5) {
        res.cppsSpeech = cpps(S.x, sr); res.speechF0 = S.f0; res.speechSdSt = S.sdSt;
        conc = new Float64Array(V.x.length + S.x.length); conc.set(V.x); conc.set(S.x, V.x.length);
      }
    }
    res.cpps = cpps(conc, sr);
    Object.assign(res, ltas(conc, sr));
    res.ok = true;
    return res;
  }

  /* 과제별 발성 특성: 유성음 비율, 최장 지속, 끊김, 옥타브 점프(갈라짐), 허밍 등의 맑기 */
  function profile(x, sr, noiseRms) {
    const tr = track(x, sr, 60, 600);
    let pk = 0; for (const t of tr) if (t.rms > pk) pk = t.rms;
    const thr = Math.max(pk * 0.1, (noiseRms || 0) * 5.6);
    let en = 0, vo = 0;
    for (const t of tr) if (t.rms > thr) { en++; if (t.f > 0) vo++; }
    const run = (pred, gap) => {
      let best = { len: 0, a: 0, b: 0 }, s = -1, last = -1;
      for (let i = 0; i < tr.length; i++) {
        if (pred(tr[i])) { if (s < 0 || i - last > gap) s = i; last = i; if (last - s + 1 > best.len) best = { len: last - s + 1, a: s, b: last }; }
      }
      return best;
    };
    const rv = run(t => t.f > 0 && t.rms > thr, 15), re = run(t => t.rms > thr, 15);
    let breaks = 0, gapLen = 0, fv = -1, lv = -1;
    tr.forEach((t, i) => { if (t.f > 0 && t.rms > thr) { if (fv < 0) fv = i; lv = i; } });
    for (let i = Math.max(fv, 0); i <= lv; i++) {
      if (!(tr[i].f > 0 && tr[i].rms > thr)) gapLen++; else { if (gapLen >= 5 && gapLen <= 60) breaks++; gapLen = 0; }
    }
    const fs = tr.slice(rv.a, rv.b + 1).filter(t => t.f > 0).map(t => t.f), m = median(fs);
    const oct = fs.length ? fs.filter(f => { const r = f / m; return (r > 0.45 && r < 0.56) || (r > 1.8 && r < 2.2); }).length / fs.length : 0;
    const V = voicedSegments(x, sr, 60, 600, 0);
    return {
      voicedRatio: en ? vo / en : 0, voicedSec: vo * 0.01, energySec: en * 0.01,
      longestVoiced: rv.len * 0.01, longestEnergy: re.len * 0.01,
      breaks, octave: oct, f0: m,
      cpps: V.x.length > sr * 0.8 ? cpps(V.x, sr) : NaN
    };
  }

  const api = { analyze, profile, cpps, hnr, perturbation, ltas, quality, track, decimate, fft };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.Acoustic = api;
})(typeof self !== 'undefined' ? self : this);
