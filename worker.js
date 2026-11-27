/* 음질 분석을 화면이 멈추지 않도록 별도 스레드에서 실행 */
importScripts('acoustic.js');
self.onmessage = e => {
  const d = e.data;
  let r;
  try { r = self.Acoustic.analyze(d.vowel, d.speech, d.noise, d.sr); }
  catch (err) { r = { ok: false, error: 'crash', message: String(err) }; }
  self.postMessage(r);
};
