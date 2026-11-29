// Run with:  node --test tests/
const test = require('node:test');
const assert = require('node:assert/strict');
const T = require('../tempdays.js');

const ent = (date, o = {}) => ({ date, index: 0, file: `tmp/tmax_${date}.bin.gz`, expected: 2, blocks: 2, n: 31, mask: 1, ...o });
const man = (list, bpw = { tmax: 2, tmin: 2 }) => ({ blocks_per_window: bpw, tmax: list, tmin: [] });

test('the WPC ramp has one colour per class, warmest on top, edges every 5 deg F', () => {
  assert.equal(T.COLORS.length, T.EDGES.length);
  assert.equal(T.WPC_TOP_DOWN.length, 30);
  assert.deepEqual(T.EDGES.slice(0, 3), [-200, -40, -35]);
  assert.equal(T.EDGES.at(-1), 100);
  T.EDGES.slice(1).forEach((e, i, a) => { if (i) assert.equal(e - a[i - 1], 5); });
  assert.equal(T.COLORS.at(-1), '#e71818');          // 100 F and up
  assert.equal(T.COLORS[0], '#ff71de');              // below -40 F
  assert.equal(T.COLORS[T.EDGES.indexOf(32 - 2)], T.COLORS[T.EDGES.indexOf(30)]);
  assert.equal(T.COLORS[T.EDGES.indexOf(-35)], '#ffffff');
});

test('five products, all temperatures; real-feel windows follow the MaxT / MinT convention', () => {
  assert.deepEqual(T.PRODUCTS, ['tmax', 'tmin', 'hi', 'wc', 'wbgt']);
  T.PRODUCTS.forEach((p) => { assert.ok(T.isTemp(p)); ['NAMES', 'SHORT', 'BUTTONS'].forEach((k) => assert.ok(T[k][p], `${k}.${p}`)); assert.equal(T.PROB[p].length >= T.TIP[p].length, true); });
  assert.ok(!T.isTemp('qpf') && !T.isTemp('ptype'));
  assert.deepEqual(T.WINDOWS_UTC.hi, T.WINDOWS_UTC.tmax); assert.deepEqual(T.WINDOWS_UTC.wbgt, T.WINDOWS_UTC.tmax); assert.deepEqual(T.WINDOWS_UTC.wc, T.WINDOWS_UTC.tmin);
  T.REAL_FEEL.forEach((p) => assert.ok(T.NOTES[p]));
});

test('thresholds point the right way for each product and every TIP row is also a menu row', () => {
  T.PROB.hi.forEach(([d]) => assert.equal(d, 'ge')); T.PROB.wbgt.forEach(([d]) => assert.equal(d, 'ge')); T.PROB.wc.forEach(([d]) => assert.equal(d, 'le'));
  const key = (r) => r.join(':');
  T.PRODUCTS.forEach((p) => { const menu = new Set(T.PROB[p].map(key)); T.TIP[p].forEach((r) => assert.ok(menu.has(key(r)), `${p} ${key(r)}`)); });
  assert.ok(T.PROB.tmax.some(([d, t]) => d === 'le' && t === 32) && T.PROB.tmin.some(([d, t]) => d === 'le' && t === 32));    // freezing
  assert.ok(T.PROB.hi.some(([, t]) => t === 103) && T.PROB.wbgt.some(([, t]) => t === 82));
  T.PRODUCTS.forEach((p) => { const k = T.PROB[p].map(key); assert.equal(new Set(k).size, k.length); });
  T.PRODUCTS.forEach((p) => T.PROB[p].forEach((r) => assert.deepEqual(T.parseProb(`prob:${r[0]}:${r[1]}`), r)));
});

test('windows: MaxT is 12Z-00Z and MinT is 00Z-12Z of the labelled UTC date', () => {
  const [a, b] = T.windowMs('tmax', '2026-11-28'), [c, d] = T.windowMs('tmin', '2026-11-28');
  assert.equal(new Date(a).toISOString(), '2026-11-28T12:00:00.000Z');
  assert.equal(new Date(b).toISOString(), '2026-11-29T00:00:00.000Z');
  assert.equal(new Date(c).toISOString(), '2026-11-28T00:00:00.000Z');
  assert.equal(new Date(d).toISOString(), '2026-11-28T12:00:00.000Z');
});

test('unit conversion and probability parsing', () => {
  assert.equal(T.cToF(0), 32); assert.ok(Math.abs(T.fToC(212) - 100) < 1e-9);
  assert.deepEqual(T.parseProb('prob:le:-10'), ['le', -10]);
  assert.deepEqual(T.parseProb('prob:ge:32.5'), ['ge', 32.5]);
  assert.equal(T.parseProb('prob:0.5'), null); assert.equal(T.parseProb('mean'), null);
  assert.equal(T.probLabel(['le', 32]), '≤ 32°F');
  T.PRODUCTS.forEach((p) => T.PROB[p].forEach(([d, t]) => assert.equal(T.probLabel([d, t]).length > 0, true)));
});

test('commonDays keeps only complete windows that every pooled model has', () => {
  const g = man([ent('2026-11-28'), ent('2026-11-29'), ent('2026-11-30', { blocks: 1 }), ent('2026-12-01', { expected: 1, blocks: 1 })]);
  const i = man([ent('2026-11-29'), ent('2026-11-30'), ent('2026-12-01', { n: 0, file: null })]);
  assert.deepEqual(T.commonDays('tmax', [g]).map((d) => d.date), ['2026-11-28', '2026-11-29']);   // half window (expected 1) and unfinished blocks are out
  const both = T.commonDays('tmax', [g, i]);
  assert.deepEqual(both.map((d) => d.date), ['2026-11-29']);
  assert.equal(both[0].entries.length, 2);                                                          // one entry per model, in order
  assert.deepEqual(T.commonDays('tmin', [g, i]), []);
});

test('commonDays tolerates models without temperatures', () => {
  assert.deepEqual(T.commonDays('tmax', [man([ent('2026-11-28')]), null]), []);
  assert.deepEqual(T.commonDays('tmax', [man([ent('2026-11-28')]), {}]), []);
  assert.deepEqual(T.commonDays('tmax', []), []);
  assert.equal(T.commonDays('tmax', [man([ent('2026-11-28')], { tmax: 3 })]).length, 0);            // a window needing 3 blocks is not done at 2
});

test('nearestDay picks the closest date', () => {
  const d = [{ date: '2026-11-28' }, { date: '2026-11-29' }, { date: '2026-12-02' }];
  assert.equal(T.nearestDay(d, '2026-11-29'), 1); assert.equal(T.nearestDay(d, '2026-12-01'), 2);
  assert.equal(T.nearestDay(d, '2026-01-01'), 0); assert.equal(T.nearestDay([], '2026-01-01'), 0);
});

test('real-feel days are shown only when the pipeline marks the window full', () => {
  const rf = (date, o = {}) => ({ date, index: 0, file: `tmp/hi00.bin.gz`, expected: 5, blocks: 5, n: 31, mask: 1, full: true, ...o });
  const m = (list) => ({ hi: list, wc: list });
  const g = m([rf('2026-11-28'), rf('2026-11-29', { full: false }), rf('2026-11-30', { blocks: 4 }), rf('2026-12-01', { expected: 1, blocks: 1, full: false })]);
  assert.deepEqual(T.commonDays('hi', [g]).map((d) => d.date), ['2026-11-28']);
  assert.deepEqual(T.commonDays('wc', [g]).map((d) => d.date), ['2026-11-28']);
  const i = m([rf('2026-11-28', { file: null, n: 0 })]);
  assert.deepEqual(T.commonDays('hi', [g, i]), []);                                               // a model with no usable member for the day blocks the blend
  assert.deepEqual(T.commonDays('wbgt', [g]), []);                                                // product the model does not carry
  const old = { tmax: [ent('2026-11-28')] };                                                      // a manifest from before these products existed
  assert.deepEqual(T.commonDays('hi', [old]), []);
  assert.equal(T.commonDays('tmax', [old]).length, 1);
});
