// Run with:  node --test tests/
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const S = require('../slr.js');

const man = (o = {}) => ({ scales: { swe_mm_per_count: 0.02, snow_arrays: { kakq: 5, cobb: 6 }, ...o } });
const DOM = { ny: 3, nx: 4, lat_north: 60, lon_west: -135, dlat: 0.5, dlon: 0.5 };

test('methods are listed in menu order and each has a label, a short name and an id', () => {
  assert.deepEqual(S.IDS, ['kuchera', 'kakq', 'cobb', 'climo', '13', '12', '10']);
  S.METHODS.forEach((m) => { assert.ok(m.label && m.short, m.id); assert.equal(S.get(m.id), m); });
  assert.equal(S.get('nonsense').id, 'kuchera');
});

test('a model with only the old files offers Kuchera alone; one with the liquid equivalent adds the fixed ratios', () => {
  assert.deepEqual(S.available([{ scales: { qpf_mm_per_count: 0.05 } }], null), ['kuchera']);
  assert.deepEqual(S.available([{}], null), ['kuchera']);
  assert.deepEqual(S.available([{ scales: { swe_mm_per_count: 0.02 } }], null), ['kuchera', '13', '12', '10']);
});

test('KAKQ and Cobb need their arrays in every pooled model; Climatology needs the aligned grid', () => {
  assert.deepEqual(S.available([man()], null), ['kuchera', 'kakq', 'cobb', '13', '12', '10']);
  assert.deepEqual(S.available([man(), man()], new Float32Array(1)), S.IDS);
  assert.ok(!S.available([man(), man({ snow_arrays: undefined })], null).includes('kakq'));      // one model without them: not offered in the blend
  assert.ok(S.available([man({ snow_arrays: { kakq: 5 } })], null).includes('kakq') && !S.available([man({ snow_arrays: { kakq: 5 } })], null).includes('cobb'));
});

test('each method reads the right array and scale', () => {
  const grid = new Float32Array([12]), mm = 25.4, cm = 2.54;
  assert.deepEqual(S.source('kuchera', grid, mm, cm), { key: 's', scale: 's1', perIn: cm });
  assert.deepEqual(S.source('kakq', grid, mm, cm), { key: 'k', scale: 's1', perIn: cm });
  assert.deepEqual(S.source('cobb', grid, mm, cm), { key: 'c', scale: 's1', perIn: cm });
  const c = S.source('climo', grid, mm, cm);
  assert.equal(c.key, 'w'); assert.equal(c.scale, 's4'); assert.equal(c.perIn, mm); assert.equal(c.cell, grid);
  assert.deepEqual(S.source('12', grid, mm, cm), { key: 'w', scale: 's4', perIn: mm / 12 });
  assert.equal(S.source('10', grid, mm, cm).perIn, mm / 10);
});

test('the climatology grid is used only when it was built for the same grid', () => {
  const raw = { domain: DOM, scale: 0.1, tenths: [110, 120, 130, 140, 100, 100, 100, 100, 130, 130, 130, 160] };
  const g = S.alignClimo(raw, { ...DOM, lat_south: 59 });
  assert.equal(g.length, 12); assert.ok(Math.abs(g[0] - 11) < 1e-5 && Math.abs(g[11] - 16) < 1e-5);
  assert.equal(S.alignClimo(raw, { ...DOM, nx: 5 }), null);
  assert.equal(S.alignClimo(raw, { ...DOM, lon_west: -134.5 }), null);
  assert.equal(S.alignClimo({ ...raw, tenths: [1, 2] }, DOM), null);
  assert.equal(S.alignClimo(null, DOM), null); assert.equal(S.alignClimo(raw, null), null);
});

test('the shipped climatology file matches the pipeline grid, stays in a sensible range and is lowest near the coast', () => {
  const j = JSON.parse(fs.readFileSync(path.join(__dirname, '..', 'slr_climo.json'), 'utf8'));
  const g = S.alignClimo(j, j.domain);
  assert.ok(g && g.length === j.domain.ny * j.domain.nx);
  assert.ok(Math.min(...g) >= 10 && Math.max(...g) <= 17);
  const at = (lat, lon) => g[Math.round((j.domain.lat_north - lat) / 0.5) * j.domain.nx + Math.round((lon - j.domain.lon_west) / 0.5)];
  assert.ok(at(42.3, -70.5) < at(44, -71) && at(44, -71) < at(42.9, -78.7));       // Boston coast < western Maine < Buffalo (lake effect)
  assert.equal(at(58, -85), 13);                                                    // far outside the table: the 13:1 background
});

test('menu options list only the methods on offer', () => {
  const h = S.options(['kuchera', '12']);
  assert.equal((h.match(/<option/g) || []).length, 2); assert.ok(h.includes('value="12"') && !h.includes('kakq'));
});
