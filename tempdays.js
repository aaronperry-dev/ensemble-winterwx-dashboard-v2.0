/* Daily temperature products for the viewer (pure functions; runs in the browser and in Node tests).
 *
 *   MaxT      highest 2 m temperature from 12Z to 00Z (7 am to 7 pm EST)          manifest `temps.tmax`
 *   MinT      lowest 2 m temperature from 00Z to 12Z (7 pm to 7 am EST)           manifest `temps.tmin`
 *   Heat index (daily max)  highest NWS heat index, 12Z-00Z                         manifest `temps.hi`
 *   Wind chill (daily min)  lowest NWS wind chill, 00Z-12Z                          manifest `temps.wc`
 *   WBGT (daily max)        highest simplified wet-bulb globe temperature, 12Z-00Z  manifest `temps.wbgt`
 * The pipeline publishes one file per product and date; a window is shown only when every pooled model has all of it.
 * Every product is a temperature in deg F, so all of them share the WPC maximum / minimum temperature legend (5 deg F classes).
 */
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api; else root.TempDays = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  const PRODUCTS = ['tmax', 'tmin', 'hi', 'wc', 'wbgt'];
  const WINDOWS_UTC = { tmax: [12, 24], tmin: [0, 12], hi: [12, 24], wc: [0, 12], wbgt: [12, 24] };
  const NAMES = { tmax: 'Daily MaxT', tmin: 'Daily MinT', hi: 'Daily max heat index', wc: 'Daily min wind chill', wbgt: 'Daily max WBGT' };
  const SHORT = { tmax: 'MaxT', tmin: 'MinT', hi: 'Max HI', wc: 'Min WC', wbgt: 'Max WBGT' };                 // button / slider labels
  const BUTTONS = { tmax: 'Daily MaxT', tmin: 'Daily MinT', hi: 'Heat index', wc: 'Wind chill', wbgt: 'WBGT' };
  const REAL_FEEL = ['hi', 'wc', 'wbgt'];                       // built from instantaneous snapshots; carry a `full` flag
  const isTemp = (p) => PRODUCTS.includes(p);
  /* One line per product for the legend / method notes. */
  const NOTES = {
    hi: 'NWS heat index (Rothfusz regression) from 2 m temperature and humidity; equals the air temperature below about 80\u00b0F. Highest value in 12Z\u201300Z from the model output hours (3-hourly, 6-hourly late in the IFS run).',
    wc: 'NWS wind chill from 2 m temperature and 10 m wind; equals the air temperature above 50\u00b0F or in winds of 3 mph or less. Lowest value in 00Z\u201312Z from the model output hours.',
    wbgt: 'Simplified WBGT (shade) from 2 m temperature and humidity only: 0.567\u00b7T + 0.393\u00b7e + 3.94 \u00b0C. Ignores sunshine and wind, so it is a guide, not a flag-condition measurement.',
  };
  /* WPC legend, warmest first: 100+, 95-100, ... , -35 to -40, below -40 (30 classes, sampled from the supplied images). */
  const WPC_TOP_DOWN = ['#e71818', '#ff4d29', '#ff8e39', '#ffae29', '#ffcf73', '#ffeb9c', '#ffffb5', '#d6ffbd', '#a5d79c', '#73c373',
    '#31a252', '#086d29', '#10555a', '#009a94', '#31cfc6', '#adffff', '#73d7ff', '#4ac7ff', '#299eff', '#0065c6', '#103c9c', '#10007b',
    '#52288c', '#7369ad', '#9c9ac6', '#bdbede', '#d6dbe7', '#ffffff', '#ffbee7', '#ff71de'];
  /* Class edges in deg F, ascending; class 0 is "below -40" (its edge is far below any real temperature so it always colours). */
  const EDGES = [-200]; for (let t = -40; t <= 100; t += 5) EDGES.push(t);
  const COLORS = WPC_TOP_DOWN.slice().reverse();
  const CLASSES = { edges: EDGES, colors: COLORS };

  const cToF = (c) => c * 1.8 + 32;
  const fToC = (f) => (f - 32) / 1.8;

  /* "Chance of" thresholds (deg F): 'le' = at or below, 'ge' = at or above.  PROB feeds the Probability menu, TIP the hover tooltip. */
  const PROB = {
    tmax: [['le', 0], ['le', 20], ['le', 32], ['ge', 40], ['ge', 50], ['ge', 60], ['ge', 70], ['ge', 80], ['ge', 90], ['ge', 95], ['ge', 100]],
    tmin: [['le', -20], ['le', -10], ['le', 0], ['le', 10], ['le', 20], ['le', 32], ['ge', 50], ['ge', 60], ['ge', 65], ['ge', 70], ['ge', 75]],
    // NWS heat index categories start at 80 (caution), 90 (extreme caution), 103 (danger) and 125 (extreme danger)
    hi: [['ge', 80], ['ge', 85], ['ge', 90], ['ge', 95], ['ge', 100], ['ge', 103], ['ge', 105], ['ge', 110], ['ge', 115], ['ge', 125]],
    // wind chill: 32 = freezing feel, -15 to -25 is the usual advisory range in the Northeast, -25 and colder is warning territory
    wc: [['le', 32], ['le', 20], ['le', 10], ['le', 0], ['le', -10], ['le', -15], ['le', -20], ['le', -25], ['le', -30], ['le', -35]],
    // simplified WBGT: 78 / 82 / 85 / 88 are the usual green-yellow-red-black work and training flag breaks (shown here without sun)
    wbgt: [['ge', 65], ['ge', 70], ['ge', 75], ['ge', 78], ['ge', 82], ['ge', 85], ['ge', 88], ['ge', 90]],
  };
  const TIP = {
    tmax: [['le', 32], ['ge', 50], ['ge', 70], ['ge', 90], ['ge', 100]],
    tmin: [['le', -10], ['le', 0], ['le', 20], ['le', 32], ['ge', 60], ['ge', 70]],
    hi: [['ge', 80], ['ge', 90], ['ge', 100], ['ge', 105], ['ge', 110]],
    wc: [['le', 32], ['le', 10], ['le', 0], ['le', -15], ['le', -25]],
    wbgt: [['ge', 70], ['ge', 78], ['ge', 82], ['ge', 85], ['ge', 88]],
  };
  const probLabel = ([dir, t]) => `${dir === 'le' ? '≤' : '≥'} ${t}°F`;
  const parseProb = (stat) => { const m = /^prob:(le|ge):(-?\d+(?:\.\d+)?)$/.exec(stat); return m ? [m[1], +m[2]] : null; };

  /** Window of a date, [start, end) in ms since the epoch (UTC). */
  function windowMs(product, date) {
    const [lo, hi] = WINDOWS_UTC[product], t0 = Date.parse(`${date}T00:00:00Z`);
    return [t0 + lo * 3600e3, t0 + hi * 3600e3];
  }

  /**
   * Dates that every pooled model can show for a product: the same date listed in each model's manifest, with all of its blocks
   * in (blocks === expected), a full window and at least one member.  MaxT / MinT: expected >= blocks_per_window.  Heat index, wind
   * chill and WBGT: the entry says so itself (`full`), since a window is a set of snapshots, not a fixed number of blocks.
   * `temps` holds one manifest `temps` object per model (null/undefined when a model has none).
   * Returns [{date, entries: [one manifest entry per model, in the order given]}] by date.
   */
  function commonDays(product, temps) {
    if (!temps.length || temps.some((t) => !t || !Array.isArray(t[product]))) return [];
    const need = (t) => (t.blocks_per_window && t.blocks_per_window[product]) || 2;
    const rf = REAL_FEEL.includes(product);
    const ok = (t, e) => e.file && e.n > 0 && e.blocks >= e.expected && (rf ? e.full === true : e.expected >= need(t));
    const maps = temps.map((t) => new Map(t[product].filter((e) => ok(t, e)).map((e) => [e.date, e])));
    return [...maps[0].keys()].filter((d) => maps.every((m) => m.has(d))).sort().map((date) => ({ date, entries: maps.map((m) => m.get(date)) }));
  }

  /** Index of the day nearest (in dates) to `date` (YYYY-MM-DD); 0 when there are none. */
  function nearestDay(days, date) {
    let best = 0, bd = Infinity; const t = Date.parse(`${date}T00:00:00Z`);
    days.forEach((d, i) => { const x = Math.abs(Date.parse(`${d.date}T00:00:00Z`) - t); if (x < bd) { bd = x; best = i; } });
    return best;
  }

  return { PRODUCTS, REAL_FEEL, WINDOWS_UTC, NAMES, SHORT, BUTTONS, NOTES, isTemp, WPC_TOP_DOWN, EDGES, COLORS, CLASSES, cToF, fToC, PROB, TIP,
    probLabel, parseProb, windowMs, commonDays, nearestDay };
});
