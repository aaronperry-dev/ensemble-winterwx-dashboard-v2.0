/* Snow-to-liquid ratio methods for the Snowfall product (pure functions; runs in the browser and in Node tests).
 *
 *   kuchera  from the pipeline: warmest temperature between the surface and 500 hPa (12:1 baseline)           array 's'
 *   kakq     from the pipeline: NWS Wakefield linear fit to the 850-700 hPa thickness                          array 'k'
 *   cobb     from the pipeline: Cobb layer ratios weighted by ice-saturated cloud depth (no vertical motion)   array 'c'
 *   climo    here in the browser: climatological ratio of each grid cell times the snow liquid equivalent       array 'w'
 *   10 12 13 here in the browser: a fixed ratio times the snow liquid equivalent                                array 'w'
 * A method is offered only when every pooled model's files carry what it needs.
 */
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api; else root.Slr = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  const METHODS = [
    { id: 'kuchera', label: 'Kuchera (variable, 12:1 baseline)', short: 'Kuchera ratio',
      help: 'Ratio from the warmest temperature between the surface and 500 hPa: 12:1 near -10 °C, higher when it is colder, lower when it is warmer.' },
    { id: 'kakq', label: 'KAKQ (850–700 hPa thickness)', short: 'KAKQ ratio', array: 'k',
      help: 'NWS Wakefield local study: a linear fit of the ratio to the 850–700 hPa thickness (thicker, warmer layer = denser snow), 3:1 to 40:1. Where 850 hPa is underground the Kuchera ratio is used.' },
    { id: 'cobb', label: 'Cobb (cloud layers, no vertical motion)', short: 'Cobb ratio', array: 'c',
      help: 'Cobb and Waldstreicher layer ratios by temperature, averaged over the ice-saturated cloud layers by depth, 3:1 to 30:1. The full method also weights layers by vertical motion, which the GEFS and GEPS files lack except at 850 hPa, so this is a Cobb-style estimate.' },
    { id: 'climo', label: 'Climatology (Baxter, Northeast)', short: 'climatological ratio', climo: true,
      help: 'A fixed ratio for each place from the 30-year observed snow-to-liquid climatology (Baxter et al. 2005): about 11:1 near the coast to 16:1 near the Great Lakes. Covers the Northeast; 13:1 elsewhere. Ignores the storm itself.' },
    { id: '13', label: '13:1 fixed', short: '13:1', fixed: 13, help: '' },
    { id: '12', label: '12:1 fixed', short: '12:1', fixed: 12, help: '' },
    { id: '10', label: '10:1 fixed (reference)', short: '10:1', fixed: 10, help: '' },
  ];
  const IDS = METHODS.map((m) => m.id);
  const get = (id) => METHODS.find((m) => m.id === id) || METHODS[0];

  /**
   * Methods every pooled model supports.  `mans`: the models' manifests; `climo`: an aligned ratio grid (or null).
   * Kuchera is the snowfall array itself, so it is always there; the others need the snow liquid equivalent array (manifest scales.swe_mm_per_count),
   * and KAKQ / Cobb need their own array (scales.snow_arrays).
   */
  function available(mans, climo) {
    const swe = mans.every((m) => !!(m.scales && m.scales.swe_mm_per_count));
    return METHODS.filter((m) => {
      if (m.id === 'kuchera') return true;
      if (!swe) return false;
      if (m.array) return mans.every((x) => x.scales.snow_arrays && Number.isInteger(x.scales.snow_arrays[m.id]));
      if (m.climo) return !!climo;
      return true;
    }).map((m) => m.id);
  }

  /** Which file array and header scale a method reads, and how many raw units make an inch.  `cell` is the per-cell ratio grid for climatology. */
  function source(id, climo, MM_PER_IN, CM_PER_IN) {
    const m = get(id);
    if (m.id === 'kuchera') return { key: 's', scale: 's1', perIn: CM_PER_IN };
    if (m.array) return { key: m.array, scale: 's1', perIn: CM_PER_IN };                // same scale as the Kuchera snowfall
    if (m.climo) return { key: 'w', scale: 's4', perIn: MM_PER_IN, cell: climo };        // mm of liquid x ratio = mm of snow
    return { key: 'w', scale: 's4', perIn: MM_PER_IN / m.fixed };
  }

  /**
   * The climatology grid as a Float32Array of ratios when it was built for the same grid as the model data, otherwise null.
   * `raw` is slr_climo.json ({domain, scale, tenths}); `domain` is the manifest's domain.
   */
  function alignClimo(raw, domain) {
    if (!raw || !raw.domain || !domain || !Array.isArray(raw.tenths)) return null;
    const a = raw.domain, ok = ['ny', 'nx'].every((k) => a[k] === domain[k]) &&
      ['lat_north', 'lon_west', 'dlat', 'dlon'].every((k) => Math.abs(a[k] - domain[k]) < 1e-6);
    if (!ok || raw.tenths.length !== a.ny * a.nx) return null;
    const out = new Float32Array(raw.tenths.length), s = raw.scale || 0.1;
    for (let i = 0; i < out.length; i++) out[i] = raw.tenths[i] * s;
    return out;
  }

  const options = (ids) => ids.map((id) => `<option value="${id}">${get(id).label}</option>`).join('');

  return { METHODS, IDS, get, available, source, alignClimo, options };
});
