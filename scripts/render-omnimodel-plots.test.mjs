import assert from 'node:assert/strict';
import test from 'node:test';
import { planGateSeries } from './render-omnimodel-plots.mjs';

test('each panel keeps its own conditions, values and correct voltage grid', () => {
  const model = {
    STATES: ['m'],
    RATE_VALS_V: { m: [-50, 0, 50], m_dat: [-20, 20] },
    RATE_VALS_SS: { 'm_5e-05_6.3': [0, 1, 4], 'm_5e-05': [2, 3, 4], m_dat: [0.2, 0.8] },
    RATE_VALS_TAU: { m_37: [1, 2, 3], 'm_5e-05_6.3': [3, 2, 1] },
  };
  const { gates, omitted } = planGateSeries(model);
  assert.deepEqual(omitted, []);
  const { steady, tau } = gates.get('m');
  assert.deepEqual(steady.map((s) => s.label), ['5e-05 · 6.3°C', '5e-05', 'dat']);
  assert.deepEqual(tau.map((s) => s.label), ['37°C', '5e-05 · 6.3°C']);
  assert.deepEqual(steady[2].voltage, [-20, 20]);
  assert.equal(steady[0].values[2], 4);
});

test('missing or incompatible coordinates are reported without dropping valid sibling curves', () => {
  const { gates, omitted } = planGateSeries({
    STATES: ['n', 'l'],
    RATE_VALS_V: { n: [1, 2, 3] },
    RATE_VALS_SS: { n: [0, 0.5, 1], n_dat: [0, 1], l_23: [0, 1] },
    RATE_VALS_TAU: { n_dat: [1, 2] },
  });
  assert.equal(gates.size, 1);
  assert.equal(gates.get('n').steady.length, 1);
  assert.deepEqual(gates.get('n').tau, []);
  assert.deepEqual(omitted, [
    'steady n_dat (2 values, 3 voltage coordinates)',
    'steady l_23 (2 values, 0 voltage coordinates)',
    'tau n_dat (2 values, 3 voltage coordinates)',
  ]);
});

test('a missing rate sample leaves a gap at its recorded voltage', () => {
  const { gates, gaps, omitted } = planGateSeries({
    RATE_VALS_V: { m: [-50, 0, 50] },
    RATE_VALS_SS: { 'm_6.3': [0.1, null, 0.9] },
    RATE_VALS_TAU: { m: [null, null, null] },
  });
  assert.deepEqual(gates.get('m').steady[0].values, [0.1, null, 0.9]);
  assert.deepEqual(gaps, ['steady m_6.3 (2/3 measured)']);
  assert.deepEqual(omitted, ['tau m (missing or invalid rate values)']);
});
