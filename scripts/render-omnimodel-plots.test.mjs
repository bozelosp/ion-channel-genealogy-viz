import assert from 'node:assert/strict';
import test from 'node:test';
import { halfCrossing, planGateSeries, steadyStateCrossings } from '../lib/gateSeries.ts';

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

test('half crossings use increasing voltage for direction and interpolate on nonuniform grids', () => {
  const x = [-80, -60, 0];
  const y = [0.1, 0.25, 1];
  assert.equal(halfCrossing(x, y).direction, 'Increasing');
  assert.ok(Math.abs(halfCrossing(x, y).voltage + 40) < 1e-12);
  assert.equal(halfCrossing([...x].reverse(), [...y].reverse()).direction, 'Increasing');
  assert.ok(Math.abs(halfCrossing([...x].reverse(), [...y].reverse()).voltage + 40) < 1e-12);
  assert.deepEqual(halfCrossing(x, [1, 0.5, 0]), { voltage: -60, direction: 'Decreasing' });
});

test('half crossings exclude incomplete, unbracketed and ambiguous series', () => {
  for (const [x, y] of [
    [[-10, 10], [0.5, 1]], [[-10, 10], [0, 0.4]], [[-10, 0, 10], [0, null, 1]],
    [[-10, 0, 0, 10], [0, 0.25, 0.5, 1]], [[-10, 10, 5], [0, 0.5, 1]],
    [[-10, 0, 5, 10], [0, 0.5, 0.5, 1]], [[-10, 0, 5, 10], [0, 0.4, 0.3, 1]],
    [[-10, 10], [-0.1, 1]], [[-10, 10], [0, 1.1]], [[-10, 10], [0, NaN]],
  ]) assert.equal(halfCrossing(x, y), null);
});

test('recorded curve counts include sampled series even when a crossing cannot be estimated', () => {
  const placeholders = { no_data: [], missing: [null, null] };
  assert.deepEqual(steadyStateCrossings({ RATE_VALS_SS: placeholders }), { rows: [], total: 0 });

  const model = {
    STATES: ['a_b'],
    RATE_VALS_V: { a_b: [-60, 0], other: [0] },
    RATE_VALS_SS: { a_b_37: [1, 0], other: [0, 1], partial: [0, null], ...placeholders },
    RATE_VALS_TAU: { a_b: [1, 0] },
  };
  const { rows, total } = steadyStateCrossings(model);
  assert.equal(total, 3);
  assert.deepEqual(rows, [{ gate: 'a_b', key: 'a_b_37', condition: '37°C', voltage: -30, direction: 'Decreasing' }]);
});
