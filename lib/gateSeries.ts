interface GateTables {
  STATES?: unknown;
  RATE_VALS_V?: unknown;
  RATE_VALS_SS?: unknown;
  RATE_VALS_TAU?: unknown;
}

interface GateSeries {
  key: string;
  label: string;
  voltage: number[];
  values: (number | null)[];
}

function asTable(value: unknown): Record<string, unknown> {
  return value !== null && typeof value === 'object' && !Array.isArray(value)
    ? value as Record<string, unknown> : {};
}

function conditionLabel(condition: string) {
  if (!condition) return 'baseline';
  const tokens = condition.split('_');
  // These are the temperatures used in the published rate tables. Other qualifiers keep their source names.
  if (['6.3', '23', '37'].includes(tokens[tokens.length - 1]) && tokens.every((token) => token.length > 0 && Number.isFinite(Number(token)))) {
    tokens[tokens.length - 1] += '°C';
    return tokens.join(' · ');
  }
  return condition;
}

export function planGateSeries(model: GateTables, statesFilter: ReadonlySet<string> | null = null) {
  const grids = asTable(model?.RATE_VALS_V);
  const declaredStates = Array.isArray(model?.STATES)
    ? model.STATES.filter((name) => typeof name === 'string' && name.length).sort((a, b) => b.length - a.length)
    : [];
  const gates = new Map<string, { steady: GateSeries[]; tau: GateSeries[] }>();
  const omitted: string[] = [];
  const gaps: string[] = [];
  for (const [panel, table] of [['steady', model?.RATE_VALS_SS], ['tau', model?.RATE_VALS_TAU]] as const) {
    for (const [key, values] of Object.entries(asTable(table))) {
      if (!Array.isArray(values) || !values.length) continue;
      const state = declaredStates.find((name) => key === name || key.startsWith(name + '_')) ?? key.split('_')[0];
      if (statesFilter && !statesFilter.has(state)) continue;
      const voltage = grids[key] ?? grids[state];
      if (!Array.isArray(voltage) || voltage.length !== values.length || !voltage.every(Number.isFinite)) {
        const points = Array.isArray(voltage) ? voltage.length : 0;
        omitted.push(`${panel} ${key} (${values.length} values, ${points} voltage coordinates)`);
        continue;
      }
      const measured = values.filter(Number.isFinite).length;
      if (!measured || !values.every((value) => value === null || Number.isFinite(value))) {
        omitted.push(`${panel} ${key} (missing or invalid rate values)`);
        continue;
      }
      if (measured < values.length) gaps.push(`${panel} ${key} (${measured}/${values.length} measured)`);
      if (!gates.has(state)) gates.set(state, { steady: [], tau: [] });
      gates.get(state)![panel].push({ key, label: conditionLabel(key.slice(state.length + 1)), voltage, values });
    }
  }
  return { gates, omitted, gaps };
}

/** Interpolate a unique half crossing within a complete, monotonic sampled gate curve. */
export function halfCrossing(voltage: number[], values: (number | null)[]) {
  if (voltage.length < 2 || values.length !== voltage.length || !voltage.every(Number.isFinite)) return null;
  if (!values.every((v): v is number => v !== null && Number.isFinite(v) && v >= 0 && v <= 1)) return null;
  const last = values.length - 1;
  const xSign = Math.sign(voltage[last] - voltage[0]);
  const ySign = Math.sign(values[last] - values[0]);
  if (!xSign || (values[0] - 0.5) * (values[last] - 0.5) >= 0) return null;

  let crossing: number | null = null;
  for (let i = 1; i < values.length; i++) {
    const step = values[i] - values[i - 1];
    if (xSign * (voltage[i] - voltage[i - 1]) <= 0 || ySign * step < 0) return null;
    if (values[i] === 0.5) {
      if (crossing !== null) return null;
      crossing = voltage[i];
    } else if ((values[i - 1] - 0.5) * (values[i] - 0.5) < 0) {
      const t = (0.5 - values[i - 1]) / step;
      crossing = (1 - t) * voltage[i - 1] + t * voltage[i];
    }
  }
  if (crossing === null) return null;
  return { voltage: crossing, direction: xSign === ySign ? 'Increasing' : 'Decreasing' };
}

export function steadyStateCrossings(model: GateTables) {
  const steady = asTable(model.RATE_VALS_SS);
  const { gates } = planGateSeries({ STATES: model.STATES, RATE_VALS_SS: steady, RATE_VALS_V: model.RATE_VALS_V });
  const rows = [];
  for (const [gate, series] of gates) {
    for (const curve of series.steady) {
      const result = halfCrossing(curve.voltage, curve.values);
      if (result) rows.push({ gate, key: curve.key, condition: curve.label, ...result });
    }
  }
  const total = Object.values(steady).filter((values) => Array.isArray(values) && values.some(Number.isFinite)).length;
  return { rows, total };
}
