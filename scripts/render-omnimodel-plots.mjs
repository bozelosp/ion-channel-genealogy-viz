#!/usr/bin/env node

import { spawn } from 'node:child_process';
import { promises as fs } from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import {
  assertWritableWithin,
  ensureRealDirectory,
  resolveWithin,
  safePathSegment,
} from './path-safety.mjs';
import { loadSupermodelJson } from './load-supermodel-json.mjs';

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);
const projectRoot = path.resolve(__dirname, '..');

function printUsage() {
  console.log(`Usage: node scripts/render-omnimodel-plots.mjs [options]

Options:
  --source <path>         Path to supermodel_data.json (default: supermodels/supermodel_data.json)
  --out-markdown <path>   Markdown root (default: public/data/omnimodels)
  --states <list>         Comma-separated list of gates to render (e.g., m,h)
  --overwrite             Re-render plots even if files exist
  --dry-run               Preview which plots would be generated
  --help                  Show this help message
`);
}

function parseArgs() {
  const args = process.argv.slice(2);
  const options = {
    source: path.resolve(projectRoot, 'supermodels', 'supermodel_data.json'),
    markdownDir: path.join(projectRoot, 'public', 'data', 'omnimodels'),
    statesFilter: null,
    overwrite: false,
    dryRun: false,
  };

  for (let i = 0; i < args.length; i += 1) {
    const arg = args[i];
    if (arg === '--source' && args[i + 1]) {
      options.source = path.resolve(args[i + 1]);
      i += 1;
    } else if (arg === '--out-markdown' && args[i + 1]) {
      options.markdownDir = path.resolve(args[i + 1]);
      i += 1;
    } else if (arg === '--states' && args[i + 1]) {
      options.statesFilter = new Set(
        args[i + 1]
          .split(',')
          .map((token) => token.trim())
          .filter(Boolean),
      );
      i += 1;
    } else if (arg === '--overwrite') {
      options.overwrite = true;
    } else if (arg === '--dry-run') {
      options.dryRun = true;
    } else if (arg === '--help' || arg === '-h') {
      printUsage();
      process.exit(0);
    } else {
      throw new Error(`Unknown argument: ${arg}`);
    }
  }

  return options;
}

function pathExists(p) {
  return fs
    .access(p)
    .then(() => true)
    .catch(() => false);
}

function conditionLabel(condition) {
  if (!condition) return 'baseline';
  const tokens = condition.split('_');
  // These are the temperatures used in the published rate tables. Other qualifiers keep their source names.
  if (['6.3', '23', '37'].includes(tokens.at(-1)) && tokens.every((token) => token.length > 0 && Number.isFinite(Number(token)))) {
    tokens[tokens.length - 1] += '°C';
    return tokens.join(' · ');
  }
  return condition;
}

export function planGateSeries(model, statesFilter = null) {
  const grids = model?.RATE_VALS_V ?? {};
  const declaredStates = Array.isArray(model?.STATES)
    ? model.STATES.filter((name) => typeof name === 'string' && name.length).sort((a, b) => b.length - a.length)
    : [];
  const gates = new Map();
  const omitted = [];
  const gaps = [];
  for (const [panel, table] of [['steady', model?.RATE_VALS_SS], ['tau', model?.RATE_VALS_TAU]]) {
    for (const [key, values] of Object.entries(table ?? {})) {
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
      gates.get(state)[panel].push({ label: conditionLabel(key.slice(state.length + 1)), voltage, values });
    }
  }
  return { gates, omitted, gaps };
}

function formatTitle(channel, modelName, stateName) {
  return `${modelName} – ${channel} – ${stateName} gate`;
}

function formatDuration(seconds) {
  if (!Number.isFinite(seconds)) return '?:??';
  const s = Math.max(0, Math.round(seconds));
  const m = Math.floor(s / 60);
  const rem = s % 60;
  if (m >= 60) {
    const h = Math.floor(m / 60);
    const mm = m % 60;
    return `${h}h ${mm}m`;
  }
  return `${m}:${rem.toString().padStart(2, '0')}`;
}

function createProgressTracker(total, label) {
  const start = Date.now();
  function update(current) {
    if (total === 0) return;
    const elapsed = (Date.now() - start) / 1000;
    const rate = current / Math.max(elapsed, 0.001);
    const remaining = total - current;
    const eta = remaining / Math.max(rate, 0.001);
    const percent = ((current / total) * 100).toFixed(1);
    const message = `${label}: ${current}/${total} (${percent}%) | ETA ${formatDuration(eta)}`;
    process.stdout.write(`\r${message.padEnd(80, ' ')}`);
    if (current === total) {
      process.stdout.write('\n');
    }
  }
  return { update };
}

function runPythonPlotter(payload) {
  const pythonCode = String.raw`import json, math, os, sys, tempfile, time
import pathlib

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

THEME_FACE = '#f8fafc'
THEME_GRID = {
    'color': '#cbd5f5',
    'linewidth': 0.7,
    'linestyle': '--',
    'alpha': 0.6,
}

plt.rcParams.update({
    'figure.dpi': 120,
    'savefig.dpi': 180,
    'axes.edgecolor': '#94a3b8',
    'axes.labelcolor': '#0f172a',
    'axes.titlesize': 14,
    'axes.labelsize': 12,
    'xtick.color': '#334155',
    'ytick.color': '#334155',
    'font.family': 'DejaVu Sans',
})

def format_seconds(value):
    if value is None or not math.isfinite(value):
        return '?:??'
    value = max(0, int(round(value)))
    minutes, seconds = divmod(value, 60)
    if minutes >= 60:
        hours, minutes = divmod(minutes, 60)
        return f"{hours}h {minutes}m"
    return f"{minutes}:{seconds:02d}"

def render_state(fig_cfg):
    steady_series = fig_cfg['steady']
    tau_series = fig_cfg['tau']
    conditions = list(dict.fromkeys(series['label'] for series in steady_series + tau_series))
    palette = plt.get_cmap('tab10' if len(conditions) <= 10 else 'tab20')
    colors = {label: palette(index % palette.N) for index, label in enumerate(conditions)}
    outfile = pathlib.Path(fig_cfg['output'])
    outfile.parent.mkdir(parents=True, exist_ok=True)

    fig, (ax_ss, ax_tau) = plt.subplots(1, 2, figsize=fig_cfg['figsize'], constrained_layout=True)
    for ax in (ax_ss, ax_tau):
        ax.set_facecolor(THEME_FACE)
        ax.grid(**THEME_GRID)
        for spine in ax.spines.values():
            spine.set_alpha(0.4)

    for series in steady_series:
        ax_ss.plot(
            series['voltage'],
            series['values'],
            label=series['label'],
            color=colors[series['label']],
            linewidth=2.3,
            solid_capstyle='round',
        )

    ax_ss.set_title('Steady-state activation')
    ax_ss.set_xlabel('Membrane voltage (mV)')
    ax_ss.set_ylabel('Steady-state value')
    measured = [value for series in steady_series for value in series['values'] if value is not None]
    low = min([0] + measured)
    high = max([1] + measured)
    margin = (high - low) * 0.05
    ax_ss.set_ylim(low - margin, high + margin)
    if low < 0 or high > 1:
        ax_ss.axhspan(0, 1, color='#64748b', alpha=0.1)

    tau_y_min = math.inf
    tau_y_max = 0
    for series in tau_series:
        values = series['values']
        ax_tau.plot(
            series['voltage'],
            values,
            label=series['label'],
            color=colors[series['label']],
            linewidth=2.3,
            solid_capstyle='round',
        )
        measured = [value for value in values if value is not None]
        tau_y_min = min(tau_y_min, min(measured))
        tau_y_max = max(tau_y_max, max(measured))

    ax_tau.set_title('Time constant (ms)')
    ax_tau.set_xlabel('Membrane voltage (mV)')
    ax_tau.set_ylabel('Tau (ms)')

    if tau_series and tau_y_min > 0 and tau_y_max / tau_y_min > 25:
        ax_tau.set_yscale('log')
        ax_tau.yaxis.set_major_formatter(ScalarFormatter())
    elif tau_y_min >= 0:
        ax_tau.set_ylim(bottom=0)

    for ax in (ax_ss, ax_tau):
        handles, labels = ax.get_legend_handles_labels()
        if handles:
            ax.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, -0.18),
                      ncol=min(2, len(labels)), frameon=False, fontsize=8)

    fig.suptitle(fig_cfg['title'], fontsize=16, color='#0f172a')
    descriptor, temporary = tempfile.mkstemp(
        prefix=f'.{outfile.name}.',
        suffix='.tmp.png',
        dir=outfile.parent,
    )
    os.close(descriptor)
    try:
        fig.savefig(temporary, format='png', bbox_inches='tight', facecolor='white')
        os.chmod(temporary, 0o644)
        os.replace(temporary, outfile)
    finally:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        plt.close(fig)

config = json.loads(sys.stdin.read())
states = config['states']
start = time.time()
for idx, state_cfg in enumerate(states, start=1):
    render_state(state_cfg)
    elapsed = max(time.time() - start, 1e-6)
    rate = idx / elapsed
    remaining = len(states) - idx
    eta = remaining / rate if rate > 0 else 0
    sys.stdout.write(f"Rendering omnimodel plots: {idx}/{len(states)} (ETA {format_seconds(eta)})\r")
    sys.stdout.flush()
if states:
    sys.stdout.write("\n")
`;

  return new Promise((resolve, reject) => {
    const child = spawn('python3', ['-c', pythonCode], {
      stdio: ['pipe', 'pipe', 'inherit'],
    });

    child.on('error', reject);
    child.stdout.on('data', (data) => {
      process.stdout.write(data);
    });
    child.on('close', (code) => {
      if (code === 0) {
        resolve();
      } else {
        reject(new Error(`Python renderer failed with exit code ${code}`));
      }
    });

    child.stdin.on('error', (error) => { if (error.code !== 'EPIPE') reject(error); });
    child.stdin.end(JSON.stringify(payload));
  });
}

async function main() {
  const options = parseArgs();
  const dataset = loadSupermodelJson(options.source);
  const markdownRoot = await ensureRealDirectory(options.markdownDir, 'markdown root');

  const targetStates = options.statesFilter;
  const plannedStates = [];
  const pythonPayload = { states: [] };

  for (const [channel, models] of Object.entries(dataset)) {
    if (!models || typeof models !== 'object') continue;
    const safeChannel = safePathSegment(channel, 'channel');

    for (const [modelName, modelData] of Object.entries(models)) {
      const safeModelName = safePathSegment(modelName, 'model name');
      const { gates, omitted, gaps } = planGateSeries(modelData, targetStates);
      if (omitted.length) {
        console.warn(`Omitted ${channel}/${modelName}: ${omitted.join(', ')}`);
      }
      if (gaps.length) console.warn(`Gaps in ${channel}/${modelName}: ${gaps.join(', ')}`);
      for (const [stateName, { steady, tau }] of gates) {
        const safeStateName = safePathSegment(stateName, 'state name');
        const markdownDir = resolveWithin(markdownRoot, safeChannel, safeModelName);
        const imagesDir = resolveWithin(markdownDir, 'images');
        const outputPath = resolveWithin(imagesDir, `${safeStateName}_summary.png`);
        await assertWritableWithin(markdownRoot, imagesDir, 'plot output directory');
        await assertWritableWithin(markdownRoot, outputPath, 'plot output file');

        const destinationExists = await pathExists(outputPath);
        if (destinationExists && !options.overwrite) {
          continue;
        }

        plannedStates.push({ channel, modelName, stateName, outputPath });
        pythonPayload.states.push({
          title: formatTitle(channel, modelName, stateName),
          output: outputPath,
          figsize: [8.5, 4.5],
          steady,
          tau,
        });
      }
    }
  }

  if (options.dryRun) {
    if (plannedStates.length === 0) {
      console.log('No plots queued (dry run).');
    } else {
      console.log('Planned omnimodel plots:');
      plannedStates.forEach((item) => {
        console.log(` - ${item.channel}/${item.modelName} [${item.stateName}] -> ${item.outputPath}`);
      });
    }
    return;
  }

  if (pythonPayload.states.length === 0) {
    console.log('No plots queued (existing files up to date or no matching states).');
    return;
  }

  const queueProgress = createProgressTracker(plannedStates.length, 'Queuing omnimodel plots');
  plannedStates.forEach((_, index) => queueProgress.update(index + 1));
  queueProgress.update(plannedStates.length);

  await runPythonPlotter(pythonPayload);
  console.log(`Rendered ${pythonPayload.states.length} omnimodel plot(s).`);
}

if (process.argv[1] && path.resolve(process.argv[1]) === __filename) {
  main().catch((error) => {
    console.error('Failed to render omnimodel plots:', error.message ?? error);
    process.exitCode = 1;
  });
}
