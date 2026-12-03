import { createHash } from 'node:crypto';
import { promises as fs } from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { acquireProcessLock } from './process-lock.mjs';
import { assertWritableWithin, ensureRealDirectory, resolveWithin, safePathSegment } from './path-safety.mjs';

const projectRoot = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const publicRoot = path.join(projectRoot, 'public');
export const checksumName = 'catalog.sha256';

async function exists(file) {
  try { await fs.lstat(file); return true; } catch (error) {
    if (error.code === 'ENOENT') return false;
    throw error;
  }
}

function reportPath(root, { channel, routeSlug }) {
  return resolveWithin(root, safePathSegment(channel, 'channel').toLowerCase(), safePathSegment(routeSlug, 'route slug') + '.json');
}

export async function catalogChecksum(indexBytes, reportsRoot) {
  const digest = createHash('sha256').update(indexBytes).update('\0');
  for (const entry of JSON.parse(indexBytes)) {
    const file = reportPath(reportsRoot, entry);
    digest.update(await fs.readFile(file)).update('\0');
  }
  return digest.digest('hex') + '\n';
}

function scratchFor(file) {
  const parent = path.dirname(file);
  const base = parent === publicRoot || parent.startsWith(publicRoot + path.sep) ? projectRoot : parent;
  return path.join(base, '.tmp', 'omnimodel-generation');
}

// Write on each output's filesystem. A complete staged pair and the ready
// marker survive interruption. The public index is installed last.
export async function replaceReportCatalog(indexFile, reportsRoot, clean, writeStaged) {
  if (indexFile === reportsRoot || indexFile.startsWith(reportsRoot + path.sep) ||
      reportsRoot.startsWith(indexFile + path.sep)) {
    throw new Error('Report index and report directory must have separate paths');
  }
  for (const target of [indexFile, reportsRoot]) {
    const parent = await ensureRealDirectory(path.dirname(target), 'output parent');
    await assertWritableWithin(parent, target, 'catalog output');
    if (await exists(target)) {
      const info = await fs.lstat(target);
      if (target === indexFile ? !info.isFile() : !info.isDirectory()) {
        throw new Error('Expected a regular index file and a report directory');
      }
    }
  }
  const key = createHash('sha256').update(indexFile + '\0' + reportsRoot).digest('hex');
  const indexScratch = scratchFor(indexFile);
  const reportScratch = scratchFor(reportsRoot);
  const indexState = path.join(indexScratch, key);
  const reportState = path.join(reportScratch, key);
  const nextIndex = path.join(indexState, 'next-index');
  const oldIndex = path.join(indexState, 'old-index');
  const nextReports = path.join(reportState, 'next-reports');
  const oldReports = path.join(reportState, 'old-reports');
  const ready = path.join(reportState, 'ready');
  const states = [...new Set([indexState, reportState])];
  const locks = [];

  async function clearStages() {
    for (const dir of states) await fs.rm(dir, { recursive: true, force: true });
  }
  async function finish() {
    try {
      if (await exists(nextReports)) {
        if (await exists(indexFile)) await fs.rename(indexFile, oldIndex);
        if (await exists(reportsRoot)) await fs.rename(reportsRoot, oldReports);
        if (await exists(oldReports) && await fs.readFile(ready, 'utf8') === 'preserve') {
          // Read unrelated files after detaching the old directory so edits
          // made during the generation are carried into the replacement.
          const previous = await exists(oldIndex) ? JSON.parse(await fs.readFile(oldIndex)) : [];
          const next = JSON.parse(await fs.readFile(nextIndex));
          const managed = new Set([...previous, ...next].map((entry) => reportPath(oldReports, entry)));
          managed.add(path.join(oldReports, checksumName));
          await fs.cp(oldReports, nextReports, { recursive: true, verbatimSymlinks: true, filter: (file) => !managed.has(file) });
        }
        await fs.rename(nextReports, reportsRoot);
      }
      if (await exists(nextIndex)) await fs.rename(nextIndex, indexFile);
    } catch (error) {
      // On an ordinary I/O error, expose the previous generation again.
      // A hard interruption leaves the completed staging pair for retry.
      if (!await exists(nextReports) && await exists(reportsRoot)) await fs.rename(reportsRoot, nextReports);
      if (await exists(oldReports)) await fs.rename(oldReports, reportsRoot);
      if (await exists(oldIndex)) await fs.rename(oldIndex, indexFile);
      throw error;
    }
    // Retire the marker before deleting backups on either filesystem.
    await fs.unlink(ready);
    await clearStages();
  }
  try {
    for (const root of [...new Set([indexScratch, reportScratch])].sort()) {
      await ensureRealDirectory(root, 'catalog work directory');
      locks.push(acquireProcessLock(path.join(root, 'write.lock'), 'catalog generation'));
      await assertWritableWithin(root, path.join(root, key), 'staging directory');
    }
    if (await exists(ready)) await finish();
    await clearStages();
    for (const dir of states) await fs.mkdir(dir, { mode: 0o700 });
    try {
      await fs.mkdir(nextReports);
      await writeStaged(nextIndex, nextReports);
      const checksumPath = await assertWritableWithin(nextReports, path.join(nextReports, checksumName), 'catalog checksum');
      await fs.writeFile(checksumPath, await catalogChecksum(await fs.readFile(nextIndex), nextReports));
      await fs.writeFile(ready, clean ? 'clean' : 'preserve', { flag: 'wx' });
    } catch (error) {
      await clearStages();
      throw error;
    }
    await finish();
  } finally {
    for (const lock of locks.reverse()) lock.release();
  }
}
