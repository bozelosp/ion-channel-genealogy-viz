import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { promises as fs } from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import test from 'node:test';
import { catalogChecksum, checksumName, replaceReportCatalog } from './report-catalog.mjs';

async function fixture(t) {
  const root = await fs.realpath(await fs.mkdtemp(path.join(os.tmpdir(), 'icg-catalog-')));
  t.after(() => fs.rm(root, { force: true, recursive: true }));
  const index = path.join(root, 'index.json');
  const reports = path.join(root, 'reports');
  async function write(indexPath, dir, rate, slug = 'one') {
    await fs.writeFile(indexPath, JSON.stringify([{ channel: 'K', routeSlug: slug }]));
    await fs.mkdir(path.join(dir, 'k'), { recursive: true });
    await fs.writeFile(path.join(dir, 'k', slug + '.json'), JSON.stringify({ rate }));
  }
  async function check(rate, slug = 'one') {
    const indexBytes = await fs.readFile(index);
    assert.deepEqual(JSON.parse(indexBytes), [{ channel: 'K', routeSlug: slug }]);
    assert.deepEqual(JSON.parse(await fs.readFile(path.join(reports, 'k', slug + '.json'))), { rate });
    assert.equal(await fs.readFile(path.join(reports, checksumName), 'utf8'), await catalogChecksum(indexBytes, reports));
  }
  await replaceReportCatalog(index, reports, false, (indexPath, dir) => write(indexPath, dir, 1));
  return { root, index, reports, write, check };
}

test('the previous report catalog remains readable while staging and after a failed regeneration', async (t) => {
  const f = await fixture(t);
  await assert.rejects(replaceReportCatalog(f.index, f.reports, false, async (index, reports) => {
    await f.write(index, reports, 2);
    await f.check(1);
    await assert.rejects(replaceReportCatalog(f.index, f.reports, false, () => assert.fail('competing write')), /another catalog generation/);
    throw new Error('incomplete source');
  }), /incomplete source/);
  await f.check(1);

  await fs.writeFile(path.join(f.reports, 'notes.txt'), 'keep');
  await replaceReportCatalog(f.index, f.reports, false, async (index, dir) => {
    await f.write(index, dir, 3, 'two');
    await fs.writeFile(path.join(f.reports, 'notes.txt'), 'edited during regeneration');
    await fs.writeFile(path.join(f.reports, 'new-notes.txt'), 'new during regeneration');
  });
  await f.check(3, 'two');
  await assert.rejects(fs.access(path.join(f.reports, 'k', 'one.json')), { code: 'ENOENT' });
  assert.equal(await fs.readFile(path.join(f.reports, 'notes.txt'), 'utf8'), 'edited during regeneration');
  assert.equal(await fs.readFile(path.join(f.reports, 'new-notes.txt'), 'utf8'), 'new during regeneration');
});

test('a failed index rename restores the old pair and leaves the completed generation retryable', async (t) => {
  const f = await fixture(t);
  const rename = fs.rename;
  try {
    await assert.rejects(replaceReportCatalog(f.index, f.reports, false, async (file, dir) => {
      await f.write(file, dir, 2);
      fs.rename = async (from, to) => {
        if (from === file && to === f.index) throw new Error('index unavailable');
        return rename(from, to);
      };
    }), /index unavailable/);
  } finally {
    fs.rename = rename;
  }
  await f.check(1);
  await replaceReportCatalog(f.index, f.reports, false, async (file, dir) => {
    await f.check(2);
    await f.write(file, dir, 3);
  });
  await f.check(3);
});

test('retry finishes an interrupted catalog switch before accepting another generation', async (t) => {
  const f = await fixture(t);
  const moduleUrl = new URL('./report-catalog.mjs', import.meta.url).href;
  const child = spawnSync(process.execPath, ['--input-type=module', '-e', `
    import { promises as fs } from 'node:fs';
    import path from 'node:path';
    import { replaceReportCatalog } from ${JSON.stringify(moduleUrl)};
    const [index, reports] = process.argv.slice(1);
    const rename = fs.rename.bind(fs);
    fs.rename = async (from, to) => {
      await rename(from, to);
      if (to === reports) process.kill(process.pid, 'SIGKILL');
    };
    await replaceReportCatalog(index, reports, false, async (file, root) => {
      await fs.writeFile(file, JSON.stringify([{ channel: 'K', routeSlug: 'one' }]));
      await fs.mkdir(path.join(root, 'k'), { recursive: true });
      await fs.writeFile(path.join(root, 'k', 'one.json'), '{"rate":2}');
    });
  `, f.index, f.reports]);
  assert.equal(child.signal, 'SIGKILL', child.stderr.toString());
  await assert.rejects(fs.access(f.index), { code: 'ENOENT' });
  await replaceReportCatalog(f.index, f.reports, false, async (file, dir) => {
    await f.check(2);
    await f.write(file, dir, 3);
  });
  await f.check(3);
});
