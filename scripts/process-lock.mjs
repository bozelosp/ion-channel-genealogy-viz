import fsSync from 'node:fs';
import path from 'node:path';
import { randomUUID } from 'node:crypto';

export function removeRecordSync(file) {
  try { fsSync.unlinkSync(file); } catch (error) {
    if (error.code !== 'ENOENT') throw error;
  }
}

function processIsAlive(pid) {
  if (!Number.isSafeInteger(pid) || pid <= 1) throw new Error('Invalid lock PID; leaving it untouched');
  try { process.kill(pid, 0); return true; } catch (error) {
    if (error.code === 'ESRCH') return false;
    throw error; // A permission failure is not proof that the owner is dead.
  }
}

export function acquireProcessLock(directory, label) {
  const token = randomUUID();
  const ownerName = `owner-${process.pid}-${token}`;
  const ownerPath = path.join(directory, ownerName);
  // Publish a complete, nonempty directory in one atomic rename. Unlike
  // mkdir + a shared PID filename, no empty acquisition window or reused
  // record name lets a stale reclaimer delete a new owner's lock.
  const prepared = fsSync.mkdtempSync(`${directory}-`);
  const record = path.join(prepared, ownerName);
  fsSync.writeFileSync(record, '', { flag: 'wx', mode: 0o600 });
  try {
    try {
      fsSync.renameSync(prepared, directory);
    } catch (error) {
      if (!['EEXIST', 'ENOTEMPTY'].includes(error.code)) throw error;
      const info = fsSync.lstatSync(directory);
      if (!info.isDirectory() || info.isSymbolicLink()) throw new Error('Lock is not a real directory');
      const names = fsSync.readdirSync(directory);
      for (const name of names) {
        const match = /^(?:owner|child)-(\d+)-[0-9a-f-]{36}$/.exec(name);
        const fileInfo = fsSync.lstatSync(path.join(directory, name));
        if (!match || !fileInfo.isFile() || fileInfo.isSymbolicLink()) {
          throw new Error('Invalid lock record; leaving it untouched');
        }
        if (processIsAlive(Number(match[1]))) throw new Error(`another ${label} (pid ${match[1]}) holds ${directory}`);
      }
      console.error(`Clearing stale ${label} lock`);
      // Only delete the exact dead records observed above. Every owner and
      // child has a unique filename; rmdir cannot remove a new nonempty lock.
      for (const name of names) removeRecordSync(path.join(directory, name));
      try { fsSync.rmdirSync(directory); } catch (error) {
        if (error.code !== 'ENOENT') throw error;
      }
      fsSync.renameSync(prepared, directory);
    }
  } finally {
    removeRecordSync(record);
    try { fsSync.rmdirSync(prepared); } catch (error) {
      if (error.code !== 'ENOENT') throw error;
    }
  }
  return {
    token,
    ownerPath,
    release() {
      removeRecordSync(ownerPath);
      try { fsSync.rmdirSync(directory); } catch (error) {
        if (!['ENOENT', 'ENOTEMPTY', 'EEXIST'].includes(error.code)) throw error;
      }
    },
  };
}
