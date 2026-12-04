import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import test from 'node:test';
import { earliestDatedNodes, incidentLinkLookup, mostSimilarEarlierNeighbor, recordedYear, totalCopies } from '../lib/graphModels.ts';
import { searchGraph } from '../lib/graphSearch.ts';

const readData = async (name) => JSON.parse(await readFile(new URL(`../public/data/${name}`, import.meta.url), 'utf8'));
const full = await readData('network_data.json');
const initial = await readData('network_data_initial.json');
const nodeIds = new Set(initial.nodes.map((node) => node.id));

test('ModelDB entry links select the exact accession in visible representatives and copies', () => {
  const nodes = [
    { id: 1, original_model: { modelDB_dir: '2796' } },
    { id: 2, original_model: { modelDB_dir: '27960' }, identical_models: [{ modelDB_dir: 2796 }] },
    { id: 3, label: 'https://modeldb.science/2796', original_model: { modelDB_dir: '27960' } },
    { id: 4, identical_models: [{ modelDB_dir: '2796' }] },
  ];
  const visible = new Set(['1', '2', '3']);
  assert.deepEqual([...searchGraph(nodes, visible, ' 2 ')], ['2']);
  assert.equal(searchGraph(nodes, visible, '4').size, 0);
  for (const link of ['https://modeldb.science/2796', 'ModelDB.science/2796/?tab=1#files']) {
    assert.deepEqual([...searchGraph(nodes, visible, link)], ['1', '2']);
  }
});

test('filename searches include original and identical-copy filenames within the visible graph', () => {
  const nodes = [
    { id: 1, original_model: { mod_filename: 'H.mod' } },
    { id: 2, original_model: { mod_filename: 'ih.mod' }, identical_models: [{ mod_filename: 'na.mod' }] },
    { id: 3, original_model: { mod_filename: 'h.mod' } },
  ];
  const visible = new Set(['1', '2']);
  assert.deepEqual([...searchGraph(nodes, visible, ' h.MOD ')], ['1']);
  assert.deepEqual([...searchGraph(nodes, visible, 'na.mod')], ['2']);
  assert.equal(searchGraph(nodes, visible, 'na').size, 0);
  assert.equal(searchGraph(nodes, new Set(), 'h.mod').size, 0);
});

test('the full graph can find ModelDB entries outside the two-copy dataset', () => {
  const ids = (nodes) => new Set(nodes.map((node) => String(node.id)));
  const node = full.nodes.find((node) => node.original_model.unique_modelDB_mod_id === '119266_kaprox-ID-1');
  assert.ok(node);
  assert.ok(searchGraph(full.nodes, ids(full.nodes), '119266').has(String(node.id)));
  assert.equal(searchGraph(initial.nodes, ids(initial.nodes), '119266').has(String(node.id)), false);
});

test('initial graph retains every two-copy node and all edges between them, without changing weights', () => {
  const expected = full.nodes.filter((node) => 1 + node.identical_models.length >= 2);
  assert.deepEqual(initial.nodes.map((node) => node.id), expected.map((node) => node.id));
  assert.equal(nodeIds.size, expected.length);
  assert.deepEqual(initial.links, full.links
    .filter((link) => nodeIds.has(link.source) && nodeIds.has(link.target))
    .map(({ source, target, weight }) => ({ source, target, weight })));
});

test('compact metadata retains displayed, searchable, exported, and ancestor-selection fields', () => {
  const originals = new Map(full.nodes.map((node) => [node.id, node]));
  for (const node of initial.nodes) {
    const original = originals.get(node.id);
    assert.equal(node.label, original.label);
    assert.equal(node.num_of_identicals, original.num_of_identicals);
    assert.equal(node.identical_models.length, original.identical_models.length);
    for (const key of ['mod_filepath', 'mod_filename', 'unique_modelDB_mod_id', 'modelDB_dir', 'ICG', 'ion_class', 'Supermodel 1', 'Supermodel 2', 'Year', 'Authors']) {
      assert.deepEqual(node.original_model[key], original.original_model[key], `${node.id}: ${key}`);
    }
    node.identical_models.forEach((model, index) => {
      for (const key of ['mod_filepath', 'mod_filename', 'unique_modelDB_mod_id', 'modelDB_dir', 'ICG', 'Year']) {
        assert.deepEqual(model[key], original.identical_models[index][key], `${node.id}: copy ${index}: ${key}`);
      }
    });
  }
});

test('a representative and one identical file make two copies', () => {
  const pair = initial.nodes.find((node) => node.original_model.unique_modelDB_mod_id === '7399_kdr-ID-1');
  assert.equal(pair.num_of_identicals, 1);
  assert.equal(pair.identical_models[0].unique_modelDB_mod_id, '7400_kdr-ID-1');
  assert.equal(totalCopies(pair), 2);
  assert.equal(full.nodes.reduce((sum, node) => sum + totalCopies(node), 0), 11379);
});

test('tracing uses recorded dates and preserves tied earliest years', () => {
  const undated = initial.nodes.filter((node) =>
    ['184182_NaTs-ID-1', '184319_NaTa-ID-1'].includes(node.original_model.unique_modelDB_mod_id));
  assert.equal(undated.length, 2);
  assert.deepEqual(earliestDatedNodes(undated), []);
  const dated = ['1989', 1989, 2001].map((Year, id) => ({ id, original_model: { Year } }));
  assert.deepEqual(earliestDatedNodes([...undated, ...dated]), dated.slice(0, 2));
  assert.equal(recordedYear({ id: 1, original_model: { Year: '1989?' } }), undefined);
});

test('single-model comparison uses the strongest visible strictly earlier link, including the cutoff', () => {
  const nodes = [2008, 2000, 1999, 2008, null, 1980].map((Year, id) => ({ id, original_model: { Year } }));
  const byId = new Map(nodes.map((n) => [String(n.id), n]));
  const visible = new Set(['0', '1', '2', '3', '4']);
  const links = [
    { source: nodes[1], target: nodes[0], weight: 90 },
    { source: 0, target: 2, weight: 89 },
    { source: 3, target: 0, weight: 100 },
    { source: 0, target: 4, weight: 99 },
    { source: 5, target: 0, weight: 95 },
  ];
  const incident = incidentLinkLookup(links);
  for (const node of nodes) {
    for (const threshold of [75, 90, 91]) {
      assert.equal(mostSimilarEarlierNeighbor(node, incident(node.id), byId, visible, threshold),
        mostSimilarEarlierNeighbor(node, links, byId, visible, threshold));
    }
  }
  assert.equal(mostSimilarEarlierNeighbor(nodes[0], links, byId, visible, 90), nodes[1]);
  assert.equal(mostSimilarEarlierNeighbor(nodes[0], links, byId, visible, 91), undefined);
  assert.equal(mostSimilarEarlierNeighbor(nodes[4], links, byId, visible, 75), undefined);
});

test('per-group layout tables retain every candidate and exact coordinate', async () => {
  const layouts = await readData('fixed_location_circles.json');
  for (let count = 2; count <= 25; count++) {
    assert.deepEqual(await readData(`fixed-location-circles/${count}.json`), layouts[count]);
  }
});
