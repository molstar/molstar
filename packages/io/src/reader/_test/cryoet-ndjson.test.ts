/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Ludovic Autin <autin@scripps.edu>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, test } from 'vitest';
import { parseCryoEtDataPortalNdjson } from '../cryoet/ndjson.js';

test('parses CryoET Data Portal ndjson records', async () => {
  const data = [
    JSON.stringify({ type: 'point', location: { x: 1, y: 2, z: 3 } }),
    JSON.stringify({
      type: 'orientedPoint',
      location: { x: 4, y: 5, z: 6 },
      xyz_rotation_matrix: [
        [1, 0, 0],
        [0, 0, -1],
        [0, 1, 0],
      ],
    }),
  ].join('\n');

  const parsed = await parseCryoEtDataPortalNdjson(data).run();
  if (parsed.isError) throw new Error(parsed.message);

  expect(parsed.result.records).toHaveLength(2);
  expect(parsed.result.records[0].type).toBe('point');
  expect(parsed.result.records[1].type).toBe('orientedPoint');
  expect(parsed.result.records[1].location).toEqual({ x: 4, y: 5, z: 6 });
});

test('reads instance points with the id of their instance', async () => {
  const data = [
    JSON.stringify({ type: 'instancePoint', location: { x: 1, y: 2, z: 3 }, instance_id: 7 }),
    JSON.stringify({ type: 'point', location: { x: 4, y: 5, z: 6 } }),
  ].join('\n');

  const parsed = await parseCryoEtDataPortalNdjson(data).run();
  if (parsed.isError) throw new Error(parsed.message);

  expect(parsed.result.records).toEqual([
    { type: 'instancePoint', location: { x: 1, y: 2, z: 3 }, instance_id: 7 },
    { type: 'point', location: { x: 4, y: 5, z: 6 } },
  ]);
  expect(parsed.warnings).toEqual([]);
});

test('says how many lines it did not read, by type', async () => {
  const data = [
    JSON.stringify({ type: 'sphere', location: { x: 0, y: 0, z: 0 } }),
    JSON.stringify({ type: 'point', location: { x: 1, y: 2, z: 3 } }),
    '',
    JSON.stringify({ type: 'sphere', location: { x: 0, y: 0, z: 0 } }),
    JSON.stringify({ location: { x: 0, y: 0, z: 0 } }),
  ].join('\n');

  const parsed = await parseCryoEtDataPortalNdjson(data).run();
  if (parsed.isError) throw new Error(parsed.message);

  expect(parsed.result.records).toHaveLength(1);
  expect(parsed.warnings).toEqual(["2 lines of type 'sphere' not read", '1 line without a type not read']);
});

test('a line that is not JSON is an error with its line number, not a throw', async () => {
  const point = JSON.stringify({ type: 'point', location: { x: 1, y: 2, z: 3 } });
  const broken = '{"type":"point","location":{"x":1,';
  for (const newline of ['\n', '\r\n']) {
    // the empty line counts; the last line cut short, as in a partial download
    const parsed = await parseCryoEtDataPortalNdjson([point, '', point, broken].join(newline)).run();
    if (!parsed.isError) throw new Error('expected an error');
    expect(parsed.line).toBe(4);
    expect(parsed.toString()).toBe(`[Line 4] Not a JSON record: '${broken}'`);
  }
  const first = await parseCryoEtDataPortalNdjson(`${broken}\n${point}`).run();
  expect(first.isError && first.line).toBe(1);
});

test('a file with no record it reads is an error', async () => {
  const parsed = await parseCryoEtDataPortalNdjson(JSON.stringify({ type: 'sphere' })).run();
  expect(parsed.isError).toBe(true);
});
