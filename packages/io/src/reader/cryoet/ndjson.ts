/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Ludovic Autin <autin@scripps.edu>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task, type RuntimeContext } from '@molstar/core/task';
import type { StringLike } from '@molstar/core/util/string-like';
import { Tokenizer } from '../common/text/tokenizer.js';
import { ReaderResult as Result } from '../result.js';

// from https://chanzuckerberg.github.io/cryoet-data-portal/stable/cryoet_data_portal_docsite_data.html#annotations

interface OrientedPoint {
  readonly type: 'orientedPoint';
  readonly location: {
    readonly x: number;
    readonly y: number;
    readonly z: number;
  };
  readonly xyz_rotation_matrix: [[number, number, number], [number, number, number], [number, number, number]];
}

interface Point {
  readonly type: 'point';
  readonly location: {
    readonly x: number;
    readonly y: number;
    readonly z: number;
  };
}

/** A point of one instance of a segmented object: points of the same `instance_id` are of the same one */
interface InstancePoint {
  readonly type: 'instancePoint';
  readonly location: {
    readonly x: number;
    readonly y: number;
    readonly z: number;
  };
  readonly instance_id: number;
}

export type CryoEtDataPortalNdjsonRecord = OrientedPoint | Point | InstancePoint;

function isSupportedRecord(record: any): record is CryoEtDataPortalNdjsonRecord {
  return record?.type === 'orientedPoint' || record?.type === 'point' || record?.type === 'instancePoint';
}

/** The records the reader reads, in the file's order; the lines it does not are the result's warnings, by type */
export interface CryoEtDataPortalNdjsonFile {
  readonly records: ReadonlyArray<CryoEtDataPortalNdjsonRecord>;
}

/** How many lines were not read, a warning a type */
function getUnreadWarnings(unread: ReadonlyMap<string | undefined, number>) {
  return Array.from(unread, ([type, count]) => {
    const lines = `${count} line${count === 1 ? '' : 's'}`;
    return type === undefined ? `${lines} without a type not read` : `${lines} of type '${type}' not read`;
  });
}

async function parseInternal(data: StringLike, ctx: RuntimeContext) {
  const tokenizer = Tokenizer(data);
  const records: CryoEtDataPortalNdjsonRecord[] = [];
  const unread = new Map<string | undefined, number>();
  let prevPosition = 0;

  while (tokenizer.tokenEnd < tokenizer.length) {
    if (tokenizer.position - prevPosition > 100000 && ctx.shouldUpdate) {
      prevPosition = tokenizer.position;
      await ctx.update({ current: tokenizer.position, max: tokenizer.length });
    }

    const { lineNumber } = tokenizer;
    const line = Tokenizer.readLine(tokenizer).trim();
    if (!line) continue;

    let parsed: any;
    try {
      parsed = JSON.parse(line);
    } catch {
      return Result.error<CryoEtDataPortalNdjsonFile>(`Not a JSON record: '${line.slice(0, 80)}'`, lineNumber);
    }
    if (isSupportedRecord(parsed)) {
      records.push(parsed);
    } else {
      const type = typeof parsed?.type === 'string' ? (parsed.type as string) : undefined;
      unread.set(type, (unread.get(type) ?? 0) + 1);
    }
  }

  if (records.length === 0) {
    return Result.error<CryoEtDataPortalNdjsonFile>('No readable CryoET Data Portal ndjson records were found.');
  }

  return Result.success({ records }, getUnreadWarnings(unread));
}

export function parseCryoEtDataPortalNdjson(data: StringLike) {
  return Task.create<Result<CryoEtDataPortalNdjsonFile>>('Parse CryoET Data Portal ndjson', async (ctx) => {
    return await parseInternal(data, ctx);
  });
}
