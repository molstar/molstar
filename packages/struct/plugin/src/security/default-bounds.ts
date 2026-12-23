/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bounds' values (`_spec/security.md`, Security › Bounds), apart from their checks (`bounds.ts`): the configuration
// reads them at the start, the checks load with what reads a file.

/** `config.security.bounds`: what a file may size. */
export interface SecurityBounds {
  /** A session tree, decoded: 256 MB. */
  readonly sessionBytes: number;
  /** A v5 session's JSON before translation: 256 MB. */
  readonly v5JsonBytes: number;
  /** Nesting depth of a tree: 512 (the tree core's reader bound). */
  readonly treeDepth: number;
  /** Nesting depth of a query: 64. */
  readonly queryDepth: number;
  /** Nodes in a session: 2,000,000. */
  readonly nodes: number;
  /** One string (a label, a title, a description), in UTF-8 bytes: 1 MB. */
  readonly stringBytes: number;
  /** Snapshots in a session: 10,000. */
  readonly snapshots: number;
  /** Issues kept for one node in one open: 100. */
  readonly issuesPerNode: number;
  /** Places kept per code in one open: the first 10. */
  readonly placesPerCode: number;
  /** An archive's entries: 1,000. */
  readonly archiveEntries: number;
  /** An archive's entries expanded together: 256 MB (a session's is `config.session.maxHeldBytes`). */
  readonly archiveBytes: number;
  /** One entry expanded: 64 MB (a data file's: 1 GB, `archiveDataEntryBytes`). */
  readonly archiveEntryBytes: number;
  /** One data file entry expanded: 1 GB. */
  readonly archiveDataEntryBytes: number;
  /** Expanded over compressed, above `archiveRatioFloor`: 200. */
  readonly archiveRatio: number;
  /** 64 KB. */
  readonly archiveRatioFloor: number;
  /** A name's length: 256. */
  readonly archiveNameLength: number;
  /** A file or data a load is given (picked, dropped, passed), before it is read: 1 GB. */
  readonly dataFileBytes: number;
}

const MB = 1024 * 1024;

export const DefaultSecurityBounds: SecurityBounds = {
  sessionBytes: 256 * MB,
  v5JsonBytes: 256 * MB,
  treeDepth: 512,
  queryDepth: 64,
  nodes: 2_000_000,
  stringBytes: MB,
  snapshots: 10_000,
  issuesPerNode: 100,
  placesPerCode: 10,
  archiveEntries: 1000,
  archiveBytes: 256 * MB,
  archiveEntryBytes: 64 * MB,
  archiveDataEntryBytes: 1024 * MB,
  archiveRatio: 200,
  archiveRatioFloor: 64 * 1024,
  archiveNameLength: 256,
  dataFileBytes: 1024 * MB,
};
