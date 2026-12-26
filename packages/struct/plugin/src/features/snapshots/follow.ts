/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `snapshot.follow-link`'s run (plugin › Session › Snapshots), a chunk of its own: a visual's link shows its step (with
// the step's on-load links), else runs its commands through the link table as `link`, a failure said
// (`struct.snapshot.link-failed`).

import type { GestureLink } from '../../behaviors/types.js';
import { GivenUp, type SnapshotsModel } from './model.js';

export async function followLink(model: SnapshotsModel, link: GestureLink) {
  if (link.snapshotKey) {
    const ran = await model.apply(link.snapshotKey);
    if (!ran) return { changed: false, data: { ran: [] }, message: GivenUp };
    return { data: { ran }, message: `Showing "${link.snapshotKey}"` };
  }
  const ran = await model.runLinks(link.commands, 'struct.snapshot.link-failed', 'a visual');
  const changed = ran.length > 0;
  return { changed, data: { ran }, message: changed ? 'Followed the link' : 'The link runs nothing' };
}
