/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author Herman Bergwerf <post@hbergwerf.nl>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

import { migrateDofParams, migrateSsaoParams } from './passes/params.js';

type PropsRecord = Record<string, unknown>;

const isRecord = (v: unknown): v is PropsRecord => typeof v === 'object' && v !== null && !Array.isArray(v);

/** The effects whose saved params map onto renamed ones (`passes/params.ts`) */
const EffectMigrations: Record<string, (params: unknown) => unknown> = {
  occlusion: migrateSsaoParams,
  dof: migrateDofParams,
};

/**
 * Saved canvas props with the old values of renamed params mapped onto the new ones, where the old meaning converts
 * exactly (graphics spec, effects.md §1; `migrateSsaoParams`, `migrateDofParams`). `props` is not changed
 */
export function migrateCanvas3DProps(props: unknown): unknown {
  if (!isRecord(props) || !isRecord(props.postprocessing)) return props;
  let postprocessing = props.postprocessing;
  for (const [id, migrate] of Object.entries(EffectMigrations)) {
    const effect = postprocessing[id];
    if (!isRecord(effect)) continue;
    const params = migrate(effect.params);
    if (params !== effect.params) postprocessing = { ...postprocessing, [id]: { ...effect, params } };
  }
  return postprocessing === props.postprocessing ? props : { ...props, postprocessing };
}
