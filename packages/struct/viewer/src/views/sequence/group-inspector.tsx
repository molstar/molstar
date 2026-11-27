/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's group inspectors (viewer › Sequence, Trajectory): the Sequence node's and the frame row's, their chunk
// (`inspectors.ts`) loaded at the first pick of either row.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { type Child, For, Show } from '@molstar/ui/dom';
import type { StructResult } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';
import { pickedGroup } from '../trajectory/frame-rows.js';
import { loadGroupInspectors } from './sequence-band.js';

/** The loaded group inspectors' chunk (once a viewer picked a Sequence or frame row). */
const GroupInspectors = new State<Awaited<ReturnType<typeof loadGroupInspectors>> | undefined>(undefined);

/** A Sequence or frame row's inspector (viewer › Sequence, Trajectory): its chunk loaded at the first pick. */
export function GroupInspector(props: {
  ctx: StructViewContext;
  structure: string;
  group: string;
  run(id: string, args?: object): Promise<StructResult>;
}) {
  if (!GroupInspectors.value) void loadGroupInspectors().then((m) => GroupInspectors.set(m));
  const run = (id: string, args: object = {}) => props.run(id, args);
  return (
    <Show when={GroupInspectors}>
      {(m) =>
        props.group === 'sequence' ? (
          <m.SequenceInspector plugin={props.ctx.plugin} structure={props.structure} run={run} />
        ) : (
          <m.FramesInspector plugin={props.ctx.plugin} structure={props.structure} run={run} />
        )
      }
    </Show>
  );
}

/** The picked row's group inspector when a Sequence or frame row is picked, else `fallback` (a node's inspector). */
export function GroupInspectorOr(props: {
  picked: ReadonlyState<string | undefined>;
  ctx: StructViewContext;
  run(id: string, args?: object): Promise<StructResult>;
  fallback: () => Child;
}) {
  const keys = derive(props.picked, (p) => {
    const g = pickedGroup(p);
    return g ? [`${g.structure}/${g.group}`] : [];
  });
  return (
    <For each={keys} by={(k) => k} fallback={props.fallback}>
      {(key) => {
        const g = pickedGroup(key)!;
        return <GroupInspector ctx={props.ctx} structure={g.structure} group={g.group} run={props.run} />;
      }}
    </For>
  );
}
