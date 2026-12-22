/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The frame row's inspector (viewer › Trajectory): its header (the structure's frames, "Model 3 of 10" muted), the
// frames' row (play, the scrubber, previous, next), then the playback's own options as one form: the mode
// (`trajectory.set-options`), its direction, timing and rate (v5's), and, when its frames have a box, the periodic box
// (`trajectory.set-periodic`, a step). Loaded with the Sequence inspector at the first pick of either row.

import { derive } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { TimelineRow } from '@molstar/ui/components/playback/timeline-row';
import { type Child, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { PinnedHeader } from '@molstar/ui/components/view/pinned-header';
import { ViewRow } from '@molstar/ui/components/view/row';
import { ViewStack } from '@molstar/ui/components/view/blocks';
import type { Ref, StructPlugin } from '@molstar/struct-plugin';
import type { Periodic } from '@molstar/struct-plugin/default';
import {
  FrameWord,
  frameText,
  framesTimeline,
  PeriodicOptions,
  playbackParams,
  playbackValues,
  type RunCommand,
  trajectoryOf,
} from './frames.js';

const boxParams = { periodic: PD.Select<Periodic>('whole', PeriodicOptions, { label: 'Periodic box' }) };

/** The inspector of a structure's frame row. */
export function FramesInspector(props: { plugin: StructPlugin; structure: Ref; run: RunCommand }): Child {
  const t = trajectoryOf(props.plugin)!;
  const frame = t.frames.of(props.structure);
  const timeline = framesTimeline(props.plugin, props.structure, props.run)!;
  const options = new ParamsFormModel(playbackParams(t.trajectory.value), playbackValues(t.trajectory.value), {
    onChange: (v, changed) => void props.run('trajectory.set-options', { [changed]: v[changed] }),
  });
  const sub = t.trajectory.subscribe((s) => options.load(playbackValues(s)));
  const box = new ParamsFormModel(
    boxParams,
    { periodic: frame.value.periodic ?? 'whole' },
    {
      onChange: (v) =>
        void props.run('trajectory.set-periodic', {
          structure: props.structure,
          on: v.periodic !== 'off',
          periodic: v.periodic,
        }),
    },
  );
  const boxSub = frame.subscribe((f) => f.periodic && box.load({ periodic: f.periodic }));
  onCleanup(() => {
    sub.unsubscribe();
    boxSub.unsubscribe();
  });
  const label = props.plugin.models.scene.get(props.structure)?.label ?? props.structure;
  return (
    <PinnedHeader
      header={
        <div>
          <ViewRow icon="trajectory" label={`Frames of ${label}`} description={derive(frame, frameText)} />
        </div>
      }
    >
      <ViewStack gap="sections">
        <div data-frames-row="">
          <ViewRow
            icon="trajectory"
            label="Frames"
            content={<TimelineRow model={timeline} lead={false} labels={{ frames: FrameWord }} />}
          />
        </div>
        <ParamsForm form={options} />
        <Show when={derive(frame, (f) => f.periodic !== undefined)}>{() => <ParamsForm form={box} />}</Show>
      </ViewStack>
    </PinnedHeader>
  );
}
