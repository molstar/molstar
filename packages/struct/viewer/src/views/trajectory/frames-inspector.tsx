/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The frame row's inspector (viewer › Trajectory): its header (the structure's frames, "Model 3 of 10" muted), the
// frames' row (play, the scrubber, previous, next), then the playback's own options as one form: the mode
// (`trajectory.set-options { mode }`), seconds per pass, and, when its frames have a box, the periodic box
// (`trajectory.set-periodic`, a step). Loaded with the Sequence inspector at the first pick of either row.

import { derive } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { TimelineRow } from '@molstar/ui/components/playback/timeline-row';
import { type Child, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { PinnedHeader, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import type { Ref, StructPlugin } from '@molstar/struct-plugin';
import type { Periodic, PlaybackMode } from '@molstar/struct-plugin/default';
import {
  FrameWord,
  frameText,
  framesTimeline,
  ModeOptions,
  PeriodicOptions,
  type RunCommand,
  trajectoryOf,
} from './frames.js';

const playbackParams = {
  mode: PD.Select<PlaybackMode>('loop', ModeOptions, { label: 'Mode' }),
  secondsPerPass: PD.Numeric(5, { min: 0.1, max: 600, step: 0.1 }, { label: 'Seconds per pass' }),
};
const boxParams = { periodic: PD.Select<Periodic>('whole', PeriodicOptions, { label: 'Periodic box' }) };

/** The inspector of a structure's frame row. */
export function FramesInspector(props: { plugin: StructPlugin; structure: Ref; run: RunCommand }): Child {
  const t = trajectoryOf(props.plugin)!;
  const frame = t.frames.of(props.structure);
  const timeline = framesTimeline(props.plugin, props.structure, props.run)!;
  const options = new ParamsFormModel(
    playbackParams,
    { mode: t.trajectory.value.mode, secondsPerPass: t.trajectory.value.secondsPerPass },
    { onChange: (v, changed) => void props.run('trajectory.set-options', { [changed]: v[changed] }) },
  );
  const sub = t.trajectory.subscribe((s) => options.load({ mode: s.mode, secondsPerPass: s.secondsPerPass }));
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
        <div class="msui-list">
          <ViewRow icon="trajectory" label={`Frames of ${label}`} description={derive(frame, frameText)} />
        </div>
      }
    >
      <ViewStack gap="sections">
        <div class="msui-list" data-frames-row="">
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
