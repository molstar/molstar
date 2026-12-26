/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Export: what the reader sees as a picture, a video or a 3D model, and the story's own file. The viewer's own commands
// (`export.image`, `video.export`, `export.geometry`), each with its code loaded as it is pressed. This panel is loaded
// when it is first opened. A video ends with the panel, and with a step the reader goes to: it plays the scene and puts
// its own step back at its end, which would take the reader back.

import { derive, State } from '@molstar/core/reactive';
import type { StructFile, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { VideoExportArgs, VideoResult } from '@molstar/video-export-extension/struct-plugin';
import { browserPorts } from '@molstar/struct-viewer/browser-ports';
import { Button } from '@molstar/ui/components/button/button';
import { Pending } from '@molstar/ui/components/button/pending';
import { ChoiceRow } from '@molstar/ui/components/field/choice-row';
import { FormGroup } from '@molstar/ui/components/field/row';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { ViewError, ViewNote, ViewStack } from '@molstar/ui/components/view/blocks';
import { SwitchRow } from '@molstar/ui/components/view/switch-row';
import { onCleanup, Show } from '@molstar/ui/dom';

export interface ExportPanelProps {
  readonly plugin: StructPlugin;
  /** What a file is called, without its ending. */
  readonly name: string;
  /** The story's own document; none: it cannot be had. */
  readonly file?: () => File;
  /** Saves a file; default the page's download. */
  readonly save?: (file: StructFile) => void;
}

type Kind = 'picture' | 'video' | 'model' | 'story';
const Models = [
  ['glb', 'glTF (GLB)'],
  ['usdz', 'USDZ, for Apple devices'],
  ['stl', 'STL, for 3D printing'],
  ['obj', 'OBJ'],
] as const;

/** `export.geometry` and `video.export` are extensions': their types are theirs. */
type Run = (id: string, args: object, options: object) => Promise<StructResult<unknown>>;

export function ExportPanel({ ctx: props }: { ctx: ExportPanelProps }) {
  const { plugin, name, file } = props;
  const save = props.save ?? ((f: StructFile) => void browserPorts().save(f));
  const { snapshots, tasks } = plugin.models;
  let isFilming = false;
  const run = plugin.commands.run.bind(plugin.commands) as unknown as Run;

  const kind = new State<Kind>('picture');
  const failed = new State<string | undefined>(undefined);
  const times = new State('2');
  const isClear = new State(false);
  const motion = new State<'step' | 'turn'>(snapshots.transitionDuration.value > 0 ? 'step' : 'turn');
  const format = new State<string>('glb');
  const seen = derive(plugin.views, (v) => v[0]?.size.value ?? ([0, 0] as const));

  let stop: AbortController | undefined;
  /** The command's file saved under the story's name; why there is none, said here. */
  const saving = async (id: string, args: object, fileOf: (value: unknown) => StructFile) => {
    stop = new AbortController();
    const r = await run(id, args, { origin: 'person', signal: stop.signal });
    if (r.ok) save(fileOf(r.value));
    else if (r.code !== 'aborted') failed.set(r.message);
  };
  const [w, h] = seen.value;
  const works: Record<Kind, () => Promise<void> | void> = {
    picture: () =>
      saving(
        'export.image',
        {
          size: { width: w * +times.value, height: h * +times.value },
          crop: 'none',
          format: 'png',
          transparent: isClear.value,
        },
        (bytes) => ({ name: `${name}.png`, bytes: bytes as Uint8Array, type: 'image/png' }) as StructFile,
      ),
    video: async () => {
      let next: string | undefined;
      isFilming = true;
      const asked = snapshots.asked.subscribe((key) => {
        if (key === undefined) return;
        next = key;
        stop?.abort();
      });
      try {
        await saving(
          'video.export',
          {
            ...(motion.value === 'step' ? { animation: 'story', params: { steps: 'current' } } : { animation: 'spin' }),
            name,
            frame: { size: 'viewport', crop: 'none' },
          } satisfies VideoExportArgs,
          (r) => (r as VideoResult).file,
        );
      } finally {
        isFilming = false;
        asked.unsubscribe();
      }
      // (the video put its own step back)
      if (next !== undefined) await run('snapshot.apply', { key: next }, { origin: 'person' });
    },
    model: () => saving('export.geometry', { format: format.value, name }, (f) => f as StructFile),
    story: async () => {
      const f = file!();
      const ending = /\.\w+$/.exec(f.name)?.[0] ?? '';
      save({ name: `${name}${ending}`, bytes: new Uint8Array(await f.arrayBuffer()), type: f.type } as StructFile);
    },
  };
  const Labels: Record<Kind, string> = {
    picture: 'Save the picture',
    video: 'Save the video',
    model: 'Save the 3D model',
    story: 'Save the story',
  };
  const pending = new Pending();
  const press = pending.action('save', {
    label: 'Save',
    run: () => {
      failed.set(undefined);
      return works[kind.value]();
    },
  });
  const isBusy = pending.busy('save');
  /** How far a long one is ("12 of 120"). */
  const progress = derive([isBusy, tasks.list], (busy, list) => {
    const p = busy ? list.at(-1)?.progress : undefined;
    return p && p !== 'indeterminate' && p.max > 1 ? `${p.current} of ${p.max}` : '';
  });
  const sub = kind.subscribe(() => failed.set(undefined));
  onCleanup(() => {
    sub.unsubscribe();
    if (isFilming) stop?.abort();
  });

  const kinds = [
    { value: 'picture' as const, label: 'Picture' },
    { value: 'video' as const, label: 'Video' },
    { value: 'model' as const, label: '3D model' },
    ...(file ? [{ value: 'story' as const, label: 'Story' }] : []),
  ];
  const body: Record<Kind, () => unknown> = {
    picture: () => (
      <>
        <FormGroup values="end">
          <ChoiceRow
            inset
            label="Size"
            options={['1', '2', '4'].map((t) => [t, `${Math.round(w * +t)} × ${Math.round(h * +t)}`] as const)}
            value={times}
            onChange={(t) => times.set(t)}
          />
        </FormGroup>
        <SwitchRow label="No background" on={isClear} onChange={(on) => isClear.set(on)} />
      </>
    ),
    video: () => (
      <FormGroup values="end">
        <ChoiceRow
          inset
          label="What moves"
          options={[
            ['step', "This step's animation"],
            ['turn', 'The scene turns once'],
          ]}
          unavailable={
            derive(snapshots.transitionDuration, (ms) => ms > 0).value ? {} : { step: 'Nothing moves in this step' }
          }
          value={motion}
          onChange={(m) => motion.set(m as 'step')}
        />
      </FormGroup>
    ),
    model: () => (
      <FormGroup values="end">
        <ChoiceRow inset label="Format" options={Models} value={format} onChange={(f) => format.set(f)} />
      </FormGroup>
    ),
    story: () => <ViewNote>The story's own file, to keep or to open in another viewer of MolViewSpec.</ViewNote>,
  };
  return (
    <ViewStack class="stories-panel">
      <div class="msui-block">
        <Segmented aria-label="What to save" options={kinds} value={kind} />
      </div>
      <Show when={kind}>{(k) => <ViewStack>{body[k]() as never}</ViewStack>}</Show>
      <Show when={failed}>{(why) => <ViewError quiet>{why}</ViewError>}</Show>
      <div class="msui-block stories-act">
        <Button variant="primary" action={press}>
          {derive([kind, progress], (k, p) => (p ? `${Labels[k]} · ${p}` : Labels[k]))}
        </Button>
        <Show when={isBusy}>
          {() => (
            <Button variant="ghost" onClick={() => stop?.abort()}>
              Cancel
            </Button>
          )}
        </Show>
      </div>
    </ViewStack>
  );
}
