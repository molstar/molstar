/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The export card, a mock: one well, "Image | Animation" on top, the shared frame's size row (the frame itself is drawn
// on the canvas), the output's own options and its footer; a Camera fold under it (views.md, Export). Every Copy,
// Download and Render runs a command; the preview runs the same command at preview size. Crude on purpose.

import { derive } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { domView, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewError, ViewFrame, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import { CropOutline, Picture } from './export-canvas.js';
import {
  type AnimationParams,
  bytesText,
  DeviceMaxSide,
  defaultAnimation,
  type ExportMock,
  frameSize,
  type ImageParams,
  Limits,
  type OutputKind,
  presets,
  sizeText,
} from './export-model.js';

// --- The forms: the model's params, as PD forms (units on the numbers, one control per param) ---

const sizeParams = {
  size: PD.Select(
    'viewport',
    [
      ...Object.entries(presets).map(([id, p]) => [id, p.label] as [string, string]),
      ['custom', 'Custom'],
      ['print', 'Print'],
    ],
    { label: 'Resolution' },
  ),
  width: PD.Numeric(2000, { step: 1 }, { hideIf: (v: any) => v.size !== 'custom' }),
  height: PD.Numeric(1500, { step: 1 }, { hideIf: (v: any) => v.size !== 'custom' }),
  printWidth: PD.Numeric(85, { step: 0.1 }, { label: 'Print width', hideIf: (v: any) => v.size !== 'print' }),
  printHeight: PD.Numeric(60, { step: 0.1 }, { label: 'Print height', hideIf: (v: any) => v.size !== 'print' }),
  unit: PD.Select(
    'mm',
    [
      ['mm', 'mm'],
      ['in', 'in'],
    ],
    { label: 'Unit', hideIf: (v: any) => v.size !== 'print' },
  ),
  dpi: PD.Numeric(Limits.dpi, { step: 1 }, { label: 'DPI', hideIf: (v: any) => v.size !== 'print' }),
};

const imageParams = {
  format: PD.Select('png', [
    ['png', 'PNG'],
    ['jpeg', 'JPEG'],
    ['webp', 'WebP'],
  ]),
  quality: PD.Numeric(90, { min: 1, max: 100, step: 1 }, { hideIf: (v: any) => v.format === 'png' }),
  transparent: PD.Boolean(false, { hideIf: (v: any) => v.format === 'jpeg' }),
  axes: PD.Boolean(false),
  scale: PD.Boolean(false, { label: 'Scale bar' }),
  legend: PD.Boolean(false),
  name: PD.Text('', { label: 'File name', placeholder: '1cbs' }),
};

const animationParams = {
  animation: PD.Mapped(
    'spin',
    [
      ['spin', 'Spin'],
      ['rock', 'Rock'],
      ['orbit', 'Camera orbit'],
    ],
    (name) =>
      name === 'spin'
        ? PD.Group({
            speed: PD.Numeric(1, { min: 0.1, max: 4, step: 0.1 }),
            axis: PD.Select('y', [
              ['x', 'X'],
              ['y', 'Y'],
              ['z', 'Z'],
            ]),
          })
        : name === 'rock'
          ? PD.Group({
              angle: PD.Numeric(30, { min: 5, max: 90, step: 1 }),
              speed: PD.Numeric(1, { min: 0.1, max: 4, step: 0.1 }),
            })
          : PD.Group({ turns: PD.Numeric(1, { min: 1, max: 4, step: 1 }) }),
    { label: 'Animation' },
  ),
  duration: PD.Numeric(6, { min: 1, max: 60, step: 1 }),
  fps: PD.Select(
    '30',
    [
      ['24', '24'],
      ['30', '30'],
      ['60', '60'],
    ],
    { label: 'Frame rate' },
  ),
  format: PD.Select('mp4', [
    ['mp4', 'MP4'],
    ['webm', 'WebM'],
    ['gif', 'GIF'],
  ]),
  quality: PD.Select('high', [
    ['high', 'High'],
    ['medium', 'Medium'],
    ['low', 'Low'],
  ]),
};

// The camera as information, read live (views.md, Export 5): never set here; the canvas sets it. The fake's one view.
const camera = { position: [0, 0, 120], target: [0, 0, 0], up: [0, 1, 0], fov: 45 };
const vec = (v: readonly number[], digits = 1) => v.map((x) => x.toFixed(digits)).join(', ');
const cameraFacts: [string, string][] = [
  ['Position', `${vec(camera.position)} Å`],
  ['Target', `${vec(camera.target)} Å`],
  ['Distance', `${Math.hypot(...camera.position.map((p, i) => p - camera.target[i])).toFixed(1)} Å`],
  ['Up', vec(camera.up, 2)],
  ['Field of view', `${camera.fov}°`],
];

const units = {
  width: 'px',
  height: 'px',
  printWidth: '',
  printHeight: '',
  dpi: 'dpi',
  duration: 's',
  fps: 'fps',
  speed: '×',
  angle: '°',
  fov: '°',
  turns: '×',
};

const toSize = (p: ImageParams) => ({
  size: p.size,
  width: p.custom.width,
  height: p.custom.height,
  printWidth: p.print.width,
  printHeight: p.print.height,
  unit: p.print.unit,
  dpi: p.print.dpi,
});

const toImage = (p: ImageParams) => ({
  format: p.format,
  quality: p.quality,
  transparent: p.transparent,
  axes: p.axes,
  scale: p.scale,
  legend: p.legend,
  name: p.name,
});

// --- The card ---

export interface ExportCardProps {
  mock: ExportMock;
  /** Narrow (a sheet): the preview first, a lower preview. */
  narrow?: boolean;
  onClose?(): void;
}

/** A block over the form's full width (the strip of the two outputs). */

export function ExportCard(props: ExportCardProps) {
  const { mock, narrow } = props;
  const params = mock.params;
  const plan = derive([params, mock.settledBox], () => mock.plan());
  const frame = derive(params, frameSize);

  // The size form and the image form edit the one request; a change of it (the format forcing transparency off, a
  // story's start) is loaded back, which reports no change of its own.
  const sizeForm = new ParamsFormModel(sizeParams, toSize(params.value) as any, {
    onChange: (v: any) =>
      mock.patch({
        size: v.size,
        custom: { width: v.width, height: v.height },
        print: { width: v.printWidth, height: v.printHeight, unit: v.unit, dpi: v.dpi },
      }),
  });
  const imageForm = new ParamsFormModel(imageParams, toImage(params.value) as any, {
    onChange: (v: any) => mock.patch({ ...v, transparent: v.format === 'jpeg' ? false : v.transparent }),
  });
  const animationForm = new ParamsFormModel(animationParams, mock.animation.value as any, {
    onChange: (v: any) => mock.animation.set(v as AnimationParams),
  });
  watch([params], () => {
    sizeForm.load(toSize(params.value) as any);
    imageForm.load(toImage(params.value) as any);
  });

  const kind = mock.kind;
  const statusLine = derive([plan, params, mock.settled, kind, mock.animation], (pl, p, settled, k, a) => {
    const f = k === 'image' ? p.format.toUpperCase() : a.format.toUpperCase();
    if (pl.problem) return `${sizeText(pl.frame)} · ${f}`;
    if (pl.crop) return `${sizeText(pl.output)} · ${f}`;
    if (p.crop === 'auto' && !settled) return `${sizeText(pl.frame)} · ${f} · crop waits`;
    return `${sizeText(pl.frame)} · ${f}`;
  });

  const resetOutput = () => {
    if (kind.value === 'image') {
      const d = PD.getDefaultValues(imageParams) as any;
      mock.patch({ ...d, transparent: false });
      imageForm.reset();
    } else {
      animationForm.reset();
      mock.animation.set(defaultAnimation());
    }
  };

  // The preview: the whole frame as a picture, the crop in effect outlined, Auto-crop as a chip on it.
  const previewHeight = narrow ? 168 : 216;
  const preview = (
    <div class="msui-block" data-mock="preview">
      <div style={`display: grid; place-items: center; height: ${previewHeight}px;`}>
        <div
          role="img"
          aria-label="The frame to export"
          data-stale={derive(mock.settled, (s) => String(!s))}
          style={derive(frame, (f) => {
            const aspect = f.width / Math.max(1, f.height);
            return `position: relative; width: min(100%, ${Math.round(previewHeight * aspect)}px); aspect-ratio: ${aspect}; border-radius: var(--msui-radius-md); overflow: hidden; color: black;`;
          })}
        >
          <Picture mock={mock} />
          <CropOutline mock={mock} />
          {/* Settling is said on the preview it is about, never as a row: a row would push the controls under the
              pointer each time an option changes (visual language, B9). */}
          <Show when={derive(mock.settled, (s) => !s)}>
            {() => (
              <span
                style="position: absolute; right: var(--msui-space-1); top: var(--msui-space-1);"
                data-msui-theme="dark"
                data-mock="settling"
                title="The preview renders at rest"
              >
                <Button size="xs" variant="ghost" icon={<Icon name="loader-circle" />} disabled>
                  Settling
                </Button>
              </span>
            )}
          </Show>
          <Show when={derive(kind, (k) => k === 'image')}>
            {() => (
              <span
                style="position: absolute; left: var(--msui-space-1); bottom: var(--msui-space-1);"
                data-msui-theme="dark"
              >
                <Button
                  size="xs"
                  title="Fit the crop to the content"
                  pressed={derive(params, (p) => p.crop === 'auto')}
                  onClick={() => mock.patch({ crop: params.value.crop === 'auto' ? 'none' : 'auto' })}
                >
                  Auto-crop
                </Button>
              </span>
            )}
          </Show>
        </div>
      </div>
    </div>
  );

  const status = (
    <ViewStack>
      <Show when={derive(plan, (pl) => pl.problem)}>
        {(problem) => (
          <div data-mock="problem">
            <ViewError>
              {problem.message} {problem.hint}
            </ViewError>
          </div>
        )}
      </Show>
      <Show when={derive(plan, (pl) => (pl.problem ? undefined : pl.tiles))}>
        {(tiles) => (
          <div data-mock="tiled">
            <ViewRow
              icon="triangle-alert"
              label={`Past ${DeviceMaxSide.toLocaleString('en-US')} px: ${tiles.count} tiles (${tiles.cols} × ${tiles.rows})`}
              description={derive(
                plan,
                (pl) => `about ${bytesText(pl.rgbaBytes)} as RGBA; bloom and depth of field are off`,
              )}
            />
          </div>
        )}
      </Show>
    </ViewStack>
  );

  // The footer by output: Image (reset, the size readout, Copy, Download), Animation (reset, Render with its progress).
  const imageFooter = () => (
    <Show
      when={mock.job}
      fallback={() => (
        <ActionFooter
          label="Download"
          info={statusLine}
          disabled={derive(plan, (pl) => !!pl.problem)}
          onReset={resetOutput}
          onApply={() => mock.download()}
          secondary={{ label: 'Copy', onClick: () => mock.copy() }}
        />
      )}
    >
      {(job) => (
        <ActionFooter
          label="Download"
          busy
          info={job.tiles > 1 ? `Rendering ${job.tile} of ${job.tiles} tiles` : 'Rendering…'}
          onApply={() => {}}
          secondary={{ label: 'Cancel', onClick: () => mock.plugin.commands.run('export.cancel') }}
        />
      )}
    </Show>
  );
  const animationFooter = () => (
    <Show
      when={mock.animJob}
      fallback={() => (
        <ActionFooter
          label="Render"
          info={statusLine}
          disabled={derive(plan, (pl) => !!pl.problem)}
          onReset={resetOutput}
          onApply={() => mock.render()}
        />
      )}
    >
      {(job) => (
        <ActionFooter
          label="Render"
          busy
          info={`Frame ${job.frame} of ${job.total}`}
          onApply={() => {}}
          secondary={{ label: 'Cancel', onClick: () => mock.plugin.commands.run('export.cancel') }}
        />
      )}
    </Show>
  );

  const queued = (
    <Show when={derive(mock.waiting, (w) => w.length)}>
      {(n) => (
        <ViewRow icon="refresh-cw" label={`${n} waiting`} description="one export runs at a time" data-mock="queued" />
      )}
    </Show>
  );
  const outcome = (
    <Show when={mock.outcome}>
      {(o) =>
        'manualCopy' in o ? (
          // The clipboard is blocked: the picture in the card, to copy by hand (its context menu, or a long press).
          <div data-mock="manual-copy">
            <ViewRow
              icon="clipboard"
              label={`The clipboard is blocked: right-click the image and choose Copy image.`}
            />
            <div class="msui-block">
              {/* The built card puts the rendered image here as an <img>; the mock draws its fake picture. */}
              <div
                role="img"
                aria-label="The exported image, to copy"
                style={derive(
                  frame,
                  (f) =>
                    `position: relative; width: 100%; aspect-ratio: ${f.width / Math.max(1, f.height)}; overflow: hidden; color: black;`,
                )}
              >
                <Picture mock={mock} />
              </div>
            </div>
          </div>
        ) : (
          <div data-mock="outcome">
            <ViewError>
              {o.message} {o.hint ?? ''}
            </ViewError>
          </div>
        )
      }
    </Show>
  );

  const well = (
    <Expandable
      title="Image & animation"
      open={mock.imageOpen}
      onToggle={(o) => mock.setImageOpen(o)}
      footer={() => (
        <Show when={derive(kind, (k) => k === 'image')} fallback={animationFooter}>
          {imageFooter}
        </Show>
      )}
    >
      {() => (
        <ViewStack>
          <div class="msui-block" style="display: grid;">
            <Segmented
              size="lg"
              aria-label="Output"
              options={[
                { value: 'image' as OutputKind, label: 'Image', icon: 'image' },
                { value: 'animation' as OutputKind, label: 'Animation', icon: 'clapperboard' },
              ]}
              value={kind}
            />
          </div>
          {preview}
          <ParamsForm form={sizeForm} units={units} />
          <Show
            when={derive(kind, (k) => k === 'image')}
            fallback={() => <ParamsForm form={animationForm} units={units} />}
          >
            {() => <ParamsForm form={imageForm} units={units} />}
          </Show>
          {/* Problems and warnings after the options they follow from, so a choice never moves the rows above it. */}
          {status}
          {queued}
          {outcome}
        </ViewStack>
      )}
    </Expandable>
  );

  // The card is a view in a docked panel (as every view), in the panel's place.
  const shell = new ShellModel();
  const id = 'struct-export-mock';
  const def: ShellViewDef = {
    id,
    title: 'Export',
    icon: 'image',
    render: domView(() => (
      <ViewStack gap="sections">
        {well}
        <Expandable
          title="Camera"
          footer={() => (
            <ActionFooter
              label="Copy"
              info="As a MolViewSpec camera"
              onApply={() => mock.plugin.commands.run('camera.snapshot', { format: 'mvs', copy: true })}
              secondary={{ label: 'Save view…', onClick: () => mock.plugin.commands.run('camera.save-view') }}
            />
          )}
        >
          {() => (
            <div class="msui-list" data-mock="camera">
              {cameraFacts.map(([label, value]) => (
                <ViewRow label={label} description={value} />
              ))}
            </div>
          )}
        </Expandable>
      </ViewStack>
    )),
  };
  shell.registerViews([def]);
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-mock="export-card"
      data-tip-edge=""
      style={`display: flex; flex-direction: column; flex: none; width: ${narrow ? '100%' : '380px'}; max-width: 100%; min-height: 0; background: var(--msui-surface); color: var(--msui-text); box-shadow: -1px 0 0 var(--msui-line);`}
    >
      <ViewFrame shell={shell} ref={id} def={def} placement="docked" onClose={() => props.onClose?.()} />
    </div>
  );
}
