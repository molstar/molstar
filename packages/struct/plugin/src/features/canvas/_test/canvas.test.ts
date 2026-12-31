/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { Asset } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import type { Node } from '@molstar/core/repr/tree';
import { clearScene, load1cbs, type SceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { sessionTestPlugin, treeOf } from '../../../session/_test/fixture.js';
import type { SavedFile } from '../../../session/index.js';
import { CanvasPropSides, engineLook, IlluminationLook, lookOf, markTonesOf, patchLook } from '../look.js';
import { canvasLookParams, canvasLookPatch, canvasLookValues } from '../look-params.js';
import { applyProps, propsOfLook } from '../view-props.js';
import { testStructPlugin } from '../../../testing.js';
import { DeviceParams } from '../device.js';
import { standInCanvasHost } from './stand-in.js';
import { fakeImagePass, withImagePass } from '../../../testing-canvas.js';

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sessionTestPlugin();
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await p.run('session.clear', { confirm: true });
  await clearScene(p.engine);
  p.plugin.detachCanvas();
  // what an earlier test left over the shown background: the behavior (a host's option, off), the UI theme and the
  // person's pick (`canvas.set` of a person marks the background set, whatever its color; restoring a look recomputes it)
  await p.plugin.behaviors.setEnabled('look.behavior.background-follows-ui', false);
  p.models.settings.setUiTheme('light');
  await p.run('canvas.set', { look: engineLook() });
  p.models.canvas.restore({ main: engineLook() });
  await p.run('canvas.set-shown-background', { color: null });
  p.models.settings.set('device', PD.getDefaultValues(DeviceParams));
});

describe('the look and the device: every Canvas3D prop is one or the other', () => {
  it('the table classifies every prop, a group holding both by its items (a new prop fails here)', () => {
    const table = CanvasPropSides as Record<string, unknown>;
    expect(Object.keys(Canvas3DParams).sort()).toEqual(Object.keys(table).sort());
    for (const [key, side] of Object.entries(table)) {
      if (typeof side === 'string') {
        expect(['look', 'device']).toContain(side);
        continue;
      }
      const items = Object.keys(PD.getDefaultValues((Canvas3DParams as Record<string, PD.Group<any>>)[key].params));
      expect([key, ...Object.keys(side as object).sort()]).toEqual([key, ...items.sort()]);
    }
    const illumination = CanvasPropSides.illumination as Record<string, string>;
    expect([...IlluminationLook].sort()).toEqual(
      Object.keys(illumination)
        .filter((k) => illumination[k] === 'look')
        .sort(),
    );
  });

  it("a look read from the engine's props and written back is the same look", () => {
    const defaults = PD.getDefaultValues(Canvas3DParams);
    const look = engineLook();
    expect(lookOf(applyProps(defaults, propsOfLook(look, defaults)))).toEqual(look);
    const dark = patchLook(look, { background: { color: '#101418' }, outline: { on: true }, fog: { on: false } });
    expect(dark.background.color).toBe(0x101418);
    expect(dark.outline.on).toBe(true);
    expect(dark.fog.on).toBe(false);
    // a device prop is never in the look
    expect(JSON.stringify(dark)).not.toMatch(/pixelScale|trackball|multiSample|maxIterations/);
  });
});

describe("a mark's two tones: look params beside the highlight and select colors", () => {
  it('in the settings form (Marking), round-tripped through its values and patch', () => {
    const marking = canvasLookParams().marking;
    expect(Object.keys(marking)).toEqual(expect.arrayContaining(['markPrimaryColor', 'markSecondaryColor']));
    const look = patchLook(engineLook(), { marking: { markPrimaryColor: 0x22aa44, markSecondaryColor: 0x3366ff } });
    const values = canvasLookValues(look, 'marking');
    expect(values).toMatchObject({ markPrimaryColor: 0x22aa44, markSecondaryColor: 0x3366ff });
    const back = patchLook(engineLook(), canvasLookPatch('marking', values));
    expect(markTonesOf(back)).toEqual({ primary: 0x22aa44, secondary: 0x3366ff });
    expect(back.marking.params).not.toHaveProperty('markPrimaryColor');
    // a look saved before them reads the engine's defaults
    const { markPrimaryColor: _p, markSecondaryColor: _s, ...older } = engineLook().marking;
    expect(markTonesOf({ ...engineLook(), marking: older })).toEqual({ primary: 0xc026d3, secondary: 0x8d6e63 });
  });

  it('saved with the look and restored: a session round-trip, an undo', async () => {
    await p.run('canvas.set', { look: { marking: { markPrimaryColor: 0x22aa44, markSecondaryColor: 0x3366ff } } });
    expect(p.models.canvas.markTones().value).toEqual({ primary: 0x22aa44, secondary: 0x3366ff });
    const saved = (await p.run<SavedFile>('session.save', { form: 'tree' })).data!;
    await p.run('canvas.set', { look: engineLook() });
    expect(p.models.canvas.markTones().value).toEqual({ primary: 0xc026d3, secondary: 0x8d6e63 });
    await p.run('session.open', { file: { name: saved.name, bytes: saved.bytes } });
    expect(p.models.canvas.look().value.marking).toMatchObject({
      markPrimaryColor: 0x22aa44,
      markSecondaryColor: 0x3366ff,
    });
    expect(p.models.canvas.markTones().value).toEqual({ primary: 0x22aa44, secondary: 0x3366ff });
    await p.run('canvas.set', { look: { marking: { markSecondaryColor: 0x000000 } } });
    await p.run('history.undo');
    expect(p.models.canvas.markTones().value.secondary).toBe(0x3366ff);
  });
});

describe('canvas.set: the look is the document', () => {
  it('commits one undo step; undo restores the look; "already so" changes nothing', async () => {
    const before = p.models.history.steps.value.length;
    const r = await p.run('canvas.set', { look: { background: { color: 0x101418 }, outline: { on: true } } });
    expect(r.changed).toBe(true);
    expect(p.models.canvas.look().value.background.color).toBe(0x101418);
    expect(p.models.history.steps.value.length).toBe(before + 1);
    expect((await p.run('canvas.set', { look: { background: { color: 0x101418 } } })).changed).toBe(false);
    await p.run('history.undo');
    expect(p.models.canvas.look().value.background.color).toBe(engineLook().background.color);
    expect(p.models.canvas.look().value.outline.on).toBe(engineLook().outline.on);
  });

  it('another step undone and redone writes nothing to the canvas: the look is the one the checkpoint took', async () => {
    const { polymer } = await load1cbs(p.engine);
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    await p.settle();
    const look = p.models.canvas.committedLook().value;
    const revision = p.models.canvas.revision;
    const setProps = vi.spyOn(p.engine.canvas3d!, 'setProps');
    await p.run('component.set-visibility', { ref: polymer, visible: false });
    await p.run('history.undo');
    await p.run('history.redo');
    await p.settle();
    expect(setProps).not.toHaveBeenCalled();
    expect(p.models.canvas.committedLook().value).toBe(look);
    expect(p.models.canvas.revision).toBe(revision);
  });

  it('an unknown section or item is invalid, naming what there is', async () => {
    await expect(p.run('canvas.set', { look: { backdrop: { color: 1 } } })).rejects.toMatchObject({
      code: 'struct.canvas.unknown-item',
      run: 'invalid',
    });
    await expect(p.run('canvas.set', { look: { background: { colour: 1 } } })).rejects.toMatchObject({
      code: 'struct.canvas.unknown-item',
    });
  });

  it('the model writes the attached view: its look on attach, each change after; the device props stay', async () => {
    await p.run('canvas.set', { look: { background: { color: 0x202020 } } });
    const standIn = standInCanvasHost();
    standIn.canvas3d.setProps({ trackball: { ...standIn.props.trackball, rotateSpeed: 9 } });
    await p.plugin.attachCanvas(standIn.host);
    await p.settle();
    expect(standIn.props.renderer.backgroundColor).toBe(0x202020);
    await p.run('canvas.set', { look: { camera: { projection: 'orthographic' }, outline: { on: true } } });
    expect(standIn.props.camera.mode).toBe('orthographic');
    expect(standIn.props.postprocessing.outline.name).toBe('on');
    // the device's own default (5) applied on attach, not kept from the look
    expect(standIn.props.trackball.rotateSpeed).toBe(5);
  });

  it("cameraClipping.near: off reaches the canvas's props as `far` does, the engine's default on", async () => {
    expect(engineLook().clipping.near).toBe(true);
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    await p.settle();
    expect(standIn.props.cameraClipping.near).toBe(true);
    await p.run('canvas.set', { look: { clipping: { near: false } } });
    expect(standIn.props.cameraClipping).toMatchObject({ near: false, far: true });
    expect(p.models.canvas.look().value.clipping.near).toBe(false);
    await p.run('canvas.set', { look: { clipping: { near: true } } });
    expect(standIn.props.cameraClipping.near).toBe(true);
  });
});

describe("the canvas's engine parts", () => {
  it('registers the optional passes as well as the effects: multi-sampling, transparency, illumination', () => {
    const passes = Object.keys(p.engine.canvas3dPasses.set);
    for (const id of ['multiSample', 'illumination', 'wboit', 'dpoit', 'volume', 'clipGhost']) {
      expect(passes).toContain(id);
    }
    expect(p.engine.canvas3dEffects.byId.size).toBeGreaterThan(0);
  });
});

describe('the device: a preference, never in the session, never undone', () => {
  it('`settings.set { area: device }` applies to the view and is no undo step', async () => {
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    const before = p.models.history.steps.value.length;
    const r = await p.run('settings.set', { area: 'device', values: { pixelScale: 1.5, rotateSpeed: 8 } });
    expect(r.changed).toBe(true);
    expect(standIn.contextProps.pixelScale).toBe(1.5);
    expect(standIn.props.trackball.rotateSpeed).toBe(8);
    expect(p.models.history.steps.value.length).toBe(before);
  });

  it('a session saved and opened keeps the look and not the device', async () => {
    await p.run('canvas.set', { look: { background: { color: 0x334455 }, fog: { on: false } } });
    await p.run('settings.set', { area: 'device', values: { pixelScale: 1.75 } });
    const saved = (await p.run<SavedFile>('session.save', { form: 'tree' })).data!;
    const tree = await treeOf(saved.bytes);
    const scene = tree.children?.find((c: Node) => c.kind === 'scene');
    const look = scene?.children?.find((c: Node) => c.kind === 'look');
    expect(look?.id).toBe('main');
    expect(JSON.stringify(tree)).not.toMatch(/pixelScale|1\.75|trackball/);

    await p.run('canvas.set', { look: engineLook() });
    await p.run('settings.set', { area: 'device', values: { pixelScale: 1 } });
    await p.run('session.open', { file: { name: saved.name, bytes: saved.bytes } });
    expect(p.models.canvas.look().value.background.color).toBe(0x334455);
    expect(p.models.canvas.look().value.fog.on).toBe(false);
    expect(p.models.settings.get('device').pixelScale).toBe(1);
  });

  it("reduced motion makes the camera's moves cuts", async () => {
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    await p.run('settings.set', { area: 'device', values: { reducedMotion: true } });
    await p.run('camera.set', { camera: { target: [1, 2, 3] }, durationMs: 500 });
    expect(standIn.moves.at(-1)).toEqual({ durationMs: 0, easing: 'cubic-in-out' });
  });
});

describe('snapshot steps keep the look, never the device', () => {
  it('a step saved has no device props; showing it restores its look through the model', async () => {
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    await p.run('settings.set', { area: 'device', values: { pixelScale: 1.75 } });
    await p.run('canvas.set', { look: { background: { color: 0x445566 } } });
    const key = (await p.run<{ key: string }>('snapshot.add', { title: 'dark' })).data!.key;
    await p.run('canvas.set', { look: { background: { color: 0x000000 } } });
    const saved = (await p.run<SavedFile>('session.save', { form: 'tree' })).data!;
    const tree = JSON.stringify(await treeOf(saved.bytes));
    expect(tree).not.toMatch(/pixelScale|canvas3dContext|1\.75|trackball/);
    await p.run('snapshot.apply', { key });
    await p.settle();
    expect(p.models.canvas.look().value.background.color).toBe(0x445566);
    expect(standIn.props.renderer.backgroundColor).toBe(0x445566);
    await p.run('snapshot.clear', { confirm: true }).catch(() => undefined);
  });
});

describe('a background style', () => {
  it('of another name starts from its own defaults, the patch over them', async () => {
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    await p.run('canvas.set', {
      look: { background: { style: { name: 'horizontalGradient', params: { topColor: 0x112233 } } } },
    });
    await p.settle();
    expect(standIn.props.postprocessing.background.variant).toMatchObject({
      name: 'horizontalGradient',
      params: { topColor: 0x112233, bottomColor: 0xeeeeee, ratio: 0.5 },
    });
  });
});

describe('an image picked as a file', () => {
  it('is drawn once an image was chosen, and is in a session saved: of the background, of the light', async () => {
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    const image = (source: object) => ({ name: 'image', params: { source } });
    const both = (source: object) => ({
      look: { background: { style: image(source) }, lighting: { params: { environment: image(source) } } },
    });
    const drawn = () =>
      [standIn.props.postprocessing.background.variant, standIn.props.renderer.environment].map(
        (v) => (v.params as { source: { name: string; params: Asset.File } }).source.params,
      );
    // (as its form has it: an image of no address first)
    await p.run('canvas.set', both({ name: 'url', params: '' }));
    const file = Asset.File(new File([new Uint8Array([1, 2, 3])], 'room.hdr'));
    await p.run('canvas.set', both({ name: 'file', params: file }));
    await p.settle();
    expect(drawn().map((a) => a.file === file.file)).toEqual([true, true]);
    const { bytes } = (await p.run<SavedFile>('session.save')).data!;
    await p.run('canvas.set', {
      look: { background: { style: { name: 'off' } }, lighting: { params: { environment: { name: 'off' } } } },
    });
    await p.run('session.open', { data: bytes });
    await p.settle();
    for (const a of drawn()) {
      expect(a.name).toBe('room.hdr');
      expect([...new Uint8Array(await a.file!.arrayBuffer())]).toEqual([1, 2, 3]);
    }
  });
});

describe('the projection is the look: `camera.set-projection` is kept', () => {
  it('stays orthographic after another look edit and a background toggle; one undo step', async () => {
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    const steps = p.models.history.steps.value.length;
    await p.run('camera.set-projection', { projection: 'orthographic', fov: 30 });
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    await p.run('canvas.set', { look: { outline: { on: true } } });
    await p.settle();
    expect(standIn.props.camera.mode).toBe('orthographic');
    await p.plugin.behaviors.setEnabled('look.behavior.background-follows-ui', true);
    await p.plugin.behaviors.setEnabled('look.behavior.background-follows-ui', false);
    await p.settle();
    expect(standIn.props.camera).toMatchObject({ mode: 'orthographic', fov: 30 });
    await p.run('history.undo');
    await p.run('history.undo');
    await p.settle();
    expect(standIn.props.camera.mode).toBe('perspective');
  });

  it('a session round-trip keeps it', async () => {
    await p.run('camera.set-projection', { projection: 'orthographic' });
    const saved = (await p.run<SavedFile>('session.save', { form: 'tree' })).data!;
    await p.run('camera.set-projection', { projection: 'perspective' });
    await p.run('session.open', { file: { name: saved.name, bytes: saved.bytes } });
    expect(p.models.canvas.look().value.camera.projection).toBe('orthographic');
  });
});

describe('the shown background: a view effect over the look', () => {
  it('is drawn, never saved and no undo step; null draws the look again', async () => {
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    const before = p.models.history.steps.value.length;
    await p.run('canvas.set-shown-background', { color: '#000000' });
    expect(standIn.props.renderer.backgroundColor).toBe(0);
    expect(p.models.history.steps.value.length).toBe(before);
    expect(p.models.canvas.look().value.background.color).toBe(engineLook().background.color);
    await p.run('canvas.set-shown-background', { color: null });
    expect(standIn.props.renderer.backgroundColor).toBe(engineLook().background.color);
  });

  it('the shown mark (the selection’s, plugin › Selection › Marks) is drawn over the look, never adopted as it', async () => {
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    const before = p.models.history.steps.value.length;
    p.models.canvas.shownMark.set({ selectColor: 0xffc400, selectEdgeColor: 0x7f6200, selectStrength: 0 });
    await p.settle();
    expect(standIn.props.renderer).toMatchObject({ selectColor: 0xffc400, selectStrength: 0 });
    expect(standIn.props.marking.selectEdgeColor).toBe(0x7f6200);
    expect(p.models.canvas.look().value.marking).toEqual(engineLook().marking);
    expect(p.models.history.steps.value.length).toBe(before);
    p.models.canvas.shownMark.set(undefined);
    await p.settle();
    expect(standIn.props.renderer.selectColor).toBe(engineLook().marking.selectColor);
    expect(standIn.props.renderer.selectStrength).toBe(engineLook().marking.selectStrength);
  });

  it('`look.behavior.background-follows-ui` is off; on, the shown background follows the UI theme', async () => {
    const info = () => p.plugin.behaviors.list().find((b) => b.id === 'look.behavior.background-follows-ui');
    expect(info()?.enabled).toBe(false);
    await p.plugin.behaviors.setEnabled('look.behavior.background-follows-ui', true);
    await p.settle();
    expect(p.models.canvas.shownBackground().value).toBe(0xffffff);
    p.models.settings.setUiTheme('dark');
    await p.settle();
    expect(p.models.canvas.shownBackground().value).toBe(0x000000);
    await p.plugin.behaviors.setEnabled('look.behavior.background-follows-ui', false);
    await p.settle();
    expect(p.models.canvas.shownBackground().value).toBeUndefined();
    p.models.settings.setUiTheme('light');
  });
});

describe('the background follows the theme unless the person set one (plugin › Canvas › The shown background)', () => {
  it('a background a person set shows in either theme, white chosen on purpose too; undone, the theme’s again', async () => {
    const id = 'look.behavior.background-follows-ui';
    const person = { origin: 'person' as const };
    await p.plugin.behaviors.setEnabled(id, true);
    p.models.settings.setUiTheme('dark');
    await p.settle();
    expect(p.models.canvas.shownBackground().value).toBe(0x000000);
    // a host's edit is not the person's: the theme's still shows over it
    await p.plugin.commands.run('canvas.set', { look: { background: { color: 0x336699 } } }, { origin: 'host' });
    await p.settle();
    expect(p.models.canvas.shownBackground().value).toBe(0x000000);
    // the person picks white, the defaults' color: theirs all the same
    await p.plugin.commands.run('canvas.set', { look: { background: { color: 0xffffff } } }, person);
    await p.settle();
    expect(p.models.canvas.backgroundSet().value).toBe(true);
    expect(p.models.canvas.shownBackground().value).toBeUndefined();
    p.models.settings.setUiTheme('light');
    await p.settle();
    expect(p.models.canvas.shownBackground().value).toBeUndefined();
    // undone to the host's color, then to the defaults': unset there, the theme's shows again
    await p.run('history.undo');
    await p.run('history.undo');
    await p.settle();
    expect(p.models.canvas.backgroundSet().value).toBe(false);
    expect(p.models.canvas.shownBackground().value).toBe(0xffffff);
    await p.plugin.behaviors.setEnabled(id, false);
    await p.settle();
  });

  it("a run with no origin is a person's (the runner's rule): a look row's edit, its transaction, keeps the color", async () => {
    const id = 'look.behavior.background-follows-ui';
    await p.plugin.behaviors.setEnabled(id, true);
    p.models.settings.setUiTheme('dark');
    await p.settle();
    expect(p.models.canvas.shownBackground().value).toBe(0x000000);
    // the row's edit: `models.canvas.edit`, sent as `canvas.set` with the gesture and no origin
    const tx = p.models.canvas.edit(undefined, 'background.color');
    tx.update(0x336699);
    await tx.commit();
    await p.settle();
    expect(p.models.canvas.look().value.background.color).toBe(0x336699);
    expect(p.models.canvas.backgroundSet().value).toBe(true);
    expect(p.models.canvas.shownBackground().value).toBeUndefined();
    await p.run('history.undo');
    await p.settle();
    expect(p.models.canvas.shownBackground().value).toBe(0x000000);
    await p.plugin.behaviors.setEnabled(id, false);
    await p.settle();
  });
});

describe('whose the background is goes with the look (plugin › Canvas › The shown background)', () => {
  const id = 'look.behavior.background-follows-ui';
  const standard = engineLook().background.color;
  // a theme whose background is not the look's own color
  const [theme, shown] = standard === 0xffffff ? (['dark', 0x000000] as const) : (['light', 0xffffff] as const);
  const drawn = () => p.models.canvas.shownBackground().value ?? p.models.canvas.look().value.background.color;
  const open = async (bytes: Uint8Array, name: string) => {
    await p.run('session.open', { file: { name, bytes } });
    await p.settle();
  };
  beforeEach(async () => {
    await p.plugin.behaviors.setEnabled(id, true);
    p.models.settings.setUiTheme(theme);
    await p.settle();
    expect(drawn()).toBe(shown);
  });
  afterEach(async () => {
    await p.plugin.behaviors.setEnabled(id, false);
    await p.settle();
  });

  it('the look’s own color picked over the theme’s: a step, undone, redone, saved and opened', async () => {
    const before = p.models.history.steps.value.length;
    const picked = await p.run('canvas.set', { look: { background: { color: standard } } });
    await p.settle();
    expect(picked.changed).toBe(true);
    expect(drawn()).toBe(standard);
    expect(p.models.history.steps.value.length).toBe(before + 1);
    await p.run('history.undo');
    await p.settle();
    expect(drawn()).toBe(shown);
    await p.run('history.redo');
    await p.settle();
    expect(drawn()).toBe(standard);
    // another edit undone leaves it
    await p.run('canvas.set', { look: { fog: { on: false } } });
    await p.run('history.undo');
    await p.settle();
    expect(drawn()).toBe(standard);
    const saved = (await p.run<SavedFile>('session.save', { form: 'tree' })).data!;
    await p.run('canvas.set', { look: { background: { color: standard, own: false } } });
    await p.settle();
    expect(drawn()).toBe(shown);
    await open(saved.bytes, saved.name);
    expect(p.models.canvas.backgroundSet().value).toBe(true);
    expect(drawn()).toBe(standard);
  });

  it('a session saved without it is judged by the color: the defaults’ is the theme’s, another is shown', async () => {
    /** The session as one saved before `own` was. */
    const old = async () => {
      const saved = (await p.run<SavedFile>('session.save', { form: 'tree' })).data!;
      const root = JSON.parse(new TextDecoder().decode(saved.bytes)) as Node;
      const look = root.children!.find((c) => c.kind === 'scene')!.children!.find((c) => c.kind === 'look')!;
      const background = (look.params!.props as unknown as { background: { own?: boolean } }).background;
      expect(background.own).toBe(true);
      delete background.own;
      return { bytes: new TextEncoder().encode(JSON.stringify(root)), name: saved.name };
    };
    await p.run('canvas.set', { look: { background: { color: standard } } });
    const plain = await old();
    await p.run('canvas.set', { look: { background: { color: 0x336699 } } });
    const blue = await old();
    await open(plain.bytes, plain.name);
    expect(p.models.canvas.backgroundSet().value).toBe(false);
    expect(drawn()).toBe(shown);
    await open(blue.bytes, blue.name);
    expect(p.models.canvas.backgroundSet().value).toBe(true);
    expect(drawn()).toBe(0x336699);
  });

  it('whose it is must be true or false', async () => {
    await expect(p.run('canvas.set', { look: { background: { own: 1 } } })).rejects.toMatchObject({ run: 'invalid' });
  });
});

describe('a transparent background (plugin › Canvas › Look and device)', () => {
  it('the canvas shows checkers behind it; an image exported has none, only the transparency', async () => {
    const fake = fakeImagePass();
    const standIn = withImagePass(standInCanvasHost([320, 200]), fake);
    await p.plugin.attachCanvas(standIn.host);
    await p.run('canvas.set', { look: { background: { transparent: true } } });
    await p.settle();
    // the canvas's element draws the checkers (the device's default, on)
    expect(standIn.props).toMatchObject({ transparentBackground: true, checkeredTransparentBackground: true });
    await p.run('export.image', { size: { width: 64, height: 48 } });
    // the export's pass: transparent, nothing of the checkers (the engine draws them in the element's style only)
    expect(fake.props.at(-1)).toMatchObject({ transparentBackground: true });
    expect(fake.props.at(-1)).not.toHaveProperty('checkeredTransparentBackground');
  });
});

describe('stereo and the settings areas', () => {
  it("stereo is the device's: a device setting the view takes, not in the look", async () => {
    const standIn = standInCanvasHost();
    await p.plugin.attachCanvas(standIn.host);
    await p.run('settings.set', { area: 'device', values: { stereo: true } });
    await p.settle();
    expect(standIn.props.camera.stereo.name).toBe('on');
    expect('stereo' in p.models.canvas.look().value.camera).toBe(false);
    await p.run('settings.set', { area: 'device', values: { stereo: false } });
  });

  it('two features giving one settings area fail creation', async () => {
    const twin = { id: 'twin', title: 'Twin', settings: { x: PD.Boolean(false) }, settingsArea: 'device' };
    await expect(testStructPlugin({ features: [twin] })).rejects.toMatchObject({
      code: 'struct.compose.duplicate-settings-area',
    });
  });
});
