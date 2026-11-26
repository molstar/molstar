// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import { domCanvasHost } from '../index.js';

// The page's canvas host (viewer › Ports › Canvas host): a canvas in its container while attached, its observers and
// listeners removed with it, and nothing left when creating fails half way. The graphics context and Canvas3D are
// stand-ins (jsdom has no WebGL); the ResizeObserver and the media query are stubs that count.

const observers: { observed: Element[]; disconnected: boolean }[] = [];
const queries: { listeners: Set<() => void> }[] = [];

function stubPage() {
  vi.stubGlobal(
    'ResizeObserver',
    class {
      readonly rec = { observed: [] as Element[], disconnected: false };
      constructor() {
        observers.push(this.rec);
      }
      observe(el: Element) {
        this.rec.observed.push(el);
      }
      disconnect() {
        this.rec.disconnected = true;
      }
    },
  );
  vi.stubGlobal('matchMedia', () => {
    const q = { listeners: new Set<() => void>() };
    queries.push(q);
    return {
      matches: false,
      addEventListener: (_: string, l: () => void) => q.listeners.add(l),
      removeEventListener: (_: string, l: () => void) => q.listeners.delete(l),
    };
  });
}

function fakeContext() {
  return { pixelScale: 1, syncPixelScale: vi.fn(), dispose: vi.fn() } as unknown as Canvas3DContext & {
    dispose: ReturnType<typeof vi.fn>;
  };
}

afterEach(() => {
  observers.length = 0;
  queries.length = 0;
  document.body.innerHTML = '';
});

describe('domCanvasHost', () => {
  it('attaches a canvas filling its container, observed; disposing removes it, its observer and its listener', async () => {
    stubPage();
    const context = fakeContext();
    const c3d = { dispose: vi.fn(), requestResize: vi.fn() };
    vi.spyOn(Canvas3DContext, 'create').mockResolvedValue(context);
    vi.spyOn(Canvas3D, 'create').mockReturnValue(c3d as unknown as Canvas3D);
    const container = document.createElement('div');
    document.body.append(container);
    const host = domCanvasHost(container);
    expect(host.kind).toBe('dom');
    const made = await host.create();
    expect(container.querySelector('canvas')).toBeTruthy();
    expect(observers[0].observed).toEqual([container]);
    expect(queries.at(-1)!.listeners.size).toBe(1);
    made.dispose();
    expect(container.querySelector('canvas')).toBeNull();
    expect(observers[0].disconnected).toBe(true);
    expect(queries.every((q) => q.listeners.size === 0)).toBe(true);
    expect(c3d.dispose).toHaveBeenCalled();
    expect(context.dispose).toHaveBeenCalled();
  });

  it('a context that cannot be made leaves no canvas', async () => {
    stubPage();
    vi.spyOn(Canvas3DContext, 'create').mockRejectedValue(new Error('no WebGL'));
    const container = document.createElement('div');
    await expect(domCanvasHost(container).create()).rejects.toThrow('no WebGL');
    expect(container.querySelector('canvas')).toBeNull();
    expect(observers).toHaveLength(0);
  });

  it('a Canvas3D that throws after the context is made disposes the context and removes the canvas', async () => {
    stubPage();
    const context = fakeContext();
    vi.spyOn(Canvas3DContext, 'create').mockResolvedValue(context);
    vi.spyOn(Canvas3D, 'create').mockImplementation(() => {
      throw new Error('no extension');
    });
    const container = document.createElement('div');
    await expect(domCanvasHost(container).create()).rejects.toThrow('no extension');
    expect(context.dispose).toHaveBeenCalled();
    expect(container.querySelector('canvas')).toBeNull();
    expect(observers).toHaveLength(0);
    expect(queries).toHaveLength(0);
  });
});
