/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/session-scene`: a saved session as a page's scene (plugin › Loading › A scene in a page), a few
// lines over `session.open`. What reads and draws one loads with it.

import { unrecorded } from './commands/types.js';
import type { StructFeature } from './spec.js';
import type { Scene, SceneHost, SceneSpec, ViewIssue, ViewResult } from './scene-spec.js';
import type { SessionOpenArgs, SessionOpenReport } from './session/types.js';

/** A session by its address, or its bytes (`.molsx`) or text (`.molsj`). */
export interface SessionScene {
  readonly session: string | Uint8Array;
}

const Ending = /\.mol(?:s?[jx])(?:[?#]|$)/i;

/** Whether an address is a session's by its ending: `.molsx`, `.molsj`, v5's `.molx` and `.molj`. */
export const isSessionAddress = (address: string): boolean => !/^\s*\{/.test(address) && Ending.test(address);

const isScene = (v: unknown): v is SessionScene =>
  typeof v === 'object' &&
  v !== null &&
  'session' in v &&
  (typeof v.session === 'string' || v.session instanceof Uint8Array);

/** What a plugin that shows a session is made with beyond a page's. */
export const sessionFeatures = (): Promise<StructFeature[]> =>
  import('./session-features.js').then((m) => [...m.SessionFeatures]);

/** What `session.open` is given to read one. */
export function sessionSource({ session }: SessionScene): SessionOpenArgs {
  if (typeof session !== 'string') return { data: session };
  return /^\s*\{/.test(session) ? { data: session } : { url: session };
}

/** What an open came to: what is not there by name, the rest of what it noted a hint. */
export function sessionIssues({ missing = [], issues }: SessionOpenReport): ViewIssue[] {
  return [
    ...missing.map(({ what, why }) => ({
      code: 'struct.session.not-restored',
      message: `${what} is not shown: ${why}`,
    })),
    ...issues.map(({ code, message }) => ({ code, message, isHint: true as const })),
  ];
}

export const SavedSession: SceneSpec<SessionScene | `${string}.molsx` | `${string}.molsj`> = {
  id: 'session',
  is: (v): v is SessionScene => isScene(v) || (typeof v === 'string' && isSessionAddress(v)),
  example: "{ session: 'scene.molsx' }, a file saved from the viewer",
  open(host: SceneHost): Scene<SessionScene | string> {
    let shown: { readonly session: string | Uint8Array; readonly result: ViewResult } | undefined;
    let last = 0;
    return {
      async show([value], { retry, restored }) {
        const scene = typeof value === 'string' ? { session: value } : value;
        const mine = ++last;
        const plugin = await host.plugin({ features: await sessionFeatures() });
        // (a page that says all of its state at each render says the same session)
        if (!retry && !restored && shown?.session === scene.session) return shown.result;
        const r = await plugin.commands.run(
          'session.open',
          { ...sessionSource(scene), confirm: true },
          unrecorded({ origin: host.origin }),
        );
        if (mine !== last) return { ok: true, issues: [], overtaken: true };
        if (!r.ok) {
          const { message, hint, detail } = r;
          shown = undefined;
          return {
            ok: false,
            issues: [{ code: detail?.code ?? 'struct.session.failed', message, ...(hint ? { hint } : {}) }],
          };
        }
        const issues = r.value ? sessionIssues(r.value) : [];
        const result = { ok: !issues.some((i) => !i.isHint), issues };
        shown = { session: scene.session, result };
        return result;
      },
    };
  },
};
