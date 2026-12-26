/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { OwnAction } from '@molstar/ui/components/action/action';
import { Pending } from '@molstar/ui/components/button/pending';
import { codeFailed, type ContentState, DefaultContentWords } from '@molstar/ui/components/content/content-state';
import type { LoadOnce } from '@molstar/ui/load-once';
import type { StructPlugin } from '@molstar/struct-plugin';

interface Asked {
  readonly code: LoadOnce<unknown>;
  readonly what: string;
}

/**
 * The code of the tree's row kinds (viewer › Scene › Tree, Row code): chunks a scene needs, each asked for by its rows'
 * model. A row cannot say that its own code did not come (it is not listed, or has no facts), so one line over the tree
 * does, with a Retry for all that failed; `content` is it, none while nothing failed.
 */
export class SceneCode {
  readonly #failed = new State<readonly Asked[]>([]);
  readonly #content = new State<ContentState<never> | undefined>(undefined);
  readonly content: ReadonlyState<ContentState<never> | undefined> = this.#content.asReadonly;
  readonly #off: (() => void)[] = [];
  #disposed = false;
  readonly #retry: OwnAction = new Pending().action('retry', {
    label: DefaultContentWords.retry,
    run: () => Promise.allSettled(this.#failed.value.map((f) => f.code.load())),
  });

  constructor(private readonly plugin: StructPlugin) {}

  /** Asks for `code` now; `arrived` once it is in, by this ask or a later one. Resolves as this ask ended, either way. */
  need<T>(code: LoadOnce<T>, what: string, arrived: (code: T) => void): Promise<void> {
    const came = (value: T) => {
      if (!this.#disposed) arrived(value);
    };
    return code.load().then(came, (e: unknown) => {
      // the scene is gone: nobody to tell, and nothing would take the listener away
      if (this.#disposed) return;
      this.plugin.models.log.write({
        text: `${DefaultContentWords.couldNotLoad(what)}: ${e instanceof Error ? e.message : String(e)}`,
        kind: 'warning',
        source: 'scene',
      });
      const asked: Asked = { code, what };
      this.#set([...this.#failed.value, asked]);
      const off = listen(code.state, () => {
        if (code.state.value !== 'loaded') return;
        off();
        this.#set(this.#failed.value.filter((f) => f !== asked));
        arrived(code.value as T);
      });
      this.#off.push(off);
    });
  }

  #set(failed: readonly Asked[]) {
    this.#failed.set(failed);
    this.#content.set(
      failed.length
        ? codeFailed(
            failed.length > 1 ? 'Parts of the scene' : failed[0].what,
            failed.some((f) => f.code.isGone) || (failed.some((f) => f.code.isPerhapsGone) && 'perhaps'),
            this.#retry,
          )
        : undefined,
    );
  }

  dispose() {
    this.#disposed = true;
    for (const off of this.#off) off();
  }
}
