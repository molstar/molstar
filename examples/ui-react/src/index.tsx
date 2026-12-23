/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { CommandMenu } from '@molstar/ui/commands/command-menu/command-menu';
import { rootKeys } from '@molstar/ui/commands/root-keys';
import { Button } from '@molstar/ui/components/button/button';
import { Crop } from '@molstar/ui/components/crop/crop';
import { lucideImage } from '@molstar/ui/components/icon/lucide/image';
import { lucideRedo2 } from '@molstar/ui/components/icon/lucide/redo-2';
import { lucideUndo2 } from '@molstar/ui/components/icon/lucide/undo-2';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { Tree } from '@molstar/ui/components/tree/tree';
import { registerIcons } from '@molstar/ui/icons';
import { UiPart, useReactive, useScopeEffect, useValueState } from '@molstar/ui/react';
import { ThemeAttribute, ThemeLabels, type ThemeName, ThemeNames } from '@molstar/ui/styles/theme';
import { StrictMode, useRef, useState } from 'react';
import { createRoot } from 'react-dom/client';
import { type Album, createAlbum } from './album.js';
import { Fields } from './parts.js';
import { picture, Size } from './picture.js';
import './index.html';

// The icons the page names (the undo commands', a photo's), so the whole set of them is never loaded
registerIcons({ image: lucideImage, 'redo-2': lucideRedo2, 'undo-2': lucideUndo2 });

// A React page: React owns it (its layout, the theme, what is shown), the parts in it are `@molstar/ui`'s.

// The buttons of the page say what they run: the commands' titles, icons, keys and reasons are read from the album's
const Undo = { command: 'edit.undo' };
const Redo = { command: 'edit.redo' };
const OpenMenu = { command: 'menu.open' };

function AlbumPage({ onClose }: { onClose(): void }) {
  const [album] = useState(createAlbum);
  const [theme, setTheme] = useState<ThemeName>('light');
  const { commands, menu } = album;
  const menuOpen = useReactive(menu);
  const chosen = useReactive(album.chosen);
  const last = useReactive(album.history.steps)[0];

  // The keys of the page (the commands', the menu's, Escape's order) and its tooltips
  const page = useRef<HTMLDivElement>(null);
  useScopeEffect(() => {
    const keys = rootKeys(page.current!, {
      commands,
      menu: { open: menu, close: () => menu.set(false), command: 'menu.open' },
    });
    return () => keys.dispose();
  }, [commands, menu]);
  useScopeEffect(() => installTooltips(page.current!), []);

  return (
    <div ref={page} className="page" {...{ [ThemeAttribute]: theme }}>
      <header>
        <h1>Photo album</h1>
        <UiPart part={Button} props={{ action: Undo, source: commands }} />
        <UiPart part={Button} props={{ action: Redo, source: commands }} />
        <UiPart part={Button} props={{ action: OpenMenu, source: commands, labelled: true }} />
        <label>
          Theme{' '}
          <select value={theme} onChange={(e) => setTheme(e.target.value as ThemeName)}>
            {ThemeNames.map((name) => (
              <option key={name} value={name}>
                {ThemeLabels[name]}
              </option>
            ))}
          </select>
        </label>
        <button onClick={onClose}>Close the album</button>
      </header>
      <UiPart
        className="list"
        part={Tree<string>}
        props={{
          rows: album.rows,
          rowKey: (row) => row,
          level: (row) => (album.isAlbum(row) ? 0 : 1),
          expandable: album.isAlbum,
          expanded: album.open,
          onToggle: (row, open) => {
            const next = new Set(album.open.value);
            if (open) next.add(row);
            else next.delete(row);
            album.open.set(next);
          },
          selection: album.selection,
          render: (row) => ({ icon: 'image', label: album.label(row) }),
          'aria-label': 'Photos',
        }}
      />
      <Cropped album={album} />
      <UiPart part={Fields} props={{ album }} />
      <footer role="status">
        {chosen.length === 1 ? chosen[0].title : `${chosen.length} photos picked`}
        {last && ` · last edit: ${last.label}`}
      </footer>
      {menuOpen && (
        <UiPart className="menu" part={CommandMenu} props={{ manager: commands, onClose: () => menu.set(false) }} />
      )}
    </div>
  );
}

/** The last photo picked, with its crop: the picture is React's, the crop over it the library's. */
function Cropped({ album }: { album: Album }) {
  const photo = useReactive(album.shown);
  const [gesture] = useState(() => album.gesture('Crop'));
  return (
    <UiPart
      part={Crop}
      props={{
        value: album.crop,
        onChange: (crop) => album.change({ crop }),
        gesture,
        size: Size,
        minSide: 40,
        ready: useValueState(!!photo),
      }}
    >
      <img
        alt={photo?.title ?? 'No photo'}
        src={picture(photo)}
        style={{ display: 'block', width: '100%', filter: `brightness(${photo?.light ?? 100}%)` }}
      />
    </UiPart>
  );
}

function App() {
  const [open, setOpen] = useState(true);
  if (open) return <AlbumPage onClose={() => setOpen(false)} />;
  return <button onClick={() => setOpen(true)}>Open the album</button>;
}

createRoot(document.getElementById('app')!).render(
  <StrictMode>
    <App />
  </StrictMode>,
);
