# Lane SCENE-2: a simpler Focus, focus from Entities, Entities' leaves

**Model**: strong. **Owner**: SCENE's agent, resumed (Scene, the Focus group are yours). **Base**: `struct-viewer`
(`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a
later one; stop otherwise). Branch `struct/scene-2`. Beside you: the lane named at launch.

**Why**: the author's batch, 2026-11-26 ([fixes.md](../fixes.md) Open, the batch's SCENE-2 line): "the focus menu is
prolly too overcomplicated" (the group: the focused row, three "recent" rows two of which read "1 residue", the
ligand, the chain); "focusing should happen from the 'entities' subtree i think if people want that. the problem is it
currently doesn't work"; "in the entities: maybe the lowest level should not always be 'chain'. For ligands, it should
be the residues? and show both label and auth ids where they differ?"

**Read first**: your Scene and Focus code as merged (`scene-tree.ts`, `scene-focus.ts`, `scene-view.tsx`); views.md ›
Scene and Focus and measurements; the plugin's `focus.*`, the focus surroundings behavior; v5's Entities and focus
(`packages/plugin/ui/src/structure/focus.tsx`, the sequence's chain labels: label vs auth).

**Items**, a commit at each, a test each that fails on the parent:

1. **Focus, simpler**: the group holds the focused part (its name, Keep this view, Unfocus, its options) and nothing
   else by default; recent foci at most a short "Recent" fold with distinct names (never "1 residue" twice); the
   offers list goes, focusing moves to Entities (item 2) and the canvas. Propose the shape in your report with the
   design line; views.md amended. Proof: tests.
2. **Focus from Entities**: an entity's, a chain's or a residue's row focuses (its menu's Focus, a double-click as
   Scene's rows do), and it works: find why it doesn't today (the error the author saw: "No structure or component
   '<ref>'" may be this) and fix its cause. Proof: tests through the rows on 1TQN-like fixtures (a protein, a HEM, waters).
3. **Entities' leaves**: a polymer entity's leaves are its chains; a ligand's (non-polymer, branched) are its residues
   (one per instance: "HEM 508 | A"); water as one row per chain or a count; label and auth ids both shown where they
   differ ("A [auth B]", v5's form). Proof: tests on a fixture where label and auth differ.
4. **Branched entities with SNFG symbols** (the author, 2026-11-26: "do we have a good support for 'branched' (sugars
   generally) in the entity tree? Maybe we could even show SFNG icons for these in the tree? i am sure the glycan
   community would appreciate that"): a branched entity's row names it (its description, else its composition from
   the saccharides, e.g. "Man3GlcNAc2" where it reads cleanly) and its leaves are its saccharide residues (per instance,
   label and auth ids as item 3), each with its SNFG symbol as the row's icon: the shape and color from the engine's
   carbohydrate constants (`SaccharideShape`, `SaccharideColors`, `getSaccharideShape`, divided shapes split as SNFG
   draws them), drawn as a small inline SVG; an unknown saccharide gets SNFG's unknown symbol. The symbol is a
   `@molstar/ui` glyph taking a shape and colors (no model import in ui), so the sequence band and the hover label can
   use it later; the mapping from a residue to its symbol lives in the viewer or the plugin. Its name in the row's
   tooltip ("β-D-mannose (MAN)"). Proof: tests on a glycosylated fixture (shapes and colors against the engine's
   map), the icon rendered in jsdom, the layout check.
5. **The tree and the inspector apart** (the author, 2026-11-26: "maybe add border between the scene tree and
   inspect? and adjust padding accordingly?"): a divider between them (the shell's pattern, as panels' sections),
   the inspector's header on the panel's inset with room above it; a resizable split if the shell has one. Proof:
   jsdom tests; the layout check.
6. **The surroundings' default** (SETTINGS' finding, 2026-11-27): the focus surroundings behavior's default
   `nciParams.type.name: 'interactions'` fails its own params check, because that option exists only once the
   Interactions behavior registers its representation. Make the default valid whatever is registered: derive it,
   fall back, or register in order. Proof: a test where `behavior.params` validates the defaults with and without
   Interactions.
7. **Specs**: the viewer's `_spec` › Scene; views.md. Proof: the sections.

**How**: headless first; commands for every action; lazy rows as Entities are; the layout rules; nothing new in the
minimal spec; code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/scene-2`. Touches the viewer's `views/scene/`, the plugin's `focus` for a missing
argument, their tests and specs, views.md's lines, `Viewer/Scene` stories. Headers, hot files, stash, network, pane:
as every brief (never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`;
never `git stash`; no network; no browser pane; leave nothing running).

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), `pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 400 words): commits; each item with its proof; the Focus shape you chose; checks; the changelog
text; what to look at in the pane (1TQN: focus HEM from Entities, the Focus group, label vs auth).
