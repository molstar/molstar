# Checklist: slice-9

The loop is slice-8's.

- [x] `plan.md` written; GATE 0: "how about we do "slice-9" and describe all the changes we made this morning after
      the overnight run ended + do the ligands in the sequence bar?"
- [x] **The morning** (2026-12-02, the author's look after slice-8's close; built in the session, each with its tests
      and a look in the app)
  - [x] The Beta badge styled: `ViewerRoot` out of the spec's import cycle (its rule was `[undefined] …`), a pill
        (`0883239a3`)
  - [x] Deploy at `struct-viewer/` then `struct-viewer/beta/` (the build relative: no base path); Storybook's groups
        Struct\*, Seq\*, UI; EC-147's row follows the code (`dcad737c9`, `6ad7a4abd`)
  - [x] EC-72: focus over several structures focuses each, framed together (`@molstar/plugin`'s focus entry `more`)
        (`6b255d652`)
  - [x] mod+K after a press on the chrome; the Unit cell row's ⋯ › Remove (`structure.remove-unit-cell`)
        (`c2a0ccf74`)
  - [x] A panel list's scrollbar shown and not clipped; a split's divider stays where it was let go (`8a53cc07e`)
  - [x] Show fewer after a Scene list shown in full (`30d691662`)
  - [x] Storybook: a Mol\* Introduction first, the Mol\* wordmark as its logo, smaller (`999672533`, `53fda24ed`)
  - [x] A tree's rows on the panel's right line, the bar beyond (`e35aaf03b`)
  - [x] **KINEMAGE-PANEL** (strong; brief `../slice-8/briefs/kinemage-panel.md`): the panel the Prism removal took,
        as a lazy Struct\* rail tab over new commands; a fresh review, a fix round (`a69eed77f`)
  - [x] `biome.json`: Kinemage's Struct\* parts import the viewer and ui (as ANVIL's, the author's word); every
        extension's v5 modules never import Struct\* (`7b4f038bc`)
  - [x] `origin/master` merged (its 29 commits already here; three conflicts) (`bd08602cc`)
  - [x] A mouse click on a toolbar button's badge runs it (Select's level) (`5ed90f31e`)
  - [x] A view toolbar's labelled button's icon in the rows' icon slot (Scene's Preset over the chevrons)
        (`335eae146`)
  - [x] Snapshots' grip the shared one, on the right; the titles on the text column (`220300f9f`)
  - [x] The sequence band's wells 8px from its edges, as the toolbar's (`5f7987b99`); the shell's main area the
        canvas's color (`7da43467e`)
  - [x] Snapshots: compact rows plain (`ViewRow`'s `plain` a state); the transition's removes in a ⋯ menu (they ran
        past the inspector); the rail's Snapshots icon the stack, Scene's a box (the camera read as a screenshot)
- [x] **SEQ-LIGANDS** (strong, `86ae56c6a`; the author: "defaults are fine, go ahead"): ligands in the sequence band by
      default, each kind turned on and off from Scene's Sequence row menu and its inspector, `briefs/seq-ligands.md`;
      a fresh review, a fix round (chips follow the chains and collapse, labels told apart, old sessions keep their
      look)
- [x] **CLOSE**: the wide run (`merge-checks.mjs --base struct-viewer --full`, all green), the record
      (`records/slice-9/2026-12-02-slice-9.md`), the merged lane branches removed; the PR to `master`: carried (the
      author's word for the push)
