## Core

- Fix `Oklab.clampChroma(out, lab)` with the same array as both taking most of an out-of-gamut color's chroma instead of
  just enough to fit the gamut: `Color.interpolateOklab`, `Oklab.interpolateColors`, `mapLightness` and `withLightness`
  gave a dull color there (an orange at L 0.56: `#886f5e` → `#b05a00`) (#2161)

## Seq\*

- Colors fitted to the gamut keep their saturation: in the dark theme, the cells of the schemes with a derived dark
  variant (`clustal-x`, `zappo`, `taylor`, `helix`, `strand`, `turn`, `buried`, `hydrophobicity`, `nucleotide`); in both
  themes, the logo's letters in most schemes, letter inks moved to 3:1 against their fill, and a continuous palette
  between bright colors of a spec's own. The default `classes` scheme, the token colors and the named ramps are as they
  were (#2161)
