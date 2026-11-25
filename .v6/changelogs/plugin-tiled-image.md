## Tiled images in the image pass

- `@molstar/graphics`: images larger than the device's render target are rendered as tiles (sub-frusta with an overlap for each screen-space effect's reach) by the image pass (`ImagePass.getPixels`); screenshots and headless images use it. Tiled backgrounds span the frame; an effect that reaches past what a tile can overlap is turned off for that image, with a warning.
