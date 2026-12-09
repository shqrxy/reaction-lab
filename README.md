# Reaction lab

A free study tool for organic chemistry. Pick a reaction, watch the molecules move in 3D step by step, or switch to 2D for exam-style arrow-pushing.

Live site: https://shqrxy.github.io/reaction-lab/

## What's here

- `index.html` is the whole site in one file (three.js from a CDN, no build needed to serve it).
- `src/` holds the pieces `index.html` is built from: the 3D engine (`engine2.js`), reaction models (`rx2*.js`), the 2D mechanism data (`spec.js`, turned into drawings by `gen.js` with RDKit) and the page template.

## Adding a reaction

Add an entry to the RX list in the engine, add its id to `CHAPTERS`, add its 2D panels to `spec.js`, then rebuild `index.html` with `build.sh`.

## Ask Claude panel

Questions and screenshot reading only work when the page is opened as a Claude artifact while signed in to claude.ai. On this website the panel still matches typed reaction names to the library.
