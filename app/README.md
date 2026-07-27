# Vagus Atlas Viewer (Vite + React + r3f)

A modern replacement for the hand-rolled HTML in `../public/index.html`. It
reads the same `atlas_data/` files produced by `../build.py`, so the data
preprocessing pipeline is unchanged.

## Stack

- **Vite** — dev server, bundler
- **React 18** + **TypeScript**
- **@react-three/fiber** — declarative Three.js
- **@react-three/drei** — `TrackballControls` and helpers
- **Three.js 0.160**

## Layout

```
app/
├── package.json
├── vite.config.ts          # serves /atlas_data/* from ../public/atlas_data in dev,
│                           # copies it into dist/atlas_data on build
├── index.html
└── src/
    ├── main.tsx
    ├── App.tsx             # top-level state + boot
    ├── styles.css
    ├── lib/
    │   ├── types.ts        # Stage / Gene / TemplateMeta / SlotState
    │   ├── colors.ts       # SLOT_COLORS + per-level shade ramp
    │   └── atlasData.ts    # fetch + cache for index.json / template.bin
    └── components/
        ├── Header.tsx        # title + stage segmented toggle
        ├── ControlPanel.tsx  # left sidebar wrapper
        ├── SlotRow.tsx       # one gene-slot row (dot, select, clear ×)
        ├── LevelSliders.tsx  # template + per-level opacity sliders
        ├── Viewer.tsx        # <Canvas> + CameraRig + scene contents
        ├── TemplatePoints.tsx # custom-shader point cloud
        └── GeneContours.tsx   # GLB loader + nested level shells per gene
```

## First-time setup

```sh
cd app
npm install
```

## Dev

```sh
# 1. make sure atlas_data exists (only required once or after raw data changes)
cd .. && python build.py

# 2. start the dev server
cd app && npm run dev
# → http://localhost:5173
```

Atlas files are read straight from `../public/atlas_data/` — no copying needed
during development.

## Production build

```sh
cd app
npm run build       # → app/dist/  (includes dist/atlas_data/)
npm run preview     # local sanity check at :4173
```

The built `dist/` folder is self-contained: `index.html`, hashed JS bundles,
and a copy of `atlas_data/`. Drop it on any static host (GitLab Pages,
Netlify, Cloudflare Pages, etc.).

## What stayed in the old layout

- `../build.py` — still the data preprocessor, untouched
- `../public/atlas_data/` — still where preprocessed data lives
- `../public/index.html` (and `main.js`, `style.css`) — the previous viewer,
  left in place so this new one is parallel rather than destructive
