import { defineConfig } from 'vite';
import react from '@vitejs/plugin-react';
import { fileURLToPath, URL } from 'node:url';
import { createReadStream, promises as fs } from 'node:fs';
import path from 'node:path';

// Atlas data files are produced by ../build.py into ../public/atlas_data/.
// We serve them through a tiny middleware at /atlas_data/* in dev, and copy
// them into dist/atlas_data at build time.
const atlasDataDir = fileURLToPath(new URL('../public/atlas_data', import.meta.url));

function serveAtlasData() {
  return {
    name: 'serve-atlas-data',
    configureServer(server: any) {
      server.middlewares.use('/atlas_data', async (req: any, res: any, next: any) => {
        try {
          const reqPath = (req.url || '/').split('?')[0];
          const filePath = path.join(atlasDataDir, reqPath);
          if (!filePath.startsWith(atlasDataDir)) return next();
          const stat = await fs.stat(filePath).catch(() => null);
          if (!stat || !stat.isFile()) return next();
          const ext = path.extname(filePath).toLowerCase();
          const mime =
            ext === '.json' ? 'application/json' :
            ext === '.bin'  ? 'application/octet-stream' :
            ext === '.glb'  ? 'model/gltf-binary' : 'application/octet-stream';
          res.setHeader('Content-Type', mime);
          res.setHeader('Content-Length', stat.size);
          res.setHeader('Cache-Control', 'public, max-age=300');
          createReadStream(filePath).pipe(res);
        } catch {
          next();
        }
      });
    },
    async closeBundle() {
      // Copy atlas_data into dist/ so the prod build is self-contained.
      const distDir = fileURLToPath(new URL('./dist/atlas_data', import.meta.url));
      await fs.rm(distDir, { recursive: true, force: true });
      await fs.cp(atlasDataDir, distDir, { recursive: true });
    },
  };
}

export default defineConfig({
  plugins: [react(), serveAtlasData()],
  server: { port: 5173, host: 'localhost' },
  build: { outDir: 'dist', sourcemap: true },
});
