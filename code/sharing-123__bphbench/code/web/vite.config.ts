import { defineConfig } from 'vite';

export default defineConfig({
  base: './',
  server: { port: 5178, strictPort: true, proxy: { '/api': 'http://127.0.0.1:8009', '/health': 'http://127.0.0.1:8009' } },
  build: { target: 'es2022', chunkSizeWarningLimit: 900 },
});
