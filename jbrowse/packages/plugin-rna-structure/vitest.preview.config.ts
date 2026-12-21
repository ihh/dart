import { defineConfig } from 'vitest/config'

// pnpm preview: draws the test structures as SVG files (scripts/preview.test.tsx)
export default defineConfig({
  test: {
    environment: 'node',
    include: ['scripts/preview.test.tsx'],
  },
})
