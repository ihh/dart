import path from 'node:path'

import { defineConfig } from 'vitest/config'

export default defineConfig({
  resolve: {
    // grammars from the repository's grammars/ directory, imported as text
    // ('@grammars/NAME.eg?raw'), as rollup.config.mjs does for the build
    alias: { '@grammars': path.resolve(__dirname, '../../../grammars') },
  },
  test: {
    environment: 'node',
    // fail with the missing build step named, not 'Cannot find module'
    globalSetup: ['test/preflight.ts'],
    include: ['test/**/*.test.ts'],
    testTimeout: 120_000,
  },
})
