// Not a test: draws the test structures (and any in $RNA_PREVIEW_EXTRA, a
// JSON object of { name: { sequence, dotBracket } }) as SVG files and one
// HTML page in $RNA_PREVIEW_DIR, for looking at the layouts:
//   RNA_PREVIEW_DIR=/tmp/preview pnpm preview
import fs from 'node:fs'
import path from 'node:path'

import React from 'react'
import { renderToStaticMarkup } from 'react-dom/server'
import { it } from 'vitest'

import StructureDiagram from '../src/components/StructureDiagram'
import { arcLayout, radiateLayout } from '../src/layout'
import { prepareStructure } from '../src/feature'
import * as fixtures from '../test/fixtures'

const dir = process.env.RNA_PREVIEW_DIR

it('writes previews', () => {
  if (!dir) {
    throw new Error('set RNA_PREVIEW_DIR to the directory to write to')
  }
  fs.mkdirSync(dir, { recursive: true })
  const extra = process.env.RNA_PREVIEW_EXTRA ? JSON.parse(fs.readFileSync(process.env.RNA_PREVIEW_EXTRA, 'utf8')) : {}
  const all: Record<string, { sequence: string; dotBracket: string }> = { ...fixtures, ...extra }
  let html = '<html><body style="margin:0">'
  for (const [name, f] of Object.entries(all)) {
    const { structure: s, sequence } = prepareStructure({ structure: f.dotBracket, sequence: f.sequence })
    for (const layout of [radiateLayout(s), arcLayout(s)]) {
      const svg = renderToStaticMarkup(<StructureDiagram layout={layout} sequence={sequence} maxScale={24} />)
      fs.writeFileSync(path.join(dir, `${name}-${layout.kind}.svg`), svg)
      html += `<div style="display:inline-block;border:1px solid #ccc;margin:4px;vertical-align:top"><div>${name} ${layout.kind}</div>${svg}</div>`
    }
  }
  fs.writeFileSync(path.join(dir, 'index.html'), `${html}</body></html>`)
})
