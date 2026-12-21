import React from 'react'
import { renderToStaticMarkup } from 'react-dom/server'
import { describe, expect, it } from 'vitest'

import { HAIRPIN, PSEUDOKNOT, TRNA } from './fixtures'
import { probabilityColor } from '../src/colors'
import StructureDiagram, { numberedBases } from '../src/components/StructureDiagram'
import { prepareStructure } from '../src/feature'
import { arcLayout, radiateLayout } from '../src/layout'
import { parseStructure } from '../src/notation'

import type { DiagramProps } from '../src/components/StructureDiagram'

const count = (html: string, pattern: RegExp) => (html.match(pattern) ?? []).length

function render(props: DiagramProps) {
  return renderToStaticMarkup(<StructureDiagram {...props} />)
}

describe('the SVG diagram', () => {
  const trna = parseStructure(TRNA.dotBracket)

  it('draws every base as a letter, and every pair', () => {
    const html = render({ layout: radiateLayout(trna), sequence: TRNA.sequence })
    expect(html.startsWith('<svg')).toBe(true)
    expect(html).toContain('xmlns="http://www.w3.org/2000/svg"')
    expect(count(html, /data-base="/g)).toBe(76)
    expect(count(html, /data-pair="/g)).toBe(21)
    expect(html).toContain('data-bases="76"')
    // letters, in order
    const letters = [...html.matchAll(/<text[^>]*font-size="0.62"[^>]*>([ACGU])<\/text>/g)].map((m) => m[1]).join('')
    expect(letters).toBe(TRNA.sequence)
    // G-U pairs get a dot
    expect(html).toMatch(/data-pair="4-69"><line[^>]*>(<\/line>)?<circle/)
  })

  it('numbers every tenth base, and labels the ends', () => {
    const html = render({ layout: radiateLayout(trna), sequence: TRNA.sequence })
    expect(count(html, /data-label="number"/g)).toBe(7)
    expect(count(html, /data-label="end"/g)).toBe(2)
    expect(html).toContain('>70</text>')
    expect(html).toContain('5′')
  })

  it('numbers in genome coordinates, along either strand', () => {
    expect(numberedBases(30, 'genome', { refName: 'c', first: 1005, strand: 1 }).map((b) => [b.base, b.label])).toEqual([
      [5, '1,010'],
      [15, '1,020'],
      [25, '1,030'],
    ])
    expect(numberedBases(12, 'genome', { refName: 'c', first: 1015, strand: -1 }).map((b) => [b.base, b.label])).toEqual([
      [5, '1,010'],
    ])
    expect(numberedBases(30, 'none')).toEqual([])
    const html = render({
      layout: radiateLayout(trna),
      sequence: TRNA.sequence,
      numbering: 'genome',
      genome: { refName: 'chrT', first: 2001, strand: 1 },
    })
    expect(html).toContain('>2,010</text>')
    expect(html).toContain('chrT:2,001')
  })

  it('draws dots instead of letters when the diagram is small', () => {
    const html = render({ layout: radiateLayout(trna), sequence: TRNA.sequence, width: 120 })
    expect(count(html, /data-base="/g)).toBe(76)
    expect(count(html, /font-size="0.62"/g)).toBe(0)
  })

  it('draws plain circles without a sequence', () => {
    const html = render({ layout: radiateLayout(parseStructure(HAIRPIN.dotBracket)) })
    expect(count(html, /data-base="/g)).toBe(14)
    expect(count(html, /font-size="0.62"/g)).toBe(0)
  })

  it('colors bases by pair probability', () => {
    const probabilities = Array.from({ length: 14 }, (_, k) => k / 13)
    const html = render({ layout: radiateLayout(parseStructure(HAIRPIN.dotBracket)), sequence: HAIRPIN.sequence, probabilities })
    expect(html).toContain(`fill="${probabilityColor(0)}"`)
    expect(html).toContain(`fill="${probabilityColor(1)}"`)
    expect(html).toContain('pair probability 1.00')
    expect(probabilityColor(0)).toBe('#cce3fd')
    expect(probabilityColor(1)).toBe('#0e3d7e')
  })

  it('draws pseudoknots as dashed curves, and arc diagrams as arcs', () => {
    const s = parseStructure(PSEUDOKNOT.dotBracket)
    const radiate = render({ layout: radiateLayout(s), sequence: PSEUDOKNOT.sequence })
    expect(count(radiate, /data-pair="/g)).toBe(12)
    expect(count(radiate, /<path data-pair="[^"]*" d="M[^"]*Q/g)).toBe(6)
    const arcs = render({ layout: arcLayout(s), sequence: PSEUDOKNOT.sequence })
    expect(arcs).toContain('data-layout="arc"')
    expect(count(arcs, /<path[^>]*d="M[^"]*A/g)).toBe(12)
  })

  it('draws a prepared feature structure with its warnings handled', () => {
    const p = prepareStructure({ structure: TRNA.wuss, sequence: TRNA.sequence })
    const html = render({ layout: radiateLayout(p.structure), sequence: p.sequence })
    expect(count(html, /data-base="/g)).toBe(76)
  })
})
