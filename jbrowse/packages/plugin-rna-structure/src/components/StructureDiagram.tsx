import React, { useMemo } from 'react'

import { COLORS, probabilityColor, probabilityTextColor } from '../colors'
import { pairKind } from '../sequence'

import { placeLabels } from '../layout'

import type { Bounds, Label, Layout, Point } from '../layout'
import type { Pair } from '../notation'

export type Numbering = 'rna' | 'genome' | 'none'

export interface DiagramProps {
  layout: Layout
  /** one letter per base; without it, bases are drawn as plain circles */
  sequence?: string
  /** per-base pair probabilities, in [0, 1], drawn as colors */
  probabilities?: number[]
  numbering?: Numbering
  /** genome coordinate of the first base, and whether coordinates decrease along the RNA */
  genome?: { refName: string; first: number; strand: 1 | -1 }
  /** pixels per backbone step, at most */
  maxScale?: number
  /** the space available, in pixels; the drawing is scaled down to fit */
  width?: number
  title?: string
  onHoverBase?: (base: number | undefined) => void
}

const RADIUS = 0.42
const PADDING = 0.8
// below this many pixels per backbone step, letters are unreadable: draw dots
const MIN_LETTER_SCALE = 9

const fmt = (v: number) => Math.round(v * 1000) / 1000

/** Pixels per backbone step for a layout drawn in at most `width` pixels. */
export function diagramScale(layout: Layout, width?: number, maxScale = 18) {
  // labels add about two units on each side
  const w = layout.bounds.maxX - layout.bounds.minX + 2 * PADDING + 4
  return width ? Math.max(0.5, Math.min(maxScale, width / w)) : maxScale
}

function genomePosition(genome: DiagramProps['genome'], base: number) {
  return genome ? genome.first + genome.strand * base : base + 1
}

/** Bases to number, with their labels: every tenth base, by RNA position or genome coordinate. */
export function numberedBases(n: number, numbering: Numbering, genome?: DiagramProps['genome']) {
  const out: { base: number; label: string }[] = []
  if (numbering === 'none') {
    return out
  }
  for (let k = 0; k < n; k++) {
    const position = numbering === 'genome' && genome ? genomePosition(genome, k) : k + 1
    if (position % 10 === 0) {
      out.push({ base: k, label: position.toLocaleString('en-US') })
    }
  }
  return out
}

/** The 5' and 3' ends, then every tenth base, placed clear of the drawing. */
export function diagramLabels(layout: Layout, numbering: Numbering, genome?: DiagramProps['genome']): Label[] {
  const { positions } = layout
  const n = positions.length
  const wanted: { base: number; text: string; direction?: Point }[] = []
  if (n > 1) {
    const away = (from: Point, to: Point) => ({ x: to.x - from.x, y: to.y - from.y })
    wanted.push({ base: 0, text: '5′', direction: away(positions[1]!, positions[0]!) })
    wanted.push({ base: n - 1, text: '3′', direction: away(positions[n - 2]!, positions[n - 1]!) })
  }
  for (const { base, label } of numberedBases(n, numbering, genome)) {
    wanted.push({ base, text: label })
  }
  return placeLabels(layout, wanted)
}

function labelledBounds(bounds: Bounds, labels: Label[]): Bounds {
  const b = { ...bounds }
  for (const { x, y, anchor, text } of labels) {
    const width = text.length * 0.35
    const x0 = anchor === 'start' ? x : anchor === 'end' ? x - width : x - width / 2
    b.minX = Math.min(b.minX, x0)
    b.maxX = Math.max(b.maxX, x0 + width)
    b.minY = Math.min(b.minY, y - 0.4)
    b.maxY = Math.max(b.maxY, y + 0.4)
  }
  return b
}

function arcPath(a: Point, b: Point, above: boolean, offset: number) {
  const r = Math.abs(b.x - a.x) / 2
  const y = above ? a.y - offset : a.y + offset
  return `M${fmt(a.x)} ${fmt(y)}A${fmt(r)} ${fmt(r)} 0 0 ${above ? 1 : 0} ${fmt(b.x)} ${fmt(y)}`
}

// a pseudoknot drawn in the radiate layout: a curve bowing away from the drawing's centre
function pseudoknotPath(a: Point, b: Point, centre: Point) {
  const mid = { x: (a.x + b.x) / 2, y: (a.y + b.y) / 2 }
  const away = { x: mid.x - centre.x, y: mid.y - centre.y }
  const len = Math.hypot(away.x, away.y) || 1
  const bow = Math.min(6, Math.hypot(b.x - a.x, b.y - a.y) * 0.25)
  const c = { x: mid.x + (away.x / len) * bow, y: mid.y + (away.y / len) * bow }
  return `M${fmt(a.x)} ${fmt(a.y)}Q${fmt(c.x)} ${fmt(c.y)} ${fmt(b.x)} ${fmt(b.y)}`
}

function PairLine({ pair, layout, sequence }: { pair: Pair; layout: Layout; sequence?: string }) {
  const a = layout.positions[pair.i]!
  const b = layout.positions[pair.j]!
  const kind = pairKind(sequence?.[pair.i], sequence?.[pair.j])
  if (layout.kind === 'arc') {
    return <path d={arcPath(a, b, true, 0.55)} fill="none" stroke={COLORS.pair} strokeWidth={0.12} data-pair={`${pair.i + 1}-${pair.j + 1}`} />
  }
  const mid = { x: (a.x + b.x) / 2, y: (a.y + b.y) / 2 }
  return (
    <g data-pair={`${pair.i + 1}-${pair.j + 1}`}>
      <line
        x1={fmt(a.x)}
        y1={fmt(a.y)}
        x2={fmt(b.x)}
        y2={fmt(b.y)}
        stroke={COLORS.pair}
        strokeWidth={0.12}
        strokeDasharray={kind === 'other' ? '0.2 0.15' : undefined}
      />
      {kind === 'wobble' ? <circle cx={fmt(mid.x)} cy={fmt(mid.y)} r={0.16} fill={COLORS.pair} /> : null}
    </g>
  )
}

/**
 * A secondary structure diagram as plain SVG, in the layout's units (one
 * backbone step) scaled to pixels. Everything is styled with attributes, so
 * the SVG element can be saved as a file as it is.
 */
export default function StructureDiagram(props: DiagramProps) {
  const { layout, sequence, probabilities, numbering = 'rna', genome, title, onHoverBase } = props
  const scale = diagramScale(layout, props.width, props.maxScale)
  const letters = Boolean(sequence) && scale >= MIN_LETTER_SCALE
  const { positions, bounds } = layout
  const n = positions.length
  const labels = useMemo(() => diagramLabels(layout, numbering, genome), [layout, numbering, genome])
  const box = labelledBounds(bounds, labels)
  const minX = box.minX - PADDING
  const minY = box.minY - PADDING
  const w = box.maxX - box.minX + 2 * PADDING
  const h = box.maxY - box.minY + 2 * PADDING
  const centre = { x: (bounds.minX + bounds.maxX) / 2, y: (bounds.minY + bounds.maxY) / 2 }
  const backbone = positions.map((p) => `${fmt(p.x)},${fmt(p.y)}`).join(' ')
  const partners = new Array<number>(n).fill(-1)
  for (const { i, j } of [...layout.pairs, ...layout.pseudoknots]) {
    partners[i] = j
    partners[j] = i
  }
  const baseTitle = (k: number) => {
    const letter = sequence?.[k] ?? ''
    const where = genome ? ` (${genome.refName}:${genomePosition(genome, k).toLocaleString('en-US')})` : ''
    const p = probabilities ? `, pair probability ${probabilities[k]!.toFixed(2)}` : ''
    const paired = partners[k]! >= 0 ? `, paired with ${partners[k]! + 1}` : ''
    return `${letter}${letter ? ' ' : ''}${k + 1}${where}${paired}${p}`
  }

  return (
    <svg
      xmlns="http://www.w3.org/2000/svg"
      viewBox={`${fmt(minX)} ${fmt(minY)} ${fmt(w)} ${fmt(h)}`}
      width={Math.round(w * scale)}
      height={Math.round(h * scale)}
      fontFamily="Helvetica, Arial, sans-serif"
      // the page's letter spacing (often in px, which here would be in
      // backbone units) must not leak into the drawing
      letterSpacing={0}
      wordSpacing={0}
      style={{ letterSpacing: 0, wordSpacing: 0, fontStyle: 'normal', fontWeight: 'normal', lineHeight: 'normal' }}
      role="img"
      aria-label={title ?? 'RNA secondary structure'}
      data-testid="rna-structure-diagram"
      data-layout={layout.kind}
      data-bases={n}
      data-pairs={layout.pairs.length + layout.pseudoknots.length}
    >
      {title ? <title>{title}</title> : null}
      <rect x={fmt(minX)} y={fmt(minY)} width={fmt(w)} height={fmt(h)} fill="#ffffff" />
      {layout.kind === 'arc' ? (
        <line x1={0} y1={0} x2={fmt(bounds.maxX)} y2={0} stroke={COLORS.backbone} strokeWidth={0.1} />
      ) : (
        <polyline points={backbone} fill="none" stroke={COLORS.backbone} strokeWidth={0.1} strokeLinejoin="round" />
      )}
      <g data-kind="pairs">
        {layout.pairs.map((pair) => (
          <PairLine key={pair.i} pair={pair} layout={layout} sequence={sequence} />
        ))}
      </g>
      <g data-kind="pseudoknots" fill="none" stroke={COLORS.pseudoknot} strokeWidth={0.12} strokeDasharray="0.35 0.2">
        {layout.pseudoknots.map(({ i, j }) => (
          <path
            key={i}
            data-pair={`${i + 1}-${j + 1}`}
            d={
              layout.kind === 'arc'
                ? arcPath(positions[i]!, positions[j]!, false, 0.55)
                : pseudoknotPath(positions[i]!, positions[j]!, centre)
            }
          />
        ))}
      </g>
      <g data-kind="labels" fill={COLORS.muted}>
        {labels.map(({ base, text, x, y, anchor, tick }) => {
          const end = text.endsWith('′')
          return (
            <g key={`${base}-${text}`} data-label={end ? 'end' : 'number'}>
              {end ? null : (
                <line
                  x1={fmt(tick[0].x)}
                  y1={fmt(tick[0].y)}
                  x2={fmt(tick[1].x)}
                  y2={fmt(tick[1].y)}
                  stroke={COLORS.muted}
                  strokeWidth={0.06}
                />
              )}
              <text
                x={fmt(x)}
                y={fmt(y)}
                textAnchor={anchor}
                dominantBaseline="central"
                fontSize={end ? 0.65 : 0.6}
                fontWeight={end ? 'bold' : undefined}
              >
                {text}
              </text>
            </g>
          )
        })}
      </g>
      <g data-kind="bases" textAnchor="middle">
        {positions.map((p, k) => {
          const prob = probabilities?.[k]
          const fill = prob === undefined ? COLORS.baseFill : probabilityColor(prob)
          return (
            <g
              key={k}
              data-base={k + 1}
              onMouseEnter={onHoverBase ? () => onHoverBase(k) : undefined}
              onMouseLeave={onHoverBase ? () => onHoverBase(undefined) : undefined}
            >
              <title>{baseTitle(k)}</title>
              {letters ? (
                <>
                  <circle cx={fmt(p.x)} cy={fmt(p.y)} r={RADIUS} fill={fill} stroke={COLORS.baseStroke} strokeWidth={0.05} />
                  <text x={fmt(p.x)} y={fmt(p.y)} dominantBaseline="central" fontSize={0.62} fill={prob === undefined ? COLORS.text : probabilityTextColor(prob)}>
                    {sequence![k]}
                  </text>
                </>
              ) : (
                <circle
                  cx={fmt(p.x)}
                  cy={fmt(p.y)}
                  r={sequence ? 0.28 : 0.32}
                  fill={prob === undefined ? COLORS.dot : fill}
                  stroke={prob === undefined ? 'none' : COLORS.baseStroke}
                  strokeWidth={0.04}
                />
              )}
            </g>
          )
        })}
      </g>
    </svg>
  )
}
