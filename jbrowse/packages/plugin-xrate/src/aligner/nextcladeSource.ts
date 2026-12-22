// Aligning in the browser with Nextclade's aligner, compiled to WebAssembly.
//
// Seeds on exact k-mer matches, chains them and fills an affine-gap band
// around the chain, with gap-open penalties that rise out of frame inside a
// coding sequence, so indels in genes prefer codon boundaries. Every sequence
// is aligned to the reference and insertions relative to it are reported
// rather than placed, so the result is in reference coordinates and the
// region's own coordinates still address it.

import { alignerBaseUrl } from '../alignerBase'

import type { AlignmentRequest, AlignmentResult, AlignmentSource } from '../core/alignmentSource'

export const NEXTCLADE_SOURCE_ID = 'nextclade'

// Nextclade's own default is 0.33, which is set for variation within a
// lineage. Across a genus seeds cover far less of the query -- measured at
// 0.5-3% over the test corpus -- so that default rejects most of what these
// analyses are pointed at. The alignments do not degrade as the threshold
// falls: a sequence admitted at 0.01 aligns at the same identity it would
// have at 0.33. Rejections name the coverage that was reached, so lowering it
// further is an informed choice.
export const DEFAULT_MIN_SEED_COVER = 0.01

interface AlignerModule {
  align_fasta: (refFasta: string, queryFasta: string, optionsJson: string) => string
  version: () => string
}

export interface WasmOutput {
  names: string[]
  rows: string[]
  rejected: { name: string; reason: string }[]
  warnings: { name: string; reason: string }[]
}

let loading: Promise<AlignerModule> | undefined

function load(): Promise<AlignerModule> {
  if (!loading) {
    const base = alignerBaseUrl()
    loading = import(/* @vite-ignore */ `${base}nextclade-align.js`).then(async (module) => {
      await module.default(`${base}nextclade-align_bg.wasm`)
      return module as AlignerModule
    })
    loading.catch(() => {
      loading = undefined
    })
  }
  return loading
}

export function toFasta(records: { name: string; sequence: string }[]) {
  return records.map(({ name, sequence }) => `>${name}\n${sequence}\n`).join('')
}

// What the module returned, as the analyses want it. Row 0 is the reference,
// so the alignment is anchored on the region as the view shows it: forward
// strand, starting where the region starts.
export function alignmentFromOutput(
  output: WasmOutput,
  request: AlignmentRequest,
  { description, key }: { description: string; key: string },
): AlignmentResult {
  return {
    alignment: { names: output.names, rows: output.rows },
    reference: {
      row: output.rows[0] ?? '',
      refName: request.region.refName,
      start: request.region.start + 1,
      reverse: false,
    },
    provenance: { sourceId: NEXTCLADE_SOURCE_ID, description, key },
    rejected: output.rejected,
    warnings: output.warnings,
  }
}

async function digest(canonical: string) {
  const subtle = globalThis.crypto?.subtle
  if (!subtle) return undefined
  const buffer = await subtle.digest('SHA-256', new TextEncoder().encode(canonical))
  return [...new Uint8Array(buffer)].map((b) => b.toString(16).padStart(2, '0')).join('')
}

export interface NextcladeSourceOptions {
  // Least fraction of a query that seed matches must cover before it is
  // aligned at all.
  minSeedCover?: number
}

export function nextcladeAlignmentSource({ minSeedCover = DEFAULT_MIN_SEED_COVER }: NextcladeSourceOptions = {}): AlignmentSource {
  return {
    id: NEXTCLADE_SOURCE_ID,
    name: 'Align here with Nextclade',
    description:
      'Aligns the sequences to the reference in the browser. Where the view has an annotation, indels in coding sequence prefer codon boundaries.',

    accepts(request: AlignmentRequest) {
      return request.sequences.length > 0 && request.reference.sequence.length > 0
    },

    async align(request: AlignmentRequest): Promise<AlignmentResult> {
      const aligner = await load()
      request.signal?.throwIfAborted()

      const options = { minSeedCover, gff3: request.annotations }
      const output: WasmOutput = JSON.parse(
        aligner.align_fasta(toFasta([request.reference]), toFasta(request.sequences), JSON.stringify(options)),
      )

      const key = await digest(
        JSON.stringify({
          source: NEXTCLADE_SOURCE_ID,
          build: aligner.version(),
          minSeedCover,
          annotations: request.annotations ?? null,
          reference: [request.reference.name, request.reference.sequence],
          sequences: request.sequences.map(({ name, sequence }) => [name, sequence]).sort(),
        }),
      )

      const aligned = output.rejected.length ? ` (${output.rejected.length} not aligned)` : ''
      return alignmentFromOutput(output, request, {
        description: `Nextclade aligner ${aligner.version()}, min seed cover ${minSeedCover}${aligned}`,
        key: key ?? '',
      })
    },
  }
}
