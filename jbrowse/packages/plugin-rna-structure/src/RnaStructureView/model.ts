import { BaseViewModel } from '@jbrowse/core/pluggableElementTypes/models'
import { getSession } from '@jbrowse/core/util'
import { types } from '@jbrowse/mobx-state-tree'

import { serviceUrls } from '../config'
import { prepareStructure } from '../feature'
import { ServiceError } from '../net'
import { runR2dt } from '../r2dt'
import { fetchRnacentralDiagram } from '../rnacentral'

import type { Numbering } from '../components/StructureDiagram'
import type { GenomeLocation, PreparedStructure } from '../feature'
import type { R2dtResult } from '../r2dt'
import type { RnacentralDiagram } from '../rnacentral'
import type { MenuItem } from '@jbrowse/core/ui'
import type { Instance } from '@jbrowse/mobx-state-tree'

export const RENDERERS = ['radiate', 'arc', 'r2dt', 'rnacentral'] as const
export type Renderer = (typeof RENDERERS)[number]

/** The state of a request to a web service. */
export type Remote<T> =
  | { state: 'idle' }
  | { state: 'running'; status: string }
  | { state: 'done'; result: T }
  | { state: 'error'; error: string; kind?: string }

function message(e: unknown) {
  return e instanceof Error ? e.message : String(e)
}

/**
 * The RNA structure view. Its inputs (sequence, structure, where they come
 * from) and display choices are saved with the session; diagrams fetched
 * from R2DT and RNAcentral are not.
 */
const stateModel = types
  .compose(
    'RnaStructureView',
    BaseViewModel,
    types.model({
      type: types.literal('RnaStructureView'),
      name: types.optional(types.string, ''),
      structure: types.optional(types.string, ''),
      sequence: types.optional(types.string, ''),
      probabilities: types.maybe(types.frozen<number[]>()),
      urs: types.optional(types.string, ''),
      location: types.maybe(types.frozen<GenomeLocation>()),
      renderer: types.optional(types.enumeration<Renderer>('Renderer', [...RENDERERS]), 'radiate'),
      numbering: types.optional(types.enumeration<Numbering>('Numbering', ['rna', 'genome', 'none']), 'rna'),
      flipped: types.optional(types.boolean, false),
      zoom: types.optional(types.number, 1),
      editing: types.optional(types.boolean, false),
    }),
  )
  .volatile(() => ({
    r2dt: { state: 'idle' } as Remote<R2dtResult>,
    rnacentral: { state: 'idle' } as Remote<RnacentralDiagram>,
    abort: undefined as AbortController | undefined,
  }))
  .views((self) => ({
    /** the structure, parsed and checked against the sequence */
    get prepared(): { value?: PreparedStructure; error?: string } {
      if (!self.structure.trim()) {
        return {}
      }
      try {
        return {
          value: prepareStructure({
            structure: self.structure,
            sequence: self.sequence.trim() || undefined,
            probabilities: self.probabilities,
            location: self.location,
          }),
        }
      } catch (e) {
        return { error: message(e) }
      }
    },
  }))
  .actions((self) => ({
    setInputs(inputs: { name: string; sequence: string; structure: string }) {
      self.name = inputs.name
      self.sequence = inputs.sequence
      self.structure = inputs.structure
      self.r2dt = { state: 'idle' }
      self.rnacentral = { state: 'idle' }
      if (inputs.name) {
        self.displayName = `Structure of ${inputs.name}`
      }
    },
    setRenderer(renderer: Renderer) {
      self.renderer = renderer
    },
    setNumbering(numbering: Numbering) {
      self.numbering = numbering
    },
    setFlipped(flag: boolean) {
      self.flipped = flag
    },
    setZoom(zoom: number) {
      self.zoom = Math.min(8, Math.max(0.25, zoom))
    },
    setEditing(flag: boolean) {
      self.editing = flag
    },
    setR2dt(r2dt: Remote<R2dtResult>) {
      self.r2dt = r2dt
    },
    setRnacentral(rnacentral: Remote<RnacentralDiagram>) {
      self.rnacentral = rnacentral
    },
    setAbort(controller: AbortController | undefined) {
      self.abort = controller
    },
  }))
  .actions((self) => ({
    cancel() {
      self.abort?.abort()
    },
    /** Send the sequence (and the structure, if wanted) to EBI's R2DT. */
    async drawWithR2dt(email: string, sendStructure: boolean) {
      const prepared = self.prepared.value
      if (!prepared?.sequence) {
        self.setR2dt({ state: 'error', error: 'R2DT needs the sequence, and there is none', kind: 'input' })
        return
      }
      self.abort?.abort()
      const controller = new AbortController()
      self.setAbort(controller)
      self.setR2dt({ state: 'running', status: 'Submitting' })
      try {
        const result = await runR2dt(
          {
            email,
            name: self.name || 'sequence',
            sequence: prepared.sequence,
            structure: sendStructure ? prepared.structure.dotBracket : undefined,
          },
          {
            baseUrl: serviceUrls(getSession(self)).r2dt,
            signal: controller.signal,
            onStatus: (status, jobId) => self.setR2dt({ state: 'running', status: `${status} (job ${jobId})` }),
          },
        )
        self.setR2dt({ state: 'done', result })
      } catch (e) {
        self.setR2dt({ state: 'error', error: message(e), kind: e instanceof ServiceError ? e.kind : undefined })
      } finally {
        if (self.abort === controller) {
          self.setAbort(undefined)
        }
      }
    },
    /** Fetch RNAcentral's diagram for the view's URS identifier. */
    async fetchRnacentral() {
      if (!self.urs) {
        return
      }
      self.abort?.abort()
      const controller = new AbortController()
      self.setAbort(controller)
      self.setRnacentral({ state: 'running', status: `Fetching ${self.urs} from RNAcentral` })
      try {
        const result = await fetchRnacentralDiagram(self.urs, {
          baseUrl: serviceUrls(getSession(self)).rnacentral,
          signal: controller.signal,
        })
        self.setRnacentral({ state: 'done', result })
      } catch (e) {
        self.setRnacentral({ state: 'error', error: message(e), kind: e instanceof ServiceError ? e.kind : undefined })
      } finally {
        if (self.abort === controller) {
          self.setAbort(undefined)
        }
      }
    },
    beforeDestroy() {
      self.abort?.abort()
    },
  }))
  .views((self) => ({
    menuItems(): MenuItem[] {
      return [
        {
          label: 'Edit sequence and structure',
          onClick: () => self.setEditing(true),
        },
        {
          label: 'Flip vertically',
          type: 'checkbox',
          checked: self.flipped,
          onClick: () => self.setFlipped(!self.flipped),
        },
      ]
    },
  }))

export type RnaStructureViewModel = Instance<typeof stateModel>
export default stateModel
