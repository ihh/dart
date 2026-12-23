import { readConfObject } from '@jbrowse/core/configuration'

import { reverseComplement } from './sequence'

import type { GenomeLocation } from './feature'
import type { AbstractSessionModel } from '@jbrowse/core/util'

/** Longest region whose sequence the panel fetches from the genome. */
export const MAX_GENOME_FETCH = 100000

/**
 * The genome's sequence for a location, on the location's strand (reverse
 * complemented on the minus strand), as DNA.
 */
export async function fetchGenomeSequence(
  session: AbstractSessionModel,
  assemblyName: string,
  location: GenomeLocation,
): Promise<string> {
  const { start, end, strand } = location
  if (end - start > MAX_GENOME_FETCH) {
    throw new Error(`The feature is too long (${end - start} bp) to fetch its sequence for a structure diagram`)
  }
  const assembly = await session.assemblyManager.waitForAssembly(assemblyName)
  if (!assembly) {
    throw new Error(`Assembly ${assemblyName} not found`)
  }
  const seq = await session.rpcManager.call('rnaStructureSequence', 'CoreGetSequence', {
    adapterConfig: readConfObject(assembly.configuration!, ['sequence', 'adapter']),
    region: {
      start,
      end,
      refName: assembly.getSeqAdapterRefName(assembly.getCanonicalRefName2(location.refName)),
      assemblyName,
    },
  })
  if (seq?.length !== end - start) {
    throw new Error(`No sequence for ${location.refName}:${start + 1}-${end}`)
  }
  return strand === -1 ? reverseComplement(seq) : seq
}
