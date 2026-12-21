import { getConf } from '@jbrowse/core/configuration'

import { plainFeature, reverseComplement, sequenceFromFeatures } from './sequence'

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
  const adapterConfig = getConf(assembly, ['sequence', 'adapter'])
  const refName = assembly.getSeqAdapterRefName(assembly.getCanonicalRefName2(location.refName))
  const sessionId = 'rnaStructureSequence'
  const region = { start, end, refName, assemblyName }
  let seq: unknown
  try {
    // (fresh copies of the region: the RPC layer may change what it is given)
    seq = await session.rpcManager.call(sessionId, 'CoreGetSequence', { adapterConfig, sessionId, region: { ...region } })
  } catch (e) {
    // some sequence adapters (FromConfigSequenceAdapter in JBrowse 4.3) have
    // no getSequence: read the sequence from their features instead
    const features: unknown = await session.rpcManager.call(sessionId, 'CoreGetFeatures', {
      adapterConfig,
      sessionId,
      regions: [{ ...region }],
    })
    seq = sequenceFromFeatures(Array.isArray(features) ? features.map(plainFeature) : [], start, end)
    if (seq === undefined) {
      throw e
    }
  }
  if (typeof seq !== 'string' || seq.length !== end - start) {
    throw new Error(`No sequence for ${location.refName}:${start + 1}-${end}`)
  }
  return strand === -1 ? reverseComplement(seq) : seq
}
