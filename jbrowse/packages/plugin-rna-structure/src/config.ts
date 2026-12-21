import { ConfigurationSchema, readConfObject } from '@jbrowse/core/configuration'

import { DEFAULT_STRUCTURE_ATTRIBUTES } from './feature'
import { R2DT_URL } from './r2dt'
import { RNACENTRAL_URL } from './rnacentral'

export const PLUGIN_NAME = 'RnaStructurePlugin'

/** The plugin's settings, under "configuration": { "RnaStructurePlugin": { ... } } */
export const configSchema = ConfigurationSchema('RnaStructurePlugin', {
  structureAttributes: {
    type: 'stringArray',
    defaultValue: DEFAULT_STRUCTURE_ATTRIBUTES,
    description: 'feature attributes that hold a secondary structure, in order of preference (case is ignored)',
  },
  r2dtUrl: {
    type: 'string',
    defaultValue: R2DT_URL,
    description: "the R2DT service (EMBL-EBI's Job Dispatcher REST interface)",
  },
  rnacentralUrl: {
    type: 'string',
    defaultValue: RNACENTRAL_URL,
    description: "RNAcentral's API",
  },
})

function setting(session: unknown, slot: string): unknown {
  try {
    const configuration = (session as { configuration?: Parameters<typeof readConfObject>[0] } | undefined)
      ?.configuration
    return configuration ? readConfObject(configuration, [PLUGIN_NAME, slot]) : undefined
  } catch {
    // no such slot: the plugin's schema is not part of this configuration
    return undefined
  }
}

export function structureAttributeNames(session: unknown): string[] {
  const value = setting(session, 'structureAttributes')
  const names = Array.isArray(value) ? value.filter((v): v is string => typeof v === 'string' && v !== '') : []
  return names.length ? names : DEFAULT_STRUCTURE_ATTRIBUTES
}

export function serviceUrls(session: unknown) {
  const r2dt = setting(session, 'r2dtUrl')
  const rnacentral = setting(session, 'rnacentralUrl')
  return {
    r2dt: typeof r2dt === 'string' && r2dt ? r2dt : R2DT_URL,
    rnacentral: typeof rnacentral === 'string' && rnacentral ? rnacentral : RNACENTRAL_URL,
  }
}
