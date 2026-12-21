import { ConfigurationSchema } from '@jbrowse/core/configuration'

/**
 * #config XrateValuesAdapter
 * Values along a reference sequence, held in the configuration (so a saved
 * session keeps them): one number, or null, per position from start. The
 * xrate analyses use it for per-position results such as posterior
 * probabilities and rates.
 */
const XrateValuesAdapter = ConfigurationSchema(
  'XrateValuesAdapter',
  {
    refName: { type: 'string', defaultValue: '', description: 'the reference sequence the values are on' },
    start: { type: 'integer', defaultValue: 0, description: '0-based position of the first value' },
    values: { type: 'frozen', defaultValue: [], description: 'one value (or null) per position, from start' },
  },
  { explicitlyTyped: true },
)

export default XrateValuesAdapter
