import { BaseViewModel } from '@jbrowse/core/pluggableElementTypes/models'
import { types } from '@jbrowse/mobx-state-tree'

import type { XrateResult } from '../xrate'

// An interactive xrate panel. The inputs are saved with the session; the
// results of the last run are not.
const stateModel = types
  .compose('XrateView', BaseViewModel, types.model({
    type: types.literal('XrateView'),
    alignment: types.optional(types.string, ''),
    useGrammar: types.optional(types.boolean, false),
    grammar: types.optional(types.string, ''),
    preset: types.optional(types.string, 'rev'),
    options: types.optional(types.string, ''),
  }))
  .volatile(() => ({
    running: false,
    log: '',
    result: undefined as XrateResult | undefined,
    error: '',
  }))
  .actions((self) => ({
    setAlignment(text: string) {
      self.alignment = text
    },
    setUseGrammar(flag: boolean) {
      self.useGrammar = flag
    },
    setGrammar(text: string) {
      self.grammar = text
    },
    setPreset(preset: string) {
      self.preset = preset
    },
    setOptions(options: string) {
      self.options = options
    },
    startRun() {
      self.running = true
      self.log = ''
      self.result = undefined
      self.error = ''
    },
    appendLog(line: string) {
      self.log += `${line}\n`
    },
    finishRun(result: XrateResult) {
      self.running = false
      self.result = result
    },
    failRun(message: string) {
      self.running = false
      self.error = message
    },
  }))

export default stateModel
