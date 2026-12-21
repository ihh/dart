import { ElementId } from '@jbrowse/core/util/types/mst'
import { types } from '@jbrowse/mobx-state-tree'

import type { XrateResult } from '../xrate'
import type { MenuItem } from '@jbrowse/core/ui'

// An interactive xrate panel. The inputs are saved with the session; the
// results of the last run are not.
const stateModel = types
  .model('XrateView', {
    id: ElementId,
    type: types.literal('XrateView'),
    displayName: types.optional(types.string, 'xrate'),
    alignment: types.optional(types.string, ''),
    useGrammar: types.optional(types.boolean, false),
    grammar: types.optional(types.string, ''),
    preset: types.optional(types.string, 'rev'),
    options: types.optional(types.string, ''),
  })
  .volatile(() => ({
    width: 800,
    running: false,
    log: '',
    result: undefined as XrateResult | undefined,
    error: '',
  }))
  .actions((self) => ({
    // required of every view: the panel's width, in pixels
    setWidth(width: number) {
      self.width = width
    },
    setDisplayName(name: string) {
      self.displayName = name
    },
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
  .views(() => ({
    // required of every view: the items of the view's menu
    menuItems(): MenuItem[] {
      return []
    },
  }))

export default stateModel
