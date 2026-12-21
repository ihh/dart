// Hands out a fixed number of slots (in the browser, Web Workers running
// xrate) to jobs, the most urgent waiting job first. A job's urgency is a
// function, asked again each time a slot comes free, so it can follow
// something that changes while jobs wait, such as the part of the genome in
// view.

interface Waiting<T> {
  priority: () => number
  order: number
  start: (slot: T) => void
  reject: (error: Error) => void
}

export class SlotQueue<T> {
  private idle: T[] = []
  private created = 0
  private waiting: Waiting<T>[] = []
  private order = 0

  constructor(
    private create: () => T,
    readonly size: number,
  ) {
    if (!(size >= 1)) throw new Error('A queue needs at least one slot')
  }

  // Resolves with a slot when one is free and no waiting job is more urgent
  // (a lower priority runs sooner; equal priorities run in the order asked).
  acquire(priority: () => number = () => 0): Promise<T> {
    const slot = this.idle.pop()
    if (slot !== undefined) return Promise.resolve(slot)
    if (this.created < this.size) {
      this.created++
      return Promise.resolve(this.create())
    }
    return new Promise((start, reject) => this.waiting.push({ priority, order: this.order++, start, reject }))
  }

  release(slot: T) {
    if (!this.waiting.length) {
      this.idle.push(slot)
      return
    }
    let best = 0
    let bestPriority = Number.POSITIVE_INFINITY
    this.waiting.forEach((waiting, k) => {
      let priority: number
      try {
        priority = waiting.priority()
      } catch {
        priority = Number.POSITIVE_INFINITY
      }
      if (Number.isNaN(priority)) priority = Number.POSITIVE_INFINITY
      if (priority < bestPriority || (priority === bestPriority && waiting.order < this.waiting[best]!.order)) {
        best = k
        bestPriority = priority
      }
    })
    this.waiting.splice(best, 1)[0]!.start(slot)
  }

  // Rejects every waiting job.
  rejectWaiting(error: () => Error) {
    for (const waiting of this.waiting.splice(0)) waiting.reject(error())
  }

  get pending() {
    return this.waiting.length
  }
}
