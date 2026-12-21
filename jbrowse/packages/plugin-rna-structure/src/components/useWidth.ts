import { useEffect, useRef, useState } from 'react'

/** The width of an element, following its resizes. */
export function useWidth<T extends HTMLElement>(initial = 400) {
  const ref = useRef<T>(null)
  const [width, setWidth] = useState(initial)
  useEffect(() => {
    const el = ref.current
    if (!el) {
      return undefined
    }
    setWidth(el.clientWidth || initial)
    if (typeof ResizeObserver === 'undefined') {
      return undefined
    }
    const observer = new ResizeObserver((entries) => {
      const w = entries[0]?.contentRect.width
      if (w) {
        setWidth(w)
      }
    })
    observer.observe(el)
    return () => observer.disconnect()
  }, [initial])
  return [ref, width] as const
}
