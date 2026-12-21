import React, { useEffect, useMemo, useState } from 'react'

/**
 * An SVG drawn by a web service, shown as an image: scripts and links in it
 * do nothing, and it cannot reach the page. At zoom 1 it is drawn at its own
 * size, shrunk to fit the available width; zooming scales that size.
 */
export default function RemoteSvg({ svg, zoom, alt }: { svg: string; zoom: number; alt: string }) {
  const url = useMemo(() => URL.createObjectURL(new Blob([svg], { type: 'image/svg+xml' })), [svg])
  useEffect(() => () => URL.revokeObjectURL(url), [url])
  const [natural, setNatural] = useState<number | undefined>(undefined)
  useEffect(() => setNatural(undefined), [url])
  const width = natural === undefined ? '100%' : Math.round(natural * zoom)
  return (
    <img
      src={url}
      alt={alt}
      data-testid="rna-structure-remote-diagram"
      onLoad={(e) => setNatural(e.currentTarget.naturalWidth || undefined)}
      style={{ width, maxWidth: zoom <= 1 ? '100%' : 'none', height: 'auto', display: 'block', background: '#ffffff' }}
    />
  )
}
