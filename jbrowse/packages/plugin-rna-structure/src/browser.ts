// Small browser helpers: saving files, the clipboard, remembered settings.

export function downloadText(filename: string, text: string, type = 'image/svg+xml') {
  const url = URL.createObjectURL(new Blob([text], { type }))
  const a = document.createElement('a')
  a.href = url
  a.download = filename
  document.body.append(a)
  a.click()
  a.remove()
  setTimeout(() => URL.revokeObjectURL(url), 1000)
}

/** The SVG element's markup, as a standalone file. */
export function svgFile(svg: SVGSVGElement) {
  const markup = new XMLSerializer().serializeToString(svg)
  return `<?xml version="1.0" encoding="UTF-8"?>\n${markup}\n`
}

export function fileName(name: string | undefined, extension: string) {
  const base = (name ?? '').replace(/[^\w.-]+/g, '_').replace(/^_+|_+$/g, '') || 'rna-structure'
  return `${base}.${extension}`
}

export async function copyText(text: string) {
  if (navigator.clipboard?.writeText) {
    await navigator.clipboard.writeText(text)
    return
  }
  const area = document.createElement('textarea')
  area.value = text
  document.body.append(area)
  area.select()
  const ok = document.execCommand('copy')
  area.remove()
  if (!ok) {
    throw new Error('the browser did not allow copying')
  }
}

const EMAIL_KEY = 'jbrowse-plugin-rna-structure:r2dt-email'

/** The email address the user gave for R2DT, kept in this browser only. */
export function storedEmail(): string {
  try {
    return localStorage.getItem(EMAIL_KEY) ?? ''
  } catch {
    return ''
  }
}

export function storeEmail(email: string) {
  try {
    if (email) {
      localStorage.setItem(EMAIL_KEY, email)
    } else {
      localStorage.removeItem(EMAIL_KEY)
    }
  } catch {
    // storage may be disabled; the address is then asked for each time
  }
}
