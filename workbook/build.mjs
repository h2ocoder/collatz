// Build the e-ink workbook: units/*.html (HTML fragments with $math$) -> pdf/*.pdf (A5).
// Usage: node workbook/build.mjs [unit-file-prefix ...]
// Needs the katex package (found in a site/node_modules of this repo or a worktree) and Chrome.
import { readFileSync, writeFileSync, readdirSync, existsSync, mkdirSync } from 'node:fs'
import { dirname, join, resolve } from 'node:path'
import { fileURLToPath, pathToFileURL } from 'node:url'
import { execFileSync } from 'node:child_process'

const HERE = dirname(fileURLToPath(import.meta.url))
const KATEX_DIRS = [
  resolve(HERE, '../site/node_modules/katex'),
  resolve(HERE, '../../collatz.worktrees/feature/thirty-six/site/node_modules/katex'),
]
const katexDir = KATEX_DIRS.find(d => existsSync(join(d, 'dist/katex.mjs')))
if (!katexDir) throw new Error('katex not found; run npm ci in site/')
const katex = (await import(pathToFileURL(join(katexDir, 'dist/katex.mjs')).href)).default
const CHROME = ['C:/Program Files/Google/Chrome/Application/chrome.exe',
  'C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe'].find(existsSync)

function renderMath(html) {
  const tex = (src, display) => katex.renderToString(
    src.replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&amp;/g, '&'),
    { displayMode: display, throwOnError: true, output: 'html' })
  return html
    .replace(/\$\$([\s\S]+?)\$\$/g, (_, s) => tex(s, true))
    .replace(/\$([^$\n]+?)\$/g, (_, s) => tex(s, false))
}

const css = readFileSync(join(HERE, 'style.css'), 'utf8')
const outDir = join(HERE, 'pdf'); mkdirSync(outDir, { recursive: true })
const tmpDir = join(HERE, '.build'); mkdirSync(tmpDir, { recursive: true })
const want = process.argv.slice(2)
const units = readdirSync(join(HERE, 'units')).filter(f => f.endsWith('.html'))
  .filter(f => !want.length || want.some(w => f.startsWith(w))).sort()

for (const f of units) {
  const body = renderMath(readFileSync(join(HERE, 'units', f), 'utf8'))
  const title = (body.match(/<h1[^>]*>([\s\S]*?)<\/h1>/) || [, f])[1].replace(/<[^>]+>/g, '')
  const page = `<!doctype html><html lang="en"><head><meta charset="utf-8"><title>${title}</title>
<link rel="stylesheet" href="${pathToFileURL(join(katexDir, 'dist/katex.min.css')).href}">
<style>${css}</style></head><body>${body}</body></html>`
  const htmlPath = join(tmpDir, f)
  writeFileSync(htmlPath, page)
  const pdfPath = join(outDir, f.replace(/\.html$/, '.pdf'))
  execFileSync(CHROME, ['--headless=new', '--disable-gpu', '--no-pdf-header-footer',
    `--print-to-pdf=${pdfPath}`, pathToFileURL(htmlPath).href], { stdio: 'ignore' })
  console.log('built', pdfPath)
}
