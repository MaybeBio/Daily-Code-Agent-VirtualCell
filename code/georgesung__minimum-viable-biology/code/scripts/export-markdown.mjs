#!/usr/bin/env node
/**
 * Export Minimum Viable Biology (Overview + Bio 101 + Glossary + Chapters 0–11 + Labs 01–10) into:
 *   1. Single flat Markdown file:   <outDir>/minimum-viable-biology.md
 *   2. Part-organized ZIP archive:  <outDir>/minimum-viable-biology.zip
 *
 * Zero npm deps and zero local Python (uses Node built-ins + system `zip`).
 *
 * Usage:
 *   node scripts/export-markdown.mjs --out-dir dist
 */

import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { execFileSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { GLOSSARY_CATEGORIES, GLOSSARY_MAP, GLOSSARY_TERMS } from '../src/data/glossary.mjs';

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const DOCS_DIR = path.join(ROOT, 'src/content/docs');
const NB_DIR = path.join(ROOT, 'notebooks');

const SITE_URL = 'https://bioai.georgesung.com';
const REPO_URL = 'https://github.com/georgesung/minimum-viable-biology';
const COLAB_BASE =
  'https://colab.research.google.com/github/georgesung/minimum-viable-biology/blob/main/notebooks';
const BUNDLE = 'minimum-viable-biology';

const START_HERE_PART = {
  id: 'start-here',
  title: 'Start Here — Orientation & Glossary',
};

const PARTS = [
  { id: 'part-1-molecular-foundations', title: 'Part I — Molecular & Physical Foundations', maxCh: 3 },
  { id: 'part-2-wetlab-and-eval-traps', title: 'Part II — Wet-Lab I/O & Evaluation Pitfalls', maxCh: 5 },
  { id: 'part-3-bio-ai-stack', title: 'Part III — The Bio × AI Architecture Stack', maxCh: 10 },
  { id: 'epilogue-going-physical', title: 'Epilogue — Going Physical', maxCh: Infinity },
];

const NOISY_LINE_RE =
  /^(?:Installing |Collecting |Downloading |Successfully installed |Requirement already |Building wheel |Preparing metadata |Predicting:|WARNING:|Warning: You are sending unauthenticated|\s*\d+%\|)/i;

function partForChapter(chNum) {
  return PARTS.find((p) => chNum <= p.maxCh) || PARTS[PARTS.length - 1];
}

function parseFrontmatter(raw) {
  const m = raw.match(/^---\r?\n([\s\S]*?)\r?\n---\r?\n*/);
  if (!m) return { title: '', description: '', body: raw };
  const fm = m[1];
  return {
    title: (fm.match(/^title:\s*"?(.+?)"?\s*$/m) || [])[1] || '',
    description: (fm.match(/^description:\s*"?(.+?)"?\s*$/m) || [])[1] || '',
    body: raw.slice(m[0].length),
  };
}

function renderGlossaryMarkdown() {
  const sections = [];
  for (const cat of GLOSSARY_CATEGORIES) {
    const entries = GLOSSARY_TERMS.filter((t) => t.category === cat.id);
    if (!entries.length) continue;
    const rows = [
      `## ${cat.label}`,
      '',
      cat.description,
      '',
      '| Term | Plain-English Meaning | ML Mental Model |',
      '| :--- | :--- | :--- |',
      ...entries.map((e) => `| **${e.term}** | ${e.short.replace(/\|/g, '\\|')} | ${e.analogy.replace(/\|/g, '\\|')} |`),
    ];
    sections.push(rows.join('\n'));
  }
  return sections.join('\n\n');
}

function discoverItems() {
  const allMdx = fs.readdirSync(DOCS_DIR).filter((f) => f.endsWith('.mdx'));
  const chapterFiles = allMdx.filter((f) => /^\d{2}-/.test(f)).sort();
  const nbFiles = fs
    .readdirSync(NB_DIR)
    .filter((f) => /^lab\d+.*\.ipynb$/.test(f))
    .sort();

  const items = [
    {
      kind: 'mdx',
      slug: 'index',
      chNum: null,
      src: path.join(DOCS_DIR, 'index.mdx'),
      zipRel: `${BUNDLE}/README.md`,
      part: null,
    },
  ];

  // Orientation pages before Chapter 0
  for (const orientSlug of ['bio-101', 'glossary']) {
    const orientFile = `${orientSlug}.mdx`;
    if (allMdx.includes(orientFile)) {
      items.push({
        kind: 'mdx',
        slug: orientSlug,
        chNum: null,
        src: path.join(DOCS_DIR, orientFile),
        zipRel: `${BUNDLE}/${START_HERE_PART.id}/${orientSlug}.md`,
        part: START_HERE_PART,
      });
    }
  }

  for (const file of chapterFiles) {
    const slug = file.replace(/\.mdx$/, '');
    const chNum = Number.parseInt(slug.split('-')[0], 10);
    const part = partForChapter(chNum);
    items.push({
      kind: 'mdx',
      slug,
      chNum,
      src: path.join(DOCS_DIR, file),
      zipRel: `${BUNDLE}/${part.id}/${slug}.md`,
      part,
    });

    const prefix = `lab${String(chNum).padStart(2, '0')}_`;
    for (const nb of nbFiles.filter((n) => n.startsWith(prefix))) {
      items.push({
        kind: 'ipynb',
        notebook: nb,
        parentSlug: slug,
        chNum,
        src: path.join(NB_DIR, nb),
        zipRel: `${BUNDLE}/${part.id}/${nb.replace(/\.ipynb$/, '.md')}`,
        part,
      });
    }
  }
  return items;
}

function convertDirectives(text) {
  let inCode = false;
  let inDirective = false;
  const out = [];
  for (const line of text.split('\n')) {
    if (line.startsWith('```')) {
      inCode = !inCode;
      out.push(inDirective ? `> ${line}` : line);
      continue;
    }
    if (!inCode && !inDirective) {
      const open = line.match(/^:::(tip|caution|danger|note)(?:\[([^\]]*)\])?\s*$/);
      if (open) {
        const label = open[1][0].toUpperCase() + open[1].slice(1);
        out.push(open[2] ? `> **${label} — ${open[2].trim()}**` : `> **${label}**`, '>');
        inDirective = true;
        continue;
      }
    } else if (!inCode && inDirective && /^:::\s*$/.test(line)) {
      inDirective = false;
      continue;
    }
    out.push(inDirective ? (line.trim() ? `> ${line}` : '>') : line);
  }
  return out.join('\n');
}

function cleanMdxOutsideCode(text, item, mode, slugMap, nbMap) {
  const pageUrl = item.slug === 'index' ? `${SITE_URL}/` : `${SITE_URL}/${item.slug}/`;
  return text
    .replace(/^import\s+\w+\s+from\s+['"][^'"]+['"];?\s*$/gm, '')
    .replace(/<Term\s+id="([^"]+)">([\s\S]*?)<\/Term>/g, (_, _id, inner) => inner)
    .replace(/<Term\s+id="([^"]+)"\s*\/>/g, (_, id) => GLOSSARY_MAP.get(id)?.term || id)
    .replace(/<GlossaryDirectory\s*\/>/g, () => renderGlossaryMarkdown())
    .replace(/<ColabBadge([\s\S]*?)\/>/g, (_, attrs) => {
      const nb = (attrs.match(/notebook="([^"]*)"/) || [])[1] || '';
      const title = (attrs.match(/title="([^"]*)"/) || [])[1] || nb;
      const colabUrl = `${COLAB_BASE}/${nb}`;
      const lab = nbMap.get(nb);
      if (mode === 'zip' && lab) {
        const rel = path.posix.relative(path.posix.dirname(item.zipRel), lab.zipRel);
        return `> **Companion Colab Lab:** [${title}](${rel}) · [Open in Colab](${colabUrl})`;
      }
      return `> **Companion Colab Lab:** [${title}](${colabUrl})`;
    })
    .replace(/<([A-Z]\w*)(?:\s+[\s\S]*?)?\/>/g, (_, name) => `> *[Interactive visual \`${name}\` on ${pageUrl}]*`)
    .replace(/(\]\()(\/[^)\s]*)(\))/g, (_, open, target, close) => {
      const [rawPath, anchor] = target.split('#');
      const slug = rawPath.replace(/^\/+|\/+$/g, '') || 'index';
      const frag = anchor ? `#${anchor}` : '';
      const dest = slugMap.get(slug);
      if (!dest) return `${open}${SITE_URL}${target}${close}`;
      if (mode === 'zip') {
        return `${open}${path.posix.relative(path.posix.dirname(item.zipRel), dest.zipRel)}${frag}${close}`;
      }
      return `${open}${slug === 'index' ? `${SITE_URL}/${frag}` : `${SITE_URL}/${slug}/${frag}`}${close}`;
    });
}

function renderMdx(item, mode, slugMap, nbMap) {
  const { title, description, body } = parseFrontmatter(fs.readFileSync(item.src, 'utf8'));
  const withQuotes = convertDirectives(body);
  const transformed = withQuotes
    .split(/(^(?:> )?```[^\n]*\n[\s\S]*?\n(?:> )?```)/gm)
    .map((seg) => (/^(?:> )?```/.test(seg) ? seg : cleanMdxOutsideCode(seg, item, mode, slugMap, nbMap)))
    .join('')
    .replace(/\n{3,}/g, '\n\n')
    .trim();

  const heading = item.chNum !== null ? `Chapter ${item.chNum} — ${title}` : title;
  const header = [`# ${heading}`];
  if (description) header.push(`\n_${description}_`);
  if (item.slug !== 'index') header.push(`\nWeb: ${SITE_URL}/${item.slug}/`);
  return `${header.join('\n')}\n\n${transformed}`;
}

function cleanOutputText(raw) {
  const lines = raw
    .split('\n')
    .map((l) => (l.includes('\r') ? l.split('\r').filter(Boolean).pop() || '' : l))
    .filter((l) => !NOISY_LINE_RE.test(l) && !/\[[0-9:]+<|it\/s\]/.test(l));
  while (lines.length && !lines[0].trim()) lines.shift();
  while (lines.length && !lines[lines.length - 1].trim()) lines.pop();
  if (lines.length > 60) {
    return [...lines.slice(0, 50), `... (${lines.length - 50} lines truncated) ...`].join('\n');
  }
  return lines.join('\n');
}

function renderIpynb(item, mode, slugMap) {
  const nb = JSON.parse(fs.readFileSync(item.src, 'utf8'));
  const colabUrl = `${COLAB_BASE}/${item.notebook}`;
  const ghUrl = `${REPO_URL}/blob/main/notebooks/${item.notebook}`;
  const out = [];

  for (const cell of nb.cells || []) {
    const src = (Array.isArray(cell.source) ? cell.source.join('') : String(cell.source || '')).trim();
    if (!src) continue;

    if (cell.cell_type === 'markdown') {
      let md = src;
      const parent = slugMap.get(item.parentSlug);
      if (mode === 'zip' && parent) {
        const rel = path.posix.relative(path.posix.dirname(item.zipRel), parent.zipRel);
        md = md.replace(new RegExp(`https://bioai\\.georgesung\\.com/${item.parentSlug}/?`, 'g'), rel);
      }
      out.push(md);
    } else if (cell.cell_type === 'code') {
      out.push(`\`\`\`python\n${src}\n\`\`\``);
      const chunks = [];
      let figs = 0;
      let has3d = false;

      for (const o of cell.outputs || []) {
        if (o.output_type === 'stream' && o.name !== 'stderr') {
          chunks.push(Array.isArray(o.text) ? o.text.join('') : String(o.text || ''));
        } else if (o.data && !o.data['application/vnd.jupyter.widget-view+json']) {
          if (o.data['image/png']) figs += 1;
          else if (o.data['text/plain']) {
            const txt = (Array.isArray(o.data['text/plain']) ? o.data['text/plain'].join('') : String(o.data['text/plain'])).trim();
            if (txt && !txt.startsWith('<Figure size') && !txt.startsWith('<py3Dmol.view')) chunks.push(`${txt}\n`);
          }
          if (o.data['text/html'] && String(Array.isArray(o.data['text/html']) ? o.data['text/html'].join('') : o.data['text/html']).includes('3Dmol')) {
            has3d = true;
          }
        }
      }

      const cleaned = cleanOutputText(chunks.join(''));
      if (cleaned) out.push(`**Output:**\n\n\`\`\`text\n${cleaned}\n\`\`\``);
      if (figs > 0) out.push(`*[${figs} Matplotlib plot${figs > 1 ? 's' : ''} in [${item.notebook}](${ghUrl}) · [Open in Colab](${colabUrl})]*`);
      if (has3d) out.push(`*[Interactive 3D view in [${item.notebook}](${ghUrl}) · [Open in Colab](${colabUrl})]*`);
    }
  }
  return out.join('\n\n');
}

function main() {
  const args = process.argv.slice(2);
  const outIdx = args.indexOf('--out-dir');
  const outDir = outIdx >= 0 && args[outIdx + 1] ? path.resolve(ROOT, args[outIdx + 1]) : path.join(ROOT, 'dist');
  const mdPath = path.join(outDir, `${BUNDLE}.md`);
  const zipPath = path.join(outDir, `${BUNDLE}.zip`);

  const items = discoverItems();
  const slugMap = new Map(items.filter((i) => i.kind === 'mdx').map((i) => [i.slug, i]));
  const nbMap = new Map(items.filter((i) => i.kind === 'ipynb').map((i) => [i.notebook, i]));

  // 1. Flat combined Markdown
  const banner = [
    '<!--',
    '  Minimum Viable Biology — Bio × AI Speedrun for Machine Learning Engineers',
    `  Author: Jou-ching (George) Sung (https://georgesung.com)`,
    `  Site: ${SITE_URL} | Repo: ${REPO_URL}`,
    '  Includes: Overview, Bio 101 Primer, Bio <-> ML Glossary, Chapters 0–11, and executed Colab Labs 01–10',
    '-->',
  ].join('\n');
  const flatBody = items
    .map((it) => (it.kind === 'mdx' ? renderMdx(it, 'flat', slugMap, nbMap) : renderIpynb(it, 'flat', slugMap)))
    .join('\n\n---\n\n');
  fs.mkdirSync(outDir, { recursive: true });
  fs.writeFileSync(mdPath, `${banner}\n\n${flatBody}\n`, 'utf8');

  // 2. Hierarchical Part -> Chapter/Lab ZIP via system `zip`
  const stageDir = fs.mkdtempSync(path.join(os.tmpdir(), 'mvb-export-'));
  try {
    let count = 0;
    const partReadmes = new Map();
    for (const it of items) {
      const dest = path.join(stageDir, it.zipRel);
      fs.mkdirSync(path.dirname(dest), { recursive: true });
      const md = it.kind === 'mdx' ? renderMdx(it, 'zip', slugMap, nbMap) : renderIpynb(it, 'zip', slugMap);
      fs.writeFileSync(dest, `${md}\n`, 'utf8');
      count += 1;

      if (it.part) {
        if (!partReadmes.has(it.part.id)) partReadmes.set(it.part.id, []);
        const fname = path.posix.basename(it.zipRel);
        if (it.kind === 'mdx') {
          const { title } = parseFrontmatter(fs.readFileSync(it.src, 'utf8'));
          const prefix = it.chNum !== null ? `Chapter ${it.chNum}: ` : '';
          partReadmes.get(it.part.id).push(`- **[${prefix}${title}](${fname})**`);
        } else {
          partReadmes.get(it.part.id).push(`  - Lab: [${it.notebook}](${fname}) ([Open in Colab](${COLAB_BASE}/${it.notebook}))`);
        }
      }
    }

    for (const part of [START_HERE_PART, ...PARTS]) {
      const lines = partReadmes.get(part.id);
      if (!lines) continue;
      fs.writeFileSync(
        path.join(stageDir, BUNDLE, part.id, 'README.md'),
        `# ${part.title}\n\n[← Overview](../README.md)\n\n${lines.join('\n')}\n`,
        'utf8'
      );
      count += 1;
    }

    if (fs.existsSync(zipPath)) fs.unlinkSync(zipPath);
    execFileSync('zip', ['-rq', zipPath, BUNDLE], { cwd: stageDir });

    const mdKb = (fs.statSync(mdPath).size / 1024).toFixed(1);
    const zipKb = (fs.statSync(zipPath).size / 1024).toFixed(1);
    console.log(`[export-markdown] ${items.length} sections -> ${path.relative(ROOT, mdPath)} (${mdKb} KB)`);
    console.log(`[export-markdown] ${count} files -> ${path.relative(ROOT, zipPath)} (${zipKb} KB)`);
  } finally {
    fs.rmSync(stageDir, { recursive: true, force: true });
  }
}

main();
