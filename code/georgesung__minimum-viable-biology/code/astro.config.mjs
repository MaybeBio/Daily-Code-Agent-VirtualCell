import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';
import remarkMath from 'remark-math';
import rehypeKatex from 'rehype-katex';

const courseJsonLd = {
  '@context': 'https://schema.org',
  '@type': 'Course',
  name: 'Minimum Viable Biology: Bio x AI Speedrun for Machine Learning Engineers',
  description:
    'A code-first technical guide teaching molecular biology, biophysics, wet-lab assays, structural evaluation traps, co-folding, generative protein design, and RLVR post-training to AI/ML engineers.',
  url: 'https://bioai.georgesung.com',
  isAccessibleForFree: true,
  author: {
    '@type': 'Person',
    name: 'Jou-ching (George) Sung',
    url: 'https://georgesung.com',
  },
  educationalLevel: 'Advanced',
  inLanguage: 'en',
};

function rehypeExternalLinks() {
  return (tree) => {
    const walk = (node) => {
      if (!node || typeof node !== 'object') return;
      if (node.type === 'element' && node.tagName === 'a') {
        const href = node.properties?.href;
        if (
          typeof href === 'string' &&
          /^https?:\/\//i.test(href) &&
          !href.startsWith('https://bioai.georgesung.com')
        ) {
          node.properties.target = '_blank';
          node.properties.rel = 'noopener noreferrer';
        }
      }
      if (Array.isArray(node.children)) {
        for (const child of node.children) walk(child);
      }
    };
    walk(tree);
  };
}

export default defineConfig({
  site: 'https://bioai.georgesung.com',
  markdown: {
    remarkPlugins: [remarkMath],
    rehypePlugins: [rehypeKatex, rehypeExternalLinks],
  },
  integrations: [
    starlight({
      title: 'Minimum Viable Biology',
      tagline: 'Bio × AI Speedrun for Machine Learning Engineers',
      logo: {
        src: './src/assets/logo.svg',
      },
      description:
        'Biology and Bio × AI for ML engineers: molecular physics, central dogma, MSAs, wet-lab assays, leakage traps, ESM-2, AlphaFold 3, Boltz-2, RFdiffusion, single-cell baselines, and GRPO/RLVR.',
      favicon: '/favicon.svg',
      social: [
        {
          icon: 'github',
          label: 'GitHub',
          href: 'https://github.com/georgesung/minimum-viable-biology',
        },
        {
          icon: 'external',
          label: 'georgesung.com',
          href: 'https://georgesung.com',
        },
      ],
      components: {
        Footer: './src/components/Footer.astro',
        Header: './src/components/Header.astro',
        SocialIcons: './src/components/SocialIcons.astro',
      },
      customCss: ['katex/dist/katex.min.css', './src/styles/custom.css'],
      head: [
        {
          tag: 'script',
          attrs: {
            async: true,
            src: 'https://www.googletagmanager.com/gtag/js?id=G-JBMPXGG0W6',
          },
        },
        {
          tag: 'script',
          content:
            "window.dataLayer = window.dataLayer || []; function gtag(){dataLayer.push(arguments);} gtag('js', new Date()); gtag('config', 'G-JBMPXGG0W6');",
        },
        {
          tag: 'meta',
          attrs: {
            property: 'og:site_name',
            content: 'Minimum Viable Biology — Bio × AI for ML Engineers',
          },
        },
        {
          tag: 'meta',
          attrs: {
            name: 'author',
            content: 'Jou-ching (George) Sung',
          },
        },
        {
          tag: 'script',
          content:
            "try{if(localStorage.getItem('mvb-sidebar-collapsed')==='1')document.documentElement.dataset.sidebarCollapsed='true';}catch(e){}",
        },
        {
          tag: 'script',
          attrs: {
            type: 'application/ld+json',
          },
          content: JSON.stringify(courseJsonLd),
        },
      ],
      sidebar: [
        {
          label: 'Start Here',
          items: [
            { label: 'Overview & Roadmap', slug: 'index' },
            { label: 'Bio 101 in 5 Minutes', slug: 'bio-101' },
            { label: 'Bio ↔ ML Glossary', slug: 'glossary' },
          ],
        },
        {
          label: 'Part I — Molecular Foundations',
          items: [
            { label: 'Ch 0. Physical Scales & Modalities', slug: '00-scales-and-modalities' },
            { label: 'Ch 1. Molecular Physics in Water', slug: '01-wetware-physics' },
            { label: 'Ch 2. DNA, RNA & Gene Regulation', slug: '02-central-dogma' },
            { label: 'Ch 3. Evolution, MSAs & Antibodies', slug: '03-evolution-and-msas' },
          ],
        },
        {
          label: 'Part II — Wet-Lab & Eval Traps',
          items: [
            { label: 'Ch 4. Wet-Lab Assays & Data Formats', slug: '04-wetlab-io-and-formats' },
            { label: 'Ch 5. 3D Structure & ML Eval Traps', slug: '05-3d-structures-and-eval-traps' },
          ],
        },
        {
          label: 'Part III — Bio × AI Stack',
          items: [
            { label: 'Ch 6. Protein & Genomic LMs', slug: '06-bio-language-models' },
            { label: 'Ch 7. Structure & All-Atom Co-Folding', slug: '07-cofolding-and-affinity' },
            { label: 'Ch 8. Generative Biodesign & Screening', slug: '08-generative-biodesign' },
            { label: 'Ch 9. Single-Cell Models & Baselines', slug: '09-virtual-cells' },
            { label: 'Ch 10. RLVR, Reward Hacking & Agents', slug: '10-rlvr-and-bio-agents' },
          ],
        },
        {
          label: 'Epilogue — Going Physical',
          items: [
            { label: 'Ch 11. Cloud Wet-Labs & Starter Builds', slug: '11-where-to-build-next' },
          ],
        },
      ],
    }),
  ],
});
