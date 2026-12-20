

OpenCell looks like a single-page 3D web app, but underneath it ships as **seven independent static HTML pages** that search engines and social networks can read without executing any JavaScript. This page explains how those pages are generated, how every piece of search metadata flows from one small registry file, how the 1200×630 link-preview images are drawn programmatically, and how a test suite guarantees nothing ever drifts out of sync. After reading it, you will be able to change a page title, description, or preview card and regenerate the entire set in under a minute.

## Why a Multi-Page, Static-First Architecture

Beginner takeaway first: crawlers (Google) and link-unfurlers (Slack, X, iMessage) often do **not** run your JavaScript. If a page's `<title>` or preview image only appears after JS runs, those tools see nothing. OpenCell solves this by writing real, complete HTML to disk for every route — each with its own title, description, canonical URL, Open Graph tags, and JSON-LD structured data baked directly into the `<head>`. The heavy 3D behavior is then layered on top by module scripts, so the static markup is the *floor*, not a placeholder.

The build treats the repository as a Vite **multi-page app (MPA)**: `index.html`, `app/index.html`, `simulations/index.html`, and `benchmarks/index.html` are each registered as separate rollup inputs, so every page gets its own dependency graph, with the heavy `three.js` library split into its own shared chunk. Generated pages also include a `<noscript>` fallback that carries the page description and links to readable alternatives, so even a JS-disabled visitor gets meaningful content.

```mermaid
flowchart TB
    subgraph SSOT["Single Source of Truth"]
        SEO["scripts/seo.mjs<br/>SITE · PAGES · metaTags · breadcrumb"]
    end
    SEO -->|"PAGES + metaTags + breadcrumb"| BP["scripts/build-pages.mjs"]
    SEO -->|"card texts per page"| OG["scripts/build-og.mjs"]
    BP -->|"writes 5 pages"| HTML["app/ simulations/ benchmarks/<br/>models/ privacy/ index.html"]
    OG -->|"1200x630 JPEG x7"| IMG["public/brand/og/*.jpg"]
    HAND["Hand-written pages<br/>index.html + cellgemma/"] -.->|"kept in step by"| TEST["tests/unit/seo.test.js"]
    HTML --> TEST
    IMG --> TEST
    SITEMAP["public/sitemap.xml"] --> TEST
    ROBOTS["public/robots.txt"] --> TEST
    TEST -->|"npm test"| OUT["Crawler-safe static site"]
```

Sources: [vite.config.js](vite.config.js#L11), [scripts/build-pages.mjs](scripts/build-pages.mjs#L1-L3), [scripts/build-pages.mjs](scripts/build-pages.mjs#L51-L54)

## One Source of Truth: `scripts/seo.mjs`

Every word a search engine or social card sees lives in this one file. It exports four things: the production origin (`SITE`), a `PAGES` registry with one entry per route, a `metaTags(key)` function that renders the `<head>` tags for a page, and a `breadcrumb(key, name)` function that renders JSON-LD structured data. JSON-LD is a script block containing machine-readable facts about the page (its title, position in the site, language) that Google uses to decorate search results.

The `PAGES` registry is the interesting part: each entry couples a URL path with a `title`, a `description`, and a `card` object. The `card` exists purely for the generated preview images — a two-part headline (`head` + `accent`) and a one-line `sub` caption. This means *one edit* simultaneously updates the HTML metadata, the social preview image, and the sitemap expectations.

| Key | Path | Title focus | Card headline |
|---|---|---|---|
| `home` | `/` | "Try CellGemma in 3D, free and open source" | "Ask a cell a question. **Watch it answer.**" |
| `cellgemma` | `/cellgemma/` | What the model is, how to try it | "CellGemma, explained **and ready to try**" |
| `app` | `/app/` | Run CellGemma online | "Run CellGemma **in your browser**" |
| `simulations` | `/simulations/` | Lab-checked examples in 3D | "Two CellGemma examples **checked in the lab**" |
| `benchmarks` | `/benchmarks/` | Strengths and weak spots | "CellGemma benchmarks, **weak spots included**" |
| `models` | `/models/` | Inputs, outputs, your own model | "What CellGemma takes in **and gives back**" |
| `privacy` | `/privacy/` | What the hosted service keeps | "Privacy at OpenCell, **in plain words**" |

Sources: [scripts/seo.mjs](scripts/seo.mjs#L1-L4), [scripts/seo.mjs](scripts/seo.mjs#L6-L49)

The `metaTags()` function emits the complete tag block a modern page needs, all in one place: a `<title>`, a meta `description`, a `rel="canonical"` link (tells Google which URL is the "real" address of this content, preventing duplicate-content penalties), a `robots` directive, the full Open Graph set (`og:title`, `og:description`, `og:image` with explicit 1200×630 dimensions and alt text), and the Twitter/X equivalent. Notice the OG image path pattern: `${SITE}/brand/og/${key}.jpg` — one preview image per page key, which the OG generator fills in later. A small `attr()` helper escapes `&`, `"`, and `<` so titles can never break the HTML.

| Tag group | Purpose |
|---|---|
| `<title>` + `meta description` | What Google shows in search results |
| `rel="canonical"` | Canonical URL to avoid duplicate indexing |
| `meta robots` | `index, follow, max-image-preview:large` — crawl freely, show big previews |
| Open Graph (`og:*`) | How Slack, iMessage, LinkedIn unfurl the link |
| Twitter (`twitter:*`) | `summary_large_image` card for X |
| JSON-LD (`breadcrumb()`) | `WebPage` + `BreadcrumbList` schema for rich results |

Sources: [scripts/seo.mjs](scripts/seo.mjs#L51-L67), [scripts/seo.mjs](scripts/seo.mjs#L69-L76)

> [!TIP]
> The single-source-of-truth pattern here is *test-enforced*, not convention-enforced: `tests/unit/seo.test.js` re-imports `metaTags()` and asserts every page file contains those exact lines. If you hand-edit a generated page's title without touching `seo.mjs`, `npm test` fails immediately.

## Generating the Pages: `scripts/build-pages.mjs`

This script writes the five "app-style" pages — `app/`, `simulations/`, `benchmarks/`, `models/`, and `privacy/` — so they share one header, footer, and About dialog without any copy-paste drift. It imports `footerHtml` from `src/site.js` (the same footer component the runtime uses) and `PAGES`, `metaTags`, and `breadcrumb` from `seo.mjs`, then composes HTML with template literals and writes each result to `<dir>/index.html`.

Two layout templates do all the work. The `head(key, crumb)` helper assembles the `<head>` from three pieces: the `metaTags()` block, a shared favicon/manifest/theme-color block, and the `breadcrumb()` JSON-LD, plus the runtime `config.js` script. The `explorer()` helper builds the full app shell — brand header, navigation with `aria-current` marking the active page, the 3D `<canvas>` stage, side panel, footer, and About dialog — parameterized by page key, breadcrumb name, and optional side-panel content (used by the Models page to inject its model-list markup). The privacy page uses a separate plain-document layout instead, and reuses the landing footer.

| Page | Written by | Layout template |
|---|---|---|
| `app/` | `build-pages.mjs` | `explorer()` with status pill + session gate overlay |
| `simulations/` | `build-pages.mjs` | `explorer()`, no status pill |
| `benchmarks/` | `build-pages.mjs` | `explorer()`, no status pill |
| `models/` | `build-pages.mjs` | `explorer()` + `MODELS_SIDE` panel |
| `privacy/` | `build-pages.mjs` | standalone document layout |
| `index.html` (landing) | **by hand** | marketing layout, verified by tests |
| `cellgemma/index.html` | **by hand** | article layout, verified by tests |

Sources: [scripts/build-pages.mjs](scripts/build-pages.mjs#L1-L9), [scripts/build-pages.mjs](scripts/build-pages.mjs#L10-L28), [scripts/build-pages.mjs](scripts/build-pages.mjs#L51-L98), [scripts/build-pages.mjs](scripts/build-pages.mjs#L175-L180)

The two hand-written pages are deliberate exceptions. The landing page and the CellGemma guide have unique layouts (a marketing page and a long-form article) that don't fit either template, so a human authors them directly — but they still copy their metadata from `seo.mjs`. The hand-written `index.html` additionally carries richer structured data than the generator emits: `SoftwareApplication`, `FAQPage`, `Organization`, `WebSite`, and `VideoObject` schema blocks, plus a high-priority image preload for the hero cell render. The CellGemma guide mirrors this with a `TechArticle` + `FAQPage` graph. The test suite (covered below) is what keeps these three files — registry, page, expectations — aligned.

Sources: [scripts/build-pages.mjs](scripts/build-pages.mjs#L100-L158), [index.html](index.html#L8-L29), [cellgemma/index.html](cellgemma/index.html#L21-L29)

## Programmatically Drawn Link Previews: `scripts/build-og.mjs`

An **OG (Open Graph) image** is the picture that appears when someone pastes your URL into Slack, X, or a chat app. OpenCell doesn't keep these as static design files — it *renders* them. The script builds a small HTML document per page (1200×630 px, the canonical OG size), embeds the hero cell render, the brand mark, and the Inter font as base64 data URIs so the card is fully self-contained, then loads it in a headless Chromium via Playwright and screenshots it as JPEG quality 88 into `public/brand/og/<key>.jpg`.

The card design maps directly onto the `card` field you saw in `PAGES`: the brand row on top, the `head` text in dark ink with the `accent` text in brand blue beneath it, the `sub` caption below, and a fixed disclaimer line at the bottom. The script waits for `document.fonts.ready` before screenshotting, which guarantees the embedded webfont is applied rather than a fallback — a classic source of subtly wrong generated images. If the Playwright-managed browser isn't installed, it falls back to a system Chrome via the `channel: "chrome"` launch option.

![Example link-preview image](https://github.com/healthlabstech/opencell/blob/main/public/brand/og-image.png?raw=true)

Sources: [scripts/build-og.mjs](scripts/build-og.mjs#L1-L11), [scripts/build-og.mjs](scripts/build-og.mjs#L13-L32), [scripts/build-og.mjs](scripts/build-og.mjs#L34-L44)

> [!TIP]
> Using a headless browser as an image renderer is the trick worth stealing: instead of hand-positioning text on a canvas, you get real HTML/CSS layout, automatic `text-wrap: balance` typography, and webfont support — and the output regenerates in seconds whenever copy changes.

## Helping Crawlers: `robots.txt`, Sitemap & the 404 Page

Three small static files complete the search infrastructure. `public/robots.txt` allows every crawler on the whole site except `/gateway/` (the private hosted API), and points them at the sitemap. `public/sitemap.xml` lists all seven public routes with `lastmod` dates, mirroring the `PAGES` registry exactly. And `public/404.html` marks itself `noindex` so Google never indexes the error page itself, while offering humans friendly links back to real content; the nginx deployment wires it in with `error_page 404 /404.html;`.

| File | Content | Crawler effect |
|---|---|---|
| `public/robots.txt` | `Allow: /`, `Disallow: /gateway/`, sitemap link | Indexes all public pages; never touches the gateway |
| `public/sitemap.xml` | 7 `<url>` entries matching `PAGES` paths | Google discovers every page and its freshness |
| `public/404.html` | `meta robots: noindex` + recovery links | Broken URLs return a real page that stays out of the index |

Sources: [public/robots.txt](public/robots.txt#L1-L5), [public/sitemap.xml](public/sitemap.xml#L1-L10), [public/404.html](public/404.html#L6-L29)

## Enforcing the Rules: `tests/unit/seo.test.js`

This is the component that makes the whole design safe for beginners to modify. Rather than trusting developers to keep `seo.mjs`, the hand-written pages, the generated images, and the sitemap in agreement, the test suite reads the actual files from disk and asserts the invariants on every `npm test` run. It iterates over every key in `PAGES` and checks four families of properties:

| Invariant | How it's checked | Why it matters |
|---|---|---|
| Page carries the registry's tags | Every line of `metaTags(key)` must appear in the page's `<head>` | Hand-edits can't silently diverge from `seo.mjs` |
| Search-result fit | Title ≤ 60 chars; description 110–160 chars; both mention "OpenCell" | Google truncates beyond these limits |
| Preview asset exists | `public/brand/og/<key>.jpg` exists and is < 300 KB; path appears in `sitemap.xml` | A missing/heavy OG image or unlisted page breaks sharing and discovery |
| Uniqueness & validity | No two pages share a title/description; every JSON-LD block parses as JSON | Duplicate metadata confuses ranking; malformed JSON-LD is silently ignored |

Sources: [tests/unit/seo.test.js](tests/unit/seo.test.js#L8-L29), [tests/unit/seo.test.js](tests/unit/seo.test.js#L32-L44), [tests/unit/seo.test.js](tests/unit/seo.test.js#L46-L50)

The final test closes the loop on the crawler files: it asserts `robots.txt` contains the sitemap URL, that `404.html` contains `noindex`, and that the nginx config contains the `error_page` directive — so even server behavior that affects SEO is pinned by a test. This is also the stated mechanism (in `seo.mjs`'s own header comment) for keeping the hand-written home page and CellGemma guide "in step" with the registry.

Sources: [tests/unit/seo.test.js](tests/unit/seo.test.js#L46-L50), [scripts/seo.mjs](scripts/seo.mjs#L1-L3)

## The Full Workflow: Changing a Page

Everything above collapses into one short loop. Suppose you want to sharpen the Benchmarks page's search description:

```mermaid
flowchart LR
    A["1. Edit the PAGES entry<br/>in scripts/seo.mjs"] --> B["2. node scripts/build-pages.mjs<br/>regenerates 5 pages"]
    B --> C{"Home or CellGemma<br/>also changed?"}
    C -->|"Yes"| D["3. Hand-edit index.html<br/>or cellgemma/index.html<br/>to match"]
    C -->|"No"| E["4. node scripts/build-og.mjs<br/>re-renders 7 JPEG cards"]
    D --> E
    E --> F["5. Update lastmod dates<br/>in public/sitemap.xml"]
    F --> G["6. npm test<br/>seo.test.js validates everything"]
    G --> H["7. vite build<br/>bundles the MPA for deploy"]
```

Concretely: you edit the `description` (and `card.sub` if the image copy should change) in the `benchmarks` entry of `PAGES`; run `node scripts/build-pages.mjs`, which rewrites `benchmarks/index.html` with the new tags; run `node scripts/build-og.mjs`, which re-screenshots the card with the new `sub` text; optionally bump the `lastmod` date in `sitemap.xml`; then run `npm test` — if you forgot the hand-written pages, the length limits, or the image, the suite tells you exactly which invariant failed. Only `vite build` after that, and the deploy artifact (served by the nginx setup from [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment)) is fully consistent.

Sources: [scripts/build-pages.mjs](scripts/build-pages.mjs#L175-L180), [scripts/build-og.mjs](scripts/build-og.mjs#L2-L2), [scripts/seo.mjs](scripts/seo.mjs#L31-L36)

## Where This Fits and Where to Go Next

The static-page pipeline is the outermost layer of the frontend: it produces the HTML shells whose runtime behavior is covered in [Framework-Free UI Architecture](10-framework-free-ui-architecture) (the shared `site.js` footer you saw imported by the generator) and [On-Demand Rendering & Lazy Scenes](11-on-demand-rendering-and-lazy-scenes) (the 3D canvases inside each shell). If you want to understand how these files reach production behind nginx — including the `error_page 404` wiring that the SEO test asserts — continue to [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment), then [Configuration Reference](26-configuration-reference) for the deploy-time variables. Finally, the `seo.test.js` suite you met here is one node in a larger verification web; see [Browser & Unit Test Suite](28-browser-and-unit-test-suite) for how it runs alongside the DOM tests.