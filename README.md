# Deepesh Toshniwal Website

Personal website and blog built with [Astro](https://astro.build), based on Astro Cactus and customized for research, teaching, travel, photos, and long-form writing.

## Overview

- Framework: Astro v7
- Styling: Tailwind CSS v4 + custom CSS
- Content: Markdown/MDX collections for posts, notes, and tags
- Search: Pagefind (generated after build)
- SEO: RSS, sitemap, robots.txt, Open Graph image generation via Satori

## Project Structure

```text
src/
  content/
    post/        # Blog posts
    note/        # Notes
    tag/         # Optional per-tag page metadata
  pages/
    about.md
    research.md
    teaching.md
    travel.md
    photos.md
    posts/
    notes/
    tags/
  components/
  layouts/
  styles/
  site.config.ts # Site metadata, menus, locale/date config
```

## Local Development

Use Node.js 22.24.0 or newer and npm. The deployment uses the version in `.nvmrc`.
Keep `package-lock.json` as the single dependency lockfile.

### 1. Install dependencies

```bash
npm ci
```

### 2. Start the dev server

```bash
npm run dev
```

### 3. Build for production

```bash
npm run build
```

The build also generates the Pagefind search index.

### 4. Preview production build

```bash
npm run preview
```

## Available Scripts

| Command | Description |
| --- | --- |
| `npm run dev` | Run Astro in development mode |
| `npm run start` | Alias for `npm run dev` |
| `npm run build` | Build static site to `dist/` |
| `npm run postbuild` | Build Pagefind search index from `dist/` |
| `npm run preview` | Preview built site locally |
| `npm run check` | Type/content checks + Biome check |
| `npm run lint` | Run Biome with `--write` |
| `npm run format` | Format with Prettier |

## Content Authoring

This site uses Astro Content Collections defined in `src/content.config.ts`.

### Blog posts

Create Markdown/MDX files in `src/content/post/`.

Post frontmatter:

```yaml
title: "Post title"
description: "Short summary"
publishDate: 2026-01-01
updatedDate: 2026-01-15 # optional
tags: [research, fem, iga] # optional
draft: false # optional, defaults to false
pinned: false # optional, defaults to false
ogImage: "/images/custom-og.png" # optional
coverImage: # optional
  src: "./cover.png"
  alt: "Cover description"
```

### Notes

Create Markdown/MDX files in `src/content/note/`.

Note frontmatter:

```yaml
title: "Note title"
description: "Optional summary"
publishDate: 2026-01-01T00:00:00Z
```

### Tags

Optional tag metadata lives in `src/content/tag/`.
The filename is the tag slug (for example `src/content/tag/iga.md` corresponds to `/tags/iga`).

## Core Configuration

- `src/site.config.ts`
  - Site URL, title, author, description
  - Header/footer menu links
  - Date locale and formatting options
  - Expressive Code theme configuration
- `astro.config.ts`
  - Integrations and build settings
- `src/styles/global.css`
  - Global visual styles and theme variables

## Search

Search is powered by Pagefind and built from static output.

Run `npm run build` to generate the site and its search index.

When running Astro directly, run `npm run postbuild` to generate the search index.

## Deployment

This is a static Astro site (`output: "static"`) and deploys to any static host.

Typical flow:

1. `npm run build`
2. Deploy `dist/`

## Dependency maintenance

Run `npm run audit` to check current advisories and `npm test` to verify SVG optimization.
Scoped overrides patch Satori’s ZIP parser, Tailwind Typography’s selector parser,
and SVGO’s selector dependencies. The SVG tests cover the latter’s cross-major
compatibility and parser security fixes. Review these overrides when updating their parents.

The Observable graphic runs in a sandboxed iframe. Tweet quotations retain their
links without loading the Twitter widget script. Development and preview servers
bind to localhost.

## Credits

- Original template inspiration: [Astro Cactus](https://github.com/chrismwilliams/astro-theme-cactus)

## License

MIT
