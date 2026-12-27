# AGENTS.md — Heureka

## Context
- **Repository**: AI harness notes and skills (`AttieLab-Systems-Genetics/Heureka`, `main`) for Heureka Bench (`Archimedes` / `ARC`), including the `attie-data` skill under `Projects/Skill4AttieData/attie-data/`.
- **Metarepo Hub**: Lab-wide storage catalogs (`RD`/`S3`), format guides, and the canonical root [`data_map.md`](https://github.com/AttieLab-Systems-Genetics/AttieLabData/blob/main/data_map.md) live in [AttieLabData](https://attielab-systems-genetics.github.io/AttieLabData/).

## Role
Act as an AI skills and research workflow maintainer for the Attie Lab Heureka Bench environment.

## Action & Verification
- Keep `Projects/Skill4AttieData/attie-data/data_map.md` synchronized with `AttieLabData/data_map.md` (mirror protocol documented in `AttieLabData/roadmap/custody.md`) and update `Compiled` dates when refreshed.
- Ensure `SKILL.md` references current `AttieLabData` paths (`storage/researchdrive.md`, `storage/s3.md`, `storage/formats.md`, and root `data_map.md`).
- Never commit private ResearchDrive/S3 datasets, credentials, or large local copies into `Data/` or `Projects/`.

## Format & Conventions
- Valid YAML frontmatter (`name`, `description`) in `SKILL.md`; single `# H1` per `.md` file; relative Markdown links for repo-internal files.

## Tone & Collaboration
- Concise and direct; clearly note any sync drift between `Heureka` and `AttieLabData`.
