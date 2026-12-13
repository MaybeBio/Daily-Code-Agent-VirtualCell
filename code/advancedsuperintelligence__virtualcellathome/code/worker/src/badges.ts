/**
 * VirtualCellAtHome — 3D Sculpted Metallic Medallion Badges
 * Uses the 1200x800 3x2 sprite sheet at /assets/medallions.png (400x400 per coin).
 * License: 0BSD (@advancedsuperintelligence)
 */

export interface BadgeStats {
  submits: number;
  published: number;
  points: number;
}

export interface VcahBadge {
  id: string;
  name: string;
  tier: string;
  requirement: string;
  description: string;
  spriteCol: 0 | 1 | 2;
  spriteRow: 0 | 1;
  accentColor: string;
  isEarned: (stats: BadgeStats) => boolean;
}

export const VCAH_BADGES: readonly VcahBadge[] = [
  {
    id: "first-simulation",
    name: "First Simulation",
    tier: "Burnished Copper",
    requirement: "1+ published run",
    description: "Published your first validated virtual-cell perturbation directly to the live Atlas.",
    spriteCol: 0,
    spriteRow: 0,
    accentColor: "#34d399",
    isEarned: (s) => s.published >= 1 || s.submits >= 1,
  },
  {
    id: "atlas-contributor",
    name: "Atlas Contributor",
    tier: "Sterling Silver",
    requirement: "3+ published runs",
    description: "Contributed 3+ live single-run perturbation predictions to the open transcriptome map.",
    spriteCol: 1,
    spriteRow: 0,
    accentColor: "#38bdf8",
    isEarned: (s) => s.published >= 3,
  },
  {
    id: "drug-repurposer",
    name: "Drug Repurposer",
    tier: "Polished 24k Gold",
    requirement: "10+ published runs",
    description: "Completed 10+ live virtual-cell predictions accelerating drug-repurposing discovery.",
    spriteCol: 2,
    spriteRow: 0,
    accentColor: "#fbbf24",
    isEarned: (s) => s.published >= 10,
  },
  {
    id: "combo-pioneer",
    name: "Combo Pioneer",
    tier: "Emerald-Titanium",
    requirement: "25+ published runs",
    description: "Delivered 25+ live perturbation runs spanning combinatorial drug and CRISPR space.",
    spriteCol: 0,
    spriteRow: 1,
    accentColor: "#10b981",
    isEarned: (s) => s.published >= 25,
  },
  {
    id: "atlas-architect",
    name: "Atlas Architect",
    tier: "Sapphire-Platinum",
    requirement: "100+ published runs",
    description: "Mapped 100+ live perturbations across all 12 cellular pathway axes of the Atlas.",
    spriteCol: 1,
    spriteRow: 1,
    accentColor: "#60a5fa",
    isEarned: (s) => s.published >= 100,
  },
  {
    id: "zero-waste-steward",
    name: "Zero-Waste Steward",
    tier: "Obsidian-Diamond",
    requirement: "500+ points",
    description: "Earned 500+ volunteer points prioritizing high-impact, zero-duplication GPU compute.",
    spriteCol: 2,
    spriteRow: 1,
    accentColor: "#e879f9",
    isEarned: (s) => s.points >= 500,
  },
] as const;

export const BADGE_CSS = `
/* === VirtualCellAtHome 3D Sculpted Metallic Medallions === */
.vcah-badge-grid {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(186px, 1fr));
  gap: 14px;
}
.vcah-badge-card {
  position: relative;
  display: flex;
  flex-direction: column;
  align-items: center;
  text-align: center;
  gap: 8px;
  padding: 18px 14px 16px;
  border-radius: 14px;
  background: linear-gradient(180deg, rgba(13, 19, 32, 0.94) 0%, rgba(7, 11, 22, 0.96) 100%);
  border: 1px solid color-mix(in srgb, var(--badge-accent, #34d399) 34%, rgba(148, 163, 184, 0.16));
  box-shadow:
    0 8px 24px rgba(0, 0, 0, 0.42),
    inset 0 1px 0 rgba(255, 255, 255, 0.06);
  transition: transform 0.24s cubic-bezier(0.22, 1, 0.36, 1),
              border-color 0.24s ease,
              box-shadow 0.24s ease;
  perspective: 640px;
}
.vcah-badge-card:hover {
  transform: translateY(-4px);
  border-color: color-mix(in srgb, var(--badge-accent, #34d399) 68%, rgba(255, 255, 255, 0.25));
  box-shadow:
    0 14px 32px rgba(0, 0, 0, 0.58),
    0 0 24px color-mix(in srgb, var(--badge-accent, #34d399) 24%, transparent),
    inset 0 1px 0 rgba(255, 255, 255, 0.12);
}
.vcah-badge-coin-frame {
  position: relative;
  width: 112px;
  height: 112px;
  border-radius: 50%;
  padding: 3px;
  background: linear-gradient(135deg, rgba(255, 255, 255, 0.28), color-mix(in srgb, var(--badge-accent, #34d399) 45%, rgba(15, 23, 42, 0.8)));
  box-shadow:
    0 10px 22px rgba(0, 0, 0, 0.65),
    0 0 18px color-mix(in srgb, var(--badge-accent, #34d399) 28%, transparent);
  transition: transform 0.28s cubic-bezier(0.22, 1, 0.36, 1), box-shadow 0.28s ease;
}
.vcah-badge-card:hover .vcah-badge-coin-frame {
  transform: rotateX(7deg) rotateY(-8deg) scale(1.06);
  box-shadow:
    0 16px 28px rgba(0, 0, 0, 0.72),
    0 0 28px color-mix(in srgb, var(--badge-accent, #34d399) 48%, transparent);
}
.vcah-badge-coin {
  width: 100%;
  height: 100%;
  border-radius: 50%;
  background-color: #0d1320;
  background-image: url('/assets/medallions.png');
  background-size: 300% 200%;
  background-repeat: no-repeat;
  box-shadow: inset 0 0 0 1px rgba(255, 255, 255, 0.14);
}
.vcah-badge-tier {
  font-size: 0.66rem;
  font-weight: 700;
  letter-spacing: 0.08em;
  text-transform: uppercase;
  color: var(--badge-accent, #34d399);
  margin-top: 2px;
}
.vcah-badge-name {
  font-family: var(--font-display, system-ui, sans-serif);
  font-weight: 700;
  font-size: 0.94rem;
  color: var(--text, #f1f5f9);
  line-height: 1.2;
}
.vcah-badge-req {
  font-size: 0.74rem;
  color: var(--muted, #94a3b8);
}
.vcah-badge-desc {
  font-size: 0.72rem;
  line-height: 1.38;
  color: var(--muted, #94a3b8);
  max-width: 24ch;
}
.vcah-badge-pill {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  margin-top: auto;
  padding: 3px 10px;
  border-radius: 999px;
  font-size: 0.68rem;
  font-weight: 700;
  letter-spacing: 0.03em;
  border: 1px solid color-mix(in srgb, var(--badge-accent, #34d399) 45%, transparent);
  background: color-mix(in srgb, var(--badge-accent, #34d399) 14%, rgba(6, 12, 26, 0.85));
  color: var(--badge-accent, #34d399);
}
/* Earned radiant state */
.vcah-badge-card.vcah-badge-earned {
  border-color: color-mix(in srgb, var(--badge-accent, #34d399) 55%, rgba(255, 255, 255, 0.14));
  box-shadow:
    0 10px 26px rgba(0, 0, 0, 0.48),
    0 0 20px color-mix(in srgb, var(--badge-accent, #34d399) 16%, transparent),
    inset 0 1px 0 rgba(255, 255, 255, 0.10);
}
/* Locked desaturated/dimmed coin preview */
.vcah-badge-card.vcah-badge-locked {
  border-color: var(--border, rgba(148, 163, 184, 0.16));
  background: rgba(8, 13, 24, 0.72);
  box-shadow: 0 4px 14px rgba(0, 0, 0, 0.3);
}
.vcah-badge-card.vcah-badge-locked .vcah-badge-coin-frame {
  background: linear-gradient(135deg, rgba(148, 163, 184, 0.22), rgba(30, 41, 59, 0.6));
  box-shadow: 0 6px 14px rgba(0, 0, 0, 0.5);
}
.vcah-badge-card.vcah-badge-locked .vcah-badge-coin {
  filter: grayscale(0.88) brightness(0.52) contrast(0.95);
  opacity: 0.68;
}
.vcah-badge-card.vcah-badge-locked:hover .vcah-badge-coin {
  filter: grayscale(0.65) brightness(0.66) contrast(1);
  opacity: 0.84;
}
.vcah-badge-card.vcah-badge-locked .vcah-badge-tier,
.vcah-badge-card.vcah-badge-locked .vcah-badge-name {
  opacity: 0.68;
}
.vcah-badge-card.vcah-badge-locked .vcah-badge-pill {
  border-color: rgba(148, 163, 184, 0.22);
  background: rgba(15, 23, 42, 0.65);
  color: var(--muted, #94a3b8);
}

/* === Compact Profile Medallion Badge (/a/:handle & leaderboard) === */
.vcah-profile-medallion {
  display: inline-flex;
  align-items: center;
  gap: 10px;
  padding: 5px 14px 5px 6px;
  border-radius: 999px;
  background: linear-gradient(135deg, rgba(13, 19, 32, 0.95), rgba(6, 11, 22, 0.92));
  border: 1px solid color-mix(in srgb, var(--badge-accent, #34d399) 48%, rgba(255, 255, 255, 0.12));
  box-shadow:
    0 4px 14px rgba(0, 0, 0, 0.42),
    0 0 14px color-mix(in srgb, var(--badge-accent, #34d399) 18%, transparent);
  vertical-align: middle;
}
.vcah-profile-coin {
  width: 34px;
  height: 34px;
  flex: 0 0 34px;
  border-radius: 50%;
  background-color: #0d1320;
  background-image: url('/assets/medallions.png');
  background-size: 300% 200%;
  background-repeat: no-repeat;
  box-shadow:
    0 0 0 1.5px color-mix(in srgb, var(--badge-accent, #34d399) 62%, rgba(255, 255, 255, 0.3)),
    0 2px 8px rgba(0, 0, 0, 0.55);
}
.vcah-profile-meta {
  display: flex;
  flex-direction: column;
  line-height: 1.15;
  text-align: left;
}
.vcah-profile-tier-label {
  font-family: var(--font-display, system-ui, sans-serif);
  font-weight: 700;
  font-size: 0.82rem;
  color: var(--text, #f8fafc);
}
.vcah-profile-tier-sub {
  font-size: 0.64rem;
  font-weight: 600;
  letter-spacing: 0.06em;
  text-transform: uppercase;
  color: var(--badge-accent, #34d399);
}
`;

function esc(value: string): string {
  return value
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

function spritePosition(col: 0 | 1 | 2, row: 0 | 1): string {
  const x = col * 50; // 0%, 50%, 100%
  const y = row * 100; // 0%, 100%
  return `${x}% ${y}%`;
}

export function renderBadgeGalleryHtml(stats?: BadgeStats): string {
  const cards = VCAH_BADGES.map((badge) => {
    const hasStats = Boolean(stats);
    const earned = stats ? badge.isEarned(stats) : true;
    const stateClass = hasStats
      ? earned
        ? " vcah-badge-earned"
        : " vcah-badge-locked"
      : "";
    const statusText = hasStats
      ? earned
        ? "&#10003; Earned"
        : "Locked"
      : esc(badge.requirement);
    const bgPos = spritePosition(badge.spriteCol, badge.spriteRow);

    return `<div class="vcah-badge-card${stateClass}" style="--badge-accent:${badge.accentColor};" data-badge-id="${esc(badge.id)}">
      <div class="vcah-badge-coin-frame" aria-hidden="true">
        <div class="vcah-badge-coin" style="background-position:${bgPos};"></div>
      </div>
      <div class="vcah-badge-tier">${esc(badge.tier)}</div>
      <div class="vcah-badge-name">${esc(badge.name)}</div>
      <div class="vcah-badge-req">${esc(badge.requirement)}</div>
      <div class="vcah-badge-desc">${esc(badge.description)}</div>
      <span class="vcah-badge-pill">${statusText}</span>
    </div>`;
  }).join("");

  return `<div class="vcah-badge-grid">${cards}</div>`;
}

interface ProfileTierSpec {
  displayLabel: string;
  metalSub: string;
  col: 0 | 1 | 2;
  row: 0 | 1;
  accent: string;
}

function resolveProfileTier(tier: string): ProfileTierSpec {
  const norm = tier.trim().toLowerCase();
  if (norm.includes("diamond") || norm.includes("obsidian") || norm.includes("steward")) {
    return {
      displayLabel: tier.trim() || "Diamond",
      metalSub: "Obsidian-Diamond",
      col: 2,
      row: 1,
      accent: "#e879f9",
    };
  }
  if (norm.includes("platinum") || norm.includes("sapphire") || norm.includes("architect")) {
    return {
      displayLabel: tier.trim() || "Sapphire-Platinum",
      metalSub: "Sapphire-Platinum",
      col: 1,
      row: 1,
      accent: "#60a5fa",
    };
  }
  if (norm.includes("emerald") || norm.includes("titanium") || norm.includes("combo")) {
    return {
      displayLabel: tier.trim() || "Emerald-Titanium",
      metalSub: "Emerald-Titanium",
      col: 0,
      row: 1,
      accent: "#10b981",
    };
  }
  if (norm.includes("gold") || norm.includes("repurposer")) {
    return {
      displayLabel: tier.trim() || "Gold",
      metalSub: "Polished 24k Gold",
      col: 2,
      row: 0,
      accent: "#fbbf24",
    };
  }
  if (norm.includes("silver") || norm.includes("contributor")) {
    return {
      displayLabel: tier.trim() || "Silver",
      metalSub: "Sterling Silver",
      col: 1,
      row: 0,
      accent: "#38bdf8",
    };
  }
  return {
    displayLabel: tier.trim() || "Bronze",
    metalSub: "Burnished Copper",
    col: 0,
    row: 0,
    accent: "#34d399",
  };
}

export function renderProfileMedallionBadge(tier: string): string {
  const spec = resolveProfileTier(tier);
  const bgPos = spritePosition(spec.col, spec.row);
  return `<span class="vcah-profile-medallion" style="--badge-accent:${spec.accent};" title="${esc(spec.displayLabel)} Medallion (${esc(spec.metalSub)})">
    <span class="vcah-profile-coin" style="background-position:${bgPos};" aria-hidden="true"></span>
    <span class="vcah-profile-meta">
      <span class="vcah-profile-tier-label">${esc(spec.displayLabel)} Medallion</span>
      <span class="vcah-profile-tier-sub">${esc(spec.metalSub)}</span>
    </span>
  </span>`;
}
