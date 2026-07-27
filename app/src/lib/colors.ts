import { Color } from 'three';

// Per-slot base hues used when multiple genes are visible at once.
export const SLOT_COLORS = ['#ff00ff', '#00e5ff', '#ffd900'] as const;

// Difference window: one hue per region of the comparison.
export const DIFF_A_COLOR      = '#ff7a1a';  // orange — first gene only
export const DIFF_B_COLOR      = '#1ad1ff';  // cyan   — second gene only
export const DIFF_SHARED_COLOR = '#b388ff';  // violet — shared by both genes

/** Distinct, evenly-spaced hue for the i-th gene in "show all" mode. */
export function geneColor(i: number): string {
  const hue = (i * 137.508) % 360; // golden-angle spread → well-separated hues
  return colorToCss(new Color().setHSL(hue / 360, 0.85, 0.6));
}

// Per-level HSL lightness: light (outer, less probable) → dark (inner, more probable).
const LEVEL_LIGHTNESS: Record<string, number> = {
  '0.20': 0.78,
  '0.50': 0.58,
  '0.70': 0.40,
  '0.90': 0.22,
};

export function levelColor(slotHex: string, level: number): Color {
  const base = new Color(slotHex);
  const hsl = { h: 0, s: 0, l: 0 };
  base.getHSL(hsl);
  const L = LEVEL_LIGHTNESS[level.toFixed(2)] ?? hsl.l;
  // Keep saturation high so even the dark variant reads as the slot hue.
  return new Color().setHSL(hsl.h, Math.max(hsl.s, 0.9), L);
}

export function colorToCss(c: Color): string {
  return `rgb(${Math.round(c.r * 255)}, ${Math.round(c.g * 255)}, ${Math.round(c.b * 255)})`;
}
