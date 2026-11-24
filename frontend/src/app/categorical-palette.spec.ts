import { canonicalLabelKey, globalCategoryColors, homeCategoryColor } from './categorical-palette';

const SET2 = ['#66c2a5', '#fc8d62', '#8da0cb', '#e78ac3', '#a6d854', '#ffd92f', '#e5c494', '#b3b3b3'];

describe('categorical-palette label colors', () => {
  it('unifies spelling variants of the same label', () => {
    expect(canonicalLabelKey('Gliosis like')).toBe(canonicalLabelKey('Gliosis-like'));
    expect(canonicalLabelKey('gliosis_like')).toBe(canonicalLabelKey('Gliosis-like'));
    expect(canonicalLabelKey('Neurons__Exc_')).toBe(canonicalLabelKey('Neurons (Exc)'));
    expect(canonicalLabelKey('L2/3 IT')).toBe(canonicalLabelKey('L2_3 IT'));
    expect(canonicalLabelKey('Hypoxic1')).toBe(canonicalLabelKey('Hypoxic 1'));
    expect(canonicalLabelKey('Gliosis‐like')).toBe(canonicalLabelKey('Gliosis-like'));
  });

  it('keeps genuinely different labels apart', () => {
    expect(canonicalLabelKey('OPC-like')).not.toBe(canonicalLabelKey('OPC-NPC-like'));
    expect(canonicalLabelKey('OPC')).not.toBe(canonicalLabelKey('OPCs'));
    expect(canonicalLabelKey('Gliosis')).not.toBe(canonicalLabelKey('Gliosis-like'));
    expect(canonicalLabelKey('Hypoxic 1 (niche)')).not.toBe(canonicalLabelKey('Hypoxic 1 (cell state)'));
    expect(canonicalLabelKey('CD4+ T cells')).not.toBe(canonicalLabelKey('CD4- T cells'));
    expect(canonicalLabelKey('L2_3 IT')).not.toBe(canonicalLabelKey('L23 IT'));
  });

  it('gives variants the same color across columns and is input-order independent', () => {
    const state = ['Gliosis like', 'OPC-like 3', 'VLMC'];
    const coarse = ['Myeloid', 'Gliosis-like', 'OPC-like'];
    expect(globalCategoryColors(state, SET2)[0]).toBe(globalCategoryColors(coarse, SET2)[1]);
    const colors = globalCategoryColors(coarse, SET2);
    const reversed = globalCategoryColors([...coarse].reverse(), SET2).reverse();
    expect(reversed).toEqual(colors);
    expect(colors[1]).toBe(homeCategoryColor('Gliosis like', SET2));
  });

  it('never repeats a color for different labels in one set', () => {
    const labels = Array.from({ length: 150 }, (_, i) => `Cluster type ${i}`);
    const colors = globalCategoryColors(labels, SET2);
    expect(new Set(colors).size).toBe(labels.length);
  });
});
