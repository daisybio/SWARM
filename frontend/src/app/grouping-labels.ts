/** Friendly names of the spot groupings (obs columns) offered in the "Group by" selectors of the
 * DGEA and Differential Motif Activity (Motif Activity tab, By Group) panels. Unknown columns fall back to the raw column name. */
export const GROUPING_LABELS: { [col: string]: string } = {
  tangram_ct: 'Cell type (Tangram mapping)',
  // The pipeline names the reference's coarse annotation 'annotation_coarse'; in the spot data the same label
  // (the Tangram cell type of each spot) is the obs column 'tangram_ct'. The differential motif tables of the
  // first runs carry the pipeline name.
  annotation_coarse: 'Cell type (Tangram mapping)',
  c2l_top_coarse: 'Cell type (cell2location, authors)',
  top_niche: 'Tissue microenvironment (authors)',
  pathologist_annotation: 'Pathologist annotation',
  leiden: 'Cluster (Leiden)',
  leiden_niche: 'Cluster (Leiden, niche)',
  louvain_niche: 'Cluster (Louvain, niche)',
};

export function groupingLabel(col: string): string {
  return GROUPING_LABELS[col] ?? col;
}
