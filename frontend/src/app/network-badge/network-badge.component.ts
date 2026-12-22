import { Component, Input } from '@angular/core';
import { CommonModule } from '@angular/common';
import { MatTooltipModule } from '@angular/material/tooltip';
import { InfoService } from '../info.service';

/** One entry of meta['regulatory_networks'] (pipeline merge_outputs.py, or
 * backend/scripts/backfill_regulatory_networks.py for older datasets). */
export interface RegulatoryNetworkInfo {
  name: string;
  /** inferred (learned from data), sample (from this dataset), cohort (from an external patient cohort) or prior (curated). */
  origin: string;
  /** Whether the network's edges carry a sign (activating/repressing). */
  signed: boolean;
}

export type RegulatoryNetworkFamily = 'tf_enrichment' | 'tf_ulm' | 'cerna';

const ORIGIN_LABEL: Record<string, string> = {
  /** learned from data; the pipeline cannot tell from this sample vs. a cohort */
  inferred: 'inferred',
  sample: 'inferred from this sample',
  cohort: 'inferred from a cohort',
  prior: 'prior',
};

/** "Network: GENIE3, inferred from this sample, unsigned" — which network a score family was
 * computed on, read from meta['regulatory_networks'][family]. */
export function networkBadgeLabel(info: RegulatoryNetworkInfo | null | undefined): string {
  if (!info?.name) {
    return 'Network not recorded';
  }
  const origin = ORIGIN_LABEL[info.origin] ?? (info.origin && info.origin !== 'unknown' ? info.origin : null);
  return [info.name, origin, info.signed ? 'signed' : 'unsigned'].filter(Boolean).join(', ');
}

export function regulatoryNetworkInfo(
  meta: Record<string, any> | null | undefined,
  family: RegulatoryNetworkFamily,
): RegulatoryNetworkInfo | null {
  const networks = meta?.['regulatory_networks'];
  const info = networks && typeof networks === 'object' ? networks[family] : null;
  return info && typeof info === 'object' ? (info as RegulatoryNetworkInfo) : null;
}

@Component({
  selector: 'app-network-badge',
  standalone: true,
  imports: [CommonModule, MatTooltipModule],
  template: `
    <span class="network-badge" [class.missing]="!info?.name"
      [matTooltip]="infoService.getScoreInfo('network_badge') || ''" matTooltipPosition="above">
      Network: {{ label }}
    </span>
  `,
  styles: [`
    :host { display: flex; justify-content: flex-end; }
    .network-badge {
      display: inline-block;
      font-size: 0.78rem;
      line-height: 1.4;
      padding: 2px 10px;
      border-radius: 999px;
      background: #eef2f7;
      color: #334155;
      border: 1px solid #cbd5e1;
      cursor: help;
      white-space: nowrap;
    }
    .network-badge.missing { background: #f8fafc; color: #64748b; border-style: dashed; }
  `],
})
export class NetworkBadgeComponent {
  constructor(public infoService: InfoService) {}

  @Input() info: RegulatoryNetworkInfo | null = null;

  get label(): string {
    return networkBadgeLabel(this.info);
  }
}
