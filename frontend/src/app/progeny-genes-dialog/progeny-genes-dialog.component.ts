import { Component, Inject, OnInit } from '@angular/core';
import { CommonModule } from '@angular/common';
import { HttpClient } from '@angular/common/http';
import { FormsModule } from '@angular/forms';
import { MAT_DIALOG_DATA, MatDialogModule, MatDialogRef } from '@angular/material/dialog';
import { MatButtonModule } from '@angular/material/button';
import { MatIconModule } from '@angular/material/icon';
import { SessionService } from '../session.service';

interface ProgenyGene { gene: string; weight: number; p_value: number | null; }

/** Modal listing the PROGENy footprint genes (gene, weight, p-value) of one pathway. */
@Component({
  selector: 'app-progeny-genes-dialog',
  standalone: true,
  imports: [CommonModule, FormsModule, MatDialogModule, MatButtonModule, MatIconModule],
  templateUrl: './progeny-genes-dialog.component.html',
  styleUrl: './progeny-genes-dialog.component.scss',
})
export class ProgenyGenesDialogComponent implements OnInit {
  genes: ProgenyGene[] = [];
  search = '';
  loading = true;
  error = '';
  sortColumn: 'gene' | 'weight' | 'p_value' = 'weight';
  sortAsc = false;

  constructor(
    public dialogRef: MatDialogRef<ProgenyGenesDialogComponent>,
    @Inject(MAT_DIALOG_DATA) public data: { pathway: string },
    private http: HttpClient,
    private sessionService: SessionService,
  ) {}

  ngOnInit(): void {
    const url = `${this.sessionService.apiUrl}/api/progeny_genes?pathway=${encodeURIComponent(this.data.pathway)}`;
    this.sessionService.callWithSession(() => this.http.get<{ genes: ProgenyGene[] }>(url, { withCredentials: true }))
      .subscribe({
        next: (res) => { this.genes = res?.genes ?? []; this.loading = false; },
        error: (err) => {
          this.error = err?.status === 404
            ? `No PROGENy gene list for "${this.data.pathway}".`
            : 'Could not load the PROGENy gene list.';
          this.loading = false;
        },
      });
  }

  get rows(): ProgenyGene[] {
    const q = this.search.trim().toLowerCase();
    const out = q ? this.genes.filter(g => g.gene.toLowerCase().includes(q)) : [...this.genes];
    const dir = this.sortAsc ? 1 : -1;
    const col = this.sortColumn;
    return out.sort((a, b) => col === 'gene'
      ? dir * a.gene.localeCompare(b.gene)
      : dir * (((a[col] ?? Infinity) as number) - ((b[col] ?? Infinity) as number)));
  }

  toggleSort(col: 'gene' | 'weight' | 'p_value'): void {
    if (this.sortColumn === col) { this.sortAsc = !this.sortAsc; } else { this.sortColumn = col; this.sortAsc = col === 'gene'; }
  }

  fmtP(p: number | null): string { return p === null ? '' : p.toExponential(2); }
}
