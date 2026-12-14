import { Component, OnInit, OnDestroy } from '@angular/core';
import { CommonModule } from '@angular/common';
import { MatDialogModule, MatDialogRef } from '@angular/material/dialog';
import { MatButtonModule } from '@angular/material/button';
import { MatIconModule } from '@angular/material/icon';
import { MatProgressSpinnerModule } from '@angular/material/progress-spinner';
import { MatTableModule } from '@angular/material/table';
import { MatCheckboxModule } from '@angular/material/checkbox';
import { MatCardModule } from '@angular/material/card';
import { MatTooltipModule } from '@angular/material/tooltip';
import { Subject, forkJoin, of } from 'rxjs';
import { catchError, map, takeUntil } from 'rxjs/operators';
import { DatasetService } from '../datasets.service';

/** A dataset this session can still load (GET /api/unregistered_datasets) */
interface UnregisteredDataset {
  dataset_id: string;
  alias: string;
  dataset_type: string;
  created_at: string | null;
  adata_exists: boolean;
  status: 'ready' | 'missing_files';
  missing_files?: string | null;
  is_complete?: boolean;
  /** builtin: a folder in backend/data/; upload: an upload of this session; shared: placed in uploads/ by hand */
  kind?: 'builtin' | 'upload' | 'shared';
  /** Listed in DEFAULT_DATASETS: ticked when the dialog opens */
  default?: boolean;
}

const KIND_LABELS: Record<string, string> = {
  builtin: 'Built-in',
  upload: 'Your upload',
  shared: 'Shared',
};

@Component({
  selector: 'app-unregistered-datasets-dialog',
  standalone: true,
  imports: [
    CommonModule,
    MatDialogModule,
    MatButtonModule,
    MatIconModule,
    MatProgressSpinnerModule,
    MatTableModule,
    MatCheckboxModule,
    MatCardModule,
    MatTooltipModule,
  ],
  templateUrl: './unregistered-datasets-dialog.component.html',
  styleUrl: './unregistered-datasets-dialog.component.scss',
})
export class UnregisteredDatasetsDialogComponent implements OnInit, OnDestroy {
  datasets: UnregisteredDataset[] = [];
  isLoading = true;
  /** The ticked datasets are being loaded into the session */
  isRegistering = false;
  selectedDatasets = new Set<string>();
  actionInProgress = new Set<string>();
  private initialDatasetCount = 0; // Track initial count
  private destroy$ = new Subject<void>();

  displayedColumns: string[] = ['checkbox', 'alias', 'kind', 'dataset_type', 'created_at', 'status', 'actions'];

  constructor(
    private datasetService: DatasetService,
    public dialogRef: MatDialogRef<UnregisteredDatasetsDialogComponent>
  ) { }

  ngOnInit(): void {
    this.loadUnregisteredDatasets();
  }

  ngOnDestroy(): void {
    this.destroy$.next();
    this.destroy$.complete();
  }

  private loadUnregisteredDatasets(): void {
    this.isLoading = true;
    this.datasetService.loadUnregisteredDatasets()
      .pipe(takeUntil(this.destroy$))
      .subscribe({
        next: (response) => {
          this.datasets = response.datasets || [];
          this.initialDatasetCount = this.datasets.length;
          // The default datasets (DEFAULT_DATASETS) are ticked, so one click loads them
          this.datasets
            .filter(d => d.default && d.is_complete)
            .forEach(d => this.selectedDatasets.add(d.dataset_id));
          this.isLoading = false;
        },
        error: (error) => {
          console.error('Failed to load the datasets to choose from:', error);
          this.isLoading = false;
          this.datasets = [];
        }
      });
  }

  toggleDatasetSelection(datasetId: string): void {
    const dataset = this.datasets.find(d => d.dataset_id === datasetId);
    if (dataset && !dataset.is_complete) {
      return; // Don't allow selection of incomplete datasets
    }
    if (this.selectedDatasets.has(datasetId)) {
      this.selectedDatasets.delete(datasetId);
    } else {
      this.selectedDatasets.add(datasetId);
    }
  }

  isDatasetSelected(datasetId: string): boolean {
    return this.selectedDatasets.has(datasetId);
  }

  toggleAllSelection(): void {
    // Only allow selecting complete datasets
    const selectableDatasets = this.datasets.filter(d => d.is_complete);
    if (this.selectedDatasets.size === selectableDatasets.length) {
      this.selectedDatasets.clear();
    } else {
      selectableDatasets.forEach(d => this.selectedDatasets.add(d.dataset_id));
    }
  }

  isAllSelected(): boolean {
    const selectableDatasets = this.datasets.filter(d => d.is_complete);
    return selectableDatasets.length > 0 && this.selectedDatasets.size === selectableDatasets.length;
  }

  kindLabel(dataset: UnregisteredDataset): string {
    return KIND_LABELS[dataset.kind ?? ''] ?? '';
  }

  /** Only this session's own uploads can be deleted; built-in and shared folders belong to the server */
  canDelete(dataset: UnregisteredDataset): boolean {
    return dataset.kind === 'upload';
  }

  hasUploads(): boolean {
    return this.datasets.some(d => this.canDelete(d));
  }

  selectedUploads(): UnregisteredDataset[] {
    return this.datasets.filter(d => this.selectedDatasets.has(d.dataset_id) && this.canDelete(d));
  }

  registerDataset(dataset: UnregisteredDataset): void {
    if (!dataset.is_complete) {
      alert(`Cannot load: Dataset is incomplete.\n\nMissing files:\n${dataset.missing_files || 'Unknown'}\n\nPlease ensure all required output files are present.`);
      return;
    }

    this.actionInProgress.add(dataset.dataset_id);
    this.datasetService.registerDataset(dataset.dataset_id)
      .pipe(takeUntil(this.destroy$))
      .subscribe({
        next: (response) => {
          console.log('✓ Dataset loaded:', response);
          // Remove from list
          this.datasets = this.datasets.filter(d => d.dataset_id !== dataset.dataset_id);
          this.selectedDatasets.delete(dataset.dataset_id);
          this.actionInProgress.delete(dataset.dataset_id);
        },
        error: (error) => {
          console.error('Failed to load dataset:', error);
          alert(`Error: ${error.error?.detail || 'Failed to load dataset'}`);
          this.actionInProgress.delete(dataset.dataset_id);
        }
      });
  }

  deleteDataset(dataset: UnregisteredDataset, askFirst = true): void {
    if (askFirst && !confirm(`Delete dataset "${dataset.alias}" and its files?`)) {
      return;
    }

    this.actionInProgress.add(dataset.dataset_id);
    this.datasetService.deleteUnregisteredDataset(dataset.dataset_id)
      .pipe(takeUntil(this.destroy$))
      .subscribe({
        next: (response) => {
          console.log('✓ Dataset deleted:', response);
          // Remove from list
          this.datasets = this.datasets.filter(d => d.dataset_id !== dataset.dataset_id);
          this.selectedDatasets.delete(dataset.dataset_id);
          this.actionInProgress.delete(dataset.dataset_id);
        },
        error: (error) => {
          console.error('Failed to delete dataset:', error);
          alert(`Error: ${error.error?.detail || 'Failed to delete dataset'}`);
          this.actionInProgress.delete(dataset.dataset_id);
        }
      });
  }

  /** Loads the ticked datasets, then closes the dialog (it stays open on any that failed) */
  registerSelectedDatasets(): void {
    const chosen = this.datasets.filter(d => this.selectedDatasets.has(d.dataset_id) && d.is_complete);
    if (chosen.length === 0) {
      alert('Please select at least one dataset to load');
      return;
    }

    this.isRegistering = true;
    chosen.forEach(d => this.actionInProgress.add(d.dataset_id));
    forkJoin(chosen.map(d =>
      this.datasetService.registerDataset(d.dataset_id).pipe(
        map((): string | null => null),
        catchError(error => of(`${d.alias}: ${error.error?.detail || 'could not be loaded'}`)),
      )
    ))
      .pipe(takeUntil(this.destroy$))
      .subscribe(errors => {
        const loaded = new Set(chosen.filter((_, i) => errors[i] === null).map(d => d.dataset_id));
        this.datasets = this.datasets.filter(d => !loaded.has(d.dataset_id));
        loaded.forEach(id => this.selectedDatasets.delete(id));
        chosen.forEach(d => this.actionInProgress.delete(d.dataset_id));
        this.isRegistering = false;

        const failed = errors.filter(e => e !== null);
        if (failed.length > 0) {
          alert(`Could not load:\n${failed.join('\n')}`);
          return;
        }
        this.close();
      });
  }

  deleteSelectedDatasets(): void {
    const uploads = this.selectedUploads();
    if (uploads.length === 0) {
      alert('Please select at least one of your uploads to delete');
      return;
    }

    if (!confirm(`Delete ${uploads.length} upload(s) and their files?`)) {
      return;
    }

    uploads.forEach(dataset => this.deleteDataset(dataset, false));
  }

  close(): void {
    const datasetsChanged = this.datasets.length < this.initialDatasetCount;
    this.dialogRef.close({ datasetsChanged });
  }

  getStatusBadgeClass(status: string): string {
    return status === 'ready' ? 'status-badge status-ready' : 'status-badge status-missing';
  }

  getStatusTooltip(dataset: UnregisteredDataset): string {
    if (dataset.is_complete) {
      return 'All required files present. Ready to load.';
    }
    return `Incomplete: Missing ${dataset.missing_files || 'required files'}`;
  }

  isDatasetIncomplete(dataset: UnregisteredDataset): boolean {
    return !dataset.is_complete;
  }
}
