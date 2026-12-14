import { Component } from '@angular/core';
import { CommonModule } from '@angular/common';
import { HttpClient, HttpEventType } from '@angular/common/http';
import { DatasetService } from '../datasets.service';

/** A dataset the backend registered from the upload (POST /api/upload_pipeline_results). */
export interface UploadedResult {
  id: string;
  alias: string;
  type: string;
  /** Where the result folder was in the upload */
  source: string;
  /** Files its config names that the upload lacked */
  missing_files: string[];
}

/** Every result folder of the pipeline holds its config: job_<sample>_<stage>_config.json */
const CONFIG_FILE = /^job_.+_config\.json$/;
const ARCHIVE_FILE = /\.(zip|tar|tar\.gz|tgz)$/i;
/**
 * The deployment's default request limit (client_max_body_size in nginx.conf, SWARM_MAX_UPLOAD_MB).
 * The server checks again; this only spares a hopeless upload.
 */
const MAX_UPLOAD_BYTES = 5000 * 1024 * 1024;

/**
 * Upload of swarm_nextflow results: a result folder (<outdir>/swarm_outputs/<sample>_<stage>/),
 * swarm_outputs/ with several, or a .zip / .tar.gz of them. The backend registers each result
 * folder as a dataset of this session; nothing is computed.
 */
@Component({
  selector: 'app-pipeline-upload',
  standalone: true,
  imports: [CommonModule],
  templateUrl: './pipeline-upload.component.html',
  styleUrls: ['./pipeline-upload.component.scss'],
})
export class PipelineUploadComponent {
  /** Files to send, each with its path relative to the selected folder (an archive: its name) */
  entries: { file: File; path: string }[] = [];
  selectionName = '';
  isArchive = false;
  /** Result folders in a selected folder (an archive is only opened by the server) */
  resultFolders: string[] = [];
  /** Files of the selected folder that are not sent: outside the result folders, or clutter */
  skippedFiles = 0;
  totalBytes = 0;

  uploading = false;
  /** Everything is sent; the server unpacks and registers */
  processing = false;
  uploadProgress = 0;
  errorMsg = '';
  results: UploadedResult[] = [];

  constructor(
    private http: HttpClient,
    private datasetService: DatasetService,
  ) { }

  onFolderSelected(event: Event): void {
    const input = event.target as HTMLInputElement;
    const files = Array.from(input.files ?? []);
    input.value = '';  // so that choosing the same folder again fires (change) again
    this.clearSelection();
    if (!files.length) return;

    const pathOf = (f: File) => f.webkitRelativePath || f.name;
    // Skipped by the server anyway: .DS_Store, AppleDouble ._ files, __MACOSX/
    const isClutter = (path: string) => path.split('/').some(part => part.startsWith('.') || part === '__MACOSX');
    const folderOf = (path: string) => path.split('/').slice(0, -1).join('/');

    this.selectionName = pathOf(files[0]).split('/')[0];
    const configs = files.map(pathOf).filter(p => !isClutter(p) && CONFIG_FILE.test(p.split('/').pop() ?? ''));
    this.resultFolders = [...new Set(configs.map(folderOf))].sort();
    if (!this.resultFolders.length) {
      this.errorMsg = `"${this.selectionName}" holds no pipeline result. Choose a folder the pipeline wrote to `
        + '<outdir>/swarm_outputs/ (it holds a job_…_config.json), or swarm_outputs/ itself.';
      return;
    }
    // Only the result folders are sent, not e.g. the rest of a whole results/ directory
    const inResult = (path: string) => this.resultFolders.some(dir => !dir || path.startsWith(dir + '/'));
    this.entries = files
      .filter(f => !isClutter(pathOf(f)) && inResult(pathOf(f)))
      .map(f => ({ file: f, path: pathOf(f) }));
    this.skippedFiles = files.length - this.entries.length;
    this.setTotal();
  }

  onArchiveSelected(event: Event): void {
    const input = event.target as HTMLInputElement;
    const file = input.files?.[0];
    input.value = '';
    this.clearSelection();
    if (!file) return;
    if (!ARCHIVE_FILE.test(file.name)) {
      this.errorMsg = `${file.name} is not a .zip, .tar or .tar.gz archive.`;
      return;
    }
    this.selectionName = file.name;
    this.isArchive = true;
    this.entries = [{ file, path: file.name }];
    this.setTotal();
  }

  canSubmit(): boolean {
    return this.entries.length > 0 && !this.uploading;
  }

  onSubmit(): void {
    if (!this.canSubmit()) return;
    const form = new FormData();
    for (const { file, path } of this.entries) {
      form.append('paths', path);
      form.append('files', file, file.name);
    }
    this.errorMsg = '';
    this.results = [];
    this.uploading = true;
    this.processing = false;
    this.uploadProgress = 0;

    this.http.post<{ datasets: UploadedResult[] }>('/api/upload_pipeline_results', form, {
      observe: 'events',
      reportProgress: true,
      withCredentials: true,
    }).subscribe({
      next: (event) => {
        if (event.type === HttpEventType.UploadProgress && event.total) {
          this.uploadProgress = Math.round((100 * event.loaded) / event.total);
          this.processing = event.loaded >= event.total;
        } else if (event.type === HttpEventType.Response) {
          this.uploading = false;
          this.processing = false;
          this.clearSelection();
          this.results = event.body?.datasets ?? [];
          this.datasetService.loadAvailableDatasets();
        }
      },
      error: (err) => {
        const detail = err?.error?.detail;
        this.errorMsg = typeof detail === 'string' ? detail : (err?.message || String(err));
        this.uploading = false;
        this.processing = false;
      },
    });
  }

  onReset(): void {
    this.clearSelection();
    this.results = [];
  }

  formatBytes(bytes: number): string {
    if (bytes >= 1024 ** 3) return `${(bytes / 1024 ** 3).toFixed(1)} GB`;
    if (bytes >= 1024 ** 2) return `${(bytes / 1024 ** 2).toFixed(1)} MB`;
    return `${Math.max(1, Math.round(bytes / 1024))} kB`;
  }

  private setTotal(): void {
    this.totalBytes = this.entries.reduce((sum, entry) => sum + entry.file.size, 0);
    if (this.totalBytes > MAX_UPLOAD_BYTES) {
      this.errorMsg = `The selection is ${this.formatBytes(this.totalBytes)}; `
        + `an upload may be at most ${this.formatBytes(MAX_UPLOAD_BYTES)}.`;
      this.entries = [];
    }
  }

  private clearSelection(): void {
    this.entries = [];
    this.selectionName = '';
    this.isArchive = false;
    this.resultFolders = [];
    this.skippedFiles = 0;
    this.totalBytes = 0;
    this.errorMsg = '';
  }
}
