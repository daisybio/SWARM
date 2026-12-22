import { Component, OnInit, OnDestroy, HostBinding } from '@angular/core';
import { RouterOutlet, RouterLink } from '@angular/router';
import { CommonModule } from '@angular/common';
import { PipelineUploadComponent } from './pipeline-upload/pipeline-upload.component';
import { DownloadMenuComponent } from './download-menu/download-menu.component';
import { HttpClient } from '@angular/common/http';
import { SessionService } from './session.service';
import { PathsService } from './paths.service';
import { DatasetService } from './datasets.service';
import { MatDialog } from '@angular/material/dialog';
import { UnregisteredDatasetsDialogComponent } from './unregistered-datasets-dialog/unregistered-datasets-dialog.component';
import { Subject } from 'rxjs';
import { takeUntil } from 'rxjs/operators';
import Shepherd from 'shepherd.js';
import { MatIconModule } from '@angular/material/icon';
import { MatDialogModule } from '@angular/material/dialog';
import { PrivacyDialogComponent } from './privacy-dialog/privacy-dialog.component';
import { ConsentBannerComponent } from './consent-banner/consent-banner.component';

@Component({
  selector: 'app-root',
  standalone: true,
  imports: [
    ConsentBannerComponent,
    CommonModule,
    PipelineUploadComponent,
    DownloadMenuComponent,
    RouterOutlet,
    RouterLink,
    MatIconModule,
    MatDialogModule,
  ],
  templateUrl: './app.component.html',
  styleUrl: './app.component.scss',
})
export class AppComponent implements OnInit, OnDestroy {
  private destroy$ = new Subject<void>();
  private isLoadingPaths = false; // Prevent concurrent path loads
  public unregisteredDialogOpen = false; // Track if unregistered datasets dialog is open

  constructor(
    private http: HttpClient,
    public sessionService: SessionService,
    private pathsService: PathsService,
    private datasetService: DatasetService,
    private dialog: MatDialog,
  ) { }

  ngOnInit() {
    this.sessionService.initSession();

    // Once the session is ready, ask which datasets to load if the backend says so: its dataset
    // registry is on (SWARM_REGISTRY) and this session has no dataset loaded yet
    this.sessionService.callWithSession(() => this.datasetService.loadUnregisteredDatasets())
      .pipe(takeUntil(this.destroy$))
      .subscribe({
        next: (response) => {
          if (response?.ask && (response.datasets || []).length > 0) {
            this.openDatasetsDialog();
          }
        },
        // Not critical: Load datasets in the top bar opens the dialog as well
        error: (error) => console.warn('Could not check for datasets to load:', error),
      });

    this.pathsService.paths$
      .pipe(takeUntil(this.destroy$))
      .subscribe((paths) => {
        if (!paths || this.isLoadingPaths) return;

        this.isLoadingPaths = true;

        const loadPath = (backendUrl: string, path: string, label: string) => {
          return this.sessionService.callWithSession(() =>
            this.http.post(
              `${this.sessionService.apiUrl}/${backendUrl}`,
              { path },
              { withCredentials: true }
            )
          ).toPromise().then(
            res => {
              console.log(`[Backend] Loaded ${label}`, res);
              return res;
            },
            err => {
              console.error(`[Backend] Failed to load ${label} ${path}`, err);
              return null;
            }
          );
        };

        // Load paths sequentially to avoid race conditions
        const promises: Promise<any>[] = [];
        if (paths.adataPath) promises.push(loadPath('read_adata', paths.adataPath, 'adata'));
        if (paths.genieFiltPath) promises.push(loadPath('read_network_genie', paths.genieFiltPath, 'network_genie'));
        if (paths.spongeFiltPath) promises.push(loadPath('read_network_sponge', paths.spongeFiltPath, 'network_sponge'));

        Promise.all(promises).finally(() => {
          this.isLoadingPaths = false;
        });
      });
  }

  ngOnDestroy() {
    this.destroy$.next();
    this.destroy$.complete();
  }

  /** The dialog that loads datasets into this session (at its start, and from the top bar) */
  public openDatasetsDialog(): void {
    if (this.unregisteredDialogOpen) {
      return;
    }
    this.unregisteredDialogOpen = true;
    const dialogRef = this.dialog.open(UnregisteredDatasetsDialogComponent, {
      width: '1000px',
      maxHeight: '80vh',
      disableClose: false,
      autoFocus: 'first-button',
    });

    // Reload datasets when dialog closes
    dialogRef.afterClosed()
      .pipe(takeUntil(this.destroy$))
      .subscribe((result) => {
        this.unregisteredDialogOpen = false;
        if (result?.datasetsChanged) {
          // Reload available datasets to reflect what was loaded or deleted
          this.datasetService.loadAvailableDatasets();
        }
      });
  }

  title = 'frontend';
  public formsOpen = false;

  @HostBinding('class.modal-open')
  get modalOpen(): boolean {
    return this.formsOpen;
  }

  public closeSidenavForms(): void {
    this.formsOpen = false;
  }

  public openForm(): void {
    this.formsOpen = true;
  }

  public basicTutorial(): void {
    const tour = new Shepherd.Tour({
      useModalOverlay: true,
      defaultStepOptions: {
        classes: 'shepherd-theme-custom',
        scrollTo: true
      }
    });

    tour.addStep({
      id: 'hexagon-plot-intro',
      text: 'Welcome to SWARM! I am your helper bee, here to guide you through the main features of this tool. Let\'s take a quick tour to get you started.',
      buttons: [
        { text: 'Next', action: tour.next },
        { text: 'Close', action: tour.complete }
      ]
    });

    tour.addStep({
      id: 'main-view',
      text:
        'This is the <b>main view</b> visualizing the spatial coordinates of your data as <b>hexagons</b>. It allows you to explore your data interactively.<ul><li>All <b>obs columns</b> and computed features are available for coloring the hexagons (if it is cell/spot level information)</li><li>The <b>zoom and pan</b> functionality allows you to navigate through the plot</li><li>Clicking on a hexagon allows you to display detailed information about the spot/cell in the <b>Cell Information Tab</b></li><li>The <b>legend</b> on the left helps you interpret the colors on the map (continuous values are normalized between 0 and 1, categorical values are assigned distinct colors)</li></ul>',
      attachTo: { element: '#hexbin', on: 'bottom' },
      buttons: [
        { text: 'Back', action: tour.back },
        { text: 'Next', action: tour.next },
        { text: 'Close', action: tour.complete }
      ]
    });

    // Upload results is postponed (button commented out in app.component.html)
    /*
    tour.addStep({
      id: 'upload-data-btn',
      text:
        'To <b>upload results of the SWARM pipeline</b>, click on the <b>"Upload results"</b> button in the top navigation bar.<br>For a short tutorial on the upload, click on the <b>"Upload"</b> button.',
      attachTo: { element: '#upload-data-btn', on: 'bottom' },
      buttons: [
        { text: 'Back', action: tour.back },
        { text: 'Next', action: tour.next },
        {
          text: 'Upload', action: () => {
            tour.complete();
            this.uploadTutorial();
            // Handle tutorial button click
          }
        },
        { text: 'Close', action: tour.complete }
      ]
    });
    */


    tour.addStep({
      id: 'selectViews',
      text:
        'To explore the different parts of your analysis, there are several different <b>modes</b> available.<br>Use the <b>tabs</b> to switch between modes such as <b>gene expression</b>, <b>regulatory activity</b> (TF and ceRNA), <b>cell–cell communication</b>, <b>DGEA</b>, and <b>Multiome</b> specific modes.<br>Each mode provides unique insights into the regulatory landscape of your data.',
      attachTo: { element: '.metadata-tables', on: 'left' },
      buttons: [
        { text: 'Back', action: tour.back },
        { text: 'Next', action: tour.next },
        { text: 'Close', action: tour.complete }
      ]
    });

    tour.addStep({
      id: 'dataset-selection',
      text:
        'If you have uploaded multiple datasets, you can select which one to visualize using the <b>dataset selection dropdown</b>.<br><b>Previous uploads</b> can be recovered in the pop-up dialog that appears on initialization of the tool.'
      ,
      attachTo: { element: '#dataset-dropdown-main', on: 'bottom' },
      buttons: [
        { text: 'Back', action: tour.back },
        { text: 'Next', action: tour.next },
        { text: 'Close', action: tour.complete }
      ]
    });

    tour.addStep({
      id: 'compare-view',
      text:
        'If there is something within or between datasets you want to directly compare, this is possible by using the comparison feature.' +
        'You can toggle the comparison view using this button.',
      attachTo: { element: '#compare-button', on: 'bottom' },
      buttons: [
        { text: 'Back', action: tour.back },
        { text: 'Next', action: tour.next },
        { text: 'Close', action: tour.complete }
      ]
    });

    tour.addStep({
      id: 'info-page',
      text:
        'For more information about SWARM, including documentation and support resources, click on the "Info" button in the top navigation bar.',
      attachTo: { element: '.top-bar .info-btn', on: 'bottom' },
      ...this.addBeeClass('bee-bottom-left'),
      buttons: [
        { text: 'Back', action: tour.back },
        { text: 'Next', action: tour.next },
        { text: 'Done', action: tour.complete }
      ]
    });

    tour.addStep({
      id: 'download-menu',
      text:
        'The <b>download menu</b> allows you to explore export options for your data.<ul><li>Export files of the current visualization (<b>AnnData, GeoJSON, SVG</b>, etc.)</li><li>Select your dataset and go to the <b>Info-Page</b> to access other files from your analysis</li></ul>',
      attachTo: { element: 'app-download-menu', on: 'left' },
      ...this.addBeeClass('bee-bottom-right'),
      buttons: [
        { text: 'Back', action: tour.back },
        { text: 'Next', action: tour.next },
        { text: 'Close', action: tour.complete }
      ]
    });

    tour.addStep({
      id: 'final-step',
      text:
        'This concludes the tour! You are now ready to explore your data with SWARM. If you need more specific hints, try clicking the "?" Buttons all over the page. Happy analyzing!',
      buttons: [
        { text: 'Back', action: tour.back },
        { text: 'Restart Tour', action: tour.start },
        { text: 'Close', action: tour.complete }
      ]
    });



    tour.start();
  }

  private beeStyleTag: HTMLStyleElement | null = null;

  private addBeeClass(beePosition = 'bee-top-left'): { beforeShowPromise: () => Promise<void> } {
    const positionCSS: Record<string, string> = {
      'bee-top-left': `.shepherd-content::after { top: -50px !important; left: -50px !important; right: auto !important; bottom: auto !important; }`,
      'bee-top-right': `.shepherd-content::after { top: -50px !important; right: -50px !important; left: auto !important; bottom: auto !important; }`,
      'bee-bottom-left': `.shepherd-content::after { bottom: -50px !important; left: -50px !important; top: auto !important; right: auto !important; }`,
      'bee-bottom-right': `.shepherd-content::after { bottom: -50px !important; right: -50px !important; top: auto !important; left: auto !important; }`
    };

    return {
      beforeShowPromise: (): Promise<void> => {
        return new Promise<void>((resolve) => {
          setTimeout(() => {
            if (!this.beeStyleTag) {
              this.beeStyleTag = document.createElement('style');
              document.head.appendChild(this.beeStyleTag);
            }
            this.beeStyleTag.textContent = positionCSS[beePosition];
            console.log('DEBUG: Applied CSS for', beePosition);
            resolve();
          }, 50);
        });
      }
    };
  }

  public uploadTutorial(): void {
    // Open the upload panel (rendered by the time the steps attached to it are shown)
    this.openForm();

    const tour = new Shepherd.Tour({
      useModalOverlay: true,
      defaultStepOptions: {
        classes: 'shepherd-theme-custom',
        scrollTo: true
      }
    });

    tour.addStep({
      id: 'upload-tutorial-intro',
      text: 'SWARM shows the results of the <b>SWARM Nextflow pipeline</b>, which does all computation. The pipeline writes one folder per sample and stage to <code>&lt;outdir&gt;/swarm_outputs/</code>; each such folder becomes one dataset here.',
      buttons: [
        { text: 'Next', action: tour.next },
        { text: 'Close', action: tour.complete }
      ]
    });

    tour.addStep({
      id: 'upload-tutorial-choose',
      text: 'Choose a result folder, <code>swarm_outputs/</code> itself to upload several at once, or a <b>.zip</b> or <b>.tar.gz</b> archive of them.',
      attachTo: { element: 'app-pipeline-upload .choose', on: 'right' },
      buttons: [
        { text: 'Back', action: tour.back },
        { text: 'Next', action: tour.next },
        { text: 'Close', action: tour.complete }
      ]
    });

    tour.addStep({
      id: 'upload-tutorial-submit',
      text: '<b>Upload</b> sends the result folders. The server checks them and adds each to the dataset menu as a dataset of this browser session; nothing is recomputed.',
      attachTo: { element: 'app-pipeline-upload .actions', on: 'right' },
      buttons: [
        { text: 'Back', action: tour.back },
        { text: 'Done', action: tour.complete }
      ]
    });

    tour.start();
  }

  public openPrivacyPolicy(): void {
    this.dialog.open(PrivacyDialogComponent, {
      width: '850px',
      maxHeight: '90vh',
      autoFocus: 'first-button',
      panelClass: 'privacy-dialog-panel',
    });
  }
}
