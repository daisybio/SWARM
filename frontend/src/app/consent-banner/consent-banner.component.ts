import { Component, EventEmitter, Output } from '@angular/core';
import { CommonModule } from '@angular/common';

/**
 * Small opt-in banner for Matomo. Matomo is only loaded after "Accept" (see swarmAnalytics in index.html);
 * the choice is stored in localStorage and can be changed later in the privacy dialog.
 */
@Component({
  selector: 'app-consent-banner',
  standalone: true,
  imports: [CommonModule],
  templateUrl: './consent-banner.component.html',
  styleUrls: ['./consent-banner.component.scss'],
})
export class ConsentBannerComponent {
  @Output() openPrivacy = new EventEmitter<void>();

  visible = this.analytics ? !this.analytics.get() : false;

  private get analytics(): any {
    return typeof window !== 'undefined' ? (window as any).swarmAnalytics : undefined;
  }

  accept(): void {
    this.analytics?.grant();
    this.visible = false;
  }

  decline(): void {
    this.analytics?.deny();
    this.visible = false;
  }
}
