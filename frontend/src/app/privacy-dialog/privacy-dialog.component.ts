import { Component, OnInit } from '@angular/core';
import { CommonModule } from '@angular/common';
import { MatDialogModule, MatDialogRef } from '@angular/material/dialog';
import { MatButtonModule } from '@angular/material/button';
import { MatIconModule } from '@angular/material/icon';
import { MatSlideToggleModule } from '@angular/material/slide-toggle';
import { FormsModule } from '@angular/forms';

@Component({
  selector: 'app-privacy-dialog',
  standalone: true,
  imports: [
    CommonModule,
    MatDialogModule,
    MatButtonModule,
    MatIconModule,
    MatSlideToggleModule,
    FormsModule,
  ],
  templateUrl: './privacy-dialog.component.html',
  styleUrl: './privacy-dialog.component.scss',
})
export class PrivacyDialogComponent implements OnInit {
  currentLang: 'en' | 'de' = 'en';
  isOptedOut: boolean = false;
  optOutStatusKnown: boolean = false;

  constructor(public dialogRef: MatDialogRef<PrivacyDialogComponent>) {}

  ngOnInit(): void {
    this.checkMatomoOptOutStatus();
  }

  setLanguage(lang: 'en' | 'de'): void {
    this.currentLang = lang;
  }

  /** "Opted out" = no consent given (declined or not answered yet); see swarmAnalytics in index.html */
  checkMatomoOptOutStatus(): void {
    const analytics = (window as any).swarmAnalytics;
    this.isOptedOut = analytics ? analytics.get() !== 'granted' : true;
    this.optOutStatusKnown = true;
  }

  onToggleOptOut(): void {
    const analytics = (window as any).swarmAnalytics;
    if (!analytics) {
      return;
    }
    if (this.isOptedOut) {
      analytics.deny();
    } else {
      analytics.grant();
    }
  }

  close(): void {
    this.dialogRef.close();
  }
}
