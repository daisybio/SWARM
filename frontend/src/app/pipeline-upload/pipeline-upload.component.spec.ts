import { ComponentFixture, TestBed } from '@angular/core/testing';
import { provideHttpClient } from '@angular/common/http';
import { provideHttpClientTesting } from '@angular/common/http/testing';

import { PipelineUploadComponent } from './pipeline-upload.component';

describe('PipelineUploadComponent', () => {
  let component: PipelineUploadComponent;
  let fixture: ComponentFixture<PipelineUploadComponent>;

  beforeEach(async () => {
    await TestBed.configureTestingModule({
      imports: [PipelineUploadComponent],
      providers: [provideHttpClient(), provideHttpClientTesting()],
    })
    .compileComponents();

    fixture = TestBed.createComponent(PipelineUploadComponent);
    component = fixture.componentInstance;
    fixture.detectChanges();
  });

  it('should create', () => {
    expect(component).toBeTruthy();
  });
});
