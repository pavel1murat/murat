//-----------------------------------------------------------------------------
//
//-----------------------------------------------------------------------------
#include <cmath>

#include <iostream>
#include <format>
#include "TFile.h"
#include "TF1.h"
#include "TH2.h"
#include "TFitResult.h"
#include "TCanvas.h"

#include "murat/util/panel_phi.hh"

#include "murat/util/fit_edep.hh"

// //-----------------------------------------------------------------------------
// double fit_edep::fit_fun1(double* X, double* P) {
//   double f = 0;
  
//   double x = X[0];
  
//   if (x < P[1]) {
//     f = 0;
//   }
//   else {
//     f = P[0]*(1-exp(-(x-P[1])/P[2]))*exp(-(x-P[1])/P[3]);
//   }
  
//   return f;
// }

//-----------------------------------------------------------------------------
double fit_edep::fit_fun2(double* X, double* P) {
  double f = 0;
  double dx1 = (X[0]-P[1])*P[2];
  double dx2 = (X[0]-P[1])*P[3];
  
  f = P[0]*TMath::Exp(-(dx1+TMath::Exp(-dx2))/2);
  return f;
}

//-----------------------------------------------------------------------------
// different from the caller, channel number if within the panel , 0 <= channel < 96
// 'Panel = -1 : all panels
//-----------------------------------------------------------------------------
void fit_edep::fit_histogram(TH1* Hist, const char* FitOpt, double XMin, double XMax, fit_result_t* Fr) {

  fit_result_t* fr = Fr;
  if (fr == nullptr) fr = &fOne;

  int npar = 4;
  f_fit = new TF1("f_fit",fit_fun2,0,0.01,npar);
//-----------------------------------------------------------------------------
// perform fit with Gumbel 
//-----------------------------------------------------------------------------
  double ampl = Hist->GetMaximum()*TMath::Exp(0.5);
  double x0s  = Hist->GetBinCenter(Hist->GetMaximumBin());
  double rms  = Hist->GetRMS();
  double a0   = (rms > 0) ? 1./rms : 1.;

  f_fit->SetParameter(0,ampl);
  f_fit->SetParLimits(0,0,2*ampl);
  f_fit->SetParameter(1,x0s);
  f_fit->SetParLimits(1,0,2*x0s);
  f_fit->SetParameter(2,a0);
  f_fit->SetParLimits(2,0,1.e5);
  f_fit->SetParameter(3,a0);
  f_fit->SetParLimits(3,0,1.e5);

  TFitResultPtr tfr = Hist->Fit(f_fit,FitOpt,"",XMin,XMax);
  
  if (tfr->IsEmpty() or (! tfr->IsValid())) {
    fr->msg = std::format("# FIT ERROR");
    return;
  }
//-----------------------------------------------------------------------------
// fit succeeded, extract parameters
//-----------------------------------------------------------------------------
  if (tfr->Ndf() > 0) {
    double sf2 = tfr->Chi2()/tfr->Ndf();
    double sf  = sqrt(sf2);
    
    for (int i=0; i<kNPar; i++) {
      fr->p [i]  = tfr->Parameter(i);
      fr->e [i]  = tfr->Error(i)*sf;
    }          

    fr->cov   =  tfr->GetCovarianceMatrix();
    
    fr->chi2d = sf2;
    fr->ndf   = tfr->Ndf();

  }
  else {
    fr->msg = std::format("ERROR: tfr->Ndf = %i",tfr->Ndf());
    
  }

  return;
}

//-----------------------------------------------------------------------------
// using stntuple histogram files
//-----------------------------------------------------------------------------
int fit_edep::fit_edep_vs_panel_stn_file(int IMin, int IMax, double XMin, double XMax) {

  TFile* f  = TFile::Open(fHistFileName.data());
  TH2F*  h1 = (TH2F*) f->Get("//Ana/PanelDtAna/tc_01/edep_vs_pnl");

  std::cout << " panel      p[0]      p[1]       p[2]       p[3]       chi2d       ndf\n";
  std::cout << " ---------------------------------------------------------------------\n";
  for (int i=IMin; i<IMax+1; i++) {
    std::string hname = std::format("py_{:03d}",i);
    fit_result_t* fr = &frr[i];
    h_edep[i] = h1->ProjectionY(hname.data(),i+1,i+1);
    std::string title = std::format("run {:6d}: panel {:3} eDep",fRunNumber,i);
    h_edep[i]->SetTitle(title.data());

    float qn = h_edep[i]->Integral();

    if (qn > 100) {
      fit_histogram(h_edep[i],"sql",0.0004,0.003,fr);
      if (fr->chi2d > 0) {
        std::cout << std::format(" {:03d} {:11.4f} {:11.4f} {:10.4f} {:11.4f} {:11.4f} {:5d}\n",
                                 i,
                                 fr->p[0],
                                 fr->p[1]*1.e3,
                                 fr->p[2],
                                 fr->p[3],
                                 fr->chi2d,
                                 fr->ndf);
      }
      else {
        std::cout << std::format("panel {:03d}: {}\n",i,fr->msg);
      }
    }
    else {
      std::cout << std::format("panel {:03d}: ERROR not enough sttistics: integral:{}\n",i,qn);
    }
  }
  return 0;
}

//-----------------------------------------------------------------------------
// using stntuple histogram files
//-----------------------------------------------------------------------------
int fit_edep::fit_edep_vs_panel_art_file(int IMin, int IMax, double XMin, double XMax) {

  TFile* f  = TFile::Open(fHistFileName.data());
  TH2F*  h1 = (TH2F*) f->Get("//PanelDtAna/tc_01/edep_vs_pnl");

  std::cout << " panel      p[0]      p[1]       p[2]       p[3]       chi2d       ndf\n";
  std::cout << " ---------------------------------------------------------------------\n";
  for (int i=IMin; i<IMax+1; i++) {
    std::string hname = std::format("py_{:03d}",i);
    fit_result_t* fr = &frr[i];
    h_edep[i] = h1->ProjectionY(hname.data(),i+1,i+1);
    std::string title = std::format("run {:6d}: panel {:3} eDep",fRunNumber,i);
    h_edep[i]->SetTitle(title.data());

    float qn = h_edep[i]->Integral();

    if (qn > 100) {
      fit_histogram(h_edep[i],"sq",XMin,XMax,fr);
      if (fr->chi2d > 0) {
        std::cout << std::format(" {:03d} {:11.4f} {:11.4f} {:11.4f} {:11.4f} {:11.4f} {:5d}\n",
                                 i,
                                 fr->p[0],
                                 fr->p[1],
                                 fr->p[2],
                                 fr->p[3],
                                 fr->chi2d,
                                 fr->ndf);
      }
      else {
        std::cout << std::format("panel {:03d}: ERROR: {}\n",i,fr->msg);
      }
    }
    else {
      std::cout << std::format("panel {:03d}: ERROR not enough statistics: integral:{}\n",i,qn);
    }
  }
  return 0;
}


//-----------------------------------------------------------------------------
void fit_edep::plot_summary_histograms() {
//-----------------------------------------------------------------------------
// and plot summary histogram in the end
//-----------------------------------------------------------------------------
  std::string title;

  title   = std::format("run {:6d}: <eDep> vs panel",fRunNumber);
  h_edep_vs_panel = new TH1F("h_sum",title.data(),216,0,216);

  title   = std::format("run {:6d}: chi2d vs panel",fRunNumber);
  h_chi2d_vs_panel = new TH1F("h_chi2d_vs_panel",title.data(),216,0,216);

  title   = std::format("run {:6d} eDep_{{MP}} from the fit",fRunNumber);
  h_edep_all = new TH1F("h_all",title.data(),100,0,1.e-3);

  for (int i=0; i<3; ++i) {
    title   = std::format("run {:6d} eDep_{{MP}} from the fit sin phi[i]",fRunNumber,i);
    h_edep_sin_phi[i] = new TH1F(Form("h_sin_phi_%d",i),title.data(),100,0,1.e-3);
  }

  int n_failed = 0;

  for (int i=0; i<216; i++) {
    float xmax(0), sig_xmax(0);
    fit_result_t* fr = &frr[i];
    
    if (fr->chi2d > 0) {
      float x0    = fr->p[1];
      float alpha = fr->p[2];
      float beta  = fr->p[3];
      
      xmax =x0 - 1/beta*std::log(alpha/beta);
//-----------------------------------------------------------------------------
// calculate uncertainty on eDep_mp
//-----------------------------------------------------------------------------
      double g[4] = {0., 1., -1./(alpha*beta), (1. + TMath::Log(alpha/beta))/(beta*beta)};
      double var = 0.;
      for (int a = 1; a < 4; ++a) {
        for (int b = 1; b < 4; ++b) {
          var += g[a]*g[b]*fr->cov(a, b);
        }
      }

      if (!TMath::Finite(xmax) || !TMath::Finite(var) || var < 0.) {
         printf("panel %03d: non-finite or negative result (xmax %g, variance %g), not saved\n", i, xmax, var);
         ++n_failed;
         continue;
      }
      // uniformly scale
      sig_xmax = sqrt(var*fr->chi2d);
    }

    h_edep_vs_panel->SetBinContent(i,xmax);
    h_edep_vs_panel->SetBinError  (i,sig_xmax);
    h_edep_all->Fill(xmax);

    int group = -1;
    if      (panelPhi[i].wth > 0.95) group = 0;
    else if (panelPhi[i].wth > 0.7 ) group = 1;
    else                             group = 2;

    h_edep_sin_phi[group]->Fill(xmax);

    h_chi2d_vs_panel->SetBinContent(i,fr->chi2d);
    h_chi2d_vs_panel->SetBinError  (i,1);
  }

  TCanvas* c1 = new TCanvas("c_edep_001","c_edep_001",1400,800);
  c1->Divide(2,1);
  c1->cd(1);
  h_edep_vs_panel->Draw();
  c1->cd(2);
  h_chi2d_vs_panel->Draw();

  TCanvas* c2 = new TCanvas("c_edep_002","c_edep_002",800,600);
  c2->cd(0);
  h_edep_all->Draw();

  std::cout << std::format("n failed fits: {}\n",n_failed);
}
