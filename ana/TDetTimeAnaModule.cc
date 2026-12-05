//////////////////////////////////////////////////////////////////////////////
// use of tmp:
//
// use of debug bits: bits 0-2 are reserved
//  0  : all events
//  1  : passed events
//  2  : rejected events
//  3  : N(Calc  disk 0 ) > 0 and N(calc disk1 > 0)
//  4  : N(Calc  disk 0 ) > 0 and N(calc disk1 > 0) and a track with N>=20 hits
//  5  : used for something
//  6  : fNCalh > 0
///////////////////////////////////////////////////////////////////////////////
#include <iostream>
#include <fstream>
#include <format>

#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TEnv.h"
#include "TSystem.h"
#include "TGLViewer.h"

#include "Stntuple/loop/TStnAna.hh"
#include "Stntuple/obj/TStnHeaderBlock.hh"
#include "Stntuple/alg/TStntuple.hh"
#include "Stntuple/val/stntuple_val_functions.hh"
//------------------------------------------------------------------------------
// 
//-----------------------------------------------------------------------------
#include "murat/gui/TEvdCaloView.hh"
#include "murat/gui/TEvdCaloNode.hh"
#include "murat/gui/TEvdDetNode.hh"
#include "murat/gui/TEvdManager.hh"

#include "murat/ana/TDetTimeAnaModule.hh"

#include "TRACE/trace.h"

#define TRACE_NAME "TDetTimeAnaModule"

ClassImp(murat::TDetTimeAnaModule)

namespace murat {
//-----------------------------------------------------------------------------
TDetTimeAnaModule::TDetTimeAnaModule(const char* name, const char* title):
  TStnModule(name,title)
{
  TH1::AddDirectory(0);
//-----------------------------------------------------------------------------
// detector numerology
//-----------------------------------------------------------------------------
  fTpm            = TrkPanelMap::Instance();
  fCaloChannelMap = TCaloChannelMap::Instance();
  
  fFrRef          = nullptr;
  fHist           = new Hist_t;
  
  // for now, no division by the disk...
  fCrystals.resize(kNCrystals);
  for (int i=0; i<kNCrystals; i++) {
    crystal_t* cr = &fCrystals[i];
    cr->fCid      = i;
  }
  
  fHitCrystals.clear();

  fListOfTrkParam.reserve(100);
  fListOfTrkParam.resize (100);

  fHistogramsBooked = false;
}

//-----------------------------------------------------------------------------
TDetTimeAnaModule::~TDetTimeAnaModule() {
}

//-----------------------------------------------------------------------------
int TDetTimeAnaModule::BookCalcHistograms(CalcHist_t* Hist, CaloIndex_t* Index, TFolder* Folder) {

  std::string prefix = std::format("run:{:06d} sel:{} disk:{:02d}",fRunNumber,Index->sel,Index->disk);
  std::string name, title;

  name  = "edep";
  title = std::format("{} : edep",prefix);
  fBookHist->HBook1F(Hist->h_edep,name,title,100,0,1000,Folder);   // in MeV

  name  = "dt_tc";
  title = std::format("{} : T(CALC)-T(TC)",prefix);
  fBookHist->HBook1F(Hist->h_dt_tc,name,title,1000,-1000,1000,Folder);   // in ns...

  name  = "dt_crvc";
  title = std::format("{} : T(CALC)-T(CRVC)",prefix);
  fBookHist->HBook1F(Hist->h_dt_crvc,name,title,1000,-1000,1000,Folder);   // in ns...

  name  = "dt_crvc_vs_dt_tc";
  title = std::format("{} : T(CALC)-T(CRVC) vs T(CALC)-T(TC)",prefix);
  fBookHist->HBook2F(Hist->h_dt_crvc_vs_dt_tc,name,title,100,-100,100,100,-100,100,Folder);   // in ns...

  return 0;
}

//-----------------------------------------------------------------------------
int TDetTimeAnaModule::BookCalhHistograms(CalhHist_t* Hist, CaloIndex_t* Index, TFolder* Folder) {

  std::string prefix = std::format("run:{:06d} sel:{} disk:{:02d} crate:{}",
                                   fRunNumber,Index->sel, Index->disk, Index->crate);
  std::string name, title;

  // name  = "ph";
  // title = std::format("{} : ph",prefix);
  // fBookHist->HBook1F(Hist->h_ph,name,title,100,0,1000,Folder);   // in us...



  return 0;
}

//-----------------------------------------------------------------------------
int TDetTimeAnaModule::BookEventHistograms(EventHist_t* Hist, EvtIndex_t* Index, TFolder* Folder) {

  std::string prefix = std::format("run:{:06d} sel:{}",fRunNumber,Index->sel);
  std::string name, title;

  name  = "ntrk";
  title = std::format("{} : N(tracks)",prefix);
  fBookHist->HBook1F(Hist->h_ntrk,name,title,10,0,10,Folder);

  name  = "ncalh";
  title = std::format("{} : N(calo hits)",prefix);
  fBookHist->HBook1F(Hist->h_ncalh,name,title,200,0,1000,Folder);

  name  = "ncalrd";
  title = std::format("{} : N(calo reco digis)",prefix);
  fBookHist->HBook1F(Hist->h_ncalrd,name,title,200,0,1000,Folder);

  name  = "ncalc";
  title = std::format("{} : N(calo clusters)",prefix);
  fBookHist->HBook1F(Hist->h_ncalc,name,title,100,0,100,Folder);

  return 0;
}

//-----------------------------------------------------------------------------
int TDetTimeAnaModule::BookTcHistograms(TcHist_t* Hist, TcIndex_t* Index, TFolder* Folder) {

  std::string prefix = std::format("run:{:06d} sel:{}",fRunNumber,Index->sel);
  std::string name, title;

  name  = "nch";
  title = std::format("{} : nch",prefix);
  fBookHist->HBook1F(Hist->h_nch,name,title,200,0,200,Folder);   // in MeV

  name  = "t0";
  title = std::format("{} : T0, ns",prefix);
  fBookHist->HBook1F(Hist->h_t0,name,title,1000,0,5e6,Folder);   // in MeV

  return 0;
}
//-----------------------------------------------------------------------------
int TDetTimeAnaModule::BookTrkHistograms(TrkHist_t* Hist, TrkIndex_t* Index, TFolder* Folder) {

  std::string prefix = std::format("run:{:06d} sel:{}",fRunNumber,Index->sel);
  std::string name, title;

  name  = "nhits";
  title = std::format("{} : nhits",prefix);
  fBookHist->HBook1F(Hist->h_nhits,name,title,100,0,100,Folder);   // in MeV

  name  = "chi2d";
  title = std::format("{} : chi2/ndod",prefix);
  fBookHist->HBook1F(Hist->h_chi2d,name,title,100,0,20,Folder);   // in ns...

  name  = "t0";
  title = std::format("{} : t0",prefix);
  fBookHist->HBook1F(Hist->h_t0,name,title,500,0,2.5e6,Folder);   // in ns...

  name  = "dxdz";
  title = std::format("{} : dxdz",prefix);
  fBookHist->HBook1F(Hist->h_dxdz,name,title,200,-10,10,Folder);   // in ns...

  name  = "dydz";
  title = std::format("{} : dydz",prefix);
  fBookHist->HBook1F(Hist->h_dydz,name,title,200,-10,10,Folder);   // in ns...

  name  = "dt_tc";
  title = std::format("{} : dt TC",prefix);
  fBookHist->HBook1F(Hist->h_dt_tc,name,title,400,-100,100,Folder);   // in ns...

  for (int k=0; k<2; k++) {
    name  = std::format("dt_calc_{}",k);
    title = std::format("{} : dT = T(TRK)-T(CALC) disk:{}",prefix,k);
    fBookHist->HBook1F(Hist->h_dt_calc[k],name,title,400,-100,100,Folder);   // in ns...

    name  = std::format("dt_calc_vs_z0_{}",k);
    title = std::format("{} : dT = T(TRK)-T(CALC) vs trk_z0 disk:{}",prefix,k);
    fBookHist->HBook2F(Hist->h_dt_calc_vs_z0[k],name,title,200,-2000,2000,400,-100,100,Folder);   // in ns...

    name  = std::format("dt_tc_calc_{}",k);
    title = std::format("{} : dT = T(TC)-T(CALC) disk:{}",prefix,k);
    fBookHist->HBook1F(Hist->h_dt_tc_calc[k],name,title,400,-100,100,Folder);   // in ns...

    name  = std::format("dt_tc_calc_vs_dydz_{}",k);
    title = std::format("{} : dt_tc_calc vs dydz disk:{}",prefix,k);
    fBookHist->HBook2F(Hist->h_dt_tc_calc_vs_dydz[k],name,title,200,-1.0,1.0,200,-50,50,Folder);

    name  = std::format("dt_calc_vs_dydz_{}",k);
    title = std::format("{} : dt_calc vs dydz disk:{}",prefix,k);
    fBookHist->HBook2F(Hist->h_dt_calc_vs_dydz[k],name,title,200,-1,1,400,-100,100,Folder);

    name  = std::format("dx_calc_{}",k);
    title = std::format("{} : dx_calc = x(trk)-x(calc) disk:{}",prefix,k);
    fBookHist->HBook1F(Hist->h_dx_calc[k],name,title,400,-500,500,Folder);   // in ns...

    name  = std::format("dy_calc_{}",k);
    title = std::format("{} : dy_calc = y(trk)-y(calc) disk:{}",prefix,k);
    fBookHist->HBook1F(Hist->h_dy_calc[k],name,title,400,-500,500,Folder);   // in ns...

    name  = std::format("dx_calc_vs_dxdz_{}",k);
    title = std::format("{} : dx_calc vs dxdz disk:{}",prefix,k);
    fBookHist->HBook2F(Hist->h_dx_calc_vs_dxdz[k],name,title,200,-1,1,200,-500,500,Folder);

    name  = std::format("dy_calc_vs_dydz_{}",k);
    title = std::format("{} : dy_calc vs dydz disk:{}",prefix,k);
    fBookHist->HBook2F(Hist->h_dy_calc_vs_dydz[k],name,title,200,-1.0,1.0,200,-500,500,Folder);
  }
  
  name  = "xcrv";
  title = std::format("{} : xcrv",prefix);
  fBookHist->HBook1F(Hist->h_xcrv,name,title,200,-10000,10000,Folder);   // in ns...

  name  = "zcrv";
  title = std::format("{} : zcrv",prefix);
  fBookHist->HBook1F(Hist->h_zcrv,name,title,200,-10000,10000,Folder);   // in ns...

  name  = "dt_crvc";
  title = std::format("{} : dt CRVC",prefix);
  fBookHist->HBook1F(Hist->h_dt_crvc,name,title,400,-100,100,Folder);   // in ns...

  name  = "dx_crvc";
  title = std::format("{} : dx_crvc",prefix);
  fBookHist->HBook1F(Hist->h_dx_crvc,name,title,200,-1000,1000,Folder);   //

  name  = "dz_crvc";
  title = std::format("{} : dx_crvc",prefix);
  fBookHist->HBook1F(Hist->h_dz_crvc,name,title,200,-1000,1000,Folder);   //

  name  = "dx_crvc_vs_dxdy";
  title = std::format("{} : dx_crvc vs dxdy",prefix);
  fBookHist->HBook2F(Hist->h_dx_crvc_vs_dxdy,name,title,100,-2,2,200,-1000,1000,Folder);

  name  = "dz_crvc_vs_dzdy";
  title = std::format("{} : dz_crvc vs dzdy",prefix);
  fBookHist->HBook2F(Hist->h_dz_crvc_vs_dzdy,name,title,100,-2,2,200,-1000,1000,Folder);

  return 0;
}

//-----------------------------------------------------------------------------
int TDetTimeAnaModule::BookHistograms(Hist_t* Hist, TFolder* Folder) {

  // std::string prefix = std::format("");
  // std::string name, title;
//-----------------------------------------------------------------------------
// event histograms
//-----------------------------------------------------------------------------
  int book_event_histset[kNEventHistSets];

  for (int i=0; i<kNEventHistSets; i++) { book_event_histset[i] = 0; }

  book_event_histset[0] = 1;             // all events

  EvtIndex_t evt_index;
  
  for (int i=0; i<kNEventHistSets; i++) {
    if (book_event_histset[i] == 0) continue;
    std::string folder_name = std::format("evt_{:02d}",i);
    TFolder* fol = (TFolder*) Folder->FindObject(folder_name.data());
    if (! fol) fol = Folder->AddFolder(folder_name.data(),folder_name.data());
    Hist->event[i] = new EventHist_t();
    evt_index.sel = i;
    BookEventHistograms(Hist->event[i],&evt_index,fol);
  }


  CaloIndex_t index;

  std::string prefix = std::format("run:{:06d}",fRunNumber);
  std::string name, title;

  name  = "dt_vs_sipmid";
  title = std::format("{} : dt vs SIPM ID",prefix);
  fBookHist->HBook2F(Hist->h_dt_vs_sipmid,name,title,2800,0,2800,1000,-1000,1000,Folder);

  name  = "nsipms_vs_cid";
  title = std::format("{} : nsipms vs crystal ID",prefix);
  fBookHist->HBook2F(Hist->h_nsipms_vs_cid,name,title,1400,0,1400,3,0,3,Folder);

  name  = "dt10_vs_cid";
  title = std::format("{} : sipm T(1)-T(0) vs crystal ID",prefix);
  fBookHist->HBook2F(Hist->h_dt10_vs_cid,name,title,1400,0,1400,100,-10,10,Folder);

  name  = "sipmid";
  title = std::format("{} : Sipm ID",prefix);
  fBookHist->HBook1F(Hist->h_sipmid,name,title,2800,0,2800,Folder);

//-----------------------------------------------------------------------------
// calorimeter hits 
//-----------------------------------------------------------------------------
  int book_calh_histset[kNCalhHistSets];

  for (int i=0; i<kNCalhHistSets; i++) { book_calh_histset[i] = 0; }

  book_calh_histset[0] = 1;             // all

  for (int i=0; i<kNCalhHistSets; i++) {
    if (book_calh_histset[i] == 0) continue;
    std::string folder_name = std::format("calh_{:02d}",i);
    TFolder* fol = (TFolder*) Folder->FindObject(folder_name.data());
    if (! fol) fol = Folder->AddFolder(folder_name.data(),folder_name.data());
    Hist->calh[i] = new CalhHist_t();
    index.sel = i;
    BookCalhHistograms(Hist->calh[i],&index,fol);
  }

//-----------------------------------------------------------------------------
// CALC: calorimeter clusters 
//-----------------------------------------------------------------------------
  int book_calc_histset[kNCalcHistSets];
  for (int i=0; i<kNCalcHistSets; i++) { book_calc_histset[i] = 0; }

  book_calc_histset[0] = 1;             // all
  book_calc_histset[1] = 1;             // all DISK 0
  book_calc_histset[2] = 1;             // all DISK 1
  book_calc_histset[3] = 1;             // |dt_tc| < 30, all 
  book_calc_histset[4] = 1;             // |dt_tc| < 30, DISK 0
  book_calc_histset[5] = 1;             // |dt_tc| < 30, DISK 1
  book_calc_histset[6] = 1;             // |dt_tc| < 30, |dt_crvc| < 30, all
  book_calc_histset[7] = 1;             // |dt_tc| < 30, |dt_crvc| < 30, DISK 0
  book_calc_histset[8] = 1;             // |dt_tc| < 30, |dt_crvc| < 30, DISK 1

  int sel_disk[100];
  sel_disk[0] = -1;
  sel_disk[1] =  0;
  sel_disk[2] =  1;
  sel_disk[3] = -1;
  sel_disk[4] =  0;
  sel_disk[5] =  1;
  sel_disk[6] = -1;
  sel_disk[7] =  0;
  sel_disk[8] =  1;

  for (int i=0; i<kNCalcHistSets; i++) {
    if (book_calc_histset[i] == 0) continue;
    std::string folder_name = std::format("calc_{:02d}",i);
    TFolder* fol = (TFolder*) Folder->FindObject(folder_name.data());
    if (! fol) fol = Folder->AddFolder(folder_name.data(),folder_name.data());
    Hist->calc[i] = new CalcHist_t();
    index.sel  = i;
    index.disk = sel_disk[i];
    BookCalcHistograms(Hist->calc[i],&index,fol);
  }
//-----------------------------------------------------------------------------
// TC: time clusters
//-----------------------------------------------------------------------------
  TcIndex_t tc_index;

  // std::string prefix = std::format("run:{:06d}",fRunNumber);
  int book_tc_histset[kNTcHistSets];

  for (int i=0; i<kNTcHistSets; i++) { book_tc_histset[i] = 0; }

  book_tc_histset[0] = 1;             // all
  
  for (int i=0; i<kNTcHistSets; i++) {
    if (book_tc_histset[i] == 0) continue;
    std::string folder_name = std::format("tc_{:02d}",i);
    TFolder* fol = (TFolder*) Folder->FindObject(folder_name.data());
    if (! fol) fol = Folder->AddFolder(folder_name.data(),folder_name.data());
    Hist->tc[i]   = new TcHist_t();
    tc_index.sel  = i;
    BookTcHistograms(Hist->tc[i],&tc_index,fol);
  }
//-----------------------------------------------------------------------------
// Trk: tracks 
//-----------------------------------------------------------------------------
  TrkIndex_t trk_index;

  // std::string prefix = std::format("run:{:06d}",fRunNumber);
  int book_trk_histset[kNTrkHistSets];

  for (int i=0; i<kNTrkHistSets; i++) { book_trk_histset[i] = 0; }

  book_trk_histset[0] = 1;             // all
  
  book_trk_histset[1] = 1;             // in-time tracks
  // book_trk_histset[2] = 1;             // in-time tracks DISK0
  // book_trk_histset[3] = 1;             // in-time tracks DISK1

  book_trk_histset[4] = 1;             // in-time CAL
  // book_trk_histset[5] = 1;             // in-time CAL DISK0
  // book_trk_histset[6] = 1;             // in-time CAL DISK1

  book_trk_histset[7] = 1;             // in-time trk_nhits>10 CAL
  // book_trk_histset[8] = 1;             // in-time trk_nhits>10 CAL DISK0
  // book_trk_histset[9] = 1;             // in-time trk_nhits>10 CAL DISK1

  book_trk_histset[10] = 1;             // trk_nhits>10
  book_trk_histset[11] = 1;             // trk_nhits>10 in-time CRVC
  
  book_trk_histset[20] = 1;             // nhits>=20
  book_trk_histset[21] = 1;             // nhits>=20, at least one cluster in each disk

  for (int i=0; i<kNTrkHistSets; i++) {
    if (book_trk_histset[i] == 0) continue;
    std::string folder_name = std::format("trk_{:02d}",i);
    TFolder* fol = (TFolder*) Folder->FindObject(folder_name.data());
    if (! fol) fol = Folder->AddFolder(folder_name.data(),folder_name.data());
    Hist->trk[i]   = new TrkHist_t();
    trk_index.sel  = i;
    BookTrkHistograms(Hist->trk[i],&trk_index,fol);
  }

  return 0;
}

//-----------------------------------------------------------------------------
// need to optimize the filling time
//-----------------------------------------------------------------------------
int TDetTimeAnaModule::FillCalcHistograms(CalcHist_t* Hist, TStnCluster* Calc, calc_param_t* Calcp) {
  // filling histograms: plot time differences between
  
  Hist->h_edep->Fill(Calc->Energy());
  Hist->h_dt_tc->Fill(Calcp->dtmin_tc);
  Hist->h_dt_crvc->Fill(Calcp->dtmin_crvc);
  Hist->h_dt_crvc_vs_dt_tc->Fill(Calcp->dtmin_tc,Calcp->dtmin_crvc);

  return 0;
}

//-----------------------------------------------------------------------------
// need to optimize the filling time
//-----------------------------------------------------------------------------
int TDetTimeAnaModule::FillDiskHistograms(DiskHist_t* Hist, TCaloRecoDigi* Calrd) {
  // filling histograms: plot time differences between
  // Hist->h_ph->Fill(Crvp->ph);
  // Hist->h_npes->Fill(Crvp->npes);
  // Hist->h_time->Fill(Crvp->time);
  // Hist->h_feb->Fill(Crvp->feb);
  // Hist->h_ch->Fill(Crvp->ch);
  return 0;
}

  //-----------------------------------------------------------------------------
  int TDetTimeAnaModule::FillEventHistograms(EventHist_t* Hist) {
    Hist->h_ntrk->Fill(fNTrk);
    Hist->h_ncalh->Fill(fNCalh);
    Hist->h_ncalc->Fill(fNCaloClusters);
    Hist->h_ncalrd->Fill(fNCalrd);
    
    return 0;
  }

//-----------------------------------------------------------------------------
int TDetTimeAnaModule::FillTcHistograms(TcHist_t* Hist, TStnTimeCluster* Tc, tc_param_t* Tcp) {
  // filling histograms: plot time differences between
  Hist->h_nch->Fill(Tc->fNComboHits);
  Hist->h_t0->Fill(Tc->fT0);
  return 0;
}

//-----------------------------------------------------------------------------
int TDetTimeAnaModule::FillTrkHistograms(TrkHist_t* Hist, TStrTrack* Trk, trk_param_t* Tp) {
  // filling histograms: plot time differences between
  
  float dxdz = Trk->fNx/Trk->fNz;
  float dydz = Trk->fNy/Trk->fNz;
  
  float dxdy = dxdz/dydz;
  float dzdy = 1./dydz;
  
  Hist->h_nhits->Fill(Trk->fNHits);
  Hist->h_chi2d->Fill(Trk->fChi2/Trk->fNDof);
  Hist->h_t0->Fill(Trk->fT0);
  Hist->h_dt_tc->Fill(Tp->dtmin_tc);

  Hist->h_dxdz->Fill(dxdz);
  Hist->h_dydz->Fill(dydz);

  for (int k=0; k<2; k++) {
    if (Tp->calc[k]) {
      Hist->h_dt_calc[k]->Fill(Tp->min_dt_calc[k]);
      Hist->h_dt_calc_vs_z0[k]->Fill(Trk->fZ0,Tp->min_dt_calc[k]);

      Hist->h_dt_tc_calc[k]->Fill(Tp->min_dt_tc_calc[k]);
      Hist->h_dt_tc_calc_vs_dydz[k]->Fill(dydz,Tp->min_dt_tc_calc[k]);

      Hist->h_dx_calc[k]->Fill(Tp->dx_calc[k]);
      Hist->h_dy_calc[k]->Fill(Tp->dy_calc[k]);

      Hist->h_dx_calc_vs_dxdz[k]->Fill(dxdz,Tp->dx_calc[k]);
      Hist->h_dy_calc_vs_dydz[k]->Fill(dydz,Tp->dy_calc[k]);
      Hist->h_dt_calc_vs_dydz[k]->Fill(dydz,Tp->min_dt_calc[k]);
    }
  }

  Hist->h_xcrv->Fill(Tp->xcrv);
  Hist->h_zcrv->Fill(Tp->zcrv);

  Hist->h_dt_crvc->Fill(Tp->dtmin_crvc);

  if (Tp->crvc) {
    int s_type = Tp->crvc->SectorType();
    if ((s_type == 1) or (s_type == 3)) {
      // EX or T2: long side of bars along X axis, measuring Z
      Hist->h_dz_crvc_vs_dzdy->Fill(dzdy,Tp->dz_crvc);
      Hist->h_dz_crvc->Fill(Tp->dz_crvc);
    }
    else {
      // T1 or M1-M8 : long side of bars along Z axis, the bars tell X
      Hist->h_dx_crvc_vs_dxdy->Fill(dxdy,Tp->dx_crvc);
      Hist->h_dx_crvc->Fill(Tp->dx_crvc);
    }
  }
  
  return 0;
}

//-----------------------------------------------------------------------------
// need to optimize the filling time
//-----------------------------------------------------------------------------
int TDetTimeAnaModule::FillHistograms() {
  // filling histograms: plot time differences between

  FillEventHistograms(fHist->event[0]);
  
  //  Index_t index;
  
  for (int i=0; i<fNCalh; i++) {
    TCaloHit*     calh  = fCaloHitBlock->Hit(i);
    calh_param_t* calhp = &fListOfCalhParam[i];
    fHist->h_nsipms_vs_cid->Fill(calh->Cid(),calh->NSipms());
    fHist->h_dt10_vs_cid->Fill(calh->Cid(),calhp->dt10);
  }
//-----------------------------------------------------------------------------
// double-nested loops start here
//-----------------------------------------------------------------------------
  for (int i1=0; i1<fNCalrd; i1++) {
    TCaloRecoDigi*  calrd = fCaloRecoDigiBlock->CaloRecoDigi(i1);

    // find closest time cluster
    float dtmin = 1.e6;
    for (int i2=0; i2<fNTc; i2++) {
      TStnTimeCluster*  tc = fTcBlock->TimeCluster(i2);
      if (tc->NStrawHits() < 8) continue;

      float dt       = calrd->Time()-tc->T0();
      if (fabs(dt) < dtmin) {
        dtmin = dt;
      }
    }
    
    fHist->h_dt_vs_sipmid->Fill(calrd->SipmID(),dtmin);
    fHist->h_sipmid->Fill(calrd->SipmID());
  }
//-----------------------------------------------------------------------------
// fill cluster histograms
//-----------------------------------------------------------------------------
  int n_good_tc = 0;
  
  for (int i=0; i<fNCaloClusters; i++) {
    TStnCluster* calc        = fCaloClusterBlock->Cluster(i);
    calc_param_t*   calc_par = &fListOfCalcParam[i];
    FillCalcHistograms(fHist->calc[0],calc,calc_par);
    if (calc->DiskID() == 0) FillCalcHistograms(fHist->calc[1],calc,calc_par);
    else                     FillCalcHistograms(fHist->calc[2],calc,calc_par);

    if (fabs(calc_par->dtmin_tc) < 30) {
      FillCalcHistograms(fHist->calc[3],calc,calc_par);
      if (calc->DiskID() == 0) FillCalcHistograms(fHist->calc[4],calc,calc_par);
      else                     FillCalcHistograms(fHist->calc[5],calc,calc_par);

      if (fabs(calc_par->dtmin_crvc) < 30) {
        FillCalcHistograms(fHist->calc[6],calc,calc_par);
        if (calc->DiskID() == 0) FillCalcHistograms(fHist->calc[7],calc,calc_par);
        else                     FillCalcHistograms(fHist->calc[8],calc,calc_par);

        if (calc->Energy() > 20) {
          n_good_tc += 1;
        }
      }
    }
  }
//-----------------------------------------------------------------------------
// fill TC histograms
//-----------------------------------------------------------------------------
  for (int i=0; i<fNTc; i++) {
    TStnTimeCluster* tc  = fTcBlock->TimeCluster(i);
    tc_param_t*      tcp = &fListOfTcParam[i];
    FillTcHistograms(fHist->tc[0],tc,tcp);
  }
//-----------------------------------------------------------------------------
// fill track histograms
//-----------------------------------------------------------------------------
  for (int i=0; i<fNTrk; i++) {
    TStrTrack* trk = fTrackBlock->Track(i);
    trk_param_t* tp = &fListOfTrkParam[i];
    FillTrkHistograms(fHist->trk[0],trk,tp);
    if (tp->intime) {
      FillTrkHistograms(fHist->trk[1],trk,tp);
    }
    
    if (tp->intime_calc) {
      FillTrkHistograms(fHist->trk[4],trk,tp);
    }

    if ((trk->NHits() > 10) and (tp->intime_calc)) {
      FillTrkHistograms(fHist->trk[7],trk,tp);
    }

    if (trk->NHits() > 10) {
                           FillTrkHistograms(fHist->trk[10],trk,tp);
      if (tp->intime_crvc) FillTrkHistograms(fHist->trk[11],trk,tp);
    }    

    if (trk->NHits() >= 20) {
      FillTrkHistograms(fHist->trk[20],trk,tp);
    }    

    if ((fNCcDisk[0] >= 1) and (fNCcDisk[1] >= 1) and (trk->NHits() >= 20)) {
      FillTrkHistograms(fHist->trk[21],trk,tp);
    }    
  }
  
  return 0;
}

//-----------------------------------------------------------------------------
int TDetTimeAnaModule::CalculateMissingTrkParameters() {
//-----------------------------------------------------------------------------
// global positioning constants
// tracker.z0: 22935.0
// tracker.
//-----------------------------------------------------------------------------
    // double crv_off[3] = {    0., -145.0, 0.0 };
      
    // double trk_pos[3] = {-3904., 0., 22935.0 }; // nominal
    // //    double trk_off[3] = {    0., 0., -1171.0 }; // offset to be added
    // double trk_off[3] = {    0., 0.,     0.0 }; // offset to be added

    // double calo_pos[2][3] = {           // nominal
    //   -3904., 0., 23000.0+2383.-64.,        // 25842;
    //   -3904., 0., 23000.0+3517.-64.
    // };
    
    // double calo_off[2][3] = {           // offset to be added
    //   0.    , 0.,     0.,
    //   0.    , 0.,     0.
    // };
//-----------------------------------------------------------------------------
// extra track parameters
//-----------------------------------------------------------------------------
  for (int i1=0; i1<fNTrk; i1++) {
    TStrTrack*  trk = fTrackBlock->Track(i1);
    trk_param_t* tp = &fListOfTrkParam[i1];
//-----------------------------------------------------------------------------
// initialize parameter record
//-----------------------------------------------------------------------------
    tp->dtmin_tc    = 1.e6;
    tp->tc          = nullptr;
    for (int k=0; k<2; k++) {
      float dz          = fDetPos.calo_pos[k][2]+ fDetPos.calo_off[k][2]-(trk->fZ0+ fDetPos.trk_pos[2]+ fDetPos.trk_off[2]);

      tp->min_dt_tc_calc[k] = 1.e6;
      tp->min_dt_calc   [k] = 1.e6;
      float dxdz            = trk->fNx/trk->fNz;
      float dydz            = trk->fNy/trk->fNz;
      tp->x_disk[k]         = trk->fX0  + (fDetPos.trk_pos [0]+ fDetPos.trk_off [0]) + dxdz*dz;
      tp->y_disk[k]         = trk->fY0  + (fDetPos.trk_pos [1]+ fDetPos.trk_off [1]) + dydz*dz;
      tp->path[k]           = dz*sqrt(1+dxdz*dxdz+dydz*dydz);
      if (dydz < 0) {
        tp->t_disk[k]       = trk->fT0+tp->path[k]/2.997e2; // this assumes downstream
      }
      else {
        tp->t_disk[k]       = trk->fT0-tp->path[k]/2.997e2; // this assumes downstream
      }
      tp->calc[k]           = nullptr;
      tp->dx_calc[k]        = 1.e6;
      tp->dy_calc[k]        = 1.e6;
    }

    tp->crvc        = nullptr;
    tp->dtmin_crvc  = 1.e6;
    tp->intime      = 0;
    tp->intime_calc = 0;
    tp->intime_crvc = 0;
    tp->xcrv        = 1.e6;
    tp->zcrv        = 1.e6;
    tp->dx_crvc     = 1.e6;
    tp->dz_crvc     = 1.e6;
//-----------------------------------------------------------------------------    
// find the closest time cluster - should always be there
//-----------------------------------------------------------------------------    
    for (int i2=0; i2<fNTc; i2++) {
      TStnTimeCluster* tc = fTcBlock->TimeCluster(i2);
      float dt = trk->fT0-tc->fT0;
      if (fabs(dt) < fabs(tp->dtmin_tc)) {
        tp->dtmin_tc = dt;
        tp->tc       = tc;
      }
    }
//-----------------------------------------------------------------------------
// determine the closest CRV coincidence
// as the calibration used time clusters, look at the time cluster T0
//-----------------------------------------------------------------------------
    
    for (int i2=0; i2<fNCrvc; i2++) {
      TCrvCoincidenceCluster* crvc = fCrvcBlock->Cluster(i2);
      float dt = tp->tc->T0()-crvc->StartTime();
      if (fabs(dt) < fabs(tp->dtmin_crvc)) {
        tp->dtmin_crvc = dt;
        tp->crvc       = crvc;
      }
    }
    
    if (tp->crvc) {
      if (fabs(tp->dtmin_crvc) <  30) {
        tp->intime_crvc = 1;
      }
//-----------------------------------------------------------------------------
// transform track coordinates to global coordinate system
// constants from Offline/Mu2eG4/geom/geom_common_extracted_v04.txt
//-----------------------------------------------------------------------------
      float y_crvc = tp->crvc->Position()->Y() + fDetPos.crv_off[1];  // -80.;//-4280; // for kicks
      float dy     = y_crvc-trk->fY0;

      float dxdy   = trk->fNx/trk->fNy;
      float dzdy   = trk->fNz/trk->fNy;

      float path   = dy*(1+dxdy*dxdy+dzdy*dzdy);

      tp->xcrv     = trk->fX0+dxdy*dy; // track coordinates at Y_CRVC
      tp->zcrv     = trk->fZ0+dzdy*dy;
      
      // X(CRVC) is defined in the global coordinate system, transform that
      // to the local reference frame of the tracker

      float x_crvc = tp->crvc->Position()->X()-(fDetPos.trk_pos[0]+fDetPos.trk_off[0]);
      tp->dx_crvc  = tp->xcrv-x_crvc;

      float z_crvc = tp->crvc->Position()->Z()-(fDetPos.trk_pos[2]+fDetPos.trk_off[2]);
      tp->dz_crvc  = tp->zcrv-z_crvc;

      tp->dtmin_crvc = trk->fT0-path/2.9979e2-tp->crvc->StartTime();
    }
//-----------------------------------------------------------------------------
// determine the closest in time (not in position yet) calorimeter cluster
//-----------------------------------------------------------------------------
    for (int i2=0; i2<fNCaloClusters; i2++) {
      TStnCluster* calc = fCaloClusterBlock->Cluster(i2);
      int disk = calc->DiskID();

      float dt_tc_calc = tp->tc->T0()-calc->Time();
      float dt_calc    = tp->t_disk[disk]-calc->Time();
      
      if (fabs(dt_calc) < fabs(tp->min_dt_calc[disk])) {
        tp->calc[disk]           = calc;
        tp->min_dt_calc[disk]    = dt_calc;
        tp->min_dt_tc_calc[disk] = dt_tc_calc;
      }
    }
//-----------------------------------------------------------------------------
// track-cluster residuals, for each disk separately
//-----------------------------------------------------------------------------
    for (int disk=0; disk<2; disk++) {
      TStnCluster* cl = tp->calc[disk];
      if (cl) {
     
        float x_cal = cl->fX + (fDetPos.calo_pos[disk][0]+fDetPos.calo_off[disk][0]);
        float y_cal = cl->fY + (fDetPos.calo_pos[disk][1]+fDetPos.calo_off[disk][1]);
      
        tp->dx_calc[disk] = tp->x_disk[disk]-x_cal;
        tp->dy_calc[disk] = tp->y_disk[disk]-y_cal;
      }

      if (fabs(tp->min_dt_calc[disk]) <  30) {
        tp->intime_calc = 1;
      }
    }
    
    if ((fabs(tp->dtmin_tc  ) <  30) and
        ((tp->calc[0] and (tp->calc[0]->Energy() >= 20) and (fabs(tp->min_dt_calc[0]) < 30)) or 
         (tp->calc[1] and (tp->calc[1]->Energy() >= 20) and (fabs(tp->min_dt_calc[1]) <  30))   ) and 
        (fabs(tp->dtmin_crvc) <  30) and
        (trk->fNHits          >= 10)     ) {
      tp->intime = 1;
    }
  }
  
  return 0;
}

//-----------------------------------------------------------------------------
int TDetTimeAnaModule::CalculateMissingParameters() {

  fNCalh10[0] = 0;
  fNCalh10[1] = 0;

  fListOfCalcParam.clear();
  if (fNCaloClusters > 0) fListOfCalcParam.resize(fNCaloClusters);
  
  // fListOfTrkParam.clear();
  // if (fNTrk > 0) fListOfTrkParam.resize(fNTrk);
//-----------------------------------------------------------------------------
// calorimeter hits
// 1. clear hit channels
//-----------------------------------------------------------------------------
  int nhc = fHitCrystals.size();
  for (int i=0; i<nhc; ++i) {
    crystal_t* cr = fHitCrystals[i];
    cr->fHits.clear();
  }
  fHitCrystals.clear();
  fMaxHitsPerCrystal = 0;

  fListOfCalhParam.resize(fNCalh);
  for (int i=0; i<fNCalh; i++) {
    TCaloHit*     calh  = fCaloHitBlock->Hit(i);
    calh_param_t* calhp = &fListOfCalhParam[i];
    calhp->dt10 = 1.e6;

    if (calh->fCid >= kNCrystals) {
      TLOG(TLVL_ERROR) << std::format("hit i:{:4} cid:{}. IGNORE, CONTINUE",i,calh->fCid);
      continue;
    }
    crystal_t* cr   = &fCrystals[calh->fCid];

    cr->fHits.push_back(calh);
    int nh = cr->NHits();
    if (nh == 1) {
      // first hit: add crystal to the list of crystals with hits
      fHitCrystals.push_back(cr);
    }

    if (nh > fMaxHitsPerCrystal) {
      fMaxHitsPerCrystal = nh;
    }

    if (calh->fEDep > 10) {
      int disk = calh->Disk();
      fNCalh10[disk] += 1;
    }

    if (calh->NSipms() == 2) {
      // look for reco digis
      int ind0 = calh->fCrdIndex[0];
      int ind1 = calh->fCrdIndex[1];
      // readout of one of the channels could be missing
      if ((ind0 >=0) and (ind1 >= 0)) { 
        TCaloRecoDigi* crd0 = fCaloRecoDigiBlock->CaloRecoDigi(ind0);
        TCaloRecoDigi* crd1 = fCaloRecoDigiBlock->CaloRecoDigi(ind1);
        calhp->dt10 = crd1->Time()-crd0->Time();
      }
    }
  }
//-----------------------------------------------------------------------------
// extra parameters of the calorimeter clusters
//-----------------------------------------------------------------------------
  fNCcDisk[0] = 0;
  fNCcDisk[1] = 0;
  
  for (int i1=0; i1<fNCaloClusters; i1++) {
    TStnCluster*  calc = fCaloClusterBlock->Cluster(i1);
    fNCcDisk[calc->DiskID()] += 1;

    calc_param_t& calcp = fListOfCalcParam[i1];
//-----------------------------------------------------------------------------
// determine the closest time cluster
//-----------------------------------------------------------------------------
    calcp.dtmin_tc = 1.e6;    calcp.tc       = nullptr;
    // determine the closest time cluster
    for (int i2=0; i2<fNTc; i2++) {
      TStnTimeCluster* tc = fTcBlock->TimeCluster(i2);
      float dt = calc->fTime-tc->fT0;
      if (fabs(dt) < fabs(calcp.dtmin_tc)) {
        calcp.dtmin_tc = dt;
        calcp.tc       = tc;
      }
    }
//-----------------------------------------------------------------------------
// determine the closest CRV coincidence
//-----------------------------------------------------------------------------
    calcp.dtmin_crvc = 1.e6;
    calcp.crvc       = nullptr;

    for (int i2=0; i2<fNCrvc; i2++) {
      TCrvCoincidenceCluster* crvc = fCrvcBlock->Cluster(i2);
      float dt = calc->fTime-crvc->StartTime();
      if (fabs(dt) < fabs(calcp.dtmin_crvc)) {
        calcp.dtmin_crvc = dt;
        calcp.crvc       = crvc;
      }
    }
//------------------------------;-----------------------------------------------
// determine the closest track
//-----------------------------------------------------------------------------
    calcp.dtmin_trk = 1.e6;
    calcp.trk       = nullptr;

    for (int i2=0; i2<fNTrk; i2++) {
      TStrTrack* trk = fTrackBlock->Track(i2);
      
      float dt = calc->fTime-trk->fT0;
      if (fabs(dt) < fabs(calcp.dtmin_trk)) {
        calcp.dtmin_trk = dt;
        calcp.trk       = trk;
      }
    }
  }

//-----------------------------------------------------------------------------
// time clusters
//-----------------------------------------------------------------------------
  fListOfTcParam.resize(fNTc);
  for (int i=0; i<fNTc; i++) {
    tc_param_t* tcp = &fListOfTcParam[i];
    tcp->dt = 1.e6;
  }

//-----------------------------------------------------------------------------
// tracks
//-----------------------------------------------------------------------------
  CalculateMissingTrkParameters();

  return 0;
}

//-----------------------------------------------------------------------------
// register data blocks and book histograms
//-----------------------------------------------------------------------------
int TDetTimeAnaModule::BeginJob() {
//-----------------------------------------------------------------------------
// register data blocks
//-----------------------------------------------------------------------------
  RegisterDataBlock("CaloHitBlock"     ,"TCaloHitBlock"       ,&fCaloHitBlock     );
  RegisterDataBlock("CaloRecoDigiBlock","TCaloRecoDigiBlock"  ,&fCaloRecoDigiBlock);
  RegisterDataBlock("CaloClusterBlock" ,"TStnClusterBlock"    ,&fCaloClusterBlock );
  RegisterDataBlock("CrvcBlock"        ,"TCrvClusterBlock"    ,&fCrvcBlock        );
  RegisterDataBlock("CrvpBlock"        ,"TCrvPulseBlock"      ,&fCrvpBlock        );
  RegisterDataBlock("TimeClusterBlock" ,"TStnTimeClusterBlock",&fTcBlock          );
  RegisterDataBlock("ComboHitBlock"    ,"TComboHitBlock"      ,&fChBlock          );
  RegisterDataBlock("TrackBlock"       ,"TStrTrackBlock"      ,&fTrackBlock       );
 
  return 0;
}


//_____________________________________________________________________________
int TDetTimeAnaModule::BeginRun() {
  fRunNumber = GetHeaderBlock()->RunNumber();
  TStntuple::Init(fRunNumber);
  fTpm->Init(fRunNumber);
//-----------------------------------------------------------------------------
// book histograms at begin run, there will be a flag telling whether we need
// to re-book them for every new run
// don't do that by default
//-----------------------------------------------------------------------------
  // relative positions of subdetectors wrt each other
  int print_level(0);
  fDetPos.GetFromRunDb(fRunNumber,print_level);

  if (not fHistogramsBooked) {
    BookHistograms(fHist,fFolder);
    fHistogramsBooked = true;
  }
  return 0;
}


//-----------------------------------------------------------------------------
// 2026-09-09
//-----------------------------------------------------------------------------
int TDetTimeAnaModule::Event(int IEntry) {

  //  TLorentzVector        mom;

  fTcBlock->GetEntry(IEntry);
  // don't need combohits for the moment
  // fChBlock->GetEntry(IEntry);
  
  fCrvpBlock->GetEntry(IEntry);
  fCrvcBlock->GetEntry(IEntry);
  
  fCaloHitBlock->GetEntry(IEntry);
  fCaloRecoDigiBlock->GetEntry(IEntry);
  fCaloClusterBlock->GetEntry(IEntry);
  
  fTrackBlock->GetEntry(IEntry);
//-----------------------------------------------------------------------------
// assume electron in the first particle, otherwise the logic will need to 
// be changed
//-----------------------------------------------------------------------------
  fNCrvc         = fCrvcBlock->NClusters();
  fNCrvp         = fCrvpBlock->NPulses();

  fNTc           = fTcBlock->NTimeClusters();
  fNTrk          = fTrackBlock->NTracks();

  fNCalrd        = fCaloRecoDigiBlock->NDigis();
  fNCalh         = fCaloHitBlock->NHits();
  fNCaloClusters = fCaloClusterBlock->NClusters();

  CalculateMissingParameters();
  
  FillHistograms();

  Debug();

  return 0;		       
}

//-----------------------------------------------------------------------------
void TDetTimeAnaModule::Debug() {

  if (GetDebugBit(3) == 1) {
    if ((fNCcDisk[0] > 0) and (fNCcDisk[1] > 0)) {
      GetHeaderBlock()->Print(Form("NCcDisk[0]:%2i fNCcDisk[1]:%2i",
                                   fNCcDisk[0],fNCcDisk[1]));
      fCaloClusterBlock->Print();
    }
  }

  if (GetDebugBit(4) == 1) {
    if ((fNCcDisk[0] > 0) and (fNCcDisk[1] > 0)) {
      if (fNTrk >= 1) {
        int nh = fTrackBlock->Track(0)->NHits();
        if (nh >= 20) {
          GetHeaderBlock()->Print(Form("NCcDisk[0]:%2i fNCcDisk[1]:%2i N_trk_hits = %3d",
                                       fNCcDisk[0],fNCcDisk[1],nh));
          fCaloClusterBlock->Print();
        }
      }
    }
  }

  if (GetDebugBit(5) == 1) {
    if (fMaxHitsPerCrystal > 1) {
      int n2plus = 0;
      int n_hit_crystals = fHitCrystals.size();
      for (int i=0; i<n_hit_crystals; i++) {
        crystal_t* cr = fHitCrystals.at(i);
        // figure the number of good hits in the crystal
        int nh = cr->NHits();
        int n_good_hits = 0;
        for (int ih=0; ih<nh; ih++) {
          TCaloHit* calh = cr->Hit(ih);
          if ((calh->fNSipms == 2) and (calh->fEDep > 10.)) {
            n_good_hits += 1;
          }
        }
        if (n_good_hits >= 2) {
          n2plus += 1;
          GetHeaderBlock()->Print(Form("CID:%4i n_good_hits:%2i fNtrk:%d",
                                       cr->Cid(),n_good_hits,fNTrk));
        }
      }
      if (n2plus > 0) {
          fCaloHitBlock->Print();
      }
    }
  }

  // something in the calorimeter
  if (GetDebugBit(6) == 1) {
    if (fNCalh > 0) {
      GetHeaderBlock()->Print(Form("bit_006: fNCalh:%d",fNCalh));
    }
  }

}

//_____________________________________________________________________________
int TDetTimeAnaModule::EndJob() {
  return 0;
}


//-----------------------------------------------------------------------------
// do that for all ROCs and all FEBs
//-----------------------------------------------------------------------------
/*
# roc  feb   fit(crvp.time-tc.t0)  chi2dof
   1    1           530.724         3.004
   1    2           530.498         2.150
*/
int TDetTimeAnaModule::FitCaloTimeOffsets(float TMin, float TMax) {

  TH2F* h2 = fHist->h_dt_vs_sipmid;

  int nch = kNCaloChannels;
  for (int i=0; i<nch; i++) {
    
    std::string hpname = std::format("hpx_{:04d}",i);
    TH1D* hp = h2->ProjectionY(hpname.data(),i+1,i+1);
    fit_result_t* fr = &fFr[i];
    FitHistogram(hp,fr,TMin,TMax,10);
  }
  
  // done fitting, write results

  std::ofstream os("CaloTimeCalib_corr.txt");

  os << std::format("TABLE CalTimeCalib {}\n",fRunNumber);
  os << std::format("# corrections to  CalTimeCalib cid= XXX, to be subtracted \n");
  os << std::format("# sipmid     dT      sigma      chi2 \n");
  
  for (int i=0; i<nch; i++) {
    
    // to do no harm if no fit, dt should be initialized to zero 
    float dt{0}; 
    if (fFr[i].chi2dof > 0) {
      dt = fFr[i].p[1];
    }

    os << std::format("{:5}   {:8.3f}  {:8.3f}  {:8.3f}\n",i,dt,fFr[i].p[2],fFr[i].chi2dof);
  }
  os.close();
  
  return 0;
}

//-----------------------------------------------------------------------------
int TDetTimeAnaModule::PrintTracks() {
  std::cout << std::format(" i      T0         Z0       Nx     Ny    Nz    Chi2D     Xc[0]      Yc[0]      Xc[1]      Yc[1]    DxCal[0]    DyCal[0]    DxCal[1]   DyCal[1]\n");
  for (int i=0; i<fNTrk; i++) {
    TStrTrack*   trk = fTrackBlock->Track(i);
    trk_param_t* tp  = &fListOfTrkParam.at(i);
    std::cout << std::format("{:2d} {:10.3f} {:10.3f} {:6.3f} {:6.3f} {:6.3f} {:7.2f}",
                             i,trk->fT0,trk->fZ0,trk->fNx,trk->fNy,trk->fNz,trk->fChi2/trk->fNDof);
    
    std::cout << std::format(" {:10.3f} {:10.3f} {:10.3f} {:10.3f} {:10.3f} {:10.3f} {:10.3f} {:10.3f}\n",
                             tp->x_disk [0],tp->y_disk [0],tp->x_disk[1],tp->y_disk[1],
                             tp->dx_calc[0],tp->dy_calc[0],tp->dx_calc[1],tp->dy_calc[1]);
  }
  return 0;
}

//-----------------------------------------------------------------------------
  int TDetTimeAnaModule::InitEvd() {
    int rc(0);

    auto vm = TEvdManager::Instance();
    vm->InitGeometry(); // if not initialized
    
    vm->AddDataBlock("HeaderBlock"      ,GetHeaderBlock());
    vm->AddDataBlock("CaloHitBlock"     ,fCaloHitBlock);
    vm->AddDataBlock("CaloRecoDigiBlock",fCaloRecoDigiBlock);
    vm->AddDataBlock("CaloClusterBlock" ,fCaloClusterBlock);
    
    vm->AddDataBlock("CrvpBlock"        ,fCrvpBlock);
    vm->AddDataBlock("CrvcBlock"        ,fCrvcBlock);

    vm->AddDataBlock("TrackBlock"       ,fTrackBlock);
//-----------------------------------------------------------------------------
// calorimeter view
//-----------------------------------------------------------------------------
    TEvdCaloNode* node = new TEvdCaloNode("calo_node");
    TEvdCaloView*    view = new TEvdCaloView("calo_view",TGLViewer::kCameraOrthoXOY);
    view->AddNode(node);
    vm->AddView(view);
//-----------------------------------------------------------------------------
// 3D detector view
//-----------------------------------------------------------------------------
    TEvdDetNode* det_node = new TEvdDetNode("det_node");
    TEvdView*    det_view = new TEvdView   ("det_view",TGLViewer::kCameraPerspXOY);
    det_view->AddNode(det_node);
    vm->AddView(det_view);

    return rc;
  }
  
//-----------------------------------------------------------------------------
  int TDetTimeAnaModule::DisplayEvent() {
    int rc(0);
    auto vm = TEvdManager::Instance();

    vm->DisplayEvent();

    return rc;
  }
  
}
