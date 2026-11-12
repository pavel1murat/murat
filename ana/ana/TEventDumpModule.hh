///////////////////////////////////////////////////////////////////////////////
//
///////////////////////////////////////////////////////////////////////////////
#ifndef __murat_ana_TEventDumpModule_hh__
#define __murat_ana_TEventDumpModule_hh__

#include "TH1.h"
#include "TH2.h"
#include "TProfile.h"

#include "Stntuple/loop/TStnModule.hh"

#include "Stntuple/obj/TStrawDigiBlock.hh"
#include "Stntuple/obj/TStrawHitBlock.hh"
#include "Stntuple/obj/TComboHitBlock.hh"

#include "Stntuple/obj/TCaloDigiBlock.hh"
#include "Stntuple/obj/TCaloHitBlock.hh"
#include "Stntuple/obj/TCaloRecoDigiBlock.hh"
#include "Stntuple/obj/TStnClusterBlock.hh"

#include "Stntuple/obj/TCrvDigiBlock.hh"
#include "Stntuple/obj/TCrvClusterBlock.hh"
#include "Stntuple/obj/TCrvPulseBlock.hh"

#include "Stntuple/obj/TStnTimeClusterBlock.hh"
#include "Stntuple/obj/TStrTrackBlock.hh"

#include "Stntuple/geom/TCrvChannelMap.hh"
#include "Stntuple/geom/TCaloChannelMap.hh"
#include "Stntuple/geom/TrkPanelMap.hh"

// subdetector-level alignment table
#include "murat/alg/DetPos_t.hh"

namespace murat {
class TEventDumpModule: public TStnModule {
  
public:
  
  enum {
    kNStations         = 18,
    kNPlanes           = 36,
    kNPanelsPerStation = 12,
    kNPanels           = 216,
    kNCrystals         = 674*2,
    kNCaloChannels     = kNCrystals*2,   // calorimeter
  };


  enum {
    kNEventHistSets      = 100,
    kNCrvdHistSets       = 100,
    kNCrvcHistSets       = 100,
    kNCrvpHistSets       = 100,
    kNRocHistSets        =  20,
    kNCalhHistSets       = 100,
    kNCalcHistSets       = 100,
    kNTrkHistSets        = 100,
  };
//-----------------------------------------------------------------------------
// indices
//-----------------------------------------------------------------------------
  struct TrkIndex_t {
    int sel;
    int slot;                 // 0-17
    int plane;                // offline
    int panel;                // offline
    int pnl12;                // panel index within the station (0-11)
    int mnid;
    int ch;
  };
  
  struct CrvIndex_t {
    int sel  {-1};
    int sbid {-1};
    int sipm {-1};
    int och  {-1};                           // offline channel - 4*sbid+sipm
    int roc  {-1};                           // 1-18 ??? 
    int feb  {-1};                           // 1-24 in offline domain
    int ch   {-1};                           // channel within the FEB (0-63)
  };
  
  struct CaloIndex_t {
    int sel   {-1};
    int crate {-1};
    int disk  {-1};
    int cid   {-1};                   //
  };
  
  struct calc_param_t {
    float                     dtmin_tc;           // from the closest TC
    TStnTimeCluster*          tc;
    float                     dtmin_crvc;     // from the closest CRVC
    TCrvCoincidenceCluster*   crvc;
    float                     dtmin_trk;                // from the closest track
    TStrTrack*                trk;                      // closest track
  };
                                                  // for now, a placeholder
  struct trk_param_t {
    int                       intime;
    int                       intime_calc;
    int                       intime_crvc;
    float                     dtmin_tc;           // from the closest TC
    float                     x_disk[2];
    float                     y_disk[2];
    TStnCluster*              calc[2];            // closest, for each disk
    float                     dtmin_calc[2];      // from the closest CALC
    float                     dx_calc[2];
    float                     dy_calc[2];
    TStnTimeCluster*          tc;
    float                     dtmin_crvc;         // from the closest CRVC
    TCrvCoincidenceCluster*   crvc;
    float                     dxdz;
    float                     dydz;
    float                     xcrv;
    float                     zcrv;
    float                     dx_crvc;
    float                     dz_crvc;
  };

  struct tc_par_t {
    int min_plane{-1};                    // most upstream plane with hits
    int max_plane{-1};                    // most downstream plane with hits
    int nplanes  {-1};                    // number of planes with hits
    int npanels  {-1};                    // number of panels with hits
    int n_hits_pln[kNPlanes]{};           // number of hits per plane
    int n_hits_pnl[kNPanels]{};           // number of hits per panel
  };

  struct crystal_t {
    int fCid;
    std::vector<TCaloHit*> fHits;
    
    int       Cid     () { return fCid; }
    int       NHits   () { return (int) fHits.size(); }
    TCaloHit* Hit(int i) { return fHits[i]; }
  };
                                        // a boilerplate for hit bookkeeping

  std::vector<crystal_t>  fCrystals;
  std::vector<crystal_t*> fHitCrystals;
  int                     fMaxHitsPerCrystal;
//-----------------------------------------------------------------------------
// histogram structures
//-----------------------------------------------------------------------------
  struct CalhHist_t {
    TH1F* h_dt;
  };

  struct ChannelHist_t {
    TH1F* h_ch;
    TH1F* h_dt;
  };

  struct CalcHist_t {
    TH1F*         h_edep;
    TH1F*         h_dt_tc;
    TH1F*         h_dt_crvc;
    TH2F*         h_dt_crvc_vs_dt_tc;
  };

  struct TrkHist_t {
    TH1F*         h_nhits;
    TH1F*         h_chi2d;
    TH1F*         h_t0;
    TH1F*         h_dxdz;
    TH1F*         h_dydz;

    TH1F*         h_dt_tc;
    
    TH1F*         h_dt_calc[2];
    TH1F*         h_dx_calc[2];
    TH1F*         h_dy_calc[2];
    TH2F*         h_dx_calc_vs_dxdz[2];
    TH2F*         h_dy_calc_vs_dydz[2];
    
    TH1F*         h_xcrv;
    TH1F*         h_zcrv;
    TH1F*         h_dt_crvc;
    TH1F*         h_dx_crvc;
    TH1F*         h_dz_crvc;
    TH2F*         h_dx_crvc_vs_dxdy;
    TH2F*         h_dz_crvc_vs_dzdy;
  };

  struct DiskHist_t {
    // BoardHist_t*  board[30];
    TH1F*         h_ch;
    TH2F*         h_board_vs_dt;
  };

  struct Hist_t {
    DiskHist_t* disk[2];                // 2 disks
    TH2F*       h_dt_vs_sipmid;
    TH2F*       h_nsipms_vs_cid;
    TH1F*       h_sipmid;               // occupancy offline channel
    TH2F*       h_n2_vs_n1;
    TH1F*       h_ntrk[2];
    CalhHist_t* calh   [kNCalhHistSets];
    CalcHist_t* calc   [kNCalcHistSets];
    TrkHist_t*  trk    [kNTrkHistSets ];
  };

//-----------------------------------------------------------------------------
//  data members
//-----------------------------------------------------------------------------
public:
					// pointers to the data blocks used
  TCaloDigiBlock*           fCaloDigiBlock;
  TCaloRecoDigiBlock*       fCaloRecoDigiBlock;
  TCaloHitBlock*            fCaloHitBlock;
  TStnClusterBlock*         fCaloClusterBlock;
  
  TCrvDigiBlock*            fCrvdBlock;
  TCrvPulseBlock*           fCrvpBlock;
  TCrvClusterBlock*         fCrvcBlock;

  TStrawDigiBlock*          fSdBlock;
  TStrawHitBlock*           fShBlock;
  TComboHitBlock*           fChBlock;
  TStnTimeClusterBlock*     fTcBlock;
  TStrTrackBlock*           fTrackBlock;

  TrkPanelMap*              fTpm;
  TCaloChannelMap*          fCaloChannelMap;
  TCrvChannelMap*           fCrvChannelMap;
  
  int                       fRunNumber;

  int                       fMaxEvent;   // for X-axis truncation
  int                       fNEvents;
 					
  Hist_t*                   fHist;       // histograms to be filled

  int                       fNCalh10[2]; // N(hits above 10 MeV)

  int                       fNSd;
  int                       fNSh;
  int                       fNCh;
  int                       fNTc;
  int                       fNTrk;

  int                       fNCald;
  int                       fNCalrd;
  int                       fNCalh;
  int                       fNCaloClusters;

  int                       fNCrvc;
  int                       fNCrvp;
  int                       fNCrvd;

  int                       fNCcDisk[2];

  std::vector<calc_param_t> fListOfCalcParam;
  std::vector<trk_param_t>  fListOfTrkParam;
  std::vector<tc_par_t>     fListOfTcParam;

  fit_result_t              fFr[kNCaloChannels];
  fit_result_t*             fFrRef;

  DetPos_t                  fDetPos;
//-----------------------------------------------------------------------------
//  functions
//-----------------------------------------------------------------------------
public:
  TEventDumpModule(const char* name="EventDump", const char* title="Event Dump");
  ~TEventDumpModule();
//-----------------------------------------------------------------------------
// accessors
//-----------------------------------------------------------------------------
  // void     SetPdgCode    (int Code ) { fPdgCode     = Code ; }
  // void     SetProcessCode(int Code ) { fProcessCode = Code ; }
  //  void     SetUseAllPulses(int Flag) { fUseAllPulses = Flag; }
//-----------------------------------------------------------------------------
// overloaded methods of TStnModule
//-----------------------------------------------------------------------------
  virtual int     BeginJob()           override;
  virtual int     BeginRun()           override;
  virtual int     Event   (int ientry) override;
  virtual int     EndJob  ()           override;
//-----------------------------------------------------------------------------
// other methods
//-----------------------------------------------------------------------------
  int              BookCalcHistograms (CalcHist_t*   Hist, CaloIndex_t* Index, TFolder* Folder);
  int              BookCalhHistograms (CalhHist_t*   Hist, CaloIndex_t* Index, TFolder* Folder);
  int              BookDiskHistograms (DiskHist_t*   Hist, CaloIndex_t* Index, TFolder* Folder);
  int              BookTrkHistograms  (TrkHist_t*    Hist, TrkIndex_t*  Index, TFolder* Folder);
  int              BookHistograms     (Hist_t*       Hist, TFolder*     Folder);

  int              CalculateMissingTcParameters();

  int              FillCalcHistograms (CalcHist_t* Hist, TStnCluster*   Calc, calc_param_t* Cp);
  int              FillDiskHistograms (DiskHist_t* Hist, TCaloRecoDigi* Calrd);
  int              FillTrkHistograms  (TrkHist_t*  Hist, TStrTrack*     Trk , trk_param_t* Tp);
  int              FillHistograms     ();

  void             Debug();
  int              DisplayEvent();
 
  int              InitEvd();

  int              PrintTimeClusters();
  int              PrintTracks();

  ClassDefOverride(murat::TEventDumpModule,0)
};
}
#endif
