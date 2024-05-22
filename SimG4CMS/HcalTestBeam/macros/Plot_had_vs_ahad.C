
///////////////////////////////////////////////////////////////////////////////
//
// Analysis script to compare and plot energy distribution for particles vs antiparticles of TB06 data with MC
// Run from a folder where the data files are stored ('CMSSW_10_6_29/test')
//
// TB06Plots.C        Class to run over histograms created by TB06Analysis
//                    within the framewok of CMSSW. 
//
//
///////////////////////////////////////////////////////////////////////////////

#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"

#include <iostream>
#include <string>
#include <vector>
#include "tdrstyle.C"

// results 
const int nn = 2;
std::string rdir[nn] = {"FTFP_BERT_EMM/FTFP_BERT_EMM_","QGSP_FTFP_BERT/QGSP_FTFP_BERT_"}; //,"CMSSW_9_3_ROOT6_X_2017-08-16-2300/FTFP_BERT_EMM_","CMSSW_10_0_ROOT6_X_2017-11-07-2300/FTFP_BERT_EMM_"};
std::string res[nn] = {"Geant4 FTFP_BERT_EMM","Geant4 QGSP_FTFP_BERT"}; //, "Geant4 10.4beta FTFP_BERT_EMM","Geant4 10.3ref11 FTFP_BERT_EMM"};
int col[nn*2] = {2, 3, 2, 3};
int mar[nn*2] = {21, 22, 25, 26};

std::string partsF[8] = {"pi-","p","pi+","kaon+","kaon-","pbar", "n", "nbar"};
std::string partsN[8] = {"#pi^{-}","p","#pi^{+}","K^{+}","K^{-}","#bar{p}", "n", "#bar{n}"};

// x positions strings
std::string tpin[16] = {"2","2.5","3","4","5","6","7","8","9","20","30","50","100","150","200","300"};
std::string tpip[11]  = {"2","dummy","3","4","5","6","7","8","9","20", "30"};
std::string tp[11]   = {"2","3","4","5","6","7","8","9","20","30","350"};
std::string tpbar[9] = {"2","2.5","3","4","5","6","7","8","9"};
std::string tkp[8]   = {"2","3","4","5","6","7","8","9"};
std::string tkn[8]   = {"2.5","3","4","5","6","7","8","9"};

// x positions of the points for pi-, pi+, p, pbar, K+, K-
double ppin[16] = {2,2.5,3,4,5,6,7,8,9,20,30,50,100,150,200,300};
double ppip[11]  = {2,2.5,3,4,5,6,7,8,9,20,30};
double pp[11]   = {2,3,4,5,6,7,8,9,20,30,350};
double ppbar[9] = {2,2.5,3,4,5,6,7,8,9};
double pkp[8]   = {2,3,4,5,6,7,8,9};
double pkn[8]   = {2.5,3,4,5,6,7,8,9};

// y positions of the points for pi-, pi+, p, pbar, K+, K-
double spin[16] = {0.533,0.559,0.577,0.600,0.627,0.652,0.637,0.652,0.674,0.721,0.748,0.775,0.792,0.814,0.821,0.840};
double spip[11]  = {0.581,0,0.602,0.620,0.621,0.647,0.654,0.665,0.673,0.732,0.748};
double sp[11]   = {0.35,0.413,0.444,0.468,0.504,0.517,0.534,0.578,0.64,0.687,0.814};
double spbar[9] = {0.738,0.738,0.73,0.7,0.695,0.69,0.685,0.68,0.675};
double skp[8]   = {0.36,0.475,0.58,0.59,0.63,0.65,0.62,0.635};
double skn[8]   = {0.63,0.44,0.59,0.58,0.61,0.63,0.63,0.66};

// y errors of the points for pi-, pi+, p, pbar, K+, K-
double ww[16]   = {0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.}; //xerrors?
double wss[16]  = {0.007,0.007,0.007,0.007,0.007,0.007,0.007,0.007,0.007,0.007,0.007,0.007,0.007,0.011,0.011,0.011};
double wpbar[9] = {0.07,0.03,0.025,0.02,0.02,0.015,0.015,0.015,0.015};
double wpip[10]  = {0.007,0.007,0.007,0.007,0.01,0.01,0.01,0.01,0.01,0.01};
double wkp[8]   = {0.2,0.13,0.02,0.02,0.02,0.02,0.02,0.02};
double wkn[8]   = {0.1,0.06,0.02,0.02,0.02,0.02,0.02,0.02};

// ?????
double rpin[16] = {0.987,0.987,0.756,0.63,0.546,0.491,0.447,0.421,0.393,0.274,0.236,0.195,0.164,0.151,0.146,0.132};
double rp[11]   = {1.354,0.908,0.776,0.642,0.528,0.483,0.466,0.45,0.304,0.235,0.123};

// ?????
double mpin[16] = {.68,  .5,   .5,   .42,  .375, .36,  .34,  .345, .33,  .328, .326, .323, .33,  .32,  .29,  .26};
double mp[11]   = {.835, .635, .49, 0.438, .39, 0.387,0.375,0.37, 0.3,  0.3,  0.285};

// axis limits
double xmin[8]  = {1, 1, 1, 1, 1, 1, 1, 1};
double xmax[8]  = {350, 400, 30, 11, 11, 15, 350, 350};
double ymin[8]  = {0.5, 0.3, 0.49, 0.145, 0.2, 0.69, 0.5, 0.5};
double ymax[8]  = {1, 1.1, 1, 1.05, 1.05, 1.0, 1, 1};
double rmin[8]  = {0.85, 0.8, 0.8, 0.57, 0.5, 0.7, 0.85, 0.8};
double rmax[8]  = {1.15, 1.23, 1.23, 1.43, 1.5, 1.31, 1.23, 1.23};

TFile* ff[1000];
TLegend* leg[1000];
TGraphErrors* gr[1000];

double vx[16];
double vmean[16];
double vrms[16];
double verr[16];
double rmean[16];
double rrms[16];
double rerr[16];
double rerrr[16];

double hmean[16];
double herr[16];
double hrmean[16];
double hverr[16];
double hrms[16];
double hrrms[16];
double hvrms[16];
double hrerr[16];

double mip[16];
double mipr[16];
double rmip[16];
double rmipr[16];

// double sn = std::sqrt(5000); //number of events? Has to be set up automatically?
// double sq2= std::sqrt(2);


/// ip - particle index in partsF, np = number of points, mom = momenta (x axis), sig = ?, err = x err?, ttt = the string for x axis vals
void PlotMeanTotal(int ip, int np, double* mom, double* sig, double* err, std::string* ttt, double* x1, double* x3,
                    int ip2, int np2, double* mom2, double* sig2, double* err2, std::string* ttt2, double* x12, double* x32)
{
  setTDRStyle();
  std::string tleg = "2006 Test Beam Data (" + partsN[ip] + ")";
  std::string tleg2 = "2006 Test Beam Data (" + partsN[ip2] + ")";
  std::string top_leg = "2006 Test Beam Data (" + partsN[ip] + "; " + partsN[ip2] + ")";
  lumi_13TeV = top_leg;
  extraText = "Private work";
  TH1D *h = tdrHist("h","Response",ymin[ip],ymax[ip]);
  h->GetXaxis()->SetTitle("p_{Beam} (GeV/c)");
  h->GetYaxis()->SetTitle("Mean of E_{Measured}/p_{Beam}");
  //change the x axis limits
  h->GetXaxis()->SetLimits(xmin[ip],xmax[ip]);

  TH1D *hh = tdrHist("h","Ratio",rmin[ip],rmax[ip]);
  hh->GetXaxis()->SetTitle("p_{Beam} (GeV/c)");
  std::string ratio_title = "ratio, */data ("+partsN[ip] + ")";
  hh->GetYaxis()->SetTitle(ratio_title.c_str());
  hh->GetXaxis()->SetLimits(xmin[ip],xmax[ip]);

  TCanvas *pad = tdrDiCanvas("c1",h, hh,0,0);

  TPad* pad1 = new TPad(partsF[ip].c_str(),"pad1",0,0.3,1,1);
  pad->cd(1);
 
  std::string title = "";  
  gPad->SetLogx();

  leg[997] = new TLegend(0.68, 0.18, 0.92, 0.28, "GEANT4 10.3p02");
  leg[997]->SetBorderSize(0); 
  leg[997]->SetMargin(0.1);

  TLegend *leg1 = tdrLeg(0.18,0.90-0.048*6,0.68,0.90);
  leg1->SetTextFont(42);  // Set text font to Helvetica
  leg1->SetTextSize(0.04);  // Reduce text size to 3% of pad height

  // data 1 legend
  gr[ip+800] = new TGraphErrors(np, mom, sig, ww, err);
  gr[ip+800]->Write();
  gr[ip+800]->SetMarkerColor(1);
  gr[ip+800]->SetMarkerStyle(20);
  gr[ip+800]->Draw("P SAME");
  leg1->AddEntry(gr[ip+800],tleg.c_str(),"p");

  // data 2 legend
  gr[ip+900] = new TGraphErrors(np2, mom2, sig2, ww, err2);
  gr[ip+900]->Write();
  gr[ip+900]->SetMarkerColor(1);
  gr[ip+900]->SetMarkerStyle(24);
  gr[ip+900]->Draw("P SAME");
  leg1->AddEntry(gr[ip+900],tleg2.c_str(),"p");

  std::string pl = "Ratio_mean_" + partsF[ip] + "_vs_" + partsF[ip2];
  TFile* file = new TFile((pl+"data.root").c_str(), "RECREATE");
  
  double fact = 1.0;
  for(int i=0; i<nn; ++i) {
    int idx = i*100;
    for(int j=0; j<np; ++j) {
      std::string fname = rdir[i] + partsF[ip] + "_RR_" + ttt[j] + "gev.root";
      ff[idx+j] = new TFile(fname.c_str());
      if(!ff[idx+j]) continue;
      TH1F* h1 = (TH1F*)ff[idx+j]->Get("testbeam/edepN");
      if(!h1) {
        cout << "Error open testbeam/edepN for i= " << i << " j= " << j << endl; 
	continue;
      }
      vx[j] = mom[j]*fact;
      vmean[j]= h1->GetMean();      
      vrms[j] = h1->GetRMS();
      double sn = std::sqrt(h1->GetEntries());      
      verr[j] = vrms[j]/sn;
      rmean[j]= vmean[j]/sig[j];
      double w1 = verr[j]/vmean[j];
      double w2 = err[j]/sig[j];
      rerr[j] = rmean[j]*std::sqrt(w1*w1 + w2*w2);
      if(ip <= 1) {
	vrms[j] /= vmean[j];      
	verr[j] /= vmean[j];      
	rrms[j]= vrms[j]/x1[j];
	w1 = verr[j]/vrms[j];
        w2 = err[j]/x1[j];
	      rerrr[j] = rrms[j]*std::sqrt(2*w1*w1 + w2*w2);

	TH1F* h3 = (TH1F*)ff[idx+j]->Get("testbeam/edecS");
	if(!h3) {
	  cout << "Error open testbeam/edecS for i= " << i << " j= " << j << endl; 
	  continue;
	}
        double tot = h3->GetEntries();
        double ecal = 0.0;
        for(int k=1; k<=28; ++k) {
          ecal += h3->GetBinContent(k);
          // cout << "k = " << k << ".  ecal = " << ecal << endl;
	}
        cout << "=== Sum: ecal= " << ecal << "  tot= " << tot << "  " << ttt[j] << " GeV/c" << endl;
        mip[j] = ecal/tot;
        mipr[j] = sqrt(ecal)/tot;
        rmip[j] = mip[j]/x3[j];        
	w1 = mipr[j]/mip[j];
	w2 = err[j]/x3[j];
	rmipr[j] = rmip[j]*std::sqrt(w1*w1 + w2*w2);
      }
      cout << "=== i= " << i << " j = " << j << " vx = " << vx[j] << "  vmean= " << vmean[j] << "  ww[j] " << ww[j] << endl;
      if ((ip == 3) && (i==0)){
        cout << "j = " << j << "  vx = " << vx[j] << "  rmean = " << rmean[j] << "  rerr = " << rerr[j] << endl;
    }
    }

    cout << "=== np = " << np << "  vx = " << vx[5] << " vmean = " << vmean[5] << " ww = " << ww[5]  << endl;
    cout << "idx = " << idx << endl;
    gr[idx] = new TGraphErrors(np, vx, vmean, ww, verr);
    // leg1->AddEntry(gr[idx],tleg.c_str(),"p");
    gr[idx+1] = new TGraphErrors(np, vx, rmean, ww, rerr);
    // leg1->AddEntry(gr[idx],tleg2.c_str(),"p");
    file->cd();
    gr[idx]->Write();
    gr[idx+1]->Write();
    // gr[idx]->Write();
    // gr[idx+1]->Write();
    if(ip <= 1) {
      gr[idx+2] = new TGraphErrors(np, vx, vrms, ww, verr);
      gr[idx+3] = new TGraphErrors(np, vx, rrms, ww, rerrr);
      // leg1->AddEntry(gr[idx+2], ,"p");
      file->cd();
      gr[idx+2]->Write();
      gr[idx+3]->Write();
      gr[idx+2]->SetMarkerColor(col[i]);
      gr[idx+2]->SetMarkerStyle(mar[i]);
      gr[idx+3]->SetMarkerColor(col[i]);
      gr[idx+3]->SetMarkerStyle(mar[i]);
      gr[idx+6] = new TGraphErrors(np, vx, mip, ww, mipr);
      gr[idx+7] = new TGraphErrors(np, vx, rmip, ww, rmipr);
      file->cd();
      gr[idx+6]->Write();
      gr[idx+7]->Write();
      gr[idx+6]->SetMarkerColor(col[i]);
      gr[idx+6]->SetMarkerStyle(mar[i]);
      gr[idx+7]->SetMarkerColor(col[i]);
      gr[idx+7]->SetMarkerStyle(mar[i]);
    }
    gr[idx]->SetMarkerColor(col[i]);
    gr[idx]->SetMarkerStyle(mar[i]);
    gr[idx]->Draw("P SAME");
    std::string leg_GEANT1 = res[i]+"(" + partsN[ip] + ")";
    // leg1->AddEntry(gr[idx],leg_GEANT1.c_str(),"p");
    gr[idx+1]->SetMarkerColor(col[i]);
    gr[idx+1]->SetMarkerStyle(mar[i]);
    fact *= 1.02;
  }

  for(int i=0; i<nn; ++i) {
    int idx = i*100+200;
    for(int j=0; j<np2; ++j) {
      // cout << "i = " << i << ", rdir[1] = " << rdir[i] << endl;
      std::string fname = rdir[i] + partsF[ip2] + "_RR_" + ttt2[j] + "gev.root";
      ff[idx+j] = new TFile(fname.c_str());
      if(!ff[idx+j]) continue;
      TH1F* h1 = (TH1F*)ff[idx+j]->Get("testbeam/edepN");
      if(!h1) {
        cout << "Error open testbeam/edepN for i= " << i << " j= " << j << endl; 
	continue;
      }
      vx[j] = mom2[j]*fact;
      vmean[j]= h1->GetMean();      
      vrms[j] = h1->GetRMS();
      double sn = std::sqrt(h1->GetEntries());      
      verr[j] = vrms[j]/sn;
      rmean[j]= vmean[j]/sig[j];
      double w1 = verr[j]/vmean[j];
      double w2 = err2[j]/sig[j];
      rerr[j] = rmean[j]*std::sqrt(w1*w1 + w2*w2);

      if(ip2 <= 1) {
        vrms[j] /= vmean[j];      
        verr[j] /= vmean[j];      
        rrms[j]= vrms[j]/x12[j];
        w1 = verr[j]/vrms[j];
        w2 = err2[j]/x12[j];
	      // rerrr[j] = rrms[j]*std::sqrt(2*w1*w1 + w2*w2);

        TH1F* h3 = (TH1F*)ff[idx+j]->Get("testbeam/edecS");
        if(!h3) {
          cout << "Error open testbeam/edecS for i= " << i << " j= " << j << endl; 
          continue;
        }
        double tot = h3->GetEntries();
        double ecal = 0.0;
        for(int k=1; k<=28; ++k) {
          ecal += h3->GetBinContent(k);
          // cout << "k = " << k << ".  ecal = " << ecal << endl;
	}
        cout << "=== Sum: ecal= " << ecal << "  tot= " << tot << "  " << ttt2[j] << " GeV/c" << endl;
        mip[j] = ecal/tot;
        mipr[j] = sqrt(ecal)/tot;
        // rmip[j] = mip[j]/x32[j];        
	// w1 = mipr[j]/mip[j];
	// w2 = err2[j]/x32[j];
	// rmipr[j] = rmip[j]*std::sqrt(w1*w1 + w2*w2);
      }
      cout << "=== i= " << i << " j = " << j << " vx = " << vx[j] << "  vmean= " << vmean[j] << "  ww[j] " << ww[j] << endl;
    }

    cout << "=== np2 = " << np2 << "  vx = " << vx[5] << " vmean = " << vmean[5] << " ww = " << ww[5]  << endl;
    cout << "idx = " << idx << endl;
    file->cd();
    gr[idx] = new TGraphErrors(np2, vx, vmean, ww, verr);
    gr[idx+1] = new TGraphErrors(np2, vx, rmean, ww, rerr);
    gr[idx]->Write();
    gr[idx+1]->Write();
    if(ip2 <= 1) {
      file->cd();
      gr[idx+2] = new TGraphErrors(np2, vx, vrms, ww, verr);
      // gr[idx+3] = new TGraphErrors(np2, vx, rrms, ww, rerrr);
      gr[idx+2]->Write();
      gr[idx+3]->Write();
      gr[idx+2]->SetMarkerColor(col[i+2]);
      gr[idx+2]->SetMarkerStyle(mar[i+2]);
      gr[idx+3]->SetMarkerColor(col[i+2]);
      gr[idx+3]->SetMarkerStyle(mar[i+2]);
      gr[idx+6] = new TGraphErrors(np2, vx, mip, ww, mipr);
      // gr[idx+7] = new TGraphErrors(np2, vx, rmip, ww, rmipr);
      file->cd();
      gr[idx+6]->Write();
      // gr[idx+7]->Write();
      gr[idx+6]->SetMarkerColor(col[i+2]);
      gr[idx+6]->SetMarkerStyle(mar[i+2]);
      // gr[idx+7]->SetMarkerColor(col[i+2]);
      // gr[idx+7]->SetMarkerStyle(mar[i+2]);
    }
    gr[idx]->SetMarkerColor(col[i+2]);
    gr[idx]->SetMarkerStyle(mar[i+2]);
    gr[idx]->Draw("P SAME");
    std::string leg_GEANT2 = res[i]+"(" + partsN[ip2] + ")";
    // leg1->AddEntry(gr[idx],leg_GEANT2.c_str(),"p");
    gr[idx+1]->SetMarkerColor(col[i+2]);
    gr[idx+1]->SetMarkerStyle(mar[i+2]);
    fact *= 1.02;
  }

  std::string leg_GEANT2 = res[0]+"(" + partsN[ip] + ")";
  leg1->AddEntry(gr[0],leg_GEANT2.c_str(),"p");
  leg_GEANT2 = res[0]+"(" + partsN[ip2] + ")";
  leg1->AddEntry(gr[200],leg_GEANT2.c_str(),"p");
  leg_GEANT2 = res[1]+"(" + partsN[ip] + ")";
  leg1->AddEntry(gr[100],leg_GEANT2.c_str(),"p");
  leg_GEANT2 = res[1]+"(" + partsN[ip2] + ")";
  leg1->AddEntry(gr[300],leg_GEANT2.c_str(),"p");


  leg1->Draw("SAME");
  leg[997]->Draw("SAME");
  pad->Update(); 
  pad->Modified();

  pad->cd(2);

  gPad->SetLogx();

  TLine *line = new TLine(xmin[ip],1.0,xmax[ip],1.0);
  line->SetLineStyle(2); 
  //line->SetLineWidth(1.5);
  line->SetLineColor(kBlack); 
  line->Draw("SAME");

  // ratio Plots
  for(int j=0; j<np2; ++j) {
    rmean[j]= sig2[j]/sig[j];
    double w1 = err2[j]/sig2[j];
    double w2 = err[j]/sig[j];
    rerr[j] = rmean[j]*std::sqrt(w1*w1 + w2*w2);
    gr[500] = new TGraphErrors(np2, vx, rmean, ww, rerr);
    gr[500]->SetMarkerColor(12);
    gr[500]->SetMarkerStyle(24);

  }


  for(int i=0; i<nn*2; ++i) {
    int idx = i*100;
    gr[idx+1]->Draw("P SAME");
  }
  gr[500]->Draw("P SAME");


  hh->GetYaxis()->SetNdivisions(5, 5, 0, kTRUE);

  pad->Update();
  pad->Modified();
  // std::string pl = "Ratio_mean_" + partsF[ip] + "_vs_" + partsF[ip2];
  pad->SaveAs((pl+".png").c_str());
  pad->SaveAs((pl+".pdf").c_str()), "pdf";
  pad->SaveAs((pl+".root").c_str());

  // // store all the gr in a file
  // for(int i=0; i<nn*2; ++i) {
  //   int idx = i*100;
  //   gr[idx]->Write();
  //   gr[idx+1]->Write();
  //   if(ip <= 1) {
  //     gr[idx+2]->Write();
  //     gr[idx+3]->Write();
  //     gr[idx+6]->Write();
  //     gr[idx+7]->Write();
  //   }
  // }
  file->Close();
  delete pad;
}

void Plot_had_vs_ahad()
{

  PlotMeanTotal(0, 16, ppin, spin, wss, tpin, rpin, mpin, 2, 10, ppip, spip, wpip, tpip, ww, ww);
  PlotMeanTotal(1, 11, pp, sp, wss, tp, rp, mp, 5, 9, ppbar, spbar, wpbar, tpbar, ww, ww);

  PlotMeanTotal(3, 8, pkp, skp, wkp, tkp, ww, ww, 4, 8, pkn, skn, wkn, tkn, ww, ww);
  PlotMeanTotal(6, 15, ppin, ww, wss, tpin, ww, ww, 7, 15, ppin, ww, wss, tpin, ww, ww);
}

// void PlotMeanTotal(int ip, int np, double* mom, double* sig, double* err, std::string* ttt, double* x1, double* x3,
//                     int ip2, int np2, double* mom2, double* sig2, double* err2, std::string* ttt2, double* x12, double* x32)

