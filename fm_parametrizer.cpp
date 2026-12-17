#include "TGraphErrors.h"
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TF1.h>
#include <TEfficiency.h>
#include <TParameter.h>
#include <TROOT.h>
#include "Utils.hpp"


void fm_parametrizer(){
  gROOT->SetBatch(kTRUE);
  // --- CONFIGS ---------------------------------------------------------------
  MLLConfigs mll_conf = load_ana_config("./configs/ana_config.json");
  std::string sample_config_file = mll_conf.sample_config_file;
  
  SampleConfigs sample_conf = load_sample_config("./configs/"+sample_config_file);
  std::string input_dir       = sample_conf.input_dir;
  std::string geom_identifier = sample_conf.geom_identifier;
  double fit_trend_low        = sample_conf.fit_trend_low;
  double fit_trend_up         = sample_conf.fit_trend_up;
  
  // --- INPUTS ---------------------------------------------------------------
  TFile* distribution_file = TFile::Open((input_dir+"MLL_Distributions_"+geom_identifier+".root").c_str(), "READ");
  TH2D* h2_exp_reco        = static_cast<TH2D*>(distribution_file->Get("h2_exp_reco"));
  TEfficiency* he_hit_prob = static_cast<TEfficiency*>(distribution_file->Get("he_hit_prob"));
 

  // --- FIT ------------------------------------------------------------------
  // Create and fit the reco|expected distributions ---------------------------
  TF1* f_RecoExpDistr = new TF1("f_RecoExpDistr", "ROOT::Math::lognormal_pdf(x,[0],[1])", 0, 2000);
  f_RecoExpDistr->SetParNames("log(m)", "#sigma");
  f_RecoExpDistr->SetNpx(3000);

  std::vector<double> par1s, par2s, exp_phs;
  std::vector<double> err_par1, err_par2, err_exp_phs;
  
  TFile* out_file = TFile::Open((input_dir+"MLL_Parametrizer_"+geom_identifier+".root").c_str(), "RECREATE");
  out_file->mkdir("projections");
  out_file->cd("projections");
  
  for(int idx_y=1; idx_y<=h2_exp_reco->GetNbinsY(); idx_y++){
    double exp_ph = h2_exp_reco->GetYaxis()->GetBinCenter(idx_y);
    std::cout << idx_y << "/" << h2_exp_reco->GetNbinsY() << "\r" << std::flush;
    TH1D* h1_proj = h2_exp_reco->ProjectionX("h1_proj", idx_y, idx_y, "e");
    double h1_proj_integral = h1_proj->Integral();
    
    if(h1_proj_integral > 0.){
      h1_proj->Scale(1./(h1_proj_integral), "width");
      
      double mean   = h1_proj->GetBinCenter(h1_proj->GetMaximumBin());
      double stddev = h1_proj->GetStdDev();

      f_RecoExpDistr->SetParameters(log(mean), 0.35);
      f_RecoExpDistr->SetParLimits(0, log(mean-1*stddev), log(mean+1*stddev));
      f_RecoExpDistr->SetParLimits(1, 0.1, 1.2);

      TFitResultPtr fit_res = nullptr;
      if (h1_proj->GetEntries() > 400) fit_res = h1_proj->Fit(f_RecoExpDistr, "Q", "", std::max(0.,mean-5*stddev), mean+5*stddev);
      h1_proj->SetName(Form("h1_proj_%ip%i_pe", (int)h2_exp_reco->GetYaxis()->GetBinCenter(idx_y), (int)(h2_exp_reco->GetYaxis()->GetBinCenter(idx_y)*10)%10));
      h1_proj->Write();

      for(int idx_x=1; idx_x<=h2_exp_reco->GetNbinsX(); idx_x++){
        h2_exp_reco->SetBinContent(idx_x, idx_y, h1_proj->GetBinContent(idx_x));
      } 

      
      // if (reco > 400) break; // Stop if reco is greater than 40
      if (exp_ph > 0 && h1_proj->GetEntries() > 400 && fit_res==0){
        exp_phs.push_back(exp_ph);                        err_exp_phs.push_back(0);
        par1s.push_back(f_RecoExpDistr->GetParameter(0)); err_par1.push_back(f_RecoExpDistr->GetParError(0));
        par2s.push_back(f_RecoExpDistr->GetParameter(1)); err_par2.push_back(f_RecoExpDistr->GetParError(1));
      }
    }
  } // handle h2_exp_reco and fit lognormal_pdf


  // --- TGRAPHS --------------------------------------------------------------
  TGraphErrors* g_par1 = new TGraphErrors(par1s.size(), &exp_phs[0], &par1s[0], &err_exp_phs[0], &err_par1[0]);
  g_par1->SetName("g_par1");

  TGraphErrors* g_par2 = new TGraphErrors(par2s.size(), &exp_phs[0], &par2s[0], &err_exp_phs[0], &err_par2[0]);
  g_par2->SetName("g_par2");
  
  // Fit the parameter trends -------------------------------------------------
  g_par1->SetTitle("log(MPV) vs Expected Photons;#Expected Photons;log(MPV)");
  TF1* f_par1_trend = new TF1("f_par1_trend", "[0]+[1]*log(x)", 0., 2000);
  f_par1_trend->SetParNames("C","A","x_{0}");
  f_par1_trend->SetParameters(-0.5,1.2,1.0);
  f_par1_trend->SetParLimits(1, 0.2, 2.0);

  g_par2->SetTitle("#sigma vs Expected Photons;#Expected Photons;#sigma");
  TF1* f_par2_trend = new TF1("f_par2_trend", "[0]+[1]*exp([2]*x)", 0., 2000);
  f_par2_trend->SetParNames("C","A","#lambda");
  f_par2_trend->SetParameters(g_par2->Eval(fit_trend_up), 0.5, -0.03);
  f_par2_trend->SetParLimits(0, g_par2->Eval(fit_trend_up)*0.7, g_par2->Eval(fit_trend_up)*1.5);
  f_par1_trend->SetNpx(3000); f_par2_trend->SetNpx(3000);
  g_par1->Fit(f_par1_trend, "", "", fit_trend_low, fit_trend_up); 
  g_par2->Fit(f_par2_trend, "", "", fit_trend_low, fit_trend_up);


  out_file->cd();
  he_hit_prob->Write();
  h2_exp_reco->Write();
  f_RecoExpDistr->SetParameters(f_par1_trend->Eval(20.), f_par2_trend->Eval(20.));
  f_RecoExpDistr->Write();
  f_par1_trend->Write();
  f_par2_trend->Write();
  g_par1->Write();
  g_par2->Write();
  // Constants the parametrization is valid with, read back by LArSoft's LikelihoodComputer
  TParameter<double>("trend_thr", sample_conf.trend_thr).Write();
  TParameter<double>("charge_to_energy", mll_conf.charge_to_energy).Write();
  out_file->Close();
  
  distribution_file->Close();

  return;
}
