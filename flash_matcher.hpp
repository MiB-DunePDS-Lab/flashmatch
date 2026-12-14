#ifndef FLASH_MATCHER_HPP
#define FLASH_MATCHER_HPP

#include <TFile.h>
#include <cmath>
#include <numeric>
#include <algorithm>

#include "TEfficiency.h"
#include <TMVA/TSpline1.h>
#include <vector>
#include "Utils.hpp"




#include "Math/Factory.h"
#include "Math/Functor.h"
#include "Math/Minimizer.h"

#include <memory>


class VertexInfo {
  public:
    float x;
    float y;
    float z;
    float energy;

    bool operator==(const VertexInfo& other) {
      return (x == other.x && y == other.y && z == other.z && energy == other.energy);
    }

    VertexInfo() : x(0), y(0), z(0), energy(0) {}

    VertexInfo(const float x, const float y, const float z, const float energy) {
      this->x = x; this->y = y; this->z = z; this->energy = energy;
    }
};

class ClusterTPC{
  public:
    float charge;
    float time_tpc;
    float y_reco;
    float z_reco;

    bool operator==(const ClusterTPC& other) {
      return (charge == other.charge &&
          time_tpc == other.time_tpc &&
          y_reco == other.y_reco &&
          z_reco == other.z_reco);
    }

    ClusterTPC() : charge(0), time_tpc(0), y_reco(0), z_reco(0) {}

    ClusterTPC(const float charge,
        const float time_tpc,
        const float y_reco,
        const float z_reco) {
      this->charge = charge;
      this->time_tpc = time_tpc;
      this->y_reco = y_reco;
      this->z_reco = z_reco;    
    }

};

class ClusterPDS{
  public:
    float time_pds;
    std::vector<float> reco_pes;

    bool operator==(const ClusterPDS& other) {
      return (time_pds == other.time_pds &&
          reco_pes == other.reco_pes);
    }

    ClusterPDS(const float& time_pds,
        std::vector<float> reco_pes) {
      this->time_pds = time_pds;
      this->reco_pes = reco_pes;
    }

    bool IsEmpty(){
      return (reco_pes.empty());
    }
};

struct EnergyFitResult {
    double E;
    double E_err;
    double NLL;
    bool converged;
};


class LikelihoodComputer{

public:

  float E_reco;
  float x_reco;
  TMVA::TSpline1* g_he = nullptr;
  float xprob_max = 0.;
  std::vector<float> exp_phs;

  // For ML purposes
  float reco_term_mean = 0.;
  float reco_term_std  = 0.;
  float reco_term_max  = 0.;
  float reco_term_min  = 0.;
  float noreco_term_mean = 0.;
  float noreco_term_std  = 0.;
  float noreco_term_max  = 0.;
  float noreco_term_min  = 0.;
  float exp_ph_sum = 0.;
  float exp_ph_w = 0.;
  float nhit_expected = 0.;

  std::string calib_method = "true_energy"; // "true_energy" or "charge"
  float electron_lifetime = 0.;
  float hit_exp_threshold = 1.5; // expected PE above which an opdet counts in nhit_expected
 

  float GetLikelihoodMatchFit(const ClusterTPC& tpc_cluster,
                           const ClusterPDS& pds_cluster,
                           float x_sign = -1.,
                           float E_reco = 0) {

    float dt = tpc_cluster.time_tpc - pds_cluster.time_pds ;
    float reco_pe, exp_ph;
    x_reco = (geom.geom_identifier=="dune10kt") ? geom.anode_x+x_sign*dt*drift_velocity : geom.anode_x-dt*drift_velocity;
    float vertex_coor[3] = {x_reco, tpc_cluster.y_reco, tpc_cluster.z_reco};
    vertex_coor[0] = std::max(vertex_coor[0], tpc_min[0]+15); vertex_coor[0] = std::min(vertex_coor[0], tpc_max[0]-15);
    vertex_coor[1] = std::max(vertex_coor[1], tpc_min[1]+15); vertex_coor[1] = std::min(vertex_coor[1], tpc_max[1]-15);
    vertex_coor[2] = std::max(vertex_coor[2], tpc_min[2]+15); vertex_coor[2] = std::min(vertex_coor[2], tpc_max[2]-15);
    int tpc_index = GetTPCIndex(vertex_coor, hgrid, cryo_to_tpc);

    float NLL = 0.;
    float term = 0.;

    if (geom.n_opdet != pds_cluster.reco_pes.size()){
      std::cerr << "Error: Number of OPDet does not match the size of reco_pes vector!" << std::endl;
      exit(1);
    }

    for (size_t idx_opdet=0; idx_opdet<pds_cluster.reco_pes.size(); idx_opdet++){
      float voxel_vis = opDet_visMap[tpc_index][idx_opdet];// + opDet_visDirect_ArMapReflct[tpc_index][idx_opdet];

      exp_ph = E_reco*LY_times_PDE*voxel_vis;
      if(exp_ph==0) exp_ph = E_reco*LY_times_PDE*1.e-15;
      float P_hit_mu = (exp_ph<xprob_max) ? g_he->Eval(exp_ph) : 1.; // Avoid weird extrapolation where we
      //                                                             // have no points in the efficiency graph,
      //                                                             // and just assume that the hit probability is 1 for very high expected PE.
      if (P_hit_mu <= 0.) P_hit_mu = 1.e-6;
      if (P_hit_mu >= 1.) P_hit_mu = 1. - 1.e-6;

      reco_pe = pds_cluster.reco_pes.at(idx_opdet);

      if (reco_pe>0.0){
        if (exp_ph > trend_thr){
          f_RecoExpDistr->SetParameters(f_par1_trend->Eval(exp_ph), f_par2_trend->Eval(exp_ph));
          term = -log(P_hit_mu*f_RecoExpDistr->Eval(reco_pe));
          NLL += term;
        } else {
          f_RecoExpDistr->SetParameters(g_par1->Eval(exp_ph), g_par2->Eval(exp_ph));
          term = -log(P_hit_mu*f_RecoExpDistr->Eval(reco_pe));
          NLL += (term);
        }
      } else {
        term = -log(1. - P_hit_mu);
        NLL += term;
      }
    }

    return NLL;
  }



EnergyFitResult FitEnergyMinuit(
    const ClusterTPC& tpc_cluster,
    const ClusterPDS& pds_cluster,
    double x_sign,
    double E_seed,
    double E_min,
    double E_max)
{
    auto nll = [&](const double* par) {
        const double E = par[0];

        return GetLikelihoodMatchFit(
            tpc_cluster,
            pds_cluster,
            x_sign,
            E
        );
    };

    ROOT::Math::Functor f(nll, 1);

    std::unique_ptr<ROOT::Math::Minimizer> minimizer(
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad")
    );

    minimizer->SetFunction(f);

    minimizer->SetMaxFunctionCalls(10000);
    minimizer->SetMaxIterations(1000);
    minimizer->SetTolerance(1.e-3);

    // Important for -log(L), rather than chi2
    minimizer->SetErrorDef(0.5);

    const double step = std::max(1.e-3, 0.01 * E_seed);

    minimizer->SetLimitedVariable(
        0,          // parameter index
        "E_reco",   // parameter name
        E_seed,     // initial value
        step,       // initial step
        E_min,
        E_max
    );

    const bool converged = minimizer->Minimize();

    EnergyFitResult result;

    result.E         = minimizer->X()[0];
    result.E_err     = minimizer->Errors()[0];
    result.NLL       = minimizer->MinValue();
    result.converged = converged;

    return result;
}




































































































  float GetLikelihoodMatch(const ClusterTPC& tpc_cluster,
                           const ClusterPDS& pds_cluster,
                           std::vector<float>& reco_terms,
                           std::vector<float>& noreco_terms,
                           float x_sign = 1.) {

    reset_ml_parameters();
    if (reco_terms.size()   >= 0) reco_terms.clear();
    if (noreco_terms.size() >= 0) noreco_terms.clear();
    
    float dt = tpc_cluster.time_tpc - pds_cluster.time_pds ;
    E_reco = (calib_method == "true_energy") ? give_me_Ereco(calib_c, calib_slope, corr_lambda, dt, tpc_cluster.charge) : give_me_Ereco(tpc_cluster.charge, dt, electron_lifetime);
    float reco_pe, exp_ph;
    x_reco = (geom.geom_identifier=="dune10kt") ? geom.anode_x+x_sign*dt*drift_velocity : geom.anode_x-dt*drift_velocity;
    float vertex_coor[3] = {x_reco, tpc_cluster.y_reco, tpc_cluster.z_reco};
    vertex_coor[0] = std::max(vertex_coor[0], tpc_min[0]+15); vertex_coor[0] = std::min(vertex_coor[0], tpc_max[0]-15);
    vertex_coor[1] = std::max(vertex_coor[1], tpc_min[1]+15); vertex_coor[1] = std::min(vertex_coor[1], tpc_max[1]-15);
    vertex_coor[2] = std::max(vertex_coor[2], tpc_min[2]+15); vertex_coor[2] = std::min(vertex_coor[2], tpc_max[2]-15);
    int tpc_index = GetTPCIndex(vertex_coor, hgrid, cryo_to_tpc);

    float NLL = 0.;
    float term = 0.;

    if (geom.n_opdet != pds_cluster.reco_pes.size()){
      std::cerr << "Error: Number of OPDet does not match the size of reco_pes vector!" << std::endl;
      exit(1);
    }

    for (size_t idx_opdet=0; idx_opdet<pds_cluster.reco_pes.size(); idx_opdet++){
      float voxel_vis = opDet_visMap[tpc_index][idx_opdet];// + opDet_visDirect_ArMapReflct[tpc_index][idx_opdet];

      exp_ph = E_reco*LY_times_PDE*voxel_vis;
      exp_ph_sum += exp_ph;
      if (exp_ph > hit_exp_threshold) nhit_expected++;
      exp_phs[idx_opdet] = exp_ph;
      if(exp_ph==0) exp_ph = E_reco*LY_times_PDE*1.e-15;
      float P_hit_mu = (exp_ph<xprob_max) ? g_he->Eval(exp_ph) : 1.; // Avoid weird extrapolation where we
      //                                                             // have no points in the efficiency graph,
      //                                                             // and just assume that the hit probability is 1 for very high expected PE.
      if (P_hit_mu <= 0.) P_hit_mu = 1.e-6;
      if (P_hit_mu >= 1.) P_hit_mu = 1. - 1.e-6;
      exp_ph_w += exp_ph*P_hit_mu;

      reco_pe = pds_cluster.reco_pes.at(idx_opdet);

      if (reco_pe>0.0){
        if (exp_ph > trend_thr){
          f_RecoExpDistr->SetParameters(f_par1_trend->Eval(exp_ph), f_par2_trend->Eval(exp_ph));
          term = -log(P_hit_mu*f_RecoExpDistr->Eval(reco_pe));
          // term = -log(P_hit_mu*f_RecoExpDistr->Eval(reco_pe)/f_RecoExpDistr->Eval(exp(f_par1_trend->Eval(exp_ph)-pow(f_par2_trend->Eval(exp_ph),2))))*weight_hit;
          // term = -log(P_hit_mu*f_RecoExpDistr->Integral(reco_pe-sqrt(reco_pe)*0.5, reco_pe+sqrt(reco_pe)*0.5, 0.001))*weight_hit;
          NLL += term;
          reco_terms.push_back(term);
          // std::cout <<  "t " << term << " " << NLL << std::endl;
        } else {
          f_RecoExpDistr->SetParameters(g_par1->Eval(exp_ph), g_par2->Eval(exp_ph));
          term = -log(P_hit_mu*f_RecoExpDistr->Eval(reco_pe));
          // term = -log(P_hit_mu*h2_exp_reco->Interpolate(reco_pe, exp_ph))*weight_hit;
          // term = -log(P_hit_mu*f_RecoExpDistr->Eval(reco_pe)/f_RecoExpDistr->Eval(exp(g_par1->Eval(exp_ph)-pow(g_par2->Eval(exp_ph),2))))*weight_hit;
          // term = -log(P_hit_mu*f_RecoExpDistr->Integral(reco_pe-sqrt(reco_pe)*0.5, reco_pe+sqrt(reco_pe)*0.5, 0.001))*weight_hit;
          NLL += (term);
          reco_terms.push_back(term);
          // std::cout << "d " << term << " " << NLL << std::endl;
        }
      } else {
        term = -log(1. - P_hit_mu);
        NLL += term;
        noreco_terms.push_back(term);
          // std::cout << "e " << term << " " << NLL << std::endl;
      }
    }

    reco_term_mean = (reco_terms.size()>0) ? std::accumulate(reco_terms.begin(), reco_terms.end(), 0.)/reco_terms.size() : 0.;
    reco_term_std  = (reco_terms.size()>0) ? std::sqrt(std::accumulate(reco_terms.begin(), reco_terms.end(), 0., [this](float sum, float val){ return sum + (val - reco_term_mean)*(val - reco_term_mean); })/reco_terms.size()) : 0.;
    reco_term_max  = (reco_terms.size()>0) ? *std::max_element(reco_terms.begin(), reco_terms.end()) : 0.;
    reco_term_min  = (reco_terms.size()>0) ? *std::min_element(reco_terms.begin(), reco_terms.end()) : 0.;
    noreco_term_mean = (noreco_terms.size()>0) ? std::accumulate(noreco_terms.begin(), noreco_terms.end(), 0.)/noreco_terms.size() : 0.;
    noreco_term_std  = (noreco_terms.size()>0) ? std::sqrt(std::accumulate(noreco_terms.begin(), noreco_terms.end(), 0., [this](float sum, float val){ return sum + (val - noreco_term_mean)*(val - noreco_term_mean); })/noreco_terms.size()) : 0.;
    noreco_term_max  = (noreco_terms.size()>0) ? *std::max_element(noreco_terms.begin(), noreco_terms.end()) : 0.;
    noreco_term_min  = (noreco_terms.size()>0) ? *std::min_element(noreco_terms.begin(), noreco_terms.end()) : 0.;

    return NLL;
  } // GetLikelihoodMatch

  // LikelihoodComputer constructor
  LikelihoodComputer(TString visibility_file_name,
                     DuneGeom geom,
                     float drift_velocity,
                     float LY_times_PDE,
                     TEfficiency* he_hit_prob,
                     TF1* f_RecoExpDistr,
                     TF1* f_par1_trend,
                     TF1* f_par2_trend,
                     TGraphErrors* g_par1,
                     TGraphErrors* g_par2,
                     double trend_thr,
                     float calib_c, 
                     float calib_slope, 
                     float corr_lambda,
                     TH2D* h2_exp_reco = nullptr)
    : visibility_file_name(visibility_file_name),
    geom(geom),
    drift_velocity(drift_velocity),
    LY_times_PDE(LY_times_PDE),
    he_hit_prob(he_hit_prob),
    f_RecoExpDistr(f_RecoExpDistr),
    f_par1_trend(f_par1_trend),
    f_par2_trend(f_par2_trend),
    g_par1(g_par1),
    g_par2(g_par2),
    trend_thr(trend_thr),
    calib_c(calib_c), 
    calib_slope(calib_slope), 
    corr_lambda(corr_lambda) {
    this->h2_exp_reco = h2_exp_reco; // Optional, can be nullptr
    this->exp_phs = std::vector<float>(geom.n_opdet, 0.);
    set_privatemembers();
  } // LikelihoodComputer constructor

private:
  // take in input
  TString visibility_file_name;
  DuneGeom geom;
  float drift_velocity;
  float LY_times_PDE;
  std::vector<std::vector<float>> opDet_visMap;
  TEfficiency* he_hit_prob;
  TF1* f_RecoExpDistr;
  TF1* f_par1_trend;
  TF1* f_par2_trend;
  double trend_thr;
  TGraphErrors* g_par1;
  TGraphErrors* g_par2;
  float calib_c, calib_slope, corr_lambda;
  TH2D* h2_exp_reco = nullptr; // Optional, can be nullptr

  
  
  // set inside the class
  TH1D* hgrid[3] = {nullptr};
  std::vector<int> cryo_to_tpc;
  float tpc_min[3] = {0., 0., 0.};
  float tpc_max[3] = {0., 0., 0.};

  void reset_ml_parameters() {
    reco_term_mean = 0.;
    reco_term_std  = 0.;
    reco_term_max  = 0.;
    reco_term_min  = 0.;
    noreco_term_mean = 0.;
    noreco_term_std  = 0.;
    noreco_term_max  = 0.;
    noreco_term_min  = 0.;
    exp_ph_sum = 0.;
    exp_ph_w = 0.;
    nhit_expected = 0.;
  }

  void set_privatemembers(){
    TFile* visibility_file = TFile::Open(visibility_file_name, "READ");
    if (!visibility_file || visibility_file->IsZombie()) {
      std::cerr << "Error opening visibility file: " << visibility_file_name << std::endl;
      return;
    }
    hgrid[0] = (TH1D*)visibility_file->Get("hgrid0")->Clone("hclone_hgrid0");
    hgrid[1] = (TH1D*)visibility_file->Get("hgrid1")->Clone("hclone_hgrid1");
    hgrid[2] = (TH1D*)visibility_file->Get("hgrid2")->Clone("hclone_hgrid2");

    TTree* tDimensions = (TTree*)visibility_file->Get("tDimensions");
    Double_t coor_dim[3] = {0.};
    tDimensions->SetBranchAddress("dimension", coor_dim);
    tDimensions->GetEntry(0);
    tpc_min[0] = float(coor_dim[0]); tpc_min[1] = float(coor_dim[1]); tpc_min[2] = float(coor_dim[2]); // x,y,z
    tDimensions->GetEntry(1);
    tpc_max[0] = float(coor_dim[0]); tpc_max[1] = float(coor_dim[1]); tpc_max[2] = float(coor_dim[2]); // x,y,z
    cryo_to_tpc = GetCryoToTPCMap(hgrid, tpc_min, tpc_max);

    GetOpDetVisMap(visibility_file, geom, opDet_visMap);

    g_par1->Sort(); g_par1->SetBit(TGraph::kIsSortedX);
    g_par2->Sort(); g_par2->SetBit(TGraph::kIsSortedX);

    TGraph* g_he_graph = (TGraph*)he_hit_prob->CreateGraph();
    xprob_max = g_he_graph->GetX()[g_he_graph->GetN()-1];
    g_he = new TMVA::TSpline1("spline", g_he_graph);
    
    return;
  } // 

}; // LikelihoodComputer


// --- Shared setup ------------------------------------------------------------
// Everything a macro needs to evaluate the likelihood: calibration constants,
// parametrizer objects and the configured LikelihoodComputer. The input files
// are left open because the ROOT objects read from them stay in use.
struct LikelihoodSetup {
  std::unique_ptr<LikelihoodComputer> computer;
  TFile* calib_file = nullptr;
  TFile* parametrizer_file = nullptr;
  Float_t calib_c = 0., calib_slope = 0., drift_velocity = 0., corr_lambda = 0.;
  TF1* f_RecoExpDistr = nullptr;
  TF1* f_par1_trend = nullptr;
  TF1* f_par2_trend = nullptr;
  TH2D* h2_exp_reco = nullptr;
  TGraphErrors* g_par1 = nullptr;
  TGraphErrors* g_par2 = nullptr;
  TEfficiency* he_hit_prob = nullptr;
};

inline LikelihoodSetup make_likelihood_computer(const MLLConfigs& mll_conf,
                                                const SampleConfigs& sample_conf,
                                                const DuneGeom& geom){
  LikelihoodSetup s;
  const std::string tag = sample_conf.geom_identifier+"_"+mll_conf.calib_method;

  const std::string calib_name = sample_conf.input_dir+"MLL_Calibrator_"+tag+".root";
  s.calib_file = TFile::Open(calib_name.c_str(), "READ");
  if (!s.calib_file || s.calib_file->IsZombie())
    throw std::runtime_error("Could not open calibrator file: " + calib_name);
  TTree* calib_tree = static_cast<TTree*>(s.calib_file->Get("calib_tree"));
  calib_tree->SetBranchAddress("calib_c", &s.calib_c);
  calib_tree->SetBranchAddress("calib_slope", &s.calib_slope);
  calib_tree->SetBranchAddress("drift_velocity", &s.drift_velocity);
  calib_tree->SetBranchAddress("corr_lambda", &s.corr_lambda);
  calib_tree->GetEntry(0);
  calib_tree->ResetBranchAddresses();

  const std::string param_name = sample_conf.input_dir+"MLL_Parametrizer_"+tag+".root";
  s.parametrizer_file = TFile::Open(param_name.c_str(), "READ");
  if (!s.parametrizer_file || s.parametrizer_file->IsZombie())
    throw std::runtime_error("Could not open parametrizer file: " + param_name);
  s.f_RecoExpDistr = static_cast<TF1*>(s.parametrizer_file->Get("f_RecoExpDistr"));
  s.f_par1_trend   = static_cast<TF1*>(s.parametrizer_file->Get("f_par1_trend"));
  s.f_par2_trend   = static_cast<TF1*>(s.parametrizer_file->Get("f_par2_trend"));
  s.h2_exp_reco    = static_cast<TH2D*>(s.parametrizer_file->Get("h2_exp_reco"));
  s.g_par1         = static_cast<TGraphErrors*>(s.parametrizer_file->Get("g_par1"));
  s.g_par2         = static_cast<TGraphErrors*>(s.parametrizer_file->Get("g_par2"));
  s.he_hit_prob    = static_cast<TEfficiency*>(s.parametrizer_file->Get("he_hit_prob"));

  const TString visibility_file_name = TString(mll_conf.visibility_dir+"dunevis_"+sample_conf.geom_identifier+".root");
  s.computer = std::make_unique<LikelihoodComputer>(
    visibility_file_name,
    geom,
    s.drift_velocity,
    mll_conf.light_yield * mll_conf.arapuca_pde,
    s.he_hit_prob,
    s.f_RecoExpDistr,
    s.f_par1_trend,
    s.f_par2_trend,
    s.g_par1,
    s.g_par2,
    sample_conf.trend_thr,
    s.calib_c,
    s.calib_slope,
    s.corr_lambda,
    s.h2_exp_reco
  );
  s.computer->calib_method      = mll_conf.calib_method;
  s.computer->electron_lifetime = mll_conf.electron_lifetime;
  s.computer->hit_exp_threshold = mll_conf.hit_exp_threshold;
  return s;
}

#endif // FLASH_MATCHER_HPP
