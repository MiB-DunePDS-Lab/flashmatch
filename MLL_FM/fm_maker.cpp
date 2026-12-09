
#include "TTreeReader.h"
#include "TTreeReaderArray.h"
#include "Utils.hpp"
#include <flash_matcher.hpp>
#include <vector>

double cosine_similarity(const std::vector<float>& expected,
                         const std::vector<float>& observed){
  if (expected.size() != observed.size() || expected.empty())
    return 0.0;

  double dot = 0.0;
  double norm_expected = 0.0;
  double norm_observed = 0.0;

  for (std::size_t i = 0; i < expected.size(); ++i) {
    const double e = expected[i];
    const double o = observed[i];

    dot += e * o;
    norm_expected += e * e;
    norm_observed += o * o;
  }

  if (norm_expected <= 0.0 || norm_observed <= 0.0)
    return 0.0;

  return dot / std::sqrt(norm_expected * norm_observed);
}

double normalized_l1_distance(const std::vector<float>& expected,
                              const std::vector<float>& observed){

  if (expected.size() != observed.size() || expected.empty())
    return 1.0;

  double sum_expected = 0.0;
  double sum_observed = 0.0;

  for (std::size_t i = 0; i < expected.size(); ++i) {
    sum_expected += expected[i];
    sum_observed += observed[i];
  }

  if (sum_expected <= 0.0 || sum_observed <= 0.0)
    return 1.0;

  double distance = 0.0;

  for (std::size_t i = 0; i < expected.size(); ++i) {
    const double e = expected[i] / sum_expected;
    const double o = observed[i] / sum_observed;

    distance += std::abs(e - o);
  }

  return 0.5 * distance;
}

struct Row{
  // Event
  int event_id, label;
  // MLL
  float nll, nll_weighted;
  float reco_term_mean, reco_term_std, reco_term_max, reco_term_min;
  float noreco_term_mean, noreco_term_std, noreco_term_max, noreco_term_min;
  float exp_ph_sum, nhit_expected;
  float exp_ph_w;
  float time_diff;
  float exp_reco_ratio;
  float exp_reco_ratio_weighted;
  float nhits_expnhits_ratio;
  float exp_close_totalpe_ratio;
  float close_nhits_exp_ratio;
  float exp_near_totalpe_ratio;
  float near_nhits_exp_ratio;
  float cos_sim, l1_dist;
  // TPC
  float charge, max_charge, y_reco, z_reco;
  int charge_nhits;
  // PDS
  float total_pe, max_pe;
  float totalpe_nhits_ratio;
  int nhits;
  float flash_reco_y, flash_reco_z;
  int n_close_flashes = 0;
  float close_totalpe = 0;
  int close_nhits = 0;
  float dt_nearest_flash = 1e9;
  float abs_dt_nearest_flash = 1e9;
  int n_near_flashes = 0;
  float near_totalpe = 0;
  int near_nhits = 0;
  // Matching
  float e_reco, flash_cluster_dist;
  // True
  float x_true, y_true, z_true, e_true;
  float x_reco;
  float dt_nearest_pure = 1e9;
  float purity;
};

float time_window = 2.;
float large_window_low = 4.0;
float large_window_up = 0.2;

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
void fm_maker(){
  // --- CONFIGS ---------------------------------------------------------------
  MLLConfigs mll_conf = load_ana_config("./configs/ana_config.json");
  std::string ana_file_name      = mll_conf.ana_file_name;
  std::string visibility_dir     = mll_conf.visibility_dir;
  std::string sample_config_file = mll_conf.sample_config_file;
  float light_yield              = mll_conf.light_yield;
  float arapuca_pde              = mll_conf.arapuca_pde;
  float q_cut_high               = mll_conf.q_cut_high;
  bool use_preselection          = mll_conf.use_preselection;
  std::string calib_method       = mll_conf.calib_method;
  float electron_lifetime        = mll_conf.electron_lifetime;
  float LY_times_PDE             = light_yield * arapuca_pde;
  
  SampleConfigs sample_conf = load_sample_config("./configs/"+sample_config_file);
  std::string input_dir       = sample_conf.input_dir;
  std::string geom_identifier = sample_conf.geom_identifier;
  double trend_thr            = sample_conf.trend_thr;
  float q_cut_low             = sample_conf.q_cut_low;
  
  DuneGeom geom = load_dune_geom("./configs/"+geom_identifier+".json");

  // --- INPUTS ---------------------------------------------------------------
  TFile* calib_file = TFile::Open((input_dir+"MLL_Calibrator_"+geom_identifier+"_"+calib_method+".root").c_str(), "READ");
  TTree* calib_tree = static_cast<TTree*>(calib_file->Get("calib_tree"));
  Float_t calib_c = 0.;         Float_t calib_slope = 0.;
  Float_t drift_velocity = 0.0; Float_t corr_lambda = 0.0;
  calib_tree->SetBranchAddress("calib_c", &calib_c); 
  calib_tree->SetBranchAddress("calib_slope", &calib_slope);
  calib_tree->SetBranchAddress("drift_velocity", &drift_velocity);
  calib_tree->SetBranchAddress("corr_lambda", &corr_lambda);
  calib_tree->GetEntry(0);

  TFile* parametrizer_file  = TFile::Open((input_dir+"MLL_Parametrizer_"+geom_identifier+"_"+calib_method+".root").c_str(), "READ");
  TF1* f_RecoExpDistr       = static_cast<TF1*>(parametrizer_file->Get("f_RecoExpDistr"));
  TF1* f_par1_trend         = static_cast<TF1*>(parametrizer_file->Get("f_par1_trend"));
  TF1* f_par2_trend         = static_cast<TF1*>(parametrizer_file->Get("f_par2_trend"));
  TH2D* h2_exp_reco         = static_cast<TH2D*>(parametrizer_file->Get("h2_exp_reco"));
  TGraphErrors* g_par1      = static_cast<TGraphErrors*>(parametrizer_file->Get("g_par1")); 
  TGraphErrors* g_par2      = static_cast<TGraphErrors*>(parametrizer_file->Get("g_par2"));

  TEfficiency* he_hit_prob = static_cast<TEfficiency*>(parametrizer_file->Get("he_hit_prob"));

  ana_file_name = input_dir+ana_file_name;
  TFile* ana_file = TFile::Open(ana_file_name.c_str(), "READ");
  TTree* tree = static_cast<TTree*>(ana_file->Get("solarnuana/SolarNuAnaTree"));
  std::vector<size_t> MaxChargeIndxs = take_max_charge_indices(tree, "Event", "Charge");
  printf("Total entries in tree: %lld\n", tree->GetEntries());
  printf("Entries passing max charge selection: %lu\n", MaxChargeIndxs.size());

  TTreeReader treeReader(tree);
  // Cluster variables --------------------------------------------------------
  TTreeReaderValue<float> Charge(treeReader, "Charge");
  TTreeReaderValue<float> MaxCharge(treeReader, "MaxCharge");
  TTreeReaderValue<int>   ChargeNHits(treeReader, "NHits");
  TTreeReaderValue<float> Time(treeReader, "Time");
  TTreeReaderValue<float> RecoY(treeReader, "RecoY");
  TTreeReaderValue<float> RecoZ(treeReader, "RecoZ");
  // Flash variables ----------------------------------------------------------
  TTreeReaderArray<float> AdjOpFlashTime(treeReader, "AdjOpFlashTime");
  TTreeReaderArray<float> AdjOpFlashPE(treeReader, "AdjOpFlashPE");
  TTreeReaderArray<float> AdjOpFlashMaxPE(treeReader, "AdjOpFlashMaxPE");
  TTreeReaderArray<int>   AdjOpFlashNHits(treeReader, "AdjOpFlashNHits");
  TTreeReaderArray<float> AdjOpFlashY(treeReader, "AdjOpFlashPur");
  TTreeReaderArray<float> AdjOpFlashRecoY(treeReader, "AdjOpFlashRecoY");
  TTreeReaderArray<float> AdjOpFlashRecoZ(treeReader, "AdjOpFlashRecoZ");
  TTreeReaderArray<float> AdjOpFlashNegativeLL(treeReader, "AdjOpFlashNegativeLL");
  TTreeReaderArray<float> AdjOpFlashR(treeReader, "AdjOpFlashR");
  TTreeReaderArray<float> AdjOpFlashPur(treeReader, "AdjOpFlashPur");
  TTreeReaderArray<bool>  AdjOpFlashPreselection(treeReader, "AdjOpFlashPreselection");
  TTreeReaderArray<float> AdjOpFlashPEperOpDet(treeReader, "AdjOpFlashPEperOpDet");
  TTreeReaderValue<float> MatchedOpFlashTime(treeReader, "MatchedOpFlashTime");
  TTreeReaderValue<float> MatchedOpFlashPE(treeReader, "MatchedOpFlashPE");
  TTreeReaderValue<float> MatchedOpFlashMaxPE(treeReader, "MatchedOpFlashMaxPE");
  TTreeReaderValue<int>   MatchedOpFlashNHits(treeReader, "MatchedOpFlashNHits");
  TTreeReaderValue<float> MatchedOpFlashPur(treeReader, "MatchedOpFlashPur");
  TTreeReaderValue<float> MatchedOpFlashRecoY(treeReader, "MatchedOpFlashRecoY");
  TTreeReaderValue<float> MatchedOpFlashRecoZ(treeReader, "MatchedOpFlashRecoZ");
  TTreeReaderValue<float> MatchedOpFlashR(treeReader, "MatchedOpFlashR");
  TTreeReaderValue<bool>  MatchedOpFlashCorrectly(treeReader, "MatchedOpFlashCorrectly");
  TTreeReaderArray<float> MatchedOpFlashPEperOpDet(treeReader, "MatchedOpFlashPEperOpDet");
  // True variables -----------------------------------------------------------
  TTreeReaderValue<float> x_true(treeReader, "SignalParticleX");
  TTreeReaderValue<float> y_true(treeReader, "SignalParticleY");
  TTreeReaderValue<float> z_true(treeReader, "SignalParticleZ");
  TTreeReaderValue<float> e_true(treeReader, "SignalParticleE");

  
  // --- LikelihoodComputer -----------------------------------------------------
  TString visibility_file_name = TString(visibility_dir+"dunevis_"+geom_identifier+".root");
  LikelihoodComputer likelihood_computer(
    visibility_file_name, // Visibility file name
    geom,                 // DUNE geometry
    drift_velocity,       // Drift velocity
    LY_times_PDE,         // Light yield times photo detector efficiency
    he_hit_prob,          // Hit probability function (TEfficiency)
    f_RecoExpDistr,       // PDF for extrapolation
    f_par1_trend,         // Trend function for par1
    f_par2_trend,         // Trend function for par2
    g_par1,               // Graph for par1 values
    g_par2,               // Graph for par2 values
    trend_thr,            // Threshold for trend
    calib_c,              // Calibration constant
    calib_slope,          // Calibration slope
    corr_lambda,          // Correction lambda value
    h2_exp_reco
  );
  likelihood_computer.calib_method = calib_method;
  likelihood_computer.electron_lifetime = electron_lifetime;

  // --- PREPARE OUTPUT -------------------------------------------------------
  std::string presel_suf = use_preselection ? "_preselected" : "";
  TFile* out_file = TFile::Open((input_dir+"MLL_Features_"+geom_identifier+"_"+calib_method+presel_suf+".root").c_str(), "RECREATE");
  TTree* feature_tree = new TTree("feature_tree", "feature_tree");

  Row r;
  feature_tree->Branch("event_id", &r.event_id, "event_id/I");
  feature_tree->Branch("my_label", &r.label, "my_label/I");
  feature_tree->Branch("nll", &r.nll, "nll/F");
  feature_tree->Branch("nll_weighted", &r.nll_weighted, "nll_weighted/F");
  feature_tree->Branch("reco_term_mean", &r.reco_term_mean, "reco_term_mean/F");
  feature_tree->Branch("reco_term_std", &r.reco_term_std, "reco_term_std/F");
  feature_tree->Branch("reco_term_max", &r.reco_term_max, "reco_term_max/F");
  feature_tree->Branch("reco_term_min", &r.reco_term_min, "reco_term_min/F");
  feature_tree->Branch("noreco_term_mean", &r.noreco_term_mean, "noreco_term_mean/F");
  feature_tree->Branch("noreco_term_std", &r.noreco_term_std, "noreco_term_std/F");
  feature_tree->Branch("noreco_term_max", &r.noreco_term_max, "noreco_term_max/F");
  feature_tree->Branch("noreco_term_min", &r.noreco_term_min, "noreco_term_min/F");
  feature_tree->Branch("exp_ph_sum", &r.exp_ph_sum, "exp_ph_sum/F");
  feature_tree->Branch("exp_ph_w", &r.exp_ph_w, "exp_ph_w/F");
  feature_tree->Branch("nhit_expected", &r.nhit_expected, "nhit_expected/F");
  feature_tree->Branch("time_diff", &r.time_diff, "time_diff/F");
  feature_tree->Branch("exp_reco_ratio", &r.exp_reco_ratio, "exp_reco_ratio/F");
  feature_tree->Branch("exp_reco_ratio_weighted", &r.exp_reco_ratio_weighted, "exp_reco_ratio_weighted/F");
  feature_tree->Branch("nhits_expnhits_ratio", &r.nhits_expnhits_ratio, "nhits_expnhits_ratio/F");
  feature_tree->Branch("exp_close_totalpe_ratio", &r.exp_close_totalpe_ratio, "exp_close_totalpe_ratio/F");
  feature_tree->Branch("close_nhits_exp_ratio", &r.close_nhits_exp_ratio, "close_nhits_exp_ratio/F");
  feature_tree->Branch("exp_near_totalpe_ratio", &r.exp_near_totalpe_ratio, "exp_near_totalpe_ratio/F");
  feature_tree->Branch("near_nhits_exp_ratio", &r.near_nhits_exp_ratio, "near_nhits_exp_ratio/F");
  feature_tree->Branch("cos_sim", &r.cos_sim, "cos_sim/F");
  feature_tree->Branch("l1_dist", &r.l1_dist, "l1_dist/F");
  feature_tree->Branch("charge", &r.charge, "charge/F");
  feature_tree->Branch("max_charge", &r.max_charge, "max_charge/F");
  feature_tree->Branch("y_reco", &r.y_reco, "y_reco/F");
  feature_tree->Branch("z_reco", &r.z_reco, "z_reco/F");
  feature_tree->Branch("charge_nhits", &r.charge_nhits, "charge_nhits/I");
  feature_tree->Branch("total_pe", &r.total_pe, "total_pe/F");
  feature_tree->Branch("max_pe", &r.max_pe, "max_pe/F");
  feature_tree->Branch("totalpe_nhits_ratio", &r.totalpe_nhits_ratio, "totalpe_nhits_ratio/F");
  feature_tree->Branch("nhits", &r.nhits, "nhits/I");
  feature_tree->Branch("flash_reco_y", &r.flash_reco_y, "flash_reco_y/F");
  feature_tree->Branch("flash_reco_z", &r.flash_reco_z, "flash_reco_z/F");
  feature_tree->Branch("n_close_flashes", &r.n_close_flashes, "n_close_flashes/I");
  feature_tree->Branch("close_totalpe", &r.close_totalpe, "close_totalpe/F");
  feature_tree->Branch("close_nhits", &r.close_nhits, "close_nhits/I");
  feature_tree->Branch("dt_nearest_flash", &r.dt_nearest_flash, "dt_nearest_flash/F");
  feature_tree->Branch("abs_dt_nearest_flash", &r.abs_dt_nearest_flash, "abs_dt_nearest_flash/F");
  feature_tree->Branch("n_near_flashes", &r.n_near_flashes, "n_near_flashes/I");
  feature_tree->Branch("near_totalpe", &r.near_totalpe, "near_totalpe/F");
  feature_tree->Branch("near_nhits", &r.near_nhits, "near_nhits/I");
  feature_tree->Branch("e_reco", &r.e_reco, "e_reco/F");
  feature_tree->Branch("flash_cluster_dist", &r.flash_cluster_dist, "flash_cluster_dist/F");
  feature_tree->Branch("x_true", &r.x_true, "x_true/F");
  feature_tree->Branch("y_true", &r.y_true, "y_true/F");
  feature_tree->Branch("z_true", &r.z_true, "z_true/F");
  feature_tree->Branch("e_true", &r.e_true, "e_true/F");
  feature_tree->Branch("x_reco", &r.x_reco, "x_reco/F");
  feature_tree->Branch("dt_nearest_pure", &r.dt_nearest_pure, "dt_nearest_pure/F");
  feature_tree->Branch("purity", &r.purity, "purity/F");


  r.event_id = 0;
  bool black_list_created = false;
  std::vector<float> dummy_vec, dummy_vec2;
  std::vector<float> pe_per_opdet(geom.n_opdet, 0.);
  size_t last_index = MaxChargeIndxs[MaxChargeIndxs.size() - 1];
  for (auto& idx_entry : MaxChargeIndxs){
    if (idx_entry % 300 == 0) std::cout << idx_entry <<"/"<< last_index << "\r" << std::flush;
    // if (idx_entry % 300 == 0 && idx_entry>5) break;
    std::vector<int> black_list = {};
    treeReader.SetEntry(idx_entry);
    ClusterTPC cluster = ClusterTPC(*Charge, *Time, *RecoY, *RecoZ);
    r.charge = *Charge;
    r.max_charge = *MaxCharge;
    r.charge_nhits = *ChargeNHits;
    r.y_reco = *RecoY;
    r.z_reco = *RecoZ;
    r.x_true = *x_true;
    r.y_true = *y_true;
    r.z_true = *z_true;
    r.e_true = *e_true;

    if (AdjOpFlashTime.GetSize() == 0) {
      continue; // Skip if there are no adjacent flashes
    }
    
    // create a black list of identical flashes, we will considet only one of them and skip the others to avoid overcounting
    for (size_t idx_flash = 0; idx_flash < AdjOpFlashTime.GetSize(); idx_flash++){
      for (size_t jj = idx_flash+1; jj < AdjOpFlashTime.GetSize(); jj++){
        if (AdjOpFlashTime.At(idx_flash) == AdjOpFlashTime.At(jj) &&
          AdjOpFlashPE.At(idx_flash) == AdjOpFlashPE.At(jj) &&
          AdjOpFlashNHits.At(idx_flash) == AdjOpFlashNHits.At(jj) &&
          AdjOpFlashPur.At(idx_flash) == AdjOpFlashPur.At(jj) &&
          AdjOpFlashRecoY.At(idx_flash) == AdjOpFlashRecoY.At(jj) &&
          AdjOpFlashRecoZ.At(idx_flash) == AdjOpFlashRecoZ.At(jj) &&
          AdjOpFlashNegativeLL.At(idx_flash) == AdjOpFlashNegativeLL.At(jj) ){
          black_list.push_back(jj);
          black_list_created = true;
        }
      }
    }
    
    for (size_t idx_flash = 0; idx_flash < AdjOpFlashTime.GetSize(); idx_flash++){
      // skip if in the black list
      if (std::find(black_list.begin(), black_list.end(), idx_flash) != black_list.end()) continue;
      if (use_preselection && !AdjOpFlashPreselection.At(idx_flash)) continue;
      pe_per_opdet.assign(AdjOpFlashPEperOpDet.begin() + idx_flash*geom.n_opdet, AdjOpFlashPEperOpDet.begin() + (idx_flash+1)*geom.n_opdet);
      ClusterPDS flash   = ClusterPDS(AdjOpFlashTime.At(idx_flash), pe_per_opdet);
      r.nll = likelihood_computer.GetLikelihoodMatch(cluster, flash, dummy_vec, dummy_vec2, 1.);
      // check if r.nll is nan or inf,or if so, skip this flash
      if (std::isnan(r.nll) || std::isinf(r.nll)) {
        std::cerr << "Warning: nll is nan or inf for entry " << idx_entry << " flash " << idx_flash << std::endl;
        continue;
      }
      r.nhits = AdjOpFlashNHits[idx_flash];
      r.purity = AdjOpFlashY[idx_flash];
      r.flash_reco_y = AdjOpFlashRecoY[idx_flash];
      r.flash_reco_z = AdjOpFlashRecoZ[idx_flash];
      r.flash_cluster_dist = AdjOpFlashR[idx_flash];
      r.nll_weighted = r.nll / (r.nhits * r.nhits);
      r.total_pe = AdjOpFlashPE[idx_flash];
      r.max_pe = AdjOpFlashMaxPE[idx_flash];
      r.e_reco = likelihood_computer.E_reco;
      if (AdjOpFlashPE.At(idx_flash) == *MatchedOpFlashPE && 
        AdjOpFlashTime.At(idx_flash) == *MatchedOpFlashTime &&
        *MatchedOpFlashCorrectly)
        r.label = 2; // Correctly matched flash
      else
        r.label = AdjOpFlashPur[idx_flash] > 0. ? 1 : 0;
      r.reco_term_mean = likelihood_computer.reco_term_mean;
      r.reco_term_std = likelihood_computer.reco_term_std;
      r.reco_term_max = likelihood_computer.reco_term_max;
      r.reco_term_min = likelihood_computer.reco_term_min;
      r.noreco_term_mean = likelihood_computer.noreco_term_mean;
      r.noreco_term_std = likelihood_computer.noreco_term_std;
      r.noreco_term_max = likelihood_computer.noreco_term_max;
      r.noreco_term_min = likelihood_computer.noreco_term_min;
      r.exp_ph_sum = likelihood_computer.exp_ph_sum;
      r.exp_ph_w = likelihood_computer.exp_ph_w;
      r.nhit_expected = likelihood_computer.nhit_expected;
      r.x_reco = likelihood_computer.x_reco;

      r.cos_sim = cosine_similarity(likelihood_computer.exp_phs, pe_per_opdet);
      r.l1_dist = normalized_l1_distance(likelihood_computer.exp_phs, pe_per_opdet);

      r.exp_reco_ratio = r.exp_ph_sum / (r.total_pe+1.e-6);
      r.exp_reco_ratio_weighted = r.exp_ph_w / (r.total_pe+1.e-6);
      r.totalpe_nhits_ratio = r.total_pe / (r.nhits+1.e-6);
      r.nhits_expnhits_ratio = r.nhits / (r.nhit_expected+1.e-6);
      r.time_diff = *Time - AdjOpFlashTime.At(idx_flash);
      
      r.dt_nearest_flash = 1e9;
      r.dt_nearest_pure = 1e9;
      r.n_close_flashes = 0;
      r.close_totalpe = 0;
      r.close_nhits = 0;
      r.n_near_flashes = 0;
      r.near_totalpe = 0;
      r.near_nhits = 0;
      for (size_t ii = 0; ii < AdjOpFlashTime.GetSize(); ii++){
        // skip if in the black list
        if (std::find(black_list.begin(), black_list.end(), ii) != black_list.end()) continue;
        if (use_preselection && !AdjOpFlashPreselection.At(ii)) continue;
        float dt = AdjOpFlashTime.At(idx_flash) - AdjOpFlashTime.At(ii);

        // if (ii != idx_flash &&
        //   AdjOpFlashTime.At(ii) == AdjOpFlashTime.At(idx_flash) &&
        //   AdjOpFlashPE.At(ii) == AdjOpFlashPE.At(idx_flash) &&
        //   AdjOpFlashNHits.At(ii) == AdjOpFlashNHits.At(idx_flash) &&
        //   AdjOpFlashPur.At(ii) == AdjOpFlashPur.At(idx_flash) &&
        //   AdjOpFlashRecoY.At(ii) == AdjOpFlashRecoY.At(idx_flash) &&
        //   AdjOpFlashRecoZ.At(ii) == AdjOpFlashRecoZ.At(idx_flash) &&
        //   AdjOpFlashNegativeLL.At(ii) == AdjOpFlashNegativeLL.At(idx_flash) ){
        //   std::cout << "Warning: Found identical flash at index " << ii << " " << idx_flash <<
        //     " " << AdjOpFlashTime.At(ii) << " " << AdjOpFlashPE.At(ii) << " " << AdjOpFlashNHits.At(ii) << " " << AdjOpFlashPur.At(ii) <<
        //     " for entry " << idx_entry << 
        //     " label " << r.label <<
        //     std::endl;
        // }

        if (std::abs(dt) < std::abs(r.dt_nearest_flash) && ii != idx_flash) r.dt_nearest_flash = dt;
        if (std::abs(dt) < std::abs(r.dt_nearest_pure) && ii != idx_flash && AdjOpFlashPur.At(ii) > 0) r.dt_nearest_pure= dt;
        if (std::abs(dt) < time_window){
          r.n_close_flashes++;
          r.close_totalpe += AdjOpFlashPE.At(ii);
          r.close_nhits += AdjOpFlashNHits.At(ii);
        }
        if (large_window_low > dt && -large_window_up < dt){
          r.n_near_flashes++;
          r.near_totalpe += AdjOpFlashPE.At(ii);
          r.near_nhits += AdjOpFlashNHits.At(ii);
        }
      }
      r.abs_dt_nearest_flash = std::abs(r.dt_nearest_flash);
      r.close_nhits_exp_ratio = r.close_nhits / (r.nhit_expected+1.e-6);
      r.exp_close_totalpe_ratio = r.close_totalpe / (r.exp_ph_sum+1.e-6);
      r.exp_near_totalpe_ratio = r.near_totalpe / (r.exp_ph_sum+1.e-6);
      r.near_nhits_exp_ratio = r.near_nhits / (r.nhit_expected+1.e-6);

      feature_tree->Fill();
    } // loop over flashes
    r.event_id++;
  } // loop over SolarNuAnaTree entries
 
  out_file->cd();
  feature_tree->Write("", TObject::kOverwrite);
  out_file->Close();
  ana_file->Close();

  if (black_list_created) {
    std::cout << "Warning: A black list of identical flashes was created. This means that there were flashes with identical properties (time, PE, NHits, purity, reco Y and Z, negative log-likelihood) in the same event. Only one of these identical flashes was considered for each set of identical flashes to avoid overcounting. Please check the output file and the logs for more details." << std::endl;
  }
  return;
}
