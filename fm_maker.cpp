
#include "TTreeReader.h"
#include "TTreeReaderArray.h"
#include "Utils.hpp"
#include <flash_matcher.hpp>
#include <vector>
#include <limits>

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

// One row per max-charge cluster, whether or not it has candidate flashes:
// this is the denominator of every efficiency.
struct EventRow{
  int event_id;
  int tpc;
  int n_adj_flashes;  // AdjOpFlash entries stored by SolarNuAna (inside the offline ellipse, if set)
  int n_candidates;   // rows written to feature_tree for this event
  int has_label1;     // some candidate has purity > 0
  int has_label2;     // the target (cheat) flash is among the candidates
  int has_target;     // the cluster has a target flash (before the candidate cuts)
  int pass_q_cut;     // q_cut_low < charge < q_cut_high (stored, not applied)
  float charge;
  float x_true, y_true, z_true, e_true;
};

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
void fm_maker(){
  // --- CONFIGS ---------------------------------------------------------------
  MLLConfigs mll_conf = load_ana_config("./configs/ana_config.json");
  std::string ana_file_name      = mll_conf.ana_file_name;
  std::string sample_config_file = mll_conf.sample_config_file;
  float q_cut_high               = mll_conf.q_cut_high;
  bool use_preselection          = mll_conf.use_preselection;
  const float close_abs_dt       = mll_conf.close_abs_dt;
  const float near_dt_min        = mll_conf.near_dt_min;
  const float near_dt_max        = mll_conf.near_dt_max;
  const int min_flash_nhits      = mll_conf.min_flash_nhits;
  const std::string target_flash = mll_conf.target_flash;

  SampleConfigs sample_conf = load_sample_config("./configs/"+sample_config_file);
  std::string input_dir       = sample_conf.input_dir;
  std::string geom_identifier = sample_conf.geom_identifier;
  float q_cut_low             = sample_conf.q_cut_low;

  DuneGeom geom = load_dune_geom("./configs/"+geom_identifier+".json");

  // --- LikelihoodComputer -----------------------------------------------------
  LikelihoodSetup setup = make_likelihood_computer(mll_conf, sample_conf, geom);
  LikelihoodComputer& likelihood_computer = *setup.computer;

  // --- INPUTS ---------------------------------------------------------------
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
  TTreeReaderValue<int>   TPC(treeReader, "TPC");
  // Flash variables ----------------------------------------------------------
  TTreeReaderArray<float> AdjOpFlashTime(treeReader, "AdjOpFlashTime");
  TTreeReaderArray<float> AdjOpFlashPE(treeReader, "AdjOpFlashPE");
  TTreeReaderArray<float> AdjOpFlashMaxPE(treeReader, "AdjOpFlashMaxPE");
  TTreeReaderArray<int>   AdjOpFlashNHits(treeReader, "AdjOpFlashNHits");
  TTreeReaderArray<float> AdjOpFlashRecoY(treeReader, "AdjOpFlashRecoY");
  TTreeReaderArray<float> AdjOpFlashRecoZ(treeReader, "AdjOpFlashRecoZ");
  TTreeReaderArray<float> AdjOpFlashNegativeLL(treeReader, "AdjOpFlashNegativeLL");
  TTreeReaderArray<float> AdjOpFlashR(treeReader, "AdjOpFlashR");
  TTreeReaderArray<float> AdjOpFlashPur(treeReader, "AdjOpFlashPur");
  TTreeReaderArray<bool>  AdjOpFlashPreselection(treeReader, "AdjOpFlashPreselection");
  TTreeReaderArray<float> AdjOpFlashPEperOpDet(treeReader, "AdjOpFlashPEperOpDet");
  TTreeReaderArray<int>   AdjOpFlashPlane(treeReader, "AdjOpFlashPlane");
  // True variables -----------------------------------------------------------
  TTreeReaderValue<float> x_true(treeReader, "SignalParticleX");
  TTreeReaderValue<float> y_true(treeReader, "SignalParticleY");
  TTreeReaderValue<float> z_true(treeReader, "SignalParticleZ");
  TTreeReaderValue<float> e_true(treeReader, "SignalParticleE");

  // --- PREPARE OUTPUT -------------------------------------------------------
  std::string presel_suf = use_preselection ? "_preselected" : "";
  TFile* out_file = TFile::Open((input_dir+"MLL_Features_"+geom_identifier+presel_suf+".root").c_str(), "RECREATE");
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

  TTree* event_tree = new TTree("event_tree", "One entry per max-charge cluster");
  EventRow ev;
  event_tree->Branch("event_id", &ev.event_id, "event_id/I");
  event_tree->Branch("tpc", &ev.tpc, "tpc/I");
  event_tree->Branch("n_adj_flashes", &ev.n_adj_flashes, "n_adj_flashes/I");
  event_tree->Branch("n_candidates", &ev.n_candidates, "n_candidates/I");
  event_tree->Branch("has_label1", &ev.has_label1, "has_label1/I");
  event_tree->Branch("has_label2", &ev.has_label2, "has_label2/I");
  event_tree->Branch("has_target", &ev.has_target, "has_target/I");
  event_tree->Branch("pass_q_cut", &ev.pass_q_cut, "pass_q_cut/I");
  event_tree->Branch("charge", &ev.charge, "charge/F");
  event_tree->Branch("x_true", &ev.x_true, "x_true/F");
  event_tree->Branch("y_true", &ev.y_true, "y_true/F");
  event_tree->Branch("z_true", &ev.z_true, "z_true/F");
  event_tree->Branch("e_true", &ev.e_true, "e_true/F");


  // A flash is a candidate if it is inside the offline ellipse (adj_ellipse_*, default off),
  // passes the SolarNuAna preselection (when used) and the offline minimum number of optical
  // hits (min_flash_nhits, 0 = off).
  std::vector<char> in_ellipse;
  auto pass_flash = [&](size_t i){
    return in_ellipse[i] && (!use_preselection || AdjOpFlashPreselection.At(i)) && AdjOpFlashNHits.At(i) >= min_flash_nhits;
  };
  if (min_flash_nhits > 0) std::cout << "Offline cut: candidate flashes need NHits >= " << min_flash_nhits << std::endl;
  if (mll_conf.adj_cathode_only) std::cout << "Offline cut: membrane and end-cap flashes dropped" << std::endl;
  if (!mll_conf.adj_ellipse_r.empty() || mll_conf.adj_ellipse_r_other > 0)
    std::cout << "Offline ellipse: " << mll_conf.adj_ellipse_r.size() << " cathode node(s), membrane/end-cap radius "
              << mll_conf.adj_ellipse_r_other << " cm" << std::endl;

  bool black_list_created = false;
  std::vector<float> dummy_vec, dummy_vec2;
  std::vector<float> pe_per_opdet(geom.n_opdet, 0.);
  size_t last_index = MaxChargeIndxs[MaxChargeIndxs.size() - 1];
  for (size_t i_event = 0; i_event < MaxChargeIndxs.size(); i_event++){
    const size_t idx_entry = MaxChargeIndxs[i_event];
    if (idx_entry % 300 == 0) std::cout << idx_entry <<"/"<< last_index << "\r" << std::flush;
    std::vector<int> black_list = {};
    treeReader.SetEntry(idx_entry);
    ClusterTPC cluster = ClusterTPC(*Charge, *Time, *RecoY, *RecoZ);
    const float x_sign = drift_sign(geom_identifier, *TPC);
    r.event_id = static_cast<int>(i_event);
    r.charge = *Charge;
    r.max_charge = *MaxCharge;
    r.charge_nhits = *ChargeNHits;
    r.y_reco = *RecoY;
    r.z_reco = *RecoZ;
    r.x_true = *x_true;
    r.y_true = *y_true;
    r.z_true = *z_true;
    r.e_true = *e_true;

    in_ellipse = adj_ellipse_mask(mll_conf, geom_identifier, *Time, *RecoY, *RecoZ, AdjOpFlashTime.GetSize(),
                                  AdjOpFlashTime, AdjOpFlashPlane, AdjOpFlashRecoY, AdjOpFlashRecoZ, AdjOpFlashR);
    ev.event_id = r.event_id;
    ev.tpc = *TPC;
    ev.n_adj_flashes = std::count(in_ellipse.begin(), in_ellipse.end(), 1);
    ev.n_candidates = 0;
    ev.has_label1 = 0;
    ev.has_label2 = 0;
    const int idx_target = target_flash_index(AdjOpFlashPE.GetSize(), AdjOpFlashPE, AdjOpFlashPur,
                                              AdjOpFlashPlane, AdjOpFlashPreselection, target_flash, in_ellipse);
    ev.has_target = (idx_target >= 0);
    ev.pass_q_cut = (*Charge > q_cut_low && *Charge < q_cut_high);
    ev.charge = *Charge;
    ev.x_true = *x_true;
    ev.y_true = *y_true;
    ev.z_true = *z_true;
    ev.e_true = *e_true;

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
      if (!pass_flash(idx_flash)) continue;
      pe_per_opdet.assign(AdjOpFlashPEperOpDet.begin() + idx_flash*geom.n_opdet, AdjOpFlashPEperOpDet.begin() + (idx_flash+1)*geom.n_opdet);
      ClusterPDS flash   = ClusterPDS(AdjOpFlashTime.At(idx_flash), pe_per_opdet);
      r.nll = likelihood_computer.GetLikelihoodMatch(cluster, flash, dummy_vec, dummy_vec2, x_sign);
      // check if r.nll is nan or inf,or if so, skip this flash
      if (std::isnan(r.nll) || std::isinf(r.nll)) {
        std::cerr << "Warning: nll is nan or inf for entry " << idx_entry << " flash " << idx_flash << std::endl;
        continue;
      }
      r.nhits = AdjOpFlashNHits[idx_flash];
      r.purity = AdjOpFlashPur[idx_flash];
      r.flash_reco_y = AdjOpFlashRecoY[idx_flash];
      r.flash_reco_z = AdjOpFlashRecoZ[idx_flash];
      r.flash_cluster_dist = AdjOpFlashR[idx_flash];
      r.nll_weighted = (r.nhits > 0) ? r.nll / (float(r.nhits) * float(r.nhits)) : std::numeric_limits<float>::quiet_NaN();
      r.total_pe = AdjOpFlashPE[idx_flash];
      r.max_pe = AdjOpFlashMaxPE[idx_flash];
      r.e_reco = likelihood_computer.E_reco;
      if (static_cast<int>(idx_flash) == idx_target)
        r.label = 2;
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
        if (!pass_flash(ii)) continue;
        float dt = AdjOpFlashTime.At(idx_flash) - AdjOpFlashTime.At(ii);

        if (std::abs(dt) < std::abs(r.dt_nearest_flash) && ii != idx_flash) r.dt_nearest_flash = dt;
        if (std::abs(dt) < std::abs(r.dt_nearest_pure) && ii != idx_flash && AdjOpFlashPur.At(ii) > 0) r.dt_nearest_pure= dt;
        if (std::abs(dt) < close_abs_dt){
          r.n_close_flashes++;
          r.close_totalpe += AdjOpFlashPE.At(ii);
          r.close_nhits += AdjOpFlashNHits.At(ii);
        }
        if (near_dt_min < dt && dt < near_dt_max){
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
      ev.n_candidates++;
      if (r.label >= 1) ev.has_label1 = 1;
      if (r.label == 2) ev.has_label2 = 1;
    } // loop over flashes
    event_tree->Fill();
  } // loop over SolarNuAnaTree entries

  out_file->cd();
  feature_tree->Write("", TObject::kOverwrite);
  event_tree->Write("", TObject::kOverwrite);
  out_file->Close();
  ana_file->Close();

  if (black_list_created) {
    std::cout << "Warning: A black list of identical flashes was created. This means that there were flashes with identical properties (time, PE, NHits, purity, reco Y and Z, negative log-likelihood) in the same event. Only one of these identical flashes was considered for each set of identical flashes to avoid overcounting. Please check the output file and the logs for more details." << std::endl;
  }
  return;
}
